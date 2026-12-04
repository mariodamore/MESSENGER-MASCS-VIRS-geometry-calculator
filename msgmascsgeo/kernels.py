"""SPICE kernel acquisition for the MESSENGER MASCS pipeline.

Replaces the two hand-run shell scripts under ``data/raw/spice_kernels/`` with
one tool that:

* takes the output directory as an argument instead of relying on the working
  directory,
* reuses an existing kernel tree when one is given instead of re-downloading,
* makes the ESA Mercury DTM (DSK) optional and explicit, appending the exact file
  named by the caller as the last entry of ``KERNELS_TO_LOAD``,
* keeps every kernel path SPICE can actually read (see ``SPICE_PATH_LIMIT``),
* writes a derived metakernel rather than editing the NAIF-subset one in place,
* records everything it did in a reproducibility manifest.

``planetary_coverage`` is used for parsing and downloading only, per ADR-001: it
never enters the geometry compute path, and it is imported lazily so that
importing :mod:`msgmascsgeo` never requires it.
"""

from __future__ import annotations

import fnmatch
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

#: Repo-relative default metakernel: the NAIF-subset .tm for 2011-08-12 shipped
#: in this repository.
DEFAULT_METAKERNEL = Path(
    "data/raw/spice_kernels/NASA/msgr_2011_v10_110812_110812.tm"
)

#: Base URL whose layout mirrors the metakernel's ``$KERNELS`` tree. Note the
#: trailing ``data``: the archive root quoted in the metakernel's comment block
#: does *not* include it, so planetary_coverage's own remote detection would
#: build 404 URLs. Passing it explicitly is what makes downloads work.
DEFAULT_REMOTE = (
    "https://naif.jpl.nasa.gov/pub/naif/pds/data/"
    "mess-e_v_h-spice-6-v1.0/messsp_1000/data"
)

#: Longest kernel path SPICE can use from a text metakernel.
#:
#: NAIF documents 255 characters, but a text kernel truncates each
#: ``KERNELS_TO_LOAD`` element well before that: measured on CSPICE N0067 /
#: spiceypy 8.0.2, a path of 78 characters loads and 82 does not. This is why
#: the shipped metakernel pointed ``PATH_VALUES`` at ``/tmp/spice_kernels_messenger``.
#: The tool reproduces that trick automatically instead of leaving it to the user.
SPICE_PATH_LIMIT = 80

#: Short link root created when the real kernel directory is too deep.
DEFAULT_SYMLINK = Path("/tmp/msgmascsgeo_kernels")

#: Short link root for the DSK file, whose real path is usually long too.
DEFAULT_DSK_SYMLINK = Path("/tmp/msgmascsgeo_dsk")


class KernelToolError(RuntimeError):
    """Any failure the CLI turns into a message rather than a traceback."""


class PlanetaryCoverageMissing(KernelToolError):
    def __init__(self) -> None:
        super().__init__(
            "kernel acquisition needs planetary_coverage, which is an optional "
            "extra (ADR-001). Install it with:  pip install 'msgmascsgeo[kernels]'  "
            "or  mamba install planetary-coverage"
        )


@dataclass
class KernelSpec:
    """One entry of ``KERNELS_TO_LOAD``, resolved for a given kernel directory."""

    entry: str  # as written in the source metakernel, e.g. '$KERNELS/lsk/x.tls'
    local: Path  # path the derived metakernel will use (short, SPICE-readable)
    real: Path  # path on disk, independent of any symlink
    url: str | None = None  # remote counterpart, None for local-only entries
    is_dsk: bool = False
    selected: bool = True  # kept by --only filtering

    @property
    def present(self) -> bool:
        return self.real.is_file()

    @property
    def too_long(self) -> bool:
        return len(str(self.local)) > SPICE_PATH_LIMIT


@dataclass
class FetchPlan:
    metakernel: Path
    kernels_dir: Path
    remote: str
    specs: list[KernelSpec] = field(default_factory=list)
    derived_metakernel: Path | None = None
    mk_root: Path | None = None  # what PATH_VALUES points at in the derived mk
    symlink: Path | None = None  # set only when one had to be created

    def __post_init__(self) -> None:
        self.kernels_dir = Path(self.kernels_dir)
        if self.mk_root is None:
            self.mk_root = self.kernels_dir

    @property
    def selected(self) -> list[KernelSpec]:
        return [s for s in self.specs if s.selected]

    @property
    def missing(self) -> list[KernelSpec]:
        return [s for s in self.selected if not s.present]

    @property
    def longest_used(self) -> int:
        return max((len(str(s.local)) for s in self.selected), default=0)

    def path_report(self) -> dict:
        return {
            "limit": SPICE_PATH_LIMIT,
            "longest_used": self.longest_used,
            "longest_real": max(
                (len(str(s.real)) for s in self.selected), default=0
            ),
            "symlink": str(self.symlink) if self.symlink else None,
            "path_values": str(self.mk_root),
            "over_limit": [str(s.local) for s in self.selected if s.too_long],
        }


def is_dsk_entry(entry: str) -> bool:
    """True for a DSK terrain model reference (as opposed to an IK/FK/SPK/CK)."""
    parts = PurePosixPath(entry.replace("$KERNELS", "")).parts
    return "dsk" in parts or PurePosixPath(entry).suffix.lower() in {".bds", ".dsk"}


def resolve(entry: str, symbol: str, value: str) -> str:
    """Substitute one ``$SYMBOL`` occurrence pattern with ``value``."""
    return entry.replace("$" + symbol, str(value))


def _require_planetary_coverage() -> None:
    try:
        import planetary_coverage  # noqa: F401
    except ImportError as exc:
        raise PlanetaryCoverageMissing() from exc


def parse_metakernel(mk_path: Path) -> tuple[str, dict]:
    """Return ``(raw_content, data)`` using planetary_coverage's KPL parser."""
    _require_planetary_coverage()
    from planetary_coverage.spice.kernel import kernel_parser

    mk_path = Path(mk_path)
    if not mk_path.is_file():
        raise KernelToolError(f"metakernel not found: {mk_path}")
    try:
        content, data = kernel_parser(mk_path)
    except KeyError as exc:  # not a metakernel / no KERNELS_TO_LOAD
        raise KernelToolError(f"{mk_path} is not usable as a metakernel: {exc}") from exc
    return content, data


def _link_dir(target: Path, link: Path) -> Path:
    """Point ``link`` at directory ``target``, replacing a stale link.

    A real directory at ``link`` is never touched: refusing is better than
    deleting something the user may care about.
    """
    target, link = Path(target), Path(link)
    if link.is_symlink():
        try:
            if link.resolve() == target.resolve():
                return link
        except OSError:
            pass
        link.unlink()
    elif link.exists():
        raise KernelToolError(
            f"{link} exists and is not a symlink; remove it or pass --symlink"
        )
    link.parent.mkdir(parents=True, exist_ok=True)
    link.symlink_to(target)
    return link


def build_specs(
    mk_path: Path,
    kernels_dir: Path,
    remote: str,
    dsk: Path | None = None,
    only: list[str] | None = None,
    symlink: Path | None = DEFAULT_SYMLINK,
    dsk_symlink: Path = DEFAULT_DSK_SYMLINK,
) -> FetchPlan:
    """Resolve every ``KERNELS_TO_LOAD`` entry to a local path and a URL.

    ``dsk`` replaces whatever DSK entry the source metakernel lists: the derived
    metakernel gets exactly the file the caller named, appended last. ``only``
    keeps entries whose relative path matches any of the given globs.

    When the resolved paths would exceed :data:`SPICE_PATH_LIMIT`, a short symlink
    is created and the metakernel is written against it, so the kernels still
    live in ``kernels_dir`` but SPICE sees a short path. Pass ``symlink=None`` to
    disable that and fail instead.
    """
    content, data = parse_metakernel(mk_path)
    entries = list(data.get("KERNELS_TO_LOAD") or [])
    if not entries:
        raise KernelToolError(f"no KERNELS_TO_LOAD entries in {mk_path}")

    symbols = list(data.get("PATH_SYMBOLS") or [])
    values = list(data.get("PATH_VALUES") or [])
    if len(symbols) != len(values):
        raise KernelToolError(
            f"{mk_path}: PATH_SYMBOLS and PATH_VALUES lengths differ "
            f"({len(symbols)} vs {len(values)})"
        )
    symbol = symbols[0] if symbols else "KERNELS"

    kernels_dir = Path(kernels_dir).expanduser().resolve()
    base = [e for e in entries if not is_dsk_entry(e)]
    dropped = [e for e in entries if is_dsk_entry(e)]

    specs: list[KernelSpec] = []
    for entry in base:
        real = Path(resolve(entry, symbol, kernels_dir))
        specs.append(
            KernelSpec(
                entry=entry,
                local=real,
                real=real,
                url=resolve(entry, symbol, remote),
            )
        )

    if dsk is not None:
        dsk = Path(dsk).expanduser().resolve()
        if not dsk.is_file():
            raise KernelToolError(
                f"--dsk names a file that does not exist: {dsk}\n"
                "Fetch it first (see data/raw/spice_kernels/clone_ESA_DSK.sh); "
                "it is not on the NASA archive, so it cannot be downloaded here."
            )
        specs.append(
            KernelSpec(entry=str(dsk), local=dsk, real=dsk, is_dsk=True)
        )

    if only:
        for s in specs:
            rel = _relative(s.real, kernels_dir)
            s.selected = any(
                fnmatch.fnmatch(rel, pat) or fnmatch.fnmatch(s.real.name, pat)
                for pat in only
            )

    plan = FetchPlan(
        metakernel=Path(mk_path),
        kernels_dir=kernels_dir,
        remote=remote,
        specs=specs,
    )
    _apply_short_paths(plan, dropped, symlink, dsk_symlink)
    return plan


def _relative(path: Path, root: Path) -> str:
    try:
        return str(Path(path).relative_to(root))
    except ValueError:
        return str(path)


def _apply_short_paths(
    plan: FetchPlan, dropped: list[str], symlink: Path | None, dsk_symlink: Path
) -> None:
    """Re-route metakernel paths through short links when the real ones are long."""
    longest = max((len(str(s.real)) for s in plan.selected), default=0)
    dsk = next((s for s in plan.selected if s.is_dsk), None)
    dsk_too_long = dsk is not None and len(str(dsk.real)) > SPICE_PATH_LIMIT

    if longest <= SPICE_PATH_LIMIT and not dsk_too_long:
        return

    if symlink is None:
        raise KernelToolError(
            f"kernel paths under {plan.kernels_dir} reach {longest} characters, "
            f"over SPICE's usable {SPICE_PATH_LIMIT}. Choose a shorter "
            "--kernels-dir, or let the tool create a short symlink (default)."
        )

    root = _link_dir(plan.kernels_dir, symlink)
    plan.symlink = root
    plan.mk_root = root
    for s in plan.selected:
        if not s.is_dsk:
            s.local = root / _relative(s.real, plan.kernels_dir)

    if dsk is not None:
        dlink = _link_dir(dsk.real.parent, dsk_symlink)
        dsk.local = dlink / dsk.real.name


def render_metakernel(content: str, entries: list[str], mk_root: Path) -> str:
    """Rewrite ``KERNELS_TO_LOAD`` and ``PATH_VALUES``, keeping the rest intact."""
    import re

    body = "\n".join(f"                         '{e}'" for e in entries)
    new_block = f"KERNELS_TO_LOAD = (\n{body}\n                        )"
    load_pattern = re.compile(r"KERNELS_TO_LOAD\s*=\s*\(\s*.*?\s*\)", re.DOTALL)
    if not load_pattern.search(content):
        raise KernelToolError("KERNELS_TO_LOAD block not found")
    content = load_pattern.sub(lambda _: new_block, content, count=1)

    values_pattern = re.compile(r"PATH_VALUES\s*=\s*\(\s*'[^']*'\s*\)")
    replacement = f"PATH_VALUES     = ( '{Path(mk_root)}')"
    if values_pattern.search(content):
        content = values_pattern.sub(lambda _: replacement, content, count=1)
    return content


def write_derived_metakernel(plan: FetchPlan, out_path: Path) -> Path:
    """Write the metakernel this run actually uses.

    It lists exactly the selected entries, so a ``--only`` run leaves behind a
    metakernel that loads, rather than one naming files that were never fetched.
    """
    content, _ = parse_metakernel(plan.metakernel)
    entries = [s.entry for s in plan.selected]
    if not entries:
        raise KernelToolError("--only matched no entries")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        render_metakernel(content, entries, plan.mk_root), encoding="utf-8"
    )
    plan.derived_metakernel = out_path
    return out_path


def download(plan: FetchPlan, n_threads: int = 4, force: bool = False) -> list[str]:
    """Fetch the missing selected kernels. Returns the local paths written."""
    _require_planetary_coverage()
    from planetary_coverage.misc.download import wget

    todo = [s for s in plan.missing if s.url]
    no_url = [s for s in plan.missing if not s.url]
    if no_url:
        raise KernelToolError(
            "these entries are missing and have no remote counterpart: "
            + ", ".join(str(s.real) for s in no_url)
        )
    if not todo:
        return []

    too_long = [s for s in todo if s.too_long]
    if too_long:
        raise KernelToolError(
            f"{len(too_long)} kernel path(s) exceed SPICE's usable "
            f"{SPICE_PATH_LIMIT} characters, e.g. {too_long[0].local}"
        )

    def one(spec: KernelSpec) -> str:
        # Written through the short link when there is one; it resolves to real.
        wget(spec.url, str(spec.local), skip=not force)
        return str(spec.real)

    if n_threads > 1 and len(todo) > 1:
        with ThreadPoolExecutor(max_workers=n_threads) as pool:
            return list(pool.map(one, todo))
    return [one(s) for s in todo]


def verify_with_planetary_coverage(plan: FetchPlan) -> str | None:
    """Let planetary_coverage validate the derived metakernel; None when it is happy.

    Returns a human-readable problem description instead of raising, because a
    partial tree (``--only``) is a legitimate state and must not fail the run.
    """
    if plan.derived_metakernel is None:
        return "no derived metakernel written"
    _require_planetary_coverage()
    from planetary_coverage.spice.metakernel import MetaKernel, MissingKernelError

    try:
        MetaKernel(
            plan.derived_metakernel,
            KERNELS=str(plan.mk_root),
            remote=plan.remote,
        )
    except MissingKernelError as exc:
        return f"incomplete: {exc}"
    except (BufferError, ValueError, KeyError) as exc:
        return f"{type(exc).__name__}: {exc}"
    return None


def default_kernels_dir() -> Path:
    """Where kernels live when the caller says nothing: the repo's raw data tree."""
    return Path("data/raw/spice_kernels/NASA/messsp_1000/data").resolve()


def cpu_hint() -> int:
    return max(1, min(8, os.cpu_count() or 2))
