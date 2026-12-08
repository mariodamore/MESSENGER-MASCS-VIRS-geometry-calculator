"""SPICE kernel acquisition for the MESSENGER MASCS pipeline.

Replaces the two hand-run shell scripts under ``data/raw/spice_kernels/`` with
one tool that:

* checks a metakernel and its kernel tree, and fetches what is missing,
* reuses an existing kernel tree when one is given instead of re-downloading,
* **leaves the metakernel alone** — it is an input the human curated, and is only
  rewritten when ``--dsk`` actually changes its kernel list,
* keeps every kernel path SPICE can actually read (see ``SPICE_PATH_LIMIT``),
* records everything it did in a reproducibility manifest.

Loading with a different kernel root does not need a rewritten file either:
``planetary_coverage.MetaKernel(mk, KERNELS=root)`` yields a temporary metakernel
with ``PATH_VALUES`` substituted, which is what the pipeline should use.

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

#: Repository root, resolved from this file's installed location. Anchoring the
#: defaults here keeps them cwd-independent for an editable install (or any
#: install whose package tree sits inside the repo).
REPO_ROOT = Path(__file__).resolve().parents[1]

#: Default metakernel: the NAIF-subset .tm for 2011-08-12 shipped in this
#: repository, resolved against REPO_ROOT.
DEFAULT_METAKERNEL = REPO_ROOT / (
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
#: spiceypy 8.0.2, a path of 78 characters loads and 82 does not.
SPICE_PATH_LIMIT = 80

#: Short link root created when kernel paths would otherwise be too long.
DEFAULT_SYMLINK = Path("/tmp/msgmascsgeo_kernels")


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
    """One entry of ``KERNELS_TO_LOAD``, resolved to a concrete path."""

    entry: str  # as written in the metakernel, e.g. '$KERNELS/lsk/x.tls'
    local: Path  # path SPICE will be handed (short, after any substitution)
    real: Path  # the same file by its long name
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
    """What a run will do. ``derived_metakernel`` stays None unless forced to."""

    metakernel: Path
    kernels_dir: Path | None  # None = use the metakernel's own PATH_VALUES
    remote: str
    specs: list[KernelSpec] = field(default_factory=list)
    derived_metakernel: Path | None = None
    needs_rewrite: bool = False  # what SPICE would load differs from this run
    reasons: list[str] = field(default_factory=list)  # why a copy is needed
    symlink: Path | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def mk_to_use(self) -> Path:
        """The metakernel this run actually loads: the source, unless modified."""
        return self.derived_metakernel or self.metakernel

    @property
    def modified(self) -> bool:
        """True when the kernel list differs from the source metakernel."""
        return self.needs_rewrite or self.derived_metakernel is not None

    @property
    def derived_default_path(self) -> Path:
        """Where the derived copy goes when the caller does not say otherwise."""
        return self.metakernel.with_name(self.metakernel.stem + "_derived.tm")

    @property
    def selected(self) -> list[KernelSpec]:
        return [s for s in self.specs if s.selected]

    @property
    def missing(self) -> list[KernelSpec]:
        return [s for s in self.selected if not s.present]

    @property
    def dsk(self) -> KernelSpec | None:
        found = [s for s in self.selected if s.is_dsk]
        return found[0] if found else None

    @property
    def longest_used(self) -> int:
        return max((len(str(s.local)) for s in self.specs), default=0)

    def path_report(self) -> dict:
        return {
            "limit": SPICE_PATH_LIMIT,
            "longest_used": self.longest_used,
            "longest_real": max((len(str(s.real)) for s in self.specs), default=0),
            "symlink": str(self.symlink) if self.symlink else None,
            "over_limit": [str(s.local) for s in self.specs if s.too_long],
        }

    def to_report(self) -> dict:
        dsk = self.dsk
        return {
            "source_metakernel": str(self.metakernel),
            "metakernel_used": str(self.mk_to_use),
            "metakernel_modified": self.modified,
            "rewrite_reasons": list(self.reasons),
            "kernels_dir": str(self.kernels_dir) if self.kernels_dir else None,
            "remote": self.remote,
            "dsk": str(dsk.real) if dsk else None,
            "n_selected": len(self.selected),
            "n_missing": len(self.missing),
            "paths": self.path_report(),
            "notes": list(self.notes),
        }


def is_dsk_entry(entry: str) -> bool:
    """True for a DSK terrain model reference (as opposed to an IK/FK/SPK/CK)."""
    parts = PurePosixPath(entry.replace("$KERNELS", "")).parts
    return "dsk" in parts or PurePosixPath(entry).suffix.lower() in {".bds", ".dsk"}


def substitute(entry: str, mapping: dict[str, str]) -> str:
    """Replace every ``$SYMBOL`` in ``entry`` for which ``mapping`` has a value."""
    for symbol, value in mapping.items():
        entry = entry.replace(symbol, str(value))
    return entry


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
    # The target must exist before anything writes through the link: wget's
    # mkdir(parents=True) on <link>/<subdir> fails with FileExistsError when the
    # link dangles (os.mkdir then hits the link itself). The download test
    # against a fresh mirror caught exactly this.
    target.mkdir(parents=True, exist_ok=True)
    link.parent.mkdir(parents=True, exist_ok=True)
    link.symlink_to(target)
    return link


def _same_dir(a: Path | None, b: Path | None) -> bool:
    """Whether two paths name the same directory, following symlinks."""
    if a is None or b is None:
        return False
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return str(a) == str(b)


def _as_path(path) -> Path:
    """Absolute and tilde-expanded, but *not* resolved.

    Symlinks are kept as the caller wrote them: a short alias like
    ``/tmp/spice_kernels_messenger`` is exactly the thing that keeps a kernel
    path under SPICE's limit, so collapsing it to its target would undo that.
    """
    return Path(os.path.abspath(os.path.expanduser(str(path))))


def build_specs(
    mk_path: Path,
    kernels_dir: Path | None = None,
    remote: str = DEFAULT_REMOTE,
    dsk: Path | None = None,
    only: list[str] | None = None,
    symlink: Path | None = DEFAULT_SYMLINK,
) -> FetchPlan:
    """Resolve every ``KERNELS_TO_LOAD`` entry of ``mk_path``.

    The metakernel is read, never rewritten. ``kernels_dir`` overrides the first
    ``PATH_SYMBOLS`` entry for the purpose of locating and downloading files; it
    does not touch the file, because at load time
    ``planetary_coverage.MetaKernel(mk, KERNELS=kernels_dir)`` performs the same
    substitution in a temporary copy.

    ``dsk`` is the one argument that changes the kernel list: it appends the named
    file, replacing any DSK the metakernel already lists, and forces a derived
    metakernel to be written. ``only`` restricts which entries are downloaded; it
    does not change the metakernel.
    """
    content, data = parse_metakernel(mk_path)
    entries = list(data.get("KERNELS_TO_LOAD") or [])
    if not entries:
        raise KernelToolError(f"no KERNELS_TO_LOAD entries in {mk_path}")

    symbols = list(data.get("PATH_SYMBOLS") or [])
    values = [str(v) for v in (data.get("PATH_VALUES") or [])]
    if len(symbols) != len(values):
        raise KernelToolError(
            f"{mk_path}: PATH_SYMBOLS and PATH_VALUES lengths differ "
            f"({len(symbols)} vs {len(values)})"
        )

    mapping = {"$" + s: v for s, v in zip(symbols, values)}
    root_symbol = "$" + (symbols[0] if symbols else "KERNELS")

    own_root = _as_path(values[0]) if values else None
    if kernels_dir is not None:
        kernels_dir = _as_path(kernels_dir)
        mapping[root_symbol] = str(kernels_dir)
    else:
        # Nothing overridden: the metakernel's own root decides where files are.
        kernels_dir = own_root

    specs: list[KernelSpec] = []
    for entry in entries:
        resolved = substitute(entry, mapping)
        url = substitute(entry, {**mapping, root_symbol: str(remote)})
        dsk_entry = is_dsk_entry(entry)
        remote_url = url if url.startswith(("http://", "https://")) else None
        if dsk_entry:
            # Terrain models are not in the NASA mission archive that mirrors
            # this metakernel's tree; fetching one there is a guaranteed 404.
            remote_url = None
        specs.append(
            KernelSpec(
                entry=entry,
                local=Path(resolved),
                real=Path(resolved),
                url=remote_url,
                is_dsk=dsk_entry,
            )
        )

    plan = FetchPlan(
        metakernel=Path(mk_path),
        kernels_dir=kernels_dir,
        remote=remote,
        specs=specs,
    )
    if own_root is not None and not _same_dir(kernels_dir, own_root):
        # SPICE would resolve $KERNELS to the metakernel's own PATH_VALUES, which
        # is not where this run's kernels are. Only a rewritten copy loads the
        # right files, so one is written; the source stays as it was.
        plan.reasons.append(
            f"kernel root: the metakernel resolves $KERNELS to {own_root}, "
            f"this run uses {kernels_dir}"
        )
        plan.needs_rewrite = True

    for s in specs:
        if s.is_dsk and not s.present:
            plan.notes.append(
                f"DSK terrain model {s.real.name} is not present and is not on "
                "the NASA archive: clone it with "
                "data/raw/spice_kernels/clone_ESA_DSK.sh or pass --dsk FILE"
            )

    if dsk is not None:
        _apply_dsk_override(plan, dsk)

    if only:
        for s in plan.specs:
            if s.is_dsk:
                continue  # local terrain model, never a download target
            rel = _relative(s.real, kernels_dir)
            s.selected = any(
                fnmatch.fnmatch(rel, pat) or fnmatch.fnmatch(s.real.name, pat)
                for pat in only
            )

    _enforce_short_paths(plan, symlink)
    return plan


def _relative(path: Path, root: Path | None) -> str:
    if root is None:
        return str(path)
    try:
        return str(Path(path).relative_to(root))
    except ValueError:
        return str(path)


def _apply_dsk_override(plan: FetchPlan, dsk: Path) -> None:
    """Append the caller's DSK file, replacing whatever the metakernel listed.

    The path is used as given (``~`` expanded, **not** resolved): the caller may
    pass a short symlink standing in for a longer real path, and resolving it
    would defeat exactly that.
    """
    dsk = Path(dsk).expanduser()
    if not dsk.is_file():
        raise KernelToolError(
            f"--dsk names a file that does not exist: {dsk}\n"
            "The DSK is not on the NASA archive, so it cannot be downloaded here; "
            "clone it (data/raw/spice_kernels/clone_ESA_DSK.sh) or point at the "
            "copy you already have."
        )
    listed = [s for s in plan.specs if s.is_dsk]
    for s in listed:
        if s.real == dsk:
            plan.notes.append(f"--dsk matches the DSK already in {plan.metakernel}")
            return
        plan.notes.append(
            f"--dsk replaces the metakernel's own DSK entry: {s.real}"
        )
        plan.specs.remove(s)
    plan.specs.append(
        KernelSpec(entry=str(dsk), local=dsk, real=dsk, is_dsk=True)
    )
    plan.needs_rewrite = True
    plan.reasons.append("terrain model: --dsk replaces the entry the metakernel lists")
    plan.notes.append("--dsk changes the kernel list: a modified copy is written")


def _enforce_short_paths(plan: FetchPlan, symlink: Path | None) -> None:
    """Re-route paths through a short link when SPICE would truncate them.

    Every entry inside the kernel root is re-routed, not only the selected ones:
    a derived metakernel lists the whole kernel set, and one over-long path in it
    would make SPICE fail on a file the run never asked for. Entries outside the
    root -- a ``--dsk`` given by absolute path, say -- cannot be shortened by
    linking the root, and are reported instead.
    """
    longest = max((len(str(s.local)) for s in plan.specs), default=0)
    if longest <= SPICE_PATH_LIMIT:
        return
    if plan.kernels_dir is None:
        return
    if symlink is None:
        raise KernelToolError(
            f"kernel paths under {plan.kernels_dir} reach {longest} characters, "
            f"over SPICE's usable {SPICE_PATH_LIMIT}. Choose a shorter "
            "--kernels-dir, or let the tool create a short symlink (default)."
        )
    root = _link_dir(plan.kernels_dir, symlink)
    plan.symlink = root
    for s in plan.specs:
        rel = _relative(s.real, plan.kernels_dir)
        if Path(rel) == s.real:
            continue  # outside the kernel root: linking the root cannot help
        s.local = root / rel
    still = [s for s in plan.specs if s.too_long]
    if still:
        raise KernelToolError(
            f"{len(still)} path(s) stay over SPICE's usable {SPICE_PATH_LIMIT} "
            f"characters and would be silently truncated: {still[0].local}\n"
            "Those files are outside the kernel root, so the short link cannot "
            "reach them; copy them somewhere shorter and pass that path."
        )
    plan.reasons.append(
        f"path length: SPICE truncates kernel paths over {SPICE_PATH_LIMIT} "
        f"characters, these reach {longest}, so they are read through {root}"
    )
    plan.needs_rewrite = True
    plan.notes.append(
        f"paths reach {longest} chars, over SPICE's usable {SPICE_PATH_LIMIT}; "
        f"the metakernel is loaded through the short link {root}"
    )


def write_derived_metakernel(plan: FetchPlan, out_path: Path) -> Path:
    """Write a modified metakernel. Only called when the kernel list changed.

    Entries are written as the concrete paths this run resolved, so the result is
    self-contained and needs no ``PATH_VALUES`` substitution to load. The header
    names the file it came from, so a derived metakernel can never be mistaken
    for a curated one.
    """
    import re
    from datetime import datetime, timezone

    entries = [str(s.local) for s in plan.specs]
    if not entries:
        raise KernelToolError("no entries to write")

    content, _ = parse_metakernel(plan.metakernel)
    body = "\n".join(f"                         '{e}'" for e in entries)
    block = f"KERNELS_TO_LOAD = (\n{body}\n                        )"
    pattern = re.compile(r"KERNELS_TO_LOAD\s*=\s*\(\s*.*?\s*\)", re.DOTALL)
    if not pattern.search(content):
        raise KernelToolError("KERNELS_TO_LOAD block not found")

    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    header = (
        "This metakernel is DERIVED, not curated. Do not edit it by hand:\n"
        f"  source : {plan.metakernel}\n"
        f"  written: {stamp} by msgmascsgeo fetch-kernels\n"
        + "".join(f"  note   : {n}\n" for n in plan.notes)
        + "\n"
    )
    # The header goes in the free-text area above \begindata: a \begintext or
    # \endtext marker anywhere else would switch SPICE in and out of data mode
    # and corrupt the file.
    begin = re.compile(r"^[ \t]*\\begindata", re.MULTILINE)
    if not begin.search(content):
        raise KernelToolError(f"{plan.metakernel}: no \\begindata section found")
    content = begin.sub(lambda m: header + m.group(0), content, count=1)
    content = pattern.sub(lambda _: block, content, count=1)

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(content, encoding="utf-8")
    plan.derived_metakernel = out_path
    return out_path


def download(plan: FetchPlan, n_threads: int = 4, force: bool = False) -> list[str]:
    """Fetch the missing selected kernels. Returns the local paths written."""
    _require_planetary_coverage()
    from planetary_coverage.misc.download import wget

    todo = [s for s in plan.missing if s.url]
    no_url = [s for s in plan.missing if not s.url]
    if not todo:
        if no_url:
            plan.notes.append(
                "not downloadable (no remote counterpart): "
                + ", ".join(str(s.real) for s in no_url)
            )
        return []

    too_long = [s for s in todo if s.too_long]
    if too_long:
        raise KernelToolError(
            f"{len(too_long)} kernel path(s) exceed SPICE's usable "
            f"{SPICE_PATH_LIMIT} characters, e.g. {too_long[0].local}"
        )

    def one(spec: KernelSpec) -> str:
        try:
            wget(spec.url, str(spec.local), skip=not force)
        except OSError as exc:  # HTTPError, URLError, permission, disk
            raise KernelToolError(
                f"could not fetch {spec.url}\n  -> {spec.local}: "
                f"{type(exc).__name__}: {exc}"
            ) from exc
        return str(spec.real)

    if n_threads > 1 and len(todo) > 1:
        with ThreadPoolExecutor(max_workers=n_threads) as pool:
            return list(pool.map(one, todo))
    return [one(s) for s in todo]


def verify_metakernel(plan: FetchPlan) -> str | None:
    """Validate the metakernel exactly as this run would hand it to SPICE.

    No path substitution: if the file named by ``mk_to_use`` does not resolve to
    kernels that exist, that is a real failure and must be reported as one.
    Returns a description instead of raising, because an incomplete tree is a
    legitimate state after ``--only``.
    """
    _require_planetary_coverage()
    from planetary_coverage.spice.metakernel import MetaKernel, MissingKernelError

    try:
        MetaKernel(plan.mk_to_use, remote=plan.remote)
    except MissingKernelError as exc:
        return f"incomplete: {exc}"
    except (BufferError, ValueError, KeyError) as exc:
        return f"{type(exc).__name__}: {exc}"
    return None


def default_kernels_dir() -> Path:
    """Where kernels live when the caller says nothing: the repo's raw data tree."""
    return (REPO_ROOT / "data/raw/spice_kernels/NASA/messsp_1000/data").resolve()


def cpu_hint() -> int:
    return max(1, min(8, os.cpu_count() or 2))
