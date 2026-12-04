"""Command line interface.

    msgmascsgeo fetch-kernels   get the SPICE kernels a run needs, write a manifest
    msgmascsgeo show-defaults   dump every geometry parameter and its default

``fetch-kernels`` replaces the two shell scripts under ``data/raw/spice_kernels/``
and always leaves a JSON manifest behind, including on failure.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

from . import kernels as K
from .manifest import GEOMETRY_DEFAULTS, RunManifest, file_record, unique_path


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="msgmascsgeo",
        description="MESSENGER MASCS/VIRS geometry toolkit.",
    )
    sub = p.add_subparsers(dest="command", required=True)

    f = sub.add_parser(
        "fetch-kernels",
        help="download or reuse the SPICE kernels a run needs, and record a manifest",
    )
    f.add_argument(
        "--metakernel",
        type=Path,
        default=K.DEFAULT_METAKERNEL,
        help="source metakernel to derive from (default: %(default)s)",
    )
    f.add_argument(
        "--kernels-dir",
        type=Path,
        default=None,
        help="kernel root to use instead of the metakernel's own PATH_VALUES; "
        "an existing tree is reused, not re-downloaded (default: whatever the "
        "metakernel says)",
    )
    f.add_argument(
        "--remote",
        default=K.DEFAULT_REMOTE,
        help="base URL mirroring the $KERNELS tree (default: %(default)s)",
    )
    f.add_argument(
        "--dsk",
        type=Path,
        default=None,
        help="exact DSK terrain model file to use. It replaces any DSK the "
        "metakernel already lists and is the only option that writes a modified "
        "copy; omit it and the metakernel's own DSK entry is kept as-is",
    )
    f.add_argument(
        "--only",
        action="append",
        default=None,
        metavar="GLOB",
        help="restrict to entries matching this glob, e.g. 'lsk/*' or '*.tls'; "
        "repeatable. Useful for a cheap partial setup.",
    )
    f.add_argument(
        "--symlink",
        type=Path,
        default=K.DEFAULT_SYMLINK,
        help="short link root created when kernel paths exceed "
        f"{K.SPICE_PATH_LIMIT} characters, which SPICE silently truncates "
        "(default: %(default)s)",
    )
    f.add_argument(
        "--no-shorten",
        dest="shorten",
        action="store_false",
        help="never create a short link; fail if the paths are too long",
    )
    f.add_argument(
        "--no-download",
        dest="download",
        action="store_false",
        help="never download; fail if something selected is missing",
    )
    f.add_argument(
        "--force",
        action="store_true",
        help="re-download even when the local file already exists",
    )
    f.add_argument(
        "--dry-run",
        action="store_true",
        help="resolve and report the plan, write nothing but the manifest",
    )
    f.add_argument(
        "--n-threads",
        type=int,
        default=K.cpu_hint(),
        help="parallel downloads (default: %(default)s)",
    )
    f.add_argument(
        "--derived-mk",
        type=Path,
        default=None,
        help="where to write the derived metakernel; only used when this run "
        "cannot load the source as-is (--dsk, a --kernels-dir other than the "
        "metakernel's own root, or paths needing the short link). "
        "Default: <source>_derived.tm beside the source",
    )
    f.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="where to write the JSON manifest (default: beside the derived "
        "metakernel, timestamped, never overwritten)",
    )
    f.add_argument(
        "--hash-kernels",
        action="store_true",
        help="record a sha256 for every kernel (slow on the large SPK/CK files)",
    )
    f.add_argument("--json", action="store_true", help="print the plan as JSON")
    f.set_defaults(func=cmd_fetch_kernels)

    d = sub.add_parser(
        "show-defaults",
        help="print every geometry parameter the library accepts with its default",
    )
    d.add_argument(
        "--format",
        choices=("json", "table"),
        default="table",
        help="output shape (default: %(default)s)",
    )
    d.set_defaults(func=cmd_show_defaults)
    return p


def cmd_show_defaults(args: argparse.Namespace) -> int:
    if args.format == "json":
        print(json.dumps(GEOMETRY_DEFAULTS, indent=2, default=str))
        return 0
    width = max(len(k) for k in GEOMETRY_DEFAULTS)
    for name, spec in GEOMETRY_DEFAULTS.items():
        default = spec.get("default")
        extra = ""
        if "notebook_example" in spec:
            extra = f"   (notebook uses {spec['notebook_example']})"
        print(f"{name:<{width}}  {default!r:<45} {spec.get('source','')}{extra}")
    return 0


def _abandon(derived_written: Path | None, manifest, args, plan, msg: str) -> int:
    """Leave no half-truth behind: a derived metakernel listing files that are
    not there is worse than none, so the one this run wrote is removed."""
    if derived_written:
        Path(derived_written).unlink(missing_ok=True)
    manifest.note(msg)
    _finish(manifest, args, plan=plan)
    print(f"error: {msg}", file=sys.stderr)
    return 1


def cmd_fetch_kernels(args: argparse.Namespace) -> int:
    manifest = RunManifest(command=list(sys.argv))
    manifest.set_cli(args)

    try:
        plan = K.build_specs(
            mk_path=args.metakernel,
            kernels_dir=args.kernels_dir,
            remote=args.remote,
            dsk=args.dsk,
            only=args.only,
            symlink=args.symlink if args.shorten else None,
        )
    except K.KernelToolError as exc:
        manifest.note(f"planning failed: {exc}")
        _finish(manifest, args, plan=None)
        print(f"error: {exc}", file=sys.stderr)
        return 1

    # A copy is written only when what SPICE would load differs from the source
    # file: --dsk changed the list, the kernel root is not the one PATH_VALUES
    # names, or the paths had to be shortened. The source is never touched.
    derived_written: Path | None = None
    if plan.modified:
        derived = args.derived_mk or plan.derived_default_path
        if args.dry_run:
            plan.derived_metakernel = Path(derived)
        else:
            derived_written = K.write_derived_metakernel(plan, Path(derived))

    for note in plan.notes:
        manifest.note(note)
    manifest.update(
        "kernels",
        {
            **plan.to_report(),
            "only": args.only,
            "n_present_before": sum(1 for s in plan.selected if s.present),
            "n_missing_before": len(plan.missing),
        },
    )

    downloaded: list[str] = []
    # A missing entry only fails the run if this tool could have fetched it. A
    # terrain model lives elsewhere, and its absence is a warning to report, not
    # a download that failed.
    fetchable = [s for s in plan.missing if s.url]
    if args.dry_run:
        manifest.note("dry run: nothing downloaded, nothing written but the manifest")
    elif args.download:
        try:
            downloaded = K.download(plan, n_threads=args.n_threads, force=args.force)
        except K.KernelToolError as exc:
            return _abandon(derived_written, manifest, args, plan, f"download failed: {exc}")
    elif fetchable:
        return _abandon(
            derived_written, manifest, args, plan,
            "--no-download and these are missing: "
            + ", ".join(str(s.real) for s in fetchable))

    manifest.update(
        "kernels",
        {
            "n_downloaded": len(downloaded),
            "downloaded": downloaded,
            "n_present_after": sum(1 for s in plan.selected if s.present),
            "still_missing": [str(s.real) for s in plan.missing],
            "total_bytes": sum(
                s.real.stat().st_size for s in plan.selected if s.present
            ),
            "files": [
                file_record(s.real, hash_file=args.hash_kernels)
                for s in plan.selected
                if s.present
            ],
        }
    )

    if plan.dsk is None:
        manifest.note(
            "no DSK terrain model in the kernel list, so geometry from this "
            "metakernel is the ellipsoid approximation "
            "(see .ai/00_CONSTRAINTS.md)"
        )
    else:
        manifest.set_geometry(surface_method='DSK/UNPRIORITIZED/SURFACES = "199"')

    loadable = None if args.dry_run else K.verify_metakernel(plan)
    if loadable:
        manifest.note(f"metakernel not loadable yet: {loadable}")

    path = _finish(manifest, args, plan=plan)
    _report(args, plan, downloaded, path)
    for s in plan.missing:
        if not s.url:
            print(
                f"warning: {s.real} is missing and cannot be fetched from "
                f"{plan.remote}",
                file=sys.stderr,
            )
    if loadable:
        print(
            f"warning: {plan.mk_to_use} does not load yet: {loadable}",
            file=sys.stderr,
        )
    return 0 if args.dry_run or not fetchable else 1


def _finish(manifest: RunManifest, args: argparse.Namespace, plan) -> Path:
    """Write the manifest next to whatever this run produced, never overwriting."""
    if args.manifest:
        target = Path(args.manifest)
    else:
        anchor = (
            Path(args.metakernel).parent
            if plan is None
            else Path(plan.mk_to_use).parent
        )
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        target = unique_path(anchor / f"fetch-kernels-{stamp}.json")
    return manifest.write(target)


def _report(args, plan, downloaded, manifest_path: Path) -> None:
    if args.json:
        print(json.dumps(plan_summary(plan, downloaded, manifest_path), indent=2))
        return
    print(f"metakernel  {plan.metakernel}" + ("  [unmodified]" if not plan.modified else "  [MODIFIED -> derived copy]"))
    if plan.modified:
        print(f"derived     {plan.derived_metakernel}")
        for r in plan.reasons:
            print(f"            because {r}")
    print(f"kernels in  {plan.kernels_dir}")
    if plan.symlink:
        print(
            f"short link  {plan.symlink} -> {plan.kernels_dir} "
            f"(SPICE truncates paths over {K.SPICE_PATH_LIMIT} chars)"
        )
    print(
        f"entries     {len(plan.selected)} selected, "
        f"{len(plan.selected) - len(plan.missing)} present, "
        f"{len(plan.missing)} missing, {len(downloaded)} downloaded"
    )
    for s in plan.selected:
        mark = "ok " if s.present else "-- "
        tag = " dsk" if s.is_dsk else ""
        print(f"  {mark}{_short(s.real, plan.kernels_dir)}{tag}")
    print(f"manifest    {manifest_path}")


def plan_summary(plan, downloaded, manifest_path: Path) -> dict:
    return {
        "metakernel": str(plan.metakernel),
        "metakernel_used": str(plan.mk_to_use),
        "metakernel_modified": plan.modified,
        "rewrite_reasons": plan.reasons,
        "kernels_dir": str(plan.kernels_dir),
        "symlink": str(plan.symlink) if plan.symlink else None,
        "dsk": str(plan.dsk.real) if plan.dsk else None,
        "remote": plan.remote,
        "selected": len(plan.selected),
        "missing": [str(s.real) for s in plan.missing],
        "downloaded": downloaded,
        "notes": plan.notes,
        "manifest": str(manifest_path),
    }


def _short(path: Path, root: Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
