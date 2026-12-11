"""Command line interface.

    msgmascsgeo fetch-kernels   get the SPICE kernels a run needs, write a manifest
    msgmascsgeo show-defaults   dump every geometry parameter and its default
    msgmascsgeo lbl-inspect     schema (and sample rows) of a PDS label, to stdout
    msgmascsgeo time-extract    one times table from a tree of PDS labels
    msgmascsgeo compute         geometry rows from a times file and a metakernel

``fetch-kernels`` replaces the two shell scripts under ``data/raw/spice_kernels/``
and always leaves a JSON manifest behind, including on failure.
``lbl-inspect``/``time-extract`` (ADR-012) are the label-reading half of the
pipeline: discover what a label carries, then turn a tree of labels into the
times file ``compute`` (ADR-011) consumes.
"""

from __future__ import annotations

import argparse
import json
import sys

import numpy as np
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

    i = sub.add_parser(
        "lbl-inspect",
        help="print the schema (and optionally sample rows) of PDS labels",
        description="Schema and sample records of MASCS/VIRS PDS labels, "
        "gdalinfo-style, to stdout. Kernel-free; writes no file.",
    )
    i.add_argument("labels", type=Path, nargs="+", help="label files to inspect")
    i.add_argument("--label-dir", type=Path, default=None,
                   help="extra directory to search for the labels' ^STRUCTURE "
                   ".fmt files, tried before the label's own directory; for "
                   "archives that store format definitions centrally")
    i.add_argument(
        "--columns", action="append", default=None, metavar="NAME",
        help="restrict the report to this column (repeatable; matched "
        "case-insensitively)",
    )
    i.add_argument(
        "--sample", type=int, default=0, metavar="N",
        help="print the first N records after the schema (default: 0)",
    )
    i.add_argument(
        "--format", choices=("table", "json", "csv"), default="table",
        help="report shape (default: %(default)s)",
    )
    i.set_defaults(func=cmd_lbl_inspect)

    t = sub.add_parser(
        "time-extract",
        help="one times table from a tree of PDS labels",
        description="Walk a directory of MASCS/VIRS labels and write one row "
        "per spectrum: the time tags, plus any product columns requested. "
        "Kernel-free unless --sclk/--metakernel asks for ET.",
    )
    t.add_argument("--root", type=Path, default=Path("."),
                   help="tree to walk (default: %(default)s)")
    t.add_argument("--output", type=Path, required=True,
                   help="destination; .parquet (recommended) or .csv by extension")
    t.add_argument(
        "--columns", action="append", default=None, metavar="NAME",
        help="product column to carry through (repeatable), e.g. INT_TIME",
    )
    t.add_argument("--glob", default="*.lbl",
                   help="label pattern under --root (default: %(default)s)")
    t.add_argument("--label-dir", type=Path, default=None,
                   help="extra directory to search for the labels' ^STRUCTURE "
                   ".fmt files, tried before the label's own directory; for "
                   "archives that store format definitions centrally")
    t.add_argument("--sclk", type=Path, action="append", default=None,
                   help="SCLK kernel for the et column; a leapseconds (LSK) "
                   "kernel is also needed, as always with SCLK->ET. Repeatable "
                   "(kernel-free without it)")
    t.add_argument("--metakernel", type=Path, default=None,
                   help="metakernel for the et column (alternative to --sclk)")
    t.add_argument("--manifest", type=Path, default=None,
                   help="where to write the JSON manifest (default: beside the "
                   "output, timestamped, never overwritten)")
    t.set_defaults(func=cmd_time_extract)

    c = sub.add_parser(
        "compute",
        help="geometry rows from a times file and a metakernel (ADR-011)",
        description="One geometry row per input timestamp: --times accepts "
        "csv/parquet/txt or a MASCS .lbl directly (the time-extract output "
        "feeds in unchanged); --output format follows its extension among "
        "csv/parquet/json/geojson. Requested fields map to the minimal SPICE "
        "primitive set (ADR-003); a miss becomes hit=False, never an abort. "
        "A JSON manifest with every parameter including defaults lands beside "
        "the output; --manifest replay prints the ready-to-run argv.",
    )
    c.add_argument("--times", type=Path, required=True,
                   help="csv/parquet/txt of timestamps, or a MASCS .lbl; "
                   "needs an et column or SPECTRUM_MET/SPECTRUM_SUBSECONDS")
    c.add_argument("--label-dir", type=Path, default=None,
                   help="when --times is a .lbl: extra directory to search for "
                   "its ^STRUCTURE .fmt file, tried before the label's own "
                   "directory")
    c.add_argument("--metakernel", type=Path, required=True,
                   help="metakernel furnishing the pool for this run")
    c.add_argument("--dsk", type=Path, default=None,
                   help="ESA terrain model .bds to add (writes a derived "
                   "metakernel; never modifies the source)")
    c.add_argument("--output", type=Path, required=True,
                   help="destination; csv/parquet/json/geojson/.geo.parquet by "
                   "extension (.geo.parquet = GeoParquet, the spelling QGIS "
                   "reads; .geoparquet/.gpq also accepted)")
    c.add_argument("--fields", action="append", default=None, metavar="FIELD",
                   help="field group to compute (repeatable; default: all). "
                   "A compute-cost knob: fewer fields, fewer primitives")
    c.add_argument("--epoch", choices=["mid", "start"], default="mid",
                   help="epoch fields evaluate at: mid = integration midpoint "
                   "t_start + T/2 per the SIS (default; needs INT_TIME in the "
                   "times file), start = the raw integration start "
                   "(pre-0.2.1 behaviour)")
    c.add_argument("--surface", choices=["dsk", "ellipsoid"], default="dsk",
                   help="surface model (default: %(default)s); ellipsoid "
                   "warns on analysis runs, per ADR-004")
    c.add_argument("--purpose", choices=["analysis", "reproduction"],
                   default="analysis",
                   help="why this run computes geometry (default: %(default)s); "
                   "reproduction runs are exempt from the ellipsoid warning")
    c.add_argument("--executor", choices=["serial", "process", "dask"],
                   default="serial",
                   help="execution backend (default: %(default)s)")
    c.add_argument("--max-workers", type=int, default=None, metavar="N",
                   help="worker processes for --executor process "
                        "(default: all CPUs; set lower on shared machines)")
    c.add_argument("--chunk-size", default="auto", metavar="N|auto",
                   help="rows per chunk, or auto (default) to scale by the "
                   "field plan; deterministic, independent of worker count")
    c.add_argument("--fail-fast", action="store_true",
                   help="abort on the first chunk error instead of collecting")
    c.add_argument("--manifest", type=Path, default=None,
                   help="where to write the JSON manifest (default: beside the "
                   "output, timestamped, never overwritten)")
    c.add_argument("--replay", action="store_true",
                   help="print the compute argv a manifest describes and exit")
    c.set_defaults(func=cmd_compute)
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


def _resolve_columns(label, requested: list[str] | None):
    """Map requested names to the label's columns, or raise ValueError naming
    what the label actually offers."""
    if not requested:
        return list(label.columns)
    available = {c.name.upper(): c for c in label.columns}
    picked = []
    for name in requested:
        col = available.get(name.upper())
        if col is None:
            raise ValueError(
                f"no column {name!r} in {label.path.name}; available: "
                f"{', '.join(c.name for c in label.columns)}"
            )
        picked.append(col)
    return picked


def _schema_rows(label, columns) -> list[dict]:
    return [
        {"name": c.name, "data_type": c.data_type, "start_byte": c.start_byte,
         "bytes": c.nbytes, "items": c.items, "item_bytes": c.item_bytes,
         "unit": c.unit}
        for c in columns
    ]


def cmd_lbl_inspect(args: argparse.Namespace) -> int:
    from .pds import PdsFormatError, read_label, iter_records

    try:
        labels = [read_label(p, args.label_dir) for p in args.labels]
    except (PdsFormatError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    reports = []
    for label in labels:
        try:
            columns = _resolve_columns(label, args.columns)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
        report = {
            "label": str(label.path),
            "data_file": str(label.data_file),
            "record_bytes": label.record_bytes,
            "rows": label.rows,
            "columns": _schema_rows(label, columns),
        }
        if args.sample:
            names = [c.name for c in columns]
            report["sample"] = [
                {n: _sample_value(r[n]) for n in names}
                for i, r in enumerate(iter_records(label, names))
                if i < args.sample
            ]
        reports.append(report)

    if args.format == "json":
        print(json.dumps(reports, indent=2, default=str))
        return 0
    if args.format == "csv":
        import csv
        writer = csv.DictWriter(sys.stdout, fieldnames=[
            "label", "name", "data_type", "start_byte", "bytes", "items",
            "item_bytes", "unit"])
        writer.writeheader()
        for report in reports:
            for col in report["columns"]:
                writer.writerow({"label": report["label"], **col})
        return 0

    for report in reports:
        print(f"label:        {report['label']}")
        print(f"data file:    {report['data_file']}")
        print(f"record bytes: {report['record_bytes']}   rows: {report['rows']}")
        width = max(len(c["name"]) for c in report["columns"])
        print(f"{'column':<{width}}  {'type':<24} {'start':>6} {'bytes':>6} "
              f"{'items':>6}  unit")
        for col in report["columns"]:
            items = f"x{col['items']}" if col["items"] else ""
            print(f"{col['name']:<{width}}  {col['data_type']:<24} "
                  f"{col['start_byte']:>6} {col['bytes']:>6} {items:>6}  "
                  f"{col['unit'] or ''}")
        for row in report.get("sample", []):
            print("  " + "  ".join(f"{k}={v!r}" for k, v in row.items()))
        print()
    return 0


def _sample_value(value):
    """Sample cell: vectors as lists, everything else as stored."""
    if hasattr(value, "tolist"):
        return value.tolist()
    return value


def cmd_compute(args: argparse.Namespace) -> int:
    """Batch geometry (ADR-011): timestamps + kernels -> one row per timestamp."""
    import time as _time

    import pandas as pd

    from .geometry import read_times, times_to_et, write_output
    from .pipeline import resolve_chunk_size, chunk_bounds
    from .fields import plan_fields
    from .config import GeometryConfig, RunPurpose, SurfaceMethod

    if args.replay:
        return _replay_manifest(args)

    manifest = RunManifest(command=list(sys.argv))
    manifest.set_cli(args)
    t0 = _time.perf_counter()

    try:
        times = read_times(args.times, args.label_dir)
    except (ValueError, FileNotFoundError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    surface = SurfaceMethod.DSK if args.surface == "dsk" else SurfaceMethod.ELLIPSOID
    purpose = (RunPurpose.ANALYSIS if args.purpose == "analysis"
               else RunPurpose.REPRODUCTION)

    # the derived metakernel, when --dsk or a too-long path demands one:
    # ADR-008's tooling, never a modification of the source file.
    metakernel = args.metakernel
    derived = None
    dsk_used = None
    try:
        if args.dsk is not None:
            from . import kernels as K
            plan = K.build_specs(Path(args.metakernel), dsk=args.dsk)
            missing = [s for s in plan.specs if not s.local.exists()]
            if missing:
                manifest.note("kernels dropped from the derived copy: "
                              + ", ".join(str(s.local) for s in missing))
            plan.specs = [s for s in plan.specs if s.local.exists()]
            stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            derived = K.write_derived_metakernel(
                plan, unique_path(Path(f"/tmp/compute_{stamp}.tm")))
            metakernel = derived
            dsk_used = str(args.dsk)
        cfg = GeometryConfig.from_metakernel(
            metakernel, surface=surface, purpose=purpose)
    except (FileNotFoundError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    try:
        cfg.load_kernels()
    except Exception as exc:                 # noqa: BLE001 - reported, exit 1
        print(f"error: loading kernels: {exc}", file=sys.stderr)
        return 1

    # ET conversion after the pool is loaded: a .lbl times file needs the
    # SCLK kernel to turn SPECTRUM_MET into ET.
    try:
        ets = times_to_et(times)
    except (ValueError, FileNotFoundError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    # one flat row dict per timestamp, the pipeline's input contract; the
    # integration time rides along when the times file carries INT_TIME
    # (seconds), for the SIS midpoint epoch.
    int_times = (times['INT_TIME'].to_numpy(dtype=float) * 0.05
                 if 'INT_TIME' in times.columns
                 else np.full(len(ets), np.nan))
    rows = [{'pid': i, 'et': float(et), 'int_time': float(it),
             'boresight': _boresight()}
            for i, (et, it) in enumerate(zip(ets, int_times))]
    from .fields import available_fields
    requested = args.fields or list(available_fields())
    try:
        plan = plan_fields(requested)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    size = resolve_chunk_size(args.chunk_size, len(rows), plan)
    manifest.set("fields", {"requested": requested,
                            "primitives": list(plan.primitives),
                            "columns": list(plan.columns),
                            "epoch": args.epoch})
    manifest.set("chunking", {"chunk_size": size, "n_chunks":
                              len(chunk_bounds(len(rows), size))})
    manifest.set("geometry", cfg.to_provenance())
    if dsk_used:
        manifest.set("dsk", dsk_used)

    # run through the executor switch; the pool initializer loads the kernels
    # in every worker (serial keeps the in-process path)
    from .pipeline import compute_chunk
    from .executors import run_chunks
    payload = {'config': cfg, 'rows': rows, 'plan': plan,
               'epoch': args.epoch}
    out_rows = []
    failures = []
    chunks = [(s, e, payload) for s, e in chunk_bounds(len(rows), size)]
    results = run_chunks(compute_chunk, chunks, executor=args.executor,
                         max_workers=args.max_workers, fail_fast=args.fail_fast)
    for res in results:
        if res.error:
            failures.append(f"chunk {res.pid_range[0]}-{res.pid_range[1]}: "
                            f"{res.error}")
            continue
        out_rows.extend(res.rows)
    if failures:
        manifest.note("chunk failures (rows nulled): " + "; ".join(failures))

    table = pd.DataFrame(out_rows)
    provenance = {'command': list(sys.argv), 'config': cfg.to_provenance(),
                  'fields': requested, 'git': __import__(
                      'msgmascsgeo.manifest', fromlist=['git_info']).git_info()}
    try:
        out_path = write_output(table, args.output, provenance)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    elapsed = round(_time.perf_counter() - t0, 3)
    manifest.set("output", {"path": str(out_path), "rows": len(table),
                            "hits": int(table['hit'].sum()) if len(table) else 0,
                            "elapsed_s": elapsed})
    mpath = manifest.write(args.manifest or unique_path(
        args.output.with_name(args.output.stem + ".manifest.json")))
    print(f"{len(table)} rows ({int(table['hit'].sum()) if len(table) else 0} "
          f"hits) -> {out_path}  [{elapsed}s, chunk_size={size}]")
    print(f"wrote {mpath}")
    if derived is not None:
        print(f"derived metakernel: {derived}")
    return 0


def _boresight():
    """The sensor boresight in the sensor frame; needs the FK in the pool."""
    import spiceypy
    sensor_id = spiceypy.bodn2c('MSGR_MASCS_VIRS')
    (_, _, bsight, _, _) = spiceypy.getfov(sensor_id, 20)
    return bsight / np.linalg.norm(bsight)


def _replay_manifest(args: argparse.Namespace) -> int:
    """Print the compute argv a manifest describes (ADR-011: replay)."""
    import json
    path = Path(args.times)          # --times doubles as the manifest path
    try:
        recorded = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        print(f"error: cannot read manifest {path}: {exc}", file=sys.stderr)
        return 1
    cli = recorded.get("cli", {})
    argv = recorded.get("command")
    if argv:
        print(" ".join(argv))
    else:
        print(f"error: manifest {path.name} records no command", file=sys.stderr)
        return 1
    return 0


def cmd_time_extract(args: argparse.Namespace) -> int:
    import time as _time

    import pandas as pd

    from .pds import PdsFormatError, read_label, iter_records

    if args.output.suffix.lower() not in (".parquet", ".csv"):
        print(f"error: --output must be .parquet or .csv, got "
              f"{args.output.name}", file=sys.stderr)
        return 1

    manifest = RunManifest()
    manifest.set_cli(args)
    manifest.update("kernels",
                    sclk=str(args.sclk) if args.sclk else None,
                    metakernel=str(args.metakernel) if args.metakernel else None)

    if args.metakernel or args.sclk:
        # ET needs the time base only; furnishing the full metakernel would also
        # load it here, which compute does again anyway. The SCLK (+ an LSK)
        # suffices for spectrum_et; a metakernel implies the whole pool.
        import spiceypy
        spiceypy.kclear()
        if args.metakernel:
            spiceypy.furnsh(str(args.metakernel))
        else:
            for kernel in args.sclk:
                spiceypy.furnsh(str(kernel))
        sclk_loaded = spiceypy.ktotal("ALL")
        if not sclk_loaded:
            print("error: no kernel loaded from --sclk/--metakernel",
                  file=sys.stderr)
            return 1
    else:
        sclk_loaded = 0
    manifest.set("kernels_loaded", sclk_loaded)

    t0 = _time.perf_counter()
    labels = sorted(args.root.rglob(args.glob))
    if not labels:
        print(f"error: no {args.glob} under {args.root}", file=sys.stderr)
        return 1

    frames = []
    per_file = {}
    for lbl_path in labels:
        try:
            label = read_label(lbl_path, args.label_dir)
            columns = _resolve_columns(label, args.columns)
            names = [c.name for c in columns]
            rows = list(iter_records(label, names))
        except (PdsFormatError, ValueError, OSError) as exc:
            # a broken label means the tree or the download is suspect:
            # abort loudly, write nothing (ADR-012 contract).
            print(f"error: {lbl_path}: {exc}", file=sys.stderr)
            return 1
        per_file[str(lbl_path.relative_to(args.root))] = len(rows)
        frame = pd.DataFrame(rows)
        frame.insert(0, "source_file", str(lbl_path.relative_to(args.root)))
        frame.insert(1, "row", range(len(rows)))
        frames.append(frame)

    table = pd.concat(frames, ignore_index=True)
    if sclk_loaded:
        import spiceypy
        from .spicefuncs import spectrum_et

        partition = 1
        et = [spectrum_et(m, s, partition=partition)
              for m, s in zip(table["SPECTRUM_MET"], table["SPECTRUM_SUBSECONDS"])]
        table["et"] = et
        manifest.note("et from spicefuncs.spectrum_et() (ms->us SCLK rule)")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.suffix.lower() == ".parquet":
        table.to_parquet(args.output, index=False)
    else:
        table.to_csv(args.output, index=False)

    manifest.set("labels", {
        "root": str(args.root), "glob": args.glob,
        "label_dir": str(args.label_dir) if args.label_dir else None,
        "files_matched": len(labels), "rows_total": len(table),
        "rows_per_file": per_file,
    })
    manifest.set("columns", {"requested": args.columns or [],
                             "elapsed_s": round(_time.perf_counter() - t0, 3)})
    path = manifest.write(args.manifest or unique_path(
        args.output.with_suffix(".manifest.json")))
    print(f"{len(table)} rows from {len(labels)} labels -> {args.output}")
    print(f"wrote {path}")
    if sclk_loaded:
        import spiceypy
        spiceypy.kclear()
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
