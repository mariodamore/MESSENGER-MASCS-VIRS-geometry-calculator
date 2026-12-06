# ADR-012: `msgmascsgeo time-extract` + `lbl-inspect` — reading PDS labels
- **Status:** Active
- **Date:** 2026-12-06
- **Scope:** `msgmascsgeo/*`, `tests/*`
- **Author:** session (with M. De Amore)

## Context

The geometry pipeline (ADR-011) takes a file of timestamps, but nothing produces
one. Today the only recipe for getting times out of MASCS/VIRS products lives in
the notebooks: read the granule with the GIS stack, parse `SPECTRUM_MET` +
`SPECTRUM_SUBSECONDS`, convert with `spicefuncs.spectrum_et()`. That couples two
jobs that have different needs — **reading PDS labels** and **computing
geometry** — and drags the whole kernel pool into what is otherwise a file walk.

Decoupling them gives a user with a tree of granules a one-line times table, and
gives `compute` a first-class input without either command knowing about the
other's internals:

```
msgmascsgeo time-extract --root data/raw/... --output times.parquet
msgmascsgeo compute      --times times.parquet --metakernel ... --output geo.parquet
```

This ADR owns the label walk and time extraction. It does not re-decide the
SCLK units rule (measured, recorded in `spicefuncs.spectrum_et()`: subseconds
are milliseconds, SCLK field 2 is microseconds), the field registry (ADR-003),
or the PDS input contract for geometry (ADR-004's `read_pds()`); where ADR-004
lands a shared reader, `time-extract` must use it rather than grow a second
parser.

## Decision

`msgmascsgeo time-extract` — walk a directory tree, read every PDS label,
write one times table.

### Interface

- `--root DIR` — the tree to walk, recursively (default `.`). Labels are found
  by `--glob` (default `*.lbl`).
- `--output PATH` — Parquet by extension (`.parquet`, required to be the default
  and the recommended form: typed columns, fast re-read by `compute`); `.csv`
  accepted when the user prefers it.
- `--columns NAME` — extra product columns to carry through, repeatable
  (e.g. `SPECTRUM_MET`, `SPECTRUM_SUBSECONDS`, `INT_TIME`, `DATA_QUALITY_INDEX`).
  Names are validated against each label's column definitions; an unknown name
  aborts with the list of what the label actually offers. Always present in the
  output: the resolved time (`et` or raw MET), `source_file` and `row` — the
  keys any downstream join or audit needs.
- `--metakernel PATH` or `--sclk PATH` — **optional**. Without one, the output
  carries the raw tags (`SPECTRUM_MET`, `SPECTRUM_SUBSECONDS`, UTC string) and
  no ET: the command is kernel-free by default, so it runs anywhere and fast.
  With one, an `et` column is added via `spicefuncs.spectrum_et()` (the
  milliseconds→microseconds rule is that function's job and stays there).

### Contract

- One output row per spectrum across all labels, in a **deterministic order**:
  sorted relative label path, then row index within the file. Re-running on the
  same tree must produce byte-identical row order.
- Labels are read through the PDS3 table definitions in the label itself
  (fixed-width binary records), **not** through the fiona/ogr GIS stack — that
  stack silently drops the trailing wide columns on some granules
  (KNOWN_ISSUES) and materialises geometry we do not need here. The geometry
  columns are never read by this command.
- A label that fails to parse aborts the run with its path in the error, before
  the output is written; there is no partial output. (Per-row tolerance like
  ADR-011's `hit=False` does not apply here: a broken label means the tree or
  the download is suspect, and silently skipping rows would hide it.)
- The `RunManifest` (ADR-008) is written beside the output: files walked, files
  matched, rows per file, columns requested, kernels loaded (if any). The
  output alone is not the record.
- No deduplication is performed; `source_file` + `row` is the composite key a
  user can dedup on. The manifest reports the row count per file so a
  re-downloaded tree is visible at a glance.

### Sibling command: `msgmascsgeo lbl-inspect`

Discovering what a label contains — which columns exist, their types, what the
data looks like — must not require reading source or running `time-extract` with
guessed `--columns` names. So the same decision adds a second, deliberately
thin subcommand:

- `msgmascsgeo lbl-inspect <lbl> [<lbl> ...]` — one or more labels (a glob is
  resolved by the shell); **stdout only, no `--output`**: this is a report for
  a human, not an artifact, and it writes nothing but the manifest-free terminal.
- Default view: the **schema** — per column, the name, data type, start byte,
  byte length, repeat count and units as the label defines them, plus the
  record length and row count. This is `ogrinfo -so` territory.
- `--columns NAME ...` restricts, with the same validation as `time-extract`
  (unknown name aborts listing the available ones).
- `--sample N` (default 0) prints the first N records as a table after the
  schema — `ogrinfo`'s default behaviour; enough to see content and formatting,
  never the whole file.
- `--format table|json|csv` — `table` (default) for reading, `json` for
  scripting, `csv` to hand the schema itself to a spreadsheet. Sample rows only
  in `table` and `csv`.
- Always kernel-free: no SPICE call, ever, including in sample rows (values are
  shown as stored; no conversion).

Why a second verb and not a `--schema`/`--sample` mode on `time-extract`:
`time-extract` has one job with one output contract (a times file, ordered,
manifested); an inspector's contract is the opposite — unstructured stdout, no
manifest, no ordering guarantee, no output file. Overloading one command would
make its help a manual and its manifest a lie (an inspection is not a run worth
recording). gdalinfo being separate from the GDAL translators is the same
boundary. The **reader underneath is the same implementation** — `lbl-inspect`
is a front end over exactly the PDS3 reader `time-extract` uses, so schema
information, column validation and the bad-`virsvd.fmt` guard exist once. The
intended workflow is `lbl-inspect` (discover) → `time-extract` (extract) →
`compute` (geometry).

### What this is not

- Not a general PDS table tool: it reads MASCS/VIRS time tags and the columns
  the user names, nothing more. Generic PDS products are out of scope.
- Not a geometry input validator: it does not check coverage against kernel
  spans (`spiceypy.ckcov`); `compute` handles misses per row.
- `lbl-inspect` is not a data exporter: `--sample` is capped and exists to
  preview, not to extract; bulk reading belongs to `time-extract`.

## Alternatives Considered

- **Fold into `compute --times <dir>`**: rejected — it makes one command do two
  jobs, forces kernel loading just to list times, and hides the label-walking
  from users who only want an inventory of a tree.
- **Standalone script** under `scripts/`: rejected for the same reasons as in
  ADR-011 — the manifest and CLI plumbing already exist.
- **Read labels through geopandas/fiona**: rejected — the known silent column
  drop on wide columns (messmas_2001 granules) is precisely what this command
  must not inherit, and the GIS stack is dead weight for fixed-width records.
- **Always emit ET** (require kernels unconditionally): rejected — it would
  couple the cheapest operation in the pipeline to the most expensive
  environment; MET + SCLK conversion is deterministic and can be run later,
  including by `compute` itself.

## Consequences

- Positive: `compute` gains its natural input without owning label parsing;
  users get a tree inventory for free; the notebooks can later switch their
  granule-reading cell to the same reader (feeds ADR-004); the two commands
  together cover "times in, geometry out" end to end from the shell.
- Negative: a second PDS-reading path exists until ADR-004's `read_pds()`
  unifies them — the ADR-007-style risk of duplicate logic; mitigated by making
  `time-extract` the caller of the shared reader as soon as it exists. The
  PDS3 fixed-width reader must be tested against the known-bad `virsvd.fmt`
  START_BYTE case (KNOWN_ISSUES), which the GIS stack never exposed.

## Resulting Specification

- `msgmascsgeo time-extract --root <dir> --output <parquet|csv> [--columns ...]
  [--metakernel <mk> | --sclk <sclk>]` must produce one row per spectrum,
  deterministically ordered, with `source_file` and `row` always present.
- `msgmascsgeo lbl-inspect <lbl> ... [--columns ...] [--sample N]
  [--format table|json|csv]` must print the label's schema (and at most N
  sample records) to stdout, write no file, and make no SPICE call.
- Both commands must resolve columns through one shared PDS3 reader: column
  validation, schema and the bad-`virsvd.fmt` guard exist in one implementation
  only.
- Without kernels, the output must contain no ET and the run must not require
  any SPICE kernel to succeed.
- With `--sclk`/`--metakernel`, the `et` column must equal
  `spicefuncs.spectrum_et()` for the same tags (the milliseconds→microseconds
  rule lives only there).
- Unknown `--columns` names must abort with the label's available names.
- Output must be directly consumable as ADR-011 `compute --times` input:
  `compute` must resolve the time from `et` when present, else from
  `SPECTRUM_MET` + `SPECTRUM_SUBSECONDS` via `spectrum_et()`.

## Verification

Human approval 2026-12-06; checks run 2026-12-06.

- [x] `msgmascsgeo time-extract --help` → exits 0, lists `--root`, `--output`,
      `--columns`, `--metakernel`, `--sclk`.
- [x] `msgmascsgeo lbl-inspect --help` → exits 0, lists `--columns`,
      `--sample`, `--format`.
- [x] Tier-1 (kernel-free): a synthetic two-label tree in `tests/data/`
      (one good label, one with two spectra) → `--output /tmp/t.parquet`
      contains 3 rows in path-then-row order, `source_file` and `row` correct,
      no ET column, and the command succeeds with no SPICE kernel loaded.
      (tests/test_pds_reader.py, 15 passed 2026-12-06)
- [x] Same tree, unknown column name → non-zero exit, error names the label's
      available columns.
- [x] Same tree, `--output /tmp/t.csv` → loads with `pandas.read_csv`, same
      rows.
- [x] `lbl-inspect <bundled granule>` → prints the schema table with
      `SPECTRUM_MET`, `SPECTRUM_SUBSECONDS`, `TARGET_LATITUDE_SET` among the
      columns; exits 0 with no kernel loaded. (3/3 names matched 2026-12-06)
- [x] `lbl-inspect <bundled granule> --columns SPECTRUM_MET --sample 3` →
      schema plus exactly 3 sample rows; `--format json` → parses as JSON
      (JSON is a list of per-label records; the granule record carries the 3
      sample rows).
- [x] Kernel tier: on the bundled granule with `--sclk messenger_2548.tsc`, the
      `et` column matches the notebook's stored `ET` values to < 1 ms
      (the ADR-008 granule check, transcribed). Run 2026-12-06: 421 rows, et[0]
      = 366457271.9581109 = the notebook-pool spectrum_et value, diff 0.0;
      monotonic, median step 1.25 s. Note: the default (all-columns) parquet
      write fails on the vector column IOF_SPECTRUM_DATA (pyarrow rejects
      byte-swapped object arrays) — select scalar columns with `--columns`.
- [ ] The output feeds `msgmascsgeo compute --times <that parquet>` end to end
      (row count preserved) — deferred to ADR-011's verification; not required
      for this ADR's `Active` status because `compute` does not exist yet.
- [x] Tier-1: the reader rejects the known-bad `virsvd.fmt` START_BYTE case
      loudly instead of returning garbage rows. (tests/test_pds_reader.py)
