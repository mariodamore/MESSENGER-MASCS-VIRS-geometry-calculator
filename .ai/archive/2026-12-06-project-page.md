# Archived 2026-12-06 — project page (from 03_CURRENT_STATUS, over-cap trim)

- Project page (2026-12-05, DONE): ADR-009 human-approved → `Active`. `make page`
  (= `page-sync` jupytext → `page-run` execute → `page-html` render) publishes
  `notebooks/SPICE_MASCS.ipynb` as `docs/index.html`, code cells collapsed by default via
  the `collapsible` nbconvert template (inline CSS/JS, no dependency); Jekyll off through
  `docs/.nojekyll`, which the target re-creates. The Sphinx skeleton is gone. Both runs
  executed on the cluster volume: ELLIPSOID reproduction 0.145–0.152 km median per
  delivered point, DSK run B centre shift mean 0.286 km / max 1.63 km. The figures draw
  on committed MDIS basemap cutouts (`data/processed/mdis_basemap/`, 537 KB, ADR-010) and
  carry the swept-iFOV overlay. Cluster discovery traps: `Path.rglob` and `os.walk` come
  back empty from a volume root (glob works), and the 86-char DSK path is shortened
  through a `/tmp` symlink — `_apply_dsk_override` no longer resolves it.

## Archived 2026-12-06 — over-cap trim from 03_CURRENT_STATUS KNOWN_ISSUES

- Bug: `row_to_shape()` calls `rich.print()` and `ipdb.set_trace()` on its `KeyError` path with
  neither imported, so that branch raises `NameError` instead of reporting the bad row.
  Workaround: none — the path is unreachable in practice because the `KeyError` it handles is
  itself caused by the typo below. Removed by ADR-007. — Impact: medium
- Bug: `calculated_cols` contains `'tarang '` with a trailing space, so the angular-diameter
  column never matches and its `std_`/`mean_` statistics are silently absent from every output.
  Workaround: none. Removed by ADR-003. — Impact: medium

## Archived 2026-12-06 — FOV reproduction detail (from 03_CURRENT_STATUS, over-cap trim)

- FOV reproduction (2026-12-04, second session): centre = bore(t0 + INT_TIME/2) with t0
  from the CORRECTED SCLK time base (`SPECTRUM_SUBSECONDS` are milliseconds; MESSENGER
  SCLK field 2 is microseconds — the notebook's `MET + sub/1000` recipe silently truncated
  the subsecond tag, which produced both the ~0.33 km translation and the 4-row sawtooth).
  With the fix, the model hits all five delivered points to 0.149 km median on the bundled
  granule; the SIS construction is verbatim correct. Validated cross-epoch on nadir
  granules (orb 11198, ob4 14311). Off-nadir ob2/ob3 granules miss by thousands of km:
  the MASCS pivot-platform attitude is in NO mission CK (class-4 FIXED frame in the FK;
  `ckcov` -236620 = 0 s) — that kernel set must be found before those can be reproduced.
  See `.ai/UPDATE-FOV-REPRODUCTION.md` findings 4 and 6.

## Archived 2026-12-06 — detail trims from 03_CURRENT_STATUS (cap)

### ADR-012 implementation (full note)
`msgmascsgeo/pds.py` is the shared PDS3 fixed-width reader (own parser, not fiona/ogr;
validates START_BYTE layout, catches the known-bad `virsvd.fmt`; case-insensitive
structure/data lookup for the MASCS volumes). `lbl-inspect` (schema/sample to stdout,
table|json|csv) and `time-extract` (tree walk → Parquet/CSV, kernel-free by default,
`--sclk` adds `et`) are wired into the CLI. 15 Tier-1 tests in `tests/test_pds_reader.py`
(first tests in the repo); granule check: 421 rows, et matches `spectrum_et` exactly, row0
equals the notebook formula. Two bugs found and fixed during verification: numpy subarray
dtype padding broke record decoding (per-column offset decode instead), and
`furnsh(str(list))` silently loaded nothing (loop over `--sclk`, plus a ktotal guard).

### Section 7 archive-vs-model figure (full note)
New notebook cell plots incidence, emission, phase and local solar time against latitude,
overplotting Archived (no DTM) = the delivered centre-only angles, Model (no DTM) = the
ellipsoid run, and Model (DTM) = run B, lines with dot markers via `Series.plot`. The
archived series carries no local solar time (the PDS does not deliver it), so that panel
shows the two models, which agree. Degenerates to Archived vs Model (no DTM) without the
DSK. Tested standalone against the saved outputs; publishing needs
`MASCS_DSK=<mercury_m*.bds> make page` on the cluster.

### .env machine paths (full note)
Both notebooks read a repo-root `.env` (gitignored) at setup via a small stdlib loader —
process environment wins, so `MASCS_DSK=... make page` on the cluster is unchanged.
Variables: `MASCS_KERNEL_ROOT`, `MASCS_DSK`, `MASCS_DSK_TREE`; `.env.example` documents
them. msgmascsgeo untouched (paths at runtime, by design). Loader tested standalone;
notebooks not re-executed.

## Archived 2026-12-06 — detail trims from 03_CURRENT_STATUS (cap, tests round)

### ADR-012 granule check (full note)
Kernel tier: on the bundled granule with `--sclk messenger_2548.tsc`, 421 rows, et[0]
= 366457271.9581109 = the notebook-pool spectrum_et value, diff 0.0; monotonic,
median step 1.25 s. The default (all-columns) parquet write fails on the vector
column IOF_SPECTRUM_DATA (pyarrow rejects byte-swapped object arrays) — select
scalar columns with `--columns`.

### test_kernels.py fixture note
pytest tmp_path entries are ~60 characters on their own, which already brushes
SPICE_PATH_LIMIT once a relative kernel path is appended; the kernel-layer fixtures
build their trees under a fixed short root `/tmp/msgmascsgeo_test_kernels`, like
the CLI's own /tmp symlink trick does. `--only` never filters the DSK entry (a
local terrain model is never a download target).

## Archived 2026-12-06 — download tests and the dangling-symlink bug (full note)

The download tests (`tests/test_kernels_download.py`) exercise the real
`download()` path — planetary_coverage's wget, the URL mapping built by
`build_specs`, skip-existing behaviour — against a minimal local HTTP mirror:
three real kernel files (LSK, SCLK, PCK, kilobytes, LSK/SCLK content loadable
by spiceypy) served from an ephemeral localhost port whose layout mirrors the
metakernel's `$KERNELS` tree. Coverage: fetch-all-missing with sha256 content
check, skip-when-present, one-file-deleted-between-plan-and-download, 404 →
KernelToolError naming URL and path, and `verify_metakernel` passing on the
fetched tree.

**Bug found**: `_link_dir` created the short symlink (`/tmp/msgmascsgeo_kernels`)
without creating its target directory. Any subsequent `mkdir(parents=True)`
*through* the link — e.g. wget creating `<link>/lsk/` — failed with
`FileExistsError` on the link itself, because `os.mkdir` hits the dangling
symlink instead of traversing it. The local 917 MB kernel tree had always
pre-existed, so the CLI worked here and would have failed on a fresh machine.
Fix: `_link_dir` creates the target (`target.mkdir(parents=True, exist_ok=True)`)
before symlinking. The opt-in NAIF canary (real fetch of LSK/PCK/SCLK, a few
hundred KB, `KPL/` magic checked) reproduced the failure before the fix and
passes after.

`force=True` semantics recorded: `download()` only ever fetches entries that
were missing when `build_specs` ran (`todo = plan.missing`); an existing file
is never re-fetched through this API.

Make targets: `make test` = 32 kernel-free/network-free tests (`-m "not
download"`); `make test-download` = those plus the 5 download tests (4 local
mirror + 1 NAIF canary), needs network.
