# Archive of 03_CURRENT_STATUS.md (archived 2026-12-07)

      to float, dask futures keyed by chunk start instead of the pid pair, dask
      workers never furnishing the pool. Env note: the complete stack lives in conda
      env `mertis` (spiceypy 8.3.0/CSPICE N0067) — `datascience` lacks spiceypy,
      `mybase` lacks the geo stack. Machine `.env` was the untouched template; real
      paths written into it 2026-12-07 (`.env.example` restored).
- [x] All thirteen ADRs `Active` and human-approved (2026-12-07): the six pending
      flips (ADR-003/004/005/006/007/011) approved together; approval stamped in each
      ADR's Verification section and the index rows updated. No `Proposed` remains.
- [x] Project page rebuilt with the DTM figure (2026-12-07): `make page` on the
      cluster volume, run A (ELLIPSOID) + run B (DSK, mercury_m005) both in the
      published page. Gotcha documented: the conda quarto package's `bin/quarto`
      computes the share dir as `../share` and the tools as `bin/tools/x86_64/*` —
      neither matches the conda layout; render needs
      `QUARTO_SHARE_PATH=<env>/share/quarto` plus tool symlinks, and the Makefile's
      `-quarto render` was silently swallowing this failure.
- [x] ADR-012 `Active` (2026-12-06, human-approved; all Verification checks run except
      the `compute` end-to-end one, deferred to ADR-011): `msgmascsgeo/pds.py` shared
      PDS3 reader; `lbl-inspect` and `time-extract` CLI verbs; granule ET exact.
      (That last check ran 2026-12-07, see Tier-2 above.)
- [ ] FOV reproduction: the original CDR pipeline's construction is FOUND (2026-12-04):
      centre = bore(t0 + INT_TIME/2), t0 from the CORRECTED SCLK time base (ms→µs rule);
      model hits all five delivered points to 0.149 km median on the bundled granule.
      Validated cross-epoch on nadir granules. Off-nadir ob2/ob3 granules miss by
      thousands of km: the MASCS pivot-platform attitude is in NO mission CK — that
      kernel set must be found first. See `.ai/UPDATE-FOV-REPRODUCTION.md` findings
      4 and 6; details archived in `.ai/archive/2026-12-06-project-page.md`.
- [x] Project page (2026-12-05, DONE): `make page` publishes `notebooks/SPICE_MASCS.ipynb`
      as `docs/index.html` (ADR-009). Both runs executed on the cluster volume; the figures
      draw on committed MDIS basemap cutouts and carry the swept-iFOV overlay. Details:
      `.ai/archive/2026-12-06-project-page.md`.
- [x] Quarto docs site (2026-12-06, ADR-013 `Active`, verified): `make docs` =
      notebook as `/index.ipynb` (gitignored) + quartodoc + quarto render; the notebook
      page plus `cli.html` and 14 reference pages. ADR-009 amended (rendering only).
- [x] Section 7 archive-vs-model figure (2026-12-06, code done, page not rebuilt):
      Archived/Model(no DTM)/Model(DTM) vs latitude; no archived ltime (PDS omits it).
      Publishing needs `MASCS_DSK=<mercury_m*.bds> make page` on the cluster.
- [x] Machine paths out of the notebooks (2026-12-06): repo-root `.env` (gitignored)
      via a stdlib loader in each setup cell; msgmascsgeo untouched.
- [x] ADR-003..007 and ADR-011 implemented (2026-12-06): field registry, typed config,
      chunked execution, GeoParquet store, `compute` CLI, and the 0.2.0 API break
      (functions deleted, notebooks migrated, grep clean). All flipped `Active` with
      kernel-free Verification executed; human approval of the flips pending. Tier-2
      remainder: DONE 2026-12-07 (see NOW).
- [x] ADR-001/002/008/010 are `Active` as of 2026-12-06 (001 and 002 amended to the
      implemented reality before activation; 002's Tier-2 golden checks executed
      2026-12-07).

## NEXT
- [ ] Enable GitHub Pages (Settings → Pages → deploy from branch → `/docs`).
- [ ] Push `main` (everything through 2026-12-07 is local: fixes, golden fixture,
      executed notebook, rebuilt page, approved ADRs).
- [x] Both notebooks execute clean (update_reproduction: 47 cells, 0 errors,
      2026-12-06; SPICE_MASCS: 31 cells, 0 errors, both surface models, 2026-12-07).
      Each writes its own folder under `notebooks/output/`.
- [x] Test suite (2026-12-07): 85 tests — 84 pass with kernels (`make test` + the
      4 Tier-2 golden tests in `tests/test_golden.py`), 82 pass with 2 loud skips on a
      kernel-less path, 1 opt-in NAIF canary (`make test-download`). The golden
      fixture capture found and fixed five real bugs (see NOW).
- [x] Capture the ADR-002 Tier-2 golden fixture (2026-12-07, DONE):
      `tests/golden/golden_orb_11224.json` + `tests/test_golden.py`. Regenerate
      deliberately with `MSGMASCSGEO_REGENERATE_GOLDEN=1 pytest tests/test_golden.py`
      in the same commit as the numbers change.
- [x] ADR-003 field registry (2026-12-06): `fields.plan_fields`/`evaluate_fields`.
- [x] ADR-004 `read_pds()` (2026-12-06): `input.read_pds`, INT_TIME from the data.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Trap (2026-12-06): the loader is in each notebook's setup cell, not in `msgmascsgeo` —
  the library keeps taking paths at runtime; do not move the loading there.
- Blocker (re-verified 2026-12-04 with a position test, not just corner order): off-nadir
  ob2/ob3 granules cannot be reproduced — the delivered geometry is thousands of km from
  anything the bus-fixed MASCS frame can produce, while parked-platform ob4 (2014)
  reproduces to 0.58–0.63 km with the same recipe. The ob2 LBL lists only standard bus
  CKs; a MASCS pivot-attitude kernel from outside `messsp_1000` is required. See
  `.ai/UPDATE-FOV-REPRODUCTION.md` next-step 5 and
  `.ai/archive/2026-12-04-sign-test-scripts/ob2_position_check.py`. — Impact: high
- Trap: the fiona/ogr PDS reader **silently drops** the trailing wide columns
  (`TARGET_LATITUDE_SET`, `TARGET_LONGITUDE_SET`) on the recovered `messmas_2001`
  granules — reads return 23 columns with no error. — Impact: high
- Trap: the `virsvd.fmt` shipped in the recovered granule directories carries wrong
  `START_BYTE` values (the parse then wants 5 243 418 bytes per 10 458-byte row). Use the
  fixed offsets in the archived reader (`sign_test_granules.py`,
  `ob2_position_check.py`): `TARGET_LATITUDE_SET=(10311, 40, '>f8')`,
  `TARGET_LONGITUDE_SET=(10351, 40, '>f8')`. — Impact: high
- Debt (dev machine only): the DSK terrain model is the one kernel absent here, so run B
  executes only on the cluster volume, where `find_dsk()` reaches it through a symlink; the
  notebook prints the skip and runs the ellipsoid. The other 17 kernels of the subset (LSK,
  PCK, SCLK, FK, IK, SPK, CK, 917 MB) are fetched and verified loading. Clone the ESA tree
  with `data/raw/spice_kernels/clone_ESA_DSK.sh` or set `MASCS_DSK`. — Impact: medium
- Fact: the delivered `TARGET_*_SET` footprint is the FOV swept over INT_TIME, not the
  instantaneous iFOV, and its c1/c2 order matches the SIS labels (sign test re-run
  2026-12-04 on 52 server granules: c1 ahead 18343/18396; the earlier "exchanged"
  reading was inverted — same counts, opposite conclusion). Five points draw a diamond, and
  the diamond covers 58% of the swept union (median 1.90 vs 3.28 km²) — same centre, extents
  and bounding box, minus the corners. Full analysis and next
  steps: `.ai/UPDATE-FOV-REPRODUCTION.md`. — Impact: high
- Fact: the CDR's `SPECTRUM_UTC_TIME` has 1-second resolution, so `utc2et` of it and
  `scs2e` of `SPECTRUM_MET` differ by up to 1 s on this granule. After that quantisation
  the two agree to ~1 ms with no drift. Use MET; the UTC field is for humans. — Impact: low
- Trap (found 2026-12-04): MESSENGER SCLK field 2 is **microseconds**
  (`SCLK01_MODULI = (2^28, 1e6)` in `messenger_2548.tsc`), but `SPECTRUM_SUBSECONDS`
  is milliseconds (per `virsvd.fmt`). The SCLK string must be
  `'1/MET.{ms*1000:06d}'`; writing `MET + ms/1000` after the decimal point silently
  truncates the tag to <= 1 ms. This units bug caused the phantom "half-sweep
  translation" and the 4-row sawtooth in the FOV reproduction. — Impact: high
- Trap: SPICE truncates a `KERNELS_TO_LOAD` path at about 80 characters in a text metakernel,
  far below the documented 255, and this repo's kernel paths are 159. `msgmascsgeo/kernels.py`
  enforces `SPICE_PATH_LIMIT = 80` by creating a short symlink; anything else that writes a
  metakernel must do the same or fail confusingly (`SpiceNOSUCHFILE` naming a cut-off path).
  Measured on CSPICE N0067 / spiceypy 8.0.2. — Impact: medium
- Bug (fixed: the pre-0.2.0 the row-shape function was removed by ADR-003/ADR-007; details
  in the archive): its KeyError path raised `NameError`; its column list carried
  `'tarang '` with a trailing space so the angular-diameter statistics were silently
  absent. — Impact: medium (historical)
- Debt: no automated tests. `test_environment.py` only checks the Python major version, so the
  sole check on the science output is running the notebook by hand. ADR-002 addresses this.
  (First Tier-1 suite exists: `tests/test_pds_reader.py`, 15 tests, ADR-012.)
  — Impact: high
- Debt: `requirements.txt` lists `osgeo` (a conda-forge GDAL artifact, not a PyPI name) and
  `msgmascsgeo` itself, so `pip install -r requirements.txt` cannot succeed. The working
  environment is the conda env `datascience` (spiceypy 8.0.2, dask + distributed, duckdb,
  geopandas, fiona, planetary_coverage 1.2.1). Addressed by ADR-007. — Impact: medium
- Debt (closed): the ADR-007 grep check was extended to all 13 call sites and the
  removal commit landed; `sis_footprint()` now drives the ADR-003 registry. — Impact: none
- Debt: the docs render needs quarto + quartodoc, and quartodoc required a pydantic
  upgrade (2.8.2 → 2.12.5) in the `datascience` env to import at all. — Impact: low

_Last updated: 2026-12-07 @ 6702603_

## Appended 2026-12-08 (trimmed from 03_CURRENT_STATUS to restore the 120-line cap)

- FOV reproduction detail: the original CDR pipeline's construction is FOUND (2026-12-04):
  centre = bore(t0 + INT_TIME/2), t0 from the CORRECTED SCLK time base (ms→µs rule);
  model hits all five delivered points to 0.149 km median on the bundled granule.
  Validated cross-epoch on nadir granules. Off-nadir ob2/ob3 granules miss by
  thousands of km: the MASCS pivot-platform attitude is in NO mission CK — that
  kernel set must be found first. See `.ai/UPDATE-FOV-REPRODUCTION.md` findings
  4 and 6; details archived in `.ai/archive/2026-12-06-project-page.md`.
- Notebooks: update_reproduction 47 cells / 0 errors (2026-12-06); SPICE_MASCS
  31 cells / 0 errors, both surface models (2026-12-07). Each writes its own
  folder under `notebooks/output/`.
- Test suite detail (2026-12-07): 84 pass with kernels (`make test` + the 4 Tier-2
  golden tests in `tests/test_golden.py`), 82 pass with 2 loud skips on a kernel-less
  path, 1 opt-in NAIF canary (`make test-download`). The golden fixture capture found
  and fixed five real bugs (see NOW of that date).
- ADR-003 field registry (2026-12-06): `fields.plan_fields`/`evaluate_fields`.

## Appended 2026-12-08, second trim (cap maintenance)

- Fixed (2026-12-07): the `fetch-kernels` defaults in `msgmascsgeo/kernels.py` were
  cwd-relative (`DEFAULT_METAKERNEL`, `default_kernels_dir()`); both now resolve
  against `REPO_ROOT = Path(__file__).resolve().parents[1]`, so the CLI behaves
  identically from any cwd under the editable install. No ADR — behaviour-preserving
  where the old default was already correct (invocation from the repo root).
- Fixed (2026-12-08): the recovered DDR tree stores its `.fmt` files centrally in
  `messmas_2001/label/`, so NIR DDR labels (`VIRSND.FMT`) failed to read without a
  symlink shadow tree. `read_label()`/`_find_structure()` now take an optional
  `label_dir` (searched first); `--label-dir` added to `lbl-inspect`, `time-extract`
  and `compute` (via `read_times`); recorded in the time-extract manifest. Verified
  on the real volume: `virsnd_orb_11198_002612.lbl` reads with
  `--label-dir .../messmas_2001/label` and still fails loudly without it. The shadow
  tree workaround is no longer needed for reads.
