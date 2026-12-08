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
- [ ] FOV reproduction: FOUND (2026-12-04):
      centre = bore(t0 + INT_TIME/2), t0 from the CORRECTED SCLK time base (ms→µs rule);
      model hits all five delivered points to 0.149 km median on the bundled granule.
      Validated cross-epoch on nadir granules. UPDATE 2026-12-08: the "missing attitude
      kernel" diagnosis was WRONG. ob2 (2013-02) reproduces with plain bus CKs
      (msgr_1302/1303) once the ET uses SCLK partition 2 (`scs2e(-236, '2/...')`,
      labels carry `SPACECRAFT_CLOCK_START_COUNT = "2/..."`): 314/314 boresight
      intercepts, deltas ~0.02–0.1 deg (1–4 km), same order as the 2011 reference.
      The old thousands-of-km miss was a partition-1 ET bug (2004-era epochs), not a
      missing CK. ob3 (2014-03): kernels fine, all rows intercept, but the DELIVERED
      geometry sits a rigid ~17 deg off the model (nadir AND boresight, no time shift
      reconciles it) — a producer-side issue in that DDR product, not ours. See
      `.ai/UPDATE-FOV-REPRODUCTION.md` findings 4 and 6; details archived in
      `.ai/archive/2026-12-06-project-page.md`.
- [x] Project page (2026-12-05, DONE): `make page` publishes `notebooks/SPICE_MASCS.ipynb`
      as `docs/index.html` (ADR-009). Both runs executed on the cluster volume; the figures
      draw on committed MDIS basemap cutouts and carry the swept-iFOV overlay. Details:
      `.ai/archive/2026-12-06-project-page.md`.
- [x] Quarto docs site (2026-12-06, ADR-013 `Active`, verified): `make docs` =
      notebook as `/index.ipynb` (gitignored) + quartodoc + quarto render; the notebook
      page plus `cli.html` and 14 reference pages. ADR-009 amended (rendering only).
      Rebuilt 2026-12-08 (cli `compute` section, `--label-dir`; section-7 figure out).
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
      Archived 2026-12-08: pre-2026-12-06 NOW/NEXT detail →
      `.ai/archive/2026-12-07-03_CURRENT_STATUS.md`.

## NEXT
- [ ] Enable GitHub Pages (Settings → Pages → deploy from branch → `/docs`).
- [ ] Push `main` (everything through 2026-12-08 is local: fixes, golden fixture,
      executed notebook, rebuilt page with the section-7 figure, approved ADRs).
- [x] Both notebooks execute clean (2026-12-06/07); test suite 95 tests;
      golden fixture `tests/golden/golden_orb_11224.json` + `tests/test_golden.py`
      (regenerate with `MSGMASCSGEO_REGENERATE_GOLDEN=1`); ADR-003 field registry;
      ADR-004 `read_pds()`; ob2/ob3 partition-2 fixtures `tests/test_fixture_ob2_ob3.py`.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Fixed 2026-12-07/08, all verified on the real volume / real tree (details in the
  2026-12-08 archive): (1) `fetch-kernels` cwd-relative defaults → anchored to
  `REPO_ROOT`; (2) NIR DDR labels needed a symlink shadow tree for the central
  `messmas_2001/label/` .fmt files → `--label-dir` on `lbl-inspect`/`time-extract`/
  `compute` (`read_label(label_dir=)`, searched first), shadow tree no longer needed
  for reads; (3) docs rebuilt 2026-12-08: cli.qmd gained the missing `compute` verb
  section and the `--label-dir` options; page re-rendered from the 2026-12-07 cluster
  notebook (section-7 figure now published; render needs
  `QUARTO_SHARE_PATH=<env>/share/quarto` in this conda, see the NOW gotcha).
- Trap (2026-12-06): the loader is in each notebook's setup cell, not in `msgmascsgeo` —
  the library keeps taking paths at runtime; do not move the loading there.
- RESOLVED (2026-12-08, supersedes the 2026-12-04 blocker): ob2/ob3 "thousands of km"
  misses were the partition-1 SCLK ET bug; no MASCS pivot-attitude kernel was ever
  missing (verified: the whole `messsp_1000` archive carries only bus, panel and MDIS
  pivot frames). ob2 now reproduces to ~0.1 deg with bus CKs + partition 2; ob3's
  residual ~17 deg offset is in the DELIVERED product (rigid, both nadir and boresight,
  no dt reconciles it) — flagged to the data provider. Regression fixtures:
  `tests/test_fixture_ob2_ob3.py` on the new `messmas_2001` excerpt (ob2 + ob3
  granules, 4.0 MB) under `data/raw/test`. — Impact: resolved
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
- Bug (fixed: the pre-0.2.0 the row-shape function was removed by ADR-003/ADR-007; details
  in the archive): its KeyError path raised `NameError`; its column list carried
  `'tarang '` with a trailing space so the angular-diameter statistics were silently
  absent. — Impact: medium (historical)
- Debt: `requirements.txt` lists `osgeo` (a conda-forge GDAL artifact, not a PyPI name) and
  `msgmascsgeo` itself, so `pip install -r requirements.txt` cannot succeed. The working
  environment is the conda env `datascience` (spiceypy 8.0.2, dask + distributed, duckdb,
  geopandas, fiona, planetary_coverage 1.2.1). Addressed by ADR-007. — Impact: medium
- Debt: the docs render needs quarto + quartodoc, and quartodoc required a pydantic
  upgrade (2.8.2 → 2.12.5) in the `datascience` env to import at all. — Impact: low

_Last updated: 2026-12-08 @ 4054ad8_
