# Current Status

## NOW
- [x] ADR-012 `Active` (2026-12-06, human-approved; all Verification checks run except
      the `compute` end-to-end one, deferred to ADR-011): `msgmascsgeo/pds.py` shared
      PDS3 reader; `lbl-inspect` and `time-extract` CLI verbs; granule ET exact.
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
- [ ] Human review of the nine `Proposed` ADRs (ADR-001..008 dated 2026-12-04,
      ADR-010 dated 2026-12-05, ADR-011 dated 2026-12-06). ADR-009, ADR-012 and ADR-013
      are `Active` (012 and 013 human-approved and verified 2026-12-06).
      ADR-001..007 are planning records, unverified. ADR-008 (kernel acquisition tool and run
      manifest) is already implemented and mostly verified; it needs approval to become
      `Active`, or it is code without a decision behind it.
- [ ] Blocked on one approval only: ADR-002 (verification harness) gates the rest of the plan,
      so approving it alone unblocks the next piece of work.
- [ ] ADR-008 is implemented and verified (kernel-tool and granule checks); it needs
      approval to become `Active`.

## NEXT
- [ ] Enable GitHub Pages (Settings → Pages → deploy from branch → `/docs`).
- [ ] `MASCS_DSK=<mercury_m*.bds> make page` on the cluster: the page needs one run of the
      merged notebook (section-7 figure and `.env` came after the last run). There, `.env`
      can carry `MASCS_DSK_TREE` (or `MASCS_DSK`) instead of the env var.
- [ ] Both notebooks execute clean (update_reproduction: 47 cells, 0 errors; SPICE_MASCS:
      both surface models, 0 errors). Each writes its own folder under `notebooks/output/`.
- [x] Test suite (2026-12-06): 33 tests. `make test` = 32 kernel-free/network-free
      (15 PDS reader, 13 kernel layer, 4 download-vs-local-mirror) + 1 opt-in NAIF
      canary (`make test-download`). Found and fixed a real bug: `_link_dir` left
      the short symlink dangling, breaking any write through it on a fresh machine.
      Details: `.ai/archive/2026-12-06-project-page.md`.
- [ ] Approve or amend ADR-002: Tier-2 golden-fixture tests still open; Tier-1 exists.
- [ ] Capture the ADR-002 golden fixture. On the cluster, point
      `--metakernel` at `extras/mk_mod/*.tm` and `--kernels-dir` at the existing tree.
- [ ] ADR-003 field registry: unlocks both requested use cases (local-time-only table,
      geometry-only table).
- [ ] ADR-004 `read_pds()` — lift the fiona read (SPARE by prefix), the `spectrum_et`
      conversion and corner-index `[1,3,2,4]` into the package.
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
- Bug (fixed by ADR-003/ADR-007, details in the archive): `row_to_shape()` KeyError path
  raises `NameError`; `calculated_cols` carries `'tarang '` with a trailing space so the
  angular-diameter statistics are silently absent. — Impact: medium
- Debt: no automated tests. `test_environment.py` only checks the Python major version, so the
  sole check on the science output is running the notebook by hand. ADR-002 addresses this.
  (First Tier-1 suite exists: `tests/test_pds_reader.py`, 15 tests, ADR-012.)
  — Impact: high
- Debt: `requirements.txt` lists `osgeo` (a conda-forge GDAL artifact, not a PyPI name) and
  `msgmascsgeo` itself, so `pip install -r requirements.txt` cannot succeed. The working
  environment is the conda env `datascience` (spiceypy 8.0.2, dask + distributed, duckdb,
  geopandas, fiona, planetary_coverage 1.2.1). Addressed by ADR-007. — Impact: medium
- Debt: ADR-007 verifies deleting `geometry_intersect()` with a repo-wide grep, but
  `spicefuncs.sis_footprint()` (added 2026-12-04) and `notebooks/SPICE_MASCS.py` now call it
  too, so that check must be extended when ADR-007 lands. — Impact: medium
- Debt: the docs render needs quarto + quartodoc, and quartodoc required a pydantic
  upgrade (2.8.2 → 2.12.5) in the `datascience` env to import at all. — Impact: low

_Last updated: 2026-12-06 @ f4e6e9c_
