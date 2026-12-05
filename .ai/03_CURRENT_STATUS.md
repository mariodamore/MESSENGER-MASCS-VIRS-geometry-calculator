# Current Status

## NOW
- [ ] FOV reproduction: the original CDR pipeline's construction is FOUND (2026-12-04,
      second session): centre = bore(t0 + INT_TIME/2) with t0 from the CORRECTED SCLK
      time base (`SPECTRUM_SUBSECONDS` are milliseconds; MESSENGER SCLK field 2 is
      microseconds — the notebook's `MET + sub/1000` recipe silently truncated the
      subsecond tag, which produced both the ~0.33 km translation and the 4-row
      sawtooth). With the fix, the model hits all five delivered points to 0.149 km
      median on the bundled granule; the SIS construction is verbatim correct. Validated
      cross-epoch on nadir granules (orb 11198, ob4 14311). Off-nadir ob2/ob3 granules
      miss by thousands of km: the MASCS pivot-platform attitude is in NO mission CK
      (class-4 FIXED frame in the FK; `ckcov` -236620 = 0 s) — that kernel set must be
      found before those can be reproduced. See `.ai/UPDATE-FOV-REPRODUCTION.md`
      findings 4 and 6.
- [x] Project page (2026-12-05, DONE): ADR-009 human-approved → `Active`. `make page`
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
- [ ] Human review of the nine `Proposed` ADRs (ADR-001..008 dated 2026-12-04, ADR-010 dated
      2026-12-05; ADR-009 was approved and activated on 2026-12-05).
      ADR-001..007 are planning records, unverified. ADR-008 (kernel acquisition tool and run
      manifest) is already implemented and mostly verified; it needs approval to become
      `Active`, or it is code without a decision behind it.
- [ ] Blocked on one approval only: ADR-002 (verification harness) gates the rest of the plan,
      so approving it alone unblocks the next piece of work.
- [ ] ADR-008 is implemented and verified (34/34 kernel-tool checks, 43/43 checks on the
      bundled granule against the notebook's stored values); it still needs approval to
      become `Active`.

## NEXT
- [ ] Enable GitHub Pages (Settings → Pages → deploy from branch → `/docs`) and check the
      rendered page, code-cell expansion included.
- [ ] `MASCS_DSK=<mercury_m*.bds> make page` on the cluster: run B was published before the
      basemap and the swept hull existed, so the page needs one run of the merged notebook.
- [ ] Both notebooks execute clean (update_reproduction: 47 cells, 0 errors; SPICE_MASCS:
      both surface models, 0 errors). Each writes its own folder under
      `notebooks/output/` — they were both writing `summary.json` and clobbering each other.
- [ ] Approve or amend ADR-002, then build `tests/`: Tier-1 kernel-free tests first, since
      they run on this machine today.
- [ ] Capture the ADR-002 golden fixture. On the cluster, point
      `--metakernel` at `extras/mk_mod/*.tm` and `--kernels-dir` at the existing tree.
- [ ] ADR-003 field registry: the smallest change that unlocks both requested use cases
      (local-time-only table, geometry-only table).
- [ ] ADR-004 `read_pds()` — lift the fiona read (SPARE by prefix), the `spectrum_et`
      conversion and corner-index `[1,3,2,4]` out of the notebook cells into the package;
      the repaired notebooks show the working recipe.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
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
- Bug: `row_to_shape()` calls `rich.print()` and `ipdb.set_trace()` on its `KeyError` path with
  neither imported, so that branch raises `NameError` instead of reporting the bad row.
  Workaround: none — the path is unreachable in practice because the `KeyError` it handles is
  itself caused by the typo below. Removed by ADR-007. — Impact: medium
- Bug: `calculated_cols` contains `'tarang '` with a trailing space, so the angular-diameter
  column never matches and its `std_`/`mean_` statistics are silently absent from every output.
  Workaround: none. Removed by ADR-003. — Impact: medium
- Debt: no automated tests. `test_environment.py` only checks the Python major version, so the
  sole check on the science output is running the notebook by hand. ADR-002 addresses this.
  — Impact: high
- Debt: `requirements.txt` lists `osgeo` (a conda-forge GDAL artifact, not a PyPI name) and
  `msgmascsgeo` itself, so `pip install -r requirements.txt` cannot succeed. The working
  environment is the conda env `datascience` (spiceypy 8.0.2, dask + distributed, duckdb,
  geopandas, fiona, planetary_coverage 1.2.1). Addressed by ADR-007. — Impact: medium
- Debt: ADR-007 verifies deleting `geometry_intersect()` with a repo-wide grep, but
  `spicefuncs.sis_footprint()` (added 2026-12-04) and `notebooks/SPICE_MASCS.py` now call it
  too, so that check must be extended when ADR-007 lands. — Impact: medium

_Last updated: 2026-12-05 @ f9e2a9b_
