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
- [ ] Human review of the eight `Proposed` ADRs (ADR-001..008, all dated 2026-12-04).
      ADR-001..007 are planning records, unverified. ADR-008 (kernel acquisition tool and run
      manifest) is already implemented and mostly verified; it needs approval to become
      `Active`, or it is code without a decision behind it.
- [ ] Blocked on one approval only: ADR-002 (verification harness) gates the rest of the plan,
      so approving it alone unblocks the next piece of work.
- [ ] ADR-008 is implemented and verified (34/34 kernel-tool checks, 43/43 checks on the
      bundled granule against the notebook's stored values); it still needs approval to
      become `Active`.

## NEXT
- [ ] Both notebooks execute clean with the `mertis` env (update_reproduction: 47 cells,
      0 errors; SPICE_MASCS: 56 cells, 0 errors); executed artefacts are in
      `notebooks/output/`. Next: human review of the reproduction numbers and the ADRs below.
- [ ] Approve or amend ADR-002, then build `tests/`: Tier-1 kernel-free tests first, since
      they run on this machine today.
- [ ] Get the DSK terrain model onto a path the tool can use: clone the ESA tree with
      `data/raw/spice_kernels/clone_ESA_DSK.sh`, or point `--dsk` at the cluster copy.
      Everything else the metakernel lists is now in place locally.
- [ ] Capture the ADR-002 golden fixture once the above is complete. On the cluster, point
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
- Blocker: the DSK terrain model is the one kernel not on this machine, so `sincpt` with
  `DSK/UNPRIORITIZED/SURFACES` — the surface method the DTM constraint requires — still cannot
  run. The other 17 kernels of the subset (LSK, PCK, SCLK, FK, IK, SPK, CK, 917 MB) are fetched
  and verified loading. The model is on the cluster under `/lro3/mess_damo/messsp_1000/`, and
  the ESA tree can be cloned with `data/raw/spice_kernels/clone_ESA_DSK.sh`. — Impact: high
- Trap: `spiceypy.getfov()` returns `(shape, frame_name, bsight, frame_id, vectors)` in
  spiceypy 8; the notebooks unpacked it as `(shape, sensor_frame, bsight, vectors, bounds)`.
  Index 1 is the frame *name*, not the id; it worked only because `pxform` accepts a name.
  FIXED 2026-12-04 in both notebooks; ADR-004 must still pin this down when the FOV read
  moves into the package. — Impact: medium
- Trap: `notebooks/SPICE_MASCS.py` dropped `SPARE_1..SPARE_5` by name (KeyError on granules
  without `SPARE_1`) and globbed `*tm` for the metakernel. FIXED 2026-12-04: columns are
  dropped by prefix and one explicit DSK-free metakernel
  (`/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_v10.tm`) is loaded; per-row ET
  comes from `spicefuncs.spectrum_et`. Notebook executes clean (56 cells, 0 errors).
  `read_pds()` (ADR-004) must keep both behaviours. — Impact: high
- Fact: the delivered `TARGET_*_SET` footprint is the FOV swept over INT_TIME, not the
  instantaneous iFOV, and its c1/c2 order matches the SIS labels (sign test re-run
  2026-12-04 on 52 server granules: c1 ahead 18343/18396; the earlier "exchanged"
  reading was inverted — same counts, opposite conclusion). Full analysis and next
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
- Debt: `notebooks/SPICE_MASCS.py` still contains the old manual setup — the
  `/tmp/spice_kernels_messenger` symlink cell and the bundled NAIF metakernel (which needs the
  unfetchable m002 DSK) remain alongside the working explicit metakernel path. ADR-007 removes
  the notebook setup in favour of `msgmascsgeo fetch-kernels`. — Impact: low
- Debt: `docs/` is the untouched cookiecutter Sphinx skeleton; `README.md` is the only
  documentation. — Impact: low

_Last updated: 2026-12-04 @ 0e565bc_
