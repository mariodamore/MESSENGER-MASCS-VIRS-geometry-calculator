# Current Status

## NOW
- [ ] FOV reproduction: the delivered CDR footprint is reproduced and understood
      (swept hull + half-sweep offset; delivered c1/c2 exchanged vs the SIS). See
      `.ai/UPDATE-FOV-REPRODUCTION.md`. Next: cross-orbit swap confirmation on the
      server granules, then the library-contract decision (SIS labels vs delivered
      order) — needs human input.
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
- [ ] Approve or amend ADR-002, then build `tests/`: Tier-1 kernel-free tests first, since
      they run on this machine today.
- [ ] Get the DSK terrain model onto a path the tool can use: clone the ESA tree with
      `data/raw/spice_kernels/clone_ESA_DSK.sh`, or point `--dsk` at the cluster copy.
      Everything else the metakernel lists is now in place locally.
- [ ] Capture the ADR-002 golden fixture once the above is complete. On the cluster, point
      `--metakernel` at `extras/mk_mod/*.tm` and `--kernels-dir` at the existing tree.
- [ ] ADR-003 field registry: the smallest change that unlocks both requested use cases
      (local-time-only table, geometry-only table).
- [ ] ADR-004 `read_pds()` — lift the fiona read, `scs2e` conversion and corner-index `[1,3,2,4]`
      out of the notebook cells into the package.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Blocker: the DSK terrain model is the one kernel not on this machine, so `sincpt` with
  `DSK/UNPRIORITIZED/SURFACES` — the surface method the DTM constraint requires — still cannot
  run. The other 17 kernels of the subset (LSK, PCK, SCLK, FK, IK, SPK, CK, 917 MB) are fetched
  and verified loading. The model is on the cluster under `/lro3/mess_damo/messsp_1000/`, and
  the ESA tree can be cloned with `data/raw/spice_kernels/clone_ESA_DSK.sh`. — Impact: high
- Trap: `spiceypy.getfov()` returns `(shape, frame_name, bsight, frame_id, vectors)` in
  spiceypy 8, but `notebooks/SPICE_MASCS.py` unpacks it as `(shape, sensor_frame, bsight,
  vectors, bounds)`. Index 1 is the frame *name*, not the id; it works only because `pxform`
  accepts a name. ADR-004 must pin this down when the FOV read moves into the package.
  — Impact: medium
- Trap: `notebooks/SPICE_MASCS.py` drops `SPARE_1..SPARE_5` by name, but this granule
  has no `SPARE_1` — the read raises `KeyError` on the current code. It also globs `*tm`
  in the kernel directory, so a derived metakernel appearing there would be picked up
  non-deterministically. `read_pds()` (ADR-004) must select columns that exist and take
  one explicit metakernel path. — Impact: high
- Fact: the delivered `TARGET_*_SET` footprint is the FOV swept over INT_TIME, not the
  instantaneous iFOV, and its c1/c2 are exchanged relative to the SIS labels (sign test,
  419/420 rows). Full analysis and next steps: `.ai/UPDATE-FOV-REPRODUCTION.md`.
  — Impact: high
- Fact: the CDR's `SPECTRUM_UTC_TIME` has 1-second resolution, so `utc2et` of it and
  `scs2e` of `SPECTRUM_MET` differ by up to 1 s on this granule. After that quantisation
  the two agree to ~1 ms with no drift. Use MET; the UTC field is for humans. — Impact: low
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
- Debt: `notebooks/SPICE_MASCS.py` still contains the old manual setup — it symlinks the ESA DSK
  tree into `messsp_1000` and points SPICE at `/tmp/spice_kernels_messenger`, both of which
  `msgmascsgeo fetch-kernels` now does. The notebook must load the metakernel the tool reports
  instead. Removed by ADR-007. — Impact: medium
- Debt: `docs/` is the untouched cookiecutter Sphinx skeleton; `README.md` is the only
  documentation. — Impact: low

_Last updated: 2026-12-04 @ 3c4e207_
