# Current Status

## NOW
- [ ] Human review of the eight `Proposed` ADRs (ADR-001..008, all dated 2026-12-04).
      ADR-001..007 are planning records, unverified. ADR-008 (kernel acquisition tool and run
      manifest) is already implemented and mostly verified; it needs approval to become
      `Active`, or it is code without a decision behind it.
- [ ] Blocked on one approval only: ADR-002 (verification harness) gates the rest of the plan,
      so approving it alone unblocks the next piece of work.

## NEXT
- [ ] Approve or amend ADR-002, then build `tests/`: Tier-1 kernel-free tests first, since
      they run on this machine today.
- [ ] Finish the kernel subset with one command now that ADR-008 exists:
      `msgmascsgeo fetch-kernels` (adds the SPK/CK files, several hundred MB). The 13 small
      kernels are already in place and will be reused, not re-downloaded.
- [ ] Clone the ESA DSK tree and pass it explicitly:
      `msgmascsgeo fetch-kernels --dsk <path>/mercury_m002_mes_v01.bds`.
- [ ] Capture the ADR-002 golden fixture once the above is complete. On the server, point
      `--kernels-dir` at the existing tree instead of re-downloading.
- [ ] ADR-003 field registry: the smallest change that unlocks both requested use cases
      (local-time-only table, geometry-only table).
- [ ] ADR-004 `read_pds()` — lift the fiona read, `scs2e` conversion and corner-index `[1,3,2,4]`
      out of the notebook cells into the package.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Blocker: the SPICE subset is incomplete. The 13 small kernels (LSK, PCK, SCLK, FK, IK) are
  fetched and verified working; the two SPK and two CK files, which carry the spacecraft
  position and attitude, are not — so `sincpt` and every geometry quantity still cannot run.
  Finish with `msgmascsgeo fetch-kernels`. The ESA DSK tree is also not cloned. The kernel
  trees are believed to be on the remote server, where `--kernels-dir` should point at them
  rather than re-downloading; that path is not yet recorded. — Impact: high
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
- Debt: SPICE setup needs manual steps a script cannot yet do — editing metakernel paths and
  symlinking the ESA DSK tree into `messsp_1000` (README steps 5-7), plus the `/tmp` symlink
  workaround for the 255-character SPICE path limit. ADR-004 absorbs these into the config layer.
  — Impact: medium
- Debt: `docs/` is the untouched cookiecutter Sphinx skeleton; `README.md` is the only
  documentation. — Impact: low

_Last updated: 2026-12-04 @ 410659b_
