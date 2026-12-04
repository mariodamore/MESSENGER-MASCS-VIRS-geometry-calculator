# Current Status

## NOW
- [ ] Human review of the seven `Proposed` ADRs (ADR-001..007, all dated 2026-12-04). None is
      verified; none may be implemented until approved. The plan's shape is in `02_ROADMAP.md`.
- [ ] Blocked on one approval only: ADR-002 (verification harness) gates every other ADR, so
      approving it alone unblocks the first piece of work.

## NEXT
- [ ] Approve or amend ADR-002, then build `tests/`: Tier-1 kernel-free tests first, since
      they run on this machine today.
- [ ] Capture the ADR-002 golden fixture. Needs the NASA SPICE subset (~950 MB) and the ESA DSK
      tree — see KNOWN_ISSUES. Continue this work on the server, where the kernels already
      live, rather than re-downloading here.
- [ ] ADR-003 field registry: the smallest change that unlocks both requested use cases
      (local-time-only table, geometry-only table).
- [ ] ADR-004 `read_pds()` — lift the fiona read, `scs2e` conversion and corner-index `[1,3,2,4]`
      out of the notebook cells into the package.
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Blocker: SPICE kernels are not on this machine — `data/raw/spice_kernels/NASA/` holds only
  the download scripts and metakernel (20 KB), and the ESA DSK tree is not cloned. Nothing that
  touches real geometry can be verified until `wget_messsp_1000_110812_110812.sh` and
  `clone_ESA_DSK.sh` have been run. The kernel trees are believed to be present on the remote
  server, so the geometry work should move there; the path there is not yet recorded.
  — Impact: high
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

_Last updated: 2026-12-04 @ 06b6d97_
