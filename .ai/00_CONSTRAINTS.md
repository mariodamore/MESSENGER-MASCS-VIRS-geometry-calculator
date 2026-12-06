# Constraints
Hard rules. Non-negotiable unless an ADR with a `Waiver:` field explicitly overrides one.

## Required Technologies
- Must use: Python 3 — Reason: `msgmascsgeo` is a Python package and `test_environment.py`
  enforces major version 3. (inferred — confirm)
- Must use: SPICE via `spiceypy` — Reason: pointing, frames and the terrain model are all
  resolved through NAIF/SPICE kernels; the DTM is a DSK kernel. (inferred — confirm)

## Forbidden Technologies
- (none stated)

## Forbidden Patterns
- **Never edit raw data under `data/raw/`.** Raw data is immutable — the repo follows the
  cookiecutter-data-science rule. Derived products go to `data/interim/` or
  `data/processed/`, never back into `raw/`.
- **Never fall back to the bare ellipsoid for geometry.** Computing intersection geometry
  without the ESA DSK terrain model defeats the purpose of this work; the DTM-corrected
  result is the deliverable.
- **Never commit third-party SPICE kernels.** NASA `messsp_1000` and the ESA DSK trees are
  read-only external data fetched by the scripts under `data/raw/spice_kernels/`
  (`wget_messsp_1000_110812_110812.sh`, `clone_ESA_DSK.sh`).
- **Do not let notebooks become the library.** Reusable logic belongs in `msgmascsgeo/`;
  `notebooks/` stays exploratory and communicative.

## External Boundaries
- `data/raw/` and the SPICE kernel trees are read-only at runtime.
- Bulk inputs live outside the repo: MASCS CDR/DDR files (PDS), the NASA SPICE mission
  dataset (~45 GB, subsetting to ~950 MB for the example), the ESA Mercury DSK tree.
- Published outputs are the LPSC 2023 abstract #2048 and the Zenodo DOI 10.5281/zenodo.7778374;
  do not rewrite that citation record.

## Settings
Human-set: Map threshold, Cap overrides. Agent-written: Setup, Spec version.
- Map threshold: off
- Cap overrides: none
- Setup: done 2026-12-04
- Spec version: 3

_Last updated: 2026-12-06 @ d87803e_
