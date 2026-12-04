# ADR-001: Two-layer geometry strategy — spiceypy core, planetary_coverage for coverage only
- **Status:** Proposed
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/*`, `pyproject.toml`, `requirements.txt`
- **Author:** Lean SDD session 2026-12-04

## Context
Two codebases exist for the same kind of work. This repo computes geometry from *existing*
PDS CDR/DDR rows: each measurement carries its own MET and its FOV corner coordinates, and
the FOV is swept over the integration window to build iFOV polygons. The MERTIS reference
(`planetary-coverage_spiceypy_dask_parallel.py`) drives `planetary_coverage.TourConfig` from
a *time range* and reads properties off the resulting trajectory.

`planetary_coverage` (1.2.1, already installed in the `datascience` env) is tour-driven: it
wants a spacecraft, an instrument frame and a time range, and it owns the FOV definition.
It has no concept of per-measurement look vectors taken from a data file, nor of the
adaptive iFOV sampling ratio this project needs. Its API is also upstream-owned and
plotting-centric.

## Decision
Split by layer rather than choosing one library.

- **Compute layer (`msgmascsgeo.geometry`)**: `spiceypy` only. Owns every number written to
  an output file. No `planetary_coverage` import on this path.
- **Coverage layer (`msgmascsgeo.coverage`)**: `planetary_coverage` for mission-planning and
  coverage visualisation — survey footprints, local-time and incidence distributions over an
  orbit, comparison of planned vs observed coverage.

The two layers share the kernel-loading config (ADR-004) but never share computation. A
quantity produced by the coverage layer is never written into a product dataset.

## Resulting Specification
- `msgmascsgeo.geometry` and everything it imports MUST NOT import `planetary_coverage`.
- `msgmascsgeo.coverage` MUST be importable without a PDS file present, and MUST NOT be
  imported by `msgmascsgeo.geometry`, `msgmascsgeo.pipeline` or `msgmascsgeo.output`.
- `planetary_coverage` MUST be declared as an optional extra (`msgmascsgeo[coverage]`), not a
  hard requirement of the base install, so the compute path stays installable without it.
- Every field in a product dataset MUST be traceable to a `spiceypy` call; the coverage layer
  MUST NOT contribute columns to product datasets.

## Alternatives Considered
- `spiceypy` only, coverage plots hand-rolled: rejected — the human wants the coverage layer,
  and `planetary_coverage` already provides the ticks/tour/FOV plotting this needs.
- `planetary_coverage` for everything: rejected — tour-driven input model cannot consume
  per-measurement look vectors from the PDS file, and the adaptive iFOV logic has no home there.

## Consequences
- Positive: the science-critical path keeps full control of `sincpt`/`illumf`/DSK options;
  coverage plots come almost for free; the heavy dependency is optional at install time.
- Negative: two libraries compute similar quantities (incidence, local time). They must not be
  compared naively — different surface models and aberration corrections give different numbers.
  The coverage layer is documentation, not measurement.

## Verification
- [ ] `python -c "import msgmascsgeo.geometry, msgmascsgeo.pipeline, msgmascsgeo.output"` → succeeds with `planetary_coverage` not installed
- [ ] `grep -rn "planetary_coverage" msgmascsgeo/geometry.py msgmascsgeo/pipeline.py msgmascsgeo/output.py` → no matches
- [ ] `python -c "import msgmascsgeo.coverage"` → succeeds when the `[coverage]` extra is installed

## Waiver
None.
