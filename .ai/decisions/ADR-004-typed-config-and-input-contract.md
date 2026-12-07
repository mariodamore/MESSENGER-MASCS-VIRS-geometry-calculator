# ADR-004: Typed GeometryConfig and an explicit PDS observation input contract
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/config.py`, `msgmascsgeo/input.py`
- **Author:** Lean SDD session 2026-12-04

## Context
Computation settings are nine positional parameters to `geometry_intersect()` in an order no
caller can guess, plus eight more keyword parameters repeated at every `row_to_shape()` call
site in the notebook. Kernel loading, the `/tmp` symlink workaround for the 255-character SPICE
path limit, the ESA DSK symlink, metakernel discovery, `getfov`, the 120-point iFOV ring and
the `scs2e` MET-to-ET conversion all live in notebook cells, so they cannot be reused, tested,
or run in a worker process.

There is also a safety problem: `method` is a free-form string. The repo constraint says
geometry must use the DTM, not the ellipsoid, yet `'ELLIPSOID'` is one string edit away and
produces plausible-looking numbers.

## Decision
Two objects at the boundary.

**`GeometryConfig`** (frozen dataclass) — everything about *how* to compute: kernel root,
metakernel, target, observer, sensor, sensor frame, target frame, aberration correction,
surface method, radii, FOV vectors, iFOV sample count, default integration time. Validated at
construction, passed as one argument, hashable so workers can receive it.

**`ObservationTable`** — everything about *what* to compute on: one row per MASCS measurement
with `pid`, `et`, the FOV look vectors, and `int_time`. Produced by `read_pds(path)` which
absorbs the fiona/gdal read, the `SPECTRUM_UTC_TIME` parse, the `scs2e` conversion and the
corner-index selection `[1,3,2,4]` documented in the VIRS CDR SIS.

## Resulting Specification
- `GeometryConfig` MUST be immutable and MUST validate at construction: known sensor, sensor
  frame resolvable, radii of length 3 with `re > rp > 0`, non-empty FOV vectors.
- The surface method MUST be an explicit enum with at least `DSK` and `ELLIPSOID`. Default
  MUST be `DSK`. Selecting `ELLIPSOID` MUST emit a runtime warning naming the constraint it
  works around, and any dataset written with it MUST carry a provenance column recording it.
  **Amended 2026-12-06 — reproduction runs are exempt:** the warning fires once per process,
  and a config constructed with `purpose="reproduction"` (an explicit enum value) does not
  warn at all — it records the same provenance instead. Reason: the notebook's dual-run
  design (ADR-009) computes run A on the ellipsoid *deliberately*, as the fidelity check
  against the delivered product; warning on it would cry wolf on every page build. The
  warning exists to catch the accidental ellipsoid — an analysis run silently degrading to
  the sphere — and that is exactly what `purpose` separates: `default`/`analysis` warns,
  `reproduction` records. The provenance column is written in both cases.
- `read_pds()` MUST return rows carrying `pid`, `et`, `fov_vectors`, `int_time`, and MUST NOT
  require the caller to know the corner index order.
- Kernel loading MUST be an explicit, idempotent operation on `GeometryConfig`
  (`cfg.load_kernels()`), calling `kclear()` before `furnsh()`, and MUST be callable from a
  worker process given only the config.
- The `/tmp` symlink workaround for the 255-character path limit MUST be inside the config
  layer, not in notebook cells, and MUST be reported in the run provenance.
- No function in `msgmascsgeo` may take more than three positional parameters after this ADR.

## Alternatives Considered
- Plain dict of settings: rejected — no validation, not hashable, and typos surface as
  `KeyError` deep inside a SPICE call.
- Keep the notebook as the place where config is assembled: rejected — parallel workers
  (ADR-005) need to rebuild the SPICE state from a serialisable object.

## Consequences
- Positive: one obvious place to point a new dataset; the ellipsoid fallback becomes visible
  instead of accidental; the input contract makes the pipeline runnable on any MASCS granule.
- Negative: the PDS reader is the part most tied to the file format; a different MASCS product
  version may need a second reader behind the same contract.

## Verification

Human approval 2026-12-07 (all six flips together). All Verification checks
executed: kernel-free at implementation, Tier-2 on the cluster 2026-12-07
(see the index row and 03_CURRENT_STATUS for what the run fixed).
- [x] `python -m pytest tests/test_config_input.py -q` → 14 passed -q -k config` → passes, including rejection of each invalid input
- [ ] `python -c "from msgmascsgeo.config import GeometryConfig; GeometryConfig(...)"` with `ELLIPSOID` → emits the warning
- [ ] `python -m pytest tests -q -k read_pds` → passes against the bundled test granule; row count matches the label
- [ ] `manual:` run `read_pds()` on the test granule and compare `et` for row 200 against the notebook value → identical to 1e-6 s

## Waiver
None. This ADR *enforces* the `00_CONSTRAINTS.md` rule against the ellipsoid rather than
relaxing it.

_Last updated: 2026-12-06 @ bddd4cc_
