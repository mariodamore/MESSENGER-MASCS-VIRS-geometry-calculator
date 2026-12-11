# ADR-003: Declarative field registry with selective SPICE evaluation
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/fields.py`, `msgmascsgeo/geometry.py`
- **Author:** Lean SDD session 2026-12-04

## Context
`geometry_intersect()` always runs six SPICE computations — `sincpt`, `recgeo`, `illumf`,
`et2lst`, `subpnt`, `subslr` — and returns a fixed 27-key dict. There is no way to ask for
less. Two concrete needs motivate this:

1. Producing a local-time-only table (`TIME` + `local_time`) for a downstream study.
2. Producing a geometry-only table to overlay on the original PDS product while calibrating
   the geometry, without paying for illumination and sub-point computations.

The output column set is also fixed twice over: `calculated_cols` at module level (which
contains the typo `'tarang '`, with a trailing space, so that column silently never matches),
and the `std_`/`mean_` prefixes applied to that same list in `row_to_shape()`.

## Decision
Make the output set an input. A registry maps each output field to the SPICE primitives it
needs; a planner resolves a requested field list to the minimal primitive set and runs only
those.

Primitives: `sincpt`, `recgeo`, `illumf`, `et2lst`, `subpnt`, `subslr`.

Field groups (names indicative, the registry is the source of truth):

| Group | Fields | Primitives |
|---|---|---|
| `geometry` | tarlon, tarlat, taralt, tardis, tarang, spoint | sincpt, recgeo |
| `local_time` | hr, mn, sc, ltime, ampm | sincpt, recgeo, et2lst |
| `illumination` | phase, incdnc, emissn, visiblef, iluminatedf | sincpt, illumf |
| `subpoints` | sublon, sublat, subalt, sunlon, sunlat, sunalt | subpnt, subslr, recgeo |
| `fov` | fov polygon, iFOV samples | geometry group |

> Amended 2026-12-11 (0.2.1): `local_time` delivers `ltime` only, as a decimal-hour
> float (`hr`/`mn`/`sc`/`ampm` were components of a string nobody could sort on), and
> `utc_time` — acquisition UTC from the row's own ET — joined the `geometry` group
> through a new `utc` primitive. The registry is the source of truth, as above.

Aggregation (`mean_*`, `std_*`) is a property of the iFOV sweep, not of a field, and is
requested separately.

## Resulting Specification
- Requesting a field set MUST resolve to the transitive closure of only the primitives those
  fields depend on; unrequested primitives MUST NOT be called.
- Requesting `local_time` alone MUST invoke exactly `sincpt`, `recgeo`, `et2lst` — three of
  today's six — and MUST NOT invoke `illumf`, `subpnt` or `subslr`.
- Requesting `geometry` alone MUST invoke `sincpt` and `recgeo` only.
- An unknown field name MUST raise at planning time, listing the available names, not produce
  a missing column later.
- Cross-group dependencies MUST be resolved once: when `geometry` and `illumination` are both
  requested, `sincpt` runs once per sample, not twice.
- The registry MUST expose the resolved column list so the output layer (ADR-006) can derive
  its schema from it rather than from a hardcoded list.
- Field names MUST NOT contain leading or trailing whitespace; the registry MUST reject such
  a name at definition time.

## Alternatives Considered
- Keyword-boolean flags per computation (`want_illumination=True`): rejected — does not
  compose, does not scale as fields are added, and hides shared primitives like `sincpt`.
- Compute everything, drop columns at write time: rejected — the cost is in the SPICE calls,
  not the columns; this is the exact thing being optimised.

## Consequences
- Positive: partial outputs become cheap; the column set has one definition; the output schema
  can be generated rather than maintained.
- Negative: a dependency graph is a new thing to keep correct. Adding a field without
  declaring its primitives yields a missing value, so ADR-002 Tier 1 must test the planner.

## Verification

Human approval 2026-12-07 (all six flips together). All Verification checks
executed: kernel-free at implementation, Tier-2 on the cluster 2026-12-07
(see the index row and 03_CURRENT_STATUS for what the run fixed).
- [x] `python -m pytest tests -q -k planner` (as tests/test_fields.py) → passes; asserts the primitive set for each group
- [x] `python -c "...plan_fields(['local_time'])"` → ['et2lst', 'recgeo', 'sincpt\` → `['et2lst', 'recgeo', 'sincpt']`
- [x] `python -c "...plan_fields(['geometry'])"` → ['recgeo', 'sincpt\` → `['recgeo', 'sincpt']`
- [x] `python -m pytest tests -q -k unknown_field` (test_unknown_field_raises_with_names) → raises, message lists available field names
- [x] `python -m pytest tests -q -k no_duplicate_sincpt` (test_shared_deps_run_once) → passes (stub counts calls)

## Waiver
None.
