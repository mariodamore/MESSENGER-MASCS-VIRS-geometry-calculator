# Roadmap

## Current Phase: Modular API groundwork
**Goal:** make the pipeline selectable (compute only what you asked for), parallel, and
queryable after the fact — without changing a single computed number.
**Target date:** (inferred — confirm)

### In scope
- A verification harness that can prove a refactor is behaviour-preserving (ADR-002).
- A field registry so a run can produce only `local_time`, or only geometry (ADR-003).
- A typed config and a real PDS reader, so the pipeline runs outside the notebook (ADR-004).
- Chunked parallel execution with per-worker SPICE state (ADR-005).
- GeoParquet chunks plus duckdb queries (ADR-006).

### Out of scope
- The geometry calibration itself — this phase must reproduce today's numbers exactly;
  changing them is the next phase.
- The `planetary_coverage` coverage/visualisation layer (ADR-001, deferred to its own phase).
- Full-mission reprocessing; the target is the bundled granule plus one orbit-day.

### Landed already
- ADR-003..006 and ADR-011 implemented 2026-12-06 (fields registry, config+input,
  executors+pipeline, output store, `compute`); ADR-007 executed the same day: the 0.2.0
  break shipped, notebooks migrated, grep clean. Kernel-free Verification executed for
  all; end-to-end runs with real kernels remain the Tier-2 cluster check.
- ADR-008, `msgmascsgeo fetch-kernels` and the run manifest, implemented 2026-12-04. Pulled
  forward because the kernel data had been deleted and nothing kernel-dependent could be
  verified without it. It is the only ADR with code behind it so far.

## Upcoming Phases
- **Geometry calibration** — use the geometry-only output to compare against the original PDS
  product and tune the DSK intersection; this is the first phase allowed to move the numbers,
  and it is measured against the ADR-002 golden fixture.
- **Coverage layer** — `planetary_coverage`-backed planning and coverage plots sharing the
  kernel config but not the computation (ADR-001).
- **Environment** — a lockfile-based conda/mamba environment replacing the hand-written
  `requirements.txt`.

## Completed Phases
- First release + DOI minted — completed 2023-03-28 (tag `first_release_DOI_generation`)
- Minimal working example (package + example notebook) — completed 2023-03-29 (tag `minimal_working_example`)
- Sources, docs and link cleanup — completed 2024-02-07 (tag `updated_sources_docs_links`)
- Lean SDD initialised, `.ai/` seeded — 2026-12-04

## Phase dependency order

```
ADR-001 (strategy) ─┐
                    ├─> ADR-002 (golden fixture) ──> gates everything below
                    │                                        │
                    │        ┌───────────────────────────────┤
                    │        v                               v
                    └─> ADR-003 (fields) ──> ADR-004 (config/input) ──> ADR-005 (parallel)
                              │                                            │
                              └────────────────> ADR-006 (parquet) <────────┘
                                                           │
                                                    ADR-007 (0.2.0 release)
```

ADR-003 and ADR-004 can be built together; ADR-006 needs the resolved field schema from
ADR-003 and the chunk boundaries from ADR-005.

_Last updated: 2026-12-06 @ 2a63881_
