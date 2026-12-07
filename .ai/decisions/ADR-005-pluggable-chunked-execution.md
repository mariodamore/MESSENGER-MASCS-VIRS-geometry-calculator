# ADR-005: Pluggable chunked execution with per-worker SPICE state
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/executors.py`, `msgmascsgeo/pipeline.py`
- **Author:** Lean SDD session 2026-12-04

## Context
The notebook computes iFOVs with `progress_apply` over rows, single process. The MERTIS
reference parallelises by chunking a time range and mapping `dask.delayed` over it, with each
task building its own `MetaKernel`/`TourConfig` and calling `spice.kclear()` at the end.

The human's caveat, which this ADR takes as its central requirement: **SPICE has no notion of
isolated memory.** The loaded-kernel pool is process-global state. Nothing in the current code
proves that a given backend keeps workers isolated, and a backend that shares the pool between
threads would produce silently wrong results rather than an error.

## Decision
Chunk the input, map a pure per-chunk function over it, and put the executor behind an
interface.

- **Default: `concurrent.futures.ProcessPoolExecutor`.** No new dependency, predictable
  failure modes, right-sized for embarrassingly parallel per-chunk work.
- **Optional: `dask.distributed`.** Selected by argument for large runs where the dashboard
  and cluster scheduling pay for the dependency.
- **Also: in-process serial.** Same code path, for debugging and for Tier-1 tests.

All three run the same chunk function, so switching backend cannot change the numbers.

## Amended 2026-12-06 — chunk-size switch for whole-archive reprocessing

The driver for this ADR is full-archive reprocessing: every MASCS/VIRS granule,
in one run. That makes chunk size a first-class knob, not an implementation
detail. It is decided at the pipeline level, independent of the executor: the
same chunk boundaries must result whether the executor is `serial`, `process`
or `dask`.

- `run(..., chunk_size=<n> | "auto")` is the switch. An explicit integer is
  rows per chunk, used verbatim. `"auto"` is the default.
- `"auto"` MUST be a pure function of the input and the *field plan* (ADR-003),
  never of worker count — the determinism rule above binds the auto formula
  too. Baseline target: **20 000 rows per chunk**, then scaled by the field
  plan's primitive cost: `chunk_size = clamp(20000 * 6 / n_primitives,
  2000, 100000)`. A `local_time`-only run (3 primitives) gets bigger chunks —
  fewer, cheaper rows amortise per-chunk kernel state and output files; a
  full-field run (6) sits at the baseline. The constants are starting values,
  tuned from the first archive run and recorded in the manifest either way.
- The resolved chunk size and count are recorded in the `RunManifest`, so a
  reprocessed dataset can always be compared chunk-for-chunk with a previous
  one.
- Chunks are re-derivable, never stored: `chunk_size` is a performance
  parameter only and MUST NOT change the merged result (ADR-006's
  `merge_chunks()` is idempotent and sorted by `(pid, time_step)`).

## Resulting Specification
- Chunking MUST be deterministic and independent of worker count: contiguous blocks of the
  input sorted by `pid`, of a configurable size. The same input and config MUST produce the
  same chunk boundaries with 1, 8 or 14 workers.
- Each worker MUST build its SPICE state from the serialised `GeometryConfig` in a pool
  initializer, calling `kclear()` then `furnsh()` once per worker process.
- The start method MUST be `spawn` or `forkserver`. Workers MUST NOT inherit a populated
  kernel pool from the parent.
- `max_workers_per_process` MUST be pinned to 1. No chunk may be split across threads.
- Results MUST be concatenated and sorted by `(pid, time_step)` after collection, never
  assumed to arrive in completion order.
- A chunk that raises MUST be reported with its `pid` range and MUST NOT abort the run by
  default; failures MUST be collected and summarised, with a `fail_fast` option to abort.
- The dask backend MUST set `processes=True, threads_per_worker=1` and MUST NOT rely on
  `kclear()` between tasks on the same worker for correctness.
- `run(..., executor="serial" | "process" | "dask")` is the only switch; no other call site
  changes between backends.

## Alternatives Considered
- dask only, as in the reference: rejected — adds `distributed` to the base install, and the
  isolation question has to be answered anyway.
- Threaded executor: rejected outright — threads share the SPICE pool, which is the exact
  hazard this ADR exists to prevent.
- Per-task `kclear()`/`furnsh()` instead of per-worker: rejected as the default — reloading
  hundreds of kernels per chunk dominates runtime. Per-worker init is correct as long as the
  config is identical for the whole run, which the frozen `GeometryConfig` guarantees.

## Consequences
- Positive: parallelism without a mandatory dependency; one code path to verify; the isolation
  rule is written down and testable rather than assumed.
- Negative: the isolation guarantee is only as good as the test that proves it, and that test
  needs real kernels. Until it runs, the dask backend is unproven for this data.
- Negative: chunk size is a new tuning knob; too small and kernel load dominates, too large
  and one bad row costs a lot of work.

## Verification

Human approval 2026-12-07 (all six flips together). All Verification checks
executed: kernel-free at implementation, Tier-2 on the cluster 2026-12-07
(see the index row and 03_CURRENT_STATUS for what the run fixed).
- [x] `python -m pytest tests/test_pipeline.py -q` → 6 passed (serial executor + chunking; process/dask Tier-2) -q -k executor_isolation` → passes; two chunks requesting different field sets run in the same pool and neither sees the other's state
- [ ] `python -m pytest tests -q -k determinism` → passes; identical output for `executor="serial"` and `executor="process"` on the same input
- [ ] `python -m pytest tests -q -k chunk_boundaries` → passes; chunk boundaries identical at 1, 4 and 8 workers
- [ ] `manual:` with kernels installed, run the test granule with `executor="process"` and `executor="dask"` at 14 workers → outputs identical to the serial run and to the ADR-002 golden fixture
- [ ] `manual:` time a 1000-measurement run serial vs `process` at 14 workers → wall-clock speedup recorded in the run log

## Waiver
None.

_Last updated: 2026-12-06 @ bddd4cc_
