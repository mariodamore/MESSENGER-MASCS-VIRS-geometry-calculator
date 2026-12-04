# ADR-005: Pluggable chunked execution with per-worker SPICE state
- **Status:** Proposed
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
- [ ] `python -m pytest tests -q -k executor_isolation` → passes; two chunks requesting different field sets run in the same pool and neither sees the other's state
- [ ] `python -m pytest tests -q -k determinism` → passes; identical output for `executor="serial"` and `executor="process"` on the same input
- [ ] `python -m pytest tests -q -k chunk_boundaries` → passes; chunk boundaries identical at 1, 4 and 8 workers
- [ ] `manual:` with kernels installed, run the test granule with `executor="process"` and `executor="dask"` at 14 workers → outputs identical to the serial run and to the ADR-002 golden fixture
- [ ] `manual:` time a 1000-measurement run serial vs `process` at 14 workers → wall-clock speedup recorded in the run log

## Waiver
None.
