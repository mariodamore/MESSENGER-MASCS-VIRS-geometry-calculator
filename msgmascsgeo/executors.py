"""Pluggable chunked execution (ADR-005).

Three backends run the *same* chunk function, so switching backend cannot
change the numbers:

- ``serial``: in-process, for debugging and Tier-1 tests;
- ``process``: ``concurrent.futures.ProcessPoolExecutor`` with the ``spawn``
  start method — the default. SPICE's kernel pool is process-global state, so
  every worker builds its own from the serialised config in an initializer and
  one chunk never splits across threads;
- ``dask``: ``dask.distributed`` for cluster runs, ``processes=True`` and one
  thread per worker.

A chunk that raises is reported with its pid range and does not abort the run
unless ``fail_fast`` is set.
"""
from __future__ import annotations

import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

__all__ = ['ChunkResult', 'run_chunks']

_BACKENDS = ('serial', 'process', 'dask')


@dataclass
class ChunkResult:
    pid_range: tuple[int, int]        # [start, end) of the chunk
    rows: list                        # chunk function's return value
    error: str | None = None


def run_chunks(chunk_fn, chunks: list[tuple[int, int, dict]],
               executor: str = 'process', max_workers: int | None = None,
               fail_fast: bool = False) -> list[ChunkResult]:
    """Map ``chunk_fn(start, end, payload)`` over chunks on the chosen backend.

    Chunks are (start_pid, end_pid, payload) triples; results are returned in
    chunk order, never completion order (ADR-005: sort by (pid, time_step)
    happens after collection, deterministically).
    """
    if executor not in _BACKENDS:
        raise ValueError(f'unknown executor {executor!r}; available: '
                         + ', '.join(_BACKENDS))
    if executor == 'dask':
        return _run_dask(chunk_fn, chunks, fail_fast)

    if executor == 'serial':
        results = []
        for start, end, payload in chunks:
            results.append(_one(chunk_fn, start, end, payload, fail_fast))
        return results

    ctx = mp.get_context('spawn')          # never fork a populated pool
    results = []
    with ProcessPoolExecutor(max_workers=max_workers, mp_context=ctx,
                             initializer=_worker_init,
                             initargs=(chunks[0][2]['config'],)) as pool:
        futures = {(start, end): pool.submit(_chunk_worker, start, end, payload)
                   for start, end, payload in chunks}
        for (start, end), fut in futures.items():
            results.append(_collect(start, end, fut, fail_fast))
    return results


def _worker_init(config_dict: dict):
    """Per-worker SPICE state: kclear, then furnsh the config's metakernel.

    Workers MUST NOT inherit a populated pool from the parent (spawn guarantees
    the fresh process; the kclear makes it explicit).
    """
    from .config import GeometryConfig
    import spiceypy
    spiceypy.kclear()
    cfg = _config_from_payload(config_dict)
    cfg.load_kernels()


def _config_from_payload(cfg):
    """The payload's config, whatever serialisation it survived: a
    ``GeometryConfig`` passes through; a provenance dict (the manifest form,
    what cross-process payloads carry) is rebuilt."""
    from .config import GeometryConfig
    if isinstance(cfg, GeometryConfig):
        return cfg
    return GeometryConfig.from_provenance(cfg)


def _chunk_worker(start: int, end: int, payload: dict):
    payload = dict(payload)
    payload['config'] = _config_from_payload(payload['config'])
    # dask has no initializer: each worker loads the pool on its first chunk
    # (load_kernels is kclear + furnsh, so an already-furnished worker
    # re-furnishes only when the pool is empty).
    if not payload['config'].kernels_loaded:
        payload['config'].load_kernels()
    from .pipeline import compute_chunk
    return compute_chunk(start, end, payload)


def _one(chunk_fn, start, end, payload, fail_fast) -> ChunkResult:
    try:
        return ChunkResult((start, end), list(chunk_fn(start, end, payload)))
    except Exception as exc:                     # noqa: BLE001 - reported, not raised
        if fail_fast:
            raise
        return ChunkResult((start, end), [], error=f'{type(exc).__name__}: {exc}')


def _collect(start, end, fut, fail_fast) -> ChunkResult:
    try:
        return ChunkResult((start, end), fut.result())
    except Exception as exc:                     # noqa: BLE001
        if fail_fast:
            raise
        return ChunkResult((start, end), [], error=f'{type(exc).__name__}: {exc}')


def _run_dask(chunk_fn, chunks, fail_fast) -> list[ChunkResult]:
    try:
        from dask.distributed import Client, get_client
    except ImportError as exc:
        raise RuntimeError('executor="dask" needs dask.distributed; '
                           'pip install ".[dask]"') from exc
    try:
        client = get_client()
    except ValueError:
        client = Client(processes=True, threads_per_worker=1)   # ADR-005
    futures = {c[:2]: client.submit(_chunk_worker, c[0], c[1], c[2])
               for c in chunks}
    return [_collect(start, end, fut, fail_fast)
            for (start, end), fut in futures.items()]
