"""The geometry pipeline (ADR-005): deterministic chunking and the run switch.

Chunk boundaries are a pure function of the input and the field plan — never
of worker count — so 1, 8 or 14 workers produce byte-identical chunking.
``chunk_size="auto"`` scales a 20 000-row baseline by the plan's primitive
count (ADR-003): cheaper rows mean bigger chunks, clamped to keep chunk
files and per-chunk kernel state amortised.
"""
from __future__ import annotations

from pathlib import Path

from .config import GeometryConfig
from .fields import FieldPlan, plan_fields

__all__ = ['chunk_bounds', 'resolve_chunk_size', 'compute_chunk', 'run']

AUTO_BASELINE_ROWS = 20_000
AUTO_MIN_ROWS = 2_000
AUTO_MAX_ROWS = 100_000
#: primitives in the full field set; the auto formula's normalisation
ALL_PRIMITIVES_N = 6


def resolve_chunk_size(chunk_size: int | str, n_rows: int,
                       plan: FieldPlan) -> int:
    """Rows per chunk. An int is used verbatim; "auto" is a pure function of
    n_rows and the plan's primitive count."""
    if chunk_size != 'auto':
        size = int(chunk_size)
        if size < 1:
            raise ValueError(f'chunk_size must be >= 1, got {size}')
        return size
    scaled = AUTO_BASELINE_ROWS * ALL_PRIMITIVES_N / max(len(plan.primitives), 1)
    return int(min(max(scaled, AUTO_MIN_ROWS), AUTO_MAX_ROWS))


def chunk_bounds(n_rows: int, chunk_size: int) -> list[tuple[int, int]]:
    """Contiguous [start, end) blocks; identical for any worker count."""
    return [(s, min(s + chunk_size, n_rows))
            for s in range(0, n_rows, chunk_size)]


def compute_chunk(start: int, end: int, payload: dict) -> list[dict]:
    """One chunk of geometry rows: pure in its inputs, SPICE in its calls.

    Runs in a worker process (or serially); the pool is assumed loaded by the
    executor's initializer. Each sample evaluates exactly the planned
    primitives (ADR-003); a miss becomes ``hit=False`` with null geometry,
    never an abort (ADR-011).
    """
    import spiceypy

    cfg: GeometryConfig = payload['config']
    rows = payload['rows'][start:end]
    plan: FieldPlan = payload['plan']
    out = []
    for row in rows:
        try:
            values = _evaluate_row(cfg, plan, row)
            out.append({'pid': row['pid'], 'et': row['et'], 'hit': True,
                        **values})
        except Exception as exc:             # noqa: BLE001 - miss, not abort
            out.append({'pid': row['pid'], 'et': row['et'], 'hit': False,
                        'error': f'{type(exc).__name__}: {exc}'})
    return out


def _evaluate_row(cfg: GeometryConfig, plan: FieldPlan, row: dict) -> dict:
    from . import fields
    ctx = {'et': row['et'], 'pid': row['pid'], 'method': cfg.surface.value,
           'target': cfg.target, 'target_frame': cfg.target_frame,
           'aberration_correction': cfg.aberration_correction,
           'observer': cfg.observer, 'sensor_frame': cfg.sensor,
           'radii': payload_radii(), 'tarid': payload_tarid(),
           'vector': row['boresight']}
    for name in plan.primitives:
        fields.PRIMITIVES[name].call(ctx)
    return {c: ctx[c] for c in plan.columns}


def payload_radii():
    import spiceypy
    _, radii = spiceypy.bodvrd('MERCURY', 'RADII', 3)
    return radii


def payload_tarid():
    import spiceypy
    return spiceypy.bodn2c('MERCURY')


def run(times: list[dict], metakernel, fields: list[str] | None = None,
        executor: str = 'serial', chunk_size: int | str = 'auto',
        max_workers: int | None = None, fail_fast: bool = False,
        purpose='analysis', **config_overrides) -> dict:
    """The one switch: timestamps in, geometry rows out.

    ``times`` is a list of the ADR-004 input contract's rows (pid, et,
    int_time, fov_vectors[, boresight]). Returns the collected ChunkResults
    plus the resolved plan and chunking, for the RunManifest (ADR-008).
    """
    requested = fields or ['geometry', 'illumination', 'local_time']
    plan = plan_fields(requested)
    n = len(times)
    size = resolve_chunk_size(chunk_size, n, plan)
    bounds = chunk_bounds(n, size)

    cfg = GeometryConfig.from_metakernel(
        metakernel, purpose=__import__('msgmascsgeo.config', fromlist=['RunPurpose'])
        .RunPurpose(purpose), **config_overrides)
    cfg.load_kernels()                       # serial/in-process convenience

    payload = {'config': cfg.to_provenance(), 'rows': times, 'plan': plan}
    chunks = [(s, e, payload) for s, e in bounds]
    results = __import__('msgmascsgeo.executors', fromlist=['run_chunks']) \
        .run_chunks(lambda s, e, p: compute_chunk(s, e, p), chunks,
                    executor=executor, max_workers=max_workers,
                    fail_fast=fail_fast)
    return {'results': results, 'plan': plan, 'chunk_size': size,
            'n_chunks': len(bounds), 'config': cfg}
