"""ADR-005 verification: deterministic chunking, the auto formula, executor
dispatch and failure isolation. Kernel-free: compute_chunk is tested through
its miss path (no kernels -> every row is a recorded miss, not an abort)."""
import pytest

from msgmascsgeo.fields import plan_fields
from msgmascsgeo.pipeline import (chunk_bounds, resolve_chunk_size,
                                  compute_chunk)


# ------------------------------------------------------------- chunking

def test_chunk_bounds_independent_of_workers():
    bounds = chunk_bounds(45_000, 20_000)
    assert bounds == [(0, 20000), (20000, 40000), (40000, 45000)]
    # same input, same bounds: worker count is not an input here by design
    assert chunk_bounds(45_000, 20_000) == bounds


def test_auto_is_pure_function_of_rows_and_plan():
    plan_local = plan_fields(['local_time'])        # 3 primitives
    plan_full = plan_fields(['geometry', 'illumination', 'local_time',
                             'subobserver', 'subsolar'])   # 6 primitives
    a = resolve_chunk_size('auto', 1_000_000, plan_local)
    b = resolve_chunk_size('auto', 1_000_000, plan_full)
    assert a == 40_000        # 20000 * 6/3: cheaper rows, bigger chunks
    assert b == 20_000        # the baseline
    # clamps
    assert resolve_chunk_size('auto', 10**9, plan_full) == 20_000
    tiny = plan_fields(['geometry'])                # 2 primitives -> 60000
    assert resolve_chunk_size('auto', 1, tiny) == 60_000
    # determinism: same inputs, same answer, twice
    assert resolve_chunk_size('auto', 1_000_000, plan_local) == a


def test_auto_clamps_to_bounds():
    plan = plan_fields(['geometry'])
    assert plan_fields(['geometry', 'illumination', 'local_time',
                        'subobserver', 'subsolar']) is not None
    full = plan_fields(['geometry', 'illumination', 'local_time',
                        'subobserver', 'subsolar'])
    assert resolve_chunk_size('auto', 1, full) >= 2_000
    assert resolve_chunk_size('auto', 1, full) <= 100_000


def test_explicit_chunk_size_used_verbatim():
    assert resolve_chunk_size(7, 100, plan_fields(['geometry'])) == 7
    with pytest.raises(ValueError):
        resolve_chunk_size(0, 100, plan_fields(['geometry']))


# ------------------------------------------------------- compute + misses

def _payload(tmp_path, n=4):
    return {'config': {'metakernel': str(tmp_path / 'missing.tm')},
            'rows': [{'pid': i, 'et': 0.0, 'boresight': [0.0, 0.0, 1.0]}
                     for i in range(n)],
            'plan': plan_fields(['geometry'])}


def test_miss_becomes_hit_false_not_abort(tmp_path):
    # no kernels in this process: every row must record a miss with the error
    # string, and the chunk returns, not raises (ADR-011's contract, executed
    # through compute_chunk)
    out = compute_chunk(0, 4, _payload(tmp_path))
    assert len(out) == 4
    assert all(r['hit'] is False for r in out)
    assert all('error' in r for r in out)
    assert [r['pid'] for r in out] == [0, 1, 2, 3]


def test_chunk_slice_is_contiguous(tmp_path):
    payload = _payload(tmp_path, n=6)
    payload['config'] = {'metakernel': str(tmp_path / 'no.tm')}
    out = compute_chunk(2, 5, payload)
    assert [r['pid'] for r in out] == [2, 3, 4]
