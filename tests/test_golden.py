"""ADR-002 Tier-2: the golden reference on the bundled granule, real kernels.

Runs the full field plan (all six SPICE primitives, ADR-003) over every
spectrum of ``virsvd_orb_11224_214005.lbl`` on the DSK terrain model and
compares the result against the frozen fixture ``tests/golden/``. Skips
loudly when the kernel tree or the DSK is absent — never silently passes
(ADR-002).

Regenerate the fixture deliberately, in the same commit as the change that
moves the numbers, with the reason in the commit message::

    MSGMASCSGEO_REGENERATE_GOLDEN=1 python -m pytest tests/test_golden.py -v

The fixture records the git commit, metakernel, DSK file, spiceypy version
and row count that produced it (ADR-002's provenance requirement).
"""
import json
import os
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
GOLDEN = Path(__file__).resolve().parent / 'golden' / 'golden_orb_11224.json'
KERNEL_ROOT = Path(os.environ.get('MASCS_KERNEL_ROOT',
                                  '/tmp/spice_kernels_messenger'))
METAKERNEL = REPO / 'data/raw/spice_kernels/NASA/msgr_2011_v10_110812_110812.tm'

#: numeric tolerance per field (ADR-002: stated tolerances, not string
#: equality). Fields not listed here use GOLDEN_TOL; string fields compare
#: exactly.
GOLDEN_TOL = 1e-6
TOLERANCES = {
    'et': 1e-6,          # s;  SCLK conversion is exact arithmetic
    'trgepc': 1e-6,      # s
    'tarlon': 1e-7,      # deg
    'tarlat': 1e-7,      # deg
    'taralt': 1e-5,      # km; DSK lookups are iterative inside CSPICE
    'tardis': 1e-5,      # km
    'spoint_lon': 1e-7,  # deg, derived from spoint below
    'sublon': 1e-7,      # deg
    'sublat': 1e-7,      # deg
    'subalt': 1e-5,      # km
    'sunlon': 1e-7,      # deg
    'sunlat': 1e-7,      # deg
    'sunalt': 1e-5,      # km
}
STRING_FIELDS = ('utc_time',)   # ltime is a decimal-hour float


def _tier2_available() -> tuple[bool, str]:
    """Why Tier-2 can or cannot run here (ADR-002: loud, specific skips)."""
    if not METAKERNEL.exists():
        return False, f'metakernel not found: {METAKERNEL}'
    if not KERNEL_ROOT.exists():
        return False, (f'kernel tree not found at {KERNEL_ROOT} '
                       '(set MASCS_KERNEL_ROOT)')
    return True, ''


def _find_dsk() -> Path:
    """The terrain model: $MASCS_DSK, else a mercury_m*.bds in the tree.

    Raises the skip message when absent; re-routes a too-long path through a
    short symlink (SPICE truncates at ~80 characters, ADR-004).
    """
    env = os.environ.get('MASCS_DSK')
    candidates = ([Path(env)] if env else
                  sorted(KERNEL_ROOT.glob('dsk/planets/mercury_m*.bds')))
    for c in candidates:
        if c.exists():
            from msgmascsgeo.config import SPICE_PATH_LIMIT, _short_link
            if len(str(c)) > SPICE_PATH_LIMIT:
                return _short_link(c, Path('/tmp'))
            return c
    pytest.skip('no Mercury DSK (mercury_m*.bds) found; set MASCS_DSK')


# --------------------------------------------------------------- capture

def _reference_rows():
    """The golden capture itself: full plan, bundled granule, DSK surface."""
    import spiceypy
    from msgmascsgeo.config import GeometryConfig, RunPurpose, SurfaceMethod
    from msgmascsgeo.fields import plan_fields, PRIMITIVES
    from msgmascsgeo.input import read_pds, fov_ring
    from msgmascsgeo.kernels import build_specs, write_derived_metakernel
    from msgmascsgeo.pipeline import compute_chunk

    dsk = _find_dsk()
    lbl = next((REPO / 'data/raw/test').glob('**/virsvd_orb_11224_214005.lbl'))
    derived = write_derived_metakernel(
        build_specs(METAKERNEL, dsk=dsk), Path('/tmp/golden_messmascsgeo.tm'))
    cfg = GeometryConfig.from_metakernel(
        derived, surface=SurfaceMethod.DSK, purpose=RunPurpose.ANALYSIS)
    cfg.load_kernels()

    plan = plan_fields(['geometry', 'illumination', 'local_time',
                        'subobserver', 'subsolar'])
    rows = [{'pid': r['pid'], 'et': r['et'],
             'int_time': r['int_time'],
             'boresight': fov_ring()[0]}
            for r in read_pds(lbl)]
    # fov_ring[0] is a ring point, not the boresight; the boresight is what
    # the delivered product's geometry follows — take it from the sensor.
    sensor_id = spiceypy.bodn2c(cfg.sensor)
    _, _, bsight, _, _ = spiceypy.getfov(sensor_id, 20)
    import numpy as np
    bsight = bsight / np.linalg.norm(bsight)
    rows = [{'pid': r['pid'], 'et': r['et'], 'int_time': r['int_time'],
             'boresight': bsight}
            for r in rows]

    payload = {'config': cfg, 'rows': rows, 'plan': plan, 'epoch': 'mid'}
    out = compute_chunk(0, len(rows), payload)
    assert all(r['hit'] for r in out), \
        'golden capture hit a miss; kernels or DSK are wrong'
    keep = ['pid', 'et', *plan.columns]
    import numpy as np
    return [{k: (r[k].tolist() if isinstance(r[k], np.ndarray) else r[k])
             for k in keep} for r in out]


def _provenance(dsk: Path) -> dict:
    from msgmascsgeo.manifest import git_info
    import spiceypy
    return {
        'git_commit': git_info()['commit'],
        'metakernel': str(METAKERNEL.relative_to(REPO)),
        'dsk': dsk.name,
        'dsk_surface_id': 199,
        'spiceypy': spiceypy.__version__ if hasattr(spiceypy, '__version__')
        else spiceypy.tkvrsn('TOOLKIT'),
        'tolerance': GOLDEN_TOL,
    }


@pytest.fixture(scope='module')
def golden():
    """The frozen fixture, regenerated in place when explicitly asked."""
    if os.environ.get('MSGMASCSGEO_REGENERATE_GOLDEN'):
        ok, why = _tier2_available()
        if not ok:
            pytest.skip(why)
        dsk = _find_dsk()
        rows = _reference_rows()
        data = {'provenance': {**_provenance(dsk),
                               'row_count': len(rows)},
                'rows': rows}
        GOLDEN.write_text(json.dumps(data, indent=1))
        yield data
        return
    if not GOLDEN.exists():
        pytest.fail(f'golden fixture missing: {GOLDEN}; capture it with '
                    'MSGMASCSGEO_REGENERATE_GOLDEN=1 pytest tests/test_golden.py')
    data = json.loads(GOLDEN.read_text())
    yield data


# --------------------------------------------------------------- compare

def _compare(golden_rows, actual_rows):
    """Numeric comparison with per-field tolerance. Returns a list of
    (pid, field, golden, actual, delta_or_'exact') failures, worst first.
    Vector fields (lists) compare element-wise; the delta is the worst one."""
    failures = []
    for g, a in zip(golden_rows, actual_rows):
        for key, gv in g.items():
            if key == 'pid':
                continue
            av = a.get(key)
            if key in STRING_FIELDS or isinstance(gv, str):
                if gv != av:
                    failures.append((g['pid'], key, gv, av, 'exact'))
                continue
            tol = TOLERANCES.get(key, GOLDEN_TOL)
            if isinstance(gv, list):
                deltas = [abs(x - y) for x, y in zip(gv, av)]
                delta = max(deltas, default=0.0)
            else:
                delta = abs(float(gv) - float(av))
            if delta > tol:
                failures.append((g['pid'], key, gv, av, delta))
    failures.sort(key=lambda f: -(f[4] if isinstance(f[4], float) else 1e9))
    return failures


# ----------------------------------------------------------------- tests

@pytest.mark.skipif(not _tier2_available()[0], reason=_tier2_available()[1])
def test_golden_reference_matches(golden):
    """`pytest -k golden` (kernels installed) -> all fields within tolerance."""
    actual = _reference_rows()
    assert len(actual) == golden['provenance']['row_count'], (
        f'row count changed: fixture {golden["provenance"]["row_count"]}, '
        f'now {len(actual)}')
    failures = _compare(golden['rows'], actual)
    if failures:
        pid, key, gv, av, d = failures[0]
        pytest.fail(
            f'{len(failures)} golden mismatch(es); worst: field {key!r} row '
            f'{pid}: golden {gv!r} vs {av!r} (delta {d}, tolerance '
            f'{TOLERANCES.get(key, GOLDEN_TOL)}). If this divergence is '
            'deliberate, regenerate the fixture in the same commit '
            '(MSGMASCSGEO_REGENERATE_GOLDEN=1) and say why in the message.')


@pytest.mark.skipif(not _tier2_available()[0], reason=_tier2_available()[1])
def test_golden_provenance_still_true(golden):
    """The fixture must record the stack that produced it (ADR-002), and that
    stack must still be the one in play."""
    import spiceypy
    prov = golden['provenance']
    version = getattr(spiceypy, '__version__', spiceypy.tkvrsn('TOOLKIT'))
    assert version == prov['spiceypy'], (
        f'spiceypy changed ({prov["spiceypy"]} -> {version}); the golden '
        'fixture must be regenerated when the kernels change version '
        '(ADR-002)')
    assert Path(prov['metakernel']) == METAKERNEL.relative_to(REPO)


def test_golden_compare_names_field_and_delta():
    """Perturbing one field by 1e-3 must be caught, naming the field and the
    delta (ADR-002's sensitivity check, executed without SPICE)."""
    rows = [{'pid': 0, 'et': 366457314.0, 'tarlon': 60.0,
            'utc_time': '2012-03-18T00:00:00.000'},
            {'pid': 1, 'et': 366457318.0, 'tarlon': 60.1,
             'utc_time': '2012-03-18T00:00:04.000'}]
    perturbed = [{**rows[0], 'tarlon': rows[0]['tarlon'] + 1e-3}]
    perturbed.append(rows[1])
    failures = _compare(rows, perturbed)
    assert failures, 'the 1e-3 perturbation was not caught'
    pids, keys, _, _, deltas = zip(*failures)
    assert 'tarlon' in keys
    assert max(d for d in deltas if isinstance(d, float)) == pytest.approx(1e-3)


def test_golden_compare_exact_for_strings():
    rows = [{'pid': 0, 'et': 0.0, 'utc_time': '2012-03-18T00:00:00.000'}]
    assert _compare(rows, [{'pid': 0, 'et': 0.0,
                            'utc_time': '2012-03-18T00:00:01.000'}])
    assert not _compare(rows, [{'pid': 0, 'et': 0.0,
                                'utc_time': '2012-03-18T00:00:00.000'}])
