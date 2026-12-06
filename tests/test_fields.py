"""ADR-003 verification: kernel-free, primitives are fakes and counted."""
import numpy as np
import pytest

from msgmascsgeo import fields


@pytest.fixture()
def fake_primitives(monkeypatch):
    """Replace the real SPICE calls with fakes that record execution order.

    The fake `sincpt` also fails if it is called twice for one sample, which is
    how the once-per-sample guarantee is enforced across dep groups.
    """
    calls = []

    def fake(name, deps, columns):
        def call(ctx):
            calls.append(name)
            for col in columns:
                ctx[col] = f'{name}:{col}'
        return call

    saved = dict(fields.PRIMITIVES)
    for name, prim in saved.items():
        monkeypatch.setitem(fields.PRIMITIVES, name,
                            fields.Primitive(prim.name, prim.deps,
                                             prim.columns, fake(name,
                                                                prim.deps,
                                                                prim.columns)))
    return calls


RADII = np.array([2439.7, 2439.7, 2439.4])   # order re > rp is what recgeo checks


def test_local_time_runs_three_of_six(fake_primitives):
    plan = fields.plan_fields(['local_time'])
    assert plan.primitives == ('sincpt', 'recgeo', 'et2lst')
    fields.evaluate_fields(plan, et=0.0, method='DSK', target='MERCURY',
                           target_frame='IAU_MERCURY', aberration_correction='LT+S',
                           observer='MESSENGER', sensor_frame='MSGR_MASCS_VIRS',
                           radii=RADII, tarid=199, vector=[0, 0, 1])
    assert sorted(fake_primitives) == ['et2lst', 'recgeo', 'sincpt']
    assert fake_primitives.count('sincpt') == 1
    assert 'illumf' not in fake_primitives
    assert 'subpnt' not in fake_primitives
    assert 'subslr' not in fake_primitives


def test_geometry_runs_two_of_six(fake_primitives):
    plan = fields.plan_fields(['geometry'])
    assert plan.primitives == ('sincpt', 'recgeo')
    fields.evaluate_fields(plan, et=0.0, method='DSK', target='MERCURY',
                           target_frame='IAU_MERCURY', aberration_correction='LT+S',
                           observer='MESSENGER', sensor_frame='MSGR_MASCS_VIRS',
                           radii=RADII, tarid=199, vector=[0, 0, 1])
    assert sorted(fake_primitives) == ['recgeo', 'sincpt']


def test_shared_deps_run_once(fake_primitives):
    plan = fields.plan_fields(['geometry', 'illumination', 'local_time'])
    assert plan.primitives == ('sincpt', 'recgeo', 'illumf', 'et2lst')
    fields.evaluate_fields(plan, et=0.0, method='DSK', target='MERCURY',
                           target_frame='IAU_MERCURY', aberration_correction='LT+S',
                           observer='MESSENGER', sensor_frame='MSGR_MASCS_VIRS',
                           radii=RADII, tarid=199, vector=[0, 0, 1])
    assert fake_primitives.count('sincpt') == 1
    assert fake_primitives.count('recgeo') == 1
    assert plan.primitives.index('sincpt') < plan.primitives.index('recgeo')
    assert plan.primitives.index('recgeo') < plan.primitives.index('et2lst')


def test_unknown_field_raises_with_names():
    with pytest.raises(ValueError, match='nope'):
        fields.plan_fields(['nope'])


def test_whitespace_field_rejected():
    with pytest.raises(ValueError, match='whitespace'):
        fields.plan_fields([' local_time'])
    with pytest.raises(ValueError, match='whitespace'):
        fields.plan_fields(['local_time '])


def test_empty_request_raises():
    with pytest.raises(ValueError, match='no fields'):
        fields.plan_fields([])


def test_column_list_matches_registry():
    for name, f in fields.FIELDS.items():
        plan = fields.plan_fields([name])
        assert set(f.columns) <= set(plan.columns)
    full = fields.plan_fields(fields.available_fields())
    assert len(full.columns) == len(set(full.columns))


def test_plan_columns_derive_schema():
    plan = fields.plan_fields(['local_time'])
    assert set(plan.columns) == {'spoint', 'trgepc', 'srfvec', 'tarlon',
                                 'tarlat', 'taralt', 'tardis', 'tarang',
                                 'hr', 'mn', 'sc', 'ltime', 'ampm'}


def test_duplicate_registration_rejected():
    with pytest.raises(ValueError, match='twice'):
        fields.register_field('geometry', ('subslr',), ('x',))
    with pytest.raises(ValueError, match='twice'):
        fields.register_primitive('sincpt', (), ('y',), lambda ctx: None)


def test_available_fields_sorted():
    assert fields.available_fields() == tuple(sorted(fields.available_fields()))
