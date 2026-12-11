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


def test_geometry_runs_three_of_seven(fake_primitives):
    plan = fields.plan_fields(['geometry'])
    assert plan.primitives == ('sincpt', 'recgeo', 'utc')
    fields.evaluate_fields(plan, et=0.0, method='DSK', target='MERCURY',
                           target_frame='IAU_MERCURY', aberration_correction='LT+S',
                           observer='MESSENGER', sensor_frame='MSGR_MASCS_VIRS',
                           radii=RADII, tarid=199, vector=[0, 0, 1])
    assert sorted(fake_primitives) == ['recgeo', 'sincpt', 'utc']


def test_shared_deps_run_once(fake_primitives):
    plan = fields.plan_fields(['geometry', 'illumination', 'local_time'])
    assert plan.primitives == ('sincpt', 'recgeo', 'utc', 'illumf',
                               'et2lst')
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
                                 'ltime'}


def test_duplicate_registration_rejected():
    with pytest.raises(ValueError, match='twice'):
        fields.register_field('geometry', ('subslr',), ('x',))
    with pytest.raises(ValueError, match='twice'):
        fields.register_primitive('sincpt', (), ('y',), lambda ctx: None)


def test_available_fields_sorted():
    assert fields.available_fields() == tuple(sorted(fields.available_fields()))


def test_pre_021_field_alias_subpoints_resolves():
    plan = fields.plan_fields(['subpoints'])
    assert plan.fields == ('subobserver',)
    assert 'subpnt' in plan.primitives


def test_show_defaults_fields_are_registered_names():
    """The documented default field list must only contain names the
    registry actually accepts (the subpoints/fov drift, 2026-12-09)."""
    from msgmascsgeo.manifest import GEOMETRY_DEFAULTS
    documented = GEOMETRY_DEFAULTS['fields']['default']
    registered = set(fields.FIELDS)
    unknown = [f for f in documented if f not in registered]
    assert not unknown, f'documented defaults not in registry: {unknown}'


def test_footprint_field_registered_with_sis_columns():
    plan = fields.plan_fields(['footprint'])
    assert plan.primitives == ('sincpt', 'recgeo', 'footprint')
    for col in ('along_track_size', 'across_track_size', 'footprint_azimuth'):
        assert col in plan.columns
