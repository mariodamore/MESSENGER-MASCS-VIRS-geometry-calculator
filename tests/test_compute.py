"""ADR-011 verification, kernel-free: the times readers, the output writers,
the antimeridian split, and the CLI's argument surface. The end-to-end run
with real kernels stays a Tier-2 check (the ADR records it deferred to a
machine with the kernel tree)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import spiceypy

from msgmascsgeo.geometry import (read_times, times_to_et, write_output,
                                  split_antimeridian)


# ------------------------------------------------------------- read_times

def test_read_times_csv_and_parquet(tmp_path):
    df = pd.DataFrame({'et': [1.0, 2.0], 'pid': [0, 1]})
    df.to_csv(tmp_path / 't.csv', index=False)
    df.to_parquet(tmp_path / 't.parquet', index=False)
    assert read_times(tmp_path / 't.csv')['et'].tolist() == [1.0, 2.0]
    assert read_times(tmp_path / 't.parquet')['et'].tolist() == [1.0, 2.0]


def test_read_times_txt_skips_comments(tmp_path):
    (tmp_path / 't.txt').write_text('# comment\n\n100.5\n101.0\n')
    assert read_times(tmp_path / 't.txt')['raw_time'].tolist() == ['100.5', '101.0']


def test_read_times_rejects_unknown_format(tmp_path):
    with pytest.raises(ValueError, match='unsupported times format'):
        read_times(tmp_path / 't.xlsx')


def test_times_to_et_needs_known_columns(tmp_path):
    with pytest.raises(ValueError, match='et.*or MASCS'):
        times_to_et(pd.DataFrame({'what': [1]}))


# ------------------------------------------------------------ antimeridian

def test_split_antimeridian_splits_wrapping_ring():
    # a ring crossing 180: 179 -> -179 is the seam
    ring = np.array([[179.0, 0.0], [-179.0, 1.0], [-179.0, -1.0], [179.0, -0.5]])
    parts = split_antimeridian(ring)
    assert len(parts) == 2
    for part in parts:
        # pieces touch ±180 at the seam, so the span can be a hair over 180;
        # what must hold is that every longitude stays in the ±180 convention
        assert np.ptp(part[:, 0]) <= 180 + 1e-9
        assert part[:, 0].max() <= 180 and part[:, 0].min() >= -180
        assert len(part) >= 3          # valid rings, not degenerate slivers


def test_split_antimeridian_folds_0_360_input():
    """A 0/360-convention ring folds to ±180 and splits identically."""
    ring360 = np.array([[179.0, 0.0], [181.0, 1.0], [181.0, -1.0], [179.0, -0.5]])
    ringpm = ring360.copy()
    ringpm[:, 0] = np.where(ringpm[:, 0] > 180, ringpm[:, 0] - 360, ringpm[:, 0])
    a = split_antimeridian(ring360)
    b = split_antimeridian(ringpm)
    assert len(a) == len(b) == 2
    for pa, pb in zip(a, b):
        assert np.allclose(pa, pb)


def test_split_antimeridian_keeps_normal_ring_whole():
    ring = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]])
    parts = split_antimeridian(ring)
    assert len(parts) == 1
    assert np.allclose(parts[0], ring)


# --------------------------------------------------------------- output

def _rows():
    return pd.DataFrame({
        'pid': [0, 1], 'et': [1.0, 2.0], 'hit': [True, True],
        'tarlon': [0.0, 179.9], 'tarlat': [0.0, 0.1],
    })


def test_write_output_csv_parquet(tmp_path):
    assert write_output(_rows(), tmp_path / 'o.csv').exists()
    assert write_output(_rows(), tmp_path / 'o.parquet').exists()
    assert pd.read_parquet(tmp_path / 'o.parquet')['hit'].tolist() == [True, True]


def test_write_output_json_carries_provenance(tmp_path):
    write_output(_rows(), tmp_path / 'o.json', provenance={'k': 'v'})
    doc = json.loads((tmp_path / 'o.json').read_text())
    assert doc['provenance'] == {'k': 'v'}
    assert len(doc['rows']) == 2


def test_write_output_rejects_unknown_extension(tmp_path):
    with pytest.raises(ValueError, match='unsupported output format'):
        write_output(_rows(), tmp_path / 'o.xlsx')


# ------------------------------------------------------- geoparquet output

def _footprint_rows():
    """Two rows: one normal diamond, one crossing the antimeridian, one
    without a footprint (falls back to the centre point)."""
    diamond = [[10.0, 0.0], [10.1, 0.1], [10.0, 0.2], [9.9, 0.1]]
    wrapping = [[179.9, 0.0], [-179.9, 0.1], [-179.9, -0.1], [179.9, -0.05]]
    return pd.DataFrame({
        'pid': [0, 1, 2],
        'et': [1.0, 2.0, 3.0],
        'hit': [True, True, True],
        'tarlon': [10.0, 179.9, 0.0],
        'tarlat': [0.0, 0.0, 1.0],
        'footprint_centre': [diamond[0], wrapping[0], [0.0, 1.0]],
        'footprint_corners': [diamond[1:], wrapping[1:], None],
        'along_track_size': [1.0, 1.0, 0.0],
        'across_track_size': [0.5, 0.5, 0.0],
    })


def test_write_geoparquet_carries_polygon_geometry(tmp_path):
    write_output(_footprint_rows(), tmp_path / 'o.geoparquet')
    gdf = pd.read_parquet(tmp_path / 'o.geoparquet')
    assert 'geometry' in gdf.columns
    assert 'footprint_corners' not in gdf.columns   # folded into geometry
    shapely = pytest.importorskip('shapely')
    geoms = [shapely.from_wkb(w) for w in gdf['geometry']]
    assert geoms[0].geom_type == 'Polygon'
    assert len(geoms[0].exterior.coords) >= 5       # closed ring
    # the centre column is folded in; the point of row 2 is the centre
    assert geoms[2].geom_type == 'Point'
    assert (geoms[2].x, geoms[2].y) == pytest.approx((0.0, 1.0))


def test_write_geo_parquet_spelling_is_the_same_writer(tmp_path):
    """`.geo.parquet` is the spelling QGIS reads; its Path.suffix is
    '.parquet', so the dispatch must check the name before the suffix."""
    for name in ('o.geo.parquet', 'o.gpq'):
        write_output(_footprint_rows(), tmp_path / name)
        gdf = pd.read_parquet(tmp_path / name)
        assert 'geometry' in gdf.columns, name
        assert 'footprint_corners' not in gdf.columns, name


def test_write_geoparquet_splits_antimeridian(tmp_path):
    write_output(_footprint_rows(), tmp_path / 'o.geoparquet')
    shapely = pytest.importorskip('shapely')
    gdf = pd.read_parquet(tmp_path / 'o.geoparquet')
    geom = shapely.from_wkb(gdf['geometry'][1])
    parts = (list(geom.geoms) if geom.geom_type == 'MultiPolygon'
             else [geom])
    assert len(parts) >= 2
    for part in parts:
        lons = [c[0] for c in part.exterior.coords]
        assert max(lons) <= 180 and min(lons) >= -180


def test_write_geoparquet_carries_provenance(tmp_path):
    write_output(_footprint_rows(), tmp_path / 'o.geoparquet',
                 provenance={'purpose': 'analysis', 'git': 'x'})
    import pyarrow.parquet as pq
    from msgmascsgeo.output import PROVENANCE_KEY
    meta = pq.read_schema(tmp_path / 'o.geoparquet').metadata
    assert json.loads(meta[PROVENANCE_KEY])['purpose'] == 'analysis'


def test_write_geoparquet_prefers_fov_polygon_over_diamond(tmp_path):
    """The modelled swept FOV is the primary geometry when present; the
    diamond is the fallback (00_PHILOSOPHY.md)."""
    import shapely
    rows = _footprint_rows()
    # a stadium-ish polygon distinctly bigger than row 0's diamond
    rows['fov_polygon'] = [
        np.array([[9.9, -0.2], [10.1, -0.2], [10.1, 0.2], [9.9, 0.2]]),
        None, None]
    write_output(rows, tmp_path / 'o.geoparquet')
    gdf = pd.read_parquet(tmp_path / 'o.geoparquet')
    geoms = [shapely.from_wkb(w) if w else None for w in gdf['geometry']]
    # row 0: the fov polygon wins (square corners, not the diamond's)
    xs = [round(c[0], 6) for c in geoms[0].exterior.coords]
    assert 9.9 in xs and 10.1 in xs          # fov polygon extent
    assert not np.isclose(geoms[0].area, geoms[1].area)
    # row 2 has neither: centre point fallback still works
    assert geoms[2].geom_type == 'Point'
    # fov_polygon column is folded away (it IS the geometry now)
    assert 'fov_polygon' not in gdf.columns


def test_plan_fields_includes_fov_group():
    from msgmascsgeo.fields import plan_fields
    plan = plan_fields(['fov'])
    assert plan.primitives[-1] == 'fov_polygon'
    # the transitive closure carries the geometry columns too (tarlon/tarlat
    # feed the point fallback); fov_polygon is among the outputs
    assert 'fov_polygon' in plan.columns
    assert 'tarlon' in plan.columns


# ------------------------------------------------------------------- cli

def test_compute_help_lists_contract_flags(capsys):
    from msgmascsgeo.cli import build_parser
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(['compute', '--help'])
    assert exc.value.code == 0
    assert '--fields' in capsys.readouterr().out


def test_compute_replay_prints_recorded_argv(tmp_path, capsys):
    manifest = {'command': ['msgmascsgeo', 'compute', '--times', 't.csv'],
                'cli': {}}
    p = tmp_path / 'run.manifest.json'
    p.write_text(json.dumps(manifest))
    from msgmascsgeo.cli import build_parser
    args = build_parser().parse_args(['compute', '--times', str(p),
                                      '--metakernel', 'm', '--output', 'o',
                                      '--replay'])
    rc = args.func(args)
    assert rc == 0
    assert '--times t.csv' in capsys.readouterr().out


def test_compute_replay_missing_manifest_fails_cleanly(tmp_path, capsys):
    from msgmascsgeo.cli import build_parser
    args = build_parser().parse_args(['compute', '--times', str(tmp_path / 'no.json'),
                                      '--metakernel', 'm', '--output', 'o',
                                      '--replay'])
    assert args.func(args) == 1


# --------------------------------------------- evaluation epoch (SIS 5.4.3)

def test_evaluation_epoch_mid_shifts_by_half_integration():
    from msgmascsgeo.pipeline import evaluation_epoch
    # T = 1 s integration -> midpoint is start + 0.5
    assert evaluation_epoch(100.0, 1.0, 'mid') == pytest.approx(100.5)
    # no integration time: both settings evaluate at the start
    assert evaluation_epoch(100.0, None, 'mid') == 100.0
    assert evaluation_epoch(100.0, float('nan'), 'mid') == 100.0
    assert evaluation_epoch(100.0, 1.0, 'start') == 100.0


def test_evaluation_epoch_rejects_unknown_setting():
    from msgmascsgeo.pipeline import evaluation_epoch
    with pytest.raises(ValueError):
        evaluation_epoch(0.0, 1.0, 'end')


class _StubConfig:
    """Just what _evaluate_row reads; no kernels."""
    from types import SimpleNamespace as _NS
    surface = _NS(value='DSK')
    target = 'MERCURY'
    target_frame = 'IAU_MERCURY'
    aberration_correction = 'LT+S'
    observer = 'MESSENGER'
    sensor = 'MSGR_MASCS_VIRS'


def _fake_geometry_registry(seen, monkeypatch):
    """Swap sincpt/recgeo/utc for fakes that record the et they evaluate at."""
    from msgmascsgeo import fields as F
    sincpt = F.PRIMITIVES['sincpt']
    recgeo = F.PRIMITIVES['recgeo']
    utc = F.PRIMITIVES['utc']

    def fake_sincpt(ctx):
        seen.append(ctx['et'])
        ctx['spoint'] = ctx['trgepc'] = ctx['srfvec'] = None

    def fake_recgeo(ctx):
        ctx.update({'tarlon': 0.0, 'tarlat': 0.0, 'taralt': 0.0,
                    'tardis': 0.0, 'tarang': 0.0})

    def fake_utc(ctx):
        # et2utc needs the LSK furnished and these tests load no kernels
        ctx['utc_time'] = f"T={ctx.get('et_start', ctx['et'])}"

    monkeypatch.setitem(F.PRIMITIVES, 'sincpt',
                        F.Primitive(sincpt.name, sincpt.deps, sincpt.columns,
                                    fake_sincpt))
    monkeypatch.setitem(F.PRIMITIVES, 'recgeo',
                        F.Primitive(recgeo.name, recgeo.deps, recgeo.columns,
                                    fake_recgeo))
    monkeypatch.setitem(F.PRIMITIVES, 'utc',
                        F.Primitive(utc.name, utc.deps, utc.columns, fake_utc))
    import msgmascsgeo.pipeline as P
    monkeypatch.setattr(P, 'payload_radii', lambda: np.array([2439.7] * 3))
    monkeypatch.setattr(P, 'payload_tarid', lambda: 199)


def test_compute_chunk_evaluates_fields_at_midpoint_epoch(monkeypatch):
    """The SIS epoch convention, end to end through compute_chunk with a
    fake primitive that records the et it was called with."""
    from msgmascsgeo.pipeline import compute_chunk
    from msgmascsgeo import fields as F

    seen = []
    _fake_geometry_registry(seen, monkeypatch)
    rows = [{'pid': 0, 'et': 100.0, 'int_time': 1.0, 'boresight': None}]
    payload = {'config': _StubConfig(), 'rows': rows,
               'plan': F.plan_fields(['geometry']), 'epoch': 'mid'}
    out = compute_chunk(0, 1, payload)
    assert out[0]['hit'] is True
    assert seen[0] == pytest.approx(100.5)   # t_start + T/2


def test_compute_chunk_start_epoch_keeps_raw_et(monkeypatch):
    from msgmascsgeo.pipeline import compute_chunk
    from msgmascsgeo import fields as F

    seen = []
    _fake_geometry_registry(seen, monkeypatch)
    rows = [{'pid': 0, 'et': 100.0, 'int_time': 1.0, 'boresight': None}]
    payload = {'config': _StubConfig(), 'rows': rows,
               'plan': F.plan_fields(['geometry']), 'epoch': 'start'}
    out = compute_chunk(0, 1, payload)
    assert out[0]['hit'] is True
    assert seen[0] == pytest.approx(100.0)


def test_times_lbl_carries_int_time(tmp_path):
    """A .lbl times file brings INT_TIME along, so compute can apply the
    SIS midpoint without re-reading the product."""
    pytest.importorskip('msgmascsgeo.pds')
    lbl = Path(__file__).resolve().parent.parent / 'data/raw/test'
    lbls = sorted(lbl.glob('**/virsvd_orb_11224_214005.lbl'))
    if not lbls:
        pytest.skip('bundled granule not present')
    df = read_times(lbls[0])
    assert 'INT_TIME' in df.columns
    assert (df['INT_TIME'] > 0).all()


def test_fov_polygon_hull_is_not_squashed(monkeypatch):
    """Regression: _plane() once dropped the *R on the latitude term, so the
    hull of the two rings collapsed to a ~zero-height sliver in longitude.
    A fake sincpt returning a 2-D disc of intercepts must come back as a
    polygon whose two extents are comparable to the disc's real shape."""
    pytest.importorskip('shapely')
    from msgmascsgeo import fields as F
    import msgmascsgeo.pipeline as P

    def fake_sincpt(ctx):
        # every ray hits a distinct point on a ~5 km disc around lon 0, lat 0
        v = np.asarray(ctx['vector'], dtype=float)
        ang = np.arctan2(v[1], v[0])            # ring parameter 0..2pi
        ctx['spoint'] = 5.0 * np.array([np.cos(ang), np.sin(ang), 0.0])
        ctx['trgepc'] = ctx['et']
        ctx['srfvec'] = np.array([0.0, 0.0, 1000.0])

    def fake_recgeo(ctx):
        x, y = ctx['spoint'][0], ctx['spoint'][1]
        ctx.update({'tarlon': float(np.degrees(x / 2439.7)),
                    'tarlat': float(np.degrees(y / 2439.7)),
                    'taralt': 0.0, 'tardis': 1000.0, 'tarang': 1.0})

    monkeypatch.setitem(F.PRIMITIVES, 'sincpt',
                        F.Primitive('sincpt', (), ('spoint', 'trgepc', 'srfvec'),
                                    fake_sincpt))
    monkeypatch.setitem(F.PRIMITIVES, 'recgeo',
                        F.Primitive('recgeo', ('sincpt',),
                                    ('tarlon', 'tarlat', 'taralt', 'tardis', 'tarang'),
                                    fake_recgeo))
    monkeypatch.setattr(P, 'fov_ring_cached',
                        lambda: np.column_stack([np.cos(np.linspace(0, 2*np.pi, 120)),
                                                 np.sin(np.linspace(0, 2*np.pi, 120)),
                                                 np.zeros(120)]))
    monkeypatch.setattr(P, 'payload_radii', lambda: np.array([2439.7] * 3))
    monkeypatch.setattr(P, 'payload_tarid', lambda: 199)

    ctx = {'et': 100.5, 'pid': 0, 'method': 'DSK', 'target': 'MERCURY',
           'target_frame': 'IAU_MERCURY', 'aberration_correction': 'LT+S',
           'observer': 'MESSENGER', 'sensor_frame': 'MSGR_MASCS_VIRS',
           'radii': np.array([2439.7] * 3), 'tarid': 199, 'vector': [0, 0, 1],
           'int_time': 1.0, 'boresight': [0, 0, 1]}
    F.PRIMITIVES['fov_polygon'].call(ctx)
    poly = np.asarray(ctx['fov_polygon'], dtype=float)
    # 5 km disc at 2439.7 km: ~0.12 deg across; the hull of start+end rings
    # spans at least the disc in both axes -- the old bug gave lat span ~1e-5
    assert np.ptp(poly[:, 0]) > 0.05
    assert np.ptp(poly[:, 1]) > 0.05


def test_fov_polygon_survives_one_empty_ring(monkeypatch):
    """Limb geometry: the start ring can miss the surface entirely while the
    end ring hits. The empty ring must not break the vstack (it used to raise
    ValueError, losing the whole row); the hull of the surviving ring is the
    answer."""
    pytest.importorskip('shapely')
    from msgmascsgeo import fields as F
    import msgmascsgeo.pipeline as P

    def fake_sincpt(ctx):
        v = np.asarray(ctx['vector'], dtype=float)
        if ctx['et'] < 100.5:                  # start epoch: total miss
            raise spiceypy.utils.exceptions.NotFoundError('ring off surface')
        ang = np.arctan2(v[1], v[0])
        ctx['spoint'] = 5.0 * np.array([np.cos(ang), np.sin(ang), 0.0])
        ctx['trgepc'] = ctx['et']
        ctx['srfvec'] = np.array([0.0, 0.0, 1000.0])

    def fake_recgeo(ctx):
        x, y = ctx['spoint'][0], ctx['spoint'][1]
        ctx.update({'tarlon': float(np.degrees(x / 2439.7)),
                    'tarlat': float(np.degrees(y / 2439.7)),
                    'taralt': 0.0, 'tardis': 1000.0, 'tarang': 1.0})

    monkeypatch.setitem(F.PRIMITIVES, 'sincpt',
                        F.Primitive('sincpt', (), ('spoint', 'trgepc', 'srfvec'),
                                    fake_sincpt))
    monkeypatch.setitem(F.PRIMITIVES, 'recgeo',
                        F.Primitive('recgeo', ('sincpt',),
                                    ('tarlon', 'tarlat', 'taralt', 'tardis', 'tarang'),
                                    fake_recgeo))
    monkeypatch.setattr(P, 'fov_ring_cached',
                        lambda: np.column_stack([np.cos(np.linspace(0, 2*np.pi, 120)),
                                                 np.sin(np.linspace(0, 2*np.pi, 120)),
                                                 np.zeros(120)]))

    ctx = {'et': 100.5, 'pid': 0, 'method': 'DSK', 'target': 'MERCURY',
           'target_frame': 'IAU_MERCURY', 'aberration_correction': 'LT+S',
           'observer': 'MESSENGER', 'sensor_frame': 'MSGR_MASCS_VIRS',
           'radii': np.array([2439.7] * 3), 'tarid': 199, 'vector': [0, 0, 1],
           'int_time': 1.0, 'boresight': [0, 0, 1]}
    F.PRIMITIVES['fov_polygon'].call(ctx)
    poly = np.asarray(ctx['fov_polygon'], dtype=float)
    assert len(poly) >= 4                       # hull of the surviving ring
    assert ctx['fov_ring_start'] is not None and len(ctx['fov_ring_start']) == 0
