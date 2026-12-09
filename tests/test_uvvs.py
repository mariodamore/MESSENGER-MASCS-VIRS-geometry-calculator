"""ADR-014 tests: UVVS surface DDR reader, slit-FOV model, comparison.

Reader tests are kernel-free and run everywhere. The model and comparison
tests need the 2011 kernel set (2011-08 metakernel, PCK) and skip loudly
without them (ADR-002). The delivered ground truth is the bundled 46-row
MUV granule ``umd_orb_49_11224_214921_sci`` whose DQI flags all five
geometry points on-planet.
"""
import os
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent
VOLUME = REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1'
MASCS_2101 = VOLUME / 'messmas_2101'
LABEL_DIR = MASCS_2101 / 'label'
SCI_LBL = (MASCS_2101 / 'data/ddr/orb/uvvs_surface/mascs20110812/muv/'
           'umd_orb_49_11224_214921_sci.lbl')
HDR_LBL = (MASCS_2101 / 'data/ddr/orb/uvvs_surface/mascs20110812/muv/'
           'umd_orb_49_11224_214921_hdr.lbl')
METAKERNEL = Path(os.environ.get(
    'MASCS_MK_2011',
    '/lro3/mess_damo/messsp_1000/extras/mk_mod/msgr_2011_v10.tm'))
PCK = Path('/lro3/mess_damo/messsp_1000/data/pck/pck00010_msgr_v23.tpc')


def _volume_available() -> bool:
    return SCI_LBL.exists() and LABEL_DIR.exists()


VOLUME_WHY = ('UVVS surface granule not found under '
              'data/raw/test/.../messmas_2101/data/ddr/orb/uvvs_surface')


# ------------------------------------------------------------------- reader

@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_read_uvvs_surface_basics():
    from msgmascsgeo.uvvs import read_uvvs_surface

    recs = read_uvvs_surface(SCI_LBL, LABEL_DIR,
                             et_func=lambda met, part: 0.0)  # kernel-free
    assert len(recs) == 46  # FILE_RECORDS - 1 header record handled by fmt
    r0 = recs[0]
    assert r0['bin_number'] == 0
    # the granule spans ~6 s (label START/STOP 21:49:23..21:49:29)
    assert recs[-1]['midbin_time'] - recs[0]['midbin_time'] == pytest.approx(6.0, abs=0.5)
    assert r0['latlon'].shape == (5, 2)
    assert r0['dqi_geometry_ok']  # DQI 0-11111-... on this granule
    assert r0['on_planet']


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_read_uvvs_surface_partition_from_label():
    """2011 granule: partition must come from the label (1/...), not hardcoded."""
    from msgmascsgeo.input import sclk_partition
    from msgmascsgeo.uvvs import read_uvvs_surface

    assert sclk_partition(SCI_LBL) == 1
    recs = read_uvvs_surface(SCI_LBL, LABEL_DIR)  # default et_func needs SCLK
    # MIDBIN_TIME 221673231.412 is 2011-08-12T21:49:23 (label START_TIME)
    import spiceypy
    pytest.importorskip('spiceypy')
    if not (Path('/lro3/mess_damo/messsp_1000/data/sclk/messenger_2548.tsc').exists()
            and Path('/lro3/mess_damo/messsp_1000/data/lsk/naif0011.tls').exists()):
        pytest.skip('kernel tree not found')
    spiceypy.kclear()
    try:
        spiceypy.furnsh('/lro3/mess_damo/messsp_1000/data/lsk/naif0011.tls')
        spiceypy.furnsh('/lro3/mess_damo/messsp_1000/data/sclk/messenger_2548.tsc')
        et = recs[0]['et']
        utc = spiceypy.et2utc(et, 'ISOC', 0)
        assert utc.startswith('2011-08-12T21:49:2')
    finally:
        spiceypy.kclear()


def test_dqi_geometry_flag_parsing():
    from msgmascsgeo.uvvs import _dqi_geometry_ok
    # A-BCDEF: B=centre, C..F=c1..c4
    assert _dqi_geometry_ok('0-11111-0001-000-2000')
    assert not _dqi_geometry_ok('0-11101-0001-000-2000')  # corner c3 off
    assert not _dqi_geometry_ok('0-01111-0001-000-2000')  # centre off
    assert not _dqi_geometry_ok('short')                  # malformed


# ------------------------------------------------------ model + comparison

def _kernels_available():
    return METAKERNEL.exists() and PCK.exists()


def _load_kernels():
    import spiceypy
    spiceypy.kclear()
    spiceypy.furnsh(str(METAKERNEL))
    spiceypy.furnsh(str(PCK))  # the year-split MKs carry no PCK
    return spiceypy


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
@pytest.mark.skipif(not _kernels_available(), reason='2011 kernel set not found')
def test_uvvs_footprint_model_vs_delivered():
    """Per-corner comparison of the modelled slit polygon vs the DDR.

    Expectation from the VIRS experience: on nadir rows the model should
    land within a few degrees; a systematic offset means the corner
    convention is wrong (ADR-014 requires this be checked before Active).
    """
    spiceypy = _load_kernels()
    try:
        from msgmascsgeo.config import SurfaceMethod
        from msgmascsgeo.uvvs import compare_delivered, read_uvvs_surface

        tarid = spiceypy.bodn2c('MERCURY')
        radii = spiceypy.bodvar(tarid, 'RADII', 3)
        recs = read_uvvs_surface(SCI_LBL, LABEL_DIR)
        rows = compare_delivered(
            recs, method=SurfaceMethod.ELLIPSOID.value, target='MERCURY',
            target_frame='IAU_MERCURY', aberration_correction='CN+S',
            observer='MESSENGER', radii=radii, tarid=tarid)
        assert rows, 'no row compared: DQI or fill filtering removed all'
        for name in ('centre', 'c1', 'c2', 'c3', 'c4'):
            dlat = np.array([r[f'{name}_dlat'] for r in rows])
            dlon = np.array([r[f'{name}_dlon'] for r in rows])
            km = np.array([r[f'{name}_km'] for r in rows])
            print(f'{name}: dlat mean {dlat.mean():+.4f} deg max {np.abs(dlat).max():.4f} | '
                  f'dlon mean {dlon.mean():+.4f} max {np.abs(dlon).max():.4f} | '
                  f'dist max {km.max():.1f} km')
        worst = max(max(r[f'{n}_km'] for r in rows)
                    for n in ('centre', 'c1', 'c2', 'c3', 'c4'))
        assert worst < 200, f'model off by {worst:.1f} km - corner convention wrong?'
    finally:
        spiceypy.kclear()
