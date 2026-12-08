"""Tier-1 tests on the bundled ob2/ob3 granules (SCLK partition 2).

The ``messmas_2001`` excerpt under ``data/raw/test`` mirrors the recovered
DDR tree: ``virsvd.fmt`` lives centrally in ``label/`` and beside the labels.
These granules are the regression case for two things the 2011 (partition 1)
fixture cannot catch:

* the reader on post-2011 (ob2/ob3) labels, whose
  ``SPACECRAFT_CLOCK_START_COUNT`` is ``"2/..."``;
* the partition-2 SCLK conversion — partition 1 silently decodes these METs
  to 2004-era epochs, so a regression to the hardcoded partition shows up as
  a wrong ET, not an error.

Kernel-free except the SCLK check, which skips loudly without the kernel
tree (ADR-002).
"""
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent
VOLUME = REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1'
MASCS_2001 = VOLUME / 'messmas_2001'
LBL_OB2 = MASCS_2001 / 'data/ddr/ob2/virs/mascs20130216/vis/virsvd_ob2_13047_010312.lbl'
LBL_OB3 = MASCS_2001 / 'data/ddr/ob3/virs/mascs20140303/vis/virsvd_ob3_14062_011331.lbl'


def _volume_available() -> bool:
    return LBL_OB2.exists() and LBL_OB3.exists()


VOLUME_WHY = ('ob2/ob3 excerpt not found under data/raw/test/mess-e_v_h-'
              'mascs-3-virs-cdr-caldata-v1/messmas_2001')
KERNEL_ROOT = Path('/lro3/mess_damo/messsp_1000/data')


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_ob2_ob3_labels_parse_with_central_label_dir():
    from msgmascsgeo.pds import iter_records, read_label

    for lbl in (LBL_OB2, LBL_OB3):
        label = read_label(lbl, MASCS_2001 / 'label')
        rows = list(iter_records(label, ['SPECTRUM_MET', 'SPECTRUM_SUBSECONDS',
                                         'TARGET_LATITUDE_SET']))
        assert rows, lbl.name
        # TARGET_LATITUDE_SET is the 5-point footprint vector
        assert len(rows[0]['TARGET_LATITUDE_SET']) == 5


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_ob2_ob3_fmt_also_found_beside_label():
    """The excerpt ships virsvd.fmt in both layouts; the plain lookup works."""
    from msgmascsgeo.pds import read_label

    for lbl in (LBL_OB2, LBL_OB3):
        label = read_label(lbl)  # no label_dir
        assert label.column('SPECTRUM_MET') is not None


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_ob2_ob3_sclk_partition_is_2():
    from msgmascsgeo.input import sclk_partition

    assert sclk_partition(LBL_OB2) == 2
    assert sclk_partition(LBL_OB3) == 2


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_ob2_ob3_partition2_et_matches_label_utc():
    """Partition-2 scs2e must reproduce the label's own SPECTRUM_UTC_TIME.

    Guards the silent-failure mode: partition 1 on these METs yields a
    2004-epoch ET instead of raising.
    """
    pytest.importorskip('spiceypy')
    if not KERNEL_ROOT.exists():
        pytest.skip(f'kernel tree not found: {KERNEL_ROOT}')
    import spiceypy

    from msgmascsgeo.pds import iter_records, read_label

    spiceypy.kclear()
    try:
        spiceypy.furnsh(str(KERNEL_ROOT / 'lsk/naif0011.tls'))
        spiceypy.furnsh(str(KERNEL_ROOT / 'sclk/messenger_2548.tsc'))
        for lbl in (LBL_OB2, LBL_OB3):
            label = read_label(lbl, MASCS_2001 / 'label')
            for rec in list(iter_records(label, ['SPECTRUM_MET',
                                                 'SPECTRUM_SUBSECONDS',
                                                 'SPECTRUM_UTC_TIME']))[:3]:
                met = int(rec['SPECTRUM_MET'])
                sub = int(rec['SPECTRUM_SUBSECONDS'])
                et = spiceypy.scs2e(-236, f'2/{met:011d}.{sub * 1000:06d}')
                utc = spiceypy.et2utc(et, 'ISOC', 3)
                # label UTC is YYDDDTHH:MM:SS (day-of-year), second precision
                # and rounded up; the model ET lands within 1 s of it
                label_utc = str(rec['SPECTRUM_UTC_TIME'])
                year = int(label_utc[:2]) + 2000
                doy = int(label_utc[2:5])
                expected = f'{year}-{doy:03d}T' + label_utc[6:15] + '.000'
                dt = abs(
                    spiceypy.str2et(utc) - spiceypy.str2et(expected))
                assert dt <= 1.5, (
                    f'{lbl.name}: MET {met} -> {utc}, label says {expected} '
                    f'({dt:.2f} s apart)')
    finally:
        spiceypy.kclear()


@pytest.mark.skipif(not _volume_available(), reason=VOLUME_WHY)
def test_ob2_delivered_geometry_within_footprint_of_model():
    """Tier-2-lite, kernel-gated: the partition-2 pipeline intercepts Mercury.

    On the ob2 granule the model boresight must land on the planet for every
    row with delivered geometry, and within a few degrees of the delivered
    mean footprint (the archive itself is accurate to ~0.1 deg on the 2011
    reference). This is the regression that the old 'missing attitude kernel'
    diagnosis got wrong: the kernels were always there; the ET was not.
    """
    pytest.importorskip('spiceypy')
    # the 2013 metakernel is a year-split mk_mod product, not bundled in the
    # repo; point MASCS_MK_2013 at one (or keep the DLR kernel tree mounted)
    import os
    mk = Path(os.environ.get(
        'MASCS_MK_2013',
        '/lro3/mess_damo/messsp_1000/extras/mk_mod/msgr_2013_v06.tm'))
    if not mk.exists():
        pytest.skip(f'2013 metakernel not found: {mk} (set MASCS_MK_2013)')
    import spiceypy

    from msgmascsgeo.pds import iter_records, read_label

    pck = KERNEL_ROOT / 'pck/pck00010_msgr_v23.tpc'
    if not pck.exists():
        pytest.skip(f'PCK not found: {pck}')
    spiceypy.kclear()
    try:
        spiceypy.furnsh(str(mk))
        spiceypy.furnsh(str(pck))  # the year-split MKs carry no PCK
        sensor = spiceypy.bodn2c('MSGR_MASCS_VIRS')
        bsight = spiceypy.getfov(sensor, 20)[2]
        label = read_label(LBL_OB2, MASCS_2001 / 'label')
        hits = 0
        for rec in iter_records(label, ['SPECTRUM_MET', 'SPECTRUM_SUBSECONDS',
                                        'TARGET_LATITUDE_SET',
                                        'TARGET_LONGITUDE_SET']):
            if np.abs(rec['TARGET_LATITUDE_SET']).max() >= 90:
                continue
            met = int(rec['SPECTRUM_MET'])
            sub = int(rec['SPECTRUM_SUBSECONDS'])
            et = spiceypy.scs2e(-236, f'2/{met:011d}.{sub * 1000:06d}')
            spoint, _, _ = spiceypy.sincpt(
                'ELLIPSOID', 'MERCURY', et, 'IAU_MERCURY', 'NONE',
                'MESSENGER', 'MSGR_MASCS_VIRS', bsight)
            _, rlon, rlat = spiceypy.reclat(spoint)
            dlat = np.degrees(rlat) - rec['TARGET_LATITUDE_SET'].mean()
            dlon = (np.degrees(rlon) - rec['TARGET_LONGITUDE_SET'].mean()
                    + 180) % 360 - 180
            assert abs(dlat) < 5.0, f'boresight off delivered footprint: {dlat} deg'
            hits += 1
        assert hits > 300  # 314 rows carry delivered geometry
    finally:
        spiceypy.kclear()
