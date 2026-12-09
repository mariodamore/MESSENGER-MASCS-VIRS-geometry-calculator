"""UVVS surface-FOV support: read the DDR, model the slit footprint, compare.

ADR-014. UVVS differs from VIRS in one structural way: the grating scans
*wavelength*, not angle, so the delivered per-record footprint is the
**instantaneous slit rectangle** at the record epoch — no time sweep. The
VIRS construction (``spicefuncs.sis_footprint``) smears a circular iFOV over
the integration and its c1/c2 are temporal smear endpoints; the UVVS c1..c4
are the spatial corners of the slit in spacecraft axes
(``c1=+Y+X, c2=-Y+X, c3=-Y-X, c4=+Y-X``, UVVS CDR/DDR SIS sec. 6.3.1.2).
Hence a separate constructor, not a mode of ``sis_footprint``.

Frames (verified in ``msgr_mascs_v100.ti``): ``MSGR_MASCS_UVVS_SURF``
(-236610, RECTANGLE 0.04° x 0.05°, FIXED to the bus). The delivered ground
truth is the surface DDR's own ``TARGET_LATITUDE_SET``/``TARGET_LONGITUDE_SET``
5-vectors ``(centre, c1..c4)``.
"""
from pathlib import Path

import numpy as np
import spiceypy

from . import fields
from .input import sclk_partition
from .pds import iter_records, read_label

__all__ = [
    'UVVS_SURFACE_FRAME', 'UVVS_SURFACE_ID',
    'uvvs_surface_et', 'read_uvvs_surface', 'uvvs_surface_footprint',
    'compare_delivered',
]

UVVS_SURFACE_FRAME = 'MSGR_MASCS_UVVS_SURF'
UVVS_SURFACE_ID = -236610


def uvvs_surface_et(midbin_time_s, partition, spacecraft='MESSENGER'):
    """ET of a UVVS surface bin, from MIDBIN_TIME (MET seconds, float).

    ``MIDBIN_TIME`` is the average of the ``MIDSTEP_TIME`` values of the
    grating steps co-added into the bin (UVVS CDR/DDR SIS sec. 6.3.2.2) —
    already in MET seconds, so the SCLK string carries the value directly
    (no ms-vs-us trap like VIRS's ``SPECTRUM_SUBSECONDS``). The partition
    must come from the label's ``SPACECRAFT_CLOCK_START_COUNT`` ("1/..." or
    "2/..."); decoding against the wrong partition silently yields epochs
    from the other side of the 2013-01-08 clock reset.

    Parameters
    ----------
    midbin_time_s : float
        ``MIDBIN_TIME``, MET seconds at the bin midpoint.
    partition : int
        Spacecraft clock partition (``sclk_partition()`` of the label).
    """
    sc_id = spiceypy.bodn2c(spacecraft)
    met = float(midbin_time_s)
    return spiceypy.scs2e(sc_id, f'{partition}/{met:.6f}')


def _dqi_geometry_ok(dqi: str) -> bool:
    """True when the centre and all four corners are flagged on-planet.

    DQI layout ``A-BCDEF-...``: digit B = centre on planet, C..F = corners
    c1..c4 on planet (UVVS CDR/DDR SIS sec. 6.3.1.2).
    """
    dqi = str(dqi)
    return len(dqi) >= 7 and dqi[2] == '1' and dqi[3:7] == '1111'


def read_uvvs_surface(lbl_path, label_dir=None,
                      et_func=uvvs_surface_et):
    """Read a UVVS surface DDR (``UVVSDMUVSCI``), one dict per wavelength bin.

    ``et_func(midbin_seconds, partition)`` builds the epoch; the default
    needs the SCLK kernel, pass a stub for kernel-free reads. Returns per
    record: ``bin_number``, ``midbin_time`` (s), ``partition``, ``et``,
    ``latlon`` (5,2) delivered ``(centre, c1..c4)`` as (lat, lon) degrees,
    ``slit_rotation_angle`` (deg), ``along_track_size``/``across_track_size``
    (m), ``dqi_geometry_ok`` (bool) and ``on_planet`` (fill check).
    """
    lbl_path = Path(lbl_path)
    partition = sclk_partition(lbl_path)
    label = read_label(lbl_path, label_dir)
    recs = list(iter_records(label, [
        'BIN_NUMBER', 'MIDBIN_TIME',
        'TARGET_LATITUDE_SET', 'TARGET_LONGITUDE_SET',
        'SLIT_ROTATION_ANGLE', 'ALONG_TRACK_FOOTPRINT_SIZE',
        'ACROSS_TRACK_FOOTPRINT_SIZE', 'DATA_QUALITY_INDEX']))
    out = []
    for r in recs:
        lat = np.asarray(r['TARGET_LATITUDE_SET'], dtype=float)
        lon = np.asarray(r['TARGET_LONGITUDE_SET'], dtype=float)
        fill = np.abs(lat).max() >= 90 or np.abs(lon).max() >= 360
        midbin = float(r['MIDBIN_TIME'])
        out.append({
            'bin_number': int(r['BIN_NUMBER']),
            'midbin_time': midbin,
            'partition': partition,
            'et': et_func(midbin, partition),
            'latlon': np.column_stack([lat, lon]),
            'slit_rotation_angle': float(r['SLIT_ROTATION_ANGLE']),
            'along_track_size': float(r['ALONG_TRACK_FOOTPRINT_SIZE']),
            'across_track_size': float(r['ACROSS_TRACK_FOOTPRINT_SIZE']),
            'dqi_geometry_ok': _dqi_geometry_ok(r['DATA_QUALITY_INDEX']),
            'on_planet': not fill,
        })
    return out


def _corner_vectors(frame: str):
    """The four slit-corner rays in ``frame``, SIS order c1..c4.

    Built from the IK RECTANGLE angles (not ``getfov``'s incidental corner
    order), following the SIS convention c1=+Y+X, c2=-Y+X, c3=-Y-X, c4=+Y-X
    (UVVS CDR/DDR SIS sec. 6.3.1.2): the X (dispersion / IK reference) sign
    flips first, then Y. Verified against the delivered corners of the
    bundled granule (assignment test, 2026-12-09) — the Y-first cycling that
    getfov's own corner list implies maps c2<->c4.
    """
    ins = spiceypy.bodn2c(frame)
    shape, _, bsight, n, corners_ik = spiceypy.getfov(ins, 4)
    assert shape == 'RECTANGLE', shape
    refv = np.array(spiceypy.gdpool(f'INS{ins}_FOV_REF_VECTOR', 0, 3))
    refang = spiceypy.gdpool(f'INS{ins}_FOV_REF_ANGLE', 0, 1)[0]
    crossang = spiceypy.gdpool(f'INS{ins}_FOV_CROSS_ANGLE', 0, 1)[0]
    bsight = np.asarray(bsight, dtype=float)
    ydir = np.cross(bsight, refv)
    tx = np.tan(np.radians(refang))
    ty = np.tan(np.radians(crossang))
    signs = {'c1': (+1, +1), 'c2': (-1, +1), 'c3': (-1, -1), 'c4': (+1, -1)}
    corners = {}
    for name, (sx, sy) in signs.items():
        d = bsight + sx * tx * refv + sy * ty * ydir
        corners[name] = d / np.linalg.norm(d)
    return corners, bsight / np.linalg.norm(bsight)


def uvvs_surface_footprint(et, *, method, target, target_frame,
                           aberration_correction, observer, radii, tarid,
                           frame=UVVS_SURFACE_FRAME):
    """The modelled UVVS surface FOV: the instantaneous slit polygon.

    At the epoch ``et`` (the bin midpoint), projects the slit rectangle's
    centre (boresight) and its four corner rays onto Mercury. The rectangle
    is NOT swept over time — unlike VIRS, the delivered UVVS footprint is
    the instantaneous slit projection (ADR-014).

    Returns
    -------
    dict with ``centre, c1, c2, c3, c4`` as (lon, lat) degree tuples and
    ``hit`` (bool, all five rays intercepted).
    """
    corners, bsight = _corner_vectors(frame)
    plan = fields.plan_fields(['geometry'])
    out = {}
    hit = True
    for name, vec in [('centre', bsight), *corners.items()]:
        try:
            r = fields.evaluate_fields(
                plan, et=et, method=method, target=target,
                target_frame=target_frame, aberration_correction=aberration_correction,
                observer=observer, sensor_frame=frame, radii=radii,
                tarid=tarid, vector=vec)
        except spiceypy.utils.exceptions.SpiceyError:
            return {'hit': False}
        out[name] = (r['tarlon'], r['tarlat'])
    out['hit'] = hit
    return out


def compare_delivered(records, *, method, target, target_frame,
                      aberration_correction, observer, radii, tarid,
                      frame=UVVS_SURFACE_FRAME):
    """Per-corner paired deltas, model minus delivered, for every record.

    Only rows whose delivered geometry is valid (``on_planet``) and whose
    DQI flags centre + all corners on-planet are compared. Deltas are
    degrees and, using the Mercury mean radius, km.

    Returns a list of dicts with ``bin_number``, per-corner ``dlat``/``dlon``
    (deg) and ``dist_km`` (great-circle at the delivered point), plus the
    centre.
    """
    re = float(radii[0])
    rows = []
    for rec in records:
        if not (rec['on_planet'] and rec['dqi_geometry_ok']):
            continue
        model = uvvs_surface_footprint(
            rec['et'], method=method, target=target,
            target_frame=target_frame, aberration_correction=aberration_correction,
            observer=observer, radii=radii, tarid=tarid, frame=frame)
        if not model['hit']:
            continue
        row = {'bin_number': rec['bin_number'], 'et': rec['et']}
        for i, name in enumerate(['centre', 'c1', 'c2', 'c3', 'c4']):
            dlat = model[name][1] - rec['latlon'][i, 0]
            dlon = (model[name][0] - rec['latlon'][i, 1] + 180) % 360 - 180
            lat0 = np.radians(rec['latlon'][i, 0])
            dist = re * np.hypot(np.radians(dlat),
                                 np.radians(dlon) * np.cos(lat0))
            row[f'{name}_dlat'] = dlat
            row[f'{name}_dlon'] = dlon
            row[f'{name}_km'] = dist
        rows.append(row)
    return rows
