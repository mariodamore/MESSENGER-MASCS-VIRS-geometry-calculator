"""Utilities to calculate geometric variables via spiceypy.

After the 0.2.0 break (ADR-007) this module keeps the time conversion and the
SIS footprint construction; the per-primitive geometry lives in
``msgmascsgeo.fields`` (ADR-003), which ``sis_footprint`` drives through the
registry.
"""
import spiceypy
import numpy as np

from . import fields


def spectrum_et(met, subseconds_ms, partition=1, spacecraft='MESSENGER'):
    """ET of the start of one MASCS spectrum, from SPECTRUM_MET + SPECTRUM_SUBSECONDS.

    ``SPECTRUM_SUBSECONDS`` is in **milliseconds** (virsvd.fmt), but MESSENGER SCLK
    field 2 counts **microseconds** (``SCLK01_MODULI = (2**28, 1e6)`` in
    ``messenger_*.tsc``). The SCLK string must therefore carry ``ms * 1000``;
    writing the millisecond value directly after the decimal point silently
    truncates the time tag to at most 1 ms of real subsecond information, which
    displaced every modelled footprint by up to half a sweep.

    Parameters
    ----------
    met : int
        ``SPECTRUM_MET`` (whole seconds).
    subseconds_ms : float
        ``SPECTRUM_SUBSECONDS`` in milliseconds (0..1000).
    partition : int
        SCLK partition, from ``SPACECRAFT_CLOCK_START_COUNT`` ("1/..." or "2/...").
    """
    sc_id = spiceypy.bodn2c(spacecraft)
    # float() first: these arrive as numpy uint16/uint32, and uint16 * 1000 wraps
    met = int(float(met))
    us = int(round(float(subseconds_ms) * 1000))
    return spiceypy.scs2e(sc_id, f'{partition}/{met}.{us:06d}')


def sis_footprint(et_start, int_time_s, boresight,
                  method, target, target_frame, aberration_correction,
                  observer, sensor_frame, radii, tarid, fov_points):
    """The delivered CDR footprint construction, verbatim from the SIS.

    Reproduces ``TARGET_LATITUDE_SET`` / ``TARGET_LONGITUDE_SET``
    (VIRS_CDR_DDR_DAP_SIS sec. 5.4.3 / 6.3, figure 4), measured against the
    archive on nadir granules to 0.15 km median per point (2026-12-04):

    * centre = boresight at the middle of the integration, ``t0 + T/2``;
    * c1 (uprange/lead) = boresight at ``t0 + T``;
    * c2 (downrange/trailing) = boresight at ``t0``;
    * c3/c4 (port/starboard) = centre +/- half the instantaneous iFOV width,
      perpendicular to the sweep; port is left of the ground-track velocity.

    The long axis carries the swept extent (|boresight displacement| + iFOV
    width); the footprint is drawn symmetric about the midpoint. Valid for
    parked-platform (nadir) observations. The FK fixes MSGR_MASCS_VIRS to the
    spacecraft bus; no mission CK carries a MASCS pivot-platform attitude, but
    that costs nothing: off-nadir ob2 (2013) granules reproduce from the plain
    bus CKs to ~0.1 deg once the SCLK is decoded in partition 2 (the labels
    say ``SPACECRAFT_CLOCK_START_COUNT = "2/..."`` — an earlier "missing
    attitude kernel" diagnosis was a partition-1 ET bug, 2026-12-08). For ob3
    (2014) the kernels resolve every row, but the delivered geometry in that
    DDR product is itself offset by a rigid ~17 deg; flagged to the provider.

    Parameters
    ----------
    et_start : float
        ET of the start of the integration (see :func:`spectrum_et`).
    int_time_s : float
        Integration time in seconds (``INT_TIME * 0.05``).
    boresight : sequence
        Boresight vector in ``sensor_frame``, as ``spiceypy.getfov`` returns it.

    Returns
    -------
    dict with keys ``centre, c1, c2, c3, c4`` — (lon, lat) tuples in degrees —
    plus ``sweep_km``, ``width_km`` and ``axis_az_deg`` diagnostics.
    """
    def _intersect(et, vector):
        # geometry only: two primitives, via the ADR-003 registry
        plan = fields.plan_fields(['geometry'])
        r = fields.evaluate_fields(
            plan, et=et, method=method, target=target,
            target_frame=target_frame, aberration_correction=aberration_correction,
            observer=observer, sensor_frame=sensor_frame, radii=radii,
            tarid=tarid, vector=vector)
        return r['tarlon'], r['tarlat']

    R = float(radii[0])

    def _plane(lon, lat, lon0, lat0):
        return np.array([np.radians(lon - lon0) * R * np.cos(np.radians(lat0)),
                         np.radians(lat - lat0) * R])

    def _unplane(x, y, lon0, lat0):
        return (lon0 + np.degrees(x / (R * np.cos(np.radians(lat0)))),
                lat0 + np.degrees(y / R))

    et_mid = et_start + int_time_s / 2
    et_end = et_start + int_time_s
    b0 = _intersect(et_start, boresight)
    bm = _intersect(et_mid, boresight)
    b1 = _intersect(et_end, boresight)

    # sweep axis: displacement of the boresight over the integration, on the
    # tangent plane anchored at the start boresight
    sx, sy = _plane(b1[0], b1[1], b0[0], b0[1])
    sweep = float(np.hypot(sx, sy))
    u = np.array([sx, sy]) / sweep if sweep > 0 else np.array([0.0, 1.0])
    w = np.array([-u[1], u[0]])

    # instantaneous iFOV width across the sweep, at the midpoint epoch
    ring = np.array([_plane(*_intersect(et_mid, v), b0[0], b0[1]) for v in fov_points])
    width = float((ring @ w).max() - (ring @ w).min())

    cm = _plane(bm[0], bm[1], b0[0], b0[1])
    pts = {
        'centre': bm,
        'c1': _unplane(*(cm + (sweep + width) / 2 * u), b0[0], b0[1]),
        'c2': _unplane(*(cm - (sweep + width) / 2 * u), b0[0], b0[1]),
        'c3': _unplane(*(cm + width / 2 * w), b0[0], b0[1]),
        'c4': _unplane(*(cm - width / 2 * w), b0[0], b0[1]),
    }
    pts['sweep_km'] = sweep
    pts['width_km'] = width
    pts['axis_az_deg'] = float(np.degrees(np.arctan2(u[0], u[1])) % 360)
    return pts
