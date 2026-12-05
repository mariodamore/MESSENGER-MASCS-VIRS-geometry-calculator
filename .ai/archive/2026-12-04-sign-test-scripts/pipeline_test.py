"""Test the SIS construction with the CORRECTED time base across granules:

  centre = bore(t0 + T/2),  c1 = bore(t0 + T),  c2 = bore(t0),
  c3/c4 = centre +- (iFOV width / 2) perpendicular to the sweep
  (width from the modelled FOV ring at t0 + T/2)

t0 = scs2e('1/MET.SPECTRUM_SUBSECONDS*1000 us') -- milliseconds into the
microsecond SCLK field-2 (messenger_2548.tsc, MODULI = (2^28, 1e6)).

Run: mertis env, from anywhere.
"""
import re
import sys
from pathlib import Path

import numpy as np
import spiceypy

MK = Path('/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_2012_2013_2014_2015.tm')
REC = dict(SC_TIME=(1, 4, '>u4'), PACKET_SUBSECONDS=(5, 2, '>u2'),
           INT_TIME=(7, 2, '>u2'), SPECTRUM_NUMBER=(23, 2, '>u2'),
           SPECTRUM_MET=(25, 4, '>u4'), SPECTRUM_SUBSECONDS=(29, 2, '>u2'),
           TARGET_LATITUDE_SET=(10311, 40, '>f8'), TARGET_LONGITUDE_SET=(10351, 40, '>f8'))
FOV_N = 120


def load(lbl):
    text = lbl.read_text(errors='replace')
    rec_bytes = int(re.search(r'RECORD_BYTES\s*=\s*(\d+)', text).group(1))
    dat = lbl.with_suffix('.DAT')
    if not dat.exists():
        dat = lbl.with_suffix('.dat')
    raw = np.fromfile(dat, dtype='S1').reshape(-1, rec_bytes)
    cols = {}
    for name, (s0, nb, dt) in REC.items():
        ch = raw[:, s0 - 1:s0 - 1 + nb].copy()
        cols[name] = (ch.view(dt).reshape(len(raw), nb // 8)
                      if name.endswith('_SET') else ch.view(dt).reshape(len(raw)))
    part = re.search(r'SPACECRAFT_CLOCK_START_COUNT\s*=\s*"(\d+)/', text).group(1)
    cols['_partition'] = part
    return cols


def main(lbl):
    cols = load(lbl)
    spiceypy.kclear()
    spiceypy.furnsh(str(MK))
    sc = spiceypy.bodn2c('MESSENGER')
    R = float(spiceypy.bodvrd('MERCURY', 'RADII', 3)[1][0])
    tarid = spiceypy.bodn2c('MERCURY')
    radii = spiceypy.bodvrd('MERCURY', 'RADII', 3)[1]
    shape, sframe, bsight, fid, bounds = spiceypy.getfov(spiceypy.bodn2c('MSGR_MASCS_VIRS'), 20)
    bn = bounds[0] / spiceypy.unorm(bounds[0])[1]
    fov = np.asarray([spiceypy.vrotv(bn, bsight, np.deg2rad(360 / FOV_N * a))
                      for a in range(FOV_N)])

    def bore(et):
        x = spiceypy.sincpt('ELLIPSOID', 'MERCURY', et, 'IAU_MERCURY',
                            'LT+S', 'MESSENGER', sframe, bsight)[0]
        r, lo, la = spiceypy.reclat(x)
        return np.degrees(lo), np.degrees(la)

    def ring(et):
        out = []
        for v in fov:
            x = spiceypy.sincpt('ELLIPSOID', 'MERCURY', et, 'IAU_MERCURY',
                                'LT+S', 'MESSENGER', sframe, v)[0]
            r, lo, la = spiceypy.reclat(x)
            out.append((np.degrees(lo), np.degrees(la)))
        return np.array(out)

    def tp(lo, la, lo0, la0):
        return np.array([np.radians(lo - lo0) * R * np.cos(np.radians(la0)),
                         np.radians(la - la0) * R])

    def dk(a, b, lo0, la0):
        return float(np.linalg.norm(tp(a[0], a[1], lo0, la0)
                                    - tp(b[0], b[1], lo0, la0)))

    met = cols['SPECTRUM_MET'].astype(np.int64)
    sub_ms = cols['SPECTRUM_SUBSECONDS'].astype(float)
    T = cols['INT_TIME'].astype(float) * 0.05
    lat, lon = cols['TARGET_LATITUDE_SET'], cols['TARGET_LONGITUDE_SET']
    et0 = np.array([spiceypy.scs2e(sc, f'{cols["_partition"]}/{m}.{int(s * 1000):06d}')
                    for m, s in zip(met, sub_ms)])

    # sample a subset of rows for speed (ring = 120 sincpts)
    idx = np.linspace(0, len(met) - 1, min(60, len(met))).astype(int)
    d = {k: [] for k in ('centre', 'uprange', 'downrange', 'port', 'starboard', 'across')}
    for i in idx:
        la0, lo0 = lat[i][0], lon[i][0]
        if not (-90 <= la0 <= 90) or abs(lon[i][1]) > 1e30 or T[i] <= 0:
            continue
        tm = et0[i] + T[i] / 2
        b0, bm, b1 = bore(et0[i]), bore(tm), bore(et0[i] + T[i])
        u = tp(b1[0], b1[1], b0[0], b0[1])
        s = np.linalg.norm(u)
        if s < 0.2:
            continue
        u /= s
        w = np.array([-u[1], u[0]])
        rxy = np.array([tp(*p, b0[0], b0[1]) for p in ring(tm)])
        width = float((rxy @ w).max() - (rxy @ w).min())
        ctr = np.array(tp(bm[0], bm[1], b0[0], b0[1]))
        model = {
            'centre': ctr,
            'uprange': ctr + (s + width) / 2 * u,
            'downrange': ctr - (s + width) / 2 * u,
            'port': ctr + width / 2 * w,
            'starboard': ctr - width / 2 * w,
        }
        for j, k in enumerate(['centre', 'uprange', 'downrange', 'port', 'starboard']):
            dxy = tp(lon[i][j], lat[i][j], b0[0], b0[1])
            d[k].append(float(np.linalg.norm(model[k] - dxy)))
        d['across'].append(width)
    n = len(d['centre'])
    med = {k: float(np.median(v)) for k, v in d.items()}
    return n, med


if __name__ == '__main__':
    REPO = Path('/lro3/mess_damo/ISSI_Galiano/code/MESSENGER-MASCS-VIRS-geometry-calculator')
    ARCH = Path('/lro3/mess_damo/mascs_pg_data_recover/messmas_2001/data/ddr')
    granules = [
        REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/'
        'data/ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl',
        ARCH / 'orb/virs/mascs20110717/vis/virsvd_orb_11198_002612.lbl',
        ARCH / 'ob2/virs/mascs20130207/vis/virsvd_ob2_13038_031409.lbl',
        ARCH / 'ob2/virs/mascs20130216/vis/virsvd_ob2_13047_084000.lbl',
        ARCH / 'ob3/virs/mascs20140303/vis/virsvd_ob3_14062_084724.lbl',
        ARCH / 'ob4/virs/mascs20141107/vis/virsvd_ob4_14311_140153.lbl',
    ]
    print(f'{"granule":28s} {"n":>4s}  {"centre":>7s} {"uprng":>7s} {"dnrng":>7s} '
          f'{"port":>7s} {"strbd":>7s}   median km, model(SIS midpoint) -> delivered')
    for g in granules:
        if not g.exists():
            print(f'{g.name:28s}  MISSING')
            continue
        n, med = main(g)
        print(f'{g.name:28s} {n:4d}  {med["centre"]:7.3f} {med["uprange"]:7.3f} '
              f'{med["downrange"]:7.3f} {med["port"]:7.3f} {med["starboard"]:7.3f}')
