"""Which time tag did the original CDR pipeline use?

For each candidate time base t_tag, measure how far the delivered footprint centre
sits from the modelled boresight at that tag (and at tag+INT_TIME), in km,
on the tangent plane. The best rule minimises the delivered-centre distance.

Candidates (MET = SPECTRUM_MET as integer seconds):
  met          : scs2e(MET)
  met_pkt      : scs2e(MET + PACKET_SUBSECONDS*5ms)   (constant per packet)
  met_sub      : scs2e(MET + SPECTRUM_SUBSECONDS/1000) (notebook's, sawtooth)
  met_mid      : met_pkt + INT_TIME/2
  met_pkt_end  : met_pkt + INT_TIME
  utc          : utc2et(SPECTRUM_UTC_TIME) (1 s truncated)
"""
import re
import sys
from pathlib import Path

import numpy as np
import spiceypy

REPO = Path(__file__).resolve().parents[3]


def load(lbl):
    REC = dict(
        SC_TIME=(1, 4, '>u4'), PACKET_SUBSECONDS=(5, 2, '>u2'),
        INT_TIME=(7, 2, '>u2'), SPECTRUM_NUMBER=(23, 2, '>u2'),
        SPECTRUM_MET=(25, 4, '>u4'), SPECTRUM_SUBSECONDS=(29, 2, '>u2'),
        TARGET_LATITUDE_SET=(10311, 40, '>f8'), TARGET_LONGITUDE_SET=(10351, 40, '>f8'),
    )
    text = lbl.read_text(errors='replace')
    rec_bytes = int(re.search(r'RECORD_BYTES\s*=\s*(\d+)', text).group(1))
    raw = np.fromfile(lbl.with_suffix('.dat') if lbl.with_suffix('.dat').exists()
                      else lbl.with_suffix('.DAT'), dtype='S1').reshape(-1, rec_bytes)
    cols = {}
    for name, (s0, nb, dt) in REC.items():
        ch = raw[:, s0 - 1:s0 - 1 + nb].copy()
        cols[name] = (ch.view(dt).reshape(len(raw), nb // 8)
                      if name.endswith('_SET') else ch.view(dt).reshape(len(raw)))
    return cols


def main(lbl, mk):
    cols = load(lbl)
    spiceypy.kclear()
    spiceypy.furnsh(str(mk))
    sc_id = spiceypy.bodn2c('MESSENGER')
    R = float(spiceypy.bodvrd('MERCURY', 'RADII', 3)[1][0])
    shape, sframe, bsight, fid, bounds = spiceypy.getfov(spiceypy.bodn2c('MSGR_MASCS_VIRS'), 20)

    def bore(et):
        x = spiceypy.sincpt('ELLIPSOID', 'MERCURY', et, 'IAU_MERCURY',
                            'LT+S', 'MESSENGER', sframe, bsight)[0]
        r, lo, la = spiceypy.reclat(x)
        return np.degrees(lo), np.degrees(la)

    def tp(lo, la, lo0, la0):
        return np.array([np.radians(lo - lo0) * R * np.cos(np.radians(la0)),
                         np.radians(la - la0) * R])

    met = cols['SPECTRUM_MET'].astype(np.int64)
    sub = cols['SPECTRUM_SUBSECONDS'].astype(float) / 1000.0
    pkt = cols['PACKET_SUBSECONDS'].astype(float) * 0.005
    T = cols['INT_TIME'].astype(float) * 0.05
    lat, lon = cols['TARGET_LATITUDE_SET'], cols['TARGET_LONGITUDE_SET']

    et_met = np.array([spiceypy.scs2e(sc_id, f'1/{m}.000') for m in met])
    et_pkt = np.array([spiceypy.scs2e(sc_id, f'1/{m}.{int(p*1000):03d}')
                       for m, p in zip(met, pkt)])
    et_sub = np.array([spiceypy.scs2e(sc_id, f'1/{m}.{int(s*1000):03d}')
                       for m, s in zip(met, sub)])

    cands = {
        'met                    (MET only)': et_met,
        'met_pkt                (MET+packet sub)': et_pkt,
        'met_sub                (MET+SPECTRUM_SUBSEC)': et_sub,
        'met_pkt + T/2': et_pkt + T / 2,
        'met_pkt + T': et_pkt + T,
        'met     + T': et_met + T,
        'met_sub + T': et_sub + T,
        'met_sub + T/2': et_sub + T / 2,
    }
    out = {}
    for name, et in cands.items():
        d = []
        for i in range(len(met)):
            la0, lo0 = lat[i][0], lon[i][0]
            if not (-90 <= la0 <= 90) or abs(lon[i][1]) > 1e30 or T[i] <= 0:
                continue
            b = bore(et[i])
            v = tp(lon[i][0], lat[i][0], b[0], b[1])
            d.append(float(np.linalg.norm(v)))
        out[name] = (np.mean(d), np.median(d), np.percentile(d, 90))
    return out, len(met), T


if __name__ == '__main__':
    mk = Path('/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_2012_2013_2014_2015.tm')
    lbl = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/'
           'data/ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl')
    out, n, T = main(lbl, mk)
    print(f'bundled granule, {n} rows, INT_TIME {set(T.tolist())} s')
    print(f'{"candidate time tag":42s} {"mean":>7s} {"median":>7s} {"p90":>7s}  (km, delivered centre -> bore(tag))')
    for name, (m_, med, p90) in sorted(out.items(), key=lambda kv: kv[1][1]):
        print(f'{name:42s} {m_:7.3f} {med:7.3f} {p90:7.3f}')
