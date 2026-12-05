"""Second look: delta = c + b*frac(t_spec)? And what is the row spacing / PERIOD?"""
import re
from pathlib import Path

import numpy as np
import spiceypy

REPO = Path(__file__).resolve().parents[3]
LBL = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/'
       'data/ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl')
MK = Path('/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_2012_2013_2014_2015.tm')
REC = dict(
    SC_TIME=(1, 4, '>u4'), PACKET_SUBSECONDS=(5, 2, '>u2'),
    INT_TIME=(7, 2, '>u2'), INT_COUNT=(9, 2, '>u2'),
    SPECTRUM_NUMBER=(23, 2, '>u2'), SPECTRUM_MET=(25, 4, '>u4'),
    SPECTRUM_SUBSECONDS=(29, 2, '>u2'),
    TARGET_LATITUDE_SET=(10311, 40, '>f8'), TARGET_LONGITUDE_SET=(10351, 40, '>f8'),
)
rec_bytes = int(re.search(r'RECORD_BYTES\s*=\s*(\d+)', LBL.read_text(errors='replace')).group(1))
raw = np.fromfile(LBL.with_suffix('.dat'), dtype='S1').reshape(-1, rec_bytes)
cols = {}
for name, (s0, nb, dt) in REC.items():
    ch = raw[:, s0 - 1:s0 - 1 + nb].copy()
    cols[name] = (ch.view(dt).reshape(len(raw), nb // 8)
                  if name.endswith('_SET') else ch.view(dt).reshape(len(raw)))

spiceypy.kclear(); spiceypy.furnsh(str(MK))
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

met = cols['SPECTRUM_MET'].astype(float)
sub = cols['SPECTRUM_SUBSECONDS'].astype(float)
T = cols['INT_TIME'].astype(float) * 0.05
lat, lon = cols['TARGET_LATITUDE_SET'], cols['TARGET_LONGITUDE_SET']
ets = np.array([spiceypy.scs2e(sc_id, f'1/{int(m)}.{int(s):03d}') for m, s in zip(met, sub)])

dm = np.diff(met)
print('MET row spacing: unique diffs', dict(zip(*np.unique(dm, return_counts=True))))
print('SPECTRUM_NUMBER diffs:', dict(zip(*np.unique(np.diff(cols["SPECTRUM_NUMBER"]), return_counts=True))))
print('INT_COUNT set:', np.unique(cols['INT_COUNT']), ' INT_TIME set:', np.unique(cols['INT_TIME']))
print('SC_TIME - MET first rows:', (cols['SC_TIME'] - cols['SPECTRUM_MET'])[:10])
print('PACKET_SUBSECONDS*5ms first rows:', (cols['PACKET_SUBSECONDS'] * 0.005)[:10])
print('sub first 12:', sub[:12])

deltas = np.full(len(raw), np.nan)
for i in range(len(raw)):
    b0, b1 = bore(ets[i]), bore(ets[i] + T[i])
    d = tp(b1[0], b1[1], b0[0], b0[1])
    s = float(np.linalg.norm(d))
    if s < 0.2 or T[i] <= 0:
        continue
    u = d / s
    ctr = tp(lon[i][0], lat[i][0], b0[0], b0[1])
    deltas[i] = float(ctr @ u) / (s / T[i])

ok = ~np.isnan(deltas)
frac = sub / 1000.0
A = np.column_stack([np.ones(ok.sum()), frac[ok]])
coef, *_ = np.linalg.lstsq(A, deltas[ok], rcond=None)
pred = coef[0] + coef[1] * frac
res = deltas - pred
print(f'\nfit delta = {coef[0]:.4f} + {coef[1]:.4f} * frac(sub):  '
      f'residual std {np.nanstd(res[ok]):.3f} s')
print('residual by row%4:', {k: float(np.nanmean(res[ok & (np.arange(len(raw)) % 4 == k)]))
                            for k in range(4)})
print('delta by frac-bin:',
      {f'{lo:.1f}-{lo+0.2:.1f}': float(np.nanmean(deltas[ok & (frac >= lo) & (frac < lo + 0.2)]))
       for lo in np.arange(0, 1.0, 0.2)})

# candidate: delta = T + frac(sub) exactly?
r2 = deltas - (T + frac)
print(f'\ndelta - (T + frac(sub)):  mean {np.nanmean(r2[ok]):+.3f}  std {np.nanstd(r2[ok]):.3f}')
r3 = deltas - (T + frac - 0.25)
print(f'delta - (T + frac - 0.25): mean {np.nanmean(r3[ok]):+.3f}  std {np.nanstd(r3[ok]):.3f}')
# and the co-add interpretation: centre at middle of the co-added group of 4?
# group start time = ET of row - (i%4)*spacing? spacing = period*0.05
print('\nresidual of A (delta-T) vs sub scatter (first 24 rows):')
for i in range(24):
    if ok[i]:
        print(f'  row {i:2d}: sub={sub[i]:5.0f}  delta-T = {deltas[i]-T[i]:+.3f}')
