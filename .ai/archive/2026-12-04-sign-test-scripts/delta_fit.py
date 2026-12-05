"""Fit the per-row time offset delta between the delivered CDR footprint centre and
the modelled boresight, then regress it against the timing fields the original
pipeline could have used.

delta_row solves:   CDR_centre ~ bore(ET + delta)

Estimator: project (CDR centre - bore(ET)) on the sweep unit vector u and divide by
the sweep speed (verified against a direct 2-D scan on a row subset).

Candidate rules to test:
  A. delta = INT_TIME                    (centre at end of integration)
  B. delta = packet-based: t_packet + C - t_spectrum
  C. delta = SPECTRUM_UTC_TIME (1 s truncated) based
Run with the mertis env from the repo root.
"""
import re
import sys
from pathlib import Path

import numpy as np
import spiceypy

REPO = Path(__file__).resolve().parents[3]
LBL = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/'
       'data/ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl')
MK = Path('/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_2012_2013_2014_2015.tm')

REC = dict(
    SC_TIME=(1, 4, '>u4'),
    PACKET_SUBSECONDS=(5, 2, '>u2'),   # unit 5 ms
    INT_TIME=(7, 2, '>u2'),            # unit 0.05 s
    INT_COUNT=(9, 2, '>u2'),
    SPECTRUM_NUMBER=(23, 2, '>u2'),
    SPECTRUM_MET=(25, 4, '>u4'),
    SPECTRUM_SUBSECONDS=(29, 2, '>u2'),
    TARGET_LATITUDE_SET=(10311, 40, '>f8'),
    TARGET_LONGITUDE_SET=(10351, 40, '>f8'),
)

text = LBL.read_text(errors='replace')
rec_bytes = int(re.search(r'RECORD_BYTES\s*=\s*(\d+)', text).group(1))
raw = np.fromfile(LBL.with_suffix('.dat'), dtype='S1').reshape(-1, rec_bytes)
cols = {}
for name, (s0, nb, dt) in REC.items():
    ch = raw[:, s0 - 1:s0 - 1 + nb].copy()
    cols[name] = (ch.view(dt).reshape(len(raw), nb // 8)
                  if name.endswith('_SET') else ch.view(dt).reshape(len(raw)))

# SPECTRUM_UTC_TIME: find it in the fmt (fixed-width string)
fmt = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/'
       'label/virsvd.fmt').read_text()
m = re.search(r'NAME\s*=\s*SPECTRUM_UTC_TIME.*?START_BYTE\s*=\s*(\d+).*?BYTES\s*=\s*(\d+)',
              fmt, re.DOTALL)
utc_start, utc_bytes = int(m.group(1)), int(m.group(2))
utc_raw = raw[:, utc_start - 1:utc_start - 1 + utc_bytes]
utc_str = np.array([row.tobytes().decode(errors='replace').strip() for row in utc_raw])
print(f'SPECTRUM_UTC_TIME: bytes {utc_start}..{utc_start+utc_bytes-1}, '
      f'first = {utc_str[0]!r}')

spiceypy.kclear()
spiceypy.furnsh(str(MK))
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

# per-row delta from the along-sweep projection
deltas = np.full(len(raw), np.nan)
sweeps = np.zeros(len(raw))
for i in range(len(raw)):
    b0, b1 = bore(ets[i]), bore(ets[i] + T[i])
    d = tp(b1[0], b1[1], b0[0], b0[1])
    s = float(np.linalg.norm(d))
    sweeps[i] = s
    if s < 0.2 or T[i] <= 0:
        continue
    u = d / s
    v = s / T[i]                                   # km/s sweep speed
    ctr = tp(lon[i][0], lat[i][0], b0[0], b0[1])
    deltas[i] = float(ctr @ u) / v

ok = ~np.isnan(deltas)
print(f'\nfitted delta on {ok.sum()}/{len(raw)} rows: '
      f'mean {deltas[ok].mean():.3f} s, std {deltas[ok].std():.3f}, '
      f'median {np.median(deltas[ok]):.3f}')

# --- candidate rules ---------------------------------------------------------
sc_t = cols['SC_TIME'].astype(float)
pkt_sub = cols['PACKET_SUBSECONDS'].astype(float) * 0.005   # 5 ms units -> s
spec_num = cols['SPECTRUM_NUMBER'].astype(float)

# t_packet: spacecraft clock seconds of the packet start (MET seconds approx =
# SC_TIME + PACKET_SUBSECONDS; SPECTRUM_MET = SC_TIME + floor(num*period*0.05))
t_spec = met + sub / 1000.0
t_packet = sc_t + pkt_sub

rules = {
    'A: delta = INT_TIME (end of integration)': T,
    'A2: delta = 1.0 s flat': np.full(len(raw), 1.0),
    'B1: t_packet + T - t_spec': (t_packet + T - t_spec),
    'B2: t_packet + 1.0 - t_spec': (t_packet + 1.0 - t_spec),
    'B3: t_packet - t_spec': (t_packet - t_spec),
}
# C: UTC-truncation rule: utc2et(SPECTRUM_UTC_TIME) uses the truncated second;
# in MET terms that is floor(t_spec) if MET and UTC seconds align.
t_utc_trunc = np.floor(t_spec)
rules['C1: floor(t_spec) + T - t_spec'] = t_utc_trunc + T - t_spec
rules['C2: floor(t_spec) + 1 - t_spec'] = t_utc_trunc + 1.0 - t_spec

print('\nrule                                        mean    std   p90|res|  corr')
d_ref = deltas
for name, pred in rules.items():
    res = d_ref - pred
    m_ = ~np.isnan(res)
    corr = np.corrcoef(d_ref[m_], pred[m_])[0, 1] if m_.sum() > 2 else np.nan
    print(f'{name:42s} {res[m_].mean():+7.3f} {res[m_].std():6.3f} '
          f'{np.percentile(np.abs(res[m_]), 90):8.3f}  {corr:+.3f}')

# residual structure of the best rule: per-row index pattern
best = min(rules.items(), key=lambda kv: np.nanstd(d_ref - kv[1]))
res = d_ref - best[1]
print(f'\nbest rule: {best[0]}')
print('mean residual by row%4:', {k: float(np.nanmean(res[ok & (np.arange(len(raw)) % 4 == k)]))
                                  for k in range(4)})
print('mean residual by row%5:', {k: float(np.nanmean(res[ok & (np.arange(len(raw)) % 5 == k)]))
                                  for k in range(5)})

# does the residual track anything? correlations with timing fields
for fname, arr in [('SPECTRUM_SUBSECONDS', sub), ('PACKET_SUBSECONDS_s', pkt_sub),
                   ('SPECTRUM_NUMBER', spec_num), ('INT_TIME_s', T),
                   ('frac(t_spec)', t_spec - np.floor(t_spec)),
                   ('frac(SC_TIME+pkt)', (t_packet) % 1)]:
    m_ = ok & ~np.isnan(arr)
    if m_.sum() > 10:
        print(f'corr(residual, {fname:22s}) = {np.corrcoef(res[m_], arr[m_])[0, 1]:+.3f}')

# direct 2-D check on a few rows: is the projection estimator right?
print('\ndirect scan check (min |CDR ctr - bore(ET+d)| over d):')
for i in [10, 100, 200, 300]:
    grid = np.arange(-0.5, 3.0, 0.01)
    dist = [np.linalg.norm(tp(lon[i][0], lat[i][0], *bore(ets[i] + d))) for d in grid]
    print(f'  row {i}: scan delta = {grid[int(np.argmin(dist))]:.2f} s, '
          f'projection = {deltas[i]:.2f} s')
