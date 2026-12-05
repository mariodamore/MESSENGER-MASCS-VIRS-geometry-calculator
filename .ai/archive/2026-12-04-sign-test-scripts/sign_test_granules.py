"""Cross-orbit confirmation of the delivered c1/c2 swap (UPDATE-FOV-REPRODUCTION, step 1).

For every virsvd granule under a MASCS archive root, run the translation-independent
sign test from notebooks/SPICE_MASCS_update_reproduction.py:

  delivered c1 vs c2 relative to the centre, along the modelled boresight-sweep
  direction (u) and along the ground-track direction (gt).

SIS prediction: c1 ahead (~all), c2 behind (~none). The delivered bundled granule
votes the opposite on 419/420 rows.

Run with the `mertis` conda env (spiceypy 8.3.0, numpy, pandas):
  /home/damo_ma/.conda/envs/mertis/bin/python scripts_tmp/sign_test_granules.py
"""
import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import spiceypy

ARCHIVE = Path('/lro3/mess_damo/mascs_pg_data_recover/messmas_2001')
MK_DIR = Path('/lro3/mess_damo/messsp_1000/extras/mk_local')
MK_ANY = MK_DIR / 'msgr_2011_2012_2013_2014_2015.tm'
OUT = Path('scripts_tmp/sign_test_results.json')

# ---- binary table layout (label/virsvd.fmt) --------------------------------
REC_BYTES = 10458
COLS = dict(
    SPECTRUM_MET=(25, 4, '>u4'),
    SPECTRUM_SUBSECONDS=(29, 2, '>u2'),
    TARGET_LATITUDE_SET=(10311, 40, '>f8'),
    TARGET_LONGITUDE_SET=(10351, 40, '>f8'),
    INT_TIME=(7, 2, '>u2'),
)

sensor = 'MSGR_MASCS_VIRS'
target = 'MERCURY'
observer = 'MESSENGER'
target_frame = 'IAU_MERCURY'
METHOD = 'ELLIPSOID'          # the delivered geometry was computed on the ellipsoid
FOV_POINTS_N = 120
MIN_SWEEP_KM = 0.3


def metakernel_for(text):
    """Per-year mk_local metakernel, picked from the daily-CK names in the NOTE."""
    years = set(re.findall(r'msgr(\d{4})\d{4}\.bc', text))
    if years:
        cands = sorted(MK_DIR.glob(f'msgr_{max(years)}_*.tm'))
        if cands:
            return cands[0]
    return MK_ANY


def read_lbl(path):
    text = path.read_text(errors='replace')
    rec_bytes = int(re.search(r'RECORD_BYTES\s*=\s*(\d+)', text).group(1))
    file_records = int(re.search(r'FILE_RECORDS\s*=\s*(\d+)', text).group(1))
    dat = path.with_suffix('.DAT')
    if not dat.exists():
        dat = path.with_suffix('.dat')
    sclk = re.search(r'SPACECRAFT_CLOCK_START_COUNT\s*=\s*"([^"]+)"', text).group(1)
    return text, rec_bytes, file_records, dat, sclk


def read_rows(dat, rec_bytes, file_records):
    raw = np.fromfile(dat, dtype='S1').reshape(-1, rec_bytes)
    assert raw.shape[0] == file_records, f'{dat}: {raw.shape[0]} != {file_records}'
    out = {}
    for name, (start, nbytes, dt) in COLS.items():
        chunk = raw[:, start - 1:start - 1 + nbytes].copy()
        if name.endswith('_SET'):
            out[name] = chunk.view(dt).reshape(len(raw), nbytes // 8)
        else:
            out[name] = chunk.view(dt).reshape(len(raw))
    return out


# ---- kernel setup -----------------------------------------------------------
spiceypy.furnsh(str(MK_ANY))
n, radii = spiceypy.bodvrd(target, 'RADII', 3)
R = float(radii[0])
tarid = spiceypy.bodn2c(target)
sc_id = spiceypy.bodn2c(observer)
(shape, sensor_frame, bsight, fov_id, bounds) = spiceypy.getfov(spiceypy.bodn2c(sensor), 20)
bound_norm = bounds[0] / spiceypy.unorm(bounds[0])[1]
fov_points = np.asarray([spiceypy.vrotv(bound_norm, bsight,
                                        np.deg2rad(360 / FOV_POINTS_N * a))
                         for a in range(FOV_POINTS_N)])


def intersect(et_value, vector):
    """One ellipsoid intersection, (lon, lat) in degrees.

    `vector` is in the sensor frame (dref), as getfov returns it; the surface
    frame is IAU_MERCURY (fixref), observer MESSENGER.
    """
    x, y, z = spiceypy.sincpt(METHOD, target, et_value, target_frame,
                              'LT+S', observer, sensor_frame, vector)
    r, lon, lat = spiceypy.reclat(x)
    return np.degrees(lon), np.degrees(lat)


def boresight_at(et_value):
    return intersect(et_value, bsight)


def to_plane(lon, lat, lon0, lat0):
    return (np.radians(lon - lon0) * R * np.cos(np.radians(lat0)),
            np.radians(lat - lat0) * R)


def az_deg(east, north):
    return np.degrees(np.arctan2(east, north)) % 360


def gt_az_vec(et_value):
    state = spiceypy.spkezr(observer, et_value, target_frame, 'NONE', target)[0]
    r_hat = state[:3] / np.linalg.norm(state[:3])
    e_hat = np.cross([0.0, 0.0, 1.0], r_hat)
    e_hat /= np.linalg.norm(e_hat)
    n_hat = np.cross(r_hat, e_hat)
    az = np.radians(az_deg(np.dot(state[3:], e_hat), np.dot(state[3:], n_hat)))
    return np.array([np.sin(az), np.cos(az)])


results = []
granules = sorted(ARCHIVE.glob('data/ddr/*/virs/*/vis/virsvd_*.lbl'))
print(f'{len(granules)} virsvd granules')
for gi, lbl_path in enumerate(granules):
    t0 = time.perf_counter()
    text, rec_bytes, file_records, dat, sclk = read_lbl(lbl_path)
    if not dat.exists():
        print(f'SKIP {lbl_path.name}: no .dat')
        continue
    cols = read_rows(dat, rec_bytes, file_records)
    n_rows = len(cols['SPECTRUM_MET'])

    mk = metakernel_for(text)
    spiceypy.kclear()
    spiceypy.furnsh(str(mk))

    # time base: MET + subseconds, with the SCLK partition from the .lbl
    partition = sclk.split('/')[0]
    ets = np.array([
        spiceypy.scs2e(sc_id, f'{partition}/{m}.{ss:03d}')
        for m, ss in zip(cols['SPECTRUM_MET'], cols['SPECTRUM_SUBSECONDS'])])
    int_time_s = cols['INT_TIME'].astype(float) * 0.05

    lat = cols['TARGET_LATITUDE_SET']
    lon = cols['TARGET_LONGITUDE_SET']

    votes = dict(c1_ahead=0, c2_ahead=0, c1_gt=0, c2_gt=0, n=0)
    sweeps = []
    for i in range(n_rows):
        la0, lo0 = lat[i][0], lon[i][0]
        if not (-90 <= la0 <= 90) or abs(lon[i][1]) > 1e30:
            continue
        et_i = ets[i]
        T = int_time_s[i]
        b0, b1 = boresight_at(et_i), boresight_at(et_i + T)
        sx, sy = to_plane(b1[0], b1[1], b0[0], b0[1])
        s = float(np.hypot(sx, sy))
        sweeps.append(s)
        if s < MIN_SWEEP_KM:
            continue
        u = np.array([sx, sy]) / s
        votes['n'] += 1
        for idx, k1, k2 in [(1, 'c1_ahead', 'c1_gt'), (2, 'c2_ahead', 'c2_gt')]:
            vx, vy = to_plane(lon[i][idx], lat[i][idx], lo0, la0)
            votes[k1] += int(np.array([vx, vy]) @ u > 0)
            votes[k2] += int(np.array([vx, vy]) @ gt_az_vec(et_i) > 0)

    res = dict(
        granule=lbl_path.name.replace('.lbl', ''),
        rel=str(lbl_path.relative_to(ARCHIVE)),
        metakernel=mk.name,
        n_rows=int(n_rows),
        n_voted=int(votes['n']),
        c1_ahead=int(votes['c1_ahead']),
        c2_ahead=int(votes['c2_ahead']),
        c1_gt=int(votes['c1_gt']),
        c2_gt=int(votes['c2_gt']),
        int_time=sorted(set(int_time_s.tolist())),
        sweep_mean=float(np.mean(sweeps)) if sweeps else None,
        seconds=time.perf_counter() - t0,
    )
    results.append(res)
    print(f"[{gi+1}/{len(granules)}] {res['granule']}: c1 ahead {res['c1_ahead']}/{res['n_voted']}, "
          f"c2 ahead {res['c2_ahead']}/{res['n_voted']} (gt: {res['c1_gt']}/{res['n_voted']}, "
          f"{res['c2_gt']}/{res['n_voted']}) [{res['seconds']:.0f}s, {mk.name}]")

OUT.write_text(json.dumps(results, indent=1))
print(f'\nwrote {OUT}')

df = pd.DataFrame(results)
print(df[['granule', 'n_rows', 'n_voted', 'c1_ahead', 'c2_ahead', 'c1_gt', 'c2_gt']]
      .to_string(index=False))
tot = df[['c1_ahead', 'c2_ahead', 'c1_gt', 'c2_gt', 'n_voted']].sum()
print(f'\nTOTAL: c1 ahead {tot.c1_ahead}/{tot.n_voted}, c2 ahead {tot.c2_ahead}/{tot.n_voted}; '
      f'ground-track: c1 {tot.c1_gt}/{tot.n_voted}, c2 {tot.c2_gt}/{tot.n_voted}')
