import sys, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, '/lro3/mess_damo/ISSI_Galiano/code/MESSENGER-MASCS-VIRS-geometry-calculator')
from pathlib import Path
import numpy as np
import spiceypy
from msgmascsgeo import spicefuncs

REC = 10458
COLS = dict(SPECTRUM_MET=(25,4,'>u4'), SPECTRUM_SUBSECONDS=(29,2,'>u2'),
            INT_TIME=(7,2,'>u2'),
            TARGET_LATITUDE_SET=(10311,40,'>f8'), TARGET_LONGITUDE_SET=(10351,40,'>f8'))
R = Path('/lro3/mess_damo/mascs_pg_data_recover/messmas_2001')
CASES = [
    ('orb 11198 (2011-07-17, nadir control)',
     R/'data/ddr/orb/virs/mascs20110717/vis/virsvd_orb_11198_002612.lbl',
     '/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_v10.tm'),
    ('ob4 14311 (2014-11-07, parked-platform control)',
     R/'data/ddr/ob4/virs/mascs20141107/vis/virsvd_ob4_14311_140153.lbl',
     '/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2014_v04.tm'),
    ('ob2 13038 (2013-02-07, off-nadir)',
     R/'data/ddr/ob2/virs/mascs20130207/vis/virsvd_ob2_13038_031409.lbl',
     '/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2013_v06.tm'),
    ('ob2 13047 (2013-02-16, off-nadir)',
     R/'data/ddr/ob2/virs/mascs20130216/vis/virsvd_ob2_13047_084000.lbl',
     '/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2013_v06.tm'),
]
for name, lbl, mk in CASES:
    if not lbl.exists():
        print('==', name, 'MISSING'); continue
    dat = lbl.with_suffix('.dat')
    raw = np.fromfile(dat, dtype='S1').reshape(-1, REC)
    n = raw.shape[0]
    def col(nm, row):
        s, nb, dt = COLS[nm]
        return np.frombuffer(raw[row, s-1:s-1+nb].copy(), dtype=dt)
    spiceypy.kclear(); spiceypy.furnsh(mk)
    shape, sensor_frame, bsight, fid, bounds = spiceypy.getfov(-236620, 20)
    _, radii = spiceypy.bodvrd('MERCURY', 'RADII', 3)
    bound_norm = bounds[0]/spiceypy.unorm(bounds[0])[1]
    fov_points = np.asarray([spiceypy.vrotv(bound_norm, bsight, np.deg2rad(360/720*a)) for a in range(720)])
    per_point = {k: [] for k in ('centre','c1','c2','c3','c4')}
    skipped = 0
    for i in list(np.linspace(0, n-1, min(20, n)).astype(int)):
        metv = int(col('SPECTRUM_MET', i)[0]); subv = int(col('SPECTRUM_SUBSECONDS', i)[0])
        T = float(col('INT_TIME', i)[0]) * 0.05
        dlat = col('TARGET_LATITUDE_SET', i); dlon = col('TARGET_LONGITUDE_SET', i)
        if not (-90 <= dlat[0] <= 90) or abs(dlon[1]) > 1e30 or T <= 0:
            skipped += 1; continue
        et = spicefuncs.spectrum_et(metv, subv, partition=(1 if 'orb' in str(lbl) else 2))
        try:
            fp = spicefuncs.sis_footprint(float(et), T, bsight, 'ELLIPSOID', 'MERCURY', 'IAU_MERCURY',
                                          'LT+S', 'MESSENGER', sensor_frame, radii, 199, fov_points)
        except Exception:
            skipped += 1; continue
        mlat = np.array([fp['centre'][1], fp['c1'][1], fp['c2'][1], fp['c3'][1], fp['c4'][1]])
        mlon = np.array([fp['centre'][0], fp['c1'][0], fp['c2'][0], fp['c3'][0], fp['c4'][0]])
        d = np.sqrt((mlat-dlat)**2 + ((mlon-dlon)*np.cos(np.deg2rad(dlat)))**2)
        for j, k in enumerate(('centre','c1','c2','c3','c4')):
            per_point[k].append(d[j]*np.pi/180*radii[1])
    print('== %s  (rows %d, skipped %d)' % (name, n, skipped)); print('   (no valid rows)' if not per_point['centre'] else '')
    for k, v in per_point.items():
        v = np.array(v)
        if len(v):
            print('   %-7s median %8.3f km   mean %8.3f' % (k, np.median(v), v.mean()))
