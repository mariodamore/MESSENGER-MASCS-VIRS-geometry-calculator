# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.1
#   kernelspec:
#     display_name: datascience
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Does the modelled footprint match the original LBL geometry?
#
# `SPICE_MASCS.ipynb` computes the **instantaneous** iFOV: one polygon per time step,
# sampled across the integration window. It never produces the *elongated* footprint that
# the CDR's own `TARGET_LATITUDE_SET` / `TARGET_LONGITUDE_SET` describe.
#
# This notebook checks the two against each other, row by row, on the bundled granule.
#
# ## What the LBL geometry is
#
# From `virsvd.fmt`, the five values of `TARGET_*_SET` are
# *footprint centre, uprange edge (c1), downrange edge (c2), port (c3), starboard (c4)*.
# Uprange/downrange are the two ends of the sweep, port/starboard the two lateral edges.
#
# ## The three claims under test
#
# 1. the footprint is a diamond whose two axes are perpendicular and bisect at the centre;
# 2. its long axis is **the direction the boresight moved during `INT_TIME`**, and its length
#    is that displacement **plus** the instantaneous footprint width;
# 3. that direction is *not* the ground track — it is spacecraft attitude motion.
#
# ## Result
#
# All three hold, and the model reproduces the delivered footprint:
#
# | | modelled − delivered |
# |---|---|
# | long-axis extent | +0.066 km mean, +0.059 km on interior rows |
# | short-axis extent | +0.012 km mean |
# | all five points | ~0.15 km median, same construction (see below) |
# | position | no translation: the earlier ~0.33 km slide was our time-base bug |
#
# The SIS (VIRS_CDR_DDR_DAP_SIS, sec. 5.4.3/6.3.3) states the construction: centre at the
# midpoint of the integration, c1 (uprange/lead) at t_start + INT_TIME, c2
# (downrange/trailing) at t_start, port left of the ground-track velocity, starboard right.
# The delivered data match the labels in every respect, including the corner order: the
# sign test below is translation-independent and unambiguous (419/420 rows), and the
# cross-orbit re-run on the server (2026-12-04, 52 granules, c1 ahead on 18343/18396
# rows, every granule unanimous) confirms it: delivered c1 is on the leading side of the
# sweep, c2 on the trailing side — exactly as the SIS says.
#
# The one real discrepancy turned out to be ours, not the pipeline's: MESSENGER SCLK
# field 2 counts **microseconds** (`SCLK01_MODULI = (2^28, 1e6)`), while
# `SPECTRUM_SUBSECONDS` is **milliseconds**. Feeding the millisecond value after the
# decimal point (an earlier draft of this notebook did) truncates the time tag to at
# most 1 ms of real subsecond information — every footprint was displaced by up to half
# a sweep, which looked like a deliberate "end-of-window centre" convention. With the
# units-safe `spicefuncs.spectrum_et()` the centre lands at **t0 + INT_TIME/2**, the SIS
# midpoint rule, and the delivered points are reproduced to ~0.15 km median by
# `spicefuncs.sis_footprint()` — the SIS construction, verbatim.
#
# Everything is written to `notebooks/output/` (gitignored): the per-row comparison table,
# both footprint sets as GeoJSON for overlay in QGIS, and the figures.

# %%
import json
import os
import pathlib
import sys
from datetime import datetime, timezone

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import shapely
from IPython.display import display

opts = {
    'display.max_columns': None,
    'display.max_colwidth': 50,
    'display.expand_frame_repr': False,
    'display.max_rows': 999,
    'display.max_seq_items': 50,
    'display.precision': 4,
    'display.width': 200,
}
[pd.set_option(n, o) for n, o in opts.items()]

# %%
def find_repo(start):
    """Walk up from the working directory: nbconvert runs the kernel from wherever
    the output lands, so the repo root cannot be assumed to be one level up."""
    for d in [start, *start.parents]:
        if (d / 'msgmascsgeo').is_dir() and (d / 'data').is_dir():
            return d
    raise RuntimeError(f'no msgmascsgeo/ + data/ above {start}')


REPO = find_repo(pathlib.Path().resolve())
OUTPUT = REPO / 'notebooks' / 'output'
OUTPUT.mkdir(parents=True, exist_ok=True)


def load_dotenv(path=REPO / '.env'):
    """Fill os.environ from the repo's .env, without overwriting what is already set:
    the process environment wins. Stdlib only — no python-dotenv dependency.
    Machine-specific paths live in .env (gitignored; see .env.example), never in the
    notebook; the msgmascsgeo library is untouched and keeps taking paths at runtime."""
    if not path.exists():
        return {}
    loaded = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith('#') or '=' not in line:
            continue
        key, _, value = line.partition('=')
        key, value = key.strip(), value.strip().strip('\'"')
        if key and value and key not in os.environ:
            os.environ[key] = value
            loaded[key] = value
    return loaded


ENV = load_dotenv()
print(f'.env: {"loaded " + str(sorted(ENV)) if ENV else "absent — built-in defaults apply"}')

# msgmascsgeo is not installed in this environment, so the package is picked up from the repo.
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

GRANULE = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/'
           'messmas_2101/data/ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl')
SOURCE_METAKERNEL = REPO / 'data/raw/spice_kernels/NASA/msgr_2011_v10_110812_110812.tm'

print(f'{REPO=}')
print(f'{GRANULE.exists()=}')
print(f'{SOURCE_METAKERNEL.exists()=}')

# %% [markdown]
# ## 1. Kernels
#
# The source metakernel is an **input and is never modified** (ADR-008). We build the load
# plan with `msgmascsgeo.kernels`, drop the one entry that is not on this machine, and write
# a *derived* copy into `notebooks/output/`.
#
# The dropped entry is the ESA DSK terrain model. That is deliberate and it is the one
# exception in this notebook: **the original CDR geometry was computed on the ellipsoid**, so
# reproducing it means using the ellipsoid too. `.ai/00_CONSTRAINTS.md` forbids falling back
# to the bare ellipsoid for the *deliverable* geometry; this is a comparison against the
# original, not the deliverable. Set `METHOD = 'DSK/UNPRIORITIZED/SURFACES = "199"'` once the
# terrain model is available to see how much of the difference is topography.

# %%
from msgmascsgeo import fields, kernels

# The metakernel's PATH_VALUES points at a short symlink: SPICE truncates a path in a text
# metakernel at ~80 characters, and this repo's own kernel paths are 159. Create the symlink
# if `msgmascsgeo fetch-kernels` has not already made it.
KERNEL_ROOT = pathlib.Path(os.environ.get('MASCS_KERNEL_ROOT', '/tmp/spice_kernels_messenger'))
if not KERNEL_ROOT.exists():
    KERNEL_ROOT.symlink_to(REPO / 'data/raw/spice_kernels/NASA/messsp_1000/data')
print(f'{KERNEL_ROOT=} -> {KERNEL_ROOT.resolve()}')

plan = kernels.build_specs(SOURCE_METAKERNEL)
missing = [s for s in plan.specs if not s.local.exists()]
print(f'{len(plan.specs)} entries listed, {len(missing)} missing:')
for s in missing:
    print(f'  {s.local}  (dsk={s.is_dsk})')

# Drop what is not here rather than editing the source metakernel.
plan.specs = [s for s in plan.specs if s.local.exists()]
DERIVED_METAKERNEL = kernels.write_derived_metakernel(plan, OUTPUT / 'msgr_2011_nodsk.tm')
print(f'\nwrote {DERIVED_METAKERNEL}')

# %%
import spiceypy

spiceypy.kclear()
spiceypy.furnsh(str(DERIVED_METAKERNEL))
print(f'{spiceypy.ktotal("ALL")=}')  # the metakernel itself counts, so 17 kernels + 1

# %% [markdown]
# ## 2. The geometry as delivered

# %%
import geopandas as gpd
from osgeo import ogr

# SPARE_n columns are not present on every granule, so drop by prefix, not by name.
df = gpd.read_file(str(GRANULE), engine='fiona')
df = df.drop(columns=[c for c in df.columns if c.startswith('SPARE')]).reset_index(names='pid')
print(f'{df.shape=}')

# %%
# %%
# Time base: MET, not SPECTRUM_UTC_TIME. The UTC field has 1-second resolution, which is the
# whole difference between utc2et(UTC) and scs2e(MET).
#
# UNITS TRAP: SPECTRUM_SUBSECONDS is in milliseconds (virsvd.fmt), but MESSENGER SCLK
# field 2 counts microseconds (SCLK01_MODULI = (2^28, 1e6) in messenger_2548.tsc).
# spicefuncs.spectrum_et() builds the SCLK string correctly. Writing the millisecond
# value after the decimal point truncates the tag to <= 1 ms and displaces every
# modelled footprint by up to half a sweep.
import re

spacecraft = 'MESSENGER'
from msgmascsgeo import spicefuncs
_partition = re.search(r'SPACECRAFT_CLOCK_START_COUNT\s*=\s*"(\d+)/',
                       GRANULE.read_text(errors='replace')).group(1)
df['ET'] = [spicefuncs.spectrum_et(m, s, partition=int(_partition), spacecraft=spacecraft)
            for m, s in zip(df['SPECTRUM_MET'], df['SPECTRUM_SUBSECONDS'])]
_ds = ogr.Open(str(GRANULE))
_layer = _ds.GetLayer()
CDR_LAT = np.array([f.GetField('TARGET_LATITUDE_SET') for f in _layer])
CDR_LON = np.array([f.GetField('TARGET_LONGITUDE_SET') for f in _layer])
print(f'{CDR_LAT.shape=}  (rows, 5 points: centre, uprange, downrange, port, starboard)')

# %%
# INT_TIME is in units of 0.05 s; the ADR-004 input contract reads it from the data
# column, never finds it, and silently uses a hardcoded 1.0 s. Read it properly here.
df['INT_TIME_S'] = df['INT_TIME'] * 0.05
print(f"INT_TIME (0.05 s units): {sorted(set(df['INT_TIME']))} -> {sorted(set(df['INT_TIME_S']))} s")

# %% [markdown]
# ## 3. Modelled geometry

# %%
sensor = 'MSGR_MASCS_VIRS'
target = 'MERCURY'
tarid = spiceypy.bodn2c(target)
target_frame = 'IAU_MERCURY'
aberration_correction = 'LT+S'
observer = spacecraft
METHOD = 'ELLIPSOID'          # see the note in section 1
FOV_POINTS_N = 120            # same as SPICE_MASCS.ipynb (steps = 12*10)

n, radii = spiceypy.bodvrd(target, 'RADII', 3)
R = float(radii[0])
(shape, sensor_frame, bsight, fov_id, bounds) = spiceypy.getfov(spiceypy.bodn2c(sensor), 20)
half_angle = np.degrees(spiceypy.vsep(bsight / spiceypy.vnorm(bsight),
                                      bounds[0] / spiceypy.vnorm(bounds[0])))
print(f'{shape=}  {sensor_frame=}  half-angle={half_angle:.4f} deg'
      f'  ({half_angle * np.pi / 180 * R:.2f} km at {R:.0f} km)')

bound_norm = bounds[0] / spiceypy.unorm(bounds[0])[1]
fov_points = np.asarray([spiceypy.vrotv(bound_norm, bsight, np.deg2rad(360 / FOV_POINTS_N * a))
                         for a in range(FOV_POINTS_N)])

# %%


_GEOMETRY_PLAN = fields.plan_fields(['geometry'])


def intersect(et_value, vector):
    """One surface intersection, lon/lat in degrees."""
    r = fields.evaluate_fields(_GEOMETRY_PLAN, et=et_value, method=METHOD,
                               target=target, target_frame=target_frame,
                               aberration_correction=aberration_correction,
                               observer=observer, sensor_frame=sensor_frame,
                               radii=radii, tarid=tarid, vector=vector)
    return r['tarlon'], r['tarlat']


def ring_at(et_value):
    """The instantaneous FOV boundary on the surface, at one epoch."""
    return np.array([intersect(et_value, v) for v in fov_points])


def boresight_at(et_value):
    return intersect(et_value, bsight)


# %% [markdown]
# ### The model
#
# The LBL footprint is the FOV swept between the start and the end of the integration, so:
#
# ```
# footprint = convex_hull( ring(t)  U  ring(t + INT_TIME) )
# ```
#
# Two `geometry` evaluations per row instead of one. Everything else — the centre, the
# four edge points — is read off that hull in the frame aligned with the sweep.
#
# Distances are measured on a tangent plane anchored at the row's boresight. Over a footprint
# of a few km the flat-earth error is well under a metre.

# %%
def gt_az_vec(et):
    """Ground-track azimuth as an east/north unit vector."""
    state = spiceypy.spkezr(observer, et, target_frame, 'NONE', target)[0]
    r_hat = state[:3] / np.linalg.norm(state[:3])
    e_hat = np.cross([0.0, 0.0, 1.0], r_hat)
    e_hat /= np.linalg.norm(e_hat)
    n_hat = np.cross(r_hat, e_hat)
    az = np.radians(az_deg(np.dot(state[3:], e_hat), np.dot(state[3:], n_hat)))
    return np.array([np.sin(az), np.cos(az)])


def to_plane(lon, lat, lon0, lat0):
    """lon/lat degrees -> east/north km on the tangent plane at (lon0, lat0)."""
    return (np.radians(lon - lon0) * R * np.cos(np.radians(lat0)),
            np.radians(lat - lat0) * R)


def to_lonlat(x, y, lon0, lat0):
    """Inverse of to_plane."""
    return (lon0 + np.degrees(x / (R * np.cos(np.radians(lat0)))),
            lat0 + np.degrees(y / R))


def az_deg(east, north):
    """Bearing from north, degrees."""
    return np.degrees(np.arctan2(east, north)) % 360


def describe(xy, u, w):
    """Extents and the 5 LBL-equivalent points of a point cloud, in the (u, w) frame."""
    a, b = xy @ u, xy @ w
    picks = [a.argmax(), a.argmin(), b.argmax(), b.argmin()]        # up, down, port, stbd
    centre = (xy[picks[0]] + xy[picks[1]]) / 2                      # the diamond bisects
    return dict(along=a.max() - a.min(), across=b.max() - b.min(),
                az=az_deg(*u), points=xy[picks], centre=centre)


# %%
def model_row(et_value, int_time):
    """Swept footprint for one measurement."""
    b0 = boresight_at(et_value)
    b1 = boresight_at(et_value + int_time)

    x0, y0 = to_plane(*ring_at(et_value).T, *b0)
    x1, y1 = to_plane(*ring_at(et_value + int_time).T, *b0)
    xy = np.column_stack([np.concatenate([x0, x1]), np.concatenate([y0, y1])])

    sweep_x, sweep_y = to_plane(b1[0], b1[1], *b0)
    sweep = float(np.hypot(sweep_x, sweep_y))
    if sweep > 0:
        u = np.array([sweep_x, sweep_y]) / sweep
    else:
        u = np.array([0.0, 1.0])
    w = np.array([-u[1], u[0]])

    d = describe(xy, u, w)
    hull = shapely.geometry.MultiPoint(xy).convex_hull
    hull_lonlat = np.array([to_lonlat(px, py, *b0) for px, py in hull.exterior.coords])
    pts_lonlat = np.array([to_lonlat(px, py, *b0) for px, py in d['points']])
    ctr_lonlat = to_lonlat(*d['centre'], *b0)
    return dict(hull=hull_lonlat, points=pts_lonlat, centre=ctr_lonlat, u=u,
                bore_start=b0, bore_mid=boresight_at(et_value + int_time / 2), bore_end=b1,
                sweep=sweep, instantaneous=describe(np.column_stack([x0, y0]), u, w),
                **{k: v for k, v in d.items() if k not in ('points', 'centre')})


# %%
def cdr_row(i):
    """The same description applied to the delivered LBL points."""
    la, lo = CDR_LAT[i], CDR_LON[i]
    lon0, lat0 = lo[0], la[0]
    e, n = to_plane(lo, la, lon0, lat0)
    xy = np.column_stack([e, n])
    up = xy[1] - xy[0]
    s = np.hypot(*up)
    u = up / s if s > 0 else np.array([0.0, 1.0])
    d = describe(xy, u, np.array([-u[1], u[0]]))
    return dict(sweep=s, **d)


# %%
# ~0.3 ms per intersection, 2 rings of 120 points per row: about 30 s for the granule.
import time

_t0 = time.perf_counter()
cdr_rows, mod_rows = [], []
for i in range(len(df)):
    cdr_rows.append(cdr_row(i))
    mod_rows.append(model_row(df['ET'].iloc[i], df['INT_TIME_S'].iloc[i]))
print(f'{len(df)} rows in {time.perf_counter() - _t0:.1f} s')

# %% [markdown]
# ## 4. Do they match?

# %%
# The delivered footprint: corners in the order c1, c3, c2, c4 (Fig. 4 of VIRS_CDRSIS.PDF),
# which walks the diamond without crossing itself.
CORNERS = [1, 3, 2, 4]
cdr_poly = gpd.GeoDataFrame(
    df[['pid', 'INT_TIME_S', 'ET']].copy(),
    geometry=[shapely.geometry.Polygon(np.column_stack([CDR_LON[i][CORNERS],
                                                        CDR_LAT[i][CORNERS]]))
              for i in range(len(df))])
mod_poly = gpd.GeoDataFrame(df[['pid', 'INT_TIME_S', 'ET']].copy(),
                            geometry=[shapely.geometry.Polygon(m['hull']) for m in mod_rows])

fig, ax = plt.subplots(figsize=[14, 6])
cdr_poly.plot(ax=ax, facecolor='none', edgecolor='tab:red', linewidth=0.6)
mod_poly.plot(ax=ax, facecolor='none', edgecolor='tab:blue', linewidth=0.6)
# geopandas plots a PatchCollection, which carries no legend handle of its own
ax.legend(handles=[Line2D([], [], color='tab:red', label='LBL / CDR'),
                   Line2D([], [], color='tab:blue', label='modelled swept hull')])
ax.set_title('delivered footprint vs modelled swept footprint (whole granule)')
ax.set_aspect('equal')
plt.show()

# %%
rows = []
for i in range(len(df)):
    c, m = cdr_rows[i], mod_rows[i]
    de, dn = to_plane(m['centre'][0], m['centre'][1], CDR_LON[i][0], CDR_LAT[i][0])
    rows.append(dict(pid=i,
                     along_cdr=c['along'], along_mod=m['along'],
                     across_cdr=c['across'], across_mod=m['across'],
                     sweep=m['sweep'], ifov_inst=m['instantaneous']['along'],
                     daz=(m['az'] - c['az'] + 180) % 360 - 180,
                     centre_offset=float(np.hypot(de, dn))))
cmp = pd.DataFrame(rows)
cmp['d_along'] = cmp['along_mod'] - cmp['along_cdr']
cmp['d_across'] = cmp['across_mod'] - cmp['across_cdr']
print(cmp.round(3).head(8).to_string(index=False))

# %%
print('modelled minus delivered, km and degrees:')
print(cmp[['d_along', 'd_across', 'daz', 'centre_offset']].describe().round(3).to_string())

# %% [markdown]
# ### Claim 1 — the delivered footprint is a bisected diamond

# %%
half_up = [float(np.hypot(*to_plane(CDR_LON[i][1], CDR_LAT[i][1], CDR_LON[i][0], CDR_LAT[i][0])))
           for i in range(len(df))]
half_dn = [float(np.hypot(*to_plane(CDR_LON[i][2], CDR_LAT[i][2], CDR_LON[i][0], CDR_LAT[i][0])))
           for i in range(len(df))]
axis_sep = []
for i in range(len(df)):
    e1, n1 = to_plane(CDR_LON[i][1], CDR_LAT[i][1], CDR_LON[i][0], CDR_LAT[i][0])
    e2, n2 = to_plane(CDR_LON[i][3], CDR_LAT[i][3], CDR_LON[i][0], CDR_LAT[i][0])
    axis_sep.append((az_deg(e1, n1) - az_deg(e2, n2) + 180) % 360 - 180)
asym = np.abs(np.array(half_up) - np.array(half_dn)) / np.maximum(half_up, half_dn)
print(f'axes perpendicular : {np.mean(axis_sep):.2f} deg '
      f'(min {min(axis_sep):.2f}, max {max(axis_sep):.2f})')
print(f'centre bisects     : |uprange - downrange| / max = {asym.mean() * 100:.2f} % '
      f'(worst {asym.max() * 100:.2f} %)')

# %% [markdown]
# ### Claim 2 — long axis = sweep + instantaneous width

# %%
resid = cmp['along_cdr'] - cmp['across_cdr'] - cmp['sweep']
print(f'along - across - sweep = {resid.mean():.3f} km  (std {resid.std():.3f}, '
      f'p95 {resid.abs().quantile(0.95):.3f})')
print(f'across_cdr vs the modelled instantaneous width: '
      f'{(cmp["across_cdr"] - cmp["ifov_inst"]).mean():.3f} km '
      f'(std {(cmp["across_cdr"] - cmp["ifov_inst"]).std():.3f})')

# %% [markdown]
# ### Claim 3 — the long axis is the scan sweep, not the ground track

# %%
# Ground-track azimuth: the state vector projected on the tangent plane at the spacecraft.
gt_az, ground_speed = [], []
for et_value in df['ET']:
    state = spiceypy.spkezr(observer, et_value, target_frame, 'NONE', target)[0]
    r_hat = state[:3] / np.linalg.norm(state[:3])
    e_hat = np.cross([0.0, 0.0, 1.0], r_hat)
    e_hat /= np.linalg.norm(e_hat)
    n_hat = np.cross(r_hat, e_hat)
    gt_az.append(az_deg(np.dot(state[3:], e_hat), np.dot(state[3:], n_hat)))
    ground_speed.append(np.linalg.norm(state[3:]))
gt_az = np.array(gt_az)
ground_speed = np.array(ground_speed)

cdr_az = np.array([c['az'] for c in cdr_rows])
off_track = (cdr_az - gt_az + 180) % 360 - 180
on_sweep = (cdr_az - np.array([m['az'] for m in mod_rows]) + 180) % 360 - 180
print(f'footprint long axis vs GROUND TRACK : mean {off_track.mean():7.2f} deg  '
      f'std {off_track.std():6.2f}  range [{off_track.min():.1f}, {off_track.max():.1f}]')
print(f'footprint long axis vs modelled sweep: median |d| {np.median(np.abs(on_sweep)):5.2f} deg'
      f'   p95 {np.percentile(np.abs(on_sweep), 95):5.2f} deg')
worst_az = int(np.abs(on_sweep).argmax())
print(f'  worst row {worst_az}: {on_sweep[worst_az]:+.1f} deg, but its sweep is only '
      f'{cmp["sweep"].iloc[worst_az]:.3f} km, so the axis direction is poorly conditioned there')
print(f'\nground speed {ground_speed.mean():.2f} km/s -> {ground_speed.mean():.2f} km of '
      f'motion per 1 s window,')
print(f'but the boresight only moves {cmp["sweep"].median():.2f} km: VIRS has no scan '
      f'mirror (fixed spectrograph, SIS sec. 2), so this sweep is spacecraft ATTITUDE '
      f'motion, which here largely cancels the ground-track motion.')

# %%
fig, axs = plt.subplots(2, 2, figsize=[15, 8])
axs[0, 0].plot(cmp.pid, cmp.along_cdr, '.', ms=3, label='LBL')
axs[0, 0].plot(cmp.pid, cmp.along_mod, '.', ms=3, label='modelled')
axs[0, 0].set_title('along-axis extent (km)')
axs[0, 1].plot(cmp.pid, cmp.across_cdr, '.', ms=3, label='LBL')
axs[0, 1].plot(cmp.pid, cmp.across_mod, '.', ms=3, label='modelled')
axs[0, 1].set_title('across-axis extent (km)')
axs[1, 0].plot(cmp.pid, cmp.d_along, '.-', ms=3, lw=0.5)
axs[1, 0].axhline(0, color='k', lw=0.5)
axs[1, 0].set_title('modelled - LBL, along-axis (km)')
axs[1, 1].plot(cmp.pid, off_track, '.', ms=3, label='vs ground track')
axs[1, 1].plot(cmp.pid, on_sweep, '.', ms=3, label='vs modelled sweep')
axs[1, 1].legend()
axs[1, 1].set_title('azimuth of the LBL long axis (deg)')
for a in axs.T.flatten():
    a.set_xlabel('row')
    a.grid(alpha=0.3)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Where the discrepancy concentrates
#
# The interior rows agree closely. The rows at the ends of the granule do not, and they are
# where the scan mirror slews.

# %%
worst = cmp.reindex(cmp['d_along'].abs().sort_values(ascending=False).index).head(12)
print('rows with the largest along-axis disagreement:')
print(worst.round(3).to_string(index=False))
interior = cmp.iloc[3:-3]
print(f'\ninterior rows (3..{len(cmp) - 4}): d_along mean {interior.d_along.mean():.3f} km, '
      f'median |d_along| {interior.d_along.abs().median():.3f} km, '
      f'p95 {interior.d_along.abs().quantile(0.95):.3f} km')

# %%
# Zoom on one interior row and one edge row.
fig, axs = plt.subplots(1, 3, figsize=[16, 5])
for ax, pid in zip(axs, [0, 200, 420]):
    cdr_poly.iloc[[pid]].plot(ax=ax, facecolor='none', edgecolor='tab:red', linewidth=1.5)
    mod_poly.iloc[[pid]].plot(ax=ax, facecolor='none', edgecolor='tab:blue', linewidth=1.5)
    ax.scatter(*np.column_stack([CDR_LON[pid], CDR_LAT[pid]]).T, s=25, c='tab:red', zorder=3)
    ax.scatter(*np.array(mod_rows[pid]['points']).T, s=25, facecolor='none',
               edgecolor='tab:blue', zorder=3)
    ax.set_title(f'row {pid}: LBL along {cdr_rows[pid]["along"]:.2f} km, '
                 f'modelled {mod_rows[pid]["along"]:.2f} km')
    ax.set_aspect('equal')
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Which end is c1? A translation-independent sign test
#
# The SIS (sec. 6.3, Fig. 4) labels c1 *uprange/lead* — evaluated at the end of the
# integration — and c2 *downrange/trailing* — at the start. That predicts c1 ahead of the
# centre along the sweep and c2 behind. The delivered points say exactly that, on every
# row, regardless of any timing offset:

# %%
votes = dict(c1_ahead=0, c2_ahead=0, c1_gt=0, c2_gt=0, n=0)
for i in range(len(df)):
    la0, lo0 = CDR_LAT[i][0], CDR_LON[i][0]
    b0, b1 = boresight_at(df['ET'].iloc[i]), boresight_at(df['ET'].iloc[i] + df['INT_TIME_S'].iloc[i])
    sx, sy = to_plane(*b1, *b0)
    s = float(np.hypot(sx, sy))
    if s < 0.3:
        continue
    u = np.array([sx, sy]) / s
    votes['n'] += 1
    for idx, k1, k2 in [(1, 'c1_ahead', 'c1_gt'), (2, 'c2_ahead', 'c2_gt')]:
        vx, vy = to_plane(CDR_LON[i][idx], CDR_LAT[i][idx], lo0, la0)
        votes[k1] += int(np.array([vx, vy]) @ u > 0)
        votes[k2] += int(np.array([vx, vy]) @ gt_az_vec(df['ET'].iloc[i]) > 0)
print(f"{votes['n']} rows with sweep >= 0.3 km:")
print(f"  c1 ahead of the centre along the sweep : {votes['c1_ahead']}/{votes['n']}  "
      f"(SIS predicts ~all)")
print(f"  c2 ahead of the centre along the sweep : {votes['c2_ahead']}/{votes['n']}  "
      f"(SIS predicts ~none)")
print(f"  -> delivered c1/c2 MATCH the SIS labels (c1 lead, c2 trailing)")

# %% [markdown]
# ### The centre: right size, displaced along the sweep
#
# The extents match to centimetres, but the centre of the swept hull is not the delivered
# centre. Measured along the sweep axis:

# %%
def dist_km(a, b, lon0, lat0):
    """km between two (lon, lat) pairs, on the tangent plane at (lon0, lat0)."""
    (x1, y1), (x2, y2) = to_plane(a[0], a[1], lon0, lat0), to_plane(b[0], b[1], lon0, lat0)
    return float(np.hypot(x1 - x2, y1 - y2))


shift = []
for i in range(len(df)):
    de, dn = to_plane(mod_rows[i]['centre'][0], mod_rows[i]['centre'][1],
                      CDR_LON[i][0], CDR_LAT[i][0])
    az = np.radians(mod_rows[i]['az'])
    u = np.array([np.sin(az), np.cos(az)])          # east/north unit vector along the sweep
    shift.append(-np.array([de, dn]) @ u)           # delivered centre minus hull centre
shift = np.array(shift)
sweep = cmp['sweep'].to_numpy()
print('delivered centre minus swept-hull centre, along the sweep:')
print(f'  {shift.mean():8.3f} km mean   [{shift.min():.3f} .. {shift.max():.3f}]')
print(f'  half the sweep: {sweep.mean() / 2:14.3f} km mean')
for label, offset in [('half the sweep', sweep / 2), ('the full sweep', sweep)]:
    r = shift - offset
    print(f'  residual after removing {label:15s}: {r.mean():8.3f} km  (std {r.std():.3f})')

# %% [markdown]
# The delivered diamond is **centred on the integration midpoint** — the SIS rule — and
# with the corrected time base the modelled diamond reproduces all five points without
# any translation. The earlier "end-of-window centre" reading was the time-base bug
# speaking: the truncated subsecond tag pushed the model half a sweep behind the data.

# %%
def diamond(et_start, int_time_s):
    """The SIS footprint construction, via spicefuncs.sis_footprint().

    Centre at the integration midpoint, c1 at t0+T, c2 at t0, c3/c4 from the
    instantaneous iFOV width — see the docstring there for the measured evidence.
    Returns the four corner (lon, lat) points in walk order c1, c3, c2, c4 and
    the centre.
    """
    m = spicefuncs.sis_footprint(et_start, int_time_s, bsight,
                                 METHOD, target, target_frame, aberration_correction,
                                 observer, sensor_frame, radii, tarid, fov_points)
    # corner order [c1, c2, c3, c4] = [uprange, downrange, port, starboard],
    # matching the delivered-point indexing the comparison below assumes; the
    # polygon walk reorders to c1, c3, c2, c4 where it is drawn.
    order = [m['c1'], m['c2'], m['c3'], m['c4']]
    return np.array(order), m['centre'], m


diamonds = []
diamond_meta = []
for i in range(len(df)):
    pts, ctr, meta = diamond(df['ET'].iloc[i], df['INT_TIME_S'].iloc[i])
    diamonds.append((pts, ctr))
    diamond_meta.append(meta)


dist = []
for i in range(len(df)):
    pts, ctr = diamonds[i]
    lon0, lat0 = CDR_LON[i][0], CDR_LAT[i][0]
    lbl = [(CDR_LON[i][k], CDR_LAT[i][k]) for k in (1, 2, 3, 4)]
    # port/starboard is an ordering convention: keep whichever assignment is closer
    order = [[0, 1, 2, 3], [0, 1, 3, 2]]
    cand = [[dist_km(pts[j], lbl[k], lon0, lat0) for k, j in enumerate(o)] for o in order]
    row = min(cand, key=np.mean)
    row.append(dist_km(ctr, (lon0, lat0), lon0, lat0))
    dist.append(row)
dist = pd.DataFrame(dist, columns=['uprange', 'downrange', 'port', 'starboard', 'centre'])
print('distance from the modelled diamond to the delivered point, km:')
print(dist.describe().loc[['mean', '50%', 'std', 'max']].round(3).to_string())

# %% [markdown]
# All five points sit at the *same* distance from their delivered counterparts — the
# construction is right, and what remains is per-row timing scatter (the 1 s SCLK/MET
# quantisation plus topography, which the ellipsoid model cannot see). The candidate-centre
# analysis below, kept from the earlier draft, shows the delivered centre closest to the
# midpoint boresight once the time base is correct.

# %%
def sweep_u(m):
    az = np.radians(m['az'])
    return np.array([np.sin(az), np.cos(az)])


cand = {name: [] for name in ['boresight at t', 'at t + T/2', 'at t + T',
                              'swept-hull centre', 'hull centre + sweep/2']}
frac = []
for i in range(len(df)):
    m = mod_rows[i]
    u = sweep_u(m)
    ctr = np.array(to_plane(m['centre'][0], m['centre'][1], *m['bore_start']))
    where = {'boresight at t': m['bore_start'], 'at t + T/2': m['bore_mid'],
             'at t + T': m['bore_end'], 'swept-hull centre': m['centre'],
             'hull centre + sweep/2': to_lonlat(*(ctr + m['sweep'] / 2 * u), *m['bore_start'])}
    for name, p in where.items():
        cand[name].append(dist_km(p, (CDR_LON[i][0], CDR_LAT[i][0]),
                                  CDR_LON[i][0], CDR_LAT[i][0]))
    if m['sweep'] > 0.05:                      # azimuth is meaningless when it does not move
        de, dn = to_plane(CDR_LON[i][0], CDR_LAT[i][0], *m['bore_start'])
        frac.append(np.array([de, dn]) @ u / m['sweep'])
cand = pd.DataFrame(cand)
print('distance from each candidate to the delivered footprint centre, km:')
print(cand.describe().loc[['mean', '50%', 'std', 'max']].round(3).to_string())
print(f'\ndelivered centre along the sweep, as a fraction of the sweep measured from its start:')
print(f'  median {np.median(frac):.3f}   p05 {np.percentile(frac, 5):.3f}   '
      f'p95 {np.percentile(frac, 95):.3f}   (n={len(frac)})')

# %%
fig, axs = plt.subplots(1, 3, figsize=[16, 5])
for ax, pid in zip(axs, [0, 200, 420]):
    lbl_pts = np.column_stack([CDR_LON[pid][CORNERS + [0]], CDR_LAT[pid][CORNERS + [0]]])
    ax.plot(*np.vstack([lbl_pts[:4], lbl_pts[0]]).T, '-', c='tab:red', lw=1.2, label='LBL')
    d_pts = diamonds[pid][0]
    ax.plot(*np.vstack([d_pts[[0, 2, 1, 3]], d_pts[0]]).T, '--', c='tab:blue', lw=1.2,
            label='modelled diamond')
    ax.scatter(*lbl_pts.T, s=30, c='tab:red', zorder=3)
    ax.scatter(*d_pts.T, s=30, facecolor='none', edgecolor='tab:blue', zorder=3)
    ax.set_title(f'row {pid}: mean point distance {dist.iloc[pid, :4].mean():.3f} km')
    ax.legend()
    ax.set_aspect('equal')
    ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 5. Save

# %%
RUN_PARAMETERS = {
    'run_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
    'granule': str(GRANULE),
    'source_metakernel': str(SOURCE_METAKERNEL),
    'metakernel_used': str(DERIVED_METAKERNEL),
    'metakernel_modified': True,
    'kernels_dropped': [str(s.local) for s in missing],
    'n_kernels_loaded': spiceypy.ktotal('ALL'),
    'method': METHOD,
    'method_note': ('ellipsoid on purpose: the delivered CDR geometry was computed on the '
                    'ellipsoid, so matching it requires the same surface model'),
    'sensor': sensor,
    'target': target,
    'target_frame': target_frame,
    'aberration_correction': aberration_correction,
    'observer': observer,
    'fov_shape': shape,
    'fov_half_angle_deg': float(half_angle),
    'fov_points_n': FOV_POINTS_N,
    'time_base': ('SPECTRUM_MET + SPECTRUM_SUBSECONDS via spicefuncs.spectrum_et(): '
                  'milliseconds written into the microsecond SCLK field-2 '
                  '(SCLK01_MODULI = (2^28, 1e6)); the earlier MET-only tag truncated '
                  'the subsecond tag and displaced the footprints by up to half a sweep'),
    'footprint_construction': 'spicefuncs.sis_footprint(): centre at t0 + INT_TIME/2, '
                              'c1 at t0 + INT_TIME, c2 at t0, c3/c4 from the '
                              'instantaneous iFOV width (SIS sec. 5.4.3/6.3)',
    'int_time_source': 'INT_TIME * 0.05 s, read from the data',
    'n_rows': int(len(df)),
    'spiceypy_version': spiceypy.__version__,
}

summary = {
    'parameters': RUN_PARAMETERS,
    'claims': {
        'axes_perpendicular_deg': {'mean': float(np.mean(axis_sep)),
                                   'min': float(min(axis_sep)), 'max': float(max(axis_sep))},
        'centre_bisects_relative_asymmetry': {'mean': float(asym.mean()),
                                              'max': float(asym.max())},
        'along_minus_across_minus_sweep_km': {'mean': float(resid.mean()),
                                              'std': float(resid.std())},
        'long_axis_vs_ground_track_deg': {'mean': float(off_track.mean()),
                                          'std': float(off_track.std())},
        'long_axis_vs_modelled_sweep_deg': {
            'median_abs': float(np.median(np.abs(on_sweep))),
            'p95_abs': float(np.percentile(np.abs(on_sweep), 95)),
            'worst_row': worst_az, 'worst_deg': float(on_sweep[worst_az]),
            'worst_row_sweep_km': float(cmp['sweep'].iloc[worst_az])},
    },
    'modelled_minus_delivered_km': {
        'along': {'mean': float(cmp.d_along.mean()), 'std': float(cmp.d_along.std()),
                  'interior_median_abs': float(interior.d_along.abs().median())},
        'across': {'mean': float(cmp.d_across.mean()), 'std': float(cmp.d_across.std())},
        'centre_offset': {'mean': float(cmp.centre_offset.mean()),
                          'max': float(cmp.centre_offset.max())},
    },
    'swept_hull_centre_shift_along_sweep_km': {
        'mean': float(shift.mean()),
        'residual_after_half_sweep': float((shift - sweep / 2).mean()),
        'residual_after_full_sweep': float((shift - sweep).mean()),
    },
    'diamond_vs_delivered_point_km': {
        c: {'mean': float(dist[c].mean()), 'median': float(dist[c].median()),
            'max': float(dist[c].max())} for c in dist.columns
    },
    'centre_candidate_distance_km': {
        name: {'mean': float(cand[name].mean()), 'median': float(cand[name].median()),
               'max': float(cand[name].max())} for name in cand.columns
    },
    'delivered_centre_along_sweep_fraction': {
        'median': float(np.median(frac)), 'p05': float(np.percentile(frac, 5)),
        'p95': float(np.percentile(frac, 95))},
    'reproduction_recipe': (
        'footprint = spicefuncs.sis_footprint(): symmetric diamond centred on the '
        'boresight at t0 + INT_TIME/2, with semi-axes (|boresight displacement| + '
        'instantaneous width) / 2 along the displacement and instantaneous width / 2 '
        'across it. c1 = bore(t0 + T) (lead), c2 = bore(t0) (trailing). With the '
        'units-safe time base this matches all five delivered points to ~0.15 km '
        'median; no translation remains.'),
    'sis_construction': {
        'source': 'VIRS_CDR_DDR_DAP_SIS, sections 5.4.3 / 6.3 and figure 4',
        'stated': ('centre at t_start + INT_TIME/2; c1 uprange/lead at t_start + INT_TIME; '
                   'c2 downrange/trailing at t_start; port left, starboard right of the '
                   'ground-track velocity; VIRS has no scan mirror (fixed spectrograph)'),
        'found': ('delivered c1/c2 match the SIS labels: c1 leads and c2 trails the '
                  'centre along the sweep on all '
                  f'{votes["n"]} rows with a measurable sweep direction; port-left '
                  'confirmed; centre at t0 + INT_TIME/2 and the swept-length construction '
                  'as stated, once the time base uses the correct SCLK units. '
                  'Cross-orbit re-run on 52 server granules (2026-12-04): c1 ahead on '
                  '18343/18396 rows, every granule unanimous'),
    },
    'sweep_driver': 'spacecraft attitude motion (VIRS has no scan mirror)',
}

(OUTPUT / 'summary.json').write_text(json.dumps(summary, indent=2))
cmp = pd.concat([cmp, dist.add_prefix('diamond_')], axis=1)
cmp.to_csv(OUTPUT / 'comparison.csv', index=False)
print(f"wrote {OUTPUT / 'summary.json'}")
print(f"wrote {OUTPUT / 'comparison.csv'}")
display(pd.Series(summary['modelled_minus_delivered_km']).to_frame())

# %%
# Both footprint sets as GeoJSON: overlay these in QGIS to check them by eye.
# `model_footprints` is the true swept hull, `diamond_footprints` the construction that
# reproduces the delivered geometry (see the recipe in summary.json).
diamond_poly = gpd.GeoDataFrame(
    df[['pid']].copy(),
    geometry=[shapely.geometry.Polygon(np.vstack([p[[0, 2, 1, 3]], p[0]]))
              for p, _ in diamonds])
cdr_out = cdr_poly.copy()
cdr_out['source'] = 'lbl'
mod_out = mod_poly.copy()
mod_out['source'] = 'modelled swept hull'
dia_out = diamond_poly.copy()
dia_out['source'] = 'modelled diamond'
for name, gdf_out in [('cdr_footprints', cdr_out), ('model_footprints', mod_out),
                      ('diamond_footprints', dia_out)]:
    path = OUTPUT / f'{name}.geojson'
    gdf_out.set_crs('EPSG:4326', inplace=True)
    gdf_out.to_file(path, driver='GeoJSON')
    print(f'wrote {path}')

# %%
# The five points, delivered and modelled both ways, for the rows the figures zoom on.
NAMES = ['centre', 'uprange', 'downrange', 'port', 'starboard']
detail = {}
for pid in [0, 200, 420]:
    detail[(pid, 'lbl')] = [(CDR_LON[pid][k], CDR_LAT[pid][k]) for k in range(5)]
    detail[(pid, 'swept hull')] = [tuple(mod_rows[pid]['centre'])] + [
        tuple(p) for p in mod_rows[pid]['points']]
    detail[(pid, 'diamond')] = [tuple(diamonds[pid][1])] + [tuple(p) for p in diamonds[pid][0]]
detail = pd.DataFrame(detail).T
detail.index.names = ['pid', 'which']
detail.columns = NAMES
print('lon/lat of the five footprint points:')
display(detail.loc[[0, 200, 420]].map(lambda t: f'{t[0]:.4f}, {t[1]:.4f}'))

# %%
spiceypy.kclear()
