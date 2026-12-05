# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.14.5
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# # MESSENGER MASCS / VIRS — recomputing the observation geometry
#
# The worked example of this repository, and the source of the project page.
# Repository: [mariodamore/MESSENGER-MASCS-VIRS-geometry-calculator](https://github.com/mariodamore/MESSENGER-MASCS-VIRS-geometry-calculator)
# — rebuild this page with `make page`.
# Presented at LPSC 2023 (abstract [#2048](https://www.hou.usra.edu/meetings/lpsc2023/pdf/2048.pdf)),
# citable at [DOI 10.5281/zenodo.7778374](https://doi.org/10.5281/zenodo.7778374).
#
# What the PDS delivers per spectrum (`virsvd_orb_*.lbl`) is the footprint **centre** plus
# four edge points (`TARGET_LATITUDE_SET` / `TARGET_LONGITUDE_SET`), and the illumination
# angles **at the centre only**. Two things are worth redoing, and this notebook does both
# on the same granule:
#
# | run | surface model | question it answers |
# |---|---|---|
# | **A — reproduction** | `ELLIPSOID` | can we rebuild the geometry the PDS delivered? |
# | **B — update** | `DSK/UNPRIORITIZED/SURFACES = "199"` | what does the MLA terrain model change? |
#
# The original CDR pipeline used the ellipsoid, so **A is the fidelity check** and **B is the
# contribution** (MESSENGER MLA topography as an ESA DSK terrain model, 7 px/deg). Both runs
# share one kernel pool, one time base and one footprint construction, so every difference
# between them is topography and nothing else.
#
# The kernel set is resolved from the metakernel in this repository by `msgmascsgeo.kernels`,
# which never edits it: the source is an input (ADR-008). On a machine that has the terrain
# model both runs execute; without it the notebook runs A and says so. Point `MASCS_DSK` at
# the exact `.bds` file to choose it explicitly.

# %% [markdown]
# ## 1. Setup

# %%
import glob
import json
import os
import pathlib
import sys
from datetime import datetime, timezone

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rich
from IPython.display import display

opts = {
    'display.max_columns': None,
    'display.max_colwidth': 50,
    'display.expand_frame_repr': False,  # Don't wrap to multiple pages
    'display.max_rows': 999,             # maximum number of rows pandas should output
    'display.max_seq_items': 50,         # Max length of printed sequence
    'display.precision': 4,              # Floating point output precision
    'display.show_dimensions': True,
    'display.width': 200,
}
[pd.set_option(n, o) for n, o in opts.items()]


def find_repo(start):
    """Walk up from the working directory: nbconvert runs the kernel from wherever
    the output lands, so the repo root cannot be assumed to be one level up."""
    for d in [start, *start.parents]:
        if (d / 'msgmascsgeo').is_dir() and (d / 'data').is_dir():
            return d
    raise RuntimeError(f'no msgmascsgeo/ + data/ above {start}')


REPO = find_repo(pathlib.Path().resolve())
# One output folder per notebook: the notebooks share the derived metakernel name, and two
# notebooks writing the same summary.json is a reproducibility trap.
OUTPUT = REPO / 'notebooks' / 'output' / 'SPICE_MASCS'
OUTPUT.mkdir(parents=True, exist_ok=True)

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
# ## 2. The granule as delivered
#
# Read with GDAL's PDS driver. Two behaviours are load-bearing and were learned the hard way:
#
# * `SPARE_n` columns are not present on every granule, so they are dropped **by prefix**;
# * the wide `TARGET_*_SET` columns are read through `ogr` directly — on some granules the
#   fiona path silently drops them.

# %%
import geopandas as gpd
import shapely
from osgeo import ogr

_raw = gpd.read_file(str(GRANULE), engine='fiona')
df = _raw.drop(columns=[c for c in _raw.columns if c.startswith('SPARE')])
df = df.reset_index(names='pid')  # pid = primary ID, the row index used to group iFOVs

# %%
# convert SPECTRUM_UTC_TIME to python datetime object
df['SPECTRUM_UTC_TIME'] = pd.to_datetime(df['SPECTRUM_UTC_TIME'].map(
    lambda x: datetime.strptime(x.strip(), '%y%jT%H:%M:%S')))

# %%
df.iloc[[0, -1]].T

# %%
inDataSource = ogr.Open(str(GRANULE))
table = inDataSource.GetLayer()

# %%
TARGET_LONGITUDE_SET = np.array([t.GetField('TARGET_LONGITUDE_SET') for t in table])
TARGET_LATITUDE_SET = np.array([t.GetField('TARGET_LATITUDE_SET') for t in table])
stacked_latlon = np.stack((TARGET_LONGITUDE_SET, TARGET_LATITUDE_SET))
print(f'{TARGET_LATITUDE_SET.shape=}')
print(f'{TARGET_LONGITUDE_SET.shape=}')
print(f'{stacked_latlon.shape=}')

# %%
# The five values are centre, uprange (c1), downrange (c2), port (c3), starboard (c4).
# Walking the diamond without crossing itself means the order c1, c3, c2, c4
# (Fig. 4 in VIRS_CDRSIS.PDF).
CORNERS = [1, 3, 2, 4]
coordinates = np.moveaxis(stacked_latlon[:, :, CORNERS].T, 1, 0)
polygon_list = [shapely.geometry.Polygon(p) for p in coordinates]
points_list = [shapely.geometry.Point(p) for p in stacked_latlon[:, :, 0].T]

# %%
gdf_pds_poly = gpd.GeoDataFrame(df.copy(), geometry=polygon_list)
gdf_pds_point = gpd.GeoDataFrame(df.copy(), geometry=points_list)
gdf_pds_poly.plot(figsize=[12, 5], facecolor='none', edgecolor='tab:red', linewidth=0.5)
plt.title('the delivered footprints (LBL `TARGET_*_SET`)')

# %% [markdown]
# ## 3. Kernels, resolved for this machine
#
# `msgmascsgeo.kernels` reads the metakernel and resolves every `KERNELS_TO_LOAD` entry.
# Two constraints it works around:
#
# * **SPICE truncates a kernel path in a text metakernel at ~80 characters** (measured on
#   CSPICE N0067 / spiceypy 8; the documented 255 is not what CSPICE uses) and this repo's
#   kernel paths are 159, so the tree is reached through a short symlink;
# * the **ESA DSK terrain model is not on the NASA archive**, so it can never be downloaded —
#   it is cloned with `data/raw/spice_kernels/clone_ESA_DSK.sh` or pointed at with `MASCS_DSK`.
#
# Whatever is missing is dropped from a *derived* copy written to `notebooks/output/`; the
# source metakernel is never modified.

# %%
from msgmascsgeo import kernels, spicefuncs

KERNEL_ROOT = pathlib.Path('/tmp/spice_kernels_messenger')
if not KERNEL_ROOT.exists():
    KERNEL_ROOT.symlink_to(REPO / 'data/raw/spice_kernels/NASA/messsp_1000/data')
print(f'{KERNEL_ROOT=} -> {KERNEL_ROOT.resolve()}')


def find_dsk():
    """The ESA Mercury terrain model, wherever this machine keeps it.

    `MASCS_DSK` wins when set. Otherwise the cloned ESA tree inside the repo is searched,
    then the cluster copy. Returns None when there is none: run B is then skipped rather
    than silently falling back, because the ellipsoid is not a stand-in for the terrain.
    """
    env = os.environ.get('MASCS_DSK')
    if env:
        p = pathlib.Path(env).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f'MASCS_DSK names no file: {p}')
        return p
    for root in (REPO / 'data/raw/spice_kernels/ESA',
                 pathlib.Path('/lro3/mess_damo/messsp_1000')):
        if not root.exists():
            continue
        # glob, not Path.rglob: rglob/os.walk both come back EMPTY on this
        # filesystem when they start at the volume root (the DSK is found from
        # any deeper start), silently disabling run B. Measured 2026-12-05.
        hits = sorted(glob.glob(str(root / '**' / 'mercury_m*.bds'), recursive=True))
        if hits:
            return pathlib.Path(hits[0])
    return None


DSK = find_dsk()
print(f'{DSK=}')

def shorten_dsk(dsk):
    """The discovered DSK sits outside the kernel root, so the tool's short link
    cannot reach it — and its real path (86 chars through the data/dsk symlink)
    is over SPICE's ~80-character metakernel limit, which makes build_specs
    reject it outright. A short link in /tmp fixes both; /tmp is fine because
    the derived metakernel is loaded within this run.
    """
    if dsk is None:
        return None
    real = dsk.resolve()
    if len(str(real)) <= kernels.SPICE_PATH_LIMIT:
        return dsk
    short = pathlib.Path('/tmp') / real.name
    if short.is_symlink() or short.exists():
        short.unlink()
    short.symlink_to(real)
    print(f'DSK path {len(str(real))} chars > SPICE limit {kernels.SPICE_PATH_LIMIT}: '
          f'using short link {short}')
    return short


DSK = shorten_dsk(DSK)

# %%
# The DSK entry is the one thing that may change the kernel list, so it goes through
# build_specs(dsk=...) rather than an edit of the metakernel. If its path is too long for
# SPICE and outside the kernel root, the short link cannot reach it: fall back to run A
# and say why, instead of failing on a truncated path.
try:
    plan = kernels.build_specs(SOURCE_METAKERNEL, dsk=DSK) if DSK else \
        kernels.build_specs(SOURCE_METAKERNEL)
except kernels.KernelToolError as exc:
    print(f'cannot use {DSK}:\n{exc}\n-> run B (DSK) skipped')
    DSK, plan = None, kernels.build_specs(SOURCE_METAKERNEL)

missing = [s for s in plan.specs if not s.local.exists()]
print(f'{len(plan.specs)} entries listed, {len(missing)} missing:')
for s in missing:
    print(f'  {s.local}  (dsk={s.is_dsk})')

plan.specs = [s for s in plan.specs if s.local.exists()]
DERIVED_METAKERNEL = kernels.write_derived_metakernel(
    plan, OUTPUT / ('msgr_2011_dsk.tm' if DSK else 'msgr_2011_nodsk.tm'))
print(f'\nwrote {DERIVED_METAKERNEL}')

# %%
import spiceypy

spiceypy.kclear()
spiceypy.furnsh(str(DERIVED_METAKERNEL))
print(f'{spiceypy.ktotal("ALL")=}')  # the metakernel itself counts, so 17 kernels + 1

# %% [markdown]
# ## 4. The instrument: one instantaneous field of view
#
# VIRS is a **fixed spectrograph** — no scan mirror (SIS sec. 2). Its FOV is a circular
# cone of 0.023 deg diameter fed by the fiber pickoff, so the instantaneous footprint is a
# small circle on the surface. It is sampled here as a polygon of `FOV_POINTS_N` points,
# which is also what `spicefuncs.sis_footprint()` uses to measure the footprint width.

# %%
sensor, target, observer = 'MSGR_MASCS_VIRS', 'MERCURY', 'MESSENGER'
target_frame, aberration_correction = 'IAU_MERCURY', 'LT+S'
FOV_POINTS_N = 120

sensor_id = spiceypy.bodn2c(sensor)
tarid = spiceypy.bodn2c(target)
n, radii = spiceypy.bodvrd(target, 'RADII', 3)
R = float(radii[0])

# spiceypy 8 returns (shape, frame_name, bsight, frame_id, bounds): index 1 is the frame
# NAME and index 3 the frame id. The old unpacking named index 3 "vectors" and index 4
# "bounds", which only worked because pxform accepts a name too.
(shape, sensor_frame, bsight, fov_frame_id, bounds) = spiceypy.getfov(sensor_id, 20)
half_angle = np.degrees(spiceypy.vsep(bsight / spiceypy.vnorm(bsight),
                                     bounds[0] / spiceypy.vnorm(bounds[0])))
rich.print({'shape': shape, 'sensor_frame': sensor_frame, 'bsight': bsight,
            'fov_frame_id': fov_frame_id, 'bounds': bounds,
            'half_angle_deg': half_angle,
            'ifov_radius_km': half_angle * np.pi / 180 * R})

# %%
bound_norm = bounds[0] / spiceypy.unorm(bounds[0])[1]
angle_step = 360 // FOV_POINTS_N
fov_points = np.asarray([spiceypy.vrotv(bound_norm, bsight, np.deg2rad(angle_step * a))
                         for a in range(FOV_POINTS_N)])

plt.figure(figsize=[6, 6])
plt.scatter(fov_points[:, 0], fov_points[:, 1], s=30)
plt.scatter(0, 0, s=30)
plt.xlabel('X')
plt.ylabel('Y')
_ = plt.title(f'MASCS VIS instantaneous FOV (iFOV), {FOV_POINTS_N} points')

# %% [markdown]
# ## 5. Time base
#
# `SPECTRUM_UTC_TIME` has 1-second resolution, which is the whole difference between
# `utc2et(UTC)` and the spacecraft clock — so the time base is MET, and the UTC field is
# for humans.
#
# **Units trap:** `SPECTRUM_SUBSECONDS` is in **milliseconds** (`virsvd.fmt`) but MESSENGER
# SCLK field 2 counts **microseconds** (`SCLK01_MODULI = (2^28, 1e6)` in
# `messenger_2548.tsc`). Writing the millisecond value after the decimal point truncates the
# tag to at most 1 ms and displaces every footprint by up to half a sweep.
# `spicefuncs.spectrum_et()` builds the SCLK string correctly.

# %%
import re

_partition = re.search(r'SPACECRAFT_CLOCK_START_COUNT\s*=\s*"(\d+)/',
                       GRANULE.read_text(errors='replace')).group(1)
print(f'SCLK partition = {_partition}')

df['ET'] = [spicefuncs.spectrum_et(m, s, partition=int(_partition))
            for m, s in zip(df['SPECTRUM_MET'], df['SPECTRUM_SUBSECONDS'])]

# INT_TIME is in units of 0.05 s. spicefuncs.row_to_shape() looks for a lowercase
# 'int_time' column, never finds it, and silently uses a hardcoded 1.0 s. Read it here.
df['INT_TIME_S'] = df['INT_TIME'] * 0.05
print(f"INT_TIME (0.05 s units): {sorted(set(df['INT_TIME']))} -> "
      f"{sorted(set(df['INT_TIME_S']))} s")

# %% [markdown]
# ## 6. What the delivered footprint actually is
#
# The delivered footprint is **not** the instantaneous iFOV: it is that iFOV *swept* over
# `INT_TIME`. The SIS (VIRS_CDR_DDR_DAP_SIS sec. 5.4.3 / 6.3, figure 4) states the
# construction, and `spicefuncs.sis_footprint()` implements it verbatim:
#
# ```
# centre = boresight(t0 + T/2)                      # the integration midpoint
# c1     = centre + (|sweep| + width)/2 along the sweep   # uprange / lead,  at t0 + T
# c2     = centre - (|sweep| + width)/2 along the sweep   # downrange,       at t0
# c3/c4  = centre +/- width/2 across the sweep            # port / starboard
# ```
#
# `|sweep|` is how far the boresight moved during the integration and `width` the
# instantaneous iFOV width. VIRS has no scan mirror, so that sweep is **spacecraft attitude
# motion**, which here largely cancels the ground-track motion.
#
# Distances are measured on a tangent plane anchored at the row's start boresight; over a
# footprint of a few km the flat-earth error is well under a metre.

# %%
def to_plane(lon, lat, lon0, lat0):
    """lon/lat degrees -> east/north km on the tangent plane at (lon0, lat0)."""
    return (np.radians(lon - lon0) * R * np.cos(np.radians(lat0)),
            np.radians(lat - lat0) * R)


def dist_km(a, b, lon0, lat0):
    """km between two (lon, lat) pairs, on the tangent plane at (lon0, lat0)."""
    (x1, y1), (x2, y2) = to_plane(a[0], a[1], lon0, lat0), to_plane(b[0], b[1], lon0, lat0)
    return float(np.hypot(x1 - x2, y1 - y2))


ELLIPSOID = 'ELLIPSOID'
DSK_METHOD = 'DSK/UNPRIORITIZED/SURFACES = "199"'
METHODS = [ELLIPSOID] + ([DSK_METHOD] if DSK else [])
print(f'runs to execute: {METHODS}')

# %%
import time

# 3 boresight intersections + one iFOV ring per row, per surface model: ~20 s each.
_t0 = time.perf_counter()
foot = {}   # method -> list of sis_footprint dicts, one per row
for method in METHODS:
    foot[method] = [
        spicefuncs.sis_footprint(et, t, bsight, method, target, target_frame,
                                 aberration_correction, observer, sensor_frame,
                                 radii, tarid, fov_points)
        for et, t in zip(df['ET'], df['INT_TIME_S'])]
    print(f'{method}: {len(foot[method])} rows in {time.perf_counter() - _t0:.1f} s')
    _t0 = time.perf_counter()

# %% [markdown]
# ### Run A — fidelity of the reproduction
#
# Distance from each modelled point to the delivered point it should be. The port/starboard
# pair is an ordering convention, so whichever assignment is closer is kept.

# %%
NAMES = ['c1_uprange', 'c2_downrange', 'c3_port', 'c4_starboard']


def fidelity(method):
    rows = []
    for i in range(len(df)):
        m = foot[method][i]
        lon0, lat0 = TARGET_LONGITUDE_SET[i][0], TARGET_LATITUDE_SET[i][0]
        model = [m['c1'], m['c2'], m['c3'], m['c4']]
        lbl = [(TARGET_LONGITUDE_SET[i][k], TARGET_LATITUDE_SET[i][k]) for k in (1, 2, 3, 4)]
        # port/starboard is a convention: keep whichever assignment is closer
        order = [[0, 1, 2, 3], [0, 1, 3, 2]]
        cand = [[dist_km(model[j], lbl[k], lon0, lat0) for k, j in enumerate(o)]
                for o in order]
        row = min(cand, key=np.mean)
        row.append(dist_km(m['centre'], (lon0, lat0), lon0, lat0))
        rows.append(row)
    return pd.DataFrame(rows, columns=NAMES + ['centre'])


fid = {method: fidelity(method) for method in METHODS}
print(f'modelled minus delivered, km — run A ({ELLIPSOID}):')
print(fid[ELLIPSOID].describe().loc[['mean', '50%', 'std', 'max']].round(3).to_string())

# %%
# The extents, which is where the construction shows itself.
ext = pd.DataFrame({
    'along_lbl': [dist_km((TARGET_LONGITUDE_SET[i][1], TARGET_LATITUDE_SET[i][1]),
                          (TARGET_LONGITUDE_SET[i][2], TARGET_LATITUDE_SET[i][2]),
                          TARGET_LONGITUDE_SET[i][0], TARGET_LATITUDE_SET[i][0])
                  for i in range(len(df))],
    'across_lbl': [dist_km((TARGET_LONGITUDE_SET[i][3], TARGET_LATITUDE_SET[i][3]),
                           (TARGET_LONGITUDE_SET[i][4], TARGET_LATITUDE_SET[i][4]),
                           TARGET_LONGITUDE_SET[i][0], TARGET_LATITUDE_SET[i][0])
                   for i in range(len(df))],
    'sweep': [m['sweep_km'] for m in foot[ELLIPSOID]],
    'width': [m['width_km'] for m in foot[ELLIPSOID]],
})
ext['along_model'] = ext['sweep'] + ext['width']
print('the long axis is the sweep plus one instantaneous width:')
print(f'  delivered along  - (sweep + width) = '
      f'{(ext.along_lbl - ext.along_model).mean():+.3f} km '
      f'(std {(ext.along_lbl - ext.along_model).std():.3f})')
print(f'  delivered across - width           = '
      f'{(ext.across_lbl - ext.width).mean():+.3f} km '
      f'(std {(ext.across_lbl - ext.width).std():.3f})')

# The two footprint-size columns of the product are exactly the delivered diagonals, which
# is an independent confirmation that the corners are read in the right sense.
print('\nthe delivered corners are what the footprint-size columns measure:')
print(f'  |c1-c2| vs ALONG_TRACK_FOOTPRINT_SIZE  : worst difference '
      f'{np.abs(ext.along_lbl - df.ALONG_TRACK_FOOTPRINT_SIZE / 1000).max() * 1000:.1f} m')
print(f'  |c3-c4| vs ACROSS_TRACK_FOOTPRINT_SIZE : worst difference '
      f'{np.abs(ext.across_lbl - df.ACROSS_TRACK_FOOTPRINT_SIZE / 1000).max() * 1000:.1f} m')

print(f'\nThe instantaneous iFOV is {ext.width.median():.2f} km across on every row, but the '
      f'delivered long axis spans {ext.along_lbl.min():.1f} to {ext.along_lbl.max():.1f} km '
      f'across this granule. That variation is the sweep: spacecraft attitude motion during '
      f'the {df.INT_TIME_S.median():.1f} s integration, not a change in the instrument.')

# %%
fig, axs = plt.subplots(1, 3, figsize=[16, 5])
for ax, pid in zip(axs, [0, 200, 420]):
    lbl = np.column_stack([TARGET_LONGITUDE_SET[pid][CORNERS + [0]],
                           TARGET_LATITUDE_SET[pid][CORNERS + [0]]])
    ax.plot(*np.vstack([lbl[:4], lbl[0]]).T, '-', c='tab:red', lw=1.2, label='delivered (LBL)')
    m = foot[ELLIPSOID][pid]
    dia = np.array([m['c1'], m['c3'], m['c2'], m['c4']])
    ax.plot(*np.vstack([dia, dia[0]]).T, '--', c='tab:blue', lw=1.2, label='modelled, ellipsoid')
    ax.scatter(*lbl.T, s=28, c='tab:red', zorder=3)
    ax.scatter(*np.array([m['centre']]).T, s=40, marker='+', c='tab:blue', zorder=3)
    ax.set_title(f'row {pid}: mean point error {fid[ELLIPSOID].iloc[pid, :4].mean():.3f} km')
    ax.legend()
    ax.set_aspect('equal')
    ax.grid(alpha=0.3)
_ = plt.tight_layout()

# %% [markdown]
# ## 7. Run B — the update the terrain model buys
#
# Same kernels, same times, same construction: only the surface differs. What changes is
# where the ray meets the ground, and everything that follows from the intercept point —
# altitude (the topography itself), the illumination angles, and the local solar time the
# PDS does not deliver.

# %%
if DSK:
    d = np.array([dist_km(foot[DSK_METHOD][i]['centre'], foot[ELLIPSOID][i]['centre'],
                          foot[ELLIPSOID][i]['centre'][0], foot[ELLIPSOID][i]['centre'][1])
                  for i in range(len(df))])
    print(f'footprint centre, DSK vs ellipsoid: mean {d.mean():.3f} km, '
          f'median {np.median(d):.3f} km, max {d.max():.3f} km')
    print('(this is the along-sweep component of the topographic slope times the look '
          'geometry, not a timing difference)')
else:
    print('no DSK terrain model on this machine: run B skipped. '
          'Clone it (data/raw/spice_kernels/clone_ESA_DSK.sh) or set MASCS_DSK.')

# %%
# The angles and the local time, on a subset of rows: geometry_intersect resolves sincpt,
# illumf, et2lst, subpnt and subslr, so it is the expensive call. A surface model that
# SPICE refuses to accept simply contributes no rows; the comparison below then reports
# the single run instead of failing the notebook.
SAMPLE = range(0, len(df), 10)
KEYS = ['tarlon', 'tarlat', 'taralt', 'tardis', 'incdnc', 'emissn', 'phase', 'hr', 'mn', 'sc']


def measure(method, i):
    return spicefuncs.geometry_intersect(method, target, df['ET'].iloc[i], int(df['pid'].iloc[i]),
                                         target_frame, aberration_correction, observer,
                                         sensor_frame, radii, tarid, bsight)


rows = []
for method in METHODS:
    try:
        for i in SAMPLE:
            r = measure(method, i)
            rows.append({'method': method, 'pid': int(df['pid'].iloc[i]),
                         **{k: r[k] for k in KEYS}})
    except RuntimeError as exc:
        print(f'{method}: geometry_intersect failed — {exc}')

meas = pd.DataFrame(rows)
meas['ltime_h'] = meas['hr'] + meas['mn'] / 60 + meas['sc'] / 3600
meas = meas[['method', 'pid', 'tarlon', 'tarlat', 'taralt', 'tardis',
             'incdnc', 'emissn', 'phase', 'ltime_h']]
display(meas.head())

# %%
if len(set(meas.method)) > 1:
    a = meas[meas.method == ELLIPSOID].reset_index(drop=True)
    b = meas[meas.method == DSK_METHOD].reset_index(drop=True)
    delta = pd.DataFrame({
        'pid': a.pid,
        'alt_m': b.taralt - a.taralt,                    # the topography itself
        'd_incidence_deg': b.incdnc - a.incdnc,
        'd_emission_deg': b.emissn - a.emissn,
        'd_phase_deg': b.phase - a.phase,
    })
    print('DSK minus ellipsoid, on the sampled rows:')
    print(delta.describe().loc[['mean', '50%', 'std', 'min', 'max']].round(3).to_string())
    print(f'\ntopography along this track spans {delta.alt_m.max() - delta.alt_m.min():.0f} m; '
          f'it moves the incidence angle by up to '
          f'{delta.d_incidence_deg.abs().max():.2f} deg, which is what the ellipsoid cannot '
          f'see.')
    fig, axs = plt.subplots(1, 3, figsize=[16, 4])
    axs[0].plot(delta.pid, delta.alt_m, '.-')
    axs[0].set_title('intercept altitude = surface topography (m)')
    axs[1].plot(delta.pid, delta.d_incidence_deg, '.-')
    axs[1].axhline(0, color='k', lw=0.5)
    axs[1].set_title('incidence angle change, DSK - ellipsoid (deg)')
    axs[2].plot(a.pid, a.ltime_h, '.', label='computed (both models agree)')
    axs[2].set_title('local solar time — not in the PDS product (h)')
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.set_xlabel('row')
    plt.tight_layout()
    plt.show()

# %% [markdown]
# ## 8. Save
#
# Everything lands in `notebooks/output/SPICE_MASCS/` (gitignored): the delivered and
# modelled footprints as GeoJSON for overlay in QGIS, and a `summary.json` carrying every
# parameter this run used, so the numbers above can be reproduced.

# %%
RUN_PARAMETERS = {
    'run_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
    'repo': str(REPO),
    'granule': str(GRANULE),
    'source_metakernel': str(SOURCE_METAKERNEL),
    'metakernel_used': str(DERIVED_METAKERNEL),
    'metakernel_modified': plan.modified,
    'kernels_dropped': [str(s.local) for s in missing],
    'dsk_terrain_model': str(DSK) if DSK else None,
    'n_kernels_loaded': spiceypy.ktotal('ALL'),
    'surface_methods': METHODS,
    'sensor': sensor, 'target': target, 'observer': observer,
    'target_frame': target_frame, 'aberration_correction': aberration_correction,
    'fov_shape': shape, 'fov_half_angle_deg': float(half_angle),
    'fov_points_n': FOV_POINTS_N,
    'time_base': ('SPECTRUM_MET + SPECTRUM_SUBSECONDS via spicefuncs.spectrum_et(): '
                  'milliseconds written into the microsecond SCLK field 2'),
    'int_time_source': 'INT_TIME * 0.05 s, read from the data',
    'footprint_construction': 'spicefuncs.sis_footprint(): centre at t0 + INT_TIME/2, '
                              'c1 at t0 + INT_TIME, c2 at t0, c3/c4 from the '
                              'instantaneous iFOV width (SIS sec. 5.4.3/6.3)',
    'n_rows': int(len(df)),
    'spiceypy_version': spiceypy.__version__,
}

summary = {
    'parameters': RUN_PARAMETERS,
    'reproduction_error_km': {
        c: {'mean': float(fid[ELLIPSOID][c].mean()),
            'median': float(fid[ELLIPSOID][c].median()),
            'max': float(fid[ELLIPSOID][c].max())} for c in fid[ELLIPSOID].columns},
    'footprint_shape_km': {
        'delivered_along_median': float(ext.along_lbl.median()),
        'delivered_across_median': float(ext.across_lbl.median()),
        'sweep_median': float(ext.sweep.median()),
        'instantaneous_width_median': float(ext.width.median()),
        'along_minus_sweep_minus_width_mean': float((ext.along_lbl - ext.along_model).mean())},
}
if DSK:
    summary['dsk_vs_ellipsoid'] = {
        'centre_shift_km': {'mean': float(d.mean()), 'median': float(np.median(d)),
                            'max': float(d.max())}}
(OUTPUT / 'summary.json').write_text(json.dumps(summary, indent=2))
print(f'wrote {OUTPUT / "summary.json"}')

# %%
# Delivered and modelled footprints as GeoJSON, one layer per surface model.
out_layers = {'cdr_footprints': gdf_pds_poly[['pid', 'geometry']].copy()}
for method in METHODS:
    tag = 'ellipsoid' if method == ELLIPSOID else 'dsk'
    out_layers[f'model_footprints_{tag}'] = gpd.GeoDataFrame(
        df[['pid']].copy(),
        geometry=[shapely.geometry.Polygon(np.vstack([
            [m['c1'], m['c3'], m['c2'], m['c4']], m['c1']])) for m in foot[method]])
for name, gdf_out in out_layers.items():
    path = OUTPUT / f'{name}.geojson'
    gdf_out.set_crs('EPSG:4326', inplace=True)
    gdf_out.to_file(path, driver='GeoJSON')
    print(f'wrote {path}')

# %%
gdf_pds_poly.to_csv(OUTPUT / 'delivered_granule.csv.zip')
meas.to_csv(OUTPUT / 'angles_and_local_time.csv', index=False)
print(f'wrote {OUTPUT / "delivered_granule.csv.zip"}')
print(f'wrote {OUTPUT / "angles_and_local_time.csv"}')

# %%
spiceypy.kclear()
