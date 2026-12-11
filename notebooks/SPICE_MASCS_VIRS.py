# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.6
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# # MESSENGER MASCS / VIRS — recomputing the observation geometry
#
# ![](../images/icon-256.png)
#
# The worked example of this repository for the **VIRS** channel: it is published as a page
# of the project site, but it is not the site's landing page — that is
# [`index.qmd`](../index.qmd), which links here.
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
#
# The figures are drawn on the NASA/USGS/JHU-APL MESSENGER MDIS global monochrome basemap
# (166 m/px), cut to the windows this example needs by `scripts/cut_basemap.py`.

# %% [markdown]
# ## Install
#
# The `msgmascsgeo` package must be installed in the environment that runs this notebook:
#
# ```
# make install_package        # pip install .
# ```
#
# or, when working on the package itself:
#
# ```
# make install_develop        # pip install --editable .
# ```
#
# Both install from the repository root (pyproject.toml); `pip install msgmascsgeo`
# from PyPI is not offered.

# %% [markdown]
# ::: {.callout-warning}
#
# ## Platform note
#
# This notebook is developed and tested on **Linux**. It relies on POSIX paths and
# symlinks (the short symlink for the SPICE kernel tree, `/tmp` links for long DSK
# paths). It has **never been tested on Windows** and should not be expected to work
# there without changes; it should work on **macOS**, but that is untested too.
#
# :::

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
OUTPUT = REPO / 'notebooks' / 'output' / 'SPICE_MASCS_VIRS'

# Figures the site's landing page embeds are written here as well, so `make page` refreshes
# the page and its images together. Committed on purpose: `make docs` never executes
# notebooks (ADR-013), so the landing page needs the PNGs in the tree.
SITE_IMAGES = REPO / 'images'
SITE_IMAGES.mkdir(parents=True, exist_ok=True)
OUTPUT.mkdir(parents=True, exist_ok=True)


def load_dotenv(path=REPO / '.env'):
    """Fill os.environ from the repo's .env, without overwriting what is already set:
    the process environment wins, so `MASCS_DSK=... make page` on the cluster behaves
    exactly as before. Stdlib only — no python-dotenv dependency. Machine-specific
    paths live in .env (gitignored; see .env.example), never in the notebook; the
    msgmascsgeo library is untouched and keeps taking paths at runtime."""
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

# %% [markdown]
# ### The ground the footprints sit on
#
# Background imagery is the MESSENGER MDIS global monochrome basemap, 166 m/px. The mosaic
# itself is 4.3 GB of third-party data and stays outside the repository;
# `scripts/cut_basemap.py` cuts the four windows this example needs, and
# `data/processed/mdis_basemap/` carries them into the repo with a `provenance.json` naming
# the source. The zoom windows are at the mosaic's native 166 m; the track window covers
# 392 km and is decimated to what the page can show. Without the cutouts the figures still
# draw, on a blank background, and say so.

# %%
# The cut tool doubles as the tile reader, so there is one implementation of the format.
sys.path.insert(0, str(REPO / 'scripts'))
import cut_basemap

TILE_NAMES = ['granule_track', 'row_0', 'row_200', 'row_420']
TILES = {n: cut_basemap.load(n) for n in TILE_NAMES}


def stretch(d):
    """Display window for a basemap tile: 2nd to 98th percentile.

    The mosaic's albedo occupies a narrow band of its 8-bit range, so plotting
    0..1 renders the terrain as flat mud. A display choice only: the pixels are
    untouched.
    """
    lo, hi = np.nanpercentile(d, [2, 98])
    return lo, max(hi, lo + 0.05)


print(f'basemap cutouts: {sum(t is not None for t in TILES.values())}/{len(TILES)} '
      f'in {cut_basemap.TILE_DIR}')
for _n in TILE_NAMES:
    print('  ' + (cut_basemap.describe(_n) if TILES[_n] else f'{_n}: MISSING'))
if not any(TILES.values()):
    print('-> the figures draw on a blank background. Regenerate with '
          'python scripts/cut_basemap.py --cog <MDIS basemap COG>')

# %%
fig, ax = plt.subplots(figsize=[6.5, 11])
if TILES['granule_track']:
    _data, _ext = TILES['granule_track']
    _lo, _hi = stretch(_data)
    ax.imshow(_data, extent=_ext, cmap='gray', vmin=_lo, vmax=_hi, origin='upper', zorder=0)
gdf_pds_poly.plot(ax=ax, facecolor='none', edgecolor='tab:red', linewidth=0.5)
ax.set_title('the delivered footprints (LBL `TARGET_*_SET`)'
             + (' over the MDIS 166 m basemap' if TILES['granule_track'] else ''))
ax.set_xlabel('longitude')
_ = ax.set_ylabel('latitude')
ax.set_aspect('equal')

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
from msgmascsgeo import fields, kernels, spicefuncs

KERNEL_ROOT = pathlib.Path(os.environ.get('MASCS_KERNEL_ROOT', '/tmp/spice_kernels_messenger'))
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
                 pathlib.Path(os.environ.get('MASCS_DSK_TREE',
                                             '/lro3/mess_damo/messsp_1000'))):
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
_ = plt.xticks(rotation=30)   # km-scale ticks: the labels are long and overlap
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

# INT_TIME is in units of 0.05 s. Code before the 0.2.0 API break silently used a
# hardcoded 1.0 s; the ADR-004 input contract reads INT_TIME from the data.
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

# %% [markdown]
# ### The swept footprint, which is not a diamond
#
# Both the delivered polygon and `sis_footprint()` are diamonds, because the LBL stores five
# points and five points draw a diamond. What the instrument actually illuminated during
# `INT_TIME` is the **union of the iFOV over the integration**: the convex hull of the FOV
# ring at `t0` and the ring at `t0 + T`, which is a stadium. It shares the diamond's centre,
# both of its extents and its bounding box, and it bulges *outside* the diamond at the four
# shoulders where the diamond cuts the corner. That gap is the price of the five-point
# representation, and it matters as soon as the footprint is used as a region of interest.

# %%
# Every 2nd ray of the iFOV ring: the hull then deviates from the full ring by the sagitta
# r*(1 - cos(3 deg)) < 1 m, against a 145 m median reproduction error.
HULL_RAY_STRIDE = 2


GEOMETRY_PLAN = fields.plan_fields(['geometry'])


def ring_at(method, et):
    """The iFOV boundary on the surface at one epoch, as (lon, lat) pairs."""
    return np.array([[r['tarlon'], r['tarlat']] for r in (
        fields.evaluate_fields(GEOMETRY_PLAN, et=et, method=method, target=target,
                               target_frame=target_frame,
                               aberration_correction=aberration_correction,
                               observer=observer, sensor_frame=sensor_frame,
                               radii=radii, tarid=tarid, vector=v)
        for v in fov_points[::HULL_RAY_STRIDE])])


def swept_hull(method, i):
    """Union of the iFOV over the integration: hull of the rings at t0 and t0 + T."""
    t0 = df['ET'].iloc[i]
    rings = np.vstack([ring_at(method, t0), ring_at(method, t0 + df['INT_TIME_S'].iloc[i])])
    return shapely.geometry.MultiPoint(rings).convex_hull


_t0 = time.perf_counter()
hull = {m: [swept_hull(m, i) for i in range(len(df))] for m in METHODS}
print(f'swept hulls: {len(METHODS)} model(s) x {len(df)} rows in '
      f'{time.perf_counter() - _t0:.1f} s')

# %%
# Areas need a plane: on lon/lat the unit is deg^2. Same tangent plane as everywhere else,
# so the diamond and the hull are measured on the same footing.
def area_km2(geom, lon0, lat0):
    xy = np.array(geom.exterior.coords)
    x, y = to_plane(xy[:, 0], xy[:, 1], lon0, lat0)
    return shapely.geometry.Polygon(np.column_stack([x, y])).area


def diamond_of(m):
    return shapely.geometry.Polygon(np.vstack([[m['c1'], m['c3'], m['c2'], m['c4']], m['c1']]))


areas = pd.DataFrame({
    'diamond_km2': [area_km2(diamond_of(m), m['centre'][0], m['centre'][1])
                    for m in foot[ELLIPSOID]],
    'hull_km2': [area_km2(h, m['centre'][0], m['centre'][1])
                 for m, h in zip(foot[ELLIPSOID], hull[ELLIPSOID])],
})
areas['diamond / hull'] = areas.diamond_km2 / areas.hull_km2
print('area actually illuminated during the integration, vs the footprint polygon:')
print(areas.describe().loc[['mean', '50%', 'min', 'max']].round(3).to_string())
print(f'\nThe delivered diamond covers {areas["diamond / hull"].mean() * 100:.0f}% of the '
      f'swept iFOV. Same centre, same length, same width: the difference is the corners, '
      f'which the five-point representation cannot express.')

# %% [markdown]
# ### The central footprint, on a blank background
#
# The same objects at one row — the middle of the granule — with no basemap, because here the
# shapes are the subject. Left: the two diamonds, the one the archive delivers and the one
# the SIS construction reproduces. Right: what the instrument actually illuminated, the
# instantaneous circular iFOV at the start and at the end of the integration, and their
# union — the modelled FOV. The diamonds are the *representation*; the union is the *FOV*.
#
# Written to `images/virs_fov_model.png` so the site's landing page can embed it.

# %%
CENTRAL = int(len(df) // 2)          # the middle row of the granule
_c = np.column_stack([TARGET_LONGITUDE_SET[CENTRAL][CORNERS + [0]],
                      TARGET_LATITUDE_SET[CENTRAL][CORNERS + [0]]])
delivered_c, centre_c = _c[:4], _c[4]
m_c = foot[ELLIPSOID][CENTRAL]
diamond_c = np.array([m_c['c1'], m_c['c3'], m_c['c2'], m_c['c4']])
hull_c = hull[ELLIPSOID][CENTRAL]
t0_c = float(df['ET'].iloc[CENTRAL])
rings_c = [('iFOV at $t_0$ (start of INT_TIME)', ring_at(ELLIPSOID, t0_c)),
           ('iFOV at $t_0 + T$ (end)', ring_at(ELLIPSOID, t0_c + float(df['INT_TIME_S'].iloc[CENTRAL])))]
ring_xy = [ring for _, ring in rings_c]

# one shared box for both panels: the two drawings are then comparable by eye
xs = np.concatenate([delivered_c[:, 0], diamond_c[:, 0], np.array(hull_c.exterior.coords)[:, 0],
                     *[r[:, 0] for r in ring_xy]])
ys = np.concatenate([delivered_c[:, 1], diamond_c[:, 1], np.array(hull_c.exterior.coords)[:, 1],
                     *[r[:, 1] for r in ring_xy]])
pad = 0.12 * max(np.ptp(xs), np.ptp(ys))
box = (xs.min() - pad, xs.max() + pad, ys.min() - pad, ys.max() + pad)

fig, axs = plt.subplots(1, 2, figsize=[11.5, 6.2])

ax = axs[0]
ax.plot(*np.vstack([delivered_c, delivered_c[0]]).T, '-', c='tab:red', lw=1.6,
        label='CDR/DDR delivered (LBL `TARGET_*_SET`)')
ax.plot(*np.vstack([diamond_c, diamond_c[0]]).T, '--', c='tab:blue', lw=1.4,
        label='modelled diamond (SIS construction)')
ax.scatter(*delivered_c.T, s=30, c='tab:red', zorder=3)
ax.scatter(*np.array([centre_c]).T, s=70, marker='+', c='tab:red', zorder=3)
ax.scatter(*np.array([m_c['centre']]).T, s=90, marker='+', c='tab:blue', zorder=3)
ax.set_title(f'row {CENTRAL}: five points, two diamonds\n'
             f'mean corner error {fid[ELLIPSOID].iloc[CENTRAL, :4].mean():.3f} km')
ax.legend(fontsize=8, loc='lower left')

ax = axs[1]
for label, ring in rings_c:
    ax.plot(*ring.T, ':', c='0.45', lw=1.2, label=label)
ax.plot(*np.array(hull_c.exterior.coords).T, '-', c='tab:green', lw=1.7,
        label='modelled FOV = union of the iFOV over INT_TIME')
ax.plot(*np.vstack([diamond_c, diamond_c[0]]).T, '--', c='tab:blue', lw=1.0, alpha=0.6,
        label='the diamond, for comparison')
ax.set_title(f'row {CENTRAL}: the swept iFOV\n'
             f'diamond/hull area {areas["diamond / hull"].iloc[CENTRAL]:.2f}')
ax.legend(fontsize=8, loc='lower left')

for ax in axs:
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_xlabel('longitude (deg)')
    # km-true, not degrees-true: a degree of longitude is cos(lat) of a degree of
    # latitude, so the box is stretched by 1/cos(lat). This granule sits near -22 deg,
    # where the two differ by 8% — enough to see on a footprint this elongated.
    ax.set_box_aspect((box[3] - box[2])
                      / ((box[1] - box[0]) * np.cos(np.radians(centre_c[1]))))
    ax.grid(alpha=0.3)
axs[0].set_ylabel('latitude (deg)')
_ = plt.tight_layout()
fig.savefig(SITE_IMAGES / 'virs_fov_model.png', dpi=150, bbox_inches='tight')
plt.show()
print(f'wrote {SITE_IMAGES / "virs_fov_model.png"}')

# %%
# One shared panel shape for the three panels. `set_aspect('equal')` is
# degrees-true, not km-true, and because each panel has its own xlim/ylim span
# it also gives each panel a different box, so the three footprints are not
# comparable by eye. set_box_aspect pins the axes box itself — here x/y = 1/2,
# tall panels — regardless of the lon/lat spans, so all three panels come out
# identical in shape. The swath is knowingly distorted: panel shape wins over
# ground truth. (Geopandas' plot() would overwrite per-axes aspects on its own;
# this cell draws with ax.plot only.)

fig, axs = plt.subplots(1, 3, figsize=[10, 7])
for ax, pid in zip(axs, [0, 200, 420]):
    lbl = np.column_stack([TARGET_LONGITUDE_SET[pid][CORNERS + [0]],
                           TARGET_LATITUDE_SET[pid][CORNERS + [0]]])
    tile = TILES.get(f'row_{pid}')
    if tile:
        # bilinear: the panel shows a few km of a 166 m mosaic, so the pixels are
        # bigger than the ground they cover. This is terrain context, not a map.
        _d, _ext = tile
        _lo, _hi = stretch(_d)
        ax.imshow(_d, extent=_ext, cmap='gray', vmin=_lo, vmax=_hi, origin='upper',
                  interpolation='bilinear', zorder=0)
    ax.plot(*np.vstack([lbl[:4], lbl[0]]).T, '-', c='tab:red', lw=1.4,
            label='delivered (LBL): a diamond')
    m = foot[ELLIPSOID][pid]
    dia = np.array([m['c1'], m['c3'], m['c2'], m['c4']])
    ax.plot(*np.vstack([dia, dia[0]]).T, '--', c='tab:blue', lw=1.2,
            label='modelled diamond (SIS construction)')
    h = hull[ELLIPSOID][pid]
    ax.plot(*np.array(h.exterior.coords).T, '-.', c='tab:green', lw=1.3,
            label='modelled swept iFOV (union over INT_TIME)')
    t0 = df['ET'].iloc[pid]
    for et, lab in [(t0, 'iFOV at t0'), (t0 + df['INT_TIME_S'].iloc[pid], 'iFOV at t0 + T')]:
        ax.plot(*ring_at(ELLIPSOID, et).T, ':', c='0.4', lw=1.0, alpha=0.9, label=lab)
    ax.scatter(*lbl.T, s=26, c='tab:red', zorder=3)
    ax.scatter(*np.array([m['centre']]).T, s=42, marker='+', c='tab:blue', zorder=3)
    # the tile is 30 km wide and the footprint a few km: keep the panel on the footprint
    pad = 0.15 * max(np.ptp(lbl[:, 0]), np.ptp(lbl[:, 1]))
    ax.set_xlim(lbl[:, 0].min() - pad, lbl[:, 0].max() + pad)
    ax.set_ylim(lbl[:, 1].min() - pad, lbl[:, 1].max() + pad)
    ax.set_title(f'row {pid}: mean point error {fid[ELLIPSOID].iloc[pid, :4].mean():.3f} km, '
                 f'diamond/hull area {areas["diamond / hull"].iloc[pid]:.2f}')
    ax.legend(fontsize=8, loc='best')
    ax.set_box_aspect(2)               # axes box height = 2 * width, x/y = 1/2: see the note above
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
# The angles and the local time, on a subset of rows: the field registry resolves
# the primitives each field needs (sincpt, illumf, et2lst, subpnt, subslr), so this
# is the expensive call. A surface model that SPICE refuses to accept simply
# contributes no rows; the comparison below then reports the single run instead of
# failing the notebook.
SAMPLE = range(0, len(df), 10)
KEYS = ['tarlon', 'tarlat', 'taralt', 'tardis', 'incdnc', 'emissn', 'phase',
        'ltime', 'utc_time']

MEASURE_PLAN = fields.plan_fields(['geometry', 'illumination', 'local_time'])


def measure(method, i):
    return fields.evaluate_fields(
        MEASURE_PLAN, et=df['ET'].iloc[i], method=method, target=target,
        target_frame=target_frame, aberration_correction=aberration_correction,
        observer=observer, sensor_frame=sensor_frame, radii=radii, tarid=tarid,
        vector=bsight, pid=int(df['pid'].iloc[i]))


rows = []
for method in METHODS:
    try:
        for i in SAMPLE:
            r = measure(method, i)
            rows.append({'method': method, 'pid': int(df['pid'].iloc[i]),
                         **{k: r[k] for k in KEYS}})
    except RuntimeError as exc:
        print(f'{method}: geometry failed — {exc}')

meas = pd.DataFrame(rows)
meas = meas[['method', 'pid', 'tarlon', 'tarlat', 'taralt', 'tardis',
             'incdnc', 'emissn', 'phase', 'ltime']]
display(meas.head())

# %%
if len(set(meas.method)) > 1:
    a = meas[meas.method == ELLIPSOID].reset_index(drop=True)
    b = meas[meas.method == DSK_METHOD].reset_index(drop=True)
    delta = pd.DataFrame({
        'pid': a.pid,
        'alt_km': b.taralt - a.taralt,                  # the topography itself
        'd_incidence_deg': b.incdnc - a.incdnc,
        'd_emission_deg': b.emissn - a.emissn,
        'd_phase_deg': b.phase - a.phase,
    })
    print('DSK minus ellipsoid, on the sampled rows:')
    print(delta.describe().loc[['mean', '50%', 'std', 'min', 'max']].round(3).to_string())
    print(f'\ntopography along this track spans '
          f'{(delta.alt_km.max() - delta.alt_km.min()) * 1000:.0f} m; '
          f'it moves the incidence angle by up to '
          f'{delta.d_incidence_deg.abs().max():.2f} deg, which is what the ellipsoid cannot '
          f'see.')
    fig, axs = plt.subplots(1, 3, figsize=[16, 4])
    axs[0].plot(delta.pid, delta.alt_km * 1000, '.-')
    axs[0].set_title('intercept altitude = surface topography (m)')
    axs[1].plot(delta.pid, delta.d_incidence_deg, '.-')
    axs[1].axhline(0, color='k', lw=0.5)
    axs[1].set_title('incidence angle change, DSK - ellipsoid (deg)')
    axs[2].plot(a.pid, a.ltime, '.', label='computed (both models agree)')
    axs[2].set_title('local solar time — not in the PDS product (h)')
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.set_xlabel('row')
    plt.tight_layout()
    plt.show()

# %% [markdown]
# ### Archived vs modelled, against latitude
#
# The archive delivers the three illumination angles at the footprint centre only, computed
# on the ellipsoid. Plotted against latitude: **Archived (no DTM)** and **Model (no DTM)**
# must sit on top of each other — section 6's reproduction check, repeated in angle space —
# and the offset of **Model (DTM)** from both is what the terrain buys. Local solar time has
# no archived series (the PDS does not deliver it, which is why it is computed at all);
# there the two models agree, and the panel shows one line.

# %%
# The archived latitude is the delivered centre point (`TARGET_LATITUDE_SET` column 0),
# the modelled one the recomputed intercept: all series on the same axis. Without the DSK
# the third series is absent and the figure still shows archive vs model — the fidelity
# check — on its own.
arc = pd.DataFrame({
    'lat': TARGET_LATITUDE_SET[:, 0],
    'incdnc': gdf_pds_poly.INCIDENCE_ANGLE,
    'emissn': gdf_pds_poly.EMISSION_ANGLE,
    'phase': gdf_pds_poly.PHASE_ANGLE,
})
# Local solar time is the one quantity the archive does not carry: the archived series
# exists for the three angles only, and the ltime panel shows the two models, which
# agree — the local time follows the intercept longitude, which the models shift far
# less than the sampling spacing.
model_nodsk = meas[meas.method == ELLIPSOID]
model_dsk = meas[meas.method == DSK_METHOD] if DSK and \
    (meas.method == DSK_METHOD).any() else None


def vs_latitude(frame, lat_col, key):
    """One quantity as a pandas Series indexed by latitude, sorted along the track."""
    s = pd.Series(frame[key].values, index=frame[lat_col].values, name=key)
    return s.sort_index()


SERIES = [
    ('Archived (no DTM)', arc, 'lat', 'o-', 'tab:red', 4, 1.0),
    ('Model (no DTM)', model_nodsk, 'tarlat', '.--', 'tab:blue', 4, 1.0),
    ('Model (DTM)', model_dsk, 'tarlat', '.-', 'tab:green', 5, 0.9),
]
PANELS = [('incdnc', 'incidence angle (deg)'), ('emissn', 'emission angle (deg)'),
          ('phase', 'phase angle (deg)'), ('ltime', 'local solar time (h)')]

fig, axs = plt.subplots(1, 4, figsize=[19, 4])
for ax, (key, title) in zip(axs, PANELS):
    for label, frame, lat_col, style, color, ms, alpha in SERIES:
        if frame is None or key not in frame:
            continue
        s = vs_latitude(frame, lat_col, key)
        s.plot(ax=ax, style=style, color=color, label=label, markersize=ms,
               linewidth=1.0, alpha=alpha)
    ax.set_title(title)
    ax.set_xlabel('latitude (deg)')
    ax.grid(alpha=0.3)
axs[0].set_ylabel('deg')
axs[3].set_ylabel('h')
axs[0].legend(fontsize=8)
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
    'hull_ray_stride': HULL_RAY_STRIDE,
    'time_base': ('SPECTRUM_MET + SPECTRUM_SUBSECONDS via spicefuncs.spectrum_et(): '
                  'milliseconds written into the microsecond SCLK field 2'),
    'int_time_source': 'INT_TIME * 0.05 s, read from the data',
    'footprint_construction': 'spicefuncs.sis_footprint(): centre at t0 + INT_TIME/2, '
                              'c1 at t0 + INT_TIME, c2 at t0, c3/c4 from the '
                              'instantaneous iFOV width (SIS sec. 5.4.3/6.3)',
    'n_rows': int(len(df)),
    'basemap_tiles': {n: (cut_basemap.describe(n) if t else None) for n, t in TILES.items()},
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
    'footprint_area_km2': {
        'diamond_median': float(areas.diamond_km2.median()),
        'swept_hull_median': float(areas.hull_km2.median()),
        'diamond_over_hull_mean': float(areas['diamond / hull'].mean()),
        'note': ('the five-point LBL diamond against the union of the iFOV over INT_TIME; '
                 f'rings sampled every {HULL_RAY_STRIDE} rays, under 1 m on the outline')},
}
if DSK:
    summary['dsk_vs_ellipsoid'] = {
        'centre_shift_km': {'mean': float(d.mean()), 'median': float(np.median(d)),
                            'max': float(d.max())}}
(OUTPUT / 'summary.json').write_text(json.dumps(summary, indent=2))
print(f'wrote {OUTPUT / "summary.json"}')

# %%
# Delivered and modelled footprints as GeoJSON, one layer per surface model: the diamond
# (what the LBL describes) and the swept iFOV (what the instrument illuminated).
out_layers = {'cdr_footprints': gdf_pds_poly[['pid', 'geometry']].copy()}
for method in METHODS:
    tag = 'ellipsoid' if method == ELLIPSOID else 'dsk'
    out_layers[f'model_footprints_{tag}'] = gpd.GeoDataFrame(
        df[['pid']].copy(),
        geometry=[shapely.geometry.Polygon(np.vstack([
            [m['c1'], m['c3'], m['c2'], m['c4']], m['c1']])) for m in foot[method]])
    out_layers[f'swept_footprints_{tag}'] = gpd.GeoDataFrame(
        df[['pid']].copy(), geometry=hull[method])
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
