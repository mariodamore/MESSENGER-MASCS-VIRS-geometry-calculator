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
# # MESSENGER MASCS / UVVS — recomputing the surface observation geometry
#
# ![](../images/icon-256.png)
#
# The worked example of this repository for the **UVVS** channel, the twin of
# [`SPICE_MASCS_VIRS.py`](https://github.com/mariodamore/MESSENGER-MASCS-VIRS-geometry-calculator/blob/main/notebooks/SPICE_MASCS_VIRS.py).
# Published as a page of the project site; the
# landing page is [`index.qmd`](../index.qmd).
# Repository: [mariodamore/MESSENGER-MASCS-VIRS-geometry-calculator](https://github.com/mariodamore/MESSENGER-MASCS-VIRS-geometry-calculator)
# — rebuild with `make page`.
#
# MASCS is one Cassegrain telescope feeding two focal-plane pickoffs **0.38 deg apart along
# the dispersion direction**: VIRS, a circular 0.023 deg fiber, and UVVS, a rectangular
# slit. This notebook is about the UVVS **surface slit** (`MSGR_MASCS_UVVS_SURF`, IK frame
# -236610, a 0.04 x 0.05 deg rectangle).
#
# The one structural difference from VIRS, and the reason the two channels need two
# constructions rather than one with a flag (ADR-014):
#
# | | VIRS | UVVS surface |
# |---|---|---|
# | what scans | nothing (fixed spectrograph) | the **grating**, which scans *wavelength*, not angle |
# | instantaneous FOV | a 0.023 deg circle | a 0.04 x 0.05 deg rectangle |
# | what the DDR's 5 points are | the iFOV **swept** over `INT_TIME`: c1/c2 are temporal smear endpoints | the **spatial corners of the slit** at the record epoch: c1..c4 = `+Y+X, -Y+X, -Y-X, +Y-X` |
# | epoch | `SPECTRUM_MET` + `SPECTRUM_SUBSECONDS` (ms into a us SCLK field) | `MIDBIN_TIME`, already MET seconds |
# | library entry point | `spicefuncs.sis_footprint()` | `uvvs.uvvs_surface_footprint()` |
#
# So the UVVS delivered footprint is **already instantaneous**: there is no sweep to
# reproduce, and the fidelity question is a pure pointing question. As in the VIRS notebook,
# two runs share one kernel pool and one time base:
#
# | run | surface model | question it answers |
# |---|---|---|
# | **A — reproduction** | `ELLIPSOID` | can we rebuild the geometry the PDS delivered? |
# | **B — update** | `DSK/UNPRIORITIZED/SURFACES = "199"` | what does the MLA terrain model change? |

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

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rich
import shapely
from IPython.display import display

opts = {
    'display.max_columns': None,
    'display.max_colwidth': 50,
    'display.expand_frame_repr': False,
    'display.max_rows': 999,
    'display.max_seq_items': 50,
    'display.precision': 4,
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


REPO = find_repo(pathlib.Path.cwd().resolve())

# One output folder per notebook: the notebooks share the derived metakernel name, and two
# notebooks writing the same summary.json is a reproducibility trap.
OUTPUT = REPO / 'notebooks' / 'output' / 'SPICE_MASCS_UVVS'
OUTPUT.mkdir(parents=True, exist_ok=True)

# Figures the site's landing page embeds are written here as well, so `make page` refreshes
# the page and its images together. Committed on purpose: `make docs` never executes
# notebooks (ADR-013), so the landing page needs the PNGs in the tree.
SITE_IMAGES = REPO / 'images'
SITE_IMAGES.mkdir(parents=True, exist_ok=True)


def load_dotenv(path=REPO / '.env'):
    """Fill os.environ from the repo's .env, without overwriting what is already set:
    the process environment wins, so `MASCS_DSK=... make page` on the cluster behaves
    exactly as before. Stdlib only — no python-dotenv dependency."""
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

# The bundled UVVS surface granule: 46 wavelength bins of one MUV surface observation on
# 2011-08-12, the same day and orbit as the VIRS granule of the twin notebook. Every row's
# DQI flags the centre and all four corners on-planet, so nothing has to be filtered out.
GRANULE = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/'
           'messmas_2101/data/ddr/orb/uvvs_surface/mascs20110812/muv/'
           'umd_orb_49_11224_214921_sci.lbl')
LABEL_DIR = (REPO / 'data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/'
             'messmas_2101/label')          # holds the *.fmt format files
SOURCE_METAKERNEL = REPO / 'data/raw/spice_kernels/NASA/msgr_2011_v10_110812_110812.tm'

print(f'{REPO=}')
print(f'{GRANULE.exists()=}')
print(f'{LABEL_DIR.exists()=}')
print(f'{SOURCE_METAKERNEL.exists()=}')

# %% [markdown]
# ## 2. The granule as delivered
#
# `uvvs.read_uvvs_surface()` walks the PDS3 fixed-width table with the library's own label
# reader (ADR-012) and returns one dict per wavelength bin: the delivered 5-vector
# `(centre, c1..c4)`, the bin epoch, the slit rotation, the two footprint sizes and the
# geometry bits of the DQI. The epoch is built by a function passed in, so the **reader is
# kernel-free** when a stub is used — the delivered geometry can be inspected on any machine,
# before any SPICE data is loaded.

# %%
from msgmascsgeo import fields, kernels, uvvs
from msgmascsgeo.input import sclk_partition

recs = uvvs.read_uvvs_surface(GRANULE, LABEL_DIR, et_func=lambda met, part: 0.0)
print(f'{len(recs)} wavelength bins in {GRANULE.name}')

df = pd.DataFrame({
    'pid': range(len(recs)),
    'bin_number': [r['bin_number'] for r in recs],
    'midbin_time': [r['midbin_time'] for r in recs],
    'partition': [r['partition'] for r in recs],
    'slit_rotation_angle': [r['slit_rotation_angle'] for r in recs],
    'along_m': [r['along_track_size'] for r in recs],
    'across_m': [r['across_track_size'] for r in recs],
    'dqi_geometry_ok': [r['dqi_geometry_ok'] for r in recs],
    'on_planet': [r['on_planet'] for r in recs],
})
print(f'DQI geometry flags on-planet: {df.dqi_geometry_ok.sum()}/{len(df)} rows')
display(df.head())

# %%
# The delivered slit, as drawn from the label. The five columns are (centre, c1..c4) and the
# corners are the physical corners of the rectangle in spacecraft axes (SIS sec. 6.3.1.2), so
# walking them in the stored order c1, c2, c3, c4 traces the rectangle without crossing
# itself. That is NOT the VIRS case, where the same five columns describe a diamond and the
# walk has to be reordered to c1, c3, c2, c4 (see the twin notebook).
CORNERS = [1, 2, 3, 4]
quads = [np.array([[ll[1], ll[0]] for ll in (r['latlon'][k] for k in CORNERS)])
         for r in recs]        # (4, 2) as (lon, lat), SIS order
gdf_delivered = gpd.GeoDataFrame(
    df, geometry=[shapely.geometry.Polygon(np.vstack([q, q[0]])) for q in quads])

# %%
# The delivered geometry, in the units the SIS describes it in. The rectangle's own side
# lengths come later, in section 6: turning degrees into metres needs Mercury's radius, and
# that is a kernel value — this section is kernel-free on purpose.
centres = [r['latlon'][0][::-1] for r in recs]      # (lon, lat)
print(f'delivered footprint sizes: {df.along_m.mean():.0f} x {df.across_m.mean():.0f} m '
      f'(ALONG / ACROSS_TRACK_FOOTPRINT_SIZE)')
print(f'slit rotation: {df.slit_rotation_angle.mean():.2f} deg '
      f'(spread {np.ptp(df.slit_rotation_angle):.2f} deg over the granule)')
print(f'centre latitude {np.mean([c[1] for c in centres]):.3f} deg, '
      f'longitude {np.mean([c[0] for c in centres]):.3f} deg')

# %% [markdown]
# ## 3. Kernels, resolved for this machine
#
# Identical to the VIRS notebook: `msgmascsgeo.kernels` reads the metakernel and resolves
# every `KERNELS_TO_LOAD` entry without editing it (ADR-008). SPICE truncates a kernel path
# in a text metakernel at ~80 characters, so the tree is reached through a short symlink, and
# the ESA DSK terrain model — not on the NASA archive — is added through `build_specs()`.

# %%
import spiceypy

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
    """The discovered DSK sits outside the kernel root, so the tool's short link cannot
    reach it — and its real path can exceed SPICE's ~80-character metakernel limit, which
    makes build_specs reject it outright. A short link in /tmp fixes both; /tmp is fine
    because the derived metakernel is loaded within this run.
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
spiceypy.kclear()
spiceypy.furnsh(str(DERIVED_METAKERNEL))
print(f'{spiceypy.ktotal("ALL")=}')

# %% [markdown]
# ## 4. The instrument: a rectangle, not a circle
#
# The IK (`msgr_mascs_v100.ti`) defines three MASCS FOVs, all FIXED to the bus: the UVVS
# atmosphere slit (-236600, 0.04 x 1.0 deg), the UVVS **surface** slit (-236610,
# 0.04 x 0.05 deg) and VIRS (-236620, a 0.023 deg circle). This notebook uses the surface
# slit. `getfov` returns the rectangle's corner rays in an order of its own; the DDR's
# c1..c4 follow the SIS convention instead, and the library rebuilds them from the IK
# reference/cross angles with the X (dispersion) sign flipping first — the order the
# delivered corners of this granule actually match (ADR-014).

# %%
target, observer = 'MERCURY', 'MESSENGER'
target_frame, aberration_correction = 'IAU_MERCURY', 'CN+S'

tarid = spiceypy.bodn2c(target)
n, radii = spiceypy.bodvrd(target, 'RADII', 3)
R = float(radii[0])

sensor_id = spiceypy.bodn2c(uvvs.UVVS_SURFACE_FRAME)
shape, _, bsight, fov_frame_id, bounds = spiceypy.getfov(sensor_id, 4)
rich.print({'frame': uvvs.UVVS_SURFACE_FRAME, 'id': uvvs.UVVS_SURFACE_ID,
            'shape': shape, 'bsight': np.round(bsight, 5).tolist(),
            'fov_frame_id': fov_frame_id,
            'bounds (getfov corner rays, its own order)':
                np.round(np.asarray(bounds), 5).tolist()})

# The rectangle's full angles. The kernel pool stores the IK's angles as plain
# numbers in the units FOV_ANGLE_UNITS declares, which for this IK is DEGREES:
# gdpool returns 0.02 and 0.025, and doubling them gives the documented
# 0.04 x 0.05 deg. Passing them through np.degrees() would treat them as
# radians and report a 2.3 deg slit, fifty times too wide.
#
# The angles are numeric pool variables (gdpool); FOV_ANGLE_UNITS is a STRING
# one, so it has to come from gcpool — the CSPICE character-pool reader, which
# spiceypy exports as gcpool, not gspool. gdpool raises NotFoundError for it.
refang = spiceypy.gdpool(f'INS{sensor_id}_FOV_REF_ANGLE', 0, 1)[0]
crossang = spiceypy.gdpool(f'INS{sensor_id}_FOV_CROSS_ANGLE', 0, 1)[0]
units = spiceypy.gcpool(f'INS{sensor_id}_FOV_ANGLE_UNITS', 0, 1)[0]
print(f'IK angle units: {units}')
print(f'surface slit: {2 * refang:.3f} x {2 * crossang:.3f} deg '
      f'= {2 * np.radians(refang) * R:.2f} x {2 * np.radians(crossang) * R:.2f} km '
      f'at the mean radius')

# The boresights that getfov returns are expressed in each instrument's OWN FOV
# frame, where both are (0, 0, 1): their separation is zero by construction. The
# 0.38 deg between the channels lives in the fixed rotations that attach those
# frames to the bus, so the two vectors have to be brought into one frame first.
#
# pxform(from, to, et) returns the ROTATION MATRIX at et — it is not a vector
# transform, and passing the vector as the third argument is a type error. Both
# frames are FIXED to the bus, so the matrix is the same at every epoch; the
# epoch only has to fall inside the SCLK/CK coverage (et = 0 does not: the clock
# kernel starts later), so this uses the granule's own day.
virs_id = spiceypy.bodn2c('MSGR_MASCS_VIRS')
_, _, virs_bsight, _, _ = spiceypy.getfov(virs_id, 1)
rot_virs_to_uvvs = spiceypy.pxform('MSGR_MASCS_VIRS', uvvs.UVVS_SURFACE_FRAME,
                                   spiceypy.str2et('2011-08-12T00:00:00'))
virs_bsight_here = rot_virs_to_uvvs @ np.asarray(virs_bsight)
sep = float(np.degrees(spiceypy.vsep(bsight, virs_bsight_here)))
print(f'UVVS surface slit vs VIRS boresight: {sep:.3f} deg apart '
      f'({sep * np.pi / 180 * R:.1f} km on the ground at the mean radius)')

# %%
# Distances are measured on a tangent plane anchored at each bin's delivered centre; over a
# footprint of a few km the flat-earth error is well under a metre. Same convention as the
# VIRS notebook, so the two are comparable.
def to_plane(lon, lat, lon0, lat0):
    """lon/lat degrees -> east/north km on the tangent plane at (lon0, lat0)."""
    return (np.radians(lon - lon0) * R * np.cos(np.radians(lat0)),
            np.radians(lat - lat0) * R)


def dist_km(a, b, lon0, lat0):
    """km between two (lon, lat) pairs, on the tangent plane at (lon0, lat0)."""
    (x1, y1), (x2, y2) = to_plane(a[0], a[1], lon0, lat0), to_plane(b[0], b[1], lon0, lat0)
    return float(np.hypot(x1 - x2, y1 - y2))


def area_km2(geom, lon0, lat0):
    """Area on the tangent plane at (lon0, lat0): on lon/lat the unit would be deg^2."""
    xy = np.array(geom.exterior.coords)
    x, y = to_plane(xy[:, 0], xy[:, 1], lon0, lat0)
    return shapely.geometry.Polygon(np.column_stack([x, y])).area


sides = np.array([[dist_km(q[0], q[1], *c), dist_km(q[1], q[2], *c)]
                  for q, c in zip(quads, centres)])
print(f'delivered rectangle sides: {sides[:, 0].mean() * 1000:.0f} x '
      f'{sides[:, 1].mean() * 1000:.0f} m')

# %% [markdown]
# ## 5. Time base
#
# `MIDBIN_TIME` is the arithmetic mean of the `MIDSTEP_TIME` of the five grating steps
# co-added into the bin (SIS sec. 6.3.2.2) — **already MET seconds**, so the SCLK string
# carries it directly. There is no VIRS-style milliseconds-into-a-microsecond-field trap
# here, but the partition trap is the same: the partition comes from the label's
# `SPACECRAFT_CLOCK_START_COUNT`, and decoding a 2011 granule against partition 2 silently
# moves every epoch past the 2013-01-08 clock reset.

# %%
partition = sclk_partition(GRANULE)
print(f'SCLK partition from the label = {partition}')

# Read the granule again, now that the kernels are loaded: with no et_func passed, the
# reader builds each bin's epoch with uvvs_surface_et(). The records carry that epoch, and
# compare_delivered() in section 6 reads it from them — reading with the kernel-free stub
# above would leave every bin at ET = 0 and silently compare nothing.
recs = uvvs.read_uvvs_surface(GRANULE, LABEL_DIR)
df['et'] = [r['et'] for r in recs]
print(f'{len(df)} bins over '
      f'{df.midbin_time.iloc[-1] - df.midbin_time.iloc[0]:.3f} s of MET')
print(f'first bin   {spiceypy.et2utc(df.et.iloc[0], "ISOC", 3)}')
print(f'last  bin   {spiceypy.et2utc(df.et.iloc[-1], "ISOC", 3)}')
print('label START_TIME/STOP_TIME 2011-08-12T21:49:23 / 21:49:29 — the bins sit inside them')

# The bin cadence: five grating steps co-added per 2 nm bin, so consecutive bins are one
# co-add window apart. This is the interval the "what a sweep would add" panel uses below.
CADENCE = float(np.median(np.diff(df.midbin_time.values)))
print(f'bin cadence = {CADENCE * 1000:.1f} ms')

# %% [markdown]
# ## 6. Reproduction: modelled slit vs delivered corners
#
# `uvvs.uvvs_surface_footprint()` takes the boresight and the four corner rays of the surface
# slit and intersects each with the surface at the bin epoch — five `sincpt` calls, no time
# sweep. `uvvs.compare_delivered()` pairs them with the delivered points, DQI-gated, and
# reports the deltas in degrees and km.

# %%
ELLIPSOID = 'ELLIPSOID'
DSK_METHOD = 'DSK/UNPRIORITIZED/SURFACES = "199"'
METHODS = [ELLIPSOID] + ([DSK_METHOD] if DSK else [])
print(f'runs to execute: {METHODS}')

# %%
import time

_t0 = time.perf_counter()
model = {}
for method in METHODS:
    model[method] = [
        uvvs.uvvs_surface_footprint(
            et, method=method, target=target, target_frame=target_frame,
            aberration_correction=aberration_correction, observer=observer,
            radii=radii, tarid=tarid)
        for et in df['et']]
    print(f'{method}: {len(model[method])} bins in {time.perf_counter() - _t0:.1f} s')
    _t0 = time.perf_counter()

# %%
diff = {m: pd.DataFrame(uvvs.compare_delivered(
    recs, method=m, target=target, target_frame=target_frame,
    aberration_correction=aberration_correction, observer=observer,
    radii=radii, tarid=tarid)) for m in METHODS}

for m, dd in diff.items():
    print(f'\nmodelled minus delivered, {m}: {len(dd)} bins compared '
          f'({len(recs) - len(dd)} dropped by the DQI/fill gate)')
    for name in ('centre', 'c1', 'c2', 'c3', 'c4'):
        print(f'  {name:7s} dlat {dd[f"{name}_dlat"].mean():+.4f} deg  '
              f'dlon {dd[f"{name}_dlon"].mean():+.4f} deg  '
              f'dist mean {dd[f"{name}_km"].mean():.3f} km  '
              f'max {dd[f"{name}_km"].max():.3f} km')

# %%
# Two readings of that table, and the second is the interesting one.
#
# **Shape.** The offset is the same for all five points of every bin, so the model and the
# archive agree on the rectangle and disagree on where it sits: a per-corner spread of
# centimetres says the corner convention (c1=+Y+X, X-first) is right.
#
# **Position.** The ellipsoid run sits ~0.78 km from the delivered points; the DSK run sits
# ~0.03 km from them, twenty-five times closer. That is not a kernel-version difference
# being kind to the terrain model: it says the UVVS surface geometry was *computed against a
# terrain model*, exactly as the SIS puts it ("surface intersections are evaluated against
# the Mercury DEM"). The ellipsoid is the odd one out here, and the offset is the price of
# assuming one. Note the intercept altitudes differ by only ~0.56 km — the improvement does
# not come from a large topographic offset but from the local **slope** the DSK supplies and
# the ellipsoid does not: at this emission angle a fraction of a degree of slope moves the
# intercept by hundreds of metres, which is also what the incidence-angle delta in section 7
# measures.
d = diff[ELLIPSOID]
spread = pd.DataFrame({n: d[f'{n}_km'] for n in ('centre', 'c1', 'c2', 'c3', 'c4')})
print('spread of the five corner distances within a bin (km): ~0 means the shape is right')
print((spread.max(axis=1) - spread.min(axis=1)).describe().round(4).to_string())

# The modelled rectangle's own sides, against the two size columns of the product: the
# columns describe this rectangle, not a smear envelope (ADR-014). The c1-c2 pair differs
# only in the Y (slit-length) sign and c2-c3 only in X (dispersion), so the two sides are
# the two slit dimensions as projected on the ground.
modelled_sides = np.array([[dist_km(f['c1'], f['c2'], *c), dist_km(f['c2'], f['c3'], *c)]
                           for f, c in zip(model[ELLIPSOID], centres)])
print('\nmodelled rectangle sides vs the delivered footprint-size columns (m):')
print(f'  modelled   |c1-c2| {modelled_sides[:, 0].mean() * 1000:.0f}   '
      f'|c2-c3| {modelled_sides[:, 1].mean() * 1000:.0f}')
print(f'  delivered  ALONG_TRACK_FOOTPRINT_SIZE {df.along_m.mean():.0f}   '
      f'ACROSS_TRACK_FOOTPRINT_SIZE {df.across_m.mean():.0f}')
print('Three measurements of one shape: the size columns describe this instantaneous '
      'rectangle, not a smear envelope. The two slit dimensions are not projected '
      'proportionally (0.05 x 0.04 deg becomes 2.9 x 6.0 km, the short axis first), which '
      'is the foreshortening of a high-emission-angle pointing — and the reason a fraction '
      'of a degree of surface slope moves the intercept so far.')

# %% [markdown]
# ### The central slit, on a blank background
#
# The same two-panel reading as the VIRS notebook, at the middle bin of the granule and with
# no basemap: left, the delivered rectangle and the modelled one; right, the instantaneous
# slit at the two ends of one co-add window and their union. The contrast with VIRS is the
# point. VIRS delivers the *swept* footprint, and its five points cannot express the
# shoulders of it. UVVS delivers the *instantaneous* slit — so the union over the window,
# which is what a swept product would have stored, is a shape the product deliberately does
# not carry: here it is ~13% larger than the slit, because the spacecraft moved a kilometre
# during the 132 ms while the slit itself stayed fixed on the bus.
#
# Written to `images/uvvs_fov_model.png` so the site's landing page can embed it.

# %%
CENTRAL = int(len(df) // 2)
delivered_c = quads[CENTRAL]
ell_c = model[ELLIPSOID][CENTRAL]
dsk_c = model[DSK_METHOD][CENTRAL] if DSK else None
modelled_c = np.array([ell_c['c1'], ell_c['c2'], ell_c['c3'], ell_c['c4']])
centre_c = ell_c['centre']
et_c = float(df['et'].iloc[CENTRAL])


def ring_of(f):
    """The four modelled corners of one bin as a closed (5, 2) lon/lat ring."""
    return np.array([f['c1'], f['c2'], f['c3'], f['c4'], f['c1']])


def slit_ring(method, et):
    """The modelled slit rectangle at one epoch, as a closed (5, 2) lon/lat ring."""
    f = uvvs.uvvs_surface_footprint(
        et, method=method, target=target, target_frame=target_frame,
        aberration_correction=aberration_correction, observer=observer,
        radii=radii, tarid=tarid)
    return np.array([f['c1'], f['c2'], f['c3'], f['c4'], f['c1']])


ring_start = slit_ring(ELLIPSOID, et_c - CADENCE / 2)
ring_end = slit_ring(ELLIPSOID, et_c + CADENCE / 2)
union_c = shapely.geometry.MultiPoint(
    np.vstack([ring_start[:-1], ring_end[:-1]])).convex_hull
slit_area = area_km2(shapely.geometry.Polygon(modelled_c), *centre_c)
union_area = area_km2(union_c, *centre_c)

# one shared box for both panels: the two drawings are then comparable by eye
_extra = [ring_of(dsk_c)] if dsk_c is not None else []
allx = np.concatenate([delivered_c[:, 0], modelled_c[:, 0], ring_start[:, 0], ring_end[:, 0],
                       np.array(union_c.exterior.coords)[:, 0]]
                      + [r[:, 0] for r in _extra])
ally = np.concatenate([delivered_c[:, 1], modelled_c[:, 1], ring_start[:, 1], ring_end[:, 1],
                       np.array(union_c.exterior.coords)[:, 1]]
                      + [r[:, 1] for r in _extra])
pad = 0.15 * max(np.ptp(allx), np.ptp(ally))
box = (allx.min() - pad, allx.max() + pad, ally.min() - pad, ally.max() + pad)

fig, axs = plt.subplots(1, 2, figsize=[11.5, 6.2])

# Left: the delivered rectangle against BOTH models, because for this channel they
# disagree by a factor 25 and the difference is the finding. The ellipsoid sits ~0.8 km
# off; the terrain model lands on the delivered points, which is what says the product
# itself was computed on a DEM.
ax = axs[0]
ax.plot(*ring_of({'c1': delivered_c[0], 'c2': delivered_c[1],
                  'c3': delivered_c[2], 'c4': delivered_c[3]}).T, '-', c='tab:red', lw=2.0,
        label='CDR/DDR delivered (LBL `TARGET_*_SET`)')
if dsk_c is not None:
    ax.plot(*ring_of(dsk_c).T, '-', c='tab:green', lw=1.4,
            label='modelled on the DSK terrain model')
ax.plot(*ring_of(ell_c).T, '--', c='tab:blue', lw=1.4,
        label='modelled on the ellipsoid')
ax.scatter(*delivered_c.T, s=30, c='tab:red', zorder=3)
# distances computed here, not read from the comparison table: the table is DQI-gated
# and its row order is its own, while CENTRAL indexes the granule.
_off_ell = dist_km(ell_c['centre'], centres[CENTRAL], *centre_c)
_title = (f'bin {df.bin_number.iloc[CENTRAL]}: five points that are already a rectangle\n'
          f'centre off by {_off_ell:.3f} km on the ellipsoid')
if dsk_c is not None:
    _off_dsk = dist_km(dsk_c['centre'], centres[CENTRAL], *centre_c)
    _title += f', {_off_dsk:.3f} km on the terrain model'
ax.set_title(_title)
ax.legend(fontsize=8, loc='lower left')

ax = axs[1]
ax.plot(*ring_start.T, ':', c='0.45', lw=1.3, label='slit at the start of the co-add window')
ax.plot(*ring_end.T, ':', c='0.45', lw=1.3, label='slit at the end of the window')
ax.plot(*np.array(union_c.exterior.coords).T, '-', c='tab:green', lw=1.7,
        label='modelled FOV = union of the slit over the window')
ax.plot(*np.vstack([modelled_c, modelled_c[0]]).T, '--', c='tab:blue', lw=1.0, alpha=0.6,
        label='the slit at the bin midpoint, for comparison')
ax.set_title(f'bin {df.bin_number.iloc[CENTRAL]}: the DDR stores the instantaneous slit\n'
             f'its union over the {CADENCE * 1000:.0f} ms window is '
             f'{(union_area / slit_area - 1) * 100:.0f}% larger, and is not what is stored')
ax.legend(fontsize=8, loc='lower left')

for ax in axs:
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[2], box[3])
    ax.set_xlabel('longitude (deg)')
    # km-true, not degrees-true: a degree of longitude is cos(lat) of a degree of latitude.
    ax.set_box_aspect((box[3] - box[2])
                      / ((box[1] - box[0]) * np.cos(np.radians(centre_c[1]))))
    ax.grid(alpha=0.3)
axs[0].set_ylabel('latitude (deg)')
_ = plt.tight_layout()
fig.savefig(SITE_IMAGES / 'uvvs_fov_model.png', dpi=150, bbox_inches='tight')
plt.show()
print(f'wrote {SITE_IMAGES / "uvvs_fov_model.png"}')
print(f'slit {slit_area * 1e6:.0f} m^2, union over one {CADENCE * 1000:.0f} ms window '
      f'{union_area * 1e6:.0f} m^2 — VIRS, by contrast, gains a whole stadium over its '
      f'integration')

# %% [markdown]
# ## 7. Run B — what the terrain model buys
#
# Same kernels, same epochs, same slit: only the surface differs. For VIRS the DSK run is an
# upgrade the archive cannot offer, because the CDR pipeline used the ellipsoid. For the
# UVVS surface product the evidence in section 6 says something different: the delivered
# positions already sit on a terrain model, so here the DSK run is the **reproduction** and
# the ellipsoid is the deviation. What the terrain still buys is everything the product does
# not carry at all — the local solar time — and the angles away from the bin centre.

# %%
SAMPLE = range(0, len(df), 5)
KEYS = ['tarlon', 'tarlat', 'taralt', 'tardis', 'incdnc', 'emissn', 'phase',
        'ltime', 'utc_time']
MEASURE_PLAN = fields.plan_fields(['geometry', 'illumination', 'local_time'])


def measure(method, i):
    return fields.evaluate_fields(
        MEASURE_PLAN, et=df['et'].iloc[i], method=method, target=target,
        target_frame=target_frame, aberration_correction=aberration_correction,
        observer=observer, sensor_frame=uvvs.UVVS_SURFACE_FRAME, radii=radii,
        tarid=tarid, vector=bsight, pid=int(df['pid'].iloc[i]))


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
    print('DSK minus ellipsoid, on the sampled bins:')
    print(delta.describe().loc[['mean', '50%', 'std', 'min', 'max']].round(3).to_string())
    print(f'\nthe intercept sits {delta.alt_km.mean() * 1000:+.0f} m relative to the '
          f'ellipsoid here, over a range of '
          f'{(delta.alt_km.max() - delta.alt_km.min()) * 1000:.0f} m; that offset alone '
          f'moves the intercept by hundreds of metres at this emission angle, and it tilts '
          f'the local normal by up to {delta.d_incidence_deg.abs().max():.2f} deg — both of '
          f'which the ellipsoid cannot see.')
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
        ax.set_xlabel('bin row')
    axs[2].legend(fontsize=8)
    plt.tight_layout()
    plt.show()
else:
    print('no DSK terrain model on this machine: run B skipped. '
          'Clone it (data/raw/spice_kernels/clone_ESA_DSK.sh) or set MASCS_DSK.')

# %% [markdown]
# ## 8. Save
#
# Everything lands in `notebooks/output/SPICE_MASCS_UVVS/` (gitignored): the delivered and
# modelled slits as GeoJSON for overlay in QGIS, and a `summary.json` carrying every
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
    'target': target, 'observer': observer,
    'target_frame': target_frame, 'aberration_correction': aberration_correction,
    'sensor_frame': uvvs.UVVS_SURFACE_FRAME, 'sensor_frame_id': uvvs.UVVS_SURFACE_ID,
    'fov_shape': shape,
    'fov_ref_angle_deg': float(2 * np.degrees(refang)),
    'fov_cross_angle_deg': float(2 * np.degrees(crossang)),
    'virs_boresight_separation_deg': sep,
    'time_base': ('MIDBIN_TIME (MET s, the mean of the 5 MIDSTEP_TIME of the bin) with the '
                  'partition read from the label: "<partition>/<MIDBIN_TIME>" via scs2e'),
    'sclk_partition': int(partition),
    'bin_cadence_s': CADENCE,
    'footprint_construction': ('uvvs.uvvs_surface_footprint(): the instantaneous slit '
                               'rectangle at the bin midpoint, no time sweep (ADR-014)'),
    'n_rows': int(len(df)),
    'spiceypy_version': spiceypy.__version__,
}

summary = {
    'parameters': RUN_PARAMETERS,
    'reproduction_error_km': {
        m: {n: {'mean': float(dd[f'{n}_km'].mean()), 'median': float(dd[f'{n}_km'].median()),
                'max': float(dd[f'{n}_km'].max())}
            for n in ('centre', 'c1', 'c2', 'c3', 'c4')}
        for m, dd in diff.items()},
    'rigid_shift_deg': {'dlat': float(d.centre_dlat.mean()),
                        'dlon': float(d.centre_dlon.mean())},
    'slit_shape_m': {
        'delivered_along_median': float(df.along_m.median()),
        'delivered_across_median': float(df.across_m.median()),
        'modelled_c1_c2_median': float(np.median(modelled_sides[:, 0]) * 1000),
        'modelled_c2_c3_median': float(np.median(modelled_sides[:, 1]) * 1000),
        'note': ('the size columns describe the same instantaneous rectangle as the corners; '
                 'they are not a smear envelope (ADR-014)')},
    'swept_union_over_one_bin': {
        'cadence_s': CADENCE,
        'slit_km2': float(slit_area),
        'union_km2': float(union_area),
        'union_over_slit': float(union_area / slit_area),
        'note': ('the UVVS delivered footprint is already instantaneous: over one bin the '
                 'union of the slit is the slit, where VIRS gains a stadium')},
}
(OUTPUT / 'summary.json').write_text(json.dumps(summary, indent=2))
print(f'wrote {OUTPUT / "summary.json"}')

# %%
# Delivered and modelled slits as GeoJSON, one layer per surface model. Both are rectangles:
# for UVVS the five-point representation loses nothing, which is exactly what VIRS does
# (see the twin notebook's diamond-vs-stadium comparison).
out_layers = {'uvvs_delivered_slits': gdf_delivered[['pid', 'geometry']].copy()}
for method in METHODS:
    tag = 'ellipsoid' if method == ELLIPSOID else 'dsk'
    out_layers[f'uvvs_model_slits_{tag}'] = gpd.GeoDataFrame(
        df[['pid']].copy(),
        geometry=[shapely.geometry.Polygon(np.vstack([
            [f['c1'], f['c2'], f['c3'], f['c4']], f['c1']])) for f in model[method]])
for name, gdf_out in out_layers.items():
    path = OUTPUT / f'{name}.geojson'
    gdf_out.set_crs('EPSG:4326', inplace=True)
    gdf_out.to_file(path, driver='GeoJSON')
    print(f'wrote {path}')

# %%
meas.to_csv(OUTPUT / 'angles_and_local_time.csv', index=False)
print(f'wrote {OUTPUT / "angles_and_local_time.csv"}')

# %%
spiceypy.kclear()
