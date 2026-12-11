# ADR-014: UVVS surface FOV — read, model, compare
- **Status:** Proposed
- **Date:** 2026-12-09
- **Scope:** `msgmascsgeo/*`, `tests/*`, `notebooks/SPICE_MASCS_UVVS.*`, `uvvs.qmd`
- **Author:** session (human-directed)

## Implementation result (2026-12-09, first validation)

The comparison ran on the bundled 46-row MUV granule (`umd_orb_49_11224_214921`,
nadir, all DQI geometry flags on-planet). Two conventions were settled by the data:

- **Corner order:** the SIS list (c1=+Y+X, c2=-Y+X, c3=-Y-X, c4=+Y-X) cycles
  with the **X (dispersion / IK reference) sign flipping first**. The Y-first
  cycling implied by `getfov`'s own corner list maps delivered c2<->c4
  (best-assignment test: 10/10 bins). `_corner_vectors` implements the
  X-first order.
- **No smear in the corners:** the delivered polygon's sides (2914 x 6010 m)
  equal the modelled instantaneous rectangle (2921 x 5963 m) at the bin
  midpoint; the `ALONG/ACROSS_TRACK_FOOTPRINT_SIZE` columns (2921 x 5965 m)
  are the dimensions of that same polygon, not a smear envelope. The RAG
  extraction's "footprint smears across the ground" applies to the size
  columns' semantics across the observation, not to the per-bin corners.

**The surface model that reproduces the delivered geometry is the DSK, not the
ellipsoid** — the opposite of VIRS, and the strongest single result of this ADR:

| surface model | centre delta vs delivered | corners |
|---|---|---|
| `ELLIPSOID` | 0.779 km mean, 0.832 km max | 0.72–0.81 km mean |
| `DSK/UNPRIORITIZED/SURFACES = "199"` | **0.033 km mean, 0.128 km max** | 0.021–0.063 km mean |

The UVVS surface DDR was therefore produced against a terrain model, exactly as
`uvvs_cdr_ddr_sis` states ("surface intersections are evaluated against the
Mercury DEM"), while the VIRS DDR was not. The intercept altitude differs by
only ~0.56 km between the two models here, so the gain is not height: it is
**slope**, which moves the local normal by up to 3.75 deg at this emission angle
and the intercept by hundreds of metres. Consequence for the tool: for UVVS the
DSK run is the *reproduction* check and the ellipsoid is the deviation, so a
UVVS run without a terrain model cannot make a fidelity claim at all — it must
say so (the notebook does).

Model validated on one nadir granule; flip to `Active` after cross-checking
off-nadir or DSK-surface rows (the combined `uvvs_virs_combined` product
cross-check is the next step, per TBD).

## Context

The tool models VIRS footprints (ADR-004 reader, `sis_footprint` construction,
ADR-011 `compute`). UVVS is the other MASCS detector: a scanning *grating*
spectrometer whose delivered surface DDR carries the same 5-vector
`TARGET_LATITUDE_SET`/`TARGET_LONGITUDE_SET` convention, but with a different
geometric meaning. The facts below were extracted from the SIS documents into
`.ai/extra/UVVS_CDRSIS-FOV_model_instructions.md` (RAG output, human-supplied)
and verified against `msgr_mascs_v100.ti` and the bundled test granule.

Key facts (verified where noted):

- Frames (verified in `msgr_mascs_v100.ti`): `MSGR_MASCS_UVVS_ATMO` (-236600,
  RECTANGLE 0.04° x 1.0°), `MSGR_MASCS_UVVS_SURF` (-236610, RECTANGLE
  0.04° x 0.05°), `MSGR_MASCS_VIRS` (-236620, CIRCLE 0.023°). All three FIXED
  to the bus (PLATFORM_ID -236000) — no pivot kernel exists or is needed
  (ADR-014 context; see the refuted blocker in `03_CURRENT_STATUS.md`).
- UVVS has **no scan mirror**: the grating scans wavelength, not angle. The
  per-record footprint is the **instantaneous slit rectangle** at the record
  epoch, NOT a time-swept construction like VIRS's (whose c1/c2 are temporal
  smear endpoints).
- Corner convention (SIS): c1..c4 are the spatial corners of the slit in
  spacecraft axes (c1=+Y+X, c2=-Y+X, c3=-Y-X, c4=+Y-X). Ground smear during
  the observation is *reported* (`ALONG_TRACK_FOOTPRINT_SIZE`,
  `ACROSS_TRACK_FOOTPRINT_SIZE`, `SLIT_ROTATION_ANGLE`) but not part of the
  delivered corner geometry.
- Epoch: `MIDBIN_TIME` (surface DDR) is MET seconds at the bin midpoint;
  float-MET SCLK string `"<MET_PARTITION>/<MIDBIN_TIME>"` via `scs2e`
  (no ms-vs-us trap — the value is already seconds).
- The delivered ground truth for comparison: the UVVS surface DDR's own
  `TARGET_*_SET` 5-vectors (46-row MUV granule bundled under
  `data/raw/test/.../orb/uvvs_surface/`), plus the joint UVVS/VIRS product
  (`uvvs_virs_combined`, cross-references VIRS and UVVS centres).

## Decision

Add UVVS surface-FOV support as **three pieces**, mirroring the VIRS design:

1. **Read** (`msgmascsgeo/uvvs.py`): `read_uvvs_surface(lbl)` over the shared
   PDS3 reader — per record: `bin_number`, `midbin_time`, `et` (partition from
   `sclk_partition()`, epoch via `uvvs_surface_et()`), the delivered
   `latlon` (5,2), `slit_rotation_angle`, `along/across_track_footprint_size`,
   and the geometry bits of `DATA_QUALITY_INDEX` (center + corners on-planet).
   `read_uvvs_virs_combined(lbl)` for the joint product (deferred to step 2,
   see TBD).
2. **Model** (`uvvs_surface_footprint(midbin_time, partition, ...)`): the
   updated FOV polygon — at the record epoch, take the four corner vectors +
   boresight of `MSGR_MASCS_UVVS_SURF` from the IK (`getfov(-236610)`), and
   `sincpt` each ray onto Mercury (ELLIPSOID or DSK, same knob as VIRS).
   Output: `centre, c1..c4` as (lon, lat) degrees — the instantaneous slit
   projection, no time sweep. This is deliberately a **new function**, not a
   mode of `sis_footprint` (different construction, different corner
   semantics).
3. **Compare** (kernel-gated tests + a comparison runner): per-corner paired
   deltas (model vs delivered), in degrees and km, per row of the bundled
   granule; DQI-gated (only rows with center+all corners on-planet). The
   runner writes a per-row table for notebook inspection.

The model output (the updated FOV polygon per record) is the product; writing
it to GeoJSON/GeoParquet and CLI integration come later (TBD).

## Resulting Specification

- `msgmascsgeo/uvvs.py` must provide `uvvs_surface_et()`, `read_uvvs_surface()`,
  and `uvvs_surface_footprint()` with docstrings citing the SIS sections.
- The epoch must use the float-MET SCLK string with the partition from the
  label (`SPACECRAFT_CLOCK_START_COUNT`), never a hardcoded partition.
- The footprint must project all four IK corner vectors + the boresight at
  MIDBIN_TIME (no integration-time sweep).
- Comparison must be per-corner, DQI-gated, and report degrees and km.
- Kernel-free reader tests run everywhere; model tests skip loudly without
  the 2011 kernel set (ADR-002 convention).

## Alternatives Considered

- Extend `sis_footprint()` with a `sensor='UVVS'` mode: rejected — the corner
  semantics differ (spatial corners vs temporal smear endpoints); a flag would
  couple two constructions into one function.
- Reuse the delivered corners only (no modelling): rejected — the goal is an
  independent model to validate the archive and later propagate to DSK
  terrain and off-nadir geometries.
- Model the atmosphere/limb geometry now: deferred (see TBD) — different
  target definition (tangent point), different DDR columns.

## Consequences

- Positive: independent validation of the UVVS surface DDR geometry; the
  geometry model covers both MASCS detectors; the comparison table feeds the
  notebook page later.
- Negative: a second footprint construction to keep consistent with the
  archive convention; the corner-order convention (c1=+Y+X...) must be
  verified against the data before any claim (the comparison does exactly
  that).

## TBD (recorded, deferred)

- **Atmosphere/limb UVVS geometry** (tangent-point model, `TARGET_ALTITUDE`
  3-vector, `UVVSSCID.FMT` atmosphere columns): to be done after the surface
  model is validated. Not specified here.
- **`compute` CLI integration** (ADR-011 contract extension for UVVS rows)
  and GeoJSON/GeoParquet output of the modelled polygons: to be done after
  the comparison validates the model.
- **Joint UVVS/VIRS combined product** (`uvvs_virs_combined`,
  `VIRS_UVVS_MATCH`/`VIRS_UVVS_OFFSET_PERCENTAGE` cross-checks): the next
  step after step 1 validates.

## Verification

Executed 2026-12-09 (conda env `mertis`, cluster volume with the DSK):

- [x] `python -m pytest tests/ -q -m "not download"` → **106 passed, 1 deselected**
      (the download test), no regression from the UVVS additions
- [x] Comparison runner on the bundled MUV granule, executed end to end in
      `notebooks/SPICE_MASCS_UVVS.ipynb` (`nbconvert --execute` rc=0): per-corner
      deltas for centre + c1..c4 on both surface models, DQI-gated (46/46 rows
      pass the gate, 0 dropped). Ellipsoid 0.779 km mean / 0.832 km max;
      DSK **0.033 km mean / 0.128 km max** — see the Implementation result for
      why the DSK, not the ellipsoid, is the reproduction here.
- [x] Shape check: the spread of the five corner distances within a bin
      (0.088 km mean) is an order of magnitude below the centre delta on the
      DSK run, i.e. the modelled *shape* matches, not just the position.
- [x] `notebooks/SPICE_MASCS_UVVS.ipynb` executes clean and writes
      `images/uvvs_fov_model.png`, the three GeoJSON layers,
      `angles_and_local_time.csv` and `summary.json`
- [ ] `manual:` cross-check off-nadir / high-emission rows and the
      `uvvs_virs_combined` product before flipping `Active`

Three API traps hit and fixed while executing the notebook, recorded because
they are silent-wrong or hard-to-guess:

- `gdpool` reads **numeric** kernel-pool variables only; `INS*_FOV_ANGLE_UNITS`
  is a string and raises `NotFoundError`. The character reader is
  `spiceypy.gcpool` (CSPICE `gcpool`), not `gspool`, which does not exist.
- The IK's FOV angles are already in the units `FOV_ANGLE_UNITS` declares
  (`DEGREES` here), so `np.degrees()` on them yields a 2.3 deg slit, 50x too
  wide.
- `pxform(from, to, et)` takes an **epoch** and returns a rotation matrix; it is
  not a vector transform. Passing the vector as the third argument is a
  `TypeError`. Both MASCS FOV frames are FIXED to the bus, so the matrix is
  epoch-independent — but the epoch still has to be inside the SCLK/CK coverage
  (`et = 0` raises `VALUEOUTOFRANGE` from `SCEC01`). Measured separation of the
  VIRS and UVVS-surface boresights: **0.374 deg**, constant with epoch.

## Waiver

None (no constraint overridden).
