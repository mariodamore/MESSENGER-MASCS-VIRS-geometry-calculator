# UVVS — FOV model, facts extracted from the mission documentation

> **What this file is.** The working extraction behind the UVVS surface geometry model
> (ADR-014): the two slits, the grating time tags, the corner convention and the product
> structure, taken from the MASCS document set published with PDS volume `messmas_2101`.
> It is the raw material of the published page
> [`uvvs.qmd`](../../uvvs.qmd) — that page is the curated version, this one keeps the
> provenance, including the prompt the extraction was run with and the gaps the documents
> do not answer.
>
> **Source documents** (all in
> [`messmas_2101/document/`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/);
> each has a `.txt` sibling for grepping):
>
> | File | Cited as |
> |---|---|
> | [`uvvs_cdr_ddr_sis.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_cdr_ddr_sis.pdf) | `uvvs_cdr_ddr_sis` — UVVS CDR/DDR SIS |
> | [`mascs_cal_rpt.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/mascs_cal_rpt.pdf) | `mascs_cal_rpt` — MASCS instrument calibration report |
> | [`uvvs_cdr2ddr_sur.txt`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_cdr2ddr_sur.txt) | `uvvs_cdr2ddr_sur` — CDR to Surface DDR procedures |
> | [`uvvs_cdr2ddr.txt`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_cdr2ddr.txt) | `uvvs_cdr2ddr` — CDR to Atmosphere DDR procedures |
> | [`uvvs_edr2cdr.txt`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_edr2cdr.txt) | `uvvs_edr2cdr` |
> | [`uvvs_calibration_changes_pds7.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_calibration_changes_pds7.pdf) | `uvvs_calibration_changes_pds7` |
> | [`uvvs_calibration_changes_pds11.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_calibration_changes_pds11.pdf) | `uvvs_calibration_changes_pds11` |
> | [`uvvs_processing_updates_pds16.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_processing_updates_pds16.pdf) | `uvvs_processing_updates_pds16` |
> | [`uvvs_virs_combined_ddr_spec.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_virs_combined_ddr_spec.pdf) | `uvvs_virs_combined_ddr_spec` |
>
> **Verified against the data** where the repository has a check: the frame names and ids
> against `msgr_mascs_v100.ti`, and the corner order and the "instantaneous, not swept"
> claim against the bundled granule in
> [`notebooks/SPICE_MASCS_UVVS.py`](../../notebooks/SPICE_MASCS_UVVS.py) — see
> [what the data settled](#what-the-data-settled-not-from-the-documents).
> The twin extraction for the other detector is
> [`VIRS_CDRSIS-FOV_model_instructions.md`](VIRS_CDRSIS-FOV_model_instructions.md).

---

## The prompt this extraction was run with

Kept verbatim because it is the provenance of everything below.

> Role: extract MASCS UVVS facts from these documents (EDR/DDR SIS, instrument papers, PDS
> labels for messmas_2101 / messmas_2001). Cite *document, section* for every claim; quote
> verbatim where wording matters.
>
> Context — our tool already models VIRS geometry: spectrum epoch from `SPECTRUM_MET` +
> `SPECTRUM_SUBSECONDS` via SPICE `scs2e`, SCLK partition from the label's
> `SPACECRAFT_CLOCK_START_COUNT` (partition 1 before 2011-04, 2 after; wrong partition
> silently gives 2004 epochs). `MSGR_MASCS_VIRS` is FIXED to the bus; boresight from the IK
> FOV; delivered footprint = FOV swept over the integration (centre at `t0+T/2`, long axis =
> boresight displacement + iFOV width); surface intercept via `sincpt` on the `IAU_MERCURY`
> ellipsoid or DSK.
>
> Extract about UVVS, one section per topic: **1. time tags** (meaning of `MET_PARTITION`,
> `MID_SPECTRUM_TIME`, `UTC_TIME` — mid- vs start-of-integration; units/format and
> conversion to spacecraft clock; the integration/dwell-time column); **2. FOV and scanning**
> (slit dimensions and instantaneous FOV; scan-mirror motion — raster/stare/frequency scan —
> and whether per-record mirror position is stored, with column, units and zero point;
> whether the effective per-spectrum footprint differs from a static slit projection; which
> IK frames/FOVs UVVS uses in `msgr_mascs_v100.ti`, or whether it shares the VIRS boresight);
> **3. DDR geometry fields** (every UVVS DDR geometry column and its definition — boresight?
> slit centre? slit endpoints? — reference surface, fill values/flags; compare with VIRS's
> `TARGET_LATITUDE_SET`/`TARGET_LONGITUDE_SET` 5-vectors); **4. observation modes**
> (atmospheric scans, surface rasters, stellar occultations, cruise calibration, and their
> product structure; which suit surface modelling; record ordering within a raster; EDR vs
> DDR/CDR); **5. units/calibration** (delivered values, per-record calibration fields,
> geometry-relevant vs radiometric-only); **6. SIS formulas** (quote any UVVS
> footprint/geometry formula, figure or algorithm, as the VIRS SIS sec. 5.4.3/6.3 does for
> VIRS; note stated pointing assumptions such as nadir-only).
>
> End with (a) "Ambiguities and gaps" — what the documents do NOT answer; (b) "Minimal facts
> to port the VIRS pipeline" — the exact per-record fields and constants a geometry
> implementation must read.

---

## 1. Time tags

`SC_TIME` and `PACKET_SUBSECONDS` (`uvvs_cdr_ddr_sis` sec. 6.3.1.1)

* `SC_TIME` (4 bytes, unsigned integer) is the Mission Elapsed Time (MET) in integer seconds
  transmitted by the Integrated Electronics Module (IEM), assigned as the start time of the
  telemetry packet containing the observation.
* `PACKET_SUBSECONDS` (2 bytes, unsigned integer) is the subsecond start time of the packet
  in **5-millisecond increments** (a stored value of 10 = 50 ms).
* Spacecraft time of the first integration in a packet is
  `SC_TIME + PACKET_SUBSECONDS * 0.005 s`.

`MET_PARTITION` (`uvvs_cdr_ddr_sis` sec. 5.4.2 and 6.3.4)

* The spacecraft clock partition number used with MET to perform the time conversion via
  SPICE kernels. Introduced following the planned spacecraft clock reset on **2013-01-08**
  (which reset MET to 1000).
* Expressed in PDS labels as `<met_partition>/<met_seconds>.<met_milliseconds>`, e.g.
  `1/163795843.705` or `2/...`.

`MIDSTEP_TIME` — the CDR step midpoint epoch (`uvvs_cdr_ddr_sis` sec. 6.3.1.2 and App. B)

* Double-precision calculated MET (seconds) representing the **exact midpoint of
  integration** for the N-th individual grating step in a scan sequence.
* The SIS formula, quoted as given:

  ```
  MIDSTEP_TIME = (N - 1) * (INT_TIME + STEP_TIME)/3000
               + SC_TIME + PACKET_SUBSECONDS * 5/1000
               + (INT_TIME/3000)/2
  ```

  with N the 1-based step index (1, 2, ...) and 3000 Hz the nominal grating drive loop
  control interrupt frequency.

`MID_SPECTRUM_TIME` and `MIDBIN_TIME` (`uvvs_cdr_ddr_sis` sec. 6.3.2.2 and 6.3.3)

* `MID_SPECTRUM_TIME` (atmosphere DDRs): MET in seconds evaluated at the **middle wavelength
  (midpoint)** of an individual spectral scan.
* `MIDBIN_TIME` (surface DDRs): MET in seconds, the arithmetic average of `MIDSTEP_TIME`
  across the 5 grating steps co-added into that wavelength bin,
  `MIDBIN_TIME = average(MIDSTEP_TIME)`.

`UTC_TIME` / `STEP_UTC_TIME` (`uvvs_cdr_ddr_sis` sec. 6.3.1.2 and 6.3.3)

* A `YYDOYTHH:MM:SS.00` formatted UTC string derived directly from `MIDSTEP_TIME` or
  `MID_SPECTRUM_TIME` using SPICE kernels.

Integration and timing control columns (`uvvs_cdr_ddr_sis` App. A)

* `INT_TIME`: integration duration in 3000 Hz clock interrupt ticks
  (`seconds = INT_TIME / 3000`).
* `STEP_TIME`: step period in 3000 Hz ticks (`seconds = STEP_TIME / 3000`).
* `PHASE_OFFSET`: phase offset between grating step movement and PMT integration start in
  **0.3 ms** units (default 0). A non-zero value commands the motor controller to begin a
  step before the integration completes, compensating hardware motor latency.

**Repository note.** `MIDBIN_TIME` is already MET seconds, so the SCLK string is
`"<partition>/<MIDBIN_TIME>"` — no milliseconds-into-microseconds trap as in VIRS. The
partition still comes from the label (`input.sclk_partition()`); see
`uvvs.uvvs_surface_et()`.

## 2. FOV and scanning

Slit dimensions and instantaneous FOV (`mascs_cal_rpt` sec. 4.1 and Table 4.1;
`VIRS_CDRSIS.PDF` sec. 5.1)

* **Surface mode (`SLIT_POS = 0`)**: 0.05 deg (spatial, along slit) x 0.04 deg
  (dispersion, cross slit).
* **Atmosphere mode (`SLIT_POS = 1`)**: 1.0 deg x 0.04 deg.
* Slit mask mechanism: a two-position stepper moves a mask containing a 0.175 mm (0.05 deg)
  slot over the main 4.3 x 0.175 mm (1.0 x 0.04 deg) entrance slit.

No scan mirror; grating drive mechanics (`mascs_cal_rpt` sec. 4.1 and 6.4.1)

* **UVVS does not possess a spatial scan mirror.** Spatial motion over the surface or the
  exosphere is driven strictly by spacecraft ground-track motion or spacecraft attitude
  maneuvers (ExoScan tail sweeps, roll maneuvers).
* Spectral scanning is performed internally by rotating an 1800 lines/mm (or 2400 lines/mm)
  diffraction grating with a precision stepper motor.
* Grating position is stored per observation: `START_POS` (start step number), `STEP_COUNT`
  (steps in the scan), `STEP_NUMBER` (N = 0 ... 2400) and `ZIGZAG`
  (0 = sawtooth/flyback, 1 = triangle/zigzag).

Per-spectrum footprint dynamics (`uvvs_cdr_ddr_sis` sec. 6.3.1.2 and Fig. 5b)

* Each grating step captures a near-instantaneous FOV. As the spacecraft moves during a
  multi-step grating scan, the surface footprint smears across the ground.
* Smear and orientation are quantified per record by `ALONG_TRACK_FOOTPRINT_SIZE` (m),
  `ACROSS_TRACK_FOOTPRINT_SIZE` (m), `SLIT_ROTATION_ANGLE` (deg) and `FOOTPRINT_AZIMUTH`
  (deg relative to N-S).

**Repository note — read that last pair of bullets carefully.** The SIS describes smear
*across the observation*; the delivered per-bin corners are **not** smeared. On the bundled
granule the delivered polygon's sides equal the modelled instantaneous rectangle, and the
size columns describe that same rectangle. See
[what the data settled](#what-the-data-settled-not-from-the-documents).

SPICE frames and boresights (`mascs_cal_rpt` sec. 6.1 and Tables 6.1-6.2; frame names and
ids verified against `msgr_mascs_v100.ti`)

* UVVS does **not** share the VIRS boresight; both view through the same Cassegrain
  telescope but are fed by separate focal-plane pickoffs.

| Frame | NAIF id | Shape | Boresight in spacecraft axes |
|---|---|---|---|
| `MSGR_MASCS_UVVS_ATMO` | -236600 | RECTANGLE 0.04 x 1.0 deg | `[-0.00171, -0.00037, +0.999998]` (+0.098 deg XZ, -0.021 deg YZ) |
| `MSGR_MASCS_UVVS_SURF` | -236610 | RECTANGLE 0.04 x 0.05 deg | `[-0.00171, -0.00054, +0.999998]` (+0.098 deg XZ, -0.031 deg YZ) |
| `MSGR_MASCS_VIRS` | -236620 | CIRCLE 0.023 deg | `[-0.00830, -0.00003, +0.999965]` (+0.478 deg XZ, -0.002 deg YZ) |

* All three are `FIXED` to the bus (PLATFORM_ID -236000): no pivot kernel exists or is needed.
* Physical separation: the VIRS boresight is offset from the UVVS surface slit centre by
  **0.380 deg** along the dispersion direction (-X) and 0.029 deg along cross-dispersion.

## 3. DDR geometry fields

### A. Surface DDR columns (`UVVSSCID_SUR.FMT` / `UVVSSCID_FUV_SUR.FMT`)

| Column | Definition |
|---|---|
| `TARGET_LATITUDE_SET` | 8 bytes x 5: latitude 5-vector `(centre, c1, c2, c3, c4)` of the 0.05 x 0.04 deg surface footprint, degrees |
| `TARGET_LONGITUDE_SET` | 8 bytes x 5: longitude 5-vector, degrees |
| `SLIT_ROTATION_ANGLE` | 8 bytes: bin-average angle of the long dimension of the slit with the surface tangent line, degrees |
| `ALONG_TRACK_FOOTPRINT_SIZE` | 8 bytes: bin-average footprint length along track (accounting for ground smear), metres |
| `ACROSS_TRACK_FOOTPRINT_SIZE` | 8 bytes: bin-average footprint width across track, metres |
| `INCIDENCE_ANGLE`, `EMISSION_ANGLE`, `PHASE_ANGLE` | 8 bytes each: photometric angles at the footprint centre, degrees |
| `SOLAR_DISTANCE` | 8 bytes: distance from the subsolar point to the footprint centre, km |

### B. Atmosphere DDR columns (`UVVSSCID.FMT` / `UVVSSUMD.FMT`)

| Column | Definition |
|---|---|
| `BORESIGHT_UNIT_VECTOR_CENTER_TG` | 8 bytes x 3: centre look-direction unit vector in planet body-fixed coordinates |
| `TARGET_LATITUDE`, `TARGET_LONGITUDE` | 8 bytes each: latitude/longitude below the minimum ray tangent point, degrees |
| `TARGET_ALTITUDE` | 8 bytes x 3: tangent-point altitude `(centre, min, max)` of the slit projection, km |
| `TARGET_LOCAL_TIME` | 4 bytes: local solar time at the tangent point, decimal hours (0 = midnight, 6 = dawn, 12 = noon) |
| `SUBSPACECRAFT_LATITUDE`, `SUBSPACECRAFT_LONGITUDE`, `SPACECRAFT_ALTITUDE`, `SPACECRAFT_LOCAL_TIME` | spacecraft position and nadir parameters |
| `PLANET_SUN_VECTOR_TG`, `PLANET_SC_VECTOR_TG` | 8 bytes x 3 each: target-centred body-fixed vectors, km |

### C. Corner convention, UVVS against VIRS (`uvvs_cdr_ddr_sis` sec. 6.3.1.2)

* **UVVS**: `c1..c4` are the **spatial physical corners of the rectangular slit** in
  spacecraft axes — `c1 = +Y +X`, `c2 = -Y +X`, `c3 = -Y -X`, `c4 = +Y -X`.
* **VIRS**: `c1` and `c2` are the **along-track temporal endpoints of the integration
  smear** (`c1` = `t_start + T` uprange/lead, `c2` = `t_start` downrange/trail).
* Same five columns, different meaning: this is why UVVS gets its own constructor rather
  than a mode of `sis_footprint` (ADR-014).
* Fill values / reference surface: undefined or invalid geometry uses
  `MISSING_CONSTANT = -1.E32`; surface intersections are evaluated against the Mercury
  Digital Elevation Model (DEM) / reference ellipsoid.

## 4. Observation modes

Classification (`uvvs_cdr_ddr_sis` sec. 5.1.2 and 5.2)

| Mode | What it is |
|---|---|
| `UVVSDaysideScan` | dayside radial limb altitude profiles |
| `UVVSPolarScan` | back-and-forth altitude sweeps across the poles |
| `UVVSExoScan` | nightside/dayside tail sweeps perpendicular to the Sun-Mercury line |
| `UVVSExoStare`, `UVVSExoNadir` | exosphere staring / nadir-pointing |
| `UVVSSurfaceTarget`, `UVVSGridPoint` | targeted surface observations, pointing directly at the surface for reflectance |
| `UVVS360Roll`, `UVVSStarCal` | roll calibration, stellar calibration |
| `UVVSPAARideAlong`, `UVVSFIPS...` | ride-along modes |

Modes suitable for surface modelling

* Only `UVVSSurfaceTarget` and `UVVSGridPoint` (Macros 48 and 49 for MUV, Macro 63 for FUV)
  are filtered and processed into the **surface DDRs** `UVVSDMUVSCI` and `UVVSDFUVSCI`.

Record ordering and rastering

* Records are stored in strict time-sequential order per grating step. The `ZIGZAG` column
  flags whether grating stepping was unidirectional (0, sawtooth) or bidirectional
  (1, triangle).

Product hierarchy

| Level | Products | Content |
|---|---|---|
| EDR | `UVVSFUV`, `UVVSMUV`, `UVVSVIS` | raw PMT pulse counts per step |
| CDR | `UVVSCFUVSCI`, `UVVSCMUVSCI`, `UVVSCVISSCI` | dead-time corrected count rates (counts/s), dark-subtracted rates, spectral radiance per step |
| DDR | surface `UVVSDMUVSCI`, `UVVSDFUVSCI`; atmosphere | surface reflectance binned into 2 nm intervals (`I/F`) or time-ordered exospheric column emissions (kR) |

## 5. Units and calibration

Delivered data units

* **CDR** (`UVVSSCIC.FMT`): `RAW_STEP_DATA` uncalibrated integer counts;
  `DEAD_CORRECTED_COUNT_RATE` and `FULLY_CORRECTED_COUNT_RATE` in counts/second;
  `STEP_RADIANCE_KR` in kR/nm; `STEP_RADIANCE_W` in W m^-2 sr^-1 um^-1.
* **Surface DDR** (`UVVSSCID_SUR.FMT`): `IOF_BIN_DATA` in `I/F` (unitless radiance factor at
  the sensor); `PHOTOM_IOF_BIN_DATA` photometrically normalised `I/F` (to i = 45 deg,
  e = 45 deg, alpha = 90 deg).
* **Atmosphere DDR** (`UVVSSCID.FMT`): `RADIANCE_KR` in kR/nm; `TOTAL_RADIANCE_KR`
  integrated line radiance in kR.

Data Quality Index flags (`uvvs_cdr_ddr_sis` sec. 6.3.1.2)

* A 21-character string, layout `A-BCDEF-GHIJ-KLM-NOPQ`.
* **Geometry-relevant**: digit **B** (1 = centre on planet, 0 = off); digits **C-F**
  (1 = corners c1..c4 on planet); digit **O** (1 = bad data, from solar energetic particle
  events or grating fiducial misregistration shifting the step-to-wavelength mapping).
* **Radiometric / engineering**: digit **A** (SBOS trip flag); `PMT_TEMPERATURE` (deg C).

**Repository note.** `uvvs._dqi_geometry_ok()` gates the comparison on B and C-F all being
`1`; `read_uvvs_surface()` exposes it as `dqi_geometry_ok`.

## 6. SIS formulas and pointing assumptions

CDR step epoch (`uvvs_cdr_ddr_sis` sec. 6.3.1.2)

```
MIDSTEP_TIME = (N - 1) * (INT_TIME + STEP_TIME)/3000
             + SC_TIME + PACKET_SUBSECONDS * 5/1000
             + (INT_TIME/3000)/2
```

Surface bin midpoint (sec. 6.3.2.2)

```
MIDBIN_TIME = (1/M) * sum over k of MIDSTEP_TIME_k,   M = 5 grating steps per bin
```

Pointing assumptions

* **No nadir-only assumption**: full 3D SPICE ephemeris (SPK) and attitude (CK) are
  evaluated for every individual grating step / spectral scan.
* Surface intersection uses the Mercury Digital Elevation Model (DEM). The exosphere tangent
  point is the minimum ray vector where the boresight look direction forms a 90 deg angle
  with the planet-centred radial vector.

## What the data settled, not the documents

Recorded here because the documents are silent or misleading on both points, and the model
would be wrong without them (ADR-014, verified 2026-12-09 on the bundled 46-row MUV granule
`umd_orb_49_11224_214921`).

* **Corner order.** The SIS lists `c1=+Y+X, c2=-Y+X, c3=-Y-X, c4=+Y-X`, which cycles with
  the **X (dispersion / IK reference) sign flipping first**. `getfov` returns a rectangle's
  corner rays in an order whose implied cycling (Y first) maps the delivered `c2` and `c4`
  onto each other. The best-assignment test on the delivered corners picks X-first on 10/10
  bins. `uvvs._corner_vectors()` implements X-first.
* **No smear in the corners.** The delivered polygon's sides (2914 x 6010 m) equal the
  modelled instantaneous rectangle (2921 x 5963 m) at the bin midpoint, and
  `ALONG`/`ACROSS_TRACK_FOOTPRINT_SIZE` (2920 x 5967 m) are the dimensions of that same
  polygon. The SIS statement about the footprint smearing across the ground describes the
  semantics of the size columns across an observation, not the per-bin corner geometry.

## Ambiguities and gaps

* **Exact SPICE frame names.** The SIS gives boresight direction cosines relative to the
  reference cube but does not state the frame identifiers (`MSGR_MASCS_UVVS_SURF` vs
  `MSGR_MASCS_UVVS_ATMO`); both were verified directly against `msgr_mascs_v100.ti`.
* **Sub-step high-slew smear.** The documentation does not specify whether
  `ALONG_TRACK_FOOTPRINT_SIZE` during rapid maneuvers assumes linear velocity over the step
  duration or integrates the full non-linear SPICE trajectory.
* **Contingency latency (`PHASE_OFFSET`).** The exact hardware motor-controller latency
  compensation model for a non-zero `PHASE_OFFSET` is mentioned as a contingency capability
  without detailed timing offsets.

## Minimal facts to port the VIRS pipeline to UVVS

Required per-record fields (CDR header/data):

```
SC_TIME            4-byte MSB uint
PACKET_SUBSECONDS  2-byte MSB uint, units of 5 ms
INT_TIME, STEP_TIME  2-byte MSB uint, units of 1/3000 s
STEP_NUMBER        N, 1-based index
SLIT_POS           0 = surface 0.05 x 0.04 deg, 1 = atmosphere 1.0 x 0.04 deg
MET_PARTITION      spacecraft clock partition integer
```

Constants:

```
grating drive interrupt frequency  3000 Hz
subsecond scaling                  0.005 s per unit
```

Epoch and projection:

```
t_mid = MIDSTEP_TIME (or MIDBIN_TIME for a surface bin), per the formulas above
et    = scs2e with the SCLK string "<MET_PARTITION>/<t_mid>"

read the surface or atmosphere boresight from the IK (0.380 deg from VIRS) and project the
rectangular slit (0.05 x 0.04 deg, or 1.0 x 0.04 deg) onto the Mercury DEM / ellipsoid with
sincpt at t_mid — the instantaneous rectangle, no time sweep
```
