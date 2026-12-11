# VIRS — FOV model, facts extracted from the mission documentation

> **What this file is.** The working extraction behind the VIRS geometry model: the
> time tags, the field of view, the footprint construction and the product conventions,
> taken from the MASCS document set published with PDS volume `messmas_2101`. It is the
> raw material of the published page
> [`virs.qmd`](../../virs.qmd) — that page is the curated version, this one keeps the
> provenance, including the prompt the extraction was run with and the gaps the documents
> do not answer.
>
> **Source documents** (all in
> [`messmas_2101/document/`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/);
> each has a `.txt` sibling for grepping):
>
> | File | Cited as |
> |---|---|
> | [`virs_cdr_ddr_dap_sis.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/virs_cdr_ddr_dap_sis.pdf) | `virs_cdr_ddr_dap_sis` — VIRS CDR/DDR/DAP SIS |
> | [`mascs_cal_rpt.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/mascs_cal_rpt.pdf) | `mascs_cal_rpt` — MASCS instrument calibration report |
> | [`virs_tutorial.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/virs_tutorial.pdf) | `virs_tutorial` |
> | [`virs_cdr2ddr.txt`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/virs_cdr2ddr.txt) | `virs_cdr2ddr` — the reduction that produces the geometry |
> | [`virs_calibration_changes_pds9.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/virs_calibration_changes_pds9.pdf) | `virs_calibration_changes_pds9` |
> | [`virs_calibration_changes_pds11.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/virs_calibration_changes_pds11.pdf) | `virs_calibration_changes_pds11` |
> | [`uvvs_virs_combined_ddr_spec.pdf`](https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/uvvs_virs_combined_ddr_spec.pdf) | `uvvs_virs_combined_ddr_spec` |
>
> The earlier volume (`messmas_2001`) carried the same SIS under the name
> `VIRS_CDRSIS.PDF`; older notes in this repository cite that name for the same sections.
>
> **Verified against the data** where the repository has a check: the corner order, the
> 0.05 s `INT_TIME` unit, the footprint construction and the size columns are all
> reproduced on the bundled granule in
> [`notebooks/SPICE_MASCS_VIRS.py`](../../notebooks/SPICE_MASCS_VIRS.py). The twin
> extraction for the other detector is
> [`UVVS_CDRSIS-FOV_model_instructions.md`](UVVS_CDRSIS-FOV_model_instructions.md), and
> the reproduction history is [`UPDATE-FOV-REPRODUCTION.md`](UPDATE-FOV-REPRODUCTION.md).

---

## The prompt this extraction was run with

Kept verbatim because it is the provenance of everything below, and because the shape of
the question is what made the answers usable.

> Role: extract MASCS VIRS facts from these documents (EDR/CDR/DDR/DAP SIS, instrument
> papers, PDS labels for messmas_2101 / messmas_2001). Cite *document, section* for every
> claim; quote verbatim where wording matters.
>
> Context — our tool already models VIRS geometry: spectrum epoch from `SPECTRUM_MET` +
> `SPECTRUM_SUBSECONDS` via SPICE `scs2e`, SCLK partition from the label's
> `SPACECRAFT_CLOCK_START_COUNT` (partition 1 before 2011-04, 2 after; wrong partition
> silently gives 2004 epochs). `MSGR_MASCS_VIRS` is FIXED to the bus; boresight from the
> IK FOV; delivered footprint = FOV swept over the integration (centre at `t0+T/2`, long
> axis = boresight displacement + iFOV width); surface intercept via `sincpt` on the
> `IAU_MERCURY` ellipsoid or DSK.
>
> Extract, one section per topic: **1. time tags** (meaning of the MET tags, mid- vs
> start-of-integration, units and conversion, integration/dwell column); **2. FOV and
> scanning** (slit dimensions and iFOV, scan motion and whether per-record mirror position
> is stored, whether the per-spectrum footprint differs from a static slit projection,
> which IK frames/FOVs are used); **3. DDR geometry fields** (every geometry column, its
> definition — boresight? slit centre? endpoints? — reference surface, fill values);
> **4. observation modes** (which suit surface modelling, record ordering, EDR vs DDR/CDR);
> **5. units/calibration** (delivered values, geometry-relevant vs radiometric-only);
> **6. SIS formulas** (quote any footprint/geometry formula, figure or algorithm; note
> stated pointing assumptions).
>
> End with (a) "Ambiguities and gaps" — what the documents do NOT answer; (b) "Minimal
> facts to port the pipeline" — the exact per-record fields and constants an implementation
> must read.

---

## 1. Time tags

`SC_TIME` and `PACKET_SUBSECONDS` (`virs_cdr_ddr_dap_sis` sec. 6.3.1.1)

* `SC_TIME` (4 bytes, unsigned integer) is the Mission Elapsed Time (MET) in integer
  seconds assigned to the first spectral observation in a science telemetry packet.
* `PACKET_SUBSECONDS` (2 bytes, unsigned integer) is the subsecond start time of packet
  initiation in **5-millisecond increments** (a stored value of 10 = 50 ms).
* Spacecraft time of the first integration in a packet is
  `SC_TIME + PACKET_SUBSECONDS * 0.005 s`.

`MET_PARTITION` (`virs_cdr_ddr_dap_sis` sec. 5.4.2 and 6.3.1.1)

* The spacecraft clock partition identifier used with MET to perform the time conversion
  via SPICE kernels. Introduced following the spacecraft clock reset on **2013-01-08**
  (which reset MET to 1000). Partition is `1` before the reset, `2` after.
* Expressed in PDS labels as `<met_partition>/<met_seconds>.<met_milliseconds>`, e.g.
  `1/163795843.705`.

`SPECTRUM_MET` and `SPECTRUM_SUBSECONDS` — the start-of-integration epoch
(`virs_cdr_ddr_dap_sis` sec. 6.3.1.1)

* The calculated spacecraft start time of the `SPECTRUM_NUMBER`-th spectrum in an
  observation sequence (0-based index 0, 1, 2, ...).
* The SIS formulas, quoted as given:

  ```
  SPECTRUM_MET        = SC_TIME + floor(SPECTRUM_NUMBER * PERIOD * 0.050)
  SPECTRUM_SUBSECONDS = (PACKET_SUBSECONDS + SPECTRUM_NUMBER * PERIOD * 50) mod 1000
  ```

* Start epoch in seconds: `t_start = SPECTRUM_MET + SPECTRUM_SUBSECONDS / 1000.0`.

`INT_TIME`, `PERIOD` and the overhead gap (`virs_cdr_ddr_dap_sis` sec. 6.3.1.1)

* `INT_TIME`: integration duration in **0.05-second (50 ms)** units, so
  `T = INT_TIME * 0.050 s`.
* `PERIOD`: interval between the starts of consecutive integrations, in 0.05 s units.
* Overhead relationship: `PERIOD = INT_TIME + 5` — a mandatory 5-unit (**0.250 s**)
  overhead between consecutive integrations.

`SPECTRUM_UTC_TIME` (`virs_cdr_ddr_dap_sis` sec. 6.3.1.2)

* A `YYDOYTHH:MM:SS.00` formatted UTC string translated from `t_start` using SPICE
  kernels. One-second resolution: it is for humans, MET is the time base.

**Repository note.** `SPECTRUM_SUBSECONDS` is milliseconds while the MESSENGER SCLK
definition counts microseconds in field 2 (`SCLK01_MODULI = (2^28, 1e6)` in
`messenger_2548.tsc`); `spicefuncs.spectrum_et()` builds the tag correctly. The partition
comes from the label (`input.sclk_partition()`), never from a constant.

## 2. FOV and scanning

Aperture and instantaneous FOV (`mascs_cal_rpt` sec. 4.2 and 6.2.2;
`virs_cdr_ddr_dap_sis` Table 1)

* VIRS views the surface through a **circular 0.023 deg diameter aperture**
  (0.40142 mrad) — a 0.1 mm circular fiber pickoff in the Cassegrain telescope focal plane.
* Light is fed from the focal plane to the spectrograph through a fused silica fiber optic
  bundle.

Fixed spectrograph, no scan mirror (`mascs_cal_rpt` sec. 4.2; `virs_tutorial` sec. 4.5.1)

* **VIRS has no spatial scan mirror and no scanning grating.** Spatial coverage is driven
  strictly by spacecraft ground-track (push-broom) motion or spacecraft attitude maneuvers.
* Both VIS and NIR detectors read all spectral channels simultaneously for each integration.

Internal motor shutter (`virs_tutorial` sec. 4.5.1; `virs_cdr_ddr_dap_sis` sec. 5.2.1)

* An Aeroflex stepper motor rotates a shutter arm in front of the fiber input to block
  incoming light for interleaved dark-current measurements; `DARK_FREQ` dictates how often
  darks are taken. It moves no field of view.

Boresight and SPICE frame (`mascs_cal_rpt` sec. 6.1.2 and Table 6.2; verified against
`msgr_mascs_v100.ti`)

* SPICE frame `MSGR_MASCS_VIRS`, NAIF id **-236620**, `FIXED` to the bus
  (PLATFORM_ID -236000). No pivot kernel exists or is needed.
* Boresight relative to the instrument reference cube (spacecraft axes):
  `[X, Y, Z] = [-0.00830, -0.00003, +0.999965]` — +0.478 deg in the XZ plane,
  -0.002 deg in the YZ plane.
* Separation from UVVS: offset from the UVVS surface slit centre by **0.380 deg** along the
  dispersion direction (-X) and 0.029 deg along cross-dispersion.

Dichroic splitter and detector channels (`mascs_cal_rpt` sec. 4.2)

* A dichroic beam splitter sends light from the concave holographic grating to two detectors:
  * **VIS**: 300–1050 nm, Hamamatsu S3901-512 Si photodiode array, 512 pixels,
    0.05 x 2.5 mm photo sites, 2.5 nm/pixel dispersion, 4.7 nm resolution; a high-pass
    filter removes 2nd-order radiation.
  * **NIR**: 850–1450 nm, Hamamatsu G8162-256S InGaAs photodiode array, 256 pixels,
    0.05 x 0.5 mm photo sites, 2.33 nm/pixel dispersion, 4.7 nm resolution.

## 3. CDR / DDR geometry fields

Columns (`virs_cdr_ddr_dap_sis` sec. 6.3.1.3; formats `VIRSVC.FMT`, `VIRSNC.FMT`,
`VIRSVD.FMT`, `VIRSND.FMT`)

| Column | Definition |
|---|---|
| `TARGET_LATITUDE_SET` | 8 bytes x 5: latitudes `(centre, c1 uprange, c2 downrange, c3 port, c4 starboard)`, degrees |
| `TARGET_LONGITUDE_SET` | 8 bytes x 5: longitudes `(centre, c1, c2, c3, c4)`, degrees |
| `ALONG_TRACK_FOOTPRINT_SIZE` | 8 bytes: smear length along the spacecraft ground track over the integration `T`, metres |
| `ACROSS_TRACK_FOOTPRINT_SIZE` | 8 bytes: instantaneous across-track footprint width at the integration midpoint, metres |
| `FOOTPRINT_AZIMUTH` | 8 bytes: smear orientation angle relative to the N-S line, degrees (0 = North, ±180 = South) |
| `INCIDENCE_ANGLE`, `EMISSION_ANGLE`, `PHASE_ANGLE` | 8 bytes each: photometric angles at the footprint centre, evaluated at the observation midpoint |
| `SLANT_RANGE_TO_CENTER` | 8 bytes: spacecraft-to-footprint distance, km |
| `SUBSPACECRAFT_LATITUDE`, `SUBSPACECRAFT_LONGITUDE`, `SUBSPACECRAFT_ALTITUDE` | 8 bytes each: the spacecraft nadir state |
| `INSTRUMENT_BORESIGHT_VECTOR_J2` | 8 bytes x 3: J2000 unit look vector |

Corner meanings (`virs_cdr_ddr_dap_sis` sec. 5.4.3)

* `c1` = **uprange / leading edge** of the integration smear, evaluated at
  `t_mid + T/2 = t_start + T`.
* `c2` = **downrange / trailing edge**, evaluated at `t_mid - T/2 = t_start`.
* `c3` = **port edge** (left side of the ground track) at `t_mid`.
* `c4` = **starboard edge** (right side of the ground track) at `t_mid`.

Fill values and reference surface (`virs_cdr_ddr_dap_sis` sec. 5.4.3)

* Undefined geometry fields use `MISSING_CONSTANT = -1.E32`, invalid `INVALID_CONSTANT = 1.E32`.
* Surface intersections are evaluated against the Mercury Digital Elevation Model (DEM) /
  reference ellipsoid.

**Repository note.** Because the LBL stores five points, the footprint *polygon* is the
diamond `c1, c3, c2, c4` — walking the corners without crossing yourself (Fig. 4 of the
SIS). The illuminated region is the union of the circular iFOV over `T`, a stadium that
shares the diamond's centre, extents and bounding box and bulges outside it at the four
shoulders. `fov_corner_order = [1, 3, 2, 4]` in the config defaults encodes exactly this.

## 4. Observation modes

(`virs_cdr_ddr_dap_sis` sec. 5.2.1 and 5.2.2)

* **Surface Target Science**: planet-directed push-broom surface reflectance.
* **Interleaved darks**: shutter-closed dark frames collected automatically every
  `DARK_FREQ` integrations.
* **Space darks and calibration**: deep-space staring darks and the internal
  "grain-of-wheat" flat-field lamp (`VIS_LAMP_ON`, `NIR_LAMP_ON`).

Product hierarchy

| Level | Products | Content |
|---|---|---|
| EDR | `VIRSVIS`, `VIRSNIR`, `VIRSHK` | raw 16-bit counts per detector pixel |
| CDR | `VIRSCVIS`, `VIRSCNIR` | dark-subtracted count rates (`CORRECTED_COUNTS_SPECTRUM_DATA`, counts/s) and calibrated radiance (`CALIBRATED_RADIANCE_SPECTRUM_DATA`, W m^-2 sr^-1 um^-1) |
| DDR | `VIRSDVIS`, `VIRSDNIR` | filtered for surface-targeting only: reflectance `IOF_SPECTRUM_DATA` and photometrically normalised `PHOTOM_IOF_SPECTRUM_DATA` (unitless `I/F`); non-surface, dark and frozen-shutter records excluded (sec. 5.2.2) |
| DAP | `VIRSDAP` | 500 m/pixel 750 nm global mosaic (sec. 5.2.3) |
| Combined DDR | `UVVSVIRSD` | merged UVVS MUV + VIRS reflectance, 210–1450 nm (`uvvs_virs_combined_ddr_spec` sec. 5.2.2) |

## 5. Units and calibration, VIS against NIR

| Feature | VIS (`VIRSVC` / `VIRSVD`) | NIR (`VIRSNC` / `VIRSND`) |
|---|---|---|
| Detector | 512-element Si photodiode array | 256-element InGaAs photodiode array |
| Wavelength range | 300–1050 nm | 850–1450 nm |
| Raw data items | 512 (`RAW_SPECTRUM_DATA`) | 256 (`RAW_SPECTRUM_DATA`) |
| CDR radiance units | W m^-2 sr^-1 um^-1 | W m^-2 sr^-1 um^-1 |
| DDR reflectance units | `I/F` (unitless) | `I/F` (unitless) |
| Gain command | n/a (`NIR_GAIN = 999`) | low (0) or high (1) (`NIR_GAIN`) |
| Thermal noise / dark | low dark noise | high thermal dark current above ~40 degC |

Calibration artefacts and release updates

* **NIR saturation** (PDS release 9, 2011-07-09): uncooled NIR InGaAs pixels saturate at
  high orbital temperatures (> 40 degC); saturated pixels are set to `NaN` / `1.E32`
  (`virs_cdr_ddr_dap_sis` sec. 5.2.1).
* **Dark fitting algorithm** (PDS 9): dark current modelled as a temperature-dependent
  polynomial via SVDFIT (`virs_calibration_changes_pds9`); `DATA_QUALITY_INDEX` digit N
  flags records with too few unsaturated dark frames.
* **VIS wavelength shift** (PDS 11): in September 2011 the VIS channel suffered a permanent
  ~1.1 nm shift, monitored via the H-alpha solar line at 656.3 nm; the pipeline uses two
  wavelength vectors, before and after 2011-09-01 (`virs_calibration_changes_pds11`).
* **Binning**: for data before 2009-03-16 binned pixels were co-added; on and after that
  date they were averaged (`virs_cdr_ddr_dap_sis` sec. 6.3.1.1).

## 6. SIS formulas and pointing assumptions

Spectrum start MET (`virs_cdr_ddr_dap_sis` sec. 6.3.1.1)

```
SPECTRUM_MET        = SC_TIME + floor(SPECTRUM_NUMBER * PERIOD * 0.050)
SPECTRUM_SUBSECONDS = (PACKET_SUBSECONDS + SPECTRUM_NUMBER * PERIOD * 50) mod 1000
PERIOD              = INT_TIME + 5
```

Geometry epoch convention (`virs_cdr_ddr_dap_sis` sec. 5.4.3 and Fig. 4)

```
t_mid   = t_start + 0.5 * INT_TIME * 0.050 s   -> centre, across-track width, the angles
t_lead  = t_start + INT_TIME * 0.050 s         -> c1 (uprange)
t_trail = t_start                              -> c2 (downrange)
c3, c4                                         -> +/- width/2 across the sweep, at t_mid
```

which is what `spicefuncs.sis_footprint()` implements:

```
centre = boresight(t_start + T/2)
c1     = centre + (|sweep| + width)/2 along the sweep
c2     = centre - (|sweep| + width)/2 along the sweep
c3/c4  = centre +/- width/2 across the sweep
```

Pointing assumptions

* Evaluated against the full 3D SPICE ephemeris (SPK) and spacecraft attitude (CK).
* Intersections use the Mercury DEM (`virs_cdr_ddr_dap_sis` sec. 5.4.3).

## Ambiguities and gaps

* **Jitter in the footprint size.** `ACROSS_TRACK_FOOTPRINT_SIZE` is documented as
  "accounting for jitter across the surface", but no exact analytical jitter formula or
  threshold is specified in the SIS. The model reproduces the column from the instantaneous
  iFOV width alone to metres on the granules tested, so jitter is not needed to explain it
  there.
* **Off-axis baffle stray light.** Lab calibration notes stray light below 350 nm in VIS,
  but the per-spectrum stray-light subtraction is encapsulated in pipeline code rather than
  closed-form SIS equations.
* **Frozen shutter recovery.** For orbits where the Aeroflex shutter motor failed, dark
  subtraction was unviable; those records exist in the CDRs with error flags and are omitted
  from the DDRs without explicit numerical recovery instructions.

## Minimal facts to port the VIRS pipeline

Per-record header fields to read:

```
SC_TIME            4-byte MSB uint   integer MET seconds
PACKET_SUBSECONDS  2-byte MSB uint   5 ms units
INT_TIME           2-byte MSB uint   0.05 s units
PERIOD             2-byte MSB uint   = INT_TIME + 5
SPECTRUM_NUMBER    2-byte MSB uint   0-based index
MET_PARTITION      clock partition: 1 before 2013-01-08, 2 after
```

Constants:

```
iFOV diameter      0.023 deg (0.40142 mrad)
boresight          [-0.00830, -0.00003, +0.999965] in spacecraft axes
subsecond unit     0.005 s per unit
integration unit   0.050 s per unit
integration overhead  0.250 s (5 x 0.050 s)
```

Epoch computation and projection:

```
t_start = SPECTRUM_MET + SPECTRUM_SUBSECONDS / 1000.0
T       = INT_TIME * 0.050
t_mid   = t_start + 0.5 * T
t_lead  = t_start + T          (c1)
t_trail = t_start              (c2)

project the 0.023 deg circular FOV in SPICE frame MSGR_MASCS_VIRS onto the Mercury
DEM / ellipsoid with sincpt: t_mid for the centre and the across-track width,
t_lead for c1, t_trail for c2
```
