Same as UVVS_CDRSIS-FOV_model_instructions.md, but for VIRS.

## Response:
Here is the complete extraction of facts regarding **MASCS VIRS (Visible and Infrared Spectrograph)** for both the **VIS** (Visible) and **NIR** (Near-Infrared) channels, compiled from the MESSENGER VIRS EDR/CDR/DDR/DAP SIS documents, calibration reports, tutorials, and PDS release updates $$virs_cdr_ddr_dap_sis.pdf, VIRS_CDRSIS.PDF, mascs_cal_rpt.pdf, virs_tutorial.pdf$$.

* * *

**1\. TIME TAGS**

*   **SC\_TIME** **&** **PACKET\_SUBSECONDS** **$$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.1$$:**
    *   `SC_TIME` (4 bytes, unsigned integer) is the Mission Elapsed Time (MET) in integer seconds assigned to the first spectral observation in a science telemetry packet.*   `PACKET_SUBSECONDS` (2 bytes, unsigned integer) is the subsecond start time of packet initiation in **5-millisecond increments** (e.g., a stored value of $10 = 50\text{ ms}$).*   Spacecraft time of the first integration in a packet is $\text{SC_TIME} + \text{PACKET_SUBSECONDS} \times 0.005\text{ s}$.*   **MET\_PARTITION** **$$virs_cdr_ddr_dap_sis.pdf, Sec 5.4.2 & 6.3.1.1$$:**
    *   Spacecraft clock partition identifier used with MET to perform time conversion via SPICE kernels. Introduced following the spacecraft clock reset on **2013-01-08** (resetting MET to 1000). Partition is `1` before reset, `2` after.*   **SPECTRUM\_MET** **&** **SPECTRUM\_SUBSECONDS** **(Start of Integration Epoch) $$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.1$$:**
    *   Calculated spacecraft start time for the `SPECTRUM_NUMBER`\-th spectrum in an observation sequence (0-based index $0, 1, 2, \dots$).*   **Exact SIS Formulas:** $\text{SPECTRUM_MET} = \text{SC_TIME} + \lfloor \text{SPECTRUM_NUMBER} \times \text{PERIOD} \times 0.050 \rfloor$ $\text{SPECTRUM_SUBSECONDS} = (\text{PACKET_SUBSECONDS} + \text{SPECTRUM_NUMBER} \times \text{PERIOD} \times 50) \pmod{1000}$*   Start epoch in seconds: $t_{\text{start}} = \text{SPECTRUM_MET} + \frac{\text{SPECTRUM_SUBSECONDS}}{1000.0}$.*   **INT\_TIME****,** **PERIOD****, and Overhead Gap $$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.1$$:**
    *   `INT_TIME`: Integration duration in **0.05-second (50 ms)** units ($\text{Duration } T = \text{INT_TIME} \times 0.050\text{ s}$).*   `PERIOD`: Interval between start of consecutive integrations in 0.05-second units.*   **Overhead Relationship:** $\text{PERIOD (in 0.05 s units)} = \text{INT_TIME} + 5$ There is a mandatory **5-unit overhead (**$0.250\text{ s}$**)** between consecutive integrations.*   **SPECTRUM\_UTC\_TIME** **$$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.2$$:**
    *   `YYDOYTHH:MM:SS.00` formatted UTC string translated from $t_{\text{start}}$ using SPICE kernels.

* * *

**2\. FOV AND SCANNING**

*   **Aperture & Instantaneous FOV (iFOV) $$mascs_cal_rpt.pdf, Sec 4.2 & 6.2.2; virs_cdr_ddr_dap_sis.pdf, Table 1$$:**
    *   VIRS views the surface through a **circular** $0.023^\circ$ **diameter aperture** ($0.40142\text{ mrad}$, $0.1\text{ mm}$ circular fiber pickoff in the Cassegrain telescope focal plane).*   Light is fed from the focal plane to the spectrograph through a fused silica fiber optic bundle $$mascs_cal_rpt.pdf, Sec 4.2$$.*   **Fixed Spectrograph (No Scan Mirror) $$mascs_cal_rpt.pdf, Sec 4.2; virs_tutorial.pdf, Sec 4.5.1$$:**
    *   **VIRS has NO spatial scan mirror or scanning grating.** Spatial coverage is driven strictly by **spacecraft ground-track push-broom motion or S/C attitude maneuvers**.*   Both VIS and NIR detectors read all spectral channels simultaneously for each integration $$mascs_cal_rpt.pdf, Sec 4.2$$.*   **Internal Motor Shutter Mechanism $$virs_tutorial.pdf, Sec 4.5.1$$:**
    *   An Aeroflex stepper motor rotates a shutter arm in front of the fiber input to block incoming light for interleaved dark current measurements (`DARK_FREQ` column dictates how often darks are taken) $$virs_cdr_ddr_dap_sis.pdf, Sec 5.2.1$$.*   **Boresight Vector & SPICE Frame IDs $$mascs_cal_rpt.pdf, Sec 6.1.2 & Table 6.2$$:**
    *   **SPICE Frame ID:** `MSGR_MASCS_VIRS` (in `msgr_mascs_v100.ti`).*   **Boresight Vector relative to Instrument Reference Cube (Spacecraft Axes):** $[X, Y, Z] = [-0.00830, -0.00003, +0.999965]$ ($+0.478^\circ$ in XZ plane, $-0.002^\circ$ in YZ plane).*   **Separation from UVVS:** Offset from the UVVS surface slit center by $0.380^\circ$ along the dispersion direction ($-X$ axis) and $0.029^\circ$ along cross-dispersion $$mascs_cal_rpt.pdf, Sec 6.2.2$$.*   **Dichroic Beam Splitter & Detector Channels $$mascs_cal_rpt.pdf, Sec 4.2$$:**
    *   A dichroic beam splitter splits light from the concave holographic grating onto two detectors:
        *   **VIS Channel:** $300\text{--}1050\text{ nm}$, Hamamatsu S3901-512 Si photodiode array (512 pixels, $0.05\text{ mm} \times 2.5\text{ mm}$ photo sites, $2.5\text{ nm/pixel}$ dispersion, $4.7\text{ nm}$ resolution). A high-pass filter removes 2nd-order radiation $$mascs_cal_rpt.pdf, Sec 4.2$$.*   **NIR Channel:** $850\text{--}1450\text{ nm}$, Hamamatsu G8162-256S InGaAs photodiode array (256 pixels, $0.05\text{ mm} \times 0.5\text{ mm}$ photo sites, $2.33\text{ nm/pixel}$ dispersion, $4.7\text{ nm}$ resolution) $$mascs_cal_rpt.pdf, Sec 4.2$$.

* * *

**3\. DDR/CDR GEOMETRY FIELDS**

**A. VIRS CDR / DDR Geometry Columns (****VIRSVC.FMT** **/** **VIRSNC.FMT** **/** **VIRSVD.FMT** **/** **VIRSND.FMT****) $$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.3$$:**

*   `TARGET_LATITUDE_SET` (8 bytes $\times$ 5 items): Latitudes `(center, c1 uprange, c2 downrange, c3 port, c4 starboard)` in degrees.*   `TARGET_LONGITUDE_SET` (8 bytes $\times$ 5 items): Longitudes `(center, c1, c2, c3, c4)` in degrees.*   `ALONG_TRACK_FOOTPRINT_SIZE` (8 bytes): Smear length along spacecraft ground track over integration duration $T$ in meters.*   `ACROSS_TRACK_FOOTPRINT_SIZE` (8 bytes): Instantaneous across-track footprint width at integration midpoint in meters.*   `FOOTPRINT_AZIMUTH` (8 bytes): Smear orientation angle relative to N-S line in degrees ($0^\circ = \text{North}$, $\pm 180^\circ = \text{South}$).*   `INCIDENCE_ANGLE`, `EMISSION_ANGLE`, `PHASE_ANGLE` (8 bytes each): Photometric angles at footprint center evaluated at observation midpoint.*   `SLANT_RANGE_TO_CENTER` (8 bytes): Spacecraft-to-footprint distance in km.*   `SUBSPACECRAFT_LATITUDE`, `SUBSPACECRAFT_LONGITUDE`, `SUBSPACECRAFT_ALTITUDE` (8 bytes each): Spacecraft nadir state.*   `INSTRUMENT_BORESIGHT_VECTOR_J2` (8 bytes $\times$ 3 items): J2000 unit look vector.

**B. Geometry Conventions & Reference Surface $$virs_cdr_ddr_dap_sis.pdf, Sec 5.4.3$$:**

*   **Corner Meanings (****c1, c2, c3, c4****):**
    *   `c1` = **Uprange / Leading edge** of integration smear evaluated at $t_{\text{mid}} + \frac{1}{2} T = t_{\text{start}} + T$.*   `c2` = **Downrange / Trailing edge** of integration smear evaluated at $t_{\text{mid}} - \frac{1}{2} T = t_{\text{start}}$.*   `c3` = **Port edge** (left side of ground track) at $t_{\text{mid}}$.*   `c4` = **Starboard edge** (right side of ground track) at $t_{\text{mid}}$.*   **Fill Values & Reference Surface:**
    *   Undefined geometry fields use `MISSING_CONSTANT = -1.E32`, `INVALID_CONSTANT = 1.E32`.*   Surface intersections are evaluated against the Mercury Digital Elevation Model (DEM) / reference ellipsoid $$virs_cdr_ddr_dap_sis.pdf, Sec 5.4.3$$.

* * *

**4\. OBSERVATION MODES**

*   **Observation Types $$virs_cdr_ddr_dap_sis.pdf, Sec 5.2.1 & 5.2.2$$:**
    *   **Surface Target Science:** Planet-directed push-broom surface reflectance.*   **Interleaved Dark Observations:** Shutter-closed dark frames collected automatically every `DARK_FREQ` integrations.*   **Space Darks & Calibration:** Deep-space staring darks and internal "grain-of-wheat" flat-field lamp calibrations (`VIS_LAMP_ON`, `NIR_LAMP_ON`).*   **Product Hierarchy:**
    *   **EDR:** Raw 16-bit counts per detector pixel (`VIRSVIS`, `VIRSNIR`, `VIRSHK`).*   **CDR:** Dark-subtracted count rates (`CORRECTED_COUNTS_SPECTRUM_DATA` in counts/s) and calibrated radiance (`CALIBRATED_RADIANCE_SPECTRUM_DATA` in $\text{W} / (\text{m}^2 \cdot \text{sr} \cdot \mu\text{m})$) (`VIRSCVIS`, `VIRSCNIR`).*   **DDR:** Filtered for surface-targeting only. Reflectance $I/F$ (`IOF_SPECTRUM_DATA`) and photometrically normalized $I/F$ (`PHOTOM_IOF_SPECTRUM_DATA`) (`VIRSDVIS`, `VIRSDNIR`). Non-surface, darks, and frozen-shutter records are excluded $$virs_cdr_ddr_dap_sis.pdf, Sec 5.2.2$$.*   **DAP:** 500 m/pixel $750\text{ nm}$ global mosaic map (`VIRSDAP`) $$virs_cdr_ddr_dap_sis.pdf, Sec 5.2.3$$.*   **Combined DDR:** Merged UVVS MUV + VIRS reflectance ($210\text{--}1450\text{ nm}$) (`UVVSVIRSD`) $$uvvs_virs_combined_ddr_spec.pdf, Sec 5.2.2$$.

* * *

**5\. UNITS AND CALIBRATION (VIS vs. NIR CHANNELS)**

*   **VIS vs. NIR Channel Comparison:**

| Feature | VIS Channel (`VIRSVC` / `VIRSVD`) | NIR Channel (`VIRSNC` / `VIRSND`) |
| --- | --- | --- |
| **Detector** | 512-element Si photodiode array | 256-element InGaAs photodiode array |
| **Wavelength Range** | $300\text{--}1050\text{ nm}$ | $850\text{--}1450\text{ nm}$ |
| **Raw Data Items** | 512 items (`RAW_SPECTRUM_DATA`) | 256 items (`RAW_SPECTRUM_DATA`) |
| **CDR Radiance Units** | $\text{W} / (\text{m}^2 \cdot \text{sr} \cdot \mu\text{m})$ | $\text{W} / (\text{m}^2 \cdot \text{sr} \cdot \mu\text{m})$ |
| **DDR Reflectance Units** | $I/F$ (unitless) | $I/F$ (unitless) |
| **Gain Command** | N/A (`NIR_GAIN = 999`) | Low (0) or High (1) (`NIR_GAIN`) |
| **Thermal Noise / Dark** | Low dark noise | High thermal dark current at $>40^\circ\text{C}$ |

*   **Calibration Artifacts & Release Updates:**
    *   **NIR Saturation (PDS 7/9/11):** Uncooled NIR InGaAs pixels saturate at high orbital temperatures ($>40^\circ\text{C}$). Saturated pixels are set to `NaN` / `1.E32` $$virs_cdr_ddr_dap_sis.pdf, Sec 5.2.1$$.*   **Dark Fitting Algorithm (PDS 9):** Dark current modeled as a temperature-dependent polynomial via SVDFIT $$virs_calibration_changes_pds9.pdf$$. `DATA_QUALITY_INDEX` Digit N flags minimal unsaturated dark frames.*   **VIS Wavelength Shift (PDS 11):** In Sept 2011, VIS channel experienced a permanent $\sim 1.1\text{ nm}$ shift (monitored via H-alpha solar line at $656.3\text{ nm}$). Pipeline uses two separate wavelength vectors (pre- vs. post-Sept 1, 2011) $$virs_calibration_changes_pds11.pdf$$.*   **Binning Correction:** For data prior to March 16, 2009, binned pixels were co-added; on/after March 16, 2009, binned pixels were averaged $$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.1$$.

* * *

**6\. SIS FORMULAS AND POINTING ASSUMPTIONS**

*   **Spectrum Start MET Formula $$virs_cdr_ddr_dap_sis.pdf, Sec 6.3.1.1$$:** $\text{SPECTRUM_MET} = \text{SC_TIME} + \lfloor \text{SPECTRUM_NUMBER} \times \text{PERIOD} \times 0.050 \rfloor$ $\text{SPECTRUM_SUBSECONDS} = (\text{PACKET_SUBSECONDS} + \text{SPECTRUM_NUMBER} \times \text{PERIOD} \times 50) \pmod{1000}$ $\text{PERIOD} = \text{INT_TIME} + 5$*   **Geometry Epoch Convention $$virs_cdr_ddr_dap_sis.pdf, Sec 5.4.3 & Fig. 4$$:**
    *   **Midpoint (**$t_{\text{mid}}$**):** Center point, across-track footprint width, and photometric angles are evaluated at: $t_{\text{mid}} = t_{\text{start}} + \frac{1}{2} \times \text{INT_TIME} \times 0.050\text{ s}$*   **Lead / Uprange Corner (**$c1$**):** Evaluated at $t_{\text{lead}} = t_{\text{start}} + \text{INT_TIME} \times 0.050\text{ s}$ ($t_{\text{mid}} + \frac{1}{2} T$).*   **Trail / Downrange Corner (**$c2$**):** Evaluated at $t_{\text{trail}} = t_{\text{start}}$ ($t_{\text{mid}} - \frac{1}{2} T$).*   **Pointing Assumptions:**
    *   Evaluated against full 3D SPICE ephemeris (SPK) and spacecraft attitude (CK). Intersections use the Mercury Digital Elevation Model (DEM) $$virs_cdr_ddr_dap_sis.pdf, Sec 5.4.3$$.

* * *

**AMBIGUITIES AND GAPS**

*   **Jitter Modeling in Footprint Size:** `ACROSS_TRACK_FOOTPRINT_SIZE` states "accounting for jitter across surface", but no exact analytical jitter formula or threshold is specified in the SIS.*   **Off-Axis Baffle Stray Light Formula:** Lab calibration notes stray light below $350\text{ nm}$ in VIS, but per-spectrum stray light subtraction algorithms are encapsulated in pipeline code rather than closed-form SIS equations.*   **Frozen Shutter Recovery:** For orbits where the Aeroflex shutter motor failed, dark subtractions were unviable; these records exist in CDRs with error flags but are omitted from DDRs without explicit numerical recovery instructions.

* * *

**MINIMAL FACTS TO PORT THE VIRS PIPELINE**

*   **Per-Record Header Fields to Read:**
    *   `SC_TIME` (4-byte MSB unsigned int, MET integer seconds)*   `PACKET_SUBSECONDS` (2-byte MSB unsigned int, 5 ms units)*   `INT_TIME` (2-byte MSB unsigned int, 0.05 s units)*   `PERIOD` (2-byte MSB unsigned int, `PERIOD = INT_TIME + 5`)*   `SPECTRUM_NUMBER` (2-byte MSB unsigned int, 0-based index)*   `MET_PARTITION` (Clock partition: `1` before Jan 8 2013, `2` after)*   **Constants:**
    *   iFOV Boresight Diameter = $0.023^\circ$ ($0.40142\text{ mrad}$).*   Boresight direction cosine relative to reference cube = $[-0.00830, -0.00003, +0.999965]$.*   Subsecond unit = $0.005\text{ s}$ **per unit**.*   Integration unit = $0.050\text{ s}$ **per unit**.*   Integration overhead = $0.250\text{ s}$ **(**$5 \times 0.050\text{ s}$**)**.*   **Epoch Computation:**
    *   $t_{\text{start}} = \text{SPECTRUM_MET} + \frac{\text{SPECTRUM_SUBSECONDS}}{1000.0}$*   $T = \text{INT_TIME} \times 0.050\text{ s}$*   $t_{\text{mid}} = t_{\text{start}} + 0.5 \times T$*   $t_{\text{lead}} (c1) = t_{\text{start}} + T$*   $t_{\text{trail}} (c2) = t_{\text{start}}$*   **Boresight Projection:**
    *   Project $0.023^\circ$ circular FOV using SPICE frame `MSGR_MASCS_VIRS` onto the Mercury DEM/ellipsoid via `sincpt` at $t_{\text{mid}}$ for center/across-track, $t_{\text{lead}}$ for $c_1$, and $t_{\text{trail}}$ for $c_2$.



