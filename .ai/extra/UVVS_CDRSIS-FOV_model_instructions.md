Original prompt to RAG to extract information from PDF document for UVVS FOV modelling:



Role: extract MASCS UVVS facts from these documents (EDR/DDR SIS, instrument papers, PDS labels for messmas\_2101/messmas\_2001). Cite $$document, section$$ for every claim; quote verbatim where wording matters.

Context — our tool already models VIRS geometry: spectrum epoch from SPECTRUM\_MET + SPECTRUM\_SUBSECONDS via SPICE scs2e, SCLK partition from the label's SPACECRAFT\_CLOCK\_START\_COUNT (partition 1 before 2011-04, 2 after; wrong partition silently gives 2004 epochs). MSGR\_MASCS\_VIRS is FIXED to the bus; boresight from the IK FOV; delivered footprint = FOV swept over the integration (centre at t0+T/2, long axis = boresight displacement + iFOV width); surface intercept via sincpt on IAU\_MERCURY ellipsoid or DSK.

Extract about UVVS, one section per topic:

1.  TIME TAGS: meaning of MET\_PARTITION, MID\_SPECTRUM\_TIME, UTC\_TIME (mid- vs start-of-integration?); units/format of MID\_SPECTRUM\_TIME and its conversion to spacecraft clock (partition string, subsecond handling); integration/dwell-time column and its meaning.
    
2.  FOV AND SCANNING: slit dimensions and instantaneous FOV; scan-mirror motion (raster/stare/frequency scan) and whether per-record mirror position is stored (column, units, zero point); whether the effective per-spectrum footprint differs from a static slit projection; which IK frames/FOVs UVVS uses in msgr\_mascs\_v100.ti (frame IDs), or whether it shares the VIRS boresight.
    
3.  DDR GEOMETRY FIELDS: list every UVVS DDR geometry column, its definition (boresight? slit centre? slit endpoints?), reference surface, fill values/flags; compare with VIRS's TARGET\_LATITUDE\_SET/TARGET\_LONGITUDE\_SET 5-point vectors.
    
4.  OBSERVATION MODES: modes (atmospheric scans, surface rasters, stellar occultations, cruise calibration) and their product structure; which suit surface observation modelling; record ordering within a raster (scan index column?); EDR vs DDR/CDR for UVVS.
    
5.  UNITS/CALIBRATION: delivered values (counts, radiance, I/F); per-record calibration fields; flag geometry-relevant vs radiometric-only.
    
6.  SIS FORMULAS: quote any UVVS footprint/geometry formula, figure or algorithm (as VIRS\_CDR\_DDR\_DAP\_SIS sec. 5.4.3/6.3 does for VIRS); note stated pointing assumptions (nadir-only?).
    

End with: (a) "Ambiguities and gaps" — what the documents do NOT answer; (b) "Minimal facts to port the VIRS pipeline" — the exact per-record fields and constants a geometry implementation must read.

## Response:

Here is the complete extraction of facts regarding **MASCS UVVS (Ultraviolet and Visible Spectrometer)** compiled from the MESSENGER MASCS EDR/CDR/DDR SIS documents, calibration reports, and technical manuals.

* * *

**1\. TIME TAGS**

*   **SC\_TIME** **&** **PACKET\_SUBSECONDS** **$$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.1$$:**
    *   `SC_TIME` (4 bytes, unsigned integer) is the Mission Elapsed Time (MET) in integer seconds transmitted by the Integrated Electronics Module (IEM), assigned as the start time of the telemetry packet containing the observation $$1$$ $$2$$.*   `PACKET_SUBSECONDS` (2 bytes, unsigned integer) is the subsecond start time of the packet in **5-millisecond increments** (e.g., a stored value of $10 = 50\text{ ms}$) $$2$$ $$3$$.*   Spacecraft time of the first integration in a packet is $\text{SC_TIME} + \text{PACKET_SUBSECONDS} \times 0.005\text{ s}$ $$2$$ $$3$$.*   **MET\_PARTITION** **$$uvvs_cdr_ddr_sis.pdf, Sec 5.4.2 & 6.3.4$$:**
    *   Spacecraft clock partition number used with MET to perform time conversion via SPICE kernels $$4$$ $$more_horiz$$. Introduced following the planned spacecraft clock reset on **2013-01-08** (which reset MET to 1000) $$4$$ $$5$$.*   Expressed in PDS labels in the format `<met_partition>/<met_seconds>.<met_milliseconds>` (e.g., `1/163795843.705` or `2/...`) $$4$$.*   **MIDSTEP\_TIME** **(CDR Step Midpoint Epoch) $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2 & App. B$$:**
    *   Double-precision calculated MET (in seconds) representing the **exact midpoint of integration** for the $N$\-th individual grating step in a scan sequence $$8$$ $$more_horiz$$.*   **Exact SIS Formula:** $\text{MIDSTEP_TIME} = (N-1) \times \frac{\text{INT_TIME} + \text{STEP_TIME}}{3000} + \text{SC_TIME} + \frac{\text{PACKET_SUBSECONDS} \times 5}{1000} + \frac{\text{INT_TIME} / 3000}{2}$ where $N$ is the 1-based step index ($1, 2, \dots$), and $3000\text{ Hz}$ is the nominal grating drive loop control interrupt frequency $$8$$ $$more_horiz$$.*   **MID\_SPECTRUM\_TIME** **&** **MIDBIN\_TIME** **$$uvvs_cdr_ddr_sis.pdf, Sec 6.3.2.2 & 6.3.3$$:**
    *   `MID_SPECTRUM_TIME` (Atmosphere DDRs): MET (in seconds) evaluated at the **middle wavelength (midpoint)** of an individual spectral scan $$12$$ $$more_horiz$$.*   `MIDBIN_TIME` (Surface DDRs): MET (in seconds) calculated as the arithmetic average of `MIDSTEP_TIME` across the 5 grating steps co-added into that wavelength bin ($\text{MIDBIN_TIME} = \text{average}(\text{MIDSTEP_TIME})$) $$16$$ $$17$$.*   **UTC\_TIME** **/** **STEP\_UTC\_TIME** **$$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2 & 6.3.3$$:**
    *   `YYDOYTHH:MM:SS.00` formatted UTC string derived directly from `MIDSTEP_TIME` or `MID_SPECTRUM_TIME` using SPICE kernels $$9$$ $$more_horiz$$.*   **Integration & Timing Control Columns $$uvvs_cdr_ddr_sis.pdf, App. A$$:**
    *   `INT_TIME`: Integration duration in 3000 Hz clock interrupt ticks ($\text{Duration in seconds} = \text{INT_TIME} / 3000$) $$11$$ $$18$$.*   `STEP_TIME`: Step period in 3000 Hz clock interrupt ticks ($\text{Step duration in seconds} = \text{STEP_TIME} / 3000$) $$11$$ $$18$$.*   `PHASE_OFFSET`: Phase offset between grating step movement and PMT integration start in 0.3 ms units (default = 0). Non-zero values command the motor controller to initiate a step before integration completes to compensate for hardware motor latency $$18$$.

* * *

**2\. FOV AND SCANNING**

*   **Slit Dimensions & Instantaneous FOV (iFOV) $$mascs_cal_rpt.pdf, Sec 4.1 & Table 4.1; VIRS_CDRSIS.PDF, Sec 5.1$$:**
    *   **Surface Mode (****SLIT\_POS = 0****):** $0.05^\circ \times 0.04^\circ$ ($0.05^\circ$ spatial/along-slit $\times 0.04^\circ$ dispersion/cross-slit) $$19$$ $$more_horiz$$.*   **Atmosphere Mode (****SLIT\_POS = 1****):** $1.0^\circ \times 0.04^\circ$ ($1.0^\circ$ spatial/along-slit $\times 0.04^\circ$ dispersion/cross-slit) $$19$$ $$more_horiz$$.*   **Slit Mask Mechanism:** A two-position stepper mechanism moves a mask containing a $0.175\text{ mm}$ ($0.05^\circ$) slot over the main $4.3\text{ mm} \times 0.175\text{ mm}$ ($1.0^\circ \times 0.04^\circ$) entrance slit $$21$$ $$24$$.*   **No Scan Mirror / Grating Drive Mechanics $$mascs_cal_rpt.pdf, Sec 4.1 & 6.4.1$$:**
    *   **UVVS does NOT possess a spatial scan mirror.** Spatial motion over the target surface or exosphere is driven strictly by **spacecraft ground-track motion or S/C attitude maneuvers** (e.g., ExoScan tail sweeps, roll maneuvers) $$25$$ $$more_horiz$$.*   Spectral scanning is performed internally by rotating an $1800\text{ lines/mm}$ (or $2400\text{ lines/mm}$) diffraction grating via a precision stepper motor $$28$$ $$more_horiz$$.*   **Grating Position Columns:** Stored per observation as `START_POS` (start step number), `STEP_COUNT` (number of steps in scan), `STEP_NUMBER` ($N = 0 \dots 2400$), and `ZIGZAG` ($0 = \text{sawtooth/flyback}$, $1 = \text{triangle/zigzag}$) $$2$$ $$more_horiz$$.*   **Per-Spectrum Footprint Dynamics $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2 & Fig 5b$$:**
    *   Each grating step captures a near-instantaneous FOV $$34$$. As the spacecraft moves during a multi-step grating scan, the surface footprint smears across the ground $$34$$.*   Smear and orientation are quantified per record by `ALONG_TRACK_FOOTPRINT_SIZE` (meters), `ACROSS_TRACK_FOOTPRINT_SIZE` (meters), `SLIT_ROTATION_ANGLE` (degrees), and `FOOTPRINT_AZIMUTH` (degrees relative to N-S) $$35$$ $$more_horiz$$.*   **SPICE Frame IDs & Boresight Geometry $$mascs_cal_rpt.pdf, Sec 6.1 & Table 6.1–6.2$$:**
    *   UVVS does **NOT share the VIRS boresight**; both view through the same Cassegrain telescope but are fed by separate focal plane pickoffs $$41$$ $$more_horiz$$.*   **Boresight Vectors relative to Instrument Reference Cube (Spacecraft Axes):**
        *   **UVVS Surface Slit Boresight:** Direction cosines $[X, Y, Z] = [-0.00171, -0.00054, +0.999998]$ ($+0.098^\circ$ in XZ plane, $-0.031^\circ$ in YZ plane) $$44$$.*   **UVVS Atmosphere Slit Boresight:** Direction cosines $[X, Y, Z] = [-0.00171, -0.00037, +0.999998]$ ($+0.098^\circ$ in XZ plane, $-0.021^\circ$ in YZ plane) $$44$$.*   **VIRS Circular Boresight:** Direction cosines $[X, Y, Z] = [-0.00830, -0.00003, +0.999965]$ ($+0.478^\circ$ in XZ plane, $-0.002^\circ$ in YZ plane) $$44$$.*   **Physical Separation:** The VIRS boresight is offset from the UVVS surface slit center by $0.380^\circ$ along the dispersion direction ($-X$ axis) and $0.029^\circ$ along the cross-dispersion direction $$42$$ $$more_horiz$$.

* * *

**3\. DDR GEOMETRY FIELDS**

**A. UVVS Surface DDR Geometry Columns (****UVVSSCID\_SUR.FMT** **/** **UVVSSCID\_FUV\_SUR.FMT****)**

*   `TARGET_LATITUDE_SET` (8 bytes $\times$ 5 items): Latitude 5-vector `(center, corner 1, corner 2, corner 3, corner 4)` of the $0.05^\circ \times 0.04^\circ$ surface footprint in degrees $$39$$ $$46$$.*   `TARGET_LONGITUDE_SET` (8 bytes $\times$ 5 items): Longitude 5-vector `(center, c1, c2, c3, c4)` in degrees $$39$$ $$46$$.*   `SLIT_ROTATION_ANGLE` (8 bytes): Bin-average angle of the long dimension of the slit with the surface tangent line in degrees $$36$$ $$39$$.*   `ALONG_TRACK_FOOTPRINT_SIZE` (8 bytes): Bin-average footprint length along track (accounting for ground smear) in meters $$36$$ $$40$$.*   `ACROSS_TRACK_FOOTPRINT_SIZE` (8 bytes): Bin-average footprint width across track in meters $$36$$ $$40$$.*   `INCIDENCE_ANGLE`, `EMISSION_ANGLE`, `PHASE_ANGLE` (8 bytes each): Photometric angles at footprint center in degrees $$16$$ $$more_horiz$$.*   `SOLAR_DISTANCE` (8 bytes): Distance from subsolar point to footprint center in km $$16$$ $$17$$.

**B. UVVS Atmosphere DDR Geometry Columns (****UVVSSCID.FMT** **/** **UVVSSUMD.FMT****)**

*   `BORESIGHT_UNIT_VECTOR_CENTER_TG` (8 bytes $\times$ 3 items): Center look direction unit vector in planet body-fixed coordinates $$47$$ $$48$$.*   `TARGET_LATITUDE`, `TARGET_LONGITUDE` (8 bytes each): Latitude and longitude below the minimum ray tangent point in degrees $$48$$ $$49$$.*   `TARGET_ALTITUDE` (8 bytes $\times$ 3 items): Tangent point altitude `(center, min, max)` of the slit projection in km $$48$$ $$49$$.*   `TARGET_LOCAL_TIME` (4 bytes): Local solar time at tangent point in decimal hours ($0 = \text{midnight}$, $6 = \text{dawn}$, $12 = \text{noon}$) $$48$$ $$50$$.*   `SUBSPACECRAFT_LATITUDE`, `SUBSPACECRAFT_LONGITUDE`, `SPACECRAFT_ALTITUDE`, `SPACECRAFT_LOCAL_TIME`: Spacecraft position and nadir parameters $$50$$ $$more_horiz$$.*   `PLANET_SUN_VECTOR_TG`, `PLANET_SC_VECTOR_TG` (8 bytes $\times$ 3 items each): Target-centered body-fixed vectors in km $$47$$ $$more_horiz$$.

**C. Corner Definitions: UVVS vs. VIRS $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2$$**

*   **UVVS Corner Convention (****c1, c2, c3, c4****):** These represent the **spatial physical corners of the rectangular slit** in spacecraft axes $$55$$:
    *   `c1` = $+Y, +X$ corner*   `c2` = $-Y, +X$ corner*   `c3` = $-Y, -X$ corner*   `c4` = $+Y, -X$ corner*   **VIRS Comparison:** In VIRS, `c1` and `c2` represent **along-track temporal endpoints of integration smear** ($c_1 = t_{\text{start}} + T$ uprange/lead; $c_2 = t_{\text{start}}$ downrange/trail) $$VIRS_CDRSIS sec 6.3$$. In UVVS, $c_1 \dots c_4$ are instantaneous spatial slit corners $$55$$.*   **Fill Values / Reference Surface:**
    *   Undefined/invalid geometry fields use `MISSING_CONSTANT = -1.E32` $$1$$ $$more_horiz$$.*   Surface intersections are evaluated against the Mercury Digital Elevation Model (DEM) / reference ellipsoid $$57$$.

* * *

**4\. OBSERVATION MODES**

*   **Classification of Observation Types $$uvvs_cdr_ddr_sis.pdf, Sec 5.1.2 & 5.2$$:**
    *   `UVVSDaysideScan`: Dayside radial limb altitude profiles $$27$$ $$58$$.*   `UVVSPolarScan`: Back-and-forth altitude sweeps across the poles $$59$$.*   `UVVSExoScan`: Nightside/dayside tail sweeps perpendicular to the Sun-Mercury line $$25$$.*   `UVVSExoStare` & `UVVSExoNadir`: Exosphere staring/nadir-pointing observations $$60$$ $$61$$.*   `UVVSSurfaceTarget` & `UVVSGridPoint`: Targeted surface observations pointing directly AT the surface for reflectance $$62$$ $$63$$.*   `UVVS360Roll`, `UVVSStarCal`, and various Ride-Along modes (`UVVSPAARideAlong`, `UVVSFIPS...`) $$26$$ $$more_horiz$$.*   **Modes Suitable for Surface Modeling:**
    *   Only `UVVSSurfaceTarget` and `UVVSGridPoint` (executed via Macros 48 & 49 for MUV, Macro 63 for FUV) are filtered and processed into **Surface DDRs** (`UVVSDMUVSCI`, `UVVSDFUVSCI`) $$57$$ $$more_horiz$$.*   **Record Ordering & Rastering:**
    *   Records are stored in strict time-sequential order per grating step. The `ZIGZAG` column flags whether grating stepping was unidirectional ($0 = \text{sawtooth}$) or bidirectional ($1 = \text{triangle}$) $$32$$ $$68$$.*   **Product Hierarchy (EDR vs. CDR vs. DDR):**
    *   **EDR:** Raw PMT pulse counts per step (`UVVSFUV`, `UVVSMUV`, `UVVSVIS`) $$69$$ $$70$$.*   **CDR:** Dead-time corrected count rates (counts/s), dark-subtracted rates, and spectral radiance per step (`UVVSCFUVSCI`, `UVVSCMUVSCI`, `UVVSCVISSCI`) $$69$$ $$71$$.*   **DDR:** Surface reflectance binned into $2\text{ nm}$ intervals ($I/F$) or time-ordered exospheric column emissions ($kR$) $$57$$ $$more_horiz$$.

* * *

**5\. UNITS AND CALIBRATION**

*   **Delivered Data Units:**
    *   **CDR (****UVVSSCIC.FMT****):**
        *   `RAW_STEP_DATA`: Uncalibrated integer counts $$71$$.*   `DEAD_CORRECTED_COUNT_RATE` & `FULLY_CORRECTED_COUNT_RATE`: counts/second $$57$$ $$more_horiz$$.*   `STEP_RADIANCE_KR`: $kR / \text{nm}$ (kiloRayleighs per nanometer) $$73$$.*   `STEP_RADIANCE_W`: $\text{W} / (\text{m}^2 \cdot \text{sr} \cdot \mu\text{m})$ $$73$$.*   **Surface DDR (****UVVSSCID\_SUR.FMT****):**
        *   `IOF_BIN_DATA`: $I/F$ (unitless radiance factor at sensor) $$17$$ $$57$$.*   `PHOTOM_IOF_BIN_DATA`: Photometrically normalized $I/F$ (normalized to $i=45^\circ, e=45^\circ, \alpha=90^\circ$) $$17$$ $$more_horiz$$.*   **Atmosphere DDR (****UVVSSCID.FMT****):**
        *   `RADIANCE_KR`: $kR / \text{nm}$ $$14$$ $$75$$.*   `TOTAL_RADIANCE_KR`: Integrated line radiance in kiloRayleighs ($kR$) $$14$$ $$76$$.*   **Data Quality Index (DQI) Flags $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2$$:**
    *   **21-character String (****A-BCDEF-GHIJ-KLM-NOPQ****):**
        *   **Geometry-Relevant Flags:** Digit `B` ($1 = \text{Center on planet}$, $0 = \text{Off}$); Digits `C–F` ($1 = \text{Corners C1..C4 on planet}$); Digit `O` ($1 = \text{Bad data}$ due to Solar Energetic Particle events or grating fiducial misregistration shifting step-to-wavelength mapping) $$77$$ $$more_horiz$$.*   **Radiometric/Engineering Flags:** Digit `A` (SBOS trip flag); `PMT_TEMPERATURE` (degrees C) $$73$$ $$more_horiz$$.

* * *

**6\. SIS FORMULAS AND POINTING ASSUMPTIONS**

*   **CDR Step Epoch Formula (****MIDSTEP\_TIME****) $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.1.2$$:** $\text{MIDSTEP_TIME} = (N-1) \times \frac{\text{INT_TIME} + \text{STEP_TIME}}{3000} + \text{SC_TIME} + \frac{\text{PACKET_SUBSECONDS} \times 5}{1000} + \frac{\text{INT_TIME} / 3000}{2}$ *(where* $N$ *is 1-based step number, times in seconds, clock rate* $3000\text{ Hz}$*, subseconds in* $5\text{ ms}$ *units)* $$8$$ $$more_horiz$$.*   **Surface Bin Midpoint Formula (****MIDBIN\_TIME****) $$uvvs_cdr_ddr_sis.pdf, Sec 6.3.2.2$$:** $\text{MIDBIN_TIME} = \frac{1}{M} \sum_{k=1}^{M} \text{MIDSTEP_TIME}_k$ *(arithmetic mean of* *MIDSTEP\_TIME* *for the* $M=5$ *grating steps comprising the bin)* $$16$$ $$17$$.*   **Pointing Assumptions:**
    *   **No Nadir-Only Assumption:** Full 3D SPICE ephemeris (SPK) and attitude (CK) are evaluated for every individual grating step / spectral scan $$57$$ $$80$$.*   Surface intersection uses the Mercury Digital Elevation Model (DEM) $$57$$. Exosphere tangent point is defined as the minimum ray vector where the boresight look direction forms a $90^\circ$ angle with the planet-centered radial vector $$81$$ $$82$$.

* * *

**AMBIGUITIES AND GAPS**

*   **Exact SPICE Frame Names:** The SIS documents describe boresight direction cosines relative to the reference cube, but do not state the exact SPICE string frame identifiers (e.g., `MSGR_MASCS_UVVS_SURF` vs `MSGR_MASCS_UVVS_ATM`) in `msgr_mascs_v100.ti`.*   **Sub-Step High Slew-Rate Smear:** The documentation does not specify whether `ALONG_TRACK_FOOTPRINT_SIZE` during rapid spacecraft maneuvers assumes linear velocity over the step duration or integrates full non-linear SPICE trajectories.*   **Contingency Latency (****PHASE\_OFFSET****):** The exact hardware motor controller latency compensation model when `PHASE_OFFSET` is non-zero is mentioned as a contingency capability without specifying detailed timing offsets.

* * *

**MINIMAL FACTS TO PORT THE VIRS PIPELINE TO UVVS**

*   **Required Per-Record Fields from CDR Header/Data:**
    *   `SC_TIME` (4-byte MSB unsigned int) $$1$$ $$2$$*   `PACKET_SUBSECONDS` (2-byte MSB unsigned int, units of 5 ms) $$2$$ $$3$$*   `INT_TIME` and `STEP_TIME` (2-byte MSB unsigned ints, units of $1/3000\text{ s}$) $$11$$ $$18$$*   `STEP_NUMBER` ($N$, 1-based index) $$33$$*   `SLIT_POS` ($0 = \text{Surface } 0.05^\circ \times 0.04^\circ$, $1 = \text{Atmosphere } 1.0^\circ \times 0.04^\circ$) $$76$$*   `MET_PARTITION` (Spacecraft clock partition integer) $$5$$ $$6$$*   **Constants:**
    *   Grating drive interrupt frequency = $3000\text{ Hz}$ $$11$$ $$18$$.*   Subseconds scaling = $0.005\text{ s}$ **per unit** $$2$$ $$3$$.*   **Epoch Computation:**
    *   Compute $t_{\text{mid}} = \text{MIDSTEP_TIME}$ using the formula in Section 6 above $$8$$ $$more_horiz$$.*   Convert $t_{\text{mid}}$ to Ephemeris Time (ET) via SPICE `scs2e` using SCLK string `"<MET_PARTITION>/<MIDSTEP_TIME>"`.*   **Boresight & FOV Projection:**
    *   Read the appropriate UVVS surface or atmosphere boresight vector from the IK (offset by $\sim 0.380^\circ$ from VIRS) $$42$$ $$more_horiz$$.*   Project the rectangular slit polygon ($0.05^\circ \times 0.04^\circ$ or $1.0^\circ \times 0.04^\circ$) at epoch $t_{\text{mid}}$ onto the Mercury DEM/ellipsoid using SPICE `sincpt` $$19$$ $$more_horiz$$.
