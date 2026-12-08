# FOV reproduction: matching modelled footprints against the delivered CDR geometry

Working notes for the task "reproduce the LBL/CDR `TARGET_*_SET` footprint from SPICE and
understand the residual". Everything below was measured, not assumed. Continue from
**Next steps**; do not re-derive the findings.

## Where the work lives

- `notebooks/SPICE_MASCS_update_reproduction.py` — jupytext percent notebook, the
  reproducible artefact. Executes with the conda env `mertis`
  (`/home/damo_ma/.conda/envs/mertis/bin/python`, needs
  `PATH=/home/damo_ma/.conda/envs/mertis/bin:$PATH` for the kernelspec), ~90 s for
  the 421-row granule. Writes `notebooks/output/` (gitignored): executed notebook,
  `comparison.csv` (per row), `summary.json` (run parameters + every number quoted
  below), three GeoJSON layers (`cdr_footprints`, `model_footprints` = true swept
  hull, `diamond_footprints` = the construction that matches the delivered data) for
  QGIS overlay.
- Commits: `62bc7a1` (notebook), `3c4e207` (SIS cross-check). Branch `develop`, **never
  push** — the human pushes.
- Scratchpad analysis scripts (session-local, not in the repo): epoch scan, per-row
  time-correction fit, joint Δ fits, sign test. All results are folded into the notebook
  or quoted here.
- Commits `62bc7a1` and `3c4e207` predate this file; the `.ai/03_CURRENT_STATUS.md` entry
  and this file were added together afterwards.

## Test data

Bundled granule `data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/data/
ddr/orb/virs/mascs20110812/vis/virsvd_orb_11224_214005.lbl` — 421 rows, `INT_TIME` = 20
(0.05 s units) = 1.0 s uniform, orbit 11224, 2011-08-12. Kernels: the local
`data/raw/spice_kernels/NASA/` tree via a derived metakernel (the ESA DSK entry is
dropped — see Surface model). The 17 additional granules under
`~/Documents/work/programs/mascs_europlanet/mascs_pg_data_recover/data/`
(`virsvd_orb_*` 2011-04..2011-11, `virsvd_ob2..ob5` up to 2015, same `VIRSVD.FMT`
layout) are for the cross-orbit check; their CKs are NOT in the local tree.

## What the delivered footprint is

`TARGET_LATITUDE_SET` / `TARGET_LONGITUDE_SET` hold 5 values per row:
centre, c1, c2, c3, c4. The `.fmt` and the SIS (VIRS_CDR_DDR_DAP_SIS, sections 5.4.3/6.3,
figure 4) define them as: centre at the midpoint of the integration; c1 "uprange edge",
the *lead* corner, at `t_start + INT_TIME`; c2 "downrange edge", *trailing*, at
`t_start`; c3 port / c4 starboard from the instantaneous IFOV, port left of the
ground-track velocity. `ALONG_TRACK_FOOTPRINT_SIZE` / `ACROSS_TRACK_FOOTPRINT_SIZE`
(in metres) store the swept extents and agree exactly with the tangential-plane
measurements below.

Measured facts on the bundled granule:

- The footprint is a bisected diamond: axes perpendicular to 90.00° (min 89.98, max
  90.04); the centre bisects both axes to <1.6%.
- Long-axis extent = instantaneous width + |boresight displacement over INT_TIME|
  (`along − across − sweep` = 0.048 km mean, σ 0.31). This is a *swept* footprint, not
  the instantaneous iFOV.
- The long axis follows the boresight displacement (median 0.53° off), NOT the ground
  track (σ 43°, range −78°..+165°). VIRS has **no scan mirror** (fixed spectrograph per
  the SIS) — the displacement is spacecraft attitude motion, which on this granule
  largely cancels the 2.43 km/s ground motion (boresight moves 0.78 km per 1 s window).
- Port is left of the ground-track velocity on 93% of rows, as the SIS says.

## Findings

1. **The pre-0.2.0 `row_to_shape()` produced the wrong object** (removed by ADR-007). It lived in `msgmascsgeo/spicefuncs.py`
   samples the instantaneous FOV ring at `starting_fovs_n` epochs and returns one
   polygon per epoch — it never builds the swept footprint the CDR delivers. Two bugs
   on top: it reads `'int_time'` (lowercase) which never exists, so the hardcoded
   1.0 s is always used (accidentally right here, silently wrong elsewhere); and its
   adaptive refinement `np.linspace(0, int_time, 3)` is a no-op (same grid as the
   initial 3 steps). ADR-007 removes the function; the swept footprint is what any
   replacement must produce.
2. **The swept hull reproduces the delivered extents**: modelled − delivered =
   +0.066 km along the sweep (interior median |Δ| 0.059 km), +0.012 km across. Shape is
   right.
3. **The delivered diamond is positioned half a sweep ahead of the true swept hull**:
   the hull centres on the middle of the boresight path, the delivered centre on the
   end-of-window boresight. A symmetric diamond with semi-axis
   (sweep + instantaneous width)/2 along the displacement, centred on bore(t+INT_TIME),
   matches all five points to a pure translation of 0.33 km median (0.61 km mean) —
   identical at every point, i.e. a timing difference, not a geometry difference.
4. ~~**Per-row time-correction fit**~~ — EXPLAINED 2026-12-04 (second session): the δ
   fit and its 4-row structure were artefacts of a **units bug in the time base**.
   `SPECTRUM_SUBSECONDS` is milliseconds (per `virsvd.fmt`), but MESSENGER SCLK
   field 2 is **microseconds** (`messenger_2548.tsc`: `SCLK01_MODULI = (2^28, 1e6)`).
   Building the SCLK string as `MET + sub/1000` (the notebook's and this file's
   original recipe) puts milliseconds into the microsecond slot — at most 1 ms of real
   time — so every row was effectively timed at the whole second, truncating up to
   1 s of the true tag. With the correct conversion (`'1/MET.000ms*1000 us'`),
   the 4-row sawtooth vanishes completely and the delivered centre lands at
   **t_start + INT_TIME/2** — the SIS midpoint rule (finding 6).
5. ~~The delivered c1/c2 are EXCHANGED relative to the SIS labels~~ — REVERSED
   2026-12-04 (server run): the delivered c1/c2 order MATCHES the SIS. The 2026-12-04
   session measured the right counts with an inverted reading. Re-measured with the
   notebook's exact code path (bundled granule, 420 rows with sweep >= 0.3 km):
   delivered c1 is *ahead* of the centre along the sweep on 419/420, c2 ahead on
   1/420 — which is what the SIS predicts (c1 = uprange/lead). Ground-track vote
   395/25 agrees. Independently confirmed geometrically: delivered c1 lies beyond the
   end-of-window boresight bore(t+INT_TIME) along the sweep on 419/420 rows
   (mean +1.71 km ≈ half the swept length); c2 beyond it on 2/420. The printed
   conclusion in `notebooks/SPICE_MASCS_update_reproduction.py` still carries the old
   reading and needs the one-line correction. Consequence for reproduction: **no**
   reordering is needed — modelled lead edge -> index 1, trailing edge -> index 2,
   as the SIS says.
5. **~~The delivered c1/c2 are EXCHANGED relative to the SIS labels~~ — REVERSED
   2026-12-04 (server run): the delivered c1/c2 order MATCHES the SIS.** The 2026-12-04
   session measured the right counts with an inverted reading. Re-measured with the
   notebook's exact code path (bundled granule, 420 rows with sweep >= 0.3 km):
   delivered c1 is *ahead* of the centre along the sweep on 419/420, c2 ahead on
   1/420 — which is what the SIS predicts (c1 = uprange/lead). Ground-track vote
   395/25 agrees. Independently confirmed geometrically: delivered c1 lies beyond the
   end-of-window boresight bore(t+INT_TIME) along the sweep on 419/420 rows
   (mean +1.71 km ≈ half the swept length); c2 beyond it on 2/420. The printed
   conclusion in `notebooks/SPICE_MASCS_update_reproduction.py` still carries the old
   reading and needs the one-line correction. Consequence for reproduction: **no**
   reordering is needed — modelled lead edge -> index 1, trailing edge -> index 2,
   as the SIS says.

6. **The original pipeline's recipe, found (2026-12-04, second session).** With the
   corrected time base (finding 4) the "translation" disappears entirely: the delivered
   footprint is
   `centre = bore(t0 + T/2)`, `c1 = bore(t0 + T)`, `c2 = bore(t0)`,
   `c3/c4 = centre ± (iFOV width at t0+T/2)/2` perpendicular to the sweep — the SIS
   construction, verbatim. On the bundled granule the model now hits **all five
   delivered points to 0.149 km median** (was 0.325 km median + a systematic slide
   before). The residual is a mix of the 1 s SCLK quantisation of `t0` and topography
   (the model is on the ellipsoid).
   **Cross-epoch check** (same recipe, no fitting): orb 11198 (2011) ~0.38 km, ob4
   14311 (2014, nadir) ~0.62 km — good. ob2 13038/13047 (2013) and ob3 14062 (2014)
   miss by thousands of km: these are off-nadir/pointing-maneuver granules, and in the
   FK `MSGR_MASCS_VIRS` is a **class-4 FIXED frame bolted to the spacecraft bus**
   (`msgr_v231.tf` line 1613+; the IK adds no pivot). No MESSENGER mission CK carries
   MASCS pivot-platform attitude (`ckcov` on -236620: 0 s of coverage in every CK,
   including the working 2011 ones), so the original DDR pipeline must have used an
   attitude source outside `messsp_1000` for those epochs. Until that kernel set is
   found (JHU/APL MESSENGER SPICE pages, or a `mascs_*.bc` from the mission team),
   the reproduction is only valid for parked-platform (nadir) observations — which is
   what all `orb` granules and the tested ob4 one are.
   **REFUTED 2026-12-08**: the "missing attitude kernel" conclusion was wrong. The
   thousands-of-km misses were a **SCLK partition bug in the analysis scripts**: the
   ob2/ob3 METs are partition-2 counts (labels say
   `SPACECRAFT_CLOCK_START_COUNT = "2/..."`), but the scripts decoded them against
   partition 1 and got 2004-era epochs. With `scs2e(-236, '2/...')` and the plain
   monthly bus CKs (msgr_1302/1303_v02 for ob2, msgr_1402/1403_v02 for ob3), every
   row intercepts Mercury. No pivot kernel is needed — and none exists anywhere in
   `messsp_1000` (verified: only bus −236000, panel −236001/2 and MDIS −236890/1/2
   frames). ob2 13047 now reproduces to 0.02–0.1 deg (~1–4 km, same order as the
   2011 reference). ob3 14062 keeps a **rigid ~17 deg offset in the delivered
   geometry itself** (nadir and boresight both, std 0.16 deg, no time shift −600…+600 s
   reconciles it) — a producer-side discrepancy in that DDR product, flagged to the
   data provider. Fixtures: `tests/test_fixture_ob2_ob3.py`.

## Surface model

The notebook runs on the ELLIPSOID deliberately and states so: the delivered geometry
was computed on the ellipsoid, so matching it requires the same surface. This is the
one sanctioned exception to the "never fall back to the bare ellipsoid" constraint in
`00_CONSTRAINTS.md`; it applies to this comparison only. Switching
`METHOD = 'DSK/UNPRIORITIZED/SURFACES = "199"'` once the DSK is available measures how
much of the residual is topography — expect the across-sweep σ 0.24 km floor to move.

## Next steps

1. ~~Cross-orbit confirmation of the c1/c2 swap~~ — DONE 2026-12-04 on the server
   (`/lro3/mess_damo/mascs_pg_data_recover/messmas_2001`, 52 `virsvd` granules:
   21 ob2, 13 ob3, 1 ob4, 17 orb; kernels from the local
   `/lro3/mess_damo/messsp_1000` tree via DSK-free derived metakernels, run with the
   `mertis` conda env). Result: delivered c1 ahead of the centre along the sweep on
   18343/18396 rows (99.7%) across *every* granule, c2 ahead on 53 — the delivered
   order matches the SIS everywhere, orbit direction and mission phase regardless.
   Per-granule counts and scripts: `.ai/archive/2026-12-04-sign-test-scripts/`
   (`sign_test_run.log`, `sign_test_results.json`). The original finding 5 is reversed;
   see finding 5 above.
2. ~~**Correct the notebook's printed conclusion**~~ — DONE 2026-12-04: the sign-test
   markdown and print cells of `SPICE_MASCS_update_reproduction.py` now state that the
   delivered c1/c2 match the SIS, and `summary.json`'s `sis_construction.found` says so.
   Re-executed on the server with the `mertis` env (jupytext, kernels via
   `/tmp/spice_kernels_messenger` -> `/lro3/mess_damo/messsp_1000/data`): 46 cells,
   0 errors; `notebooks/output/` holds the executed notebook, `comparison.csv`,
   `summary.json`, the three GeoJSON layers and the derived metakernel. The
   modelled − delivered numbers reproduce the recorded ones (+0.066 km along mean,
   0.060 interior median, +0.012 across).
3. ~~**Quantify the translation**~~ — DONE 2026-12-04 (second session), superseded by
   findings 4 and 6: the translation was an artefact of the time-base units bug, not a
   property of the delivered data.
4. ~~**Update the notebook to the corrected time base**~~ — DONE 2026-12-04 (third
   session): `SPICE_MASCS_update_reproduction.py` now uses `spicefuncs.spectrum_et`
   (partition parsed from the LBL) and the `sis_footprint` recipe via the `diamond()`
   wrapper; re-executed with the `mertis` env: 47 cells, 0 errors; the diamond-vs-CDR
   median is 0.145–0.152 km per point (mean ~0.30 km) as predicted. The legacy
   `SPICE_MASCS.py` was repaired the same day and also executes clean (56 cells,
   0 errors): SPARE columns dropped by prefix, one explicit DSK-free metakernel
   (`extras/mk_local/msgr_2011_v10.tm`), ELLIPSOID method, `getfov` unpacking fixed,
   per-row ET from `spectrum_et`, `msgmascsgeo` put on `sys.path` via a repo-walk
   (same `find_repo` pattern as the reproduction notebook). Executed notebooks and
   artefacts are in `notebooks/output/`. The investigation scripts behind this item
   are in `.ai/archive/2026-12-04-sign-test-scripts/` (`delta_fit*.py`,
   `timebase_test.py`, `pipeline_test.py`).
5. ~~**Find the MASCS pivot attitude source**~~ — CLOSED 2026-12-08, refuted: no such
   kernel is needed. The ob2/ob3 misses were the analysis scripts' partition-1 SCLK
   bug; with partition 2 (`"2/..."` from the LBL, as `msgmascsgeo.input.sclk_partition`
   already parses it) the plain bus CKs reproduce ob2 to ~0.1 deg and ob3 intercepts
   on every row. See the REFUTED 2026-12-08 note on finding 6 above, and the residual
   delivered-data caveat for ob3. Reproduction claims may extend to these off-nadir
   granules, modulo the ob3 delivered-geometry discrepancy.
   RE-CHECKED 2026-12-04 (third session, position test, not just sign): with the
   corrected time base (partition from the LBL, ms→µs SCLK string) and the proven
   binary offsets (TARGET_*_SET at bytes 10311/10351 as 5×`>f8`), ob4 14311 (parked
   platform, 2014) reproduces to **0.58–0.63 km median on all five points** — the
   recipe holds at the end of the mission with the monthly CKs. ob2 granules still
   miss by thousands of km (13047: ~14 800 km; 13038: ~3 600 km mean / 2–4 km
   median on the minority of rows where the boresight happens to stay on the disk),
   and the boresight-vs-nadir angle is ~0.4° while the delivered centre sits on the
   other side of the planet — a **position** failure, not a shape or timing one.
   The ob2 LBL NOTE lists only the standard monthly bus CKs, and the CK labels say
   "spacecraft bus and solar panels" only. The original pipeline must have had an
   attitude source outside `messsp_1000` for those epochs (a `mascs_*.bc`, or
   pivot angles from the mission team). Script:
   `.ai/archive/2026-12-04-sign-test-scripts/ob2_position_check.py`.
   Two reader traps hit on the way (both in `03_CURRENT_STATUS.md`): the fiona/ogr
   PDS reader silently drops the trailing wide columns (`TARGET_*_SET`) on these
   recovered granules, and the shipped `virsvd.fmt` `START_BYTE` values are wrong
   (they read as a 5.2 MB row) — use the archived script's fixed offsets.
6. **Decide the library contract**: SIS labels and delivered data agree on corner
   order; the time base must be the millisecond-into-microsecond SCLK string (trap
   recorded in `03_CURRENT_STATUS.md`). ADR-004 needs both.
7. **Fix `row_to_shape` defects or let ADR-007 delete it**: the `int_time` read bug and
   the no-op refinement are recorded in `03_CURRENT_STATUS.md`; the swept-footprint
   construction above is the reference implementation for whatever replaces it.

## Server environment notes (2026-12-04)

- Conda envs: `mertis` (`/home/damo_ma/.conda/envs/mertis`) has spiceypy 8.3.0 +
  numpy/pandas and ran everything; `datascience` on this machine has no spiceypy.
- Kernels: `/lro3/mess_damo/messsp_1000/data` (full PDS `messsp_1000` tree, monthly
  CKs `msgr_YYYYMM_vNN.bc`, `od431sc_2` SPK, `pck00010_msgr_v23.tpc`,
  `messenger_2548.tsc`). Derived DSK-free metakernels live in
  `extras/mk_local/` (generated, not archived — regenerate with the archived
  `mk_local.py`). The `mk_mod` metakernels additionally load `msgr_mdis_gm*.bc`
  (MDIS attitude); it did not change the sign-test results, but note it when comparing
  against metakernels that omit it.
- The server copy of the bundled granule also exists under
  `/lro3/mess_damo/mascs_pg_data_recover/messmas_2001/data/ddr/orb/virs/mascs20110812/vis/`
  — same binary layout as the V1 CDR-cal bundle.

## Verification commands

```bash
cd notebooks && PATH=/home/damo_ma/.conda/envs/mertis/bin:$PATH \
  /home/damo_ma/.conda/envs/mertis/bin/python -m jupytext \
  --to notebook --execute --output output/SPICE_MASCS_update_reproduction.ipynb \
  SPICE_MASCS_update_reproduction.py
# exit 0, 0 error cells; artifacts land in notebooks/output/
```

_Last updated: 2026-12-04 @ 0e565bc_
