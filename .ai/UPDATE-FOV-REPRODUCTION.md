# FOV reproduction: matching modelled footprints against the delivered CDR geometry

Working notes for the task "reproduce the LBL/CDR `TARGET_*_SET` footprint from SPICE and
understand the residual". Everything below was measured, not assumed. Continue from
**Next steps**; do not re-derive the findings.

## Where the work lives

- `notebooks/SPICE_MASCS_update_reproduction.py` — jupytext percent notebook, the
  reproducible artefact. Executes with the conda env `datascience`
  (`/home/kidpixo/miniconda3/envs/datascience/bin/python`), ~90 s for the 421-row granule.
  Writes `notebooks/output/` (gitignored): executed notebook, `comparison.csv` (per row),
  `summary.json` (run parameters + every number quoted below), three GeoJSON layers
  (`cdr_footprints`, `model_footprints` = true swept hull, `diamond_footprints` = the
  construction that matches the delivered data) for QGIS overlay.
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

1. **`row_to_shape()` produces the wrong object.** `msgmascsgeo/spicefuncs.py`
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
4. **Per-row time-correction fit** (minimise |CDR centre − bore(ET+δ)|): δ = 1.20 s
   mean with ~0.28 s amplitude at the 4-row (co-add) period; residual after the
   correction: σ 0.055 km along the sweep, 0.24 km across (timing cannot move a point
   across the sweep). This fit is now understood as an artefact of finding 5 — do not
   chase the 4-row structure further; the swap explains it.
5. **The delivered c1/c2 are EXCHANGED relative to the SIS labels.** Translation-
   independent sign test on 420 rows with measurable sweep: delivered c1 is behind the
   centre along the sweep on 419/420 (SIS: c1 is the lead corner, predicts ~0/420);
   delivered c2 ahead on 419/420 (SIS predicts ~all). Confirmed also against the
   ground-track direction (0/420 vs 420/420). Everything else — swept-length
   construction, midpoint centre, port-left convention — matches the SIS.
   Consequence for reproduction: to match the delivered fields, assign modelled
   *trailing* edge to index 1 and *leading* edge to index 2.

## Surface model

The notebook runs on the ELLIPSOID deliberately and states so: the delivered geometry
was computed on the ellipsoid, so matching it requires the same surface. This is the
one sanctioned exception to the "never fall back to the bare ellipsoid" constraint in
`00_CONSTRAINTS.md`; it applies to this comparison only. Switching
`METHOD = 'DSK/UNPRIORITIZED/SURFACES = "199"'` once the DSK is available measures how
much of the residual is topography — expect the across-sweep σ 0.24 km floor to move.

## Next steps

1. **Cross-orbit confirmation of the c1/c2 swap** (the open question — is it systematic
   or orbit/attitude-configuration specific?). On the server, run the notebook's sign
   test over the granules in
   `~/Documents/work/programs/mascs_europlanet/mascs_pg_data_recover/data/`: 3 `orb`
   granules from 2011-04..06 and 10 `ob2..ob5` granules from 2012-2015. Their kernels
   per `.lbl` NOTE are `msgr20XX_MM_DD.bc` CKs + `messenger_2548.tsc` +
   `msgr_20040803_20150430_od431sc_2.bsp` + `pck00010_MSGR_v21.tpc` +
   `msgr_mascs_v100.ti` + `msgr_v231.tf` + `msgr_dyn_v600.tf` — all present in a full
   `messsp_1000` tree. Expectation if the swap is systematic: c1 behind / c2 ahead on
   ~100% of rows in every granule, regardless of orbit direction; if it tracks
   spacecraft flight direction instead, some granules will vote the other way. Report
   per-granule counts, not just totals.
2. **Quantify the translation** across granules: after the diamond construction, is the
   ~0.33 km median translation constant, or does it scale with altitude / sweep?
   `comparison.csv` has per-row numbers to compare against.
3. **Decide the library contract**: if the swap is systematic, the package's footprint
   output needs a documented choice — follow the SIS labels (self-consistent) or the
   delivered data (comparable to the archive). This belongs in ADR-004 (input contract)
   or a new ADR; raise it with the human, do not decide silently.
4. **Fix `row_to_shape` defects or let ADR-007 delete it**: the `int_time` read bug and
   the no-op refinement are recorded in `03_CURRENT_STATUS.md`; the swept-footprint
   construction above is the reference implementation for whatever replaces it.

## Verification commands

```bash
cd notebooks && /home/kidpixo/miniconda3/envs/datascience/bin/python -m jupytext \
  --to notebook --execute --output output/SPICE_MASCS_update_reproduction.ipynb \
  SPICE_MASCS_update_reproduction.py
# exit 0, 0 error cells; artifacts land in notebooks/output/
```

_Last updated: 2026-12-04 @ 3c4e207_
