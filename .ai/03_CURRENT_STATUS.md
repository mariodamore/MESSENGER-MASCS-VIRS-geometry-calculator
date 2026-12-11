# Current Status

## NOW
- [x] Output schema 0.2.1 (2026-12-11): `ltime` is a **decimal-hour float**
      (`et2lst`'s `"HH:MM:SS"` string is parsed once, inside the primitive),
      `hr`/`mn`/`sc`/`ampm` are gone, and every row carries `utc_time` — the
      acquisition (integration-start) UTC from the row's own ET, the one
      quantity the archive only puts in the label. `utc` is a new primitive
      riding in the `geometry` group (pure LSK math, no extra kernel calls);
      the FOV ring sweep now plans `plan_primitives(('sincpt', 'recgeo'))`
      instead of the whole `geometry` group, so it does not pay an `et2utc`
      per ray (2 × `fov_rays` per row for nothing). GeoParquet output is
      **`.geo.parquet`** — GDAL/QGIS open a `.parquet` carrying GeoParquet
      metadata and do not know `.geoparquet` (still accepted, with `.gpq`);
      the dispatch checks the name before `Path.suffix`, which is `.parquet`
      here. `ALL_PRIMITIVES_N` is derived from the registry, so a full plan
      is the auto-chunk baseline by definition (full plan 20 000 rows/chunk
      instead of the old 13 333). The six delivered VIS yearly products were
      re-written in place — no SPICE recompute, 5 232 354 rows in = out — by
      `mascs_data/input/reschema_products.py`, which also repoints each
      manifest's argv and records the patch in the provenance. 116 tests
      pass; golden fixture regenerated.
- [x] `fov` field group complete and primary (2026-12-10): `fov_polygon`
      primitive (fields.py) intersects the cached VIRS iFOV ring (60 rays) at
      t0 and t0+T around the SIS midpoint epoch, hulls the two rings on the
      tangent plane at the ring centroid, and returns an (n,2) lon/lat ring —
      NOT antimeridian-split; the output layer owns the split. Limb rays that
      miss the surface are dropped (hull of what hit); fewer than 3 surviving
      points yields no polygon, not an abort. Fixed en route: the tangent-plane
      `_plane` dropped the `*R` on the latitude term, squashing every hull to a
      zero-width sliver (regression test `test_fov_polygon_hull_is_not_squashed`).
      `geometry.py` geoparquet writer prefers `fov_polygon` as the primary
      geometry (diamond then centre-point fallbacks). `compute` now defaults
      `--fields` to every registered group (matching its own help text) — the
      1175-row 2008 sample run produced 1118 hits, 1111 polygons + 7
      antimeridian MultiPolygons, median 7.5 km² per polygon. 114 tests pass.
      Validated shape: off-nadir rows show the foreshortened elliptical
      footprint (the five-point diamond's blind spot — 00_PHILOSOPHY.md).
- [x] UVVS surface FOV (2026-12-09, ADR-014 `Proposed`, first validation done):
      `msgmascsgeo/uvvs.py` reads the surface DDR (`read_uvvs_surface()`, MIDBIN_TIME
      epoch via a float-MET SCLK string with the label's partition — no ms→µs trap
      unlike VIRS), models the **instantaneous** slit rectangle of
      `MSGR_MASCS_UVVS_SURF` (`uvvs_surface_footprint()`, IK corners + boresight
      through `sincpt`, no time sweep) and compares it per corner against the
      delivered `TARGET_*_SET`, DQI-gated. Two conventions settled by the data:
      the SIS corner order cycles with the **X (dispersion) sign flipping first**
      (the `getfov` order maps delivered c2↔c4), and the delivered polygon is the
      instantaneous projection, **not** a smear envelope. 106 tests pass.
- [x] **The UVVS delivered geometry was computed against terrain** (2026-12-09,
      the session's real finding): on the bundled MUV granule the DSK run
      reproduces the delivered points to **0.033 km mean / 0.128 km max**, the
      ellipsoid to 0.779 / 0.832 km — 25× worse. The reverse of VIRS, where the
      ellipsoid reproduces and the DSK is the update. Intercept altitude differs
      by only ~0.56 km between the models, so the gain is **slope**, not height:
      terrain tilts the local normal by up to 3.75° at this emission angle.
      Consequence: a UVVS run without a terrain model cannot make a fidelity
      claim at all, and says so. Recorded in ADR-014.
- [x] Documentation site rebuilt around a written landing page (2026-12-09,
      ADR-013 amended, ADR-009 partly superseded): `index.qmd` is the homepage
      (the problem, install, three-command usage, the two channels with their
      FOV figures); `virs.qmd` and `uvvs.qmd` document each channel with every
      claim linked to its section of the published `messmas_2101` document set
      (`https://pds-geosciences.wustl.edu/messenger/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/messmas_2101/document/`);
      the two notebooks are worked-example pages, not the front door.
      `make page-html` deleted; `make docs` = `page-stage` (copy the executed notebooks
      into `worked_examples/`, see KNOWN_ISSUES) + quartodoc + render. Site verified:
      6 content pages + 28 reference pages, 0 broken internal links.
- [x] Notebooks renamed and doubled (2026-12-09): `notebooks/SPICE_MASCS.py` →
      `SPICE_MASCS_VIRS.py` (`git mv`, provenance strings and `cli.qmd` refs
      updated), new `SPICE_MASCS_UVVS.py` mirroring it. Both `.py` are the source
      of truth, synced to `.ipynb` by `make page-sync` (jupytext) and executed by
      `make page-run`. Each gained a 2-panel no-background figure of one central
      record — modelled shape vs instantaneous iFOVs and their union — written to
      the committed `images/virs_fov_model.png` / `images/uvvs_fov_model.png` for
      the landing page. Both execute clean (nbconvert rc=0) with both surface models.
- [x] `footprint` is now a registry field (2026-12-09): `fields.py` registers a
      `footprint` primitive wrapping `sis_footprint`, emitting
      `footprint_centre`, `footprint_corners`, `along_track_size`,
      `across_track_size`, `footprint_azimuth` — the columns the delivered DDR
      names `ALONG`/`ACROSS_TRACK_FOOTPRINT_SIZE` and `FOOTPRINT_AZIMUTH`, so a
      `compute` run can now be checked against the product column by column.
      Pre-0.2.1 field aliases (`subpoints`, `fov`) accepted with a mapping.
      Golden fixture regenerated for the new columns.
- [x] `.ai/UPDATE-FOV-REPRODUCTION.md` moved to `.ai/extra/` (it is source
      material, not live status); the RAG extractions for both channels were
      rewritten with header blocks — what the file is, the source-document link
      table, what was verified against data — keeping every scraped fact and the
      original prompt.
- [x] ADR-012 `Active` (2026-12-06, human-approved; all Verification checks run except
      the `compute` end-to-end one, deferred to ADR-011): `msgmascsgeo/pds.py` shared
      PDS3 reader; `lbl-inspect` and `time-extract` CLI verbs; granule ET exact.
      (That last check ran 2026-12-07, see Tier-2 above.)
- [ ] FOV reproduction: FOUND (2026-12-04):
      centre = bore(t0 + INT_TIME/2), t0 from the CORRECTED SCLK time base (ms→µs rule);
      model hits all five delivered points to 0.149 km median on the bundled granule.
      Validated cross-epoch on nadir granules. UPDATE 2026-12-08: the "missing attitude
      kernel" diagnosis was WRONG. ob2 (2013-02) reproduces with plain bus CKs
      (msgr_1302/1303) once the ET uses SCLK partition 2 (`scs2e(-236, '2/...')`,
      labels carry `SPACECRAFT_CLOCK_START_COUNT = "2/..."`): 314/314 boresight
      intercepts, deltas ~0.02–0.1 deg (1–4 km), same order as the 2011 reference.
      The old thousands-of-km miss was a partition-1 ET bug (2004-era epochs), not a
      missing CK. ob3 (2014-03): kernels fine, all rows intercept, but the DELIVERED
      geometry sits a rigid ~17 deg off the model (nadir AND boresight, no time shift
      reconciles it) — a producer-side issue in that DDR product, not ours. See
      `.ai/extra/UPDATE-FOV-REPRODUCTION.md` findings 4 and 6; details archived in
      `.ai/archive/2026-12-06-project-page.md`.
- [x] Machine paths out of the notebooks (2026-12-06): repo-root `.env` (gitignored)
      via a stdlib loader in each setup cell; msgmascsgeo untouched.
- [x] ADR-003..007 and ADR-011 implemented (2026-12-06): field registry, typed config,
      chunked execution, GeoParquet store, `compute` CLI, and the 0.2.0 API break
      (functions deleted, notebooks migrated, grep clean). All flipped `Active` with
      kernel-free Verification executed; human approval of the flips pending. Tier-2
      remainder: DONE 2026-12-07 (see NOW).
- [x] ADR-001/002/008/010 are `Active` as of 2026-12-06 (001 and 002 amended to the
      implemented reality before activation; 002's Tier-2 golden checks executed
      2026-12-07).
      Archived 2026-12-08: pre-2026-12-06 NOW/NEXT detail →
      `.ai/archive/2026-12-07-03_CURRENT_STATUS.md`.
      Note: this file's `# Current Status` / `## NOW` header was lost in that trim
      (the archive kept the same truncated head); restored 2026-12-09.

## NEXT
- [ ] ADR-014 → `Active`: cross-check the UVVS model off-nadir / at high emission
      angle and against the joint `uvvs_virs_combined` product. One nadir granule
      is not enough to flip it.
- [ ] UVVS atmosphere/limb geometry (tangent point, `TARGET_ALTITUDE` 3-vector,
      `UVVSSCID.FMT`): deferred in ADR-014's TBD.
- [ ] `compute` CLI integration for UVVS rows + polygon output (ADR-011 contract
      extension); the `footprint` field covers VIRS, UVVS is still notebook-only.
- [ ] Full-volume run over the complete `messmas_2101` bundle
      (`/lro3/mess_damo/mascs_mess/mascs_data/pds/messmas_2101`, still mirroring):
      `time-extract` → split by year → `compute` per year with the matching
      `mk_mod` metakernel. The year→MK map must cover 2004–2015 or those years
      silently produce 0 rows.
      Checked 2026-12-09 against the bundle's own directory names: the DDR tree
      holds `mascsYYYYJJJ` granules for **2008 (mf1, mf2 flybys), 2011, 2012,
      2013, 2014, 2015** — nothing for 2004–2007 or 2009/2010. Each of those six
      `mk_mod` metakernels was furnsh'd and driven through `getfov`/`spkpos`/
      `sincpt` on a real label from that year, on both `ELLIPSOID` and
      `DSK/UNPRIORITIZED/SURFACES = "199"`: all six resolve. Two traps confirmed
      on the same sample: `SPACECRAFT_CLOCK_START_COUNT` is partition **1** up to
      2012 and **2** from 2013 (so the partition must be read per label), and the
      metakernels expand `$KERNELS`, so that variable must be set in the
      environment before `furnsh`.
- [ ] Enable GitHub Pages (Settings → Pages → deploy from branch → `/docs`).
- [ ] Push `main` (everything from 2026-12-08 on is local: the ob3 finding, the UVVS
      implementation, the docs rebuild, the renamed notebooks).
- [ ] Confirm the Current Phase target date in `02_ROADMAP.md`, still `(inferred — confirm)`.
- [ ] Confirm or correct the inferred Required Technologies in `00_CONSTRAINTS.md`.

## KNOWN_ISSUES
- Trap (found 2026-12-09, quarto): **an `.ipynb` with a same-stem `.py` beside it is
  silently dropped from a Quarto project render** — no output, no warning, rc=0 — and
  the `.py` is not rendered either, so the jupytext pair `notebooks/X.{py,ipynb}`
  simply never reaches the site while its sidebar links keep pointing at it. The site
  therefore renders `worked_examples/X.ipynb`, a copy staged by `make page-stage`
  (gitignored, built by `docs-render`). A/B verified with probes; details and the two
  other render failures fixed the same day (the `-quarto render` error-swallowing dash
  that wiped `docs/` on a YAML error, and `toc:` needing a boolean with `toc-title:`
  for the label) are in ADR-013's amendment. — Impact: high
- Trap (found 2026-12-09, UVVS notebook): `gdpool` reads **numeric** kernel-pool
  variables only. `INS*_FOV_ANGLE_UNITS` is a string and raises `NotFoundError`;
  the character reader is `spiceypy.gcpool` (CSPICE `gcpool`) — `gspool` does not
  exist. Separately, the IK's FOV angles are already in the units
  `FOV_ANGLE_UNITS` declares (`DEGREES`), so `np.degrees()` on them yields a
  2.3° slit, 50× too wide. — Impact: high
- Trap (found 2026-12-09): `pxform(from, to, et)` takes an **epoch** and returns a
  rotation matrix; it is not a vector transform, and passing the vector as the
  third argument is a `TypeError`. Both MASCS FOV frames are FIXED to the bus so
  the matrix is epoch-independent, but the epoch must still be inside the SCLK/CK
  coverage — `et = 0` raises `VALUEOUTOFRANGE` out of `SCEC01`. Measured VIRS ↔
  UVVS-surface boresight separation: 0.374° (the calibration report rounds to
  0.380°). — Impact: medium
- Trap (found 2026-12-09): `spiceypy.taralt`'s third return is **kilometres**, not
  metres, and `pandas.Series.ptp()` was removed — use `np.ptp()`. — Impact: low
- Trap (found 2026-12-09): a kernel-free read (stub `et_func`) leaves `et = 0` on
  every row, so a later delivered-vs-model comparison silently compares nothing.
  Re-read with the real epoch function after the kernels load; the UVVS notebook
  does exactly that and prints the epoch range as the tripwire. — Impact: high
- Fixed 2026-12-07/08, all verified on the real volume / real tree (details in the
  2026-12-08 archive): (1) `fetch-kernels` cwd-relative defaults → anchored to
  `REPO_ROOT`; (2) NIR DDR labels needed a symlink shadow tree for the central
  `messmas_2001/label/` .fmt files → `--label-dir` on `lbl-inspect`/`time-extract`/
  `compute` (`read_label(label_dir=)`, searched first), shadow tree no longer needed
  for reads; (3) docs rebuilt 2026-12-08 (cli.qmd `compute` section, `--label-dir`).
- Trap (2026-12-06): the loader is in each notebook's setup cell, not in `msgmascsgeo` —
  the library keeps taking paths at runtime; do not move the loading there.
- RESOLVED (2026-12-08, supersedes the 2026-12-04 blocker): ob2/ob3 "thousands of km"
  misses were the partition-1 SCLK ET bug; no MASCS pivot-attitude kernel was ever
  missing (verified: the whole `messsp_1000` archive carries only bus, panel and MDIS
  pivot frames). ob2 now reproduces to ~0.1 deg with bus CKs + partition 2; ob3's
  residual ~17 deg offset is in the DELIVERED product (rigid, both nadir and boresight,
  no dt reconciles it) — flagged to the data provider. Regression fixtures:
  `tests/test_fixture_ob2_ob3.py` on the new `messmas_2001` excerpt (ob2 + ob3
  granules, 4.0 MB) under `data/raw/test`. — Impact: resolved
- Trap: the fiona/ogr PDS reader **silently drops** the trailing wide columns
  (`TARGET_LATITUDE_SET`, `TARGET_LONGITUDE_SET`) on the recovered `messmas_2001`
  granules — reads return 23 columns with no error. — Impact: high
- Trap: the `virsvd.fmt` shipped in the recovered granule directories carries wrong
  `START_BYTE` values (the parse then wants 5 243 418 bytes per 10 458-byte row). Use the
  fixed offsets in the archived reader (`sign_test_granules.py`,
  `ob2_position_check.py`): `TARGET_LATITUDE_SET=(10311, 40, '>f8')`,
  `TARGET_LONGITUDE_SET=(10351, 40, '>f8')`. — Impact: high
- Debt (dev machine only): the DSK terrain model is the one kernel absent here, so the
  DSK run executes only on the cluster volume, where `find_dsk()` reaches it through a
  symlink; the notebook prints the skip and runs the ellipsoid. Clone the ESA tree with
  `data/raw/spice_kernels/clone_ESA_DSK.sh` or set `MASCS_DSK`. — Impact: medium
- Fact: the delivered VIRS `TARGET_*_SET` footprint is the FOV swept over INT_TIME, not
  the instantaneous iFOV, and its c1/c2 order matches the SIS labels (sign test re-run
  2026-12-04 on 52 server granules: c1 ahead 18343/18396; the earlier "exchanged"
  reading was inverted — same counts, opposite conclusion). Five points draw a diamond, and
  the diamond covers 58% of the swept union (median 1.90 vs 3.28 km²) — same centre, extents
  and bounding box, minus the corners. **UVVS is the opposite case**: no scan mirror, so the
  delivered polygon *is* the instantaneous slit. Full analysis:
  `.ai/extra/UPDATE-FOV-REPRODUCTION.md`. — Impact: high
- Fact: the CDR's `SPECTRUM_UTC_TIME` has 1-second resolution, so `utc2et` of it and
  `scs2e` of `SPECTRUM_MET` differ by up to 1 s on this granule. After that quantisation
  the two agree to ~1 ms with no drift. Use MET; the UTC field is for humans. — Impact: low
- Trap (found 2026-12-04): MESSENGER SCLK field 2 is **microseconds**
  (`SCLK01_MODULI = (2^28, 1e6)` in `messenger_2548.tsc`), but `SPECTRUM_SUBSECONDS`
  is milliseconds (per `virsvd.fmt`). The SCLK string must be
  `'1/MET.{ms*1000:06d}'`; writing `MET + ms/1000` after the decimal point silently
  truncates the tag to <= 1 ms. This units bug caused the phantom "half-sweep
  translation" and the 4-row sawtooth in the FOV reproduction. — Impact: high
- Bug (fixed: the pre-0.2.0 the row-shape function was removed by ADR-003/ADR-007; details
  in the archive): its KeyError path raised `NameError`; its column list carried
  `'tarang '` with a trailing space so the angular-diameter statistics were silently
  absent. — Impact: medium (historical)
- Debt: `requirements.txt` lists `osgeo` (a conda-forge GDAL artifact, not a PyPI name) and
  `msgmascsgeo` itself, so `pip install -r requirements.txt` cannot succeed. The working
  environment is the conda env `mertis` (spiceypy 8.3.0/CSPICE N0067, geopandas, fiona,
  dask + distributed, duckdb, planetary_coverage, jupytext, quarto). Addressed by ADR-007.
  — Impact: medium
- Debt: the docs render needs quarto + quartodoc, and the conda quarto package's
  `bin/quarto` computes its share dir as `../share` and its tools as `bin/tools/x86_64/*`,
  neither of which matches the conda layout — render needs
  `QUARTO_SHARE_PATH=<env>/share/quarto` plus tool symlinks. The Makefile's `-quarto render`
  (leading dash) silently swallows this failure. — Impact: medium

_Last updated: 2026-12-09 @ d9430a5_
