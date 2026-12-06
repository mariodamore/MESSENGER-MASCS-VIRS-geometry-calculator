# ADR-010: Basemap context for the example figures, as committed cutouts
- **Status:** Active
- **Date:** 2026-12-05
- **Scope:** `scripts/*`, `data/processed/*`, `notebooks/*`
- **Author:** Lean SDD session 2026-12-05

## Context
Every figure in the example was geometry on a white background. For a project whose whole
argument is that topography matters — the DTM is the deliverable — drawing footprints over
nothing hides the point: the reader cannot see that a footprint sits on a crater floor, or
that the sweep direction follows the local slope.

The background that belongs under it is the MESSENGER MDIS global monochrome basemap
(166 m/px, equirectangular WGS84, 8-bit, nodata 0). The mosaic is ~4.3 GB of third-party
Cloud-Optimized GeoTIFF. Two facts collide: the page has to render on any machine (ADR-009
makes the notebook the page, and the page is built by whoever last ran `make page`), and the
source cannot be committed.

The scale mismatch is worth stating because it shapes the windows: a delivered footprint is
2 km long, which is **12 pixels** of a 166 m mosaic. A cutout the size of the footprint alone
would be a blur, so the zoom windows are 30 km wide and the footprint is drawn over them.

## Decision
`scripts/cut_basemap.py` cuts four windows — one over the whole granule track, one per zoom
row — into `data/processed/mdis_basemap/`, and **those cutouts are committed** (537 KB) with
`provenance.json` and a `README.md` that credits the source. The mosaic itself stays outside
the repository, read-only, named by `--cog` or `$MASCS_BASMAP` and never hard-coded.

The tool is a script, not package code: it generates an artifact for the notebooks and
carries no reusable geometry logic, so it does not belong in `msgmascsgeo/`. It doubles as
the tile reader (`load`, `describe`) so the format has one implementation.

The notebook reads tiles only. When they are absent it draws on a blank background and says
so — the same visible-skip rule ADR-009 sets for the terrain model, so a missing input never
silently degrades the published page.

## Resulting Specification
- Derived products MUST go to `data/processed/` and never into `data/raw/` (constraint).
- `scripts/cut_basemap.py` MUST treat the mosaic as read-only, MUST take its location from
  `--cog` or `$MASCS_BASMAP` with no hard-coded path, and MUST write `provenance.json` naming
  the source **by basename** — the committed file must not carry a machine-local path.
- The zoom windows MUST be cut at the mosaic's native resolution; the track window MAY be
  decimated to what the page renders, and the README MUST say so and give the flag that
  regenerates it at native resolution.
- The committed cutouts MUST carry a credit line for the imagery.
- The notebook MUST NOT open the mosaic. It reads `data/processed/mdis_basemap/*.tif`, and
  when a tile is missing it MUST still run and MUST print which tiles are missing.
- Display contrast is a figure concern: the tiles are stored as cut, and the notebook applies
  a percentile window (`stretch()`), never a resampled or re-stretched copy.

## Alternatives Considered
- **Commit the mosaic**: rejected — 4.3 GB of third-party data in git.
- **Gitignore the cutouts, build the page where the mosaic lives**: rejected by the human. It
  would make the published page depend on which machine last built it, which is the failure
  mode ADR-009 was written to avoid.
- **Fetch tiles from a public WMS/WMTS at notebook runtime**: rejected — a network dependency
  in the example, non-reproducible, and the page would depend on a third party's uptime.
- **Put the tool in `msgmascsgeo/`** (where the `fetch-kernels` CLI lives): rejected by the
  human — it is an artifact generator for the notebooks, not library logic.

## Consequences
- Positive: the figures show real terrain on every machine, including one that has never seen
  the mosaic, and the page keeps its single-file property (the imagery rides inside the
  inlined matplotlib PNGs).
- Positive: the georeferencing is checked, not assumed — see Verification.
- Negative: `docs/index.html` doubles (0.73 MB → 1.51 MB) because terrain imagery compresses
  poorly in PNG. It is a committed build product either way (ADR-009); switching the inline
  figures to JPEG would cut it ~4x at the cost of ringing around the line art and text.
- Negative: the windows are tied to one granule's ground track. A different example needs a
  re-cut, which is one command but is not automatic.
- Negative: committed third-party derived imagery. MESSENGER data is public domain and the
  credit is in three places, but it is still imagery in the repo.

## Verification
Executed 2026-12-05 on this machine with the local mosaic.

- [x] `python scripts/cut_basemap.py --dry-run` (no `--cog`) → the four windows and their km
      spans, exit 0: the windows come from the granule alone
- [x] `python scripts/cut_basemap.py --cog <mosaic>` → 4 GeoTIFFs + `provenance.json` +
      `README.md` in 0.5 s; `granule_track` 512x1024 at 383 m/px, the three row windows at
      native 166 m/px, 0.0% nodata; 537 KB total
- [x] `grep '"source"' data/processed/mdis_basemap/provenance.json` → a basename, no `/home/`
      anywhere in the committed files
- [x] **georeferencing**: a cutout of lon 48-72, lat -32..-10 places Vivaldi (56.1E, -25.9S)
      on the dark-floored crater and Debussy (61.2E, -20.9S) on the dark-rayed crater, at
      their published coordinates — so the grid is east-positive -180..180 as labelled, not a
      0-360 mosaic mislabelled
- [x] `make page` → exit 0, 0 tracebacks, 42 cells, the tile-provenance cell prints 4/4
      present, and the three figures carry the basemap; `docs/index.html` 1.51 MB
- [x] the display stretch (2nd-98th percentile) is applied in the figure only: the committed
      tiles are byte-identical before and after the notebook runs
- [x] `manual:` open the page → the track figure reads as a map with the granule's red thread (reviewed by the human on the published page, 2026-12-06)
      across it, and the zoom panels show terrain under the footprints

_Last updated: 2026-12-05 @ 05f7a25_
