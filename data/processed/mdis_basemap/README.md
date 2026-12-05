# MDIS basemap cutouts

Derived windows of the NASA/USGS/JHU-APL MESSENGER MDIS global monochrome basemap mosaic (166 m/px, equirectangular WGS84).

These are **not** the source mosaic: that is ~4.3 GB of third-party imagery and
lives outside the repository. What is committed here is small, public-domain
derived imagery, so the example notebook and the published page draw on real
Mercury terrain on any machine.

| file | ground | pixels | resolution |
|---|---|---|---|
| `granule_track.tif` | 196 x 392 km | 512 x 1024 px | 383 m |
| `row_0.tif` | 28 x 30 km | 171 x 179 px | 166 m |
| `row_200.tif` | 28 x 30 km | 166 x 179 px | 166 m |
| `row_420.tif` | 28 x 30 km | 170 x 179 px | 166 m |

Cut 2026-12-05T17:02:35+00:00 from `Mercury_MESSENGER_MDIS_Basemap_BDR_Mosaic_Global_166m.WG84.cog.tif` with `scripts/cut_basemap.py --cog <source>`
(resampling: average). `provenance.json` carries the exact windows.

The zoom windows are at the mosaic's native 166 m. The track window is
decimated: it covers 392 km, which the page renders at ~1000 px anyway. Re-run
with `--max-px 2400` for the native track tile.
