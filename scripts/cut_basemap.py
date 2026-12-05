#!/usr/bin/env python3
"""Cut the MDIS basemap windows the example notebook figures are drawn on.

    python scripts/cut_basemap.py --cog /path/to/Mercury_..._166m.WG84.cog.tif

This is an artifact generator, not library code: it produces the committed
tiles under ``data/processed/mdis_basemap/`` and nothing else. The source is the
global MESSENGER MDIS monochrome basemap mosaic (166 m/px at Mercury's
equatorial radius, 8-bit, equirectangular WGS84 grid, nodata 0) as a
Cloud-Optimized GeoTIFF. It is ~4.3 GB of third-party imagery and lives outside
the repository; it is read-only here and never copied whole.

What IS committed is a small derived work — a handful of windows plus
``provenance.json`` naming the source, the windows and the resampling — so the
notebook and the published page render on a machine that has never seen the
mosaic. The notebook reads the tiles with :func:`load` below; it never opens the
source.

Longitudes are east-positive on a -180..180 grid, checked against the published
positions of Vivaldi (56.1E, -25.9S) and Debussy (61.2E, -20.9S): each lands on
its dark-floored / dark-rayed crater in the cutouts.
"""

from __future__ import annotations

import argparse
import json
import os
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.windows import from_bounds

REPO = Path(__file__).resolve().parent.parent

#: Mercury's mean radius, km. The mosaic is a degree grid, so the metre size of
#: a pixel depends on where you measure it; this is the equatorial reference.
MERCURY_R_KM = 2439.7
DEG_KM = np.radians(1.0) * MERCURY_R_KM          # 42.58 km per degree of latitude

#: Where the cutouts live. Committed, unlike the source.
TILE_DIR = REPO / "data/processed/mdis_basemap"

#: The granule whose footprint defines the windows.
DEFAULT_GRANULE = (REPO / "data/raw/test/mess-e_v_h-mascs-3-virs-cdr-caldata-v1/"
                   "messmas_2101/data/ddr/orb/virs/mascs20110812/vis/"
                   "virsvd_orb_11224_214005.lbl")

#: Environment variable naming the source COG, mirroring MASCS_DSK.
COG_ENV = "MASCS_BASMAP"

CREDIT = ("NASA/USGS/JHU-APL MESSENGER MDIS global monochrome basemap mosaic "
          "(166 m/px, equirectangular WGS84)")

README_TMPL = """# MDIS basemap cutouts

Derived windows of the {credit}.

These are **not** the source mosaic: that is ~4.3 GB of third-party imagery and
lives outside the repository. What is committed here is small, public-domain
derived imagery, so the example notebook and the published page draw on real
Mercury terrain on any machine.

| file | ground | pixels | resolution |
|---|---|---|---|
{rows}

Cut {cut_utc} from `{source}` with `scripts/cut_basemap.py --cog <source>`
(resampling: {resampling}). `provenance.json` carries the exact windows.

The zoom windows are at the mosaic's native 166 m. The track window is
decimated: it covers 392 km, which the page renders at ~1000 px anyway. Re-run
with `--max-px 2400` for the native track tile.
"""


class BasemapError(RuntimeError):
    """The source is missing, or a window cannot be cut from it."""


def find_cog(explicit: Path | None = None) -> Path | None:
    """The global mosaic, wherever this machine keeps it.

    ``--cog`` wins; then ``$MASCS_BASMAP``. Nothing is hard-coded: 4.3 GB of
    third-party imagery has no business being a default in code. Returns None
    when there is none, so the caller can report rather than crash.
    """
    for candidate in (explicit, os.environ.get(COG_ENV)):
        if not candidate:
            continue
        p = Path(candidate).expanduser()
        if not p.is_file():
            raise BasemapError(f"no basemap at {p}")
        return p
    return None


@dataclass
class Window:
    """A named lon/lat window to cut, and what came out of cutting it."""

    name: str
    box: tuple[float, float, float, float]        # west, south, east, north (deg)
    max_px: int = 1024
    path: Path | None = None
    width_px: int = 0
    height_px: int = 0
    res_m: float = 0.0
    nodata_px: float = 0.0

    @property
    def span_km(self) -> tuple[float, float]:
        """(east-west, north-south) extent in km at the window's mean latitude."""
        lat = (self.box[1] + self.box[3]) / 2
        return (abs(self.box[2] - self.box[0]) * DEG_KM * np.cos(np.radians(lat)),
                abs(self.box[3] - self.box[1]) * DEG_KM)

    @staticmethod
    def native_res_m(src) -> float:
        """The mosaic's own pixel size in metres at the equator (~166 m)."""
        return abs(src.transform.a) * DEG_KM * 1000.0

    def out_shape(self, src) -> tuple[int, int]:
        """Output (height, width): never finer than the mosaic, never over max_px."""
        w, h = self.span_km
        res_km = self.native_res_m(src) / 1000.0
        px_w = max(1, int(round(w / res_km)))
        px_h = max(1, int(round(h / res_km)))
        scale = min(1.0, self.max_px / max(px_w, px_h))
        return (max(1, int(round(px_h * scale))), max(1, int(round(px_w * scale))))


@dataclass
class CutSet:
    """What one run produced, ready to serialise into provenance.json."""

    cog: str
    tile_dir: Path
    credit: str = CREDIT
    cut_utc: str = ""
    resampling: str = "average"
    windows: list[Window] = field(default_factory=list)

    def provenance(self) -> dict:
        return {
            "credit": self.credit,
            # the basename, not the path: this JSON is committed, and the source is
            # a 4.3 GB file that lives wherever each machine puts it
            "source": Path(self.cog).name,
            "cut_utc": self.cut_utc,
            "resampling": self.resampling,
            "note": ("derived cutouts, not the source mosaic; the source is read-only "
                     "and lives outside the repository. Regenerate with "
                     "scripts/cut_basemap.py"),
            "grid": "equirectangular, degrees, east-positive -180..180, nodata 0",
            "windows": [
                {**asdict(w), "box_wsen": [round(v, 5) for v in w.box],
                 "span_km": [round(v, 2) for v in w.span_km],
                 "res_m": round(w.res_m, 1), "path": Path(w.path).name if w.path else None}
                for w in self.windows],
        }


def granule_windows(granule: Path, rows: tuple[int, ...] = (0, 200, 420),
                    pad_deg: float = 0.25, row_half_deg: float = 0.35,
                    max_px: int = 1024) -> list[Window]:
    """The windows the example notebook draws on.

    One over the whole granule track (the overview figure) plus one per zoom
    row, wide enough that the terrain reads as context: a footprint of a few km
    is only ~14 pixels of a 166 m mosaic, so a box the size of the footprint
    alone would be a blur.
    """
    from osgeo import ogr        # local import: only this recipe needs GDAL

    ogr.DontUseExceptions()
    ds = ogr.Open(str(granule))
    if ds is None:
        raise BasemapError(f"GDAL cannot open {granule}")
    layer = ds.GetLayer()
    lat = np.array([f.GetField("TARGET_LATITUDE_SET") for f in layer], dtype=float)
    lon = np.array([f.GetField("TARGET_LONGITUDE_SET") for f in layer], dtype=float)
    if lat.size == 0:
        raise BasemapError(f"{granule} has no TARGET_*_SET columns")

    out = [Window("granule_track",
                  (float(lon.min()) - pad_deg, float(lat.min()) - pad_deg,
                   float(lon.max()) + pad_deg, float(lat.max()) + pad_deg),
                  max_px=max_px)]
    for pid in rows:
        if not 0 <= pid < len(lat):
            raise BasemapError(f"row {pid} is not in a {len(lat)}-row granule")
        lon0, lat0 = float(lon[pid][0]), float(lat[pid][0])
        out.append(Window(f"row_{pid}",
                          (lon0 - row_half_deg, lat0 - row_half_deg,
                           lon0 + row_half_deg, lat0 + row_half_deg),
                          max_px=max_px))
    return out


def cut(cog: Path, windows: list[Window], out_dir: Path,
        resampling: str = "average") -> CutSet:
    """Write one GeoTIFF per window and return the provenance of the set."""
    if not cog.is_file():
        raise BasemapError(f"no basemap at {cog}")
    set_ = CutSet(cog=str(cog), tile_dir=out_dir, resampling=resampling,
                  cut_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"))
    out_dir.mkdir(parents=True, exist_ok=True)

    with rasterio.open(cog) as src:
        nodata = src.nodata if src.nodata is not None else 0
        for w in windows:
            west, south, east, north = w.box
            if east <= west or north <= south:
                raise BasemapError(f"{w.name}: empty window {w.box}")
            win = from_bounds(west, south, east, north, transform=src.transform)
            if win.width < 1 or win.height < 1:
                raise BasemapError(f"{w.name}: window {w.box} is sub-pixel in {cog}")
            rows, cols = w.out_shape(src)
            data = src.read(1, window=win, out_shape=(rows, cols),
                            resampling=getattr(Resampling, resampling)).astype("uint8")
            w.path = out_dir / f"{w.name}.tif"
            with rasterio.open(w.path, "w", driver="COG", width=cols, height=rows,
                               count=1, dtype="uint8", crs=src.crs, nodata=nodata,
                               transform=from_origin(west, north, (east - west) / cols,
                                                     (north - south) / rows),
                               compress="DEFLATE") as dst:
                dst.write(data, 1)
            w.width_px, w.height_px = cols, rows
            ew, ns = w.span_km
            w.res_m = (ew * 1000 / cols + ns * 1000 / rows) / 2
            w.nodata_px = float((data == nodata).mean())
            set_.windows.append(w)

    (out_dir / "provenance.json").write_text(json.dumps(set_.provenance(), indent=2))
    (out_dir / "README.md").write_text(README_TMPL.format(
        credit=CREDIT, source=Path(set_.cog).name, cut_utc=set_.cut_utc,
        resampling=set_.resampling,
        rows="\n".join(
            f"| `{w.name}.tif` | {w.span_km[0]:.0f} x {w.span_km[1]:.0f} km "
            f"| {w.width_px} x {w.height_px} px | {w.res_m:.0f} m |"
            for w in set_.windows)))
    return set_


def load(name: str, tile_dir: Path = TILE_DIR):
    """A cutout as ``(float array in 0..1, NaN at nodata, (west, east, south, north))``.

    None when the tile is not there, so a figure can say so instead of failing.
    Ready for ``ax.imshow(data, extent=extent, cmap="gray", vmin=0, vmax=1)``.
    """
    path = Path(tile_dir) / f"{name}.tif"
    if not path.is_file():
        return None
    with rasterio.open(path) as src:
        data = src.read(1).astype(float)
        nodata = src.nodata if src.nodata is not None else 0
        b = src.bounds
    data[data == nodata] = np.nan
    return data / 255.0, (b.left, b.right, b.bottom, b.top)


def describe(name: str, tile_dir: Path = TILE_DIR) -> str:
    """One line of provenance for a cutout, for the notebook to print."""
    prov = Path(tile_dir) / "provenance.json"
    if not prov.is_file():
        return f"{name}: no provenance.json in {tile_dir}"
    doc = json.loads(prov.read_text())
    for w in doc["windows"]:
        if w["name"] == name:
            box = ", ".join("%.3f" % v for v in w["box_wsen"])
            return (f"{name}: {w['width_px']}x{w['height_px']} px at {w['res_m']:.0f} m/px, "
                    f"box W/S/E/N {box}, from {Path(doc['source']).name}")
    return f"{name}: not in provenance.json"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="cut_basemap.py",
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--cog", type=Path, default=None,
                   help=f"the global MDIS basemap COG, or ${COG_ENV}; read-only, "
                        "outside the repository (required unless --dry-run)")
    p.add_argument("--granule", type=Path, default=DEFAULT_GRANULE,
                   help="PDS4 label whose TARGET_*_SET defines the windows "
                        "(default: the bundled granule)")
    p.add_argument("--rows", type=int, nargs="+", default=[0, 200, 420],
                   help="granule rows to cut a zoom window around, besides the whole "
                        "track (default: 0 200 420)")
    p.add_argument("--out", type=Path, default=TILE_DIR,
                   help="where to write the cutouts and provenance.json (default: "
                        "data/processed/mdis_basemap)")
    p.add_argument("--pad-deg", type=float, default=0.25,
                   help="padding around the granule-track window, degrees (default: 0.25)")
    p.add_argument("--row-half-deg", type=float, default=0.35,
                   help="half width of a zoom window, degrees (default: 0.35)")
    p.add_argument("--max-px", type=int, default=1024,
                   help="cap the longest output side; never finer than the mosaic's "
                        "own 166 m pixels (default: 1024)")
    p.add_argument("--resampling", default="average",
                   help="GDAL resampling when decimating (default: average)")
    p.add_argument("--dry-run", action="store_true", help="report the windows, write nothing")
    args = p.parse_args(argv)

    try:
        cog = find_cog(args.cog)
        windows = granule_windows(args.granule, tuple(args.rows), args.pad_deg,
                                  args.row_half_deg, args.max_px)
        if args.dry_run:                      # the windows come from the granule alone
            set_ = CutSet(cog=str(cog) if cog else "(no source given)", tile_dir=args.out,
                          resampling=args.resampling)
            set_.windows = windows
        else:
            if cog is None:
                raise BasemapError(f"no source given: pass --cog or set ${COG_ENV}")
            set_ = cut(cog, windows, args.out, args.resampling)
    except BasemapError as exc:
        print(f"cut-basemap: {exc}")
        return 1

    for w in set_.windows:
        ew, ns = w.span_km
        state = "would cut" if args.dry_run else (
            f"{w.width_px}x{w.height_px} px, {w.res_m:.0f} m/px, "
            f"{w.nodata_px * 100:.1f}% nodata -> {w.path}")
        print(f"  {w.name:<15} {ew:7.1f} x {ns:6.1f} km   {state}")
    if not args.dry_run:
        print(f"wrote {len(set_.windows)} cutouts and provenance.json in {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
