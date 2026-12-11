"""Batch geometry from timestamps and kernels (ADR-011).

``read_times()`` accepts the formats ``compute --times`` promises: csv, parquet,
plain one-column txt (ET or UTC per line), or a MASCS ``.lbl`` directly — the
``time-extract`` output feeds in unchanged. ``write_output()`` follows the ``--output`` extension among csv/parquet/json/
geojson/.geo.parquet; geojson and GeoParquet split every footprint polygon
crossing the antimeridian at ±180, because a polygon that wraps renders as the
whole world in every GIS. The GeoParquet spelling is ``.geo.parquet`` (with
``.geoparquet``/``.gpq`` accepted): tools that read a ``.parquet`` with geo
inside, QGIS among them, do not know the ``.geoparquet`` extension.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .input import read_pds
from .pds import read_label

__all__ = ['read_times', 'write_output', 'split_antimeridian']


def read_times(path: Path, label_dir: Path | None = None) -> pd.DataFrame:
    """Timestamps as a DataFrame with an ``et`` column (or the MASCS columns
    ``compute`` can convert with the loaded SCLK). ``label_dir`` names an
    extra search root for the label's ^STRUCTURE file, for archives that
    store .fmt files centrally."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == '.parquet':
        return pd.read_parquet(path)
    if suffix == '.csv':
        return pd.read_csv(path)
    if suffix == '.lbl':
        return _times_from_lbl(path, label_dir)
    if suffix in ('.txt', '.dat'):
        return _times_from_txt(path)
    raise ValueError(f'unsupported times format {suffix!r} for {path.name}; '
                     'use csv, parquet, txt or a MASCS .lbl')


def _times_from_lbl(path: Path, label_dir: Path | None = None) -> pd.DataFrame:
    """One row per spectrum of a MASCS product: ET needs the loaded SCLK, so
    this path requires the pool to be furnished already."""
    label = read_label(path, label_dir)
    records = [r for r in
               __import__('msgmascsgeo.pds', fromlist=['iter_records'])
               .iter_records(label, ['SPECTRUM_MET', 'SPECTRUM_SUBSECONDS',
                                     'INT_TIME'])]
    return pd.DataFrame({
        'SPECTRUM_MET': [float(r['SPECTRUM_MET']) for r in records],
        'SPECTRUM_SUBSECONDS': [float(r['SPECTRUM_SUBSECONDS']) for r in records],
        'INT_TIME': [float(r['INT_TIME']) for r in records],
    })


def _times_from_txt(path: Path) -> pd.DataFrame:
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line and not line.startswith('#'):
            rows.append(line)
    return pd.DataFrame({'raw_time': rows})


def times_to_et(times: pd.DataFrame) -> np.ndarray:
    """ET per row: an ``et`` column wins; MASCS MET columns convert through
    ``spectrum_et()`` (pool must hold the SCLK); anything else is an error."""
    if 'et' in times.columns:
        return times['et'].to_numpy(dtype=float)
    if {'SPECTRUM_MET', 'SPECTRUM_SUBSECONDS'} <= set(times.columns):
        from .spicefuncs import spectrum_et
        partition = 1
        return np.array([spectrum_et(m, s, partition=partition)
                         for m, s in zip(times['SPECTRUM_MET'],
                                         times['SPECTRUM_SUBSECONDS'])])
    raise ValueError('times need an "et" column or MASCS SPECTRUM_MET/'
                     'SPECTRUM_SUBSECONDS; columns present: '
                     + ', '.join(times.columns))


# ------------------------------------------------------------- output

def split_antimeridian(coords: np.ndarray) -> list[np.ndarray]:
    """Split a lon/lat ring at the ±180 seam into one ring per side.

    ``coords`` is (n, 2) lon/lat. Longitudes are first folded into the
    −180/+180 convention (SPICE ``recgeo`` already returns that for
    IAU_MERCURY; a 0/360 input folds cleanly, so the seam is always at
    ±180, never at 0). Consecutive points jumping more than 180 degrees in
    longitude mark a crossing; each crossing is interpolated at the seam and
    the inserted point closes both pieces, so even a footprint of a fraction
    of a degree splits into two valid (3+ point) rings instead of degenerate
    two-point slivers.
    """
    if len(coords) < 3:
        return [coords]
    coords = np.asarray(coords, dtype=float).copy()
    coords[:, 0] = (coords[:, 0] + 180.0) % 360.0 - 180.0   # fold to ±180
    lon = coords[:, 0]
    if np.ptp(lon) <= 180:
        return [coords]

    n = len(coords)
    # crossing[i] = seam between point i and i+1 (cyclic over the ring).
    # Rotate so the ring starts just after a crossing: the wrap (n-1 -> 0)
    # is then itself a crossing, and one linear pass closes every piece.
    crossed = np.abs(np.roll(lon, -1) - lon) > 180
    start = int(np.argmax(crossed)) + 1
    coords = np.roll(coords, -start, axis=0)
    lon = coords[:, 0]
    crossed = np.abs(np.roll(lon, -1) - lon) > 180

    def _seam(a, b):
        """Seam point between a and b: lon = ±180 on a's side, lat interpolated."""
        f = (180.0 - abs(a[0])) / (abs(b[0] - a[0]))
        return np.array([180.0 if a[0] >= 0 else -180.0,
                         a[1] + f * (b[1] - a[1])])

    # the wrap is a crossing: piece 1 opens at the seam on the opposite side
    # of coords[n-1]
    seam = _seam(coords[n - 1], coords[0])
    pieces, current = [], [np.array([-180.0 if coords[n - 1][0] >= 0 else 180.0,
                                     seam[1]])]
    for i in range(n):
        current.append(coords[i])
        if crossed[i]:
            seam = _seam(coords[i], coords[(i + 1) % n])
            # close this piece at the seam on its own side, open the next on
            # the opposite side: a piece never spans both +180 and -180, or
            # its longitude span reads 360
            current.append(np.array([180.0 if coords[i][0] >= 0 else -180.0,
                                     seam[1]]))
            pieces.append(current)
            current = [np.array([-180.0 if coords[i][0] >= 0 else 180.0,
                                 seam[1]])]
    # `current` is the stub opening of piece 1 (already started above): drop
    return [np.asarray(p) for p in pieces if len(p) >= 3] or [coords]


def write_output(rows: pd.DataFrame, out_path: Path,
                 provenance: dict | None = None) -> Path:
    """One geometry row per input timestamp, in the format the extension names.

    csv/parquet carry the plain columns; json is a record list; geojson and
    geoparquet add point geometries from tarlon/tarlat with antimeridian-split
    polygons when footprint corners are present (geoparquet: the footprint
    polygon is the primary geometry, provenance rides in the parquet metadata).
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    suffix = out_path.suffix.lower()
    name = out_path.name.lower()
    # .geo.parquet is the GeoParquet spelling tools actually open (QGIS reads
    # a .parquet with geo inside; it does not know .geoparquet), so it is
    # checked before the plain .parquet branch -- the compound suffix would
    # otherwise read as '.parquet' and silently write a geometry-less table.
    if name.endswith(('.geo.parquet', '.geoparquet')) or suffix == '.gpq':
        _write_geoparquet(rows, out_path, provenance)
    elif suffix == '.csv':
        rows.to_csv(out_path, index=False)
    elif suffix == '.parquet':
        rows.to_parquet(out_path, index=False)
    elif suffix == '.json':
        out_path.write_text(json.dumps(
            {'provenance': provenance, 'rows': rows.to_dict(orient='records')},
            default=str, indent=1))
    elif suffix == '.geojson':
        _write_geojson(rows, out_path, provenance)
    else:
        raise ValueError(f'unsupported output format {suffix!r}; use '
                         'csv, parquet, json, geojson or .geo.parquet')
    return out_path


def _row_geometry(row) -> list[np.ndarray] | None:
    """The footprint ring(s) of one output row, or None when absent.

    Preference order: the modelled swept FOV polygon (``fov_polygon``, the
    full circular iFOV unioned over the integration — the project's purpose,
    see 00_PHILOSOPHY.md), then the delivered-representation diamond
    (centre + corners). Rings crossing the antimeridian are split at ±180
    (same rule as the geojson writer).
    """
    fov = row.get('fov_polygon')
    if fov is not None and not (isinstance(fov, float) and pd.isna(fov)):
        try:
            pts = np.asarray(fov, dtype=float)
        except (TypeError, ValueError):
            pts = None
        if pts is not None and pts.ndim == 2 and len(pts) >= 3:
            return split_antimeridian(pts)

    corners = row.get('footprint_corners')
    if corners is None or (isinstance(corners, float) and pd.isna(corners)):
        return None
    try:
        pts = np.asarray([
            np.asarray(c, dtype=float) for c in corners
            if c is not None and np.asarray(c, dtype=float).size == 2])
    except (TypeError, ValueError):
        return None
    if len(pts) < 3:
        return None
    centre = row.get('footprint_centre')
    if centre is not None and np.asarray(centre, dtype=float).size == 2:
        pts = np.vstack([np.asarray(centre, dtype=float), pts])
    return split_antimeridian(pts)


def _write_geoparquet(rows: pd.DataFrame, out_path: Path, provenance) -> None:
    """GeoParquet with the footprint as the primary geometry.

    Column layout: every plain column except the corner vectors, plus one
    WKB ``geometry`` column. Provenance and the CRS note ride in the parquet
    schema metadata (same keys the chunk store uses), so a file survives
    round-trips through pandas without losing where it came from.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq
    from .output import PROVENANCE_KEY, CRS_KEY

    try:
        import shapely
        from shapely.geometry import Polygon, MultiPolygon, Point
    except ImportError as exc:      # pragma: no cover - optional dependency
        raise ValueError('.geoparquet needs shapely (pip install shapely) '
                         f'or use .parquet: {exc}') from exc

    geoms = []
    for _, row in rows.iterrows():
        rings = _row_geometry(row)
        if rings is None:
            # no footprint: fall back to the centre point, or null
            lon, lat = row.get('tarlon'), row.get('tarlat')
            if lon is None or pd.isna(lon) or pd.isna(row.get('tarlat')):
                geoms.append(None)
                continue
            geoms.append(Point(float(lon), float(row['tarlat'])))
            continue
        polys = [Polygon(ring) for ring in rings if len(ring) >= 3]
        if not polys:
            geoms.append(None)
        elif len(polys) == 1:
            geoms.append(polys[0])
        else:
            geoms.append(MultiPolygon(polys))

    out = rows.drop(columns=[c for c in ('footprint_centre', 'footprint_corners',
                                         'fov_polygon')
                             if c in rows.columns]).copy()
    out['geometry'] = [None if g is None else shapely.to_wkb(g) for g in geoms]
    gdf_columns = [c for c in out.columns if c != 'geometry'] + ['geometry']
    out = out[gdf_columns]

    table = pa.Table.from_pandas(out, preserve_index=False)
    merged = dict(table.schema.metadata or {})
    if provenance:
        merged[PROVENANCE_KEY] = json.dumps(provenance).encode()
    merged[CRS_KEY] = (b'lon/lat planetocentric east-positive (IAU_MERCURY, '
                       b'WKT CRS none: degrees, not projected)')
    pq.write_table(table.replace_schema_metadata(merged), out_path)


def _write_geojson(rows: pd.DataFrame, out_path: Path, provenance) -> None:
    features = []
    for _, row in rows.iterrows():
        props = {k: (None if pd.isna(v) else v.item() if hasattr(v, 'item') else v)
                 for k, v in row.items() if k != 'geometry'}
        if row.get('geometry') is not None and not (isinstance(row.get('geometry'), float) and pd.isna(row['geometry'])):
            coords = np.asarray(row['geometry'])
            polys = split_antimeridian(coords) if coords.ndim == 2 else [coords]
            geom = {'type': 'MultiPolygon',
                    'coordinates': [[poly.tolist() + [poly[0].tolist()]]
                                    for poly in polys if len(poly) >= 3]}
        else:
            geom = None
        features.append({'type': 'Feature',
                         'properties': props,
                         'geometry': geom})
    out_path.write_text(json.dumps(
        {'type': 'FeatureCollection',
         'provenance': provenance,
         'features': features}, default=str))
