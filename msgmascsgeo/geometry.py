"""Batch geometry from timestamps and kernels (ADR-011).

``read_times()`` accepts the formats ``compute --times`` promises: csv, parquet,
plain one-column txt (ET or UTC per line), or a MASCS ``.lbl`` directly — the
``time-extract`` output feeds in unchanged. ``write_output()`` follows the
``--output`` extension among csv/parquet/json/geojson; geojson splits every
footprint polygon crossing the antimeridian at ±180, because a polygon that
wraps renders as the whole world in every GIS.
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
               .iter_records(label, ['SPECTRUM_MET', 'SPECTRUM_SUBSECONDS'])]
    return pd.DataFrame({
        'SPECTRUM_MET': [float(r['SPECTRUM_MET']) for r in records],
        'SPECTRUM_SUBSECONDS': [float(r['SPECTRUM_SUBSECONDS']) for r in records],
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

    ``coords`` is (n, 2) lon/lat. Consecutive points jumping more than 180
    degrees in longitude mark the crossing; longitudes are then unwrapped to
    (180, 360] on the east side and folded back to (-180, 180].
    """
    if len(coords) < 3:
        return [coords]
    lon = coords[:, 0]
    if np.ptp(lon) <= 180:
        return [coords]
    # unwrap flips -179 to +181. Each crossing in the folded input toggles
    # sides, so points between crossing k and k+1 are one ring; the ring the
    # seam opens (the first and last pieces join across the ring's wrap) is
    # stitched back together first.
    unwrapped = np.degrees(np.unwrap(np.radians(lon)))
    crossed = np.abs(lon[1:] - lon[:-1]) > 180          # seam in the input
    pieces, current = [], [0]
    for i in range(1, len(coords)):
        if crossed[i - 1]:
            pieces.append(current)
            current = []
        current.append(i)
    pieces.append(current)
    if len(pieces) > 1:
        pieces[0] = pieces[-1] + pieces[0]              # wrap-around stitch
        pieces = pieces[:-1]
    out = []
    for piece in pieces:
        ring = coords[piece].copy().astype(float)
        ring[:, 0] = unwrapped[piece]
        ring[:, 0] = np.where(ring[:, 0] > 180, ring[:, 0] - 360, ring[:, 0])
        out.append(ring)
    return out


def write_output(rows: pd.DataFrame, out_path: Path,
                 provenance: dict | None = None) -> Path:
    """One geometry row per input timestamp, in the format the extension names.

    csv/parquet carry the plain columns; json is a record list; geojson adds
    point geometries from tarlon/tarlat with antimeridian-split polygons when
    footprint corners are present.
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    suffix = out_path.suffix.lower()
    if suffix == '.csv':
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
                         'csv, parquet, json or geojson')
    return out_path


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
