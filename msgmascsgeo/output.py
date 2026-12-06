"""GeoParquet chunk store (ADR-006).

One parquet file per chunk, read back as one ``pyarrow.dataset``: a run that
dies at chunk 900 of 4000 keeps 899 chunks of good output, and a reader that
wants only local time touches only those columns.

Every dataset carries provenance in the parquet schema metadata: git commit,
config serialisation, field list, spiceypy and package versions (the ADR-004
config's ``to_provenance()`` is the source). A dataset written with the
ELLIPSOID surface therefore *says so* when read back.

The geometry column is WKB with a declared CRS in metadata; scalar ``tarlon``/
``tarlat`` centre columns sit beside it for ADR-011's smoke-test contract.
Column projection means reading scalars never deserialises geometries — a
test asserts it.
"""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.dataset as ds

from . import __version__

__all__ = ['PROVENANCE_KEY', 'CRS_KEY', 'write_chunk', 'open_dataset',
           'read_columns', 'merge_chunks', 'provenance_of']

PROVENANCE_KEY = b'msgmascsgeo.provenance'
CRS_KEY = b'msgmascsgeo.crs'
#: planetocentric east longitude on the target body; not an Earth CRS
CRS_NOTE = 'planetocentric east longitude (IAU_MERCURY), degrees, lon in (-180, 180]'


def write_chunk(chunk_dir: Path, name: str, table: pa.Table,
                provenance: dict) -> Path:
    """Write one chunk file, provenance in the schema metadata. Overwrites."""
    chunk_dir = Path(chunk_dir)
    chunk_dir.mkdir(parents=True, exist_ok=True)
    merged = dict(table.schema.metadata or {})
    merged[PROVENANCE_KEY] = json.dumps(provenance).encode()
    merged[CRS_KEY] = CRS_NOTE.encode()
    path = chunk_dir / f'{name}.parquet'
    pq.write_table(table.replace_schema_metadata(merged), path)
    return path


def open_dataset(chunk_dir: Path) -> ds.Dataset:
    """The chunk directory as one dataset: all chunks, all columns.

    Top-level parquet files only — never subdirectories, so a merged copy
    written under the chunk directory cannot leak back into a re-merge.
    """
    chunk_dir = Path(chunk_dir)
    files = sorted(str(p) for p in chunk_dir.glob('*.parquet'))
    if not files:
        raise FileNotFoundError(f'no parquet chunks in {chunk_dir}')
    return ds.dataset(files, format='parquet')


def read_columns(chunk_dir: Path, columns: list[str]) -> pa.Table:
    """Projected read: only the named columns are deserialised.

    Reading ``local_time`` columns without the geometry column costs nothing
    in geometry decode — the property ADR-006 demands a test for.
    """
    return open_dataset(chunk_dir).to_table(columns=columns)


def merge_chunks(chunk_dir: Path, out_path: Path) -> Path:
    """Concatenate every chunk into one parquet file. Idempotent and
    non-destructive: chunk files stay; re-running rewrites the same merged
    file from them."""
    dataset = open_dataset(chunk_dir)
    table = dataset.to_table().sort_by([('pid', 'ascending')])
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    prov = provenance_of(dataset)
    if prov:
        merged = dict(table.schema.metadata or {})
        merged[PROVENANCE_KEY] = json.dumps(prov).encode()
        table = table.replace_schema_metadata(merged)
    pq.write_table(table, out_path)
    return out_path


def provenance_of(dataset: ds.Dataset) -> dict | None:
    """The provenance a chunk directory was written with, or None.

    Surfaces the surface method: a dataset computed on the ellipsoid reports
    it here (ADR-004's provenance contract, read side).
    """
    meta = dataset.schema.metadata or {}
    raw = meta.get(PROVENANCE_KEY)
    return json.loads(raw) if raw else None
