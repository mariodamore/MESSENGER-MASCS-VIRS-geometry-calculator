"""ADR-006 verification: the GeoParquet chunk store, kernel-free."""
import json

import numpy as np
import pyarrow as pa
import pytest

from msgmascsgeo.output import (PROVENANCE_KEY, CRS_KEY, write_chunk,
                                open_dataset, read_columns, merge_chunks,
                                provenance_of)


def _table(n=5):
    return pa.table({
        'pid': pa.array(range(n), type=pa.int64()),
        'tarlon': pa.array(np.linspace(-1.0, 1.0, n)),
        'tarlat': pa.array(np.linspace(0.0, 2.0, n)),
        'ltime_h': pa.array(np.linspace(8.0, 16.0, n)),
        # geometry stands in as plain binary WKB here; the store is
        # column-typed and does not care
        'geometry': pa.array([b'wkb%d' % i for i in range(n)],
                             type=pa.binary()),
    })


PROV = {'surface_method': 'ELLIPSOID', 'purpose': 'reproduction',
        'spiceypy_version': 'test', 'package_version': 'test'}


def test_chunk_carries_provenance_in_schema(tmp_path):
    path = write_chunk(tmp_path, 'chunk_0000-0004', _table(), PROV)
    meta = pa.parquet.read_schema(path).metadata
    assert json.loads(meta[PROVENANCE_KEY])['purpose'] == 'reproduction'
    assert b'planetocentric' in meta[CRS_KEY]


def test_provenance_surfaces_ellipsoid_on_read(tmp_path):
    write_chunk(tmp_path, 'c0', _table(), PROV)
    prov = provenance_of(open_dataset(tmp_path))
    assert prov['surface_method'] == 'ELLIPSOID'


def test_projected_read_skips_geometry(tmp_path):
    write_chunk(tmp_path, 'c0', _table(), PROV)
    tbl = read_columns(tmp_path, ['pid', 'ltime_h'])
    assert tbl.column_names == ['pid', 'ltime_h']
    assert tbl.num_rows == 5


def test_rerun_chunk_overwrites_no_duplicates(tmp_path):
    write_chunk(tmp_path, 'c0', _table(), PROV)
    write_chunk(tmp_path, 'c0', _table(), PROV)   # same chunk, re-run
    assert len(list(tmp_path.glob('*.parquet'))) == 1


def test_merge_is_idempotent_and_sorted(tmp_path):
    for i in (2, 0, 1):
        write_chunk(tmp_path, f'chunk_{i}', _table(3), PROV)
    out = tmp_path / 'merged' / 'all.parquet'
    merge_chunks(tmp_path, out)
    first = pa.parquet.read_table(out).column('pid').to_pylist()
    assert first == sorted(first)
    merge_chunks(tmp_path, out)                    # re-run: same content
    assert pa.parquet.read_table(out).column('pid').to_pylist() == first
    # chunks are untouched by the merge
    assert len(list(tmp_path.glob('chunk_*.parquet'))) == 3


def test_merge_carries_provenance(tmp_path):
    write_chunk(tmp_path, 'c0', _table(), PROV)
    out = merge_chunks(tmp_path, tmp_path / 'm.parquet')
    meta = pa.parquet.read_schema(out).metadata
    assert json.loads(meta[PROVENANCE_KEY])['surface_method'] == 'ELLIPSOID'
