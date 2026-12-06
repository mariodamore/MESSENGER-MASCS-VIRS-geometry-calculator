"""ADR-011 verification, kernel-free: the times readers, the output writers,
the antimeridian split, and the CLI's argument surface. The end-to-end run
with real kernels stays a Tier-2 check (the ADR records it deferred to a
machine with the kernel tree)."""
import json

import numpy as np
import pandas as pd
import pytest

from msgmascsgeo.geometry import (read_times, times_to_et, write_output,
                                  split_antimeridian)


# ------------------------------------------------------------- read_times

def test_read_times_csv_and_parquet(tmp_path):
    df = pd.DataFrame({'et': [1.0, 2.0], 'pid': [0, 1]})
    df.to_csv(tmp_path / 't.csv', index=False)
    df.to_parquet(tmp_path / 't.parquet', index=False)
    assert read_times(tmp_path / 't.csv')['et'].tolist() == [1.0, 2.0]
    assert read_times(tmp_path / 't.parquet')['et'].tolist() == [1.0, 2.0]


def test_read_times_txt_skips_comments(tmp_path):
    (tmp_path / 't.txt').write_text('# comment\n\n100.5\n101.0\n')
    assert read_times(tmp_path / 't.txt')['raw_time'].tolist() == ['100.5', '101.0']


def test_read_times_rejects_unknown_format(tmp_path):
    with pytest.raises(ValueError, match='unsupported times format'):
        read_times(tmp_path / 't.xlsx')


def test_times_to_et_needs_known_columns(tmp_path):
    with pytest.raises(ValueError, match='et.*or MASCS'):
        times_to_et(pd.DataFrame({'what': [1]}))


# ------------------------------------------------------------ antimeridian

def test_split_antimeridian_splits_wrapping_ring():
    # a ring crossing 180: 179 -> -179 is the seam
    ring = np.array([[179.0, 0.0], [-179.0, 1.0], [-179.0, -1.0], [179.0, -0.5]])
    parts = split_antimeridian(ring)
    assert len(parts) == 2
    for part in parts:
        assert np.ptp(part[:, 0]) <= 180
        assert part[:, 0].max() <= 180 and part[:, 0].min() >= -180


def test_split_antimeridian_keeps_normal_ring_whole():
    ring = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]])
    parts = split_antimeridian(ring)
    assert len(parts) == 1
    assert np.allclose(parts[0], ring)


# --------------------------------------------------------------- output

def _rows():
    return pd.DataFrame({
        'pid': [0, 1], 'et': [1.0, 2.0], 'hit': [True, True],
        'tarlon': [0.0, 179.9], 'tarlat': [0.0, 0.1],
    })


def test_write_output_csv_parquet(tmp_path):
    assert write_output(_rows(), tmp_path / 'o.csv').exists()
    assert write_output(_rows(), tmp_path / 'o.parquet').exists()
    assert pd.read_parquet(tmp_path / 'o.parquet')['hit'].tolist() == [True, True]


def test_write_output_json_carries_provenance(tmp_path):
    write_output(_rows(), tmp_path / 'o.json', provenance={'k': 'v'})
    doc = json.loads((tmp_path / 'o.json').read_text())
    assert doc['provenance'] == {'k': 'v'}
    assert len(doc['rows']) == 2


def test_write_output_rejects_unknown_extension(tmp_path):
    with pytest.raises(ValueError, match='unsupported output format'):
        write_output(_rows(), tmp_path / 'o.xlsx')


# ------------------------------------------------------------------- cli

def test_compute_help_lists_contract_flags(capsys):
    from msgmascsgeo.cli import build_parser
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(['compute', '--help'])
    assert exc.value.code == 0
    assert '--fields' in capsys.readouterr().out


def test_compute_replay_prints_recorded_argv(tmp_path, capsys):
    manifest = {'command': ['msgmascsgeo', 'compute', '--times', 't.csv'],
                'cli': {}}
    p = tmp_path / 'run.manifest.json'
    p.write_text(json.dumps(manifest))
    from msgmascsgeo.cli import build_parser
    args = build_parser().parse_args(['compute', '--times', str(p),
                                      '--metakernel', 'm', '--output', 'o',
                                      '--replay'])
    rc = args.func(args)
    assert rc == 0
    assert '--times t.csv' in capsys.readouterr().out


def test_compute_replay_missing_manifest_fails_cleanly(tmp_path, capsys):
    from msgmascsgeo.cli import build_parser
    args = build_parser().parse_args(['compute', '--times', str(tmp_path / 'no.json'),
                                      '--metakernel', 'm', '--output', 'o',
                                      '--replay'])
    assert args.func(args) == 1
