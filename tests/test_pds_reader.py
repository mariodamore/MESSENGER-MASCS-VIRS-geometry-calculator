"""Tier-1 (kernel-free) tests for the PDS3 reader and the ADR-012 commands.

Runs anywhere: no SPICE kernel, no data volume. The synthetic labels are built
into tmp_path from a minimal template; the one real-volume behaviour exercised
(the bad-START_BYTE guard) is simulated by corrupting the structure file.
"""

from __future__ import annotations

import json
import struct

import pytest

from msgmascsgeo.pds import (
    Column,
    PdsFormatError,
    iter_records,
    read_label,
)

# --------------------------------------------------------------------------
# a minimal, valid two-column PDS product: 8-byte records, one uint2 + one char

FMT = """OBJECT        = COLUMN
  NAME           = SPECTRUM_MET
  DATA_TYPE      = MSB_UNSIGNED_INTEGER
  START_BYTE     = 1
  BYTES          = 4
END_OBJECT    = COLUMN
OBJECT        = COLUMN
  NAME           = SPECTRUM_SUBSECONDS
  DATA_TYPE      = MSB_UNSIGNED_INTEGER
  START_BYTE     = 5
  BYTES          = 2
END_OBJECT    = COLUMN
OBJECT        = COLUMN
  NAME           = SPECTRUM_UTC_TIME
  DATA_TYPE      = CHARACTER
  START_BYTE     = 7
  BYTES          = 2
END_OBJECT    = COLUMN
"""

LBL = """PDS_VERSION_ID = "PDS3"
RECORD_TYPE    = FIXED_LENGTH
RECORD_BYTES   = 8
^TABLE         = "{data}"
^STRUCTURE     = "{structure}"
OBJECT         = TABLE
  ROWS         = {rows}
  ROW_BYTES    = 8
END_OBJECT     = TABLE
END
"""


def _make_product(directory, name="test", rows=3, fmt="VIRSVD.FMT",
                  corrupt=False):
    """Write label + structure + data; return the label path."""
    directory.mkdir(parents=True, exist_ok=True)
    records = [(100 + i, i * 5 % 1000, f"{i:02d}") for i in range(rows)]
    # exactly 8 bytes: uint4 + uint2 + char[2], no padding
    blob = b"".join(
        met.to_bytes(4, "big") + sub.to_bytes(2, "big") + utc.encode()
        for met, sub, utc in records
    )
    (directory / f"{name}.dat").write_bytes(blob)
    fmt_text = FMT.replace("START_BYTE     = 7", "START_BYTE     = 7" if not corrupt
                           else "START_BYTE     = 70")
    (directory / fmt).write_text(fmt_text)
    (directory / f"{name}.lbl").write_text(
        LBL.format(data=f"{name}.DAT", structure=fmt, rows=rows))
    return directory / f"{name}.lbl"


# ---------------------------------------------------------------- read_label

def test_read_label_parses_columns(tmp_path):
    lbl = read_label(_make_product(tmp_path))
    assert [c.name for c in lbl.columns] == [
        "SPECTRUM_MET", "SPECTRUM_SUBSECONDS", "SPECTRUM_UTC_TIME"]
    assert lbl.rows == 3 and lbl.record_bytes == 8


def test_iter_records_decodes(tmp_path):
    lbl = read_label(_make_product(tmp_path))
    rows = list(iter_records(lbl))
    assert rows[0]["SPECTRUM_MET"] == 100
    assert rows[0]["SPECTRUM_SUBSECONDS"] == 0
    assert rows[0]["SPECTRUM_UTC_TIME"] == "00"
    assert rows[2]["SPECTRUM_UTC_TIME"] == "02"


def test_iter_records_subset(tmp_path):
    lbl = read_label(_make_product(tmp_path))
    rows = list(iter_records(lbl, ["SPECTRUM_MET"]))
    assert rows[1] == {"SPECTRUM_MET": 101}


def test_unknown_column_raises_with_available_names(tmp_path):
    lbl = read_label(_make_product(tmp_path))
    with pytest.raises(KeyError) as exc:
        lbl.column("NOT_THERE")
    assert "SPECTRUM_MET" in str(exc.value)


def test_bad_start_byte_guard(tmp_path):
    """The known-bad virsvd.fmt case: layout no longer fits the records."""
    lbl_path = _make_product(tmp_path, corrupt=True)
    with pytest.raises(PdsFormatError, match="outside the"):
        read_label(lbl_path)


def test_overlapping_columns_guard(tmp_path):
    """A layout that fits the records but overlaps another column."""
    lbl_path = _make_product(tmp_path, corrupt=False)
    # SPECTRUM_SUBSECONDS starts at 5; move SPECTRUM_UTC_TIME to 4 -> overlap
    text = lbl_path.read_text()
    (tmp_path / "VIRSVD.FMT").write_text(
        text.replace("START_BYTE     = 7", "START_BYTE     = 4")
        if False else FMT.replace(
            "START_BYTE     = 7\n  BYTES          = 2\nEND_OBJECT    = COLUMN",
            "START_BYTE     = 4\n  BYTES          = 2\nEND_OBJECT    = COLUMN",
        )
    )
    # simpler: rewrite the structure file with the overlapping offset
    (tmp_path / "VIRSVD.FMT").write_text(FMT.replace(
        "NAME           = SPECTRUM_UTC_TIME",
        "NAME           = SPECTRUM_UTC_TIME").replace(
        "START_BYTE     = 7", "START_BYTE     = 4"))
    with pytest.raises(PdsFormatError, match="overlapping"):
        read_label(lbl_path)


def test_missing_structure_file(tmp_path):
    lbl_path = _make_product(tmp_path)
    (tmp_path / "VIRSVD.FMT").unlink()
    with pytest.raises(PdsFormatError, match="structure file"):
        read_label(lbl_path)


def test_structure_in_central_label_dir(tmp_path):
    """The recovered DDR layout: .fmt files live centrally, labels elsewhere."""
    lbl_path = _make_product(tmp_path / "products")
    (tmp_path / "products" / "VIRSVD.FMT").unlink()
    central = tmp_path / "central_fmt"
    central.mkdir()
    (central / "VIRSVD.FMT").write_text(FMT)
    label = read_label(lbl_path, central)
    assert [c.name for c in label.columns] == [
        "SPECTRUM_MET", "SPECTRUM_SUBSECONDS", "SPECTRUM_UTC_TIME"]


def test_central_label_dir_found_without_exact_case(tmp_path):
    """Case-insensitive match inside label_dir, as on the volume."""
    lbl_path = _make_product(tmp_path / "products")
    (tmp_path / "products" / "VIRSVD.FMT").unlink()
    central = tmp_path / "central_fmt"
    central.mkdir()
    (central / "virsvd.fmt").write_text(FMT)
    label = read_label(lbl_path, central)
    assert label.columns[0].name == "SPECTRUM_MET"


def test_label_dir_error_message_names_it(tmp_path):
    lbl_path = _make_product(tmp_path)
    (tmp_path / "VIRSVD.FMT").unlink()
    central = tmp_path / "central_fmt"
    central.mkdir()
    with pytest.raises(PdsFormatError, match="central_fmt"):
        read_label(lbl_path, central)


def test_label_dir_wins_when_both_have_the_file(tmp_path):
    """Explicit --label-dir overrides the implicit beside-the-label lookup."""
    lbl_path = _make_product(tmp_path)
    central = tmp_path / "central_fmt"
    central.mkdir()
    (central / "VIRSVD.FMT").write_text(FMT.replace(
        "NAME           = SPECTRUM_MET", "NAME           = ELSEWHERE_MET"))
    label = read_label(lbl_path, central)
    assert label.columns[0].name == "ELSEWHERE_MET"


def test_truncated_data_file(tmp_path):
    lbl_path = _make_product(tmp_path, rows=3)
    lbl = read_label(lbl_path)
    lbl.data_file.write_bytes(lbl.data_file.read_bytes()[:12])  # 1.5 records
    with pytest.raises(PdsFormatError, match="truncated"):
        list(iter_records(lbl))


# ------------------------------------------------------------------ the CLI

def _run(capsys, *argv):
    from msgmascsgeo.cli import main
    rc = main(list(argv))
    out, err = capsys.readouterr()
    return rc, out, err


def test_lbl_inspect_help_smoke():
    from msgmascsgeo.cli import build_parser
    parser = build_parser()
    args = parser.parse_args(["lbl-inspect", "--help"]) if False else None
    # argparse --help exits; just check the subcommand exists with its options
    ns = parser.parse_args(["lbl-inspect", "x.lbl"])
    assert ns.sample == 0 and ns.format == "table"


def test_lbl_inspect_schema_and_sample(tmp_path, capsys):
    lbl = _make_product(tmp_path, "probe", rows=2)
    rc, out, err = _run(capsys, "lbl-inspect", str(lbl), "--sample", "2")
    assert rc == 0
    assert "SPECTRUM_MET" in out and "record bytes: 8" in out
    assert "SPECTRUM_MET=100" in out and "SPECTRUM_MET=101" in out


def test_lbl_inspect_json(tmp_path, capsys):
    lbl = _make_product(tmp_path, "probe")
    rc, out, err = _run(capsys, "lbl-inspect", str(lbl), "--format", "json")
    assert rc == 0
    report = json.loads(out)
    assert report[0]["rows"] == 3
    assert report[0]["columns"][0]["name"] == "SPECTRUM_MET"


def test_lbl_inspect_unknown_column(tmp_path, capsys):
    lbl = _make_product(tmp_path, "probe")
    rc, out, err = _run(capsys, "lbl-inspect", str(lbl), "--columns", "NOPE")
    assert rc == 1
    assert "SPECTRUM_MET" in err  # names what is available


def test_time_extract_kernel_free(tmp_path, capsys):
    _make_product(tmp_path / "sub" / "deep", "one", rows=2)
    _make_product(tmp_path / "sub" / "deep", "two", rows=1)
    out = tmp_path / "times.parquet"
    rc, stdout, err = _run(capsys, "time-extract", "--root", str(tmp_path),
                           "--output", str(out),
                           "--columns", "SPECTRUM_MET")
    assert rc == 0, err
    table = out.read_bytes()  # parquet, not empty
    import pandas as pd
    df = pd.read_parquet(out)
    assert len(df) == 3
    # deterministic order: path-then-row; 'one' sorts before 'two'
    assert list(df.source_file) == ["sub/deep/one.lbl", "sub/deep/one.lbl",
                                    "sub/deep/two.lbl"]
    assert list(df.row) == [0, 1, 0]
    assert "et" not in df.columns  # kernel-free: no ET
    # manifest beside the output
    manifests = list(tmp_path.glob("times.manifest*.json"))
    assert manifests and manifests[0].read_text().find('"rows_total"') > 0


def test_time_extract_csv_output(tmp_path, capsys):
    _make_product(tmp_path, "one", rows=2)
    out = tmp_path / "times.csv"
    rc, stdout, err = _run(capsys, "time-extract", "--root", str(tmp_path),
                           "--output", str(out), "--columns", "SPECTRUM_MET")
    assert rc == 0, err
    import pandas as pd
    assert len(pd.read_csv(out)) == 2


def test_time_extract_unknown_column_aborts(tmp_path, capsys):
    _make_product(tmp_path, "one")
    out = tmp_path / "times.parquet"
    rc, stdout, err = _run(capsys, "time-extract", "--root", str(tmp_path),
                           "--output", str(out), "--columns", "NOPE")
    assert rc == 1
    assert "SPECTRUM_MET" in err
    assert not out.exists()  # no partial output


def test_time_extract_central_label_dir(tmp_path, capsys):
    """--label-dir replaces the shadow-tree workaround on the DDR tree."""
    _make_product(tmp_path / "products", "one", rows=2)
    (tmp_path / "products" / "VIRSVD.FMT").unlink()
    central = tmp_path / "central_fmt"
    central.mkdir()
    (central / "VIRSND.FMT").write_text(FMT)
    lbl_path = tmp_path / "products" / "one.lbl"
    lbl_path.write_text(lbl_path.read_text().replace(
        "VIRSVD.FMT", "VIRSND.FMT"))
    out = tmp_path / "times.parquet"
    rc, stdout, err = _run(capsys, "time-extract", "--root",
                           str(tmp_path / "products"),
                           "--output", str(out),
                           "--label-dir", str(central),
                           "--columns", "SPECTRUM_MET")
    assert rc == 0, err
    import pandas as pd
    assert len(pd.read_parquet(out)) == 2
