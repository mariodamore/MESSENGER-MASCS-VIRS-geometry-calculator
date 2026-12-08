"""PDS3 fixed-width table reader for MASCS/VIRS labels.

One implementation of PDS3 label parsing for the whole package: ADR-012's
``lbl-inspect`` and ``time-extract`` are front ends over this module, and
ADR-004's ``read_pds()`` is to become its caller too. The GIS stack
(fiona/ogr) is deliberately not used here: it silently drops the trailing wide
columns (``TARGET_*_SET``) on some granules — a recorded trap in
``.ai/03_CURRENT_STATUS.md`` — and materialises geometry that reading time
tags does not need.

The reader validates the label's own arithmetic: a column whose
START_BYTE/BYTES exceeds ROW_BYTES, or whose START_BYTE disagrees with the
running offset of the columns before it, raises ``PdsFormatError`` instead of
returning garbage rows. That guard is what catches the known-bad ``virsvd.fmt``
shipped with the recovered ``messmas_2001`` granules (wrong START_BYTEs: the
parse then wants 5 243 418 bytes per 10 458-byte row).

Labels reference their column structure through ``^STRUCTURE = "VIRSVD.FMT"``;
the structure file is looked up beside the label and, failing that, in a
``label/`` sibling directory (both layouts occur in the MASCS archive). An
explicit ``label_dir`` argument covers layouts where the .fmt files live
centrally, as in the recovered DDR tree.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

#: numpy dtype per PDS3 DATA_TYPE. MSB first: MESSENGER PDS volumes are
#: big-endian. CHARACTER fields are decoded as ASCII with padding stripped.
_DTYPES = {
    "MSB_UNSIGNED_INTEGER": ">u",
    "MSB_INTEGER": ">i",
    "IEEE_REAL": ">f",
    "PC_UNSIGNED_INTEGER": "<u",
    "PC_INTEGER": "<i",
    "LITTLE_ENDIAN_DOUBLE": "<f",
}


class PdsFormatError(ValueError):
    """A label or structure file is inconsistent with the data file."""


@dataclass
class Column:
    """One COLUMN object of a PDS3 table, as the label defines it."""

    name: str
    data_type: str
    start_byte: int          # 1-based, as in the label
    nbytes: int              # total bytes in the record
    number: int | None = None
    items: int | None = None  # vector column: elements per record
    item_bytes: int | None = None
    unit: str | None = None
    description: str | None = None

    @property
    def is_vector(self) -> bool:
        return self.items is not None

    def __len__(self) -> int:
        return self.nbytes


@dataclass
class Label:
    """A parsed PDS3 label: table pointer, record geometry and columns."""

    path: Path
    data_file: Path
    record_bytes: int
    rows: int
    columns: list[Column] = field(default_factory=list)
    pointer: str | None = None
    properties: dict = field(default_factory=dict)

    def column(self, name: str) -> Column:
        """The named column, case-insensitive; KeyError names what exists."""
        for c in self.columns:
            if c.name.upper() == name.upper():
                return c
        raise KeyError(
            f"no column {name!r} in {self.path.name}; available: "
            f"{', '.join(c.name for c in self.columns)}"
        )


def _strip_comment(text: str) -> str:
    """Remove /* ... */ comments, which may span lines."""
    return re.sub(r"/\*.*?\*/", " ", text, flags=re.S)


def parse_odl(text: str) -> dict:
    """Parse the flat KEY = VALUE assignments of an ODL label or FMT file.

    Returns {KEY: value} with values as str, int or float. OBJECT blocks are
    not modelled here; the COLUMN objects are parsed separately (they carry
    the same flat assignment style). Quoted strings keep their content only.
    """
    out: dict = {}
    for raw in _strip_comment(text).splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        key, sep, value = line.partition("=")
        if not sep:
            continue
        key = key.strip()
        value = value.strip()
        if value.startswith('"') and value.endswith('"'):
            out[key] = value[1:-1].strip()
        elif value.startswith("'") and value.endswith("'"):
            out[key] = value[1:-1].strip()
        else:
            try:
                out[key] = int(value)
            except ValueError:
                try:
                    out[key] = float(value)
                except ValueError:
                    out[key] = value
    return out


def _parse_columns(text: str) -> list[Column]:
    """Extract every OBJECT = COLUMN block as a Column."""
    columns = []
    for block in re.findall(r"OBJECT\s*=\s*COLUMN(.*?)END_OBJECT\s*=\s*COLUMN",
                            _strip_comment(text), flags=re.S):
        kv = parse_odl(block)
        if "NAME" not in kv or "DATA_TYPE" not in kv:
            continue
        columns.append(Column(
            name=str(kv["NAME"]).strip(),
            data_type=str(kv["DATA_TYPE"]).strip(),
            start_byte=int(kv["START_BYTE"]),
            nbytes=int(kv["BYTES"]),
            number=int(kv["COLUMN_NUMBER"]) if "COLUMN_NUMBER" in kv else None,
            items=int(kv["ITEMS"]) if "ITEMS" in kv else None,
            item_bytes=int(kv["ITEM_BYTES"]) if "ITEM_BYTES" in kv else None,
            unit=str(kv.get("UNIT")).strip() if kv.get("UNIT") else None,
            description=re.sub(r"\s+", " ", str(kv.get("DESCRIPTION", ""))).strip()
            or None,
        ))
    return columns


def _find_structure(lbl_path: Path, structure: str,
                    label_dir: Path | None = None) -> Path:
    """"VIRSVD.FMT" beside the label, then in a label/ sibling directory.

    Matched case-insensitively: the MASCS labels reference upper-case names
    while the files on the volume are lower-case (both layouts occur).

    ``label_dir``, when given, is searched first: a central directory holding
    .fmt files for labels that sit far from their structure definitions.
    """
    roots = [lbl_path.parent,
             lbl_path.parent / "label",
             lbl_path.parent.parent / "label"]
    if label_dir is not None:
        # caller-supplied central .fmt directory, searched first: the recovered
        # DDR tree stores its format definitions centrally on a read-only
        # volume, where no label/ sibling exists.
        roots.insert(0, Path(label_dir))
    for root in roots:
        candidate = root / structure
        if candidate.exists():
            return candidate
    for root in roots:
        if not root.is_dir():
            continue
        for entry in root.iterdir():
            if entry.name.upper() == structure.upper():
                return entry
    raise PdsFormatError(
        f"structure file {structure!r} not found beside {lbl_path} "
        f"(nor in a label/ directory"
        + (f", nor in label-dir {label_dir})" if label_dir is not None else ")")
    )


def _validate(label: Label) -> None:
    """Refuse labels whose column layout cannot fit the records they claim.

    Catches the known-bad ``virsvd.fmt`` (wrong START_BYTEs) loudly instead of
    decoding misaligned garbage.
    """
    end = 0
    for c in label.columns:
        if c.start_byte < 1 or c.start_byte + c.nbytes - 1 > label.record_bytes:
            raise PdsFormatError(
                f"{label.path.name}: column {c.name} spans bytes "
                f"{c.start_byte}..{c.start_byte + c.nbytes - 1}, outside the "
                f"{label.record_bytes}-byte records"
            )
        if c.start_byte < end:
            raise PdsFormatError(
                f"{label.path.name}: column {c.name} starts at byte "
                f"{c.start_byte}, overlapping the previous column (ends "
                f"{end - 1}). The label or its structure file is inconsistent."
            )
        end = c.start_byte + c.nbytes


def read_label(lbl_path: str | Path,
               label_dir: str | Path | None = None) -> Label:
    """Parse a PDS3 label and its ^STRUCTURE file; validate the layout.

    The data file named by ^TABLE (or ^ARRAY etc.) is resolved relative to the
    label's directory but is not opened: reading records is `iter_records`.
    ``label_dir`` is an optional extra search root for the ^STRUCTURE file,
    consulted before the label's own directory (see ``_find_structure``).
    """
    lbl_path = Path(lbl_path)
    text = lbl_path.read_text(errors="replace")
    kv = parse_odl(text)

    record_bytes = int(kv.get("RECORD_BYTES", 0))
    pointer_key = next((k for k in kv if k.startswith("^")), None)
    data_file = None
    if pointer_key:
        named = lbl_path.parent / str(kv[pointer_key]).strip()
        if named.exists():
            data_file = named
        else:
            # the volume writes upper-case pointers over lower-case files
            for entry in lbl_path.parent.iterdir():
                if entry.name.upper() == named.name.upper():
                    data_file = entry
                    break

    # ROWS lives in the OBJECT = TABLE block; the flat parse of the whole label
    # also sees it because the block uses the same KEY = VALUE style.
    rows = int(kv.get("ROWS", 0))

    columns: list[Column] = []
    structure = kv.get("^STRUCTURE")
    if structure:
        struct_path = _find_structure(lbl_path, str(structure).strip().strip('"'),
                                      label_dir=Path(label_dir) if label_dir else None)
        struct_text = struct_path.read_text(errors="replace")
        columns = _parse_columns(struct_text)
        struct_kv = parse_odl(struct_text)
        record_bytes = record_bytes or int(struct_kv.get("ROW_BYTES", 0))
        rows = rows or int(struct_kv.get("ROWS", 0))
    else:
        # inline columns: the label itself carries the COLUMN objects
        columns = _parse_columns(text)
        record_bytes = record_bytes or int(kv.get("ROW_BYTES", 0))

    if not record_bytes:
        raise PdsFormatError(f"{lbl_path.name}: no RECORD_BYTES/ROW_BYTES")
    if not columns:
        raise PdsFormatError(f"{lbl_path.name}: no COLUMN objects found")

    label = Label(
        path=lbl_path,
        data_file=data_file or lbl_path.with_suffix(".dat"),
        record_bytes=record_bytes,
        rows=rows,
        columns=columns,
        pointer=pointer_key,
        properties=kv,
    )
    _validate(label)
    return label


def _dtype_for(col: Column) -> np.dtype:
    if col.data_type in ("CHARACTER", "ASCII_STRING"):
        return np.dtype((np.dtype("S1"), (col.nbytes,)))
    base = _DTYPES.get(col.data_type)
    if base is None:
        raise PdsFormatError(f"unsupported DATA_TYPE {col.data_type!r} "
                             f"for column {col.name}")
    if col.is_vector:
        return np.dtype((base + str(col.item_bytes), (col.items,)))
    return np.dtype(base + str(col.nbytes))


def iter_records(label: Label, columns: list[str] | None = None):
    """Yield one dict per record; only the requested columns are decoded.

    Column names are matched case-insensitively. CHARACTER columns arrive as
    stripped ASCII; vectors as numpy arrays. The data file is read record by
    record, so a 400-row granule costs 400 small reads, not 4 MB of slicing.
    """
    wanted = [label.column(n) for n in (columns or [c.name for c in label.columns])]
    dt = np.dtype([(c.name, _dtype_for(c)) for c in wanted])
    with open(label.data_file, "rb") as fh:
        for i in range(label.rows):
            raw = fh.read(label.record_bytes)
            if len(raw) != label.record_bytes:
                raise PdsFormatError(
                    f"{label.path.name}: record {i} truncated "
                    f"({len(raw)} of {label.record_bytes} bytes)"
                )
            # np.dtype with subarray fields pads its itemsize to alignment, so
            # the record is decoded from its raw bytes with an offset per
            # column instead of one structured dtype over the whole record.
            rec = {}
            for c in wanted:
                d = _dtype_for(c)
                offset = c.start_byte - 1
                if d.kind == "S":  # CHARACTER: d is (S1, nbytes); raw bytes
                    rec[c.name] = raw[offset:offset + c.nbytes]
                else:
                    flat = np.dtype(d.base if d.shape else d)
                    value = np.frombuffer(
                        raw, dtype=flat, count=d.shape[0] if d.shape else 1,
                        offset=offset)
                    rec[c.name] = value if d.shape else value[0]
            yield {c.name: _decode(rec[c.name]) for c in wanted}


def _decode(value):
    """numpy scalar/array/raw bytes -> plain python; CHARACTER padding stripped."""
    if isinstance(value, np.ndarray) and value.dtype.kind == "S":
        return b"".join(value.tolist()).decode("ascii", errors="replace").strip()
    if isinstance(value, np.ndarray):
        return value
    if isinstance(value, (bytes, np.void)):
        return bytes(value).decode("ascii", errors="replace").strip()
    return value.item()
