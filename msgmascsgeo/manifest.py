"""Reproducibility manifest.

Every run writes a JSON manifest recording the complete effective parameter set,
including the parameters left at their default value, so an output can be rebuilt
later from the manifest alone.

The manifest is stdlib-only and importable without ``planetary_coverage`` or
``spiceypy``, so it can be written even when a run fails early.

Sections
--------
``schema_version``  integer, bumped when the layout below changes
``generated_at``    ISO-8601 UTC
``command``         argv as invoked
``runtime``         python, platform, package versions
``git``             commit, branch, dirty flag
``cli``             every option of the invocation, defaults included
``kernels``         metakernel provenance and the resolved kernel list
``geometry``        every geometry parameter with its effective and default value
``fields``          the requested output fields
``notes``           free-form warnings for the human reader
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

SCHEMA_VERSION = 1

#: Packages whose version changes the numbers. Missing ones are recorded as null
#: rather than omitted, so a manifest always lists the full set.
TRACKED_PACKAGES = (
    "spiceypy",
    "numpy",
    "pandas",
    "geopandas",
    "shapely",
    "pyarrow",
    "duckdb",
    "planetary_coverage",
    "dask",
    "distributed",
    "fiona",
)

#: Every geometry parameter the pipeline accepts, with the default it falls back
#: to and where that default comes from. This is the single place a default is
#: stated; ADR-004 turns it into ``GeometryConfig`` fields.
#:
#: ``notebook_example`` is present where the worked example in
#: ``notebooks/SPICE_MASCS_VIRS.py`` uses something other than the code default, which
#: is the main way today's outputs can silently differ from a fresh run.
GEOMETRY_DEFAULTS = {
    "sensor": {
        "default": "MSGR_MASCS_VIRS",
        "source": "notebooks/SPICE_MASCS_VIRS.py",
    },
    "sensor_frame": {
        "default": None,
        "source": "resolved at runtime by spiceypy.getfov(sensor)",
        "note": "None means 'ask SPICE'; the manifest records the resolved value.",
    },
    "target": {"default": "MERCURY", "source": "notebooks/SPICE_MASCS_VIRS.py"},
    "observer": {"default": "MESSENGER", "source": "notebooks/SPICE_MASCS_VIRS.py"},
    "target_frame": {"default": "IAU_MERCURY", "source": "notebooks/SPICE_MASCS_VIRS.py"},
    "aberration_correction": {
        "default": "LT+S",
        "source": "notebooks/SPICE_MASCS_VIRS.py and msgmascsgeo/spicefuncs.py",
    },
    "surface_method": {
        "default": 'DSK/UNPRIORITIZED/SURFACES = "199"',
        "source": "notebooks/SPICE_MASCS_VIRS.py",
        "alternatives": ["ELLIPSOID"],
        "note": "ELLIPSOID violates the DTM constraint in .ai/00_CONSTRAINTS.md; "
        "selecting it must be recorded here and warned about (ADR-004).",
    },
    "radii": {
        "default": None,
        "source": "resolved at runtime by spiceypy.bodvrd(target, 'RADII', 3)",
    },
    "fov_steps": {
        "default": 120,
        "source": "notebooks/SPICE_MASCS_VIRS.py (steps = 12*10)",
        "note": "Number of points approximating the instantaneous FOV ring.",
    },
    "starting_fovs_n": {
        "default": 3,
        "code_default": 3,
        "notebook_example": 5,
        "source": "notebooks/SPICE_MASCS_VIRS.py (pre-0.2.0 row-shape signature; "
        "removed in the ADR-007 break)",
        "note": "Time samples taken across the integration window before the "
        "adaptive ratio check.",
    },
    "int_time_seconds": {
        "default": 1.0,
        "source": "msgmascsgeo/spicefuncs.py: 20 * 0.05 s when the row has no int_time",
    },
    "fov_corner_order": {
        "default": [1, 3, 2, 4],
        "source": "notebooks/SPICE_MASCS_VIRS.py, Fig.4 of VIRS_CDRSIS.PDF",
        "note": "Selects and orders the FOV corner points from TARGET_*_SET.",
    },
    "et_source": {
        "default": "scs2e(SPECTRUM_MET + SPECTRUM_SUBSECONDS/1000)",
        "source": "notebooks/SPICE_MASCS_VIRS.py",
    },
    "aggregations": {
        "default": ["mean", "std"],
        "source": "msgmascsgeo/spicefuncs.py calculated_cols prefixing",
    },
    "executor": {
        "default": "process",
        "alternatives": ["serial", "dask"],
        "source": "ADR-005",
    },
    "workers": {
        "default": None,
        "source": "ADR-005",
        "note": "None means os.cpu_count(); one thread per worker is mandatory.",
    },
    "chunk_size": {
        "default": 250,
        "source": "ADR-005",
        "note": "Measurements per chunk; kernel load cost dominates below ~50.",
    },
    "fields": {
        "default": ["geometry", "local_time", "illumination",
                    "subobserver", "subsolar"],
        "source": "ADR-003",
        "note": "compute's actual default is ['geometry', 'illumination', "
                "'local_time']; the full registry adds subobserver and "
                "subsolar (ADR-003's 'subpoints' and 'fov' predate the "
                "0.2.0 field-registry naming and were never valid names).",
    },
}


def geometry_defaults() -> dict:
    """A copy of the geometry parameter table, for filling in effective values."""
    return json.loads(json.dumps(GEOMETRY_DEFAULTS))


def git_info(cwd: Path | None = None) -> dict:
    """Commit, branch and dirty flag, or ``{"error": ...}`` outside a repository."""

    def git(*args: str) -> str | None:
        try:
            r = subprocess.run(
                ["git", *args],
                cwd=str(cwd or Path.cwd()),
                capture_output=True,
                text=True,
                timeout=10,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            return f"error: {exc}"
        if r.returncode != 0:
            return None
        return r.stdout.strip()

    commit = git("rev-parse", "--short", "HEAD")
    if commit is None:
        return {"error": "not a git repository or git unavailable"}
    return {
        "commit": commit,
        "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(git("status", "--porcelain")),
    }


def package_versions(names: tuple[str, ...] = TRACKED_PACKAGES) -> dict:
    """Installed version of each tracked package, ``None`` when absent."""
    out = {}
    for name in names:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


def runtime_info() -> dict:
    return {
        "python": sys.version.split()[0],
        "executable": sys.executable,
        "platform": platform.platform(),
        "packages": package_versions(),
    }


def sha256_file(path: Path, block: int = 1 << 20) -> str:
    """Streamed sha256, so a 400 MB kernel does not have to fit in memory."""
    h = __import__("hashlib").sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path, hash_file: bool = False) -> dict:
    """Size and mtime always; content hash only when asked for."""
    st = path.stat()
    rec = {
        "path": str(path),
        "bytes": st.st_size,
        "mtime": datetime.fromtimestamp(st.st_mtime, tz=timezone.utc)
        .isoformat(timespec="seconds"),
    }
    if hash_file:
        rec["sha256"] = sha256_file(path)
    return rec


class RunManifest:
    """Accumulates the manifest sections and writes them as one JSON document."""

    def __init__(self, command: list[str] | None = None) -> None:
        self.data: dict = {
            "schema_version": SCHEMA_VERSION,
            "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "command": command if command is not None else list(sys.argv),
            "runtime": runtime_info(),
            "git": git_info(),
            "cli": {},
            "kernels": {},
            "geometry": geometry_defaults(),
            "fields": list(GEOMETRY_DEFAULTS["fields"]["default"]),
            "notes": [],
        }

    def set(self, section: str, value) -> None:
        self.data[section] = value

    def update(self, section: str, values: dict | None = None, **kwargs) -> None:
        """Merge ``values`` and any keyword arguments into a section."""
        self.data.setdefault(section, {})
        if values:
            self.data[section].update(values)
        self.data[section].update(kwargs)

    def note(self, text: str) -> None:
        self.data["notes"].append(text)

    def set_cli(self, namespace) -> None:
        """Record every option of an argparse Namespace, defaults included.

        ``vars(namespace)`` already contains the defaults for options the user
        did not pass, which is the whole point: a manifest must not distinguish
        'explicitly set' from 'left alone' by omission.
        """
        self.data["cli"] = {k: _plain(v) for k, v in vars(namespace).items()}

    def set_geometry(self, **effective) -> None:
        """Fill effective values into the geometry table without losing defaults."""
        table = self.data["geometry"]
        for key, value in effective.items():
            if key not in table:
                table[key] = {"source": "not in GEOMETRY_DEFAULTS (confirm)"}
            table[key]["value"] = _plain(value)

    def write(self, path: Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            json.dumps(self.data, indent=2, sort_keys=False, default=str) + "\n",
            encoding="utf-8",
        )
        return path


def _plain(value):
    """JSON-friendly form for Path and tuple values."""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, tuple):
        return list(value)
    return value


def unique_path(path: Path) -> Path:
    """``run.json`` -> first free ``run-1.json``, ``run-2.json``, ..."""
    path = Path(path)
    if not path.exists():
        return path
    stem, suffix, parent = path.stem, path.suffix, path.parent
    for i in range(1, 1000):
        candidate = parent / f"{stem}-{i}{suffix}"
        if not candidate.exists():
            return candidate
    raise FileExistsError(f"no free variant of {path} found")
