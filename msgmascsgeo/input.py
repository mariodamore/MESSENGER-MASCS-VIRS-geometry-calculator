"""PDS input contract (ADR-004): rows ready for geometry, caller knows nothing
about the label layout.

``read_pds()`` is a generator over the shared PDS3 reader (``pds.py`` — one
implementation for the package, per ADR-012) yielding one dict per spectrum
with exactly the fields the geometry layer consumes:

- ``pid``: the row's primary ID — the corner-order and grouping key;
- ``et``: ET of the integration start, built by ``spicefuncs.spectrum_et()``
  (the milliseconds-into-microseconds SCLK rule lives only there);
- ``int_time``: integration time in seconds, ``INT_TIME * 0.05`` read from the
  data, never the hardcoded 1.0 s the 0.1.0 code silently used;
- ``fov_vectors``: the sensor's iFOV ring in the sensor frame, shared by every
  row of a granule (one ``getfov`` call per product, not per row).

The caller never sees a corner index order: the SIS diamond construction is
not this module's business.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Iterator

import numpy as np

from .pds import read_label, iter_records
from .spicefuncs import spectrum_et

__all__ = ['PdsInputError', 'read_pds', 'sclk_partition', 'fov_ring']

#: VIRS integrates in units of 0.05 s (VIRS SIS, INT_TIME).
INT_TIME_UNIT_S = 0.05

#: columns a geometry row needs from the product
_REQUIRED = ('SPECTRUM_MET', 'SPECTRUM_SUBSECONDS', 'INT_TIME')


class PdsInputError(ValueError):
    """The product lacks a column the geometry layer requires."""


def sclk_partition(lbl_path: Path) -> int:
    """The SCLK partition from SPACECRAFT_CLOCK_START_COUNT ("1/..." or "2/...")."""
    text = Path(lbl_path).read_text(errors='replace')
    m = re.search(r'SPACECRAFT_CLOCK_START_COUNT\s*=\s*"(\d+)/', text)
    if not m:
        raise PdsInputError(
            f'{Path(lbl_path).name}: no SPACECRAFT_CLOCK_START_COUNT; '
            'cannot build the SCLK string for spectrum_et()')
    return int(m.group(1))


def fov_ring(sensor: str = 'MSGR_MASCS_VIRS', n_points: int = 120):
    """The instantaneous-FOV ring in the sensor frame, as an (n, 3) array.

    One ``getfov`` call; the ring samples the circular iFOV cone every
    ``360 / n_points`` degrees about the boresight. Returned per product and
    shared by all rows, so the per-row cost stays at the SPICE calls alone.
    """
    import spiceypy
    sensor_id = spiceypy.bodn2c(sensor)
    (_, _, bsight, _, bounds) = spiceypy.getfov(sensor_id, 20)
    bound_norm = np.asarray(bounds[0]) / np.linalg.norm(bounds[0])
    step = 360.0 / n_points
    return np.asarray([spiceypy.vrotv(bound_norm, bsight, np.deg2rad(step * a))
                       for a in range(n_points)])


def read_pds(lbl_path, sensor: str = 'MSGR_MASCS_VIRS',
             fov_vectors=None, fov_points_n: int = 120,
             et_func=None) -> Iterator[dict]:
    """Yield one geometry-ready dict per spectrum of a MASCS/VIRS product.

    ET comes from the SCLK, so by default the SPICE pool must hold the SCLK
    kernel: call ``GeometryConfig.load_kernels()`` first. ``et_func`` replaces
    that conversion for tests (it receives MET, subseconds-ms, partition).
    ``fov_vectors`` may be passed in to reuse one ring across products;
    otherwise one is built with ``fov_ring()`` (which also needs kernels).
    """
    lbl_path = Path(lbl_path)
    label = read_label(lbl_path)
    missing = [c for c in _REQUIRED
               if not any(col.name.upper() == c for col in label.columns)]
    if missing:
        raise PdsInputError(
            f'{lbl_path.name}: product lacks {missing}; a geometry run needs '
            f'{_REQUIRED}')

    if fov_vectors is None:
        fov_vectors = fov_ring(sensor, fov_points_n)
    partition = sclk_partition(lbl_path)
    et_func = et_func or (lambda met, sub, part:
                          spectrum_et(met, sub, partition=part))

    for pid, rec in enumerate(iter_records(label)):
        et = et_func(rec['SPECTRUM_MET'], rec['SPECTRUM_SUBSECONDS'], partition)
        yield {
            'pid': pid,
            'et': et,
            'int_time': float(rec['INT_TIME']) * INT_TIME_UNIT_S,
            'fov_vectors': fov_vectors,
        }
