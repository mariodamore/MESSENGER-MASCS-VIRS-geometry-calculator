"""Typed geometry configuration and PDS input contract (ADR-004).

Replaces the eleven positional arguments of the 0.1.0 API with one frozen
object that validates at construction and knows how to load its own kernels.
The kernel pool is process-global SPICE state, so ``load_kernels()`` is an
explicit, idempotent operation — callable from a worker process given only the
config, which is what ADR-005's per-worker initialiser needs.

The ``purpose`` enum separates the two reasons a geometry is ever computed on
the ellipsoid: deliberately, as a reproduction of the delivered product
(ADR-009's run A), and accidentally, as a silent degradation. Only the
accidental one warns (the amendment of 2026-12-06); both record provenance.
"""
from __future__ import annotations

import enum
import shutil
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import spiceypy

__all__ = ['SurfaceMethod', 'RunPurpose', 'GeometryConfig', 'DEFAULT_SENSOR',
           'DEFAULT_TARGET', 'DEFAULT_OBSERVER', 'DEFAULT_ABERRATION',
           'DEFAULT_TARGET_FRAME', 'SPICE_PATH_LIMIT']

#: SPICE truncates kernel paths in text metakernels at ~80 characters
#: (measured on CSPICE N0067 / spiceypy 8; the documented 255 is not what
#: CSPICE uses). Same constant as ``msgmascsgeo.kernels``.
SPICE_PATH_LIMIT = 80

DEFAULT_SENSOR = 'MSGR_MASCS_VIRS'
DEFAULT_TARGET = 'MERCURY'
DEFAULT_OBSERVER = 'MESSENGER'
DEFAULT_TARGET_FRAME = 'IAU_MERCURY'
DEFAULT_ABERRATION = 'LT+S'


class SurfaceMethod(enum.Enum):
    """The surface the boresight ray meets."""
    DSK = 'DSK/UNPRIORITIZED/SURFACES = "199"'
    ELLIPSOID = 'ELLIPSOID'


class RunPurpose(enum.Enum):
    """Why this run computes geometry.

    - ``reproduction``: rebuilding the delivered product's geometry on the
      ellipsoid to measure fidelity (ADR-009 run A). No warning.
    - ``analysis``: new geometry on the best available surface. The default.
    """
    REPRODUCTION = 'reproduction'
    ANALYSIS = 'analysis'


def _short_link(real: Path, link_dir: Path) -> Path:
    """A short symlink standing in for a path over SPICE's usable limit."""
    link = link_dir / real.name
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(real)
    return link


@dataclass(frozen=True)
class GeometryConfig:
    """Everything one geometry run needs, validated at construction.

    Immutable: a run's numbers are only reproducible if its configuration
    cannot change under it. ``load_kernels()`` is the one mutating act, and it
    acts on the process-global SPICE pool, not on the config.
    """
    metakernel: Path
    surface: SurfaceMethod = SurfaceMethod.DSK
    purpose: RunPurpose = RunPurpose.ANALYSIS
    sensor: str = DEFAULT_SENSOR
    target: str = DEFAULT_TARGET
    observer: str = DEFAULT_OBSERVER
    target_frame: str = DEFAULT_TARGET_FRAME
    aberration_correction: str = DEFAULT_ABERRATION
    fov_vectors: tuple = ()            # set by from_metakernel()/the caller
    _short_link_dir: Path = Path('/tmp')

    def __post_init__(self):
        if not self.metakernel.exists():
            raise FileNotFoundError(f'metakernel not found: {self.metakernel}')
        if len(self.target_frame) == 0 or len(self.sensor) == 0:
            raise ValueError('sensor and target_frame must be non-empty')
        if self.purpose is RunPurpose.ANALYSIS and \
                self.surface is SurfaceMethod.ELLIPSOID:
            warnings.warn(
                f'surface={SurfaceMethod.ELLIPSOID.value!r}: computing on the '
                'reference ellipsoid. This reproduces the CDR pipeline but '
                'ignores the MLA terrain model; use SurfaceMethod.DSK for '
                'geometry on the terrain. Reproduction runs '
                '(purpose="reproduction") are exempt from this warning.',
                stacklevel=2)

    # ------------------------------------------------------------- kernels

    def load_kernels(self) -> int:
        """Make the pool ready for this config: kclear, furnsh, return count.

        Idempotent and worker-safe: every call starts from a cleared pool, so
        a worker process that receives only this config (ADR-005's
        initialiser) ends up in exactly the state the parent verified. Paths
        over SPICE's ~80-character limit are re-routed through a short
        symlink in ``_short_link_dir`` — the workaround the notebook used to
        do in a cell, now in the config layer where it is reported.
        """
        spiceypy.kclear()
        mk = self.metakernel
        if len(str(mk.resolve())) > SPICE_PATH_LIMIT:
            mk = _short_link(mk.resolve(), Path(self._short_link_dir))
        spiceypy.furnsh(str(mk))
        return spiceypy.ktotal('ALL')

    @property
    def kernels_loaded(self) -> bool:
        try:
            return spiceypy.ktotal('ALL') > 0
        except Exception:      # pragma: no cover - spiceypy never raises here
            return False

    def unload_kernels(self) -> None:
        spiceypy.kclear()

    # ---------------------------------------------------------- provenance

    def to_provenance(self) -> dict:
        """The full configuration, for the run manifest (ADR-008/ADR-006)."""
        return {
            'metakernel': str(self.metakernel),
            'surface_method': self.surface.value,
            'purpose': self.purpose.value,
            'sensor': self.sensor,
            'target': self.target,
            'observer': self.observer,
            'target_frame': self.target_frame,
            'aberration_correction': self.aberration_correction,
            'n_fov_vectors': len(self.fov_vectors),
        }

    # --------------------------------------------------------- serialisation

    def to_json(self) -> str:
        import json
        return json.dumps(self.to_provenance())

    @classmethod
    def from_provenance(cls, d: dict) -> 'GeometryConfig':
        """Rebuild a config from its ``to_provenance()`` dict (the manifest).

        ``fov_vectors`` is not in the provenance (only their count), so a
        rebuilt config carries an empty ring; a run that needs the ring must
        rebuild it or pass it explicitly.
        """
        return cls(
            metakernel=Path(d['metakernel']),
            surface=(SurfaceMethod.ELLIPSOID if d['surface_method'] == 'ELLIPSOID'
                     else SurfaceMethod.DSK),
            purpose=RunPurpose(d['purpose']),
            sensor=d['sensor'],
            target=d['target'],
            observer=d['observer'],
            target_frame=d['target_frame'],
            aberration_correction=d['aberration_correction'],
        )

    @classmethod
    def from_metakernel(cls, metakernel, surface=SurfaceMethod.DSK,
                        purpose=RunPurpose.ANALYSIS, fov_vectors=(),
                        **overrides) -> 'GeometryConfig':
        """Build a config from a metakernel path plus optional overrides."""
        return cls(metakernel=Path(metakernel), surface=surface,
                   purpose=purpose, fov_vectors=tuple(fov_vectors),
                   **overrides)
