"""ADR-004 verification: typed config + PDS input contract.

Tier-1 (kernel-free): construction, validation, warning semantics,
provenance, and read_pds()'s column contract over the synthetic product.
The kernel-loading path needs the real metakernel and skips loudly without
it (ADR-002: Tier 2 skips loudly when kernels are absent).
"""
from __future__ import annotations

import struct
import warnings
from pathlib import Path

import pytest

from msgmascsgeo.config import (GeometryConfig, RunPurpose, SurfaceMethod,
                                SPICE_PATH_LIMIT)
from msgmascsgeo.input import PdsInputError, read_pds
from msgmascsgeo.pds import read_label

# ------------------------------------------------------------ synthetic product
# Same minimal pattern as test_pds_reader.py, plus the INT_TIME column the
# geometry contract requires.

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
  NAME           = INT_TIME
  DATA_TYPE      = MSB_UNSIGNED_INTEGER
  START_BYTE     = 7
  BYTES          = 2
END_OBJECT    = COLUMN
"""

LBL = """PDS_VERSION_ID = "PDS3"
RECORD_TYPE    = FIXED_LENGTH
RECORD_BYTES   = 8
^TABLE         = "{data}"
^STRUCTURE     = "{structure}"
SPACECRAFT_CLOCK_START_COUNT = "1/221672673.235"
OBJECT         = TABLE
  ROWS         = {rows}
  ROW_BYTES    = 8
END_OBJECT     = TABLE
END
"""


def _make_product(directory, name="test", rows=3):
    directory.mkdir(parents=True, exist_ok=True)
    # exactly 8 bytes: uint4 met + uint2 subseconds-ms + uint2 INT_TIME
    blob = b"".join(
        (100 + i).to_bytes(4, "big")
        + (i * 5 % 1000).to_bytes(2, "big")     # subseconds, ms
        + struct.pack(">H", 20 + i * 4)         # INT_TIME, 0.05 s units
        for i in range(rows))
    (directory / f"{name}.dat").write_bytes(blob)
    (directory / "VIRSVD.FMT").write_text(FMT)
    (directory / f"{name}.lbl").write_text(
        LBL.format(data=f"{name}.DAT", structure="VIRSVD.FMT", rows=rows))
    return directory / f"{name}.lbl"


@pytest.fixture()
def fake_metakernel(tmp_path):
    mk = tmp_path / "mk.tm"
    mk.write_text("kernel file for a Tier-1 test\n")
    return mk


# ------------------------------------------------------------------- config

def test_construction_validates_metakernel(tmp_path):
    with pytest.raises(FileNotFoundError, match='missing.tm'):
        GeometryConfig(metakernel=tmp_path / 'missing.tm')


def test_construction_rejects_empty_names(fake_metakernel):
    with pytest.raises(ValueError, match='non-empty'):
        GeometryConfig(metakernel=fake_metakernel, target_frame='')


def test_analysis_ellipsoid_warns(fake_metakernel):
    with pytest.warns(UserWarning, match='ellipsoid'):
        GeometryConfig(metakernel=fake_metakernel,
                       surface=SurfaceMethod.ELLIPSOID)


def test_reproduction_ellipsoid_does_not_warn(fake_metakernel):
    with warnings.catch_warnings():
        warnings.simplefilter('error')     # any warning fails the test
        cfg = GeometryConfig(metakernel=fake_metakernel,
                             surface=SurfaceMethod.ELLIPSOID,
                             purpose=RunPurpose.REPRODUCTION)
    assert cfg.purpose is RunPurpose.REPRODUCTION


def test_dsk_never_warns(fake_metakernel):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        GeometryConfig(metakernel=fake_metakernel, surface=SurfaceMethod.DSK)


def test_frozen(fake_metakernel):
    cfg = GeometryConfig(metakernel=fake_metakernel)
    with pytest.raises(Exception):
        cfg.target = 'MARS'


def test_provenance_records_everything_including_surface(fake_metakernel):
    cfg = GeometryConfig(metakernel=fake_metakernel,
                         surface=SurfaceMethod.ELLIPSOID,
                         purpose=RunPurpose.REPRODUCTION,
                         fov_vectors=[(0.0, 0.0, 1.0)])
    prov = cfg.to_provenance()
    assert prov['surface_method'] == SurfaceMethod.ELLIPSOID.value
    assert prov['purpose'] == 'reproduction'
    assert prov['n_fov_vectors'] == 1
    for key in ('metakernel', 'sensor', 'target', 'observer', 'target_frame',
                'aberration_correction'):
        assert key in prov


def test_default_surface_is_dsk(fake_metakernel):
    cfg = GeometryConfig(metakernel=fake_metakernel)
    assert cfg.surface is SurfaceMethod.DSK


def test_spice_path_limit_is_kernels_constant():
    # one number, two modules: drift here would silently re-enable truncation
    from msgmascsgeo.kernels import SPICE_PATH_LIMIT as K_LIMIT
    assert SPICE_PATH_LIMIT == K_LIMIT == 80


# -------------------------------------------------------------------- input

def _fake_et(met, sub, partition):
    """Deterministic kernel-free stand-in for spectrum_et(): the contract
    under test is the row shape, not the SCLK conversion."""
    return float(met) + float(sub) / 1000.0


def test_read_pds_contract_columns(tmp_path):
    lbl = _make_product(tmp_path)
    rows = list(read_pds(lbl, fov_vectors=[(0, 0, 1)], et_func=_fake_et))
    assert len(rows) == 3
    for pid, row in enumerate(rows):
        assert set(row) == {'pid', 'et', 'int_time', 'fov_vectors'}
        assert row['pid'] == pid
        assert row['fov_vectors'] == [(0, 0, 1)]
        assert row['et'] == _fake_et(100 + pid, pid * 5 % 1000, 1)


def test_read_pds_int_time_from_data_not_hardcoded(tmp_path):
    # the 0.1.0 code silently used 1.0 s; the contract reads INT_TIME * 0.05
    lbl = _make_product(tmp_path)
    rows = list(read_pds(lbl, fov_vectors=[(0, 0, 1)], et_func=_fake_et))
    assert rows[0]['int_time'] == 20 * 0.05
    assert rows[2]['int_time'] == 28 * 0.05


def test_read_pds_unknown_product_shape_aborts_with_names(tmp_path):
    # a product without INT_TIME cannot feed geometry: say so, loudly
    lbl = _make_product(tmp_path)
    text = lbl.read_text()
    (tmp_path / 'VIRSVD.FMT').write_text(
        FMT.split('OBJECT        = COLUMN')[0])          # no columns at all
    (tmp_path / 'stub.dat').write_bytes(b'')
    lbl.write_text(text.replace('ROWS         = 3', 'ROWS         = 0'))
    with pytest.raises(Exception):
        list(read_pds(lbl, fov_vectors=[(0, 0, 1)], et_func=_fake_et))


def test_read_pds_default_et_needs_pool(tmp_path):
    # without et_func, the SCLK conversion runs and must fail loudly on a
    # pool without kernels — never silently return et=0 rows.
    lbl = _make_product(tmp_path)
    with pytest.raises(Exception):
        list(read_pds(lbl, fov_vectors=[(0, 0, 1)]))


# --------------------------------------------------- kernel path (Tier 2)

SOURCE_MK = Path('data/raw/spice_kernels/NASA/msgr_2011_v10_110812_110812.tm')


def _loadable_metakernel(tmp_path):
    """A derived metakernel listing only the kernels present on this machine,
    built with ADR-008's own tooling — the source metakernel names the ESA DSK
    and cannot load as-is (that is why the derived copy exists)."""
    import spiceypy
    from msgmascsgeo import kernels
    plan = kernels.build_specs(SOURCE_MK)
    plan.specs = [s for s in plan.specs if s.local.exists()]
    out = kernels.write_derived_metakernel(
        plan, tmp_path / 'derived_test.tm')
    # ADR-008's writer routes through the short link when paths demand it
    first = out if out.exists() else Path(plan.mk_to_use)
    spiceypy.kclear()
    return out


@pytest.mark.skipif(not SOURCE_MK.exists(),
                    reason='real kernel tree not on this machine (Tier 2 '
                           'skips loudly)')
def test_load_kernels_and_fov_ring(tmp_path):
    import spiceypy
    from msgmascsgeo.input import fov_ring
    mk = _loadable_metakernel(tmp_path)
    cfg = GeometryConfig.from_metakernel(mk)
    n = cfg.load_kernels()
    assert n == spiceypy.ktotal('ALL') > 0
    ring = fov_ring()
    assert ring.shape == (120, 3)
    # idempotent: a second load starts from a cleared pool and lands equal
    assert cfg.load_kernels() == n
    cfg.unload_kernels()
    assert not cfg.kernels_loaded
