"""Tier-1 (kernel-free) tests for the ADR-008 kernel layer.

The metakernel parsing needs planetary_coverage, which the tests skip without
when it is absent; everything else is stdlib. The synthetic metakernel mirrors
the layout of the bundled one ($KERNELS symbol, PATH_VALUES pointing into
tmp_path), so the short-link and derived-copy behaviour can be exercised on a
tree that exists and a tree that does not.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from msgmascsgeo import kernels
from msgmascsgeo.kernels import (
    SPICE_PATH_LIMIT,
    KernelToolError,
    build_specs,
    is_dsk_entry,
    substitute,
)

MK = """KPL/MK

\\begindata

    PATH_VALUES     = ( '{root}' )

    PATH_SYMBOLS    = ( 'KERNELS' )

    KERNELS_TO_LOAD = (
                         '$KERNELS/lsk/naif0011.tls'
                         '$KERNELS/sclk/messenger_2548.tsc'
                         '$KERNELS/ck/msgr_1108_v02.bc'

                         '$KERNELS/dsk/planets/mercury_m002_mes_v01.bds'
                        )
\\begintext
"""


SHORT_ROOT = Path("/tmp/msgmascsgeo_test_kernels")
"""
pytest tmp_path entries are ~60 characters on their own, which already
brushes SPICE_PATH_LIMIT once a relative kernel path is appended; these
fixtures therefore build their trees under a fixed short root, like the
CLI's own /tmp symlink trick does.
"""


@pytest.fixture()
def mk_tree(tmp_path):
    """A kernel tree with two of the four listed kernels present."""
    root = SHORT_ROOT / tmp_path.name[:8]
    for rel in ("lsk/naif0011.tls", "sclk/messenger_2548.tsc"):
        f = root / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("dummy")
    mk = tmp_path / "mk.tm"
    mk.write_text(MK.format(root=str(root)))
    yield mk, root
    import shutil
    shutil.rmtree(root, ignore_errors=True)


@pytest.fixture()
def bundled_mk():
    """The repo's bundled metakernel, if planetary_coverage can parse it."""
    pytest.importorskip("planetary_coverage")
    mk = Path(__file__).resolve().parents[1] / kernels.DEFAULT_METAKERNEL
    if not mk.is_file():
        pytest.skip("bundled metakernel not on this machine")
    return mk


# ---------------------------------------------------------------- pure helpers


def test_substitute_replaces_known_symbols():
    assert substitute("$KERNELS/lsk/x.tls", {"$KERNELS": "/data"}) == "/data/lsk/x.tls"


def test_substitute_keeps_unknown_symbols():
    assert substitute("$OTHER/lsk/x.tls", {"$KERNELS": "/data"}) == "$OTHER/lsk/x.tls"


def test_is_dsk_entry_by_directory_and_suffix():
    assert is_dsk_entry("$KERNELS/dsk/planets/mercury_m002_mes_v01.bds")
    assert is_dsk_entry("$KERNELS/spk/whatever.dsk")
    assert not is_dsk_entry("$KERNELS/lsk/naif0011.tls")


# ------------------------------------------------------- build_specs on a tree


def test_build_specs_resolves_entries(mk_tree):
    mk, root = mk_tree
    plan = build_specs(mk)
    assert len(plan.specs) == 4
    assert plan.specs[0].local == root / "lsk/naif0011.tls"
    assert plan.specs[1].present and not plan.specs[2].present
    assert plan.dsk is plan.specs[3]
    assert not plan.modified  # own root, short paths: the source loads as-is


def test_build_specs_missing_reports_but_does_not_fail(mk_tree):
    mk, root = mk_tree
    plan = build_specs(mk)
    missing = plan.missing
    assert [s.real.name for s in missing] == [
        "msgr_1108_v02.bc",
        "mercury_m002_mes_v01.bds",
    ]
    # the DSK is not downloadable from the NASA mirror
    assert plan.dsk.url is None


def test_build_specs_kernels_dir_forces_derived_copy(mk_tree, tmp_path):
    mk, root = mk_tree
    other = tmp_path / "elsewhere"
    plan = build_specs(mk, kernels_dir=other)
    assert plan.needs_rewrite
    assert any("kernel root" in r for r in plan.reasons)


def test_build_specs_dsk_override_replaces_and_marks_rewrite(mk_tree, tmp_path):
    mk, root = mk_tree
    mine = SHORT_ROOT / "mercury_m005_mine.bds"
    mine.write_text("dsk")
    plan = build_specs(mk, dsk=mine)
    assert [s for s in plan.specs if s.is_dsk][0].real == mine
    assert plan.modified and plan.needs_rewrite
    assert any("--dsk" in n for n in plan.notes)


def test_build_specs_dsk_override_missing_file_fails(mk_tree, tmp_path):
    mk, root = mk_tree
    with pytest.raises(KernelToolError, match="does not exist"):
        build_specs(mk, dsk=tmp_path / "nope.bds")


def test_build_specs_only_filters_selection_not_list(mk_tree):
    mk, root = mk_tree
    plan = build_specs(mk, only=["lsk/*", "*.tsc"])
    assert [s.real.name for s in plan.selected] == [
        "naif0011.tls",
        "messenger_2548.tsc",
        "mercury_m002_mes_v01.bds",  # the DSK: never filtered, never a download
    ]
    assert len(plan.specs) == 4  # the metakernel list itself is untouched


def test_build_specs_long_paths_route_through_short_link(mk_tree, tmp_path):
    mk, root = mk_tree
    # rebuild the tree under a path SPICE could not use
    deep = tmp_path / ("very_long_root_directory_name" * 4)
    deep_mk = tmp_path / "deep.mk"
    deep_mk.write_text(MK.format(root=str(deep / "kernels")))
    plan = build_specs(deep_mk, symlink=SHORT_ROOT / "short")
    assert plan.symlink is not None
    assert all(not s.too_long for s in plan.specs)
    assert plan.modified  # loading needs the derived copy through the link


def test_build_specs_no_shorten_fails_on_long_paths(mk_tree, tmp_path):
    deep = tmp_path / ("very_long_root_directory_name" * 4)
    deep_mk = tmp_path / "deep.mk"
    deep_mk.write_text(MK.format(root=str(deep / "kernels")))
    with pytest.raises(KernelToolError, match="80"):
        build_specs(deep_mk, symlink=None)


# ------------------------------------------------ derived metakernel structure


def test_write_derived_metakernel_lists_resolved_paths(mk_tree, tmp_path):
    mk, root = mk_tree
    plan = build_specs(mk, dsk=None)
    out = tmp_path / "derived.tm"
    path = kernels.write_derived_metakernel(plan, out)
    text = path.read_text()
    assert path == out
    assert "DERIVED, not curated" in text
    assert str(root / "lsk/naif0011.tls") in text
    assert "$KERNELS" not in text  # self-contained: no PATH_VALUES substitution


# ---------------------------------------------------- the bundled metakernel


def test_bundled_metakernel_resolves(bundled_mk, tmp_path):
    plan = build_specs(bundled_mk)
    assert len(plan.specs) == 18
    assert any(s.is_dsk for s in plan.specs)
    # the bundled PATH_VALUES (/tmp/spice_kernels_messenger) is over the limit
    # on no machine: paths are short exactly because of the symlink trick
    assert plan.longest_used <= SPICE_PATH_LIMIT or plan.symlink is not None
