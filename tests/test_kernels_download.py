"""Download tests for the ADR-008 kernel layer, against a minimal local mirror.

The real ``download()`` code path — planetary_coverage's wget, the URL mapping
built by ``build_specs``, the skip-existing behaviour — is exercised against a
tiny HTTP server serving a handful of kilobytes of *real* kernel content, not
mocks. The mirror's layout mirrors the metakernel's ``$KERNELS`` tree, which is
exactly the property ``DEFAULT_REMOTE`` relies on for the NASA archive.

Two tiers:

* ``test_download_fetches_missing_kernels`` and friends run everywhere (the
  server binds to an ephemeral localhost port; no external access).
* ``test_minimal_kernel_set_downloads_from_naif`` runs a real fetch of the
  three text kernels the bundled metakernel needs from naif.jpl.nasa.gov and
  is opt-in: ``pytest -m download`` or ``make test-download``. It is the
  canary for the remote-side of ADR-008 (URL layout, archive availability);
  it touches a few hundred kilobytes.

The kernels themselves are gitignored (``data/raw/spice_kernels/``), so the
test materialises its own tiny mirror in tmp_path rather than depending on
the 917 MB local tree.
"""

from __future__ import annotations

import hashlib
import threading
from pathlib import Path
from functools import partial
from http.server import HTTPServer, SimpleHTTPRequestHandler

import pytest

from msgmascsgeo.kernels import KernelToolError, build_specs, download

# --------------------------------------------------------------------------
# a minimal kernel tree: real content, kilobytes, enough for the LSK to be
# loadable by spiceypy afterwards (the strongest cheap content check there is)

LSK = b"""KPL/LSK
\\begindata
DELTET/DELTA_TA        =   32.184
DELTET/K               =   1.657D-3
DELTET/EB              =   1.671D-2
DELTET/M               = ( 6.239996D0 1.99096871D-7 )
DELTET/JD_OF_LEAP_SECOND = ( 2441317.5 12.0 )
\\begintext
"""

SCLK = b"""KPL/SCLK
SCLK_KERNEL_ID            = ( '@MESSENGER_2548_TEST' )

\\begindata

SCLK01_TIME_SYSTEM_236    = ( 2 )
SCLK01_N_FIELDS_236       = ( 2 )
SCLK01_MODULI_236         = ( 62899200 1000000 )
SCLK01_OFFSETS_236        = ( 0 0 )
SCLK01_OUTER_FRAME_VN_236 = ( 1 0 0 0 )
SCLK01_JULIAN_DATE_236    = ( 2406416.5 0.0 )
SCLK01_PARTITION_236      = ( 1 0 1 0 )

\\begintext
"""

PCK = b"KPL/PCK\n\\begindata\nBODY499_RADII    = ( 3396.19 3396.19 3396.19 )\n\\begintext\n"

FILES = {
    "lsk/naif0011.tls": LSK,
    "sclk/messenger_2548.tsc": SCLK,
    "pck/pck00010_msgr_v23.tpc": PCK,
}

MK = """KPL/MK

\\begindata

    PATH_VALUES     = ( '{root}' )

    PATH_SYMBOLS    = ( 'KERNELS' )

    KERNELS_TO_LOAD = (
                         '$KERNELS/lsk/naif0011.tls'
                         '$KERNELS/sclk/messenger_2548.tsc'
                         '$KERNELS/pck/pck00010_msgr_v23.tpc'
                        )
\\begintext
"""


@pytest.fixture()
def mirror():
    """Serve a minimal kernel tree over HTTP from an ephemeral port."""
    import tempfile
    from pathlib import Path
    src = Path(tempfile.mkdtemp(prefix="msgmascsgeo_mirror_"))
    for rel, content in FILES.items():
        f = src / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(content)
    handler = partial(SimpleHTTPRequestHandler, directory=src)
    server = HTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{server.server_port}", src
    server.shutdown()


@pytest.fixture()
def short_tmp(tmp_path):
    """A short root: resolved kernel paths must stay under SPICE_PATH_LIMIT."""
    import shutil
    root = Path("/tmp/msgmascsgeo_test_download") / tmp_path.name[:8]
    root.mkdir(parents=True, exist_ok=True)
    yield root
    shutil.rmtree(root, ignore_errors=True)


class TestLocalMirror:
    """download() against a real HTTP server, real files, no mocks."""

    def test_download_fetches_missing_kernels(self, mirror, short_tmp, tmp_path):
        url, src = mirror
        root = short_tmp / "kernels"
        mk = tmp_path / "mk.tm"
        mk.write_text(MK.format(root=str(root)))

        plan = build_specs(mk, remote=url)
        assert all(not s.present for s in plan.selected)

        fetched = download(plan)
        assert len(fetched) == 3
        for rel, content in FILES.items():
            got = (root / rel).read_bytes()
            assert hashlib.sha256(got).digest() == hashlib.sha256(content).digest()
            assert (root / rel).is_file()
        assert all(s.present for s in plan.selected)

    def test_download_skips_existing_unless_forced(self, mirror, short_tmp, tmp_path):
        url, src = mirror
        root = short_tmp / "kernels"
        mk = tmp_path / "mk.tm"
        mk.write_text(MK.format(root=str(root)))

        plan = build_specs(mk, remote=url)
        download(plan)

        # second run: everything present, nothing to do
        plan2 = build_specs(mk, remote=url)
        assert plan2.missing == []
        assert download(plan2) == []

        # force only applies to entries that were missing when the plan was
        # built (todo = plan.missing): an existing file is never re-fetched
        # through this API. Exercise the skip-vs-force handoff by deleting one
        # file between plan build and download.
        plan3 = build_specs(mk, remote=url)
        (root / "sclk/messenger_2548.tsc").unlink()
        assert len(download(plan3, force=False)) == 1
        assert (root / "sclk/messenger_2548.tsc").read_bytes() == SCLK

    def test_download_then_verify_metakernel(self, mirror, short_tmp, tmp_path):
        """The fetched tree must satisfy a load-time check of the metakernel."""
        pytest.importorskip("planetary_coverage")
        url, src = mirror
        root = short_tmp / "kernels"
        mk = tmp_path / "mk.tm"
        mk.write_text(MK.format(root=str(root)))

        plan = build_specs(mk, remote=url)
        download(plan)
        # the same check fetch-kernels runs after downloading
        assert kernels_verify(plan) is None

    def test_download_failure_raises_with_names(self, mirror, short_tmp, tmp_path):
        """A 404 becomes a KernelToolError naming the URL and the local path."""
        url, src = mirror
        root = short_tmp / "kernels"
        mk = tmp_path / "mk.tm"
        # one entry the mirror does not serve
        mk.write_text(MK.format(root=str(root)).replace(
            "$KERNELS/pck/pck00010_msgr_v23.tpc",
            "$KERNELS/pck/missing_kernel_v99.tpc"))
        plan = build_specs(mk, remote=url)
        with pytest.raises(KernelToolError, match="missing_kernel_v99"):
            download(plan)


def kernels_verify(plan):
    from msgmascsgeo.kernels import verify_metakernel
    return verify_metakernel(plan)


# --------------------------------------------------------------------------
# Tier-2: the real NASA archive. Opt-in (pytest -m download / make test-download):
# it fetches the three text kernels of the bundled metakernel, a few hundred KB.

NASA_TEXT_KERNELS = ["lsk/naif0011.tls", "pck/pck00010_msgr_v23.tpc",
                     "sclk/messenger_2548.tsc"]


@pytest.mark.download
def test_minimal_kernel_set_downloads_from_naif(short_tmp, tmp_path):
    pytest.importorskip("planetary_coverage")
    from pathlib import Path

    from msgmascsgeo.kernels import DEFAULT_METAKERNEL, DEFAULT_REMOTE

    mk = Path(__file__).resolve().parents[1] / DEFAULT_METAKERNEL
    if not mk.is_file():
        pytest.skip("bundled metakernel not on this machine")

    root = short_tmp / "naif"
    plan = build_specs(
        mk,
        kernels_dir=root,
        remote=DEFAULT_REMOTE,
        only=NASA_TEXT_KERNELS,
    )
    fetched = download(plan)
    assert fetched, "nothing downloaded: the tree may already be populated"

    for rel in NASA_TEXT_KERNELS:
        f = root / rel
        assert f.is_file() and f.stat().st_size > 1000
        # real LSK/PCK/SCLK content, not an HTML error page
        assert f.read_bytes().startswith(b"KPL/")
