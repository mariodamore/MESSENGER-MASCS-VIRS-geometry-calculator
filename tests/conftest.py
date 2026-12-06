"""Shared pytest configuration.

Markers:
    download: hits the network (a local HTTP server, or the NAIF archive for
        ``test_minimal_kernel_set_downloads_from_naif``). Excluded from the
        default run; opt in with ``pytest -m download`` or ``make test-download``.
        Deselect with ``-m "not download"``.
"""


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "download: hits the network (local mirror or NAIF); opt-in"
    )
