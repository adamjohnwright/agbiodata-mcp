"""Shared pytest configuration.

Tests run offline by default: any network access from a test that is not
marked ``@pytest.mark.live`` raises ``NetworkBlocked``. Run live tests with
``pytest -m live``.
"""

import socket

import pytest


class NetworkBlocked(RuntimeError):
    """Raised when an offline test tries to open a network connection."""


def _blocked(*args, **kwargs):
    raise NetworkBlocked(
        "network access is disabled in offline tests; mark the test @pytest.mark.live"
    )


@pytest.fixture(autouse=True)
def _block_network(request, monkeypatch):
    if request.node.get_closest_marker("live"):
        return
    monkeypatch.setattr(socket.socket, "connect", _blocked)
    monkeypatch.setattr(socket.socket, "connect_ex", _blocked)
    monkeypatch.setattr(socket, "create_connection", _blocked)
    monkeypatch.setattr(socket, "getaddrinfo", _blocked)


@pytest.fixture(autouse=True)
def _reset_upstream_state():
    """Shared clients, host cooldowns and the cached species list are
    process-wide; reset them so no test sees another test's state."""
    from src.core import gene_search, upstream

    def reset():
        upstream.reset_shared()
        gene_search._species_cache = None
        gene_search._species_failed_at = 0.0

    reset()
    yield
    reset()
