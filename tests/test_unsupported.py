"""The REST API and web demo are switched off unless opted in (spec 015)."""

import subprocess
import sys
from pathlib import Path

import pytest

from src import unsupported

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture
def opted_in(monkeypatch):
    monkeypatch.setenv(unsupported.ENV_VAR, "1")


@pytest.fixture
def not_opted_in(monkeypatch):
    monkeypatch.delenv(unsupported.ENV_VAR, raising=False)


@pytest.mark.parametrize("value", [None, "", "0", "true", "yes", " 1"])
def test_only_exactly_1_opts_in(monkeypatch, value):
    if value is None:
        monkeypatch.delenv(unsupported.ENV_VAR, raising=False)
    else:
        monkeypatch.setenv(unsupported.ENV_VAR, value)
    with pytest.raises(unsupported.UnsupportedComponentError, match="switched off"):
        unsupported.require("thing")


def test_opt_in(opted_in):
    unsupported.require("thing")  # no error


def _run(args, env_value):
    import os

    env = {k: v for k, v in os.environ.items() if k != unsupported.ENV_VAR}
    if env_value is not None:
        env[unsupported.ENV_VAR] = env_value
    return subprocess.run(
        [sys.executable, *args],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


@pytest.mark.parametrize("command", ["api", "web"])
def test_main_refuses_without_opt_in(command):
    proc = _run(["main.py", command], None)
    assert proc.returncode != 0
    assert "switched off" in proc.stderr
    assert proc.stdout == ""


def test_web_demo_script_refuses_without_opt_in():
    proc = _run(["web_test_interface.py"], None)
    assert proc.returncode != 0
    assert "switched off" in proc.stderr


fastapi_testclient = pytest.importorskip("fastapi.testclient")


def _client():
    from src.api.fastapi_server import app

    return fastapi_testclient.TestClient(app)


def test_api_refuses_to_start_without_opt_in(not_opted_in):
    with (
        pytest.raises(unsupported.UnsupportedComponentError, match="REST API"),
        _client(),
    ):
        pass


@pytest.mark.parametrize("path", ["/enrichment", "/blast"])
def test_switched_off_endpoints_answer_410_even_when_opted_in(opted_in, path, monkeypatch):
    import requests

    def no_network(*args, **kwargs):
        raise AssertionError("switched-off endpoint made a request")

    monkeypatch.setattr(requests.Session, "request", no_network)
    with _client() as client:
        response = client.post(path, json={"genes": ["X"], "sequence": "ACGT"})
    assert response.status_code == 410
    body = response.json()
    assert body["success"] is False
    assert "switched off" in body["error"]
