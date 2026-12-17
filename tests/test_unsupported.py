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


# -- the per-request guard (lifespan skipped, mounted, other servers) --------


def _apps():
    from src.api.fastapi_server import app as api_app
    from web_test_interface import app as web_app

    return {"api": api_app, "web": web_app}


@pytest.mark.parametrize("name", ["api", "web"])
def test_guard_refuses_requests_when_lifespan_is_skipped(not_opted_in, name):
    # TestClient without `with` does not run lifespan, like `uvicorn --lifespan off`.
    client = fastapi_testclient.TestClient(_apps()[name])
    for path in ["/", "/databases", "/health", "/api/mcp/search_genes"]:
        response = client.get(path)
        assert response.status_code == 503, path
        assert response.json()["success"] is False
        assert "switched off" in response.json()["error"]


@pytest.mark.parametrize("name", ["api", "web"])
def test_guard_refuses_when_mounted_in_another_app(not_opted_in, name):
    from starlette.applications import Starlette

    outer = Starlette()
    outer.mount("/inner", _apps()[name])
    with fastapi_testclient.TestClient(outer) as client:  # outer lifespan only
        response = client.get("/inner/")
    assert response.status_code == 503


def test_web_demo_serves_when_opted_in(opted_in):
    client = fastapi_testclient.TestClient(_apps()["web"])
    assert client.get("/").status_code == 200


@pytest.mark.parametrize("method", ["GET", "PUT", "DELETE"])
def test_switched_off_endpoints_410_for_every_method(opted_in, method):
    with _client() as client:
        response = client.request(method, "/enrichment")
    assert response.status_code == 410


def test_api_module_main_refuses_cleanly():
    proc = _run(["-m", "src.api.fastapi_server"], None)
    assert proc.returncode != 0
    assert "switched off" in proc.stderr
    assert proc.stdout == ""


def test_main_api_without_fastapi_gives_a_clear_message(opted_in, monkeypatch, capsys):
    import importlib.util

    import main as entry

    real = importlib.util.find_spec
    monkeypatch.setattr(
        importlib.util, "find_spec", lambda name, *a: None if name == "fastapi" else real(name, *a)
    )
    import src.api.fastapi_server as api

    def must_not_start():
        raise AssertionError("main() started the API instead of refusing")

    monkeypatch.setattr(api, "main", must_not_start)  # fail, don't hang, without the fix
    monkeypatch.setattr(sys, "argv", ["agbiodata-mcp", "api"])
    monkeypatch.setattr(sys, "path", list(sys.path))  # main() prepends ROOT
    with pytest.raises(SystemExit, match=r"agbiodata-mcp\[api\]"):
        entry.main()


def test_main_web_without_demo_file_gives_a_clear_message(opted_in, monkeypatch, tmp_path):
    import main as entry

    monkeypatch.setattr(entry, "ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["agbiodata-mcp", "web"])
    monkeypatch.setattr(sys, "path", list(sys.path))  # main() prepends ROOT
    with pytest.raises(SystemExit, match="source checkout"):
        entry.main()
