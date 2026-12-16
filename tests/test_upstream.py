"""Offline tests for polite upstream access (spec 007)."""

import pytest
import requests

from src.adapters._http_policy import (
    COOLDOWNS,
    ResponseCache,
    polite_retry,
    retry_after_seconds,
)
from src.core import upstream
from src.core.upstream import USER_AGENT, PoliteFetcher, UpstreamBusy


@pytest.fixture(autouse=True)
def clean_state():
    upstream.reset_shared()
    yield
    upstream.reset_shared()


class FakeResponse:
    def __init__(self, payload=None, status=200, headers=None):
        self.payload = payload if payload is not None else {"ok": True}
        self.status_code = status
        self.headers = headers or {}
        self.text = ""
        self.ok = status < 400

    def json(self):
        return self.payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} error", response=self)


class FakeSession:
    def __init__(self, responses):
        self.responses = list(responses)
        self.calls = []
        self.headers = {}

    def get(self, url, params=None, timeout=None, **kwargs):
        self.calls.append((url, params, timeout))
        return self.responses.pop(0) if len(self.responses) > 1 else self.responses[0]

    post = get

    def mount(self, *args):
        pass

    def close(self):
        pass


URL = "https://www.ebi.ac.uk/ebisearch/ws/rest/x"


# --- policy primitives -------------------------------------------------------


def test_retry_policy_is_conservative():
    retry = polite_retry()
    assert retry.total == 1
    assert set(retry.status_forcelist) == {502, 504}
    assert 429 not in retry.status_forcelist and 503 not in retry.status_forcelist
    assert retry.respect_retry_after_header is False


@pytest.mark.parametrize(
    "status,headers,expected",
    [
        (429, {}, 60.0),
        (429, {"Retry-After": "7"}, 7.0),
        (503, {"Retry-After": "30"}, 30.0),
        (503, {}, None),
        (500, {"Retry-After": "30"}, None),
        (200, {}, None),
        (429, {"Retry-After": "soon"}, 60.0),
    ],
)
def test_retry_after_seconds(status, headers, expected):
    assert retry_after_seconds(status, headers) == expected


def test_cache_is_bounded_and_expires(monkeypatch):
    cache = ResponseCache(ttl=10, max_entries=3)
    for i in range(5):
        cache.set(str(i), i)
    assert cache.stats()["size"] == 3
    assert cache.get("0") is None and cache.get("4") == 4

    import src.adapters._http_policy as policy

    now = policy.time.monotonic()
    monkeypatch.setattr(policy.time, "monotonic", lambda: now + 11)
    assert cache.get("4") is None


# --- PoliteFetcher (EBI Search) ---------------------------------------------


def test_fetcher_caches_identical_requests():
    session = FakeSession([FakeResponse({"n": 1})])
    fetcher = PoliteFetcher(session, cache_ttl=60, rate=1000)
    assert fetcher.get_json(URL, {"q": "a"}) == {"n": 1}
    assert fetcher.get_json(URL, {"q": "a"}) == {"n": 1}
    assert len(session.calls) == 1
    fetcher.get_json(URL, {"q": "b"})
    assert len(session.calls) == 2


def test_fetcher_uses_connect_and_read_timeouts():
    session = FakeSession([FakeResponse()])
    PoliteFetcher(session, cache_ttl=0, rate=1000, timeout=20).get_json(URL)
    assert session.calls[0][2] == (5.0, 20.0)


def test_429_trips_cooldown_and_later_calls_fail_fast():
    session = FakeSession([FakeResponse(status=429, headers={"Retry-After": "120"})])
    fetcher = PoliteFetcher(session, cache_ttl=0, rate=1000)
    with pytest.raises(UpstreamBusy) as err:
        fetcher.get_json(URL)
    assert "retry after" in str(err.value)
    with pytest.raises(UpstreamBusy):
        fetcher.get_json(URL)
    assert len(session.calls) == 1  # second call never left the process
    assert COOLDOWNS.remaining("www.ebi.ac.uk") > 100


def test_503_without_retry_after_is_plain_error():
    session = FakeSession([FakeResponse(status=503)])
    fetcher = PoliteFetcher(session, cache_ttl=0, rate=1000)
    with pytest.raises(requests.HTTPError):
        fetcher.get_json(URL)
    assert COOLDOWNS.remaining("www.ebi.ac.uk") == 0


def test_default_fetcher_sends_project_user_agent():
    fetcher = PoliteFetcher()
    assert fetcher.session.headers["User-Agent"] == USER_AGENT
    assert USER_AGENT.startswith("agbiodata-mcp/")
    assert "github.com/adamjohnwright/agbiodata-mcp" in USER_AGENT


def test_search_genes_reports_busy_host():
    from src.core.gene_search import search_genes

    session = FakeSession([FakeResponse(status=429)])
    result = search_genes("DREB1", session=session)
    assert result["success"] is False and "busy" in result["error"]


# --- shared clients ----------------------------------------------------------


def test_shared_clients_are_singletons_with_long_caches():
    ens = upstream.shared_ensembl_client()
    assert ens is upstream.shared_ensembl_client()
    assert ens.cache.ttl == upstream.ENSEMBL_CACHE_TTL
    assert ens.session.headers["User-Agent"] == USER_AGENT
    assert ens.config.rate_limit <= 4.0

    eva = upstream.shared_eva_client()
    assert eva is upstream.shared_eva_client()
    assert eva.cache.ttl == upstream.EVA_CACHE_TTL
    assert upstream.ebi_search_fetcher() is upstream.ebi_search_fetcher()


def test_ensembl_client_cooldown_fails_fast():
    from src.adapters.ensembl_client import EnsemblRateLimitError

    client = upstream.shared_ensembl_client()
    session = FakeSession([FakeResponse(status=429, headers={"Retry-After": "30"})])
    client.session = session
    with pytest.raises(EnsemblRateLimitError):
        client._make_request("lookup/id/X")
    with pytest.raises(EnsemblRateLimitError):
        client._make_request("lookup/id/Y")
    assert len(session.calls) == 1


def test_ensembl_client_caches():
    client = upstream.shared_ensembl_client()
    session = FakeSession([FakeResponse({"id": "X"})])
    client.session = session
    client._make_request("lookup/id/X")
    client._make_request("lookup/id/X")
    assert len(session.calls) == 1


def test_eva_study_list_downloaded_once_for_repeated_searches():
    from mcp_server import AgBioDataMCP

    payload = {
        "response": [
            {
                "result": [
                    {
                        "id": "PRJEB1",
                        "name": "Maize diversity",
                        "speciesScientificName": "Zea mays",
                    },
                    {"id": "PRJEB2", "name": "Human", "speciesScientificName": "Homo sapiens"},
                ]
            }
        ]
    }
    client = upstream.shared_eva_client()
    session = FakeSession([FakeResponse(payload)])
    client.session = session

    app = AgBioDataMCP()
    for _ in range(10):
        result = app.search_variant_studies("maize")
        assert result["success"] and result["count"] == 1
    assert len(session.calls) == 1


def test_database_status_is_cached(monkeypatch):
    from mcp_server import AgBioDataMCP

    app = AgBioDataMCP()
    calls = []
    monkeypatch.setattr(app, "_check_databases", lambda: calls.append(1) or {"success": True})
    app.get_database_status()
    app.get_database_status()
    assert len(calls) == 1
