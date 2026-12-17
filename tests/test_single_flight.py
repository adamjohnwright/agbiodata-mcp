"""Concurrent identical calls share one upstream request (spec 014).

The tests are deterministic: the upstream call blocks until every other
caller is waiting on the flight, so without single-flight they would each
reach the upstream (and the wait for waiters would time out).
"""

import threading
import time
from concurrent.futures import ThreadPoolExecutor

import pytest
import requests

from src.adapters import _http_policy
from src.adapters._http_policy import SingleFlight
from src.core.upstream import PoliteFetcher

N = 6
TIMEOUT = 5.0


class CountingEvent(threading.Event):
    """An Event that counts callers waiting on it."""

    waiting = 0
    lock = threading.Lock()

    def wait(self, timeout=None):
        with CountingEvent.lock:
            CountingEvent.waiting += 1
        return super().wait(timeout)


@pytest.fixture(autouse=True)
def counting_events(monkeypatch):
    CountingEvent.waiting = 0
    monkeypatch.setattr(_http_policy, "Event", CountingEvent)


class Gate:
    """Blocks the upstream call until the followers are waiting."""

    def __init__(self, followers=N - 1):
        self.followers = followers
        self.calls = 0
        self.lock = threading.Lock()

    def enter(self):
        with self.lock:
            self.calls += 1
        deadline = time.monotonic() + TIMEOUT
        while CountingEvent.waiting < self.followers:
            if time.monotonic() > deadline:
                raise AssertionError(
                    f"only {CountingEvent.waiting} of {self.followers} callers waited; "
                    "concurrent calls were not collapsed"
                )
            time.sleep(0.005)


def run_all(fn, n=N):
    with ThreadPoolExecutor(n) as pool:
        futures = [pool.submit(fn) for _ in range(n)]
        return [f.exception(timeout=TIMEOUT * 2) or f.result() for f in futures]


# -- the helper itself ------------------------------------------------------


def test_one_call_all_get_same_value():
    sf, gate = SingleFlight(), Gate()

    def fn():
        gate.enter()
        return {"v": 1}

    results = run_all(lambda: sf.do("k", fn))
    assert gate.calls == 1
    assert all(r is results[0] for r in results)
    assert sf.in_flight() == 0


def test_error_reaches_every_caller_and_is_not_remembered():
    sf, gate = SingleFlight(), Gate()

    def fail():
        gate.enter()
        raise ValueError("boom")

    results = run_all(lambda: sf.do("k", fail))
    assert gate.calls == 1
    assert all(isinstance(r, ValueError) for r in results)
    assert sf.in_flight() == 0
    # Nothing is cached: the next call runs again.
    assert sf.do("k", lambda: 2) == 2


def test_waiters_get_their_own_copy_of_the_error():
    from src.adapters.ensembl_client import EnsemblAPIError

    sf, gate = SingleFlight(), Gate()
    original = []

    def fail():
        gate.enter()
        error = EnsemblAPIError("bad", status_code=400)
        original.append(error)
        raise error

    results = run_all(lambda: sf.do("k", fail))
    assert sum(r is original[0] for r in results) == 1  # the leader's own
    for r in results:
        assert type(r) is EnsemblAPIError
        assert str(r) == "bad"
        assert r.status_code == 400
        assert r.__context__ is None or r is original[0]


def test_waiters_get_their_own_upstream_busy():
    from src.core.upstream import UpstreamBusy

    sf, gate = SingleFlight(), Gate()
    original = []

    def busy():
        gate.enter()
        error = UpstreamBusy("www.ebi.ac.uk", 30.0)
        original.append(error)
        raise error

    results = run_all(lambda: sf.do("k", busy))
    assert sum(r is original[0] for r in results) == 1
    for r in results:
        assert type(r) is UpstreamBusy
        assert (r.host, r.seconds, str(r)) == ("www.ebi.ac.uk", 30.0, str(original[0]))


def test_copy_with_a_different_message_falls_back_to_the_original():
    from src.adapters._http_policy import _for_waiter

    class Prefixed(Exception):
        def __init__(self, detail):
            super().__init__(f"upstream said: {detail}")

    error = Prefixed("down")
    assert _for_waiter(error) is error


def test_interrupt_reaches_only_the_leader():
    sf, gate = SingleFlight(), Gate()

    def interrupted():
        gate.enter()
        raise KeyboardInterrupt

    results = run_all(lambda: sf.do("k", interrupted))
    assert sum(isinstance(r, KeyboardInterrupt) for r in results) == 1
    assert sum(isinstance(r, RuntimeError) for r in results) == N - 1


def test_finished_flight_is_not_reused():
    sf = SingleFlight()
    calls = []
    for i in range(3):
        sf.do("k", lambda i=i: calls.append(i))
    assert calls == [0, 1, 2]


def test_different_keys_do_not_wait_for_each_other():
    sf = SingleFlight()
    release = threading.Event()
    started = threading.Event()

    def slow():
        started.set()
        release.wait(TIMEOUT)
        return "slow"

    with ThreadPoolExecutor(2) as pool:
        first = pool.submit(sf.do, "a", slow)
        assert started.wait(TIMEOUT)
        assert sf.do("b", lambda: "fast") == "fast"  # not blocked by "a"
        release.set()
        assert first.result(TIMEOUT) == "slow"


def test_base_exception_still_releases_waiters():
    sf = SingleFlight()

    def interrupted():
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        sf.do("k", interrupted)
    assert sf.in_flight() == 0
    assert sf.do("k", lambda: "ok") == "ok"


# -- where it is used -------------------------------------------------------


class Response:
    def __init__(self, payload, status=200):
        self.payload = payload
        self.status_code = status
        self.headers = {}
        self.text = ""

    def json(self):
        return self.payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code}", response=self)


class GatedSession:
    def __init__(self, gate, payload=None, status=200):
        self.gate = gate
        self.payload = payload if payload is not None else {"ok": True}
        self.status = status
        self.headers = {}

    def get(self, url, params=None, timeout=None, **kwargs):
        self.gate.enter()
        return Response(self.payload, self.status)

    post = get

    def mount(self, *args):
        pass

    def close(self):
        pass


URL = "https://rest.uniprot.org/uniprotkb/search"


@pytest.mark.parametrize("cache_ttl", [3600, 0])
def test_polite_fetcher_collapses_identical_requests(cache_ttl):
    gate = Gate()
    fetcher = PoliteFetcher(session=GatedSession(gate), cache_ttl=cache_ttl, rate=1000)
    results = run_all(lambda: fetcher.get_json(URL, {"query": "x"}))
    assert gate.calls == 1
    assert all(r == {"ok": True} for r in results)


def test_polite_fetcher_shares_errors():
    gate = Gate()
    fetcher = PoliteFetcher(session=GatedSession(gate, status=500), rate=1000)
    results = run_all(lambda: fetcher.get_json(URL, {"query": "x"}))
    assert gate.calls == 1
    assert all(isinstance(r, requests.HTTPError) for r in results)


def test_polite_fetcher_different_params_are_separate():
    gate = Gate(followers=0)
    fetcher = PoliteFetcher(session=GatedSession(gate), rate=1000)
    fetcher.get_json(URL, {"query": "a"})
    fetcher.get_json(URL, {"query": "b"})
    fetcher.get_json(URL, {"query": "a"})  # cached
    assert gate.calls == 2


def _ensembl(gate, **kw):
    from src.adapters.ensembl_client import EnsemblPlantsClient

    client = EnsemblPlantsClient(**kw)
    client.session = GatedSession(gate, payload={"id": "X"})
    client.rate_limiter.wait = lambda: None
    return client


def _eva(gate, **kw):
    from src.adapters.eva_client import EVAClient

    client = EVAClient(**kw)
    client.session = GatedSession(gate, payload={"response": []})
    client.rate_limiter.wait = lambda: None
    return client


@pytest.mark.parametrize("make", [_ensembl, _eva], ids=["ensembl", "eva"])
def test_client_collapses_cached_gets(make):
    gate = Gate()
    client = make(gate)
    run_all(lambda: client._make_request("lookup/id/X"))
    assert gate.calls == 1


@pytest.mark.parametrize("make", [_ensembl, _eva], ids=["ensembl", "eva"])
def test_client_does_not_collapse_posts_or_uncached(make):
    # POSTs, and GETs with caching off, keep their own requests.
    gate = Gate(followers=0)
    client = make(gate)
    for _ in range(2):
        client._make_request("x", method="POST", data={"ids": ["X"]})
    assert gate.calls == 2

    gate = Gate(followers=0)
    client = make(gate, enable_cache=False)
    for _ in range(2):
        client._make_request("x")
    assert gate.calls == 2


def test_eva_override_base_url_is_part_of_the_key():
    gate = Gate(followers=0)
    client = _eva(gate)
    client._make_request("x")
    client._make_request("x", base_url="https://www.ebi.ac.uk/eva/webservices/identifiers")
    assert gate.calls == 2


def test_species_list_fetched_once(monkeypatch):
    from src.core import gene_search, upstream

    gate = Gate()

    class Client:
        def get_species_list(self, division):
            gate.enter()
            return [{"name": "zea_mays"}]

    monkeypatch.setattr(upstream, "shared_ensembl_client", Client)
    results = run_all(gene_search.plant_species)
    assert gate.calls == 1
    assert all(r == [{"name": "zea_mays"}] for r in results)


def test_species_list_failure_shared_and_remembered(monkeypatch):
    from src.core import gene_search, upstream

    gate = Gate()

    class Client:
        def get_species_list(self, division):
            gate.enter()
            raise requests.ConnectionError("down")

    monkeypatch.setattr(upstream, "shared_ensembl_client", Client)
    results = run_all(gene_search.plant_species)
    assert gate.calls == 1
    assert all(isinstance(r, requests.ConnectionError) for r in results)
    # The failure is remembered: no new request within SPECIES_RETRY_AFTER.
    with pytest.raises(RuntimeError, match="recent fetch failed"):
        gene_search.plant_species()
    assert gate.calls == 1


def test_status_checked_once():
    from mcp_server import AgBioDataMCP

    server = AgBioDataMCP()
    gate = Gate()

    def check():
        gate.enter()
        return {"ebi_search": {"online": True}}

    server._check_databases = check
    results = run_all(server.get_database_status)
    assert gate.calls == 1
    assert all(r is results[0] for r in results)
    server.get_database_status()  # within STATUS_TTL: cached
    assert gate.calls == 1
