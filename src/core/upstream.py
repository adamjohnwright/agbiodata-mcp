"""
Shared, polite access to upstream services (spec 007).

EBI services (Ensembl REST, EBI Search, EVA) are overloaded and fighting bot
traffic. Everything here aims to send as few requests as possible:

- one long-lived client per service per process, so caches and rate limits
  are shared across tool calls instead of starting fresh each time;
- long cache lifetimes for data that changes only at release time;
- a clear User-Agent naming this project;
- host-wide back-off when a server answers 429 (or 503 with Retry-After);
- at most one retry, on gateway errors only (see src/adapters/_http_policy.py).
"""

import time
from collections.abc import Callable
from threading import Lock
from typing import TYPE_CHECKING, Any, TypeVar, cast
from urllib.parse import urlsplit

import requests
from requests.adapters import HTTPAdapter

from src.adapters._http_policy import (
    COOLDOWNS,
    PROJECT_URL,
    ResponseCache,
    SingleFlight,
    polite_retry,
    retry_after_seconds,
    timeouts,
)

try:
    from importlib.metadata import version as _pkg_version

    _VERSION = _pkg_version("agbiodata-mcp")
except Exception:  # not installed (e.g. run from a checkout)
    _VERSION = "dev"

if TYPE_CHECKING:
    from src.adapters.ensembl_client import EnsemblPlantsClient
    from src.adapters.eva_client import EVAClient

T = TypeVar("T")

USER_AGENT = f"agbiodata-mcp/{_VERSION} (+{PROJECT_URL})"

ENSEMBL_CACHE_TTL = 3600  # Ensembl data changes only at release time
EVA_CACHE_TTL = 6 * 3600  # the EVA study list changes rarely
EBI_SEARCH_CACHE_TTL = 3600
EBI_SEARCH_RATE = 2.0  # requests per second
UNIPROT_CACHE_TTL = 24 * 3600  # entries change at most once per release (8 weeks)
UNIPROT_RATE = 2.0


class UpstreamBusy(Exception):
    """The host asked us to back off; the call was not made."""

    def __init__(self, host: str, seconds: float):
        super().__init__(
            f"{host} asked clients to back off; retry after {int(seconds) + 1} seconds."
        )
        self.host = host
        self.seconds = seconds

    def __reduce__(self) -> tuple[type["UpstreamBusy"], tuple[str, float]]:
        # Rebuild from host and seconds (copy and pickle would otherwise pass
        # only the message), so single-flight waiters get their own copy.
        return (type(self), (self.host, self.seconds))


class _MinInterval:
    """Thread-safe spacing between requests."""

    def __init__(self, per_second: float):
        self.interval = 1.0 / per_second
        self.next_at = 0.0
        self.lock = Lock()

    def wait(self) -> None:
        with self.lock:
            now = time.monotonic()
            if self.next_at > now:
                time.sleep(self.next_at - now)
                now = self.next_at
            self.next_at = now + self.interval


class PoliteFetcher:
    """GET JSON with caching, spacing, host back-off and the polite retry policy."""

    def __init__(
        self,
        session: Any = None,
        cache_ttl: int = EBI_SEARCH_CACHE_TTL,
        rate: float = EBI_SEARCH_RATE,
        timeout: float = 20,
    ):
        if session is None:
            session = requests.Session()
            adapter = HTTPAdapter(max_retries=polite_retry())
            session.mount("http://", adapter)
            session.mount("https://", adapter)
            session.headers.update({"User-Agent": USER_AGENT, "Accept": "application/json"})
        self.session = session
        self.cache = ResponseCache(cache_ttl) if cache_ttl > 0 else None
        self.spacing = _MinInterval(rate)
        self.timeout = timeout
        self._flights = SingleFlight()

    def get_json(self, url: str, params: dict[str, Any] | None = None) -> Any:
        """Return parsed JSON. Raises UpstreamBusy, requests.RequestException or ValueError.

        Concurrent identical calls share one request (spec 014).
        """
        key = ResponseCache._make_key(url, params)
        return self._flights.do(key, lambda: self._get_once(url, params, key))

    def _get_once(self, url: str, params: dict[str, Any] | None, key: str) -> Any:
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached

        host = urlsplit(url).netloc
        wait = COOLDOWNS.remaining(host)
        if wait > 0:
            raise UpstreamBusy(host, wait)

        self.spacing.wait()
        response = self.session.get(url, params=params, timeout=timeouts(self.timeout))
        backoff = retry_after_seconds(response.status_code, response.headers or {})
        if backoff is not None:
            COOLDOWNS.trip(host, backoff)
            raise UpstreamBusy(host, backoff)
        response.raise_for_status()
        payload = response.json()
        if self.cache is not None:
            self.cache.set(key, payload)
        return payload


_lock = Lock()
_shared: dict[str, Any] = {}


def _get_or_create(name: str, factory: Callable[[], T]) -> T:
    with _lock:
        if name not in _shared:
            _shared[name] = factory()
        return cast(T, _shared[name])


def shared_ensembl_client() -> "EnsemblPlantsClient":
    """The process-wide Ensembl Plants REST client (never close it)."""

    def make() -> "EnsemblPlantsClient":
        from dataclasses import replace

        from src.adapters.ensembl_client import SERVER_CONFIGS, EnsemblPlantsClient, EnsemblServer

        server = EnsemblServer.ENSEMBL_PLANTS
        config = replace(SERVER_CONFIGS[server], cache_ttl=ENSEMBL_CACHE_TTL)
        client = EnsemblPlantsClient(server, config=config)
        client.session.headers["User-Agent"] = USER_AGENT
        return client

    return _get_or_create("ensembl", make)


def shared_eva_client() -> "EVAClient":
    """The process-wide EVA REST client (never close it)."""

    def make() -> "EVAClient":
        from src.adapters.eva_client import EVAClient, EVAConfig

        client = EVAClient(config=EVAConfig(cache_ttl=EVA_CACHE_TTL))
        client.session.headers["User-Agent"] = USER_AGENT
        return client

    return _get_or_create("eva", make)


def ebi_search_fetcher() -> PoliteFetcher:
    """The process-wide fetcher for EBI Search."""
    return _get_or_create("ebi_search", PoliteFetcher)


def uniprot_fetcher() -> PoliteFetcher:
    """The process-wide fetcher for the UniProt REST API (spec 012)."""
    return _get_or_create(
        "uniprot",
        lambda: PoliteFetcher(cache_ttl=UNIPROT_CACHE_TTL, rate=UNIPROT_RATE, timeout=30),
    )


def reset_shared() -> None:
    """Forget shared clients and host back-offs (for tests)."""
    with _lock:
        _shared.clear()
    COOLDOWNS.clear()
