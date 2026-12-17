"""
Shared HTTP politeness policy for upstream clients (Ensembl, EVA, EBI Search).

EBI services are under heavy load, so clients should:
- retry at most once, and only on connection errors and 502/504 (never 429/503);
- back off completely while a host has asked us to (429, or 503 with Retry-After);
- cache responses with a bounded, TTL'd in-memory cache.

Kept dependency-free (stdlib + requests/urllib3) so adapter modules can import
it both as ``src.adapters._http_policy`` and, via sys.path, as ``_http_policy``.
"""

import copy
import hashlib
import json
import time
from collections import OrderedDict
from collections.abc import Callable, Hashable, Sequence
from threading import Event, Lock
from typing import Any, TypeVar, cast

from urllib3.exceptions import ReadTimeoutError
from urllib3.util.retry import Retry


class PoliteRetry(Retry):
    """Retry that never retries a read *timeout*.

    A server too slow to answer within the read timeout is overloaded; asking
    again adds load and doubles the caller's wait. Other read errors (e.g. a
    reused keep-alive connection the server dropped) are still retried.
    """

    def increment(
        self,
        method: str | None = None,
        url: str | None = None,
        response: Any = None,
        error: Exception | None = None,
        _pool: Any = None,
        _stacktrace: Any = None,
    ) -> "PoliteRetry":
        if isinstance(error, ReadTimeoutError):
            # Re-raise as-is so requests reports a ReadTimeout (a slow server),
            # not a ConnectionError ("failed to connect").
            raise error
        return super().increment(method, url, response, error, _pool, _stacktrace)


PROJECT_URL = "https://github.com/adamjohnwright/agbiodata-mcp"
DEFAULT_429_COOLDOWN = 60.0
CONNECT_TIMEOUT = 5.0


def polite_retry(
    max_retries: int = 1,
    backoff: float = 1.0,
    statuses: Sequence[int] = (502, 504),
) -> Retry:
    """Retry policy: connection failures, dropped connections and 502/504; GET only.

    Read timeouts are *not* retried (see PoliteRetry). Never waits on
    Retry-After; callers back off via the host cooldown instead.
    """
    return PoliteRetry(
        total=max_retries,
        connect=max_retries,
        read=max_retries,
        status=max_retries,
        backoff_factor=backoff,
        status_forcelist=tuple(statuses),
        allowed_methods=["GET"],
        respect_retry_after_header=False,
        raise_on_status=False,
    )


def timeouts(read_timeout: float) -> tuple[float, float]:
    """(connect, read) timeout tuple for requests."""
    return (CONNECT_TIMEOUT, float(read_timeout))


def retry_after_seconds(status_code: int, headers: dict[str, str]) -> float | None:
    """How long a host asked us to back off, or None if it didn't.

    429 always triggers a cooldown (default 60 s); 503 only when it carries
    a Retry-After header.
    """
    value = headers.get("Retry-After")
    seconds: float | None = None
    if value is not None:
        try:
            seconds = max(float(value), 0.0)
        except ValueError:
            seconds = None
    if status_code == 429:
        return seconds if seconds is not None else DEFAULT_429_COOLDOWN
    if status_code == 503 and seconds is not None:
        return seconds
    return None


class HostCooldowns:
    """Thread-safe record of hosts that asked us to back off."""

    def __init__(self) -> None:
        self._until: dict[str, float] = {}
        self._lock = Lock()

    def remaining(self, host: str) -> float:
        """Seconds left in this host's cooldown (0 if none)."""
        with self._lock:
            left = self._until.get(host, 0.0) - time.monotonic()
            if left <= 0:
                self._until.pop(host, None)
                return 0.0
            return left

    def trip(self, host: str, seconds: float) -> None:
        with self._lock:
            until = time.monotonic() + seconds
            self._until[host] = max(until, self._until.get(host, 0.0))

    def clear(self) -> None:
        with self._lock:
            self._until.clear()


COOLDOWNS = HostCooldowns()


T = TypeVar("T")


class _Flight:
    __slots__ = ("done", "error", "value")

    def __init__(self) -> None:
        self.done = Event()
        self.value: Any = None
        self.error: BaseException | None = None


def _for_waiter(error: BaseException) -> BaseException:
    """The exception a waiting caller raises for the leader's ``error``."""
    if not isinstance(error, Exception):
        return RuntimeError(f"the shared upstream call was interrupted ({type(error).__name__})")
    try:
        copied = copy.copy(error)
    except Exception:  # an exception type that can't be copied
        return error
    if str(copied) != str(error):  # rebuilt differently (e.g. a rewritten message)
        return error
    copied.__traceback__ = None
    copied.__cause__ = copied.__context__ = None
    return copied


class SingleFlight:
    """Collapse concurrent identical calls into one (spec 014).

    The first caller for a key runs ``fn``; callers that arrive while it is
    running wait and get the same result (or the same exception). Nothing is
    remembered afterwards: caching stays the job of the caller, so ``fn``
    should check the cache first (another flight may have just filled it).

    Waiters share the leader's result object: treat it as read-only. They get
    their own copy of the leader's exception (so tracebacks in logs aren't
    mixed between threads); an interrupt such as KeyboardInterrupt reaches
    only the leader, and waiters get a RuntimeError instead.
    """

    def __init__(self) -> None:
        self._lock = Lock()
        self._flights: dict[Hashable, _Flight] = {}

    def do(self, key: Hashable, fn: Callable[[], T]) -> T:
        with self._lock:
            flight = self._flights.get(key)
            leader = flight is None
            if flight is None:
                flight = self._flights[key] = _Flight()
        if not leader:
            flight.done.wait()
            if flight.error is not None:
                raise _for_waiter(flight.error)
            return cast(T, flight.value)
        try:
            flight.value = fn()
        except BaseException as e:
            flight.error = e
            raise
        finally:
            with self._lock:
                del self._flights[key]
            flight.done.set()
        return cast(T, flight.value)

    def in_flight(self) -> int:
        """How many keys are being fetched now (for tests)."""
        with self._lock:
            return len(self._flights)


class ResponseCache:
    """Bounded in-memory TTL cache (least recently stored entries evicted first)."""

    def __init__(self, ttl: int = 300, max_entries: int = 2000):
        self.ttl = ttl
        self.max_entries = max_entries
        self.cache: OrderedDict[str, tuple[Any, float]] = OrderedDict()
        self.lock = Lock()

    @staticmethod
    def _make_key(*args: Any, **kwargs: Any) -> str:
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True, default=str)
        return hashlib.sha256(key_data.encode()).hexdigest()

    def get(self, key: str) -> Any | None:
        with self.lock:
            item = self.cache.get(key)
            if item is None:
                return None
            value, stored = item
            if time.monotonic() - stored < self.ttl:
                return value
            del self.cache[key]
            return None

    def set(self, key: str, value: Any) -> None:
        with self.lock:
            self.cache[key] = (value, time.monotonic())
            self.cache.move_to_end(key)
            while len(self.cache) > self.max_entries:
                self.cache.popitem(last=False)

    def clear(self) -> None:
        with self.lock:
            self.cache.clear()

    def stats(self) -> dict[str, int]:
        with self.lock:
            return {"size": len(self.cache), "max_entries": self.max_entries}
