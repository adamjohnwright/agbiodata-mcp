# Plan: Spec 014

- `SingleFlight` in `src/adapters/_http_policy.py` (importable by adapters and
  core): a lock-protected dict of key → in-progress call (`Event`, value,
  error). The first caller runs the function; others wait on the event and
  return its value or re-raise its exception. The entry is removed when the
  call ends (success, exception or `BaseException`), so nothing is cached.
- Callers check their cache again inside the flight, so a caller that missed
  the cache just before another flight finished doesn't fetch again.
- `PoliteFetcher.get_json`: key = `ResponseCache._make_key(url, params)` (now a
  staticmethod); collapsed whether or not the cache is on.
- Ensembl/EVA clients: `_make_request` becomes a wrapper; the old body is
  `_request_once`. Cached GETs go through a per-client `SingleFlight` keyed by
  the existing cache key (EVA includes `base_url`).
- `plant_species()` and `get_database_status()`: one flight each, re-checking
  the cache inside.
- Waiters have no timeout of their own: the leader's request has the usual
  HTTP timeouts, and a waiter would otherwise have made the same request.

Constitution check: no new upstream requests (fewer); no contract change; no
stdout; offline deterministic tests.
