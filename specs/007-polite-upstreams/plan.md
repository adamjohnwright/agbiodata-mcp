# Implementation Plan: Polite, cached access to EBI and Ensembl

**Branch**: `007-polite-upstreams` | **Date**: 2026-12-16 | **Spec**: [spec.md](spec.md)

## Summary

1. **Ensembl and EVA clients** (`src/adapters/ensembl_client.py`, `eva_client.py`), self-contained so bare-name importers keep working:
   - config defaults: `rate_limit=4.0`, `max_retries=1`, `retry_backoff=1.0`, read timeout 25 s with 5 s connect timeout, `retry_statuses=(502, 504)`, `respect_retry_after_header=False`
   - module-level per-host cooldown: 429 (default 60 s) or 503 with `Retry-After` trips it; requests during cooldown raise the client's rate-limit error immediately, with `retry_after`
   - `ResponseCache` bounded (`max_entries`, oldest evicted)
2. **`src/core/upstream.py`**:
   - `USER_AGENT`
   - `shared_ensembl_client()` (cache 1 h) and `shared_eva_client()` (cache 6 h): process-wide singletons with the project User-Agent
   - `polite_get_json(url, params)` for EBI Search: shared session, per-host rate limit, 1 h bounded cache, cooldown, same retry policy
3. **Callers**: `mcp_server.py` drops its `sys.path` hacks and bare imports and uses the shared clients without closing them; `orthologs.py` and `gene_search.py` use the shared clients / `polite_get_json`; `get_database_status` cached 5 min and counts EVA studies from the cached list.

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ Cached data is real upstream data with bounded age |
| II. MCP contract | ✅ No schema changes |
| III. Offline tests | ✅ Fake sessions/responses |
| IV. Fail soft | ✅ Core purpose: bounded retries, fast-fail cooldowns, timeouts |
| VI. Simplicity | ✅ Reuses existing client caches/limiters; no new dependencies |

## Complexity Tracking

None.
