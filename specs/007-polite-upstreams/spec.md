# Feature Specification: Polite, cached access to EBI and Ensembl

**Feature Branch**: `007-polite-upstreams`
**Created**: 2026-12-16
**Status**: Draft
**Input**: "Shared, cached, rate-limited, back-off-respecting access to EBI and Ensembl services"

## Background

EBI services (Ensembl REST, EBI Search, EVA) have been slow for months,
reportedly under heavy bot load; Ensembl lookups currently take 3–25 s. This
server should not add to that load. Today it does:

- Every tool call creates a new Ensembl/EVA client, so the clients' response
  caches never hit and their rate limiters only space requests within one call.
- The Ensembl client is configured at Ensembl's maximum (15 req/s) and retries
  500/502/503/504 three times with 30 s timeouts: one slow request can become
  four requests and ~2 minutes.
- On HTTP 429 the client raises, but the next call goes straight back to the server.
- `search_variant_studies` downloads all ~1,150 EVA studies on **every** call
  and filters locally; `get_database_status` does the same just to count them.
- EBI Search calls (spec 004) have no cache, rate limit or identifying User-Agent.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Repeat questions don't re-hit EBI (Priority: P1)

**Acceptance Scenarios**:

1. **Given** the same gene lookup, ortholog query or gene search twice within an hour, **When** the second runs, **Then** no upstream request is made.
2. **Given** two `search_variant_studies` calls within 6 h, **When** the second runs, **Then** the EVA study list is not downloaded again.

### User Story 2 - The server backs off when asked (Priority: P1)

**Acceptance Scenarios**:

1. **Given** an upstream answers 429 (or 503 with `Retry-After`), **When** further calls to that host arrive before the retry time, **Then** they fail immediately without contacting the host, with a message saying the service asked us to slow down and when to retry.
2. **Given** a 429, **When** handled, **Then** it is never retried automatically.

### User Story 3 - Bounded load per call (Priority: P2)

**Acceptance Scenarios**:

1. **Given** any upstream request, **When** it fails with a connection error or 502/504, **Then** it is retried at most once, with backoff.
2. **Given** concurrent tool calls, **When** they hit the same host, **Then** they share one rate limit (≤ 4 req/s per host).
3. **Given** a slow host, **When** a request exceeds the read timeout (25 s), **Then** it fails rather than waiting indefinitely.

### User Story 4 - Identifiable traffic (Priority: P3)

1. **Given** any request, **When** sent, **Then** the User-Agent names the project and its URL.

## Requirements *(mandatory)*

- **FR-001**: MCP tools MUST use one shared client per upstream service per process.
- **FR-002**: Responses MUST be cached in memory: gene/ortholog/search/species data 1 h; EVA study list 6 h; status 5 min. Caches MUST be size-bounded.
- **FR-003**: Per-host rate limit MUST be shared across threads (default 4 req/s).
- **FR-004**: 429 and 503+Retry-After MUST put the host in cooldown; calls during cooldown fail fast with an error stating how many seconds to wait.
- **FR-005**: Automatic retries: max 1, only connection errors and 502/504; never 429/503.
- **FR-006**: User-Agent: `agbiodata-mcp/<version> (+https://github.com/adamjohnwright/agbiodata-mcp)`.
- **FR-007**: Offline tests cover caching, cooldown, retry policy and shared clients.

## Success Criteria *(mandatory)*

- **SC-001**: Repeated identical calls → 1 upstream request (was 1 per call).
- **SC-002**: `search_variant_studies` ×10 → 1 EVA download (was 10).
- **SC-003**: Worst-case requests per failing call ≤ 2 (was 4).

## Assumptions

- In-memory caching is sufficient (the server is a long-lived stdio process per user).
- Library users calling `get_ensembl_plants_client()` directly keep current behaviour apart from the safer retry policy.
