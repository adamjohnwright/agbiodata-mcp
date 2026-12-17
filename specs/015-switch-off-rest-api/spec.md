# Spec 015: Switch off the REST API and web demo

**Status**: Implemented · **Origin**: periodic review 2026-12-17, findings 1, 3-6, 9, 20

## Problem

The optional REST API (`src/api/`) returns invented GO-enrichment statistics
(constitution I), has a rate limit any fake API key bypasses, polls NCBI BLAST
every 5 s (NCBI asks for at most once a minute), lists switched-off databases
as working, blocks its event loop on upstream calls, and has no tests. The web
demo (`web_test_interface.py`) reads a result shape that no longer exists and
inserts upstream text into the page unescaped.

The maintainers decided to switch both off and keep the code (as for
login-only adapters, spec 009), rather than fix or delete them.

## Requirements

- **FR-1** The REST API and web demo refuse to start unless
  `AGBIODATA_ENABLE_UNSUPPORTED=1` is set, by every route: `agbiodata-mcp
  api|web` / `main.py api|web`, `python web_test_interface.py`, and serving
  the app directly (`uvicorn src.api.fastapi_server:app`). The message says
  why, points to the review, and names the variable.
- **FR-2** `/enrichment` and `/blast` answer 410 with `success: false` and the
  reason even when opted in, and make no upstream request. Their old handlers
  stay in the file, unrouted.
- **FR-3** The MCP server is unaffected.
- **FR-4** README and AGENTS describe the API and demo as switched off.

## Out of scope

Fixing the API's rate limiting, CORS, error leakage or blocking calls (moot
while switched off).
