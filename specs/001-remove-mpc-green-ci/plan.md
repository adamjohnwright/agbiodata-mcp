# Implementation Plan: Remove dead MPC code and restore a passing test suite

**Branch**: `001-remove-mpc-green-ci` | **Date**: 2026-12-15 | **Spec**: [spec.md](spec.md)

## Summary

Delete everything that exists only to exercise the removed MPC simulation,
drop the `MPCHub` dependency from the three federated tools (keeping their
current behaviour, which is the empty-hub path), fix packaging so the test
install pulls in what the code imports, mark network tests as `live`, and
make CI's test jobs meaningful while demoting style checks to non-blocking.

## Technical Context

**Language/Version**: Python 3.10–3.12
**Primary Dependencies**: requests, aiohttp, FastAPI/uvicorn (optional REST API)
**Testing**: pytest + pytest-asyncio
**Target Platform**: stdio MCP server (any OS); optional REST API (Linux/Docker)
**Project Type**: single project (library + MCP server)
**Constraints**: no change to MCP tool names/schemas/behaviour (FR-008)

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data, honest claims | ✅ Removes simulated MPC code; docs updated to match reality |
| II. MCP protocol correctness | ✅ `mcp_server.py` untouched except none; smoke test before/after |
| III. Offline tests | ✅ This feature establishes the `live` marker and offline default |
| IV. Fail soft | ➖ Not affected |
| V. Secrets | ✅ No credentials introduced |
| VI. Simplicity | ✅ Net deletion; no new abstractions |

## Key Decisions

1. **Hub removal semantics.** In every production call site `MPCHub()` is
   created empty, so `hub.get_databases()` is `[]` and `hub.exists()` is
   `False`. The tools are rewritten to the empty-hub branch exactly:
   - `_find_databases_with_genes` → removed; callers fall through to
     "all databases with a matching tool".
   - `_map_gene_ids` → pass gene IDs through unchanged.
   - `FederatedExpression._expand_with_orthologs` → with an empty hub it never
     added anything; keep as identity and record a follow-up (real ortholog
     expansion via PANTHER) rather than changing behaviour here.
   Constructors become `__init__(self, registry=None)`.
2. **Deletions** (MPC-only): `tests/test_mpc.py`, `tests/test_shares.py`,
   `tests/test_protocols.py`, `run_tests.py`, `examples/demo.py`,
   `examples/validation_study.py`, `examples/validation_study_results.json`.
   Hub-only integration tests in `tests/test_tools.py` are removed.
3. **`main.py`**: reduce to `mcp` (stdio server, default), `api` (FastAPI) and
   `web` (test UI) subcommands.
4. **Packaging**: rename distribution to `agbiodata-mcp`; runtime deps
   `requests`, `aiohttp`; extras `api` (fastapi, uvicorn, pydantic) and
   `test` (pytest, pytest-asyncio, pytest-cov, plus api deps so API tests
   import). Register the `live` marker and default `-m "not live"` in
   pytest config. `requires-python >=3.10`.
5. **CI**: matrix 3.10–3.12; lint job keeps the syntax/undefined-name flake8
   gate (real bugs) but black/isort become `continue-on-error` until a
   formatting feature lands.
6. **Docs**: README Development section updated; `docs/DESIGN.md`,
   `COMPARISON.md`, `CRITICAL_ASSESSMENT.md` get a header noting they describe
   the earlier MPC design.

## Project Structure

```text
mcp_server.py          # MCP stdio server (unchanged)
main.py                # rewritten entry point
src/__init__.py        # MPC imports removed
src/core/__init__.py   # MPC imports removed
src/tools/{blast,enrichment,expression}.py  # hub removed
src/api/fastapi_server.py                   # hub removed
tests/                 # MPC-only tests deleted; live marker applied
examples/              # MPC-only demos deleted; others fixed
pyproject.toml, requirements.txt, .github/workflows/tests.yml
```

## Complexity Tracking

None — this feature only removes complexity.

## Follow-ups (out of scope)

- Real ortholog expansion in `FederatedExpression`.
- Repo-wide black/isort formatting, then make lint blocking.
- Migrate `mcp_server.py` to the official MCP Python SDK and current protocol version.
