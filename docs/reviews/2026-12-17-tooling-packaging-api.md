# Periodic review 2026-12-17: tooling, packaging, REST API, examples

- **Scope**: CI workflow, Dependabot and pre-commit config, `scripts/`,
  `pyproject.toml` (tool config and packaging), `main.py`, `Dockerfile`,
  `docker-compose.yml`, `src/api/` (optional REST API), `web_test_interface.py`,
  `examples/`, README and docs. The MCP product path was reviewed on
  2026-12-16 and was not repeated.
- **Reviewer**: Claude Code subagent (Opus 5.5), separate session from the
  author; read-only. Installed the package non-editable in a throwaway venv,
  built the Docker image, ran the API with FastAPI's TestClient and the
  examples with sockets blocked. No live upstream calls.
- **Triggered by**: 8 PRs merged since the last review (#15–#22); it was due
  after #19. The PR-template checkbox was not acted on for the Dependabot
  PRs, which have no template.
- **Maintainer decision**: the REST API and web demo are switched off with
  their code kept (as for login-only adapters, spec 009), not fixed or
  removed.

| # | Sev. | Finding | Outcome |
|---|------|---------|---------|
| 1 | High | `POST /enrichment` returns invented p-values (assumed background, `fold_enrichment=1.0`) and hides failed lookups as "no enrichment" (constitution I) | Done, spec 015: endpoint switched off. |
| 2 | High | Docker image's CMD runs one health pass and exits; compose `restart: unless-stopped` loops it, polling five upstreams (one inactive); healthcheck does the same every 30 s; nothing listens on the documented port | Done, spec 016: image runs the MCP server (stdio); no healthcheck; no restart loop; CI smoke-tests the image offline. |
| 3 | Med | REST API rate limit bypassed by any `X-API-Key` or a spoofed `X-Forwarded-For`; BLAST polls NCBI every 5 s with no `tool` | Done, spec 015: API switched off (rate limiting and BLAST not fixed). |
| 4 | Med | Blocking `requests` calls inside `async def` API handlers stall every request | Done, spec 015: API switched off. |
| 5 | Med | `/databases` reports inactive sources as working; unsupported `database` returns 200 with no results | Done, spec 015: API switched off. |
| 6 | Med | No tests for `src/api/` or the web demo | Done, spec 015: switched off and marked unsupported; tests cover the switch. |
| 7 | Med | Warnings-as-errors gate bypassable (`ignore:.....:Warning`, `-o filterwarnings=`, `resetwarnings`/`simplefilter("default")`/`catch_warnings(action=)`, root `conftest.py` unscanned) | Planned, spec 017: close the gaps plus a canary test that must fail on our own warning. |
| 8 | Med | Coverage floors (`fail_under`, the script's 94) can be lowered without CI noticing; gate files are self-modifiable | Planned, spec 017: floors compared with base; also the `.venv/bin/python` stand-in found in PR #23 review (fixed there: `.venv` ignored when `CI` is set). Known limit to record in spec 017: PR test code runs before the gate and can write `$GITHUB_ENV` (`CI`, `PYTHON`), `.coverage` or gate files; no script-only fix exists, so adversarial review must check test code for this. CODEOWNERS with required review rejected: one maintainer could not merge their own PRs; adversarial review covers gate edits. |
| 9 | Med | Web demo reads a result shape that no longer exists ("SoyBase: 0 genes" for every search), lacks `get_protein_function`, inserts upstream text into `innerHTML` unescaped | Done, spec 015: switched off. |
| 10 | Med | Packaging installs top-level `src`, `main`, `mcp_server`; hardcoded package list; `agbiodata-mcp web` crashes after install; `api` without the extra gives a raw ImportError | Done, spec 016: CI installs the package non-editable and smoke-tests it; a test checks the package list; `api`/`web` give clear messages (missing extra, demo not installed). Renaming to an `agbiodata_mcp` package deferred (large, touches every import). |
| 11 | Med | Constitution II requires a changelog; there is none; `MANIFEST.in` lists missing files | Fixed in PR #23: `CHANGELOG.md`, PR-template checkbox, AGENTS checklist; `MANIFEST.in` entries for missing files removed. |
| 12 | Low-Med | Examples report success with no network, use switched-off sources, crash on failure paths, are collected by pytest as `test_*.py` | Planned, spec 018: rewrite the useful ones against the MCP tools with a non-zero exit on failure; switch off or rename the rest. |
| 13 | Low | README tables: Ensembl Compara row garbled; `get_protein_function` missing from Available Tools | Fixed in PR #23. |
| 14 | Low | Compose environment settings are read only by `src/config.py`, which nothing imports | Done, spec 016: removed from compose (and the unused Redis service). |
| 15 | Low | `check_coverage.sh` defaults to `python` (missing on some hosts); whole-codebase failure message sent to `/dev/null` | Fixed in PR #23: uses `.venv/bin/python` when present; prints the labelled total and the failure. |
| 16 | Low | A local `pip install .` leaves `build/`, which the baseline check then scans (50 problems) | Planned, spec 017: `build`, `dist` excluded. |
| 17 | Low | No `.dockerignore`; dev stage installs unpinned tools and flake8; image says version 1.0.0 | Done, spec 016: `.dockerignore`; dev stage installs `.[dev]`; OCI labels, no stale version. |
| 18 | Low | Workflow has no `permissions:` block | Planned, spec 017: `contents: read`. Tag pins kept (repo convention; Dependabot updates them). |
| 19 | Low | `@no_type_check` not rejected; allowed mypy keys' values not checked; docstring says `main.py` is scanned for prints | Planned, spec 017. |
| 20 | Low | API leaks `str(e)` in 500s; CORS `*` with credentials; hardcoded demo key unlocks `/metrics`; documented limits differ from code; `setup.py` mentions a missing extra | Done, spec 015: API switched off; not fixed. `setup.py` text: done, spec 016. |
| 21 | Low | (Found in PR #25 review.) The server drops replies still in flight when stdin reaches EOF, so a one-shot pipe (`cmd < requests.jsonl`) can lose answers; real MCP clients keep stdin open | Planned: follow-up spec (finish in-flight requests before shutdown). The smoke test keeps stdin open like a client. |

Held up: non-editable install and the Docker image both serve 9 tools over
stdio with nothing but JSON-RPC on stdout; offline suite passes; baseline
check fails closed (missing base ref, mypy crash, missing python/coverage);
ruff config weakening is caught by the independent config; coverage counts
unimported files; pre-commit uses the dev-extra pins; API and demo bind
127.0.0.1 by default.
