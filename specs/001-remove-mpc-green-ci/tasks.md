# Tasks: Remove dead MPC code and restore a passing test suite

**Input**: [spec.md](spec.md), [plan.md](plan.md)

## Phase 1: Setup

- [x] T001 Record MCP server smoke-test output (initialize, tools/list, one tools/call) as a baseline

## Phase 2: Foundational — package imports (blocks everything)

- [x] T002 Remove `shares`/`mpc_node` imports and exports from `src/__init__.py` and `src/core/__init__.py`; update package docstrings to describe the MCP project
- [x] T003 [P] Delete MPC-only files: `tests/test_mpc.py`, `tests/test_shares.py`, `tests/test_protocols.py`, `run_tests.py`, `examples/demo.py`, `examples/validation_study.py`, `examples/validation_study_results.json`

## Phase 3: US3 — tools work without the hub (P2, but blocks US1 tests)

- [x] T004 [P] `src/tools/enrichment.py`: drop hub param and hub-dependent lookups (empty-hub semantics)
- [x] T005 [P] `src/tools/blast.py`: drop hub param
- [x] T006 [P] `src/tools/expression.py`: drop hub param; `_expand_with_orthologs` identity + TODO
- [x] T007 `src/api/fastapi_server.py`: stop importing/constructing `MPCHub`
- [x] T008 `tests/test_tools.py`: remove hub fixtures and hub-only integration tests; construct tools without hub
- [x] T009 [P] Fix `examples/demo_tools.py`, `examples/demo_cross_database.py` to not use `MPCHub`

## Phase 4: US1 — offline test run passes (P1) 🎯 MVP

- [x] T010 `pyproject.toml`: rename to agbiodata-mcp, real deps/extras, python ≥3.10, pytest config with `live` marker and `-m "not live"` default
- [x] T011 Run tests with network blocked; mark any network-dependent tests `@pytest.mark.live`; fix remaining failures
- [x] T012 `requirements.txt`: align with pyproject (or point to it)

## Phase 5: US2 — CI green (P1)

- [x] T013 `.github/workflows/tests.yml`: matrix 3.10–3.12; black/isort non-blocking; keep flake8 E9/F63/F7/F82 gate and fix any hits
- [x] T014 Push branch, confirm CI passes

## Phase 6: US4 — docs/entry points (P3)

- [x] T015 Rewrite `main.py` as mcp/api/web launcher
- [x] T016 [P] Add "historical: earlier MPC design" note to `docs/*.md`; update README Development section; fix `mcp_server.py` docstring path typo (`agbiodata-mpc`)
- [x] T017 Verify 0 references to removed modules (`grep`), re-run MCP smoke test and compare with T001 baseline

## Dependencies

T002–T003 → T004–T009 → T010–T012 → T013–T014; T015–T017 can follow T011.
