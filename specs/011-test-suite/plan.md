# Plan: Test suite and first periodic review

- `tests/test_tool_implementations.py`: real `AgBioDataMCP` methods with fake
  shared clients installed in `src.core.upstream._shared` (no network).
- `scripts/check_coverage.sh` run in CI after `pytest --cov`; product-path
  include list kept explicit so new core modules are added deliberately.
- Periodic review by an independent subagent (read-only, given AGENTS.md
  checklist and the code, not the author's conclusions); findings triaged here.
