# Plan: Spec 013

## Constitution check

- I: no data changes. The SGN duplicate key: the first `CNR` entry was always
  overwritten, so removing it changes nothing a user could see.
- II: the print rule protects stdout; a test checks it.
- III: new tests are offline (`tests/test_quality_baseline.py`).
- V: no secrets; the audit and Dependabot need no tokens.
- VI: one linter (ruff) replaces flake8; black and isort stay as formatters to
  avoid churn.

## Design

- `pyproject.toml`: `[tool.ruff]` (strict select, max complexity 10, FastAPI
  `Depends` as an immutable default), legacy block between markers;
  `[tool.mypy]` `strict = true` + legacy `ignore_errors` override between
  markers; pytest `filterwarnings = ["error", ...]`; pinned dev tools.
- `scripts/quality_baseline.py`: `update` regenerates the baseline from actual
  violations (refuses growth); `check` fails on forbidden entries, product-path
  entries, stale or missing entries, growth against the PR base, and stray
  `print()`.
- CI: `lint` (black, isort, ruff, baseline check vs base branch), `type-check`
  (`mypy`), `audit` (`pip-audit --skip-editable`). Ruleset: add `type-check`,
  `audit` as required.
- Product path refactors to meet complexity ≤ 10 and strict typing without
  behaviour change: `federated_search` (plan/run/report helpers),
  `search_variant_studies` (EVA fetch and matching helpers),
  `get_protein_function` (search and linking helpers), species-list cache
  object instead of module globals.
- Security fixes: MD5 cache keys marked `usedforsecurity=False`; silent
  `try/except/pass` → `contextlib.suppress` or debug logging; FastAPI and the
  web test interface bind to 127.0.0.1 by default (Docker sets `HOST=0.0.0.0`);
  stdlib XML parsing kept with a justified `noqa: S314` (expat ≥ 2.4.1).
