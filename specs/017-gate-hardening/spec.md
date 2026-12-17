# Spec 017: Close gaps in the quality gates

**Status**: Implemented · **Origin**: periodic review 2026-12-17, findings 7, 8, 16, 18, 19 (and the PR #23 review note on CI environment)

## Problem

The spec-013 gates could be weakened without `quality_baseline.py check`
noticing: a warning filter like `ignore:..........:Warning` passed the
"exact message" rule; `addopts = ["-o", "filterwarnings=ignore"]` was allowed;
tests could call `resetwarnings()`, `simplefilter("default")`,
`catch_warnings(action="ignore")` or `addinivalue_line("filterwarnings", ...)`,
and a root `conftest.py` was never scanned. Coverage floors could be lowered
silently. `@no_type_check` and pinned mypy values were unchecked. A local
`pip install .` left `build/`, which the checker then scanned. The workflow
token had default permissions.

## Requirements

- **FR-1** A warning ignore needs ≥10 letters of literal message and a specific
  category (not `Warning`, `UserWarning`, `Exception`, `BaseException`).
- **FR-2** `addopts` is a list of allowlisted options only (`-v`, `-q`, `-ra`,
  `--strict-markers`, `--strict-config`, `-m "not live"`, `--tb=…`); pytest
  config files other than pyproject.toml (`pytest.ini`, `.pytest.ini`,
  `pytest.toml`, `.pytest.toml`) are rejected.
- **FR-3** Test code (everything under `tests/` and every `conftest.py`),
  inspected as a syntax tree so wrapping can't hide a call, may not touch
  `warnings.filters`, call `simplefilter` or `resetwarnings`, set a non-error action through
  `filterwarnings`/`catch_warnings`, or add `filterwarnings` ini lines.
- **FR-4** A canary test runs pytest with the real configuration on a test
  that emits our own `DeprecationWarning` and requires a failure.
- **FR-5** `check --base` fails if `[tool.coverage.report] fail_under` or the
  product-path `--fail-under` in `scripts/check_coverage.sh` is lower than on
  the base, or removed; the script's coverage commands may not be chained,
  piped or commented out, the floor must be a plain integer, it must cover
  every product file, and `omit`/`exclude_lines`/`exclude_also` may not grow
  nor `source` shrink.
- **FR-6** `@no_type_check` is rejected outside tests; `follow_imports` must be
  `silent`/`normal` and `python_version` `3.10`.
- **FR-7** `build`/`dist` are excluded from ruff and the checker accepts that.
- **FR-8** The workflow token is read-only.
- **FR-9** AGENTS.md documents the limit: PR test code runs before the gates
  and could write `$GITHUB_ENV`, `.coverage` or gate files; reviewers check it.

- **FR-10** (review round 2) `.coveragerc` and `[coverage:]`/`[pytest]`
  sections in `setup.cfg`/`tox.ini` are rejected; a warning filter in test
  code must be a literal `"error"` action (no variables, prefixes or blanks),
  and aliases/`getattr`/`setattr` on `warnings` or any `.filters` access are
  flagged; the coverage script may not `exit`, `set +…`, pick another
  interpreter or pass other `coverage report` options; coverage `include`
  and `report.omit` may not grow and `branch` stays on; test discovery
  settings are pinned and `--strict-markers` is required.

## Out of scope

Review-only (AGENTS.md checklist): conftest hooks or plugins that target the
canary by name, code under `if not TYPE_CHECKING:`, removed CI steps, broad
`pytest.warns(Warning)`/`recwarn`, `# pragma: no cover`.


CODEOWNERS with required review (rejected: one maintainer could not merge
their own PRs); SHA-pinning actions (Dependabot keeps tag pins current).
