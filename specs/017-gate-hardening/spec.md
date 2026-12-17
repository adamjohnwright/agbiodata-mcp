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
- **FR-2** `addopts` may not contain `-o`/`--override-ini` (nor the existing
  warning options).
- **FR-3** Test code (everything under `tests/` and every `conftest.py`) may
  not call `simplefilter` or `resetwarnings`, set a non-error action through
  `filterwarnings`/`catch_warnings`, or add `filterwarnings` ini lines.
- **FR-4** A canary test runs pytest with the real configuration on a test
  that emits our own `DeprecationWarning` and requires a failure.
- **FR-5** `check --base` fails if `[tool.coverage.report] fail_under` or the
  product-path `--fail-under` in `scripts/check_coverage.sh` is lower than on
  the base, or removed.
- **FR-6** `@no_type_check` is rejected outside tests; `follow_imports` must be
  `silent`/`normal` and `python_version` `3.10`.
- **FR-7** `build`/`dist` are excluded from ruff and the checker accepts that.
- **FR-8** The workflow token is read-only.
- **FR-9** AGENTS.md documents the limit: PR test code runs before the gates
  and could write `$GITHUB_ENV`, `.coverage` or gate files; reviewers check it.

## Out of scope

CODEOWNERS with required review (rejected: one maintainer could not merge
their own PRs); SHA-pinning actions (Dependabot keeps tag pins current).
