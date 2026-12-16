# Spec 013: Strict code-quality gates

**Branch**: `013-quality-gates` | **Status**: Implemented

## Why

The maintainer asked for "anything we need involving strict code quality".
Before this spec, formatting was enforced but linting was advisory (flake8
blocked only syntax errors and undefined names; everything else
`--exit-zero`), the type check could never fail (`mypy ... || true`), test
warnings were ignored and dependencies were never audited. Turning the rules
on found real bugs: methods silently redefined later in the same class (I5K,
Phytozome), a dictionary key defined twice (SGN), a closure over a loop
variable (AnimalQTLdb), loop variables shadowing `dataclasses.field`, and two
servers binding to all network interfaces by default.

## Requirements

- **FR-1 Lint is blocking**: ruff with a strict rule set (pycodestyle,
  pyflakes, bugbear, bandit, print, pyupgrade, simplify, complexity ≤ 10, ruff,
  pylint errors/warnings, async, no blanket suppressions) replaces flake8.
- **FR-2 Types are blocking**: `mypy --strict` over `mcp_server.py`, `main.py`
  and `src/`.
- **FR-3 No lowered bar for new code**: new files and the product path have no
  exemptions. Older code that doesn't pass yet is listed in a generated
  baseline (file → ruff rules; mypy modules) that CI only lets shrink, and
  that may not list stale entries.
- **FR-4 Never exempt**: pyflakes, syntax, pylint errors, bandit, B006/B008/
  B023, blanket suppressions, and `print()` outside `__main__`/demo code in
  `src/` and `mcp_server.py` (constitution II). Existing violations are fixed,
  not listed.
- **FR-5 Warnings are errors** in the test suite; third-party warnings are
  ignored only by exact message.
- **FR-6 Dependency audit**: `pip-audit` in CI (blocking); Dependabot weekly
  for pip and GitHub Actions.
- **FR-7 Same checks locally**: pinned tool versions in the `dev` extra and an
  optional pre-commit config.
- **FR-8 Required checks**: `type-check` and `audit` become required on `main`
  alongside the tests and `lint`.
- **FR-9 Documented**: AGENTS.md "Code quality"; constitution 1.2.0.

## Out of scope

Fixing the whole legacy baseline (57 files, 44 modules); typing the tests.
Both shrink over time under FR-3.
