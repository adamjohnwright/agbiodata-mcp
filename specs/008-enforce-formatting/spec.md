# Feature Specification: Enforce code formatting

**Feature Branch**: `008-enforce-formatting`
**Created**: 2026-12-16
**Status**: Implemented

## Context

CI runs `black --check` and `isort --check-only`, but report-only
(`continue-on-error`), because 66 files were never formatted. Contributors
using different editors and LLM agents get noisy diffs, and the unpinned
tools could change style under us at any time.

## User Scenarios

### User Story 1 — Consistent formatting is enforced (P1)

A contributor (human or agent) opens a PR. If it isn't formatted with the
project's black/isort settings, the `lint` check fails and says how to fix it.

**Acceptance**:
1. Given main, `black --check .` and `isort --check-only .` pass.
2. Given a PR with unformatted code, the `lint` check fails.
3. The formatting pass changes no behaviour: the full offline suite passes
   before and after, and the Python AST of every file is unchanged
   (black guarantees this; isort only moves imports).

## Requirements

- **FR-001**: Format every tracked Python file with black and isort once,
  in a commit that contains nothing else.
- **FR-002**: Pin black and isort versions in the `dev` extra and CI so
  style cannot change without a PR.
- **FR-003**: Remove `continue-on-error` from the formatting steps.
- **FR-004**: Exclude non-project directories (`venv`, `.specify`, `.claude`).
- **FR-005**: AGENTS.md tells agents how to format before committing.
- **FR-006**: Record the formatting commit in `.git-blame-ignore-revs`.

## Success Criteria

- **SC-001**: `lint` fails on unformatted code and passes on main.
- **SC-002**: Offline test count and results identical before and after.
