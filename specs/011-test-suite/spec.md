# Feature Specification: Test suite and first periodic review

**Feature Branch**: `011-test-suite`
**Created**: 2026-12-16
**Status**: Implemented

## Context

Constitution 1.1.0 requires tests for every behaviour change, CI coverage
floors and periodic whole-codebase reviews. Coverage was 25% overall, driven
by ~36k lines of adapter code, and `mcp_server.py`, which holds the tool
implementations, was only 54% covered. One overall floor can't see a drop in
the product path. No periodic review had been done.

## Requirements

- **FR-001**: Offline tests for every MCP tool implementation in
  `mcp_server.py`: success, not-found, upstream error and input-mapping paths.
- **FR-002**: Two CI-enforced coverage floors (`scripts/check_coverage.sh`):
  whole codebase (`fail_under` in pyproject) and the product path (MCP tools,
  `src/core` modules they use, the HTTP policy) at a higher floor.
- **FR-003**: First periodic adversarial review of the product path, recorded
  in `docs/reviews/2026-12-16-mcp-core.md`. Each finding is fixed in this spec,
  turned into a follow-up, or rejected with a reason.
- **FR-004**: Every fix from the review comes with a test that fails without it.

## Success Criteria

- **SC-001**: `mcp_server.py` ≥ 90% covered; product path floor ≥ 94%.
- **SC-002**: CI fails when either floor is missed (verified by forcing it).
