# Feature Specification: Remove dead MPC code and restore a passing test suite

**Feature Branch**: `001-remove-mpc-green-ci`
**Created**: 2026-12-15
**Status**: Implemented
**Input**: "Remove dead MPC simulation references so the package imports, tests pass offline, and CI is green"

## Background

The project began as "AgBioData-MPC", a simulated multi-party-computation
system, and was refocused into an MCP server. The MPC modules (secret shares,
MPC nodes/hub, PSI protocols) were deleted, but ~25 references to them remain.
As a result the `src` package cannot be imported, all 6 test modules fail at
collection, and every CI run fails. The MCP server itself still works because
it bypasses the package import. The deleted code is not recoverable and was,
per `docs/CRITICAL_ASSESSMENT.md`, a non-secure simulation.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - A contributor can run the tests on a fresh checkout (Priority: P1)

A developer (human or AI agent) clones the repo, installs it, runs the test
command and gets a passing result without network access.

**Why this priority**: Without a working test suite no other change can be
verified; it blocks all further work.

**Independent Test**: Fresh clone → install → run tests with networking
disabled → all collected tests pass.

**Acceptance Scenarios**:

1. **Given** a fresh checkout, **When** the documented install and test commands are run offline, **Then** all tests are collected and pass.
2. **Given** a test that needs a live database, **When** the default test command runs, **Then** that test is skipped/deselected rather than failing.

---

### User Story 2 - CI reports the true state of main (Priority: P1)

A maintainer pushes to `main` or opens a PR and CI passes when the code is
correct.

**Why this priority**: CI is currently red on every commit, so it carries no
signal.

**Independent Test**: Push the branch; the GitHub Actions test workflow passes
on every supported Python version.

**Acceptance Scenarios**:

1. **Given** this branch is pushed, **When** CI runs, **Then** the test job passes on all matrix versions.
2. **Given** formatting/lint checks that the existing code never satisfied, **When** CI runs, **Then** they do not block the build (reported only) until a dedicated formatting change lands.

---

### User Story 3 - Federated BLAST, enrichment and expression tools work without the MPC hub (Priority: P2)

A user of the REST API or Python library runs GO enrichment, BLAST or
expression lookups and gets real results from upstream databases.

**Why this priority**: These tools currently cannot be imported at all.

**Independent Test**: Construct each tool with no arguments; its offline unit
tests (HTTP mocked) pass.

**Acceptance Scenarios**:

1. **Given** the tools no longer depend on an in-memory MPC hub, **When** they are constructed, **Then** construction succeeds with no hub argument.
2. **Given** the REST API `/enrichment` and `/blast` endpoints, **When** called, **Then** they no longer fail on a missing-module import.

---

### User Story 4 - Documentation describes what the project is (Priority: P3)

A newcomer reading README, package metadata and entry points sees an MCP
server for agricultural databases, not an MPC system.

**Acceptance Scenarios**:

1. **Given** the package metadata, **When** read, **Then** name/description/keywords describe the MCP server.
2. **Given** `main.py` and examples, **When** run, **Then** none reference removed MPC modules.

### Edge Cases

- Test files that only test removed MPC code are deleted, not stubbed.
- Examples that only demonstrate MPC are deleted; examples that use MPC
  incidentally are fixed.
- `docs/` design documents about MPC are historical; they are kept but marked
  as describing the earlier design.

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: The `src` package and all its subpackages MUST import without error.
- **FR-002**: No file in the repository MAY import `shares`, `mpc_node` or `protocols` modules.
- **FR-003**: Federated BLAST, enrichment and expression tools MUST be constructible without an MPC hub and MUST keep their existing real-API behaviour.
- **FR-004**: The default test run MUST pass with no network access; live tests MUST be opt-in via a marker.
- **FR-005**: The project MUST be installable with its test extras, and the installed dependencies MUST cover what the code and tests import.
- **FR-006**: CI test jobs MUST pass on every Python version in its matrix; style-only checks MUST NOT fail the build in this feature.
- **FR-007**: Package metadata, `main.py` and README MUST describe the MCP server, not MPC.
- **FR-008**: The MCP server's tools, names and schemas MUST NOT change (no behaviour change to the main product).

## Success Criteria *(mandatory)*

### Measurable Outcomes

- **SC-001**: 0 test collection errors (from 6 today).
- **SC-002**: 100% of collected default tests pass offline.
- **SC-003**: CI test workflow green on `main` after merge (from 0 of 2 runs today).
- **SC-004**: 0 references to removed MPC modules (from ~25 today).
- **SC-005**: MCP server smoke test (initialize, tools/list, one tools/call) unchanged.

## Assumptions

- The MPC direction is abandoned; the deleted code will not be restored.
- Supported Python versions: 3.10–3.12 (3.9 is end-of-life; dropping it is acceptable).
- Making black/isort pass across the codebase is out of scope (a later, separate formatting change).
