<!--
Sync Impact Report
- Version change: 1.0.1 → 1.1.0 (MINOR: adversarial review on every PR,
  periodic whole-codebase review, tests with every change)
- Previous: 1.0.0 → 1.0.1 (PATCH: PR-only merges); template → 1.0.0
- Principles: unchanged (I–VI). Sections amended: Development Workflow.
- Related files: AGENTS.md (review procedure, testing, periodic review),
  .github/pull_request_template.md (new), pyproject.toml coverage `fail_under`,
  CI measures `mcp_server` coverage.
- Templates requiring updates: none (plan/spec/tasks templates reference the
  constitution generically) ✅
- Follow-up TODOs: none
-->

# AgBioData MCP Constitution

## Core Principles

### I. Real Data, Honest Claims (NON-NEGOTIABLE)
Every tool result MUST come from a real upstream database call or be clearly
labelled as an error/empty result. Simulated, mocked or sample data MUST NOT be
returned from a production code path. Documentation (README, docs/, tool
descriptions) MUST describe what the code actually does today; aspirational
features belong in specs, not in user-facing docs.

### II. MCP Protocol Correctness
The stdio MCP server is the primary product. stdout is reserved exclusively for
JSON-RPC protocol messages — all logging goes to stderr. Tool names, input
schemas and descriptions are a public contract: changing them is a breaking
change and MUST be noted in the changelog. Tool descriptions MUST tell the LLM
which databases and organisms a tool actually covers.

### III. Test Every Tool, Offline by Default
Every MCP tool and every adapter MUST have unit tests that run without network
access (HTTP mocked). Tests that hit live databases MUST be marked
`@pytest.mark.live` and excluded from the default run and CI. `pytest` MUST pass
on a clean checkout before any merge.

### IV. Fail Soft Against Upstreams
Upstream databases are slow, rate-limited and sometimes down. Every outbound
call MUST have a timeout. Upstream failures MUST be returned to the caller as a
structured result (`success: false`, `error`, `source`) — never crash the
server or hang a request. Federated operations MUST return partial results when
some sources fail, and say which ones failed.

### V. Secrets Stay Out of Git
API keys, passwords and tokens are read only from environment variables. No
real credential may be committed, including in examples, tests or docs; use
obvious placeholders (`your_key`, `user@example.com`).

### VI. Simplicity and LLM Neutrality
Prefer the smallest change that works; no speculative abstractions. The server
must work with any MCP client, not only Claude. Agent instructions live in
`AGENTS.md` (the single source of truth); agent-specific files such as
`CLAUDE.md` only point to it.

## Technical Constraints

- Python ≥ 3.10; dependencies declared in `pyproject.toml`.
- Outbound HTTP via `requests` with explicit timeouts; respect each provider's
  published rate limits (e.g. NCBI 3 req/s without key, 10 with).
- New databases are added as an adapter in `src/adapters/` plus a tool (or tool
  extension) in the MCP server, with offline tests for both.

## Development Workflow

- Non-trivial work follows Spec Kit: specify → (clarify) → plan → tasks →
  implement, with artifacts in `specs/NNN-feature-name/`.
- Small fixes (typos, one-line bugs, dependency bumps) may skip Spec Kit but
  still require passing tests.
- All changes reach `main` through pull requests (branch protection enforces
  this); required CI checks MUST pass before merge.
- CI (GitHub Actions) MUST be green on `main`.
- Every PR, including small fixes, MUST receive an independent adversarial
  review before merge: by a human or an agent session that did not write the
  change, given the diff rather than the author's conclusions. Findings are
  fixed or answered in the PR. Procedure and checklist: AGENTS.md.
- Every change that alters behaviour MUST include tests that would fail
  without it. CI enforces the coverage floors in `pyproject.toml`; floors may
  rise but not fall without a stated reason.
- The whole codebase (or one area at a time) MUST be reviewed periodically, at
  least every 5 merged PRs or monthly, whichever comes first; findings become
  specs, issues or fixes.

## Governance

This constitution supersedes other practice documents. Amendments are made by
editing this file with a version bump (MAJOR: principle removed/redefined;
MINOR: principle/section added; PATCH: wording) and a Sync Impact Report.
Plans produced by `/speckit-plan` MUST include a Constitution Check against
these principles; any violation must be justified in the plan's Complexity
Tracking table.

**Version**: 1.1.0 | **Ratified**: 2026-12-15 | **Last Amended**: 2026-12-16
