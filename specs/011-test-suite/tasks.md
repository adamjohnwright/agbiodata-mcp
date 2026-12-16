# Tasks: Test suite and first periodic review

- [x] T001 Tool-implementation tests (mcp_server.py 54% → 96%)
- [x] T002 Coverage floors script + CI step; whole 26%, product path 94%; forced-fail check
- [x] T003 Periodic review of product path (independent reviewer)
- [x] T004 Triage and fix review findings, each with a test
- [x] T005 Record review in docs/reviews/2026-12-16-mcp-core.md
- [ ] T006 Adversarial review of this PR; CI; merge

Verification: 425 offline tests pass (3.12, 3.10); whole floor 25.5% (25.64%), product path 97% (floor 94%). 21 of the new tests fail on the pre-fix code.
