# Tasks: Enforce code formatting

- [x] T001 Baseline: record offline test results
- [x] T002 Config: excludes + pinned versions in pyproject
- [x] T003 Run isort then black; commit formatting only
- [x] T004 Suite passes with identical counts; flake8 syntax check clean
- [x] T005 CI: pinned tools, formatting steps blocking
- [x] T006 AGENTS.md formatting instructions; `.git-blame-ignore-revs`
- [x] T007 PR; CI green. Failing path checked locally (`black --check` exits 1 on
  unformatted code; the CI step no longer has `continue-on-error`) rather than
  pushing a deliberately broken commit.
