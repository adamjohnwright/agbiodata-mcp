# Plan: Spec 017

All in `scripts/quality_baseline.py` unless noted.

- `_warning_filter_ok`: regex groups (message, category), letter count,
  broad-category set.
- addopts regex: add `-o`, `--override-ini`.
- `_TEST_WARNING_OFF` widened; `_test_files()` = `tests/**/*.py` + every
  `conftest.py` outside skipped dirs.
- `tests/test_warnings_canary.py`: writes `tests/_canary_generated_test.py`
  (not collected by normal runs: name doesn't match `test_*.py`), runs pytest
  in a subprocess from the repo root, removes the file.
- `_floors`/`_floor_problems(base)`: parse both floors in base and working
  tree; run from `check` when `--base` is given.
- `MYPY_PINNED`; `_NO_TYPE_CHECK` in `_line_problems` (suppression check split
  into helpers to stay under complexity 10); `main.py` added to the stdout scan
  (its docstring already said so).
- pyproject `extend-exclude` and `ALLOWED_EXCLUDE` gain `build`, `dist`.
- tests.yml: top-level `permissions: contents: read`.
- AGENTS.md: required checks (7), new rules, reviewer check for test code.
