# Plan: Enforce code formatting

- Tools: black 26.12.0, isort 9.0.2 (current releases), configured in
  `pyproject.toml` (line length 100, isort profile black). Pin `==` in the
  `dev` extra and in the CI lint job.
- Add `venv|\.specify|\.claude` to black's `extend-exclude`; same to isort `skip`.
- Commit 1: formatting only (`isort . && black .`). Check AST equality for
  black via `black` itself (it refuses unsafe changes) and run the suite.
- Commit 2: config, CI, AGENTS.md, `.git-blame-ignore-revs` with commit 1's SHA.
- Constitution check: no principle affected (VI simplicity: one command, `make`-free).
