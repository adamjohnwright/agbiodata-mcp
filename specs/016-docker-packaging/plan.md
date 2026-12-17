# Plan: Spec 016

- Dockerfile: builder → development (`pip install -e .[dev]`, `pytest`) →
  production last (so a plain build gives it): copy `/opt/venv` only,
  `ENTRYPOINT ["agbiodata-mcp"]`, non-root, no HEALTHCHECK/EXPOSE/CMD.
  OCI labels instead of a stale version label.
- `.dockerignore`: VCS, venvs, caches, build output, coverage, `.env`.
- docker-compose.yml: `agbiodata-mcp` (stdin_open, `restart: "no"`) and the
  dev service under a profile; Redis and dead env removed.
- `scripts/smoke_mcp.py <command…>`: initialize + tools/list, checks the 9
  tools and that stdout is only JSON; runs in a temp cwd.
- CI `package` job: venv + `pip install .` → smoke; `docker build` → smoke
  with `--network none`. Add `package` to the ruleset's required checks.
- `tests/test_packaging.py`: src packages == setuptools list; console script
  module is packaged.
- main.py: clear messages for missing `fastapi` / `web_test_interface.py`
  (after spec 015 merges).
- README Docker section; setup.py mentions no missing extra.
