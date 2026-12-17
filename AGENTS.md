# AGENTS.md — instructions for AI coding agents

This file is the single source of truth for any coding agent working in this
repo (Claude Code, Codex, Cursor, Copilot, Gemini CLI, etc.). `CLAUDE.md` just
imports it. Edit this file, not agent-specific copies.

## Project

AgBioData MCP is a Model Context Protocol server (stdio, JSON-RPC) that lets
LLMs query agricultural biology databases: Ensembl Plants (via EBI Search and
REST), Ensembl Compara orthologs, USDA GRIN (links), EVA, and others.

- `mcp_server.py` — the MCP server (official MCP Python SDK, low-level `Server`)
  and its tool definitions (the main product). Tool names/descriptions/schemas
  are a public contract; `tests/test_mcp_server.py` tests the protocol layer.
- `src/adapters/` — one client per upstream database
- `src/core/` — entities and cross-database ID mapping
- `src/api/` — FastAPI REST wrapper, switched off (spec 015; starts only
  with `AGBIODATA_ENABLE_UNSUPPORTED=1`)
- `tests/` — pytest suite; `examples/` — demos and live-API scripts

## Use Spec Kit for all non-trivial work

This repo uses [GitHub Spec Kit](https://github.com/github/spec-kit).
**Before writing code for a new feature or significant change, run the Spec
Kit workflow**:

1. **specify** — write the spec (what and why, no implementation detail)
2. **clarify** (optional) — resolve ambiguities
3. **plan** — technical plan, checked against the constitution
4. **tasks** — ordered, testable task list
5. **implement** — work through the tasks, checking each off

Artifacts live in `specs/NNN-feature-name/` (`spec.md`, `plan.md`,
`tasks.md`). The project's rules are in
**`.specify/memory/constitution.md` — read it first and follow it.**

How to run the steps depends on your agent:

- **Claude Code**: use the skills `/speckit-specify`, `/speckit-plan`,
  `/speckit-tasks`, `/speckit-implement` (installed in `.claude/skills/`).
- **Another agent**: install native commands for it with
  `specify integration install <agent>` (e.g. `codex`, `gemini`, `copilot`,
  `cursor-agent`; see `specify integration list`). Requires the `specify` CLI:
  `uv tool install specify-cli --from git+https://github.com/github/spec-kit.git`.
- **No integration**: follow the same steps by hand. Run
  `.specify/scripts/bash/create-new-feature.sh "<description>"` to create the
  branch and spec folder, then fill `spec.md`, `plan.md` and `tasks.md` from the
  templates in `.specify/templates/`.

Small fixes (typos, one-line bugs, dependency bumps) can skip Spec Kit, but
tests must still pass.

## Git workflow: pull requests only

`main` is protected: direct pushes are rejected. Every change, however small:

1. Branch from up-to-date `main` (Spec Kit features use the `NNN-short-name`
   branch matching their `specs/` folder).
2. Commit, push the branch, open a pull request against `main`.
3. CI must pass (`test (3.10)`, `test (3.11)`, `test (3.12)`, `lint`,
   `type-check`, `audit`, `package`) before merging. See "Code quality" below; run the
   same checks locally before pushing.
4. **Adversarial review before merging** (constitution: required for every PR,
   small fixes included; scale the depth to the change). The reviewer's job is
   to break the change, not approve it.
   - **Who**: not the person or session that wrote the change. A human, or a
     fresh agent session/subagent given only the diff, the touched files and
     this checklist, not the author's reasoning. If your agent can't start
     one, ask a human.
   - **Checklist** (at least):
     - wrong or invented data presented as real; docs/README/tool descriptions
       claiming more than the code does (constitution I);
     - MCP contract: tool name/schema/description changes are breaking and
       need a `CHANGELOG.md` entry; nothing written to stdout (II);
     - failure paths: empty/odd upstream responses, timeouts, bad input,
       errors swallowed into "no results"; errors use `success: false` +
       `error`; federated calls still return partial results (IV);
     - upstream politeness: extra requests, retries, missing cache or timeout
       (spec 007);
     - no secrets, and no feature that needs API keys/OAuth (V; public APIs
       only);
     - test and CI code: PR test code runs before the gates in CI, so check
       it doesn't write `$GITHUB_ENV`, `.coverage`, `pyproject.toml` or the
       gate scripts (the gates can't detect that themselves);
     - workflow diffs: no CI step removed or weakened; no code hidden from
       mypy under `if not TYPE_CHECKING:`; no broad `pytest.warns(Warning)` or
       `recwarn` swallowing our own warnings (also beyond the gates);
     - tests: do they fail without the change? Unit tests must not touch the
       network unless marked `@pytest.mark.live`.
   - **Record**: in the PR description (template provided), name the reviewer
     (human, or tool + model), list what was checked, and for each finding give
     the fix commit or the reason it was rejected. "No findings" still lists
     what was checked. Re-review (same independent reviewer, or a new one)
     if the fixes change behaviour.
5. Merge with a merge commit; the branch is deleted on merge.

## Testing and periodic review

- Write the test first where you can; a behaviour change without a test that
  fails without it is incomplete (docs-only changes need no test). Offline unit tests mock HTTP; live checks go in
  `tests/test_live_*.py` with `@pytest.mark.live`.
- CI runs the suite with coverage and fails below the floors set in
  `pyproject.toml`. Raise a floor when coverage rises; don't lower one without
  saying why in the PR.
- At least every 5 merged PRs or monthly (whichever comes first), review the
  whole codebase or one area of it with fresh eyes (same adversarial stance and
  checklist as PR reviews), then turn findings into specs, issues or fixes.
  Record the review in `docs/reviews/YYYY-MM-DD-<area>.md`.
- **Whoever opens a PR checks whether the periodic review is due**: look at
  the newest file in `docs/reviews/`; if it is over a month old, or 5+ PRs
  have merged since (`gh pr list --state merged --search "merged:>YYYY-MM-DD"`),
  run the periodic review before or alongside this PR.

## Code quality (strict gates, spec 013)

All blocking in CI; tool versions pinned in the `dev` extra so local results
match CI. Run them before every push. `pre-commit install` runs the format,
lint and type checks on each commit, but not the baseline check, tests or
audit:

```bash
.venv/bin/isort . && .venv/bin/black .                  # format
.venv/bin/ruff check .                                  # lint (strict rules)
.venv/bin/mypy                                          # types (strict)
.venv/bin/python scripts/quality_baseline.py check      # baseline + stray print()
.venv/bin/pytest --cov && scripts/check_coverage.sh     # tests (warnings are errors) + coverage floors
.venv/bin/pip-audit --skip-editable                     # known-vulnerable dependencies
```

- **Strict for new code.** Ruff runs pycodestyle, pyflakes, bugbear, bandit
  (security), print, pyupgrade, simplify, complexity (max 10), ruff and pylint
  error/warning rules, and bans blanket suppressions. `mypy --strict` covers
  `mcp_server.py`, `main.py`, `src/` and `scripts/` (not `tests/` or
  `examples/`). New files and the product path (`mcp_server.py`,
  `src/core/{gene_search,orthologs,federated,germplasm,protein_function,
  upstream}.py`, `src/adapters/_http_policy.py`) get no exemptions.
- **Legacy baseline, shrink only.** Older files that don't meet the rules yet
  are listed in `pyproject.toml` between `BEGIN-LEGACY-RUFF`/`END-LEGACY-RUFF`
  (file → rules) and `BEGIN-LEGACY-MYPY`/`END-LEGACY-MYPY` (modules). The list
  is generated (`scripts/quality_baseline.py update`), never hand-edited. CI
  fails if a PR adds a file, rule or module to it, or if an entry is no longer
  needed (fix the code, rerun `update`, commit). It also rejects any other
  weakening of the config (exemptions outside the markers beyond the fixed
  ones for tests/examples/scripts, extra `ignore` or `extend-exclude`
  entries, a second mypy override, `strict = false`, or a `mypy.ini`,
  `ruff.toml`, `setup.cfg [mypy]` or nested config). CI passes
  `pyproject.toml` explicitly to ruff and mypy. When you touch a legacy file, prefer fixing its
  entry away.
- **Never exempt:** pyflakes (`F`: unused/undefined names, duplicate
  definitions), syntax (`E9`), pylint errors (`PLE`), bandit security (`S`),
  mutable/call defaults and loop closures (`B006`, `B008`, `B023`), blanket
  suppressions (`PGH`), and
  writing to stdout (`print`, `sys.stdout`, their aliases, `os.write(1, …)`)
  in `src/` and `mcp_server.py` outside `if __name__ == "__main__":` blocks
  and `main`/`demo…` functions that nothing else calls. This static check is
  best effort; the guarantee is `tests/test_stdout_protection.py`, which runs
  the server and proves a tool that prints can't corrupt the MCP stream.
  Logging goes to stderr.
- **Suppressions** are inline and name the rule (`# noqa: E741`,
  `# type: ignore[attr-defined]`); blanket ones fail lint. A never-exempt rule
  may be suppressed on one line only with a reason of at least three words,
  after the code (`# noqa: S311 - demo, not crypto`) or on the line above
  starting with the rule (`# S314: expat blocks entity expansion`); CI checks
  that a reason is there, reviewers check that it holds. `# mypy:` comments, `@typing.no_type_check` (outside tests) and file-wide `# ruff: noqa` for those
  rules are rejected.
- **Warnings are errors** in tests (including unclosed files and pipes).
  Ignore a third-party warning only by its exact message in `filterwarnings`
  (`ignore:<message>:<Category>`, at least 10 letters, a specific category,
  not `Warning`), with a comment naming the source; never our own. CI rejects
  other filters, warning or `-o`/`--override-ini` options in `addopts`, and
  test code (including any `conftest.py`, found in the syntax tree, so line
  wrapping doesn't hide it) that changes warning filters (use `pytest.warns`
  to expect one). `addopts` is an allowlist with `--strict-markers` required;
  test discovery settings are pinned; `pytest.toml`, `.pytest.ini` and
  `.coveragerc` are rejected. `tests/test_warnings_canary.py` proves our
  own warning still fails a run.
- **Nothing hides files from lint**: ruff ignores `.gitignore`/`.ignore`
  entries (`respect-gitignore = false`), and `.ignore` or `pytest.ini` files
  are rejected.
- **Dependencies**: `pip-audit` blocks known-vulnerable versions; Dependabot
  opens weekly update PRs, which get the same CI and review as any change.
- **Coverage** floors as in "Testing and periodic review"; the baseline
  check fails if `fail_under` or the product-path floor in
  `scripts/check_coverage.sh` is lower than on `main`, if the script's
  coverage commands are chained or piped, if the product floor stops
  covering every product file, or if `omit`/`exclude_*` grow or `source`
  shrinks.
- **Packaging**: the `package` job installs the wheel (not editable) and builds
  the Docker image, and `scripts/smoke_mcp.py` checks both serve the tools.

## Rules (summary — the constitution is authoritative)

- Return only real database results; never present simulated data as real.
  Keep docs truthful about what works.
- stdout is for MCP protocol messages only; log to stderr.
- Every outbound HTTP call has a timeout; upstream failures come back as
  structured errors, never crashes. Federated calls return partial results.
- Unit tests run offline (mock HTTP). Live-network tests are marked
  `@pytest.mark.live` and are not run by default.
- No secrets in git. Credentials come from env vars (`NCBI_API_KEY`, etc.).
- Every PR gets an adversarial review (see Git workflow); every behaviour
  change ships with tests that would fail without it.
- Strict quality gates (lint, `mypy --strict`, warnings as errors, audit) are
  blocking; the legacy baseline only shrinks (see "Code quality").
- Use public APIs that need no credentials. Don't add features that need API
  keys or OAuth (e.g. Genesys) unless the maintainers decide otherwise.

## Commands

```bash
uv venv .venv && uv pip install -p .venv -e ".[dev]"    # set up
.venv/bin/pytest                                        # offline tests
.venv/bin/pytest -m live                                # live API tests
.venv/bin/isort . && .venv/bin/black .                  # format (CI enforces)
.venv/bin/ruff check . && .venv/bin/mypy                # lint + types (CI enforces)
.venv/bin/python mcp_server.py                          # run MCP server (stdio)
```
