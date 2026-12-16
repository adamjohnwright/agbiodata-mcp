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
- `src/api/` — optional FastAPI REST wrapper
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
3. CI must pass (`test (3.10)`, `test (3.11)`, `test (3.12)`, `lint`) before
   merging. `lint` fails on unformatted code: run `isort . && black .` before
   committing (versions pinned in the `dev` extra).
4. **Adversarial review before merging.** Every PR gets an independent review
   whose job is to break the change, not to approve it. Give the reviewer the
   diff and the relevant code, not the author's conclusions (with an agent,
   spawn a separate reviewer session/subagent; a human reviewer also counts).
   Check at least:
   - wrong or invented data presented as real, or claims the code doesn't back
     (constitution I);
   - edge cases and failure paths: empty/odd upstream responses, timeouts,
     bad input, errors swallowed into "no results";
   - impolite upstream behaviour: extra requests, retries, missing cache or
     timeout (spec 007);
   - tests that don't actually test the claim, or that hit the network.
   Fix each finding or answer it in the PR, and summarise the review (findings
   and what was done) in the PR description or a comment.
5. Merge with a merge commit; the branch is deleted on merge.

## Rules (summary — the constitution is authoritative)

- Return only real database results; never present simulated data as real.
  Keep docs truthful about what works.
- stdout is for MCP protocol messages only; log to stderr.
- Every outbound HTTP call has a timeout; upstream failures come back as
  structured errors, never crashes. Federated calls return partial results.
- Unit tests run offline (mock HTTP). Live-network tests are marked
  `@pytest.mark.live` and are not run by default.
- No secrets in git. Credentials come from env vars (`NCBI_API_KEY`, etc.).
- Use public APIs that need no credentials. Don't add features that need API
  keys or OAuth (e.g. Genesys) unless the maintainers decide otherwise.

## Commands

```bash
uv venv .venv && uv pip install -p .venv -e ".[dev]"    # set up
.venv/bin/pytest                                        # offline tests
.venv/bin/pytest -m live                                # live API tests
.venv/bin/isort . && .venv/bin/black .                  # format (CI enforces)
.venv/bin/python mcp_server.py                          # run MCP server (stdio)
```
