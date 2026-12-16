# Tasks: Serve tools through the official MCP Python SDK

**Input**: [spec.md](spec.md), [plan.md](plan.md)

## Phase 1: Setup

- [x] T001 Add `mcp>=2.3,<3` to `pyproject.toml` dependencies
- [x] T002 Snapshot current tool definitions (name/description/inputSchema) for SC-002 comparison

## Phase 2: Tests first (US1, US2, US3)

- [x] T003 `tests/test_mcp_server.py`: in-process `mcp.Client(build_server(...))` tests — list tools equals snapshot + annotations; call tool returns JSON text; missing arg → isError; unknown tool → isError; raising tool → isError then next call OK; tools/list answered during a slow call (`ping` was removed in protocol 2026-07-28). Tool methods stubbed (offline).

## Phase 3: Implementation

- [x] T004 `mcp_server.py`: add `build_server(app)` with list/call handlers, jsonschema validation, threading, error mapping, annotations
- [x] T005 `mcp_server.py`: remove `handle_request`, `_handle_*`, `_error_response`, `run`; `main()` runs SDK stdio server
- [x] T006 Update `tests/test_live_mcp.py` to go through the SDK client

## Phase 4: Verification & docs

- [x] T007 stdio end-to-end: official SDK client launches `python mcp_server.py` and calls `lookup_gene` (live)
- [x] T008 Compare tool definitions with T002 snapshot
- [x] T009 README / AGENTS.md: note SDK, protocol negotiation; CI green
