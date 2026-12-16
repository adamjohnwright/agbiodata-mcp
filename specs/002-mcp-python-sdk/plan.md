# Implementation Plan: Serve tools through the official MCP Python SDK

**Branch**: `002-mcp-python-sdk` | **Date**: 2026-12-15 | **Spec**: [spec.md](spec.md)

## Summary

Replace `handle_request`/`run` in `mcp_server.py` with an `mcp.server.Server`
(low-level API, SDK 2.x) built by `build_server()`. Tool definitions stay as
the existing dicts (guaranteeing identical schemas); handlers convert them to
`mcp_types.Tool` with read-only annotations, validate arguments with
`jsonschema`, and run the synchronous tool methods in a worker thread.

## Technical Context

**Dependencies**: `mcp>=2.3,<3` (pulls in `jsonschema`, `anyio`)
**Testing**: pytest-asyncio + `mcp.Client(server)` in-process (offline)
**Constraints**: FR-002 identical tool definitions; stdout reserved for protocol

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ No change to data paths |
| II. MCP protocol correctness | ✅ Primary goal; tool contract unchanged |
| III. Offline tests | ✅ In-process client tests with tool methods stubbed |
| IV. Fail soft | ✅ Errors become `isError` results; blocking calls off-loop |
| V. Secrets | ➖ |
| VI. Simplicity | ✅ Deletes ~120 lines of hand-rolled protocol code |

## Key Decisions

1. **Low-level `Server`, not `MCPServer` (FastMCP).** The high-level API derives
   schemas from Python signatures, which would change the published schemas.
   The low-level API lets us serve the existing schema dicts verbatim.
2. **Why the SDK's own validation is not relied on:** validate explicitly with
   `jsonschema` in `call_tool` so behaviour is the same on every transport.
3. **Threading:** `anyio.to_thread.run_sync` per call.
4. **Error mapping:** validation error / unknown tool / exception →
   `CallToolResult(is_error=True, content=[TextContent(...)])`.
5. **Annotations:** `ToolAnnotations(read_only_hint=True,
   destructive_hint=False, open_world_hint=True)` on all tools.
6. `AgBioDataMCP` keeps its tool methods and `tools` list; `main()` runs
   `build_server()` over `stdio_server()`.

## Complexity Tracking

None.
