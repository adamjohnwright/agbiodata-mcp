# Feature Specification: Serve tools through the official MCP Python SDK

**Feature Branch**: `002-mcp-python-sdk`
**Created**: 2026-12-15
**Status**: Implemented
**Input**: "Serve the MCP tools through the official MCP Python SDK instead of a hand-rolled JSON-RPC loop"

## Background

`mcp_server.py` implements the MCP wire protocol by hand: it reads JSON lines
from stdin, always answers `initialize` with protocol version `2024-11-05`
regardless of what the client asks for, does not answer `ping`, reports tool
failures as JSON-RPC protocol errors rather than tool errors, and runs every
upstream HTTP call on the single request loop. Current MCP clients negotiate
newer protocol versions (latest: `2026-07-28`), and tool failures are expected
as `isError` results the model can read and react to.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Any current MCP client connects and uses the tools (Priority: P1)

A researcher adds the server to Claude Desktop, Claude Code, or another
MCP-capable assistant and asks a question; the client connects using its
preferred protocol version and the tools work.

**Independent Test**: Connect with the official MCP client over stdio; list
tools; call `lookup_gene`.

**Acceptance Scenarios**:

1. **Given** a client that requests a current protocol version, **When** it connects, **Then** the session is negotiated without error.
2. **Given** a connected client, **When** it lists tools, **Then** the same 8 tools with identical names, descriptions and input schemas are returned.
3. **Given** a client on a pre-2026-07-28 protocol version, **When** it sends `ping`, **Then** the server answers (`ping` was removed in 2026-07-28).

---

### User Story 2 - Failures are visible to the model, not the transport (Priority: P1)

When a tool is called with bad arguments, or an upstream database fails, the
assistant receives a readable error result it can explain or recover from,
and the server keeps running.

**Acceptance Scenarios**:

1. **Given** a call with a missing required argument, **When** executed, **Then** the result is a tool error naming the problem.
2. **Given** an unknown tool name, **When** called, **Then** the result is an error and the session continues.
3. **Given** a tool implementation that raises, **When** called, **Then** a tool error is returned and later calls still succeed.

---

### User Story 3 - Slow databases don't block other requests (Priority: P2)

While one tool waits on a slow upstream database, the server still answers
other requests (e.g. `tools/list`).

**Acceptance Scenarios**:

1. **Given** a tool call blocked on a slow upstream, **When** the client lists tools, **Then** the list is returned before the tool call finishes.

### Edge Cases

- Tool results keep their current JSON text payload so existing prompts and
  clients see the same content.
- Logging must never write to stdout (would corrupt the protocol).
- `AgBioDataMCP` tool methods remain directly callable from Python (used by
  the web test interface).

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: The stdio server MUST be implemented with the official MCP Python SDK and negotiate protocol versions supported by it.
- **FR-002**: Tool names, descriptions and input schemas MUST be identical to the current ones.
- **FR-003**: Tools MUST be advertised as read-only, non-destructive and open-world (they query external databases).
- **FR-004**: Arguments MUST be validated against each tool's input schema; invalid calls return a tool error.
- **FR-005**: Unknown tools and exceptions in tool code MUST produce tool errors, not crashes.
- **FR-006**: Blocking upstream calls MUST NOT block the protocol loop.
- **FR-007**: The tool result content MUST remain the same JSON text as today.
- **FR-008**: Offline tests MUST cover list, call, validation errors, unknown tool and exception handling through a real MCP client session.

## Success Criteria *(mandatory)*

- **SC-001**: An official-SDK client connects over stdio and completes list + call.
- **SC-002**: Tool definitions (name, description, input schema) are byte-identical to before.
- **SC-003**: 100% of error scenarios in US2 return tool errors and leave the session usable.
- **SC-004**: Another request is answered while a tool call is in progress.

## Assumptions

- Python ≥ 3.10 (the SDK's minimum) — already the project minimum.
- stdio is the only transport needed now; HTTP transport is a possible later feature.
