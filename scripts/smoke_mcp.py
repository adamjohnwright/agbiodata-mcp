#!/usr/bin/env python3
"""Smoke-test an installed MCP server over stdio (spec 016).

Usage: python scripts/smoke_mcp.py <command> [args...]
  e.g. python scripts/smoke_mcp.py /tmp/venv/bin/agbiodata-mcp
       python scripts/smoke_mcp.py docker run -i --rm --network none agbiodata-mcp

Like a real client, it keeps stdin open until every reply has arrived, then
closes it and waits for a clean exit. It sends initialize, tools/list and one
tools/call (lookup_gene with an invalid ID, which the handler rejects before
any upstream request, so the check needs no network). It fails unless:
- every expected tool is listed;
- the tool call returns the handler's structured `success: false` result, so
  a tool handler really runs;
- every stdout line is a JSON-RPC 2.0 message;
- the server exits with code 0 after stdin closes.

If the server hangs on shutdown it is killed after 30 s. For `docker run`
that kills the docker client only; the container may keep running (add
`--init`, or remove it by hand). CI runners are discarded, so CI is unaffected.
"""

import json
import queue
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

EXPECTED_TOOLS = {
    "search_genes",
    "lookup_gene",
    "get_protein_function",
    "find_orthologs",
    "search_germplasm",
    "search_variant_studies",
    "federated_search",
    "get_database_status",
    "list_organisms",
}

REQUESTS: list[dict[str, Any]] = [
    {
        "jsonrpc": "2.0",
        "id": 1,
        "method": "initialize",
        "params": {
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": {"name": "smoke", "version": "0"},
        },
    },
    {"jsonrpc": "2.0", "method": "notifications/initialized"},
    {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
    {
        "jsonrpc": "2.0",
        "id": 3,
        "method": "tools/call",
        "params": {"name": "lookup_gene", "arguments": {"gene_id": "../not a gene"}},
    },
]
WANTED_IDS = {1, 2, 3}
TIMEOUT = 120.0  # seconds for all replies (a docker image may start slowly)


def _read_lines(stream: Any, lines: "queue.Queue[str | None]") -> None:
    for line in stream:
        lines.put(line.rstrip("\n"))
    lines.put(None)  # EOF


def _drain(lines: "queue.Queue[str | None]") -> list[str]:
    """Lines written after the last reply, up to EOF."""
    rest: list[str] = []
    while True:
        try:
            line = lines.get(timeout=5)
        except queue.Empty:  # a leftover child process still holds stdout
            rest.append("<stdout still open 5 s after the server exited>")
            return rest
        if line is None:
            return rest
        rest.append(line)


def _exchange(command: list[str]) -> tuple[list[str], int | None, str]:
    """Run the server; return (stdout lines, exit code or None if killed, stderr)."""
    # Run outside the checkout so an installed server can't import local files.
    with tempfile.TemporaryDirectory() as cwd, tempfile.TemporaryFile("w+") as err:
        proc = subprocess.Popen(
            command,
            cwd=cwd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=err,
            text=True,
        )
        if proc.stdin is None or proc.stdout is None:  # always set with PIPE
            raise RuntimeError("no pipes to the server")
        lines: queue.Queue[str | None] = queue.Queue()
        threading.Thread(target=_read_lines, args=(proc.stdout, lines), daemon=True).start()
        proc.stdin.write("".join(json.dumps(r) + "\n" for r in REQUESTS))
        proc.stdin.flush()

        out: list[str] = []
        seen: set[int] = set()
        deadline = time.monotonic() + TIMEOUT
        eof = False
        while not seen >= WANTED_IDS and not eof:
            try:
                line = lines.get(timeout=max(0.0, deadline - time.monotonic()))
            except queue.Empty:
                break
            if line is None:
                eof = True
                break
            out.append(line)
            try:
                reply_id = json.loads(line).get("id")
            except (ValueError, AttributeError):
                continue
            if isinstance(reply_id, int):
                seen.add(reply_id)

        proc.stdin.close()  # a clean shutdown, as a client disconnecting
        try:
            code: int | None = proc.wait(timeout=30)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()
            code = None
        if not eof:
            out.extend(_drain(lines))
        err.seek(0)
        return out, code, err.read()


def _handler_rejected_bad_id(result: Any) -> bool:
    """The lookup_gene handler ran and returned its structured invalid-ID error."""
    if not isinstance(result, dict) or result.get("isError"):
        return False
    for item in result.get("content") or []:
        try:
            payload = json.loads(item.get("text", ""))
        except (ValueError, AttributeError):
            continue
        if payload.get("success") is False and "Invalid gene ID" in str(payload.get("error")):
            return True
    return False


def check(command: list[str]) -> list[str]:
    """Return a list of problems (empty if the server passed)."""
    out, code, stderr = _exchange(command)
    problems: list[str] = []
    replies: dict[int, dict[str, Any]] = {}
    for line in out:
        try:
            message = json.loads(line)
        except ValueError:
            message = None
        if not isinstance(message, dict) or message.get("jsonrpc") != "2.0":
            problems.append(f"stdout line is not a JSON-RPC message: {line[:200]!r}")
            continue
        if isinstance(message.get("id"), int):
            replies[message["id"]] = message

    init = replies.get(1, {}).get("result")
    if not isinstance(init, dict) or "serverInfo" not in init:
        problems.append("no initialize result")
    listed = replies.get(2, {}).get("result")
    tools = listed.get("tools", []) if isinstance(listed, dict) else []
    names = {t.get("name") for t in tools if isinstance(t, dict)}
    if missing := EXPECTED_TOOLS - names:
        problems.append(f"tools missing from tools/list: {sorted(missing)}")
    if not _handler_rejected_bad_id(replies.get(3, {}).get("result")):
        problems.append(f"tools/call lookup_gene: unexpected reply {replies.get(3)!r}"[:300])
    if code != 0:
        problems.append(f"exit code {code} after stdin closed (None = had to be killed)")
    if problems:
        problems.append(f"stderr tail: {stderr[-1500:]}")
    return problems


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    problems = check(sys.argv[1:])
    for problem in problems:
        print(f"FAIL: {problem}", file=sys.stderr)
    if not problems:
        print(
            f"OK: initialize, tools/list ({len(EXPECTED_TOOLS)} tools), one tools/call, "
            "clean JSON-RPC stdout, exit 0"
        )
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
