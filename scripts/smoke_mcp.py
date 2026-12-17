#!/usr/bin/env python3
"""Smoke-test an installed MCP server over stdio (spec 016).

Usage: python scripts/smoke_mcp.py <command> [args...]
  e.g. python scripts/smoke_mcp.py /tmp/venv/bin/agbiodata-mcp
       python scripts/smoke_mcp.py docker run -i --rm --network none agbiodata-mcp

Sends initialize + tools/list, and fails unless the server answers both,
lists every expected tool, and writes nothing but JSON-RPC to stdout. Makes
no upstream request (tools/list only), so it can run with no network.
"""

import json
import subprocess
import sys
import tempfile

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

MESSAGES = [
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
]


def check(command: list[str]) -> list[str]:
    """Run the server; return a list of problems (empty if it passed)."""
    stdin = "".join(json.dumps(m) + "\n" for m in MESSAGES)
    # Run outside the checkout so an installed server can't import local files.
    with tempfile.TemporaryDirectory() as cwd:
        proc = subprocess.run(
            command,
            input=stdin,
            capture_output=True,
            text=True,
            timeout=120,
            cwd=cwd,
            check=False,
        )
    problems: list[str] = []
    replies: dict[int, dict[str, object]] = {}
    for line in proc.stdout.splitlines():
        try:
            message = json.loads(line)
        except ValueError:
            problems.append(f"non-JSON on stdout: {line[:200]!r}")
            continue
        if isinstance(message, dict) and isinstance(message.get("id"), int):
            replies[message["id"]] = message
    init = replies.get(1, {}).get("result")
    if not isinstance(init, dict) or "serverInfo" not in init:
        problems.append("no initialize result")
    listed = replies.get(2, {}).get("result")
    tools = listed.get("tools", []) if isinstance(listed, dict) else []
    names = {t.get("name") for t in tools if isinstance(t, dict)}
    if missing := EXPECTED_TOOLS - names:
        problems.append(f"tools missing from tools/list: {sorted(missing)}")
    if problems:
        problems.append(f"exit code {proc.returncode}; stderr tail: {proc.stderr[-1500:]}")
    return problems


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    problems = check(sys.argv[1:])
    for problem in problems:
        print(f"FAIL: {problem}", file=sys.stderr)
    if not problems:
        print(f"OK: initialize and tools/list ({len(EXPECTED_TOOLS)} tools), clean stdout")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
