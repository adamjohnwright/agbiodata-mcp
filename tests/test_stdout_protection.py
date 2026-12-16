"""Stray stdout writes from tool code can't corrupt the MCP stream (constitution II).

The SDK's stdio_server claims fd 1 for protocol messages and points fd 1 at
stderr while serving. This test proves it end to end, offline: a tool that
prints, writes to sys.stdout and to fd 1 still leaves stdout with nothing but
JSON-RPC lines.
"""

import json
import subprocess
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

SERVER = textwrap.dedent("""
    import os, sys
    sys.path.insert(0, {root!r})
    import mcp_server

    def noisy(self):
        print("stray print")
        sys.stdout.write("stray sys.stdout write\\n")
        sys.stdout.flush()
        os.write(1, b"stray fd 1 write\\n")
        return {{"success": True, "databases": {{}}}}

    mcp_server.AgBioDataMCP.get_database_status = noisy
    print("stray print at import time, before serving")
    mcp_server.main()
    """)


def test_tool_output_never_reaches_the_protocol_stream():
    requests = [
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": {"name": "stdout-test", "version": "0"},
            },
        },
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {
            "jsonrpc": "2.0",
            "id": 2,
            "method": "tools/call",
            "params": {"name": "get_database_status", "arguments": {}},
        },
    ]
    with subprocess.Popen(
        [sys.executable, "-c", SERVER.format(root=str(ROOT))],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    ) as proc:
        for r in requests:
            proc.stdin.write(json.dumps(r) + "\n")
        proc.stdin.flush()
        lines = []
        while True:
            line = proc.stdout.readline()
            assert line, "server closed stdout before answering"
            lines.append(line)
            if '"id":2' in line.replace(" ", ""):
                break
        proc.stdin.close()
        stderr = proc.stderr.read()
        proc.wait(timeout=30)

    for line in lines:
        msg = json.loads(line)  # every protocol-time line is JSON-RPC
        assert msg["jsonrpc"] == "2.0"
    answer = json.loads(lines[-1])
    assert answer["result"]["isError"] is False
    assert "stray print" in stderr and "stray fd 1 write" in stderr
