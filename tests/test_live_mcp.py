"""Live end-to-end tests: launch the stdio server and call real upstream databases.

Not run by default. Run with: pytest -m live
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest
from mcp import Client, StdioServerParameters

pytestmark = pytest.mark.live

SERVER = str(Path(__file__).resolve().parent.parent / "mcp_server.py")


async def test_sdk_client_over_stdio_lookup_gene():
    params = StdioServerParameters(command=sys.executable, args=[SERVER])
    async with Client(params) as client:
        tools = await client.list_tools()
        assert "lookup_gene" in [t.name for t in tools.tools]

        result = await client.call_tool("lookup_gene", {"gene_id": "AT1G65480"})

    assert not result.is_error
    payload = json.loads(result.content[0].text)
    assert payload["success"] is True
    assert payload["gene"]["id"] == "AT1G65480"


def test_legacy_handshake_client_over_stdio():
    """Older clients (initialize handshake, ping) must still work."""
    requests = [
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": {"name": "legacy-test", "version": "0"},
            },
        },
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "ping"},
        {
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {"name": "lookup_gene", "arguments": {"gene_id": "AT1G65480"}},
        },
    ]
    proc = subprocess.Popen(
        [sys.executable, SERVER],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    responses = {}
    try:
        for r in requests:
            proc.stdin.write(json.dumps(r) + "\n")
        proc.stdin.flush()
        # Keep stdin open (as real clients do) until the tool call is answered.
        while 3 not in responses:
            line = proc.stdout.readline()
            assert line, "server closed stdout before answering"
            msg = json.loads(line)
            if "id" in msg:
                responses[msg["id"]] = msg
    finally:
        proc.stdin.close()
        proc.wait(timeout=30)
        proc.stdout.close()  # warnings are errors: no unclosed pipes (spec 013)

    assert responses[1]["result"]["protocolVersion"] == "2025-06-18"
    assert responses[2]["result"] == {}
    assert responses[3]["result"]["isError"] is False
    assert json.loads(responses[3]["result"]["content"][0]["text"])["success"] is True
