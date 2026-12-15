"""Live smoke tests: call real upstream databases through the MCP server.

Not run by default. Run with: pytest -m live
"""

import pytest

from mcp_server import AgBioDataMCP

pytestmark = pytest.mark.live


@pytest.fixture(scope="module")
def server():
    return AgBioDataMCP()


def test_lookup_gene_ensembl_plants(server):
    result = server.lookup_gene("AT1G65480")
    assert result["success"] is True
    assert result["gene"]["id"] == "AT1G65480"


def test_tools_call_roundtrip(server):
    response = server.handle_request(
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "tools/call",
            "params": {"name": "lookup_gene", "arguments": {"gene_id": "AT1G65480"}},
        }
    )
    assert "result" in response
    assert response["result"]["content"][0]["type"] == "text"
