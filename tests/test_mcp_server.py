"""Protocol tests for the MCP server, through a real MCP client session.

Tool implementations are stubbed, so these run offline.
"""

import json
import threading

import anyio
import pytest
from mcp import Client

from mcp_server import AgBioDataMCP, build_server


class StubApp(AgBioDataMCP):
    """AgBioDataMCP with network-free tool implementations."""

    def __init__(self):
        super().__init__()
        self.release = threading.Event()

    def lookup_gene(self, gene_id):
        return {"success": True, "found": True, "gene": {"id": gene_id}}

    def search_genes(self, query, organism="G. max", limit=10):
        raise RuntimeError("upstream exploded")

    def list_organisms(self):
        # Blocks until the test releases it, to prove the loop stays responsive.
        self.release.wait(timeout=10)
        return {"success": True, "organisms": []}


@pytest.fixture
def app():
    return StubApp()


def _text(result):
    assert len(result.content) == 1
    assert result.content[0].type == "text"
    return result.content[0].text


async def test_list_tools_matches_definitions(app):
    async with Client(build_server(app)) as client:
        result = await client.list_tools()

    listed = {t.name: t for t in result.tools}
    assert list(listed) == [t["name"] for t in app.tools]
    for spec in app.tools:
        tool = listed[spec["name"]]
        assert tool.description == spec["description"]
        assert tool.input_schema == spec["inputSchema"]
        assert tool.annotations.read_only_hint is True
        assert tool.annotations.destructive_hint is False
        assert tool.annotations.open_world_hint is True


async def test_call_tool_returns_json_text(app):
    async with Client(build_server(app)) as client:
        result = await client.call_tool("lookup_gene", {"gene_id": "AT1G65480"})

    assert not result.is_error
    assert json.loads(_text(result)) == {
        "success": True,
        "found": True,
        "gene": {"id": "AT1G65480"},
    }


async def test_missing_required_argument_is_tool_error(app):
    async with Client(build_server(app)) as client:
        result = await client.call_tool("lookup_gene", {})

    assert result.is_error
    assert "gene_id" in _text(result)


async def test_wrong_argument_type_is_tool_error(app):
    async with Client(build_server(app)) as client:
        result = await client.call_tool("lookup_gene", {"gene_id": 42})

    assert result.is_error


async def test_unknown_tool_is_tool_error(app):
    async with Client(build_server(app)) as client:
        result = await client.call_tool("no_such_tool", {})
        assert result.is_error
        assert "no_such_tool" in _text(result)
        # Session is still usable.
        ok = await client.call_tool("lookup_gene", {"gene_id": "X"})
        assert not ok.is_error


async def test_exception_in_tool_is_tool_error_and_session_survives(app):
    async with Client(build_server(app)) as client:
        result = await client.call_tool("search_genes", {"query": "DREB1"})
        assert result.is_error
        assert "upstream exploded" in _text(result)

        ok = await client.call_tool("lookup_gene", {"gene_id": "X"})
        assert not ok.is_error


async def test_other_requests_answered_while_tool_blocks(app):
    async with Client(build_server(app)) as client:
        results = {}

        async def slow_call():
            results["slow"] = await client.call_tool("list_organisms", {})

        async with anyio.create_task_group() as tg:
            tg.start_soon(slow_call)
            await anyio.sleep(0.1)
            with anyio.fail_after(5):
                listed = await client.list_tools(cache_mode="bypass")
            assert len(listed.tools) == len(app.tools)
            assert "slow" not in results  # tool still running when list_tools returned
            app.release.set()

    assert not results["slow"].is_error
