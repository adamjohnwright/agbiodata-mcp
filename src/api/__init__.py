"""
REST API for AgBioData MCP: switched off and unsupported (spec 015).

The app refuses to start unless ``AGBIODATA_ENABLE_UNSUPPORTED=1`` is set (see
``src/unsupported.py``); ``/enrichment`` and ``/blast`` answer 410 even then.
The code is kept. Use the MCP server (``mcp_server.py``) instead.
"""
