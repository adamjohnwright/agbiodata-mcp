#!/usr/bin/env bash
# Coverage floors (constitution, Development Workflow). Run after
# `pytest --cov`; CI runs it too. Raise floors as coverage rises.
set -euo pipefail
PY="${PYTHON:-python}"

# Whole codebase: floor from [tool.coverage.report] fail_under in pyproject.toml.
"$PY" -m coverage report > /dev/null

# Product path (MCP tools and what they call): its own, higher floor, so large
# untested adapters can't mask a drop here.
"$PY" -m coverage report --fail-under=94 --include=\
mcp_server.py,\
src/core/gene_search.py,\
src/core/orthologs.py,\
src/core/federated.py,\
src/core/germplasm.py,\
src/core/protein_function.py,\
src/core/upstream.py,\
src/adapters/_http_policy.py
