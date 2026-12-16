#!/usr/bin/env python3
"""
Setup script for AgBioData MCP.

This file is maintained for backwards compatibility with older pip versions
and editable installs. The primary configuration is in pyproject.toml.

For most use cases, use:
    pip install -e .           # Development install
    pip install -e ".[dev]"    # Development install with dev dependencies
    pip install -e ".[all]"    # Development install with all optional dependencies
"""

from setuptools import setup

# All configuration is now in pyproject.toml
# This file exists for compatibility with:
# - Older pip versions that don't support PEP 517/518
# - Some editable install scenarios
# - Legacy tooling

if __name__ == "__main__":
    setup()
