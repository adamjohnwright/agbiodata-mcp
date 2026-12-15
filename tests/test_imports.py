"""Every module in the package must import on all supported Python versions."""

import importlib
import pkgutil

import pytest

import src

MODULES = sorted(m.name for m in pkgutil.walk_packages(src.__path__, "src."))


@pytest.mark.parametrize("module", MODULES)
def test_module_imports(module):
    importlib.import_module(module)


def test_mcp_server_imports():
    import mcp_server

    assert mcp_server.AgBioDataMCP().tools
