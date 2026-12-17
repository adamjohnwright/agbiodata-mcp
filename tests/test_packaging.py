"""Packaging stays complete (spec 016).

`[tool.setuptools] packages` is an explicit list, so a new subpackage would
be silently left out of the wheel; CI's `package` job would then fail only if
the server imports it at startup. Check the list directly.
"""

from pathlib import Path

import pytest

tomllib = pytest.importorskip("tomllib")

ROOT = Path(__file__).resolve().parent.parent


def test_every_src_package_is_packaged():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["setuptools"]
    listed = set(config["packages"])
    found = {
        ".".join(init.parent.relative_to(ROOT).parts)
        for init in (ROOT / "src").rglob("__init__.py")
        if "__pycache__" not in init.parts
    }
    assert found - listed == set(), "add these to [tool.setuptools] packages"
    assert listed - found == set(), "these packages no longer exist"


def test_console_script_targets_packaged_module():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())
    modules = set(project["tool"]["setuptools"]["py-modules"])
    target = project["project"]["scripts"]["agbiodata-mcp"]
    assert target.split(":")[0] in modules
