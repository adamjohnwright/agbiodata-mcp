"""Tests for the legacy quality baseline checker (spec 013)."""

import importlib.util
import sys
from pathlib import Path

import pytest

pytest.importorskip("tomllib")  # the checker runs on Python 3.11+ (CI lint job)

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def qb():
    spec = importlib.util.spec_from_file_location(
        "quality_baseline", ROOT / "scripts" / "quality_baseline.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["quality_baseline"] = module
    spec.loader.exec_module(module)
    return module


SAMPLE = """\
[tool.ruff.lint.per-file-ignores]
"tests/**" = ["S101"]
# BEGIN-LEGACY-RUFF
"src/old.py" = ["C901", "UP006"]
# END-LEGACY-RUFF

[[tool.mypy.overrides]]
# BEGIN-LEGACY-MYPY
module = [
    "src.old",
]
ignore_errors = true
# END-LEGACY-MYPY
"""


def test_read_baseline(qb):
    ruff, mypy = qb.read_baseline(SAMPLE)
    assert ruff == {"src/old.py": {"C901", "UP006"}}
    assert mypy == {"src.old"}


def test_replace_section_is_positional(qb):
    # Regression: replacing by value turned an empty section ("\n") into a
    # replacement of every newline in pyproject.toml.
    text = "a\nb\n# BEGIN\n# END\nc\n"
    out = qb._replace_section(text, "# BEGIN", "# END", "\nX = 1\n")
    assert out == "a\nb\n# BEGIN\nX = 1\n# END\nc\n"


@pytest.mark.parametrize(
    "code, forbidden",
    [
        ("F401", True),
        ("E902", True),
        ("PLE0101", True),
        ("S324", True),
        ("B006", True),
        ("B023", True),
        ("SIM102", False),  # regression: "S" must mean bandit, not SIM
        ("B904", False),
        ("UP006", False),
        ("E741", False),
        ("C901", False),
    ],
)
def test_forbidden_rules(qb, code, forbidden):
    assert bool(qb.FORBIDDEN.match(code)) is forbidden


def test_rule_problems_reject_product_files_and_forbidden_codes(qb):
    errors = qb._rule_problems(
        {"mcp_server.py": {"C901"}, "src/old.py": {"S110", "UP006"}},
        {"src.core.upstream", "src.old"},
    )
    assert any("mcp_server.py" in e and "product-path" in e for e in errors)
    assert any("src/old.py" in e and "S110" in e for e in errors)
    assert any("src.core.upstream" in e for e in errors)
    assert not any("src.old:" in e for e in errors)


def test_stray_prints_flags_only_code_outside_main(qb, tmp_path, monkeypatch):
    (tmp_path / "src").mkdir()
    (tmp_path / "mcp_server.py").write_text(
        "def tool():\n    print('oops')\n\n"
        "def demo():\n    print('fine')\n\n"
        "if __name__ == '__main__':\n    print('fine')\n"
    )
    (tmp_path / "main.py").write_text("x = 1\n")
    (tmp_path / "src" / "a.py").write_text("class A:\n    def f(self):\n        print(1)\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    problems = qb.stray_prints()
    assert problems == [
        "mcp_server.py:2: print() writes stdout",
        "src/a.py:3: print() writes stdout",
    ]


def test_repository_has_no_stray_prints(qb):
    assert qb.stray_prints() == []


def test_repository_baseline_has_no_forbidden_entries(qb):
    ruff, mypy = qb.read_baseline((ROOT / "pyproject.toml").read_text())
    assert qb._rule_problems(ruff, mypy) == []


def test_growth_against_base(qb, monkeypatch):
    grown = SAMPLE.replace('"src/old.py" = ["C901", "UP006"]', '"src/old.py" = ["C901"]')
    monkeypatch.setattr(qb, "_git_show", lambda ref, path: grown)
    errors = qb._growth_problems({"src/old.py": {"C901", "UP006"}}, {"src.old", "src.new"}, "main")
    assert any("UP006" in e for e in errors)
    assert any("src.new" in e for e in errors)
    monkeypatch.setattr(qb, "_git_show", lambda ref, path: SAMPLE)
    assert qb._growth_problems({"src/old.py": {"C901"}}, {"src.old"}, "main") == []


def test_growth_check_skipped_when_base_has_no_baseline(qb, monkeypatch):
    monkeypatch.setattr(qb, "_git_show", lambda ref, path: "[project]\nname = 'x'\n")
    assert qb._growth_problems({"src/old.py": {"C901"}}, {"src.old"}, "main") == []
