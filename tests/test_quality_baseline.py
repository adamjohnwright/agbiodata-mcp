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


STDOUT_SAMPLE = """\
import builtins
import sys

def tool():
    print("oops")

def get_domains():  # name contains "main" but is not script-only
    print("oops")

def demo():  # only called from the __main__ block
    helper()

def helper():
    print("fine")

def logs():
    print("fine", file=sys.stderr)
    if sys.stdout.isatty():
        pass

def sneaky():
    p = print
    builtins.print("x")
    sys.stdout.write("x")

if __name__ != "__main__":
    print("oops")

if __name__ == "__main__":
    demo()
    print("fine")
"""


def test_stray_prints_catches_every_stdout_write(qb, tmp_path, monkeypatch):
    # Review finding: name heuristics, '!=' guards, aliases, builtins.print and
    # sys.stdout.write slipped through; print(file=sys.stderr) was flagged.
    (tmp_path / "src").mkdir()
    (tmp_path / "mcp_server.py").write_text(STDOUT_SAMPLE)
    (tmp_path / "main.py").write_text("x = 1\n")
    (tmp_path / "src" / "a.py").write_text("class A:\n    def f(self):\n        print(1)\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert qb.stray_prints() == [
        "mcp_server.py:5: print() writes stdout",
        "mcp_server.py:8: print() writes stdout",
        "mcp_server.py:22: print used as a value (alias)",
        "mcp_server.py:23: builtins.print writes stdout",
        "mcp_server.py:24: sys.stdout writes stdout",
        "mcp_server.py:27: print() writes stdout",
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


def _with_config(extra_ruff="", extra_mypy="", ignore='["E501"]', strict="true"):
    return f"""\
[tool.ruff]
line-length = 100
[tool.ruff.lint]
select = ["E", "W", "F", "B", "S", "T20", "UP", "SIM", "C90", "RUF", "PLE", "PLW", "ASYNC", "PGH"]
ignore = {ignore}
[tool.ruff.lint.mccabe]
max-complexity = 10
[tool.ruff.lint.per-file-ignores]
"tests/**" = ["S101"]
{extra_ruff}
# BEGIN-LEGACY-RUFF
"src/old.py" = ["C901"]
# END-LEGACY-RUFF

[tool.mypy]
files = ["mcp_server.py", "main.py", "src", "scripts"]
strict = {strict}
{extra_mypy}
[[tool.mypy.overrides]]
# BEGIN-LEGACY-MYPY
module = [
    "src.old",
]
ignore_errors = true
# END-LEGACY-MYPY
"""


def test_clean_config_has_no_problems(qb):
    assert qb.config_problems(_with_config()) == []


@pytest.mark.parametrize(
    "kwargs, needle",
    [
        # Review finding: exemptions outside the markers bypassed the rules.
        ({"extra_ruff": '"src/core/new*.py" = ["S", "F"]'}, "outside the generated baseline"),
        ({"extra_ruff": '"tests/**/x.py" = ["T201"]'}, "outside the generated baseline"),
        ({"ignore": '["E501", "S"]'}, "ignore may only list"),
        ({"strict": "false"}, "strict must be true"),
        ({"extra_mypy": "disable_error_code = ['no-untyped-def']"}, "may not set"),
    ],
)
def test_config_bypasses_are_rejected(qb, kwargs, needle):
    assert any(needle in e for e in qb.config_problems(_with_config(**kwargs)))


def test_second_mypy_override_is_rejected(qb):
    text = (
        _with_config() + '\n[[tool.mypy.overrides]]\nmodule = ["src.new"]\nignore_errors = true\n'
    )
    assert any("only the generated legacy block" in e for e in qb.config_problems(text))


@pytest.mark.parametrize(
    "source, flagged",
    [
        ("# mypy: ignore-errors\nx = 1\n", True),  # review finding
        ("# ruff: noqa: S602\n", True),
        ("# ruff: noqa\n", True),
        ("# ruff: noqa: E741\n", False),
        ("x = eval(s)  # noqa: S307\n", True),
        ("x = eval(s)  # noqa: S307 - trusted constant input\n", False),
        ("# S307: input is a constant\nx = eval(s)  # noqa: S307\n", False),
        ("x = 1  # noqa: E741\n", False),
    ],
)
def test_suppressions(qb, tmp_path, monkeypatch, source, flagged):
    (tmp_path / "mod.py").write_text(source)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert bool(qb.suppression_problems()) is flagged


def test_repository_config_and_suppressions_are_clean(qb):
    assert qb.config_problems((ROOT / "pyproject.toml").read_text()) == []
    assert qb.suppression_problems() == []
