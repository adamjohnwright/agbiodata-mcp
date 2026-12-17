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
import os
import sys
import sys as s
from builtins import print as echo
from sys import stdout

def tool():
    print("oops")

def get_domains():  # name contains "main"; not script-only
    print("oops")

def get_client():  # called from __main__ AND by server code (review finding)
    print("oops")
    return 1

def server():
    return get_client()

def demo():  # script-only: only the __main__ block refers to it
    print("fine")

def logs():
    print("fine", file=sys.stderr)
    if sys.stdout.isatty():
        pass

def sneaky():
    p = print
    builtins.print("x")
    sys.stdout.write("x")
    stdout.write("x")
    s.stdout.write("x")
    echo("x")
    getattr(builtins, "print")("x")
    __import__("sys")
    os.write(1, b"x")

if __name__ != "__main__":
    print("oops")

if __name__ == "__main__":
    get_client()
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
        "mcp_server.py:9: print() writes stdout",
        "mcp_server.py:12: print() writes stdout",
        "mcp_server.py:15: print() writes stdout",
        "mcp_server.py:30: print used as a value (alias)",
        "mcp_server.py:31: print() writes stdout",
        "mcp_server.py:32: sys.stdout writes stdout",
        "mcp_server.py:33: sys.stdout writes stdout",
        "mcp_server.py:34: sys.stdout writes stdout",
        "mcp_server.py:35: print() writes stdout",
        "mcp_server.py:36: getattr(..., 'print') reaches stdout",
        "mcp_server.py:37: __import__() is not allowed in server code",
        "mcp_server.py:38: os.write(1, ...) writes stdout",
        "mcp_server.py:41: print() writes stdout",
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
respect-gitignore = false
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

[tool.pytest.ini_options]
testpaths = ["tests"]
python_files = ["test_*.py"]
python_classes = ["Test*"]
python_functions = ["test_*"]
addopts = ["-v", "--strict-markers"]
filterwarnings = [
    "error",
    "ignore:The opentelemetry._logs module is deprecated:DeprecationWarning",
]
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


NQ = "no" + "qa"  # built up so this file's own lines aren't read as suppressions


@pytest.mark.parametrize(
    "source, flagged",
    [
        ("# mypy: ignore-errors\nx = 1\n", True),  # review finding
        (f"# ruff: {NQ}: S602\n", True),
        (f"# ruff: {NQ}\n", True),
        (f"# ruff: {NQ}: E741\n", False),
        (f"x = eval(s)  # {NQ}: S307\n", True),
        (f"x = eval(s)  # {NQ.upper()}: S307\n", True),  # review: uppercase dodged it
        (f"x = eval(s)  # {NQ}: S307 x\n", True),  # review: any text counted as a reason
        (f"x = eval(s)  # {NQ}: S307 - trusted constant input\n", False),
        (f"# S307: the input is a constant\nx = eval(s)  # {NQ}: S307\n", False),
        (f"# S307:\nx = eval(s)  # {NQ}: S307\n", True),
        (f"x = 1  # {NQ}: E741\n", False),
    ],
)
def test_suppressions(qb, tmp_path, monkeypatch, source, flagged):
    (tmp_path / "mod.py").write_text(source)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert bool(qb.suppression_problems()) is flagged


def test_repository_config_and_suppressions_are_clean(qb):
    assert qb.config_problems((ROOT / "pyproject.toml").read_text()) == []
    assert qb.suppression_problems() == []


def test_extra_excludes_are_rejected(qb):
    # Review finding: extend-exclude hid a new file from ruff and the baseline.
    text = _with_config().replace(
        "[tool.ruff]\n", '[tool.ruff]\nextend-exclude = [".specify", "src/core/newmod.py"]\n'
    )
    assert any("may not exclude" in e for e in qb.config_problems(text))


@pytest.mark.parametrize(
    "name, content",
    [
        ("mypy.ini", "[mypy]\nstrict = True\n[mypy-src.*]\nignore_errors = True\n"),
        (".mypy.ini", "[mypy]\n"),
        ("ruff.toml", "[lint]\nignore = ['S']\n"),
        ("src/.ruff.toml", "[lint]\n"),
        ("setup.cfg", "[mypy]\nignore_errors = True\n"),
        ("src/pyproject.toml", "[tool.ruff]\nextend-exclude = ['x']\n"),
    ],
)
def test_alternate_config_files_are_rejected(qb, tmp_path, monkeypatch, name, content):
    # Review finding: a root mypy.ini overrode pyproject.toml.
    (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / name).write_text(content)
    (tmp_path / "setup.cfg").exists() or (tmp_path / "setup.cfg").write_text("[metadata]\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert len(qb.alternate_config_problems()) == 1


def test_repository_has_no_alternate_configs(qb):
    assert qb.alternate_config_problems() == []


@pytest.mark.parametrize(
    "old, new, needle",
    [
        # Review: .gitignore/.ignore entries hid files from ruff.
        ("respect-gitignore = false", "respect-gitignore = true", "respect-gitignore"),
        # Review: warnings-as-errors could be switched off in config.
        ('    "error",\n', "", "must start with 'error'"),
        (
            '"ignore:The opentelemetry._logs module is deprecated:DeprecationWarning"',
            '"ignore::DeprecationWarning"',
            "only 'ignore:<exact message>:<Category>'",
        ),
        ('addopts = ["-v", "--strict-markers"]', 'addopts = ["-v", "-W", "ignore"]', "addopts"),
        ('addopts = ["-v", "--strict-markers"]', 'addopts = ["-p no:warnings"]', "addopts"),
        (  # final review: pytest reads the message as a regex
            '"ignore:The opentelemetry._logs module is deprecated:DeprecationWarning"',
            '"ignore:.*.*.*.*.*.*.*.*:DeprecationWarning"',
            "only 'ignore:<exact message>:<Category>'",
        ),
    ],
)
def test_more_config_bypasses_are_rejected(qb, old, new, needle):
    text = _with_config()
    assert old in text
    assert any(needle in e for e in qb.config_problems(text.replace(old, new)))


IG = "ign" + "ore"  # built up so this file isn't flagged by the check it tests


def _snippet(code):
    """Make a sample line parse: give a `with ...:` line a body."""
    return code + ("\n    pass\n" if code.rstrip().endswith(":") else "\n")


SF = "simple" + "filter"


@pytest.mark.parametrize(
    "line, flagged",
    [
        (f'warnings.{SF}("{IG}")', True),
        (f"warnings.filterwarnings('{IG}', category=DeprecationWarning)", True),
        (f'pytestmark = pytest.mark.filterwarnings("{IG}")', True),
        (f'warnings.filterwarnings(action="{IG}")', True),  # final review
        ("with pytest.warns(DeprecationWarning):", False),
    ],
)
def test_tests_may_not_switch_warnings_off(qb, tmp_path, monkeypatch, line, flagged):
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_x.py").write_text(_snippet(line))
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert bool(qb.test_warning_problems()) is flagged


@pytest.mark.parametrize("name", [".ignore", "pytest.ini"])
def test_ignore_and_pytest_ini_files_are_rejected(qb, tmp_path, monkeypatch, name):
    (tmp_path / name).write_text("src/core/newmod.py\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert len(qb.alternate_config_problems()) == 1


# -- spec 017: gaps found by the 2026-12-17 periodic review ----------------


@pytest.mark.parametrize(
    "old, new, needle",
    [
        (  # dots match any character: this ignores almost every warning
            '"ignore:The opentelemetry._logs module is deprecated:DeprecationWarning"',
            '"ignore:..........:DeprecationWarning"',
            "only 'ignore:<exact message>:<Category>'",
        ),
        (  # Warning is the base class: every category
            '"ignore:The opentelemetry._logs module is deprecated:DeprecationWarning"',
            '"ignore:The opentelemetry._logs module is deprecated:Warning"',
            "only 'ignore:<exact message>:<Category>'",
        ),
        (
            'addopts = ["-v", "--strict-markers"]',
            'addopts = ["-o", "filterwarnings=ignore"]',
            "addopts",
        ),
        (
            'addopts = ["-v", "--strict-markers"]',
            'addopts = ["--override-ini=filterwarnings="]',
            "addopts",
        ),
        ("strict = true", 'strict = true\nfollow_imports = "skip"', "follow_imports"),
        ("strict = true", 'strict = true\npython_version = "3.13"', "python_version"),
    ],
)
def test_spec017_config_bypasses_are_rejected(qb, old, new, needle):
    text = _with_config()
    assert old in text
    assert any(needle in e for e in qb.config_problems(text.replace(old, new)))


def test_build_and_dist_may_be_excluded(qb):
    text = _with_config().replace(
        "respect-gitignore = false",
        'respect-gitignore = false\nextend-exclude = [".specify", "build", "dist"]',
    )
    assert qb.config_problems(text) == []


RW = "reset" + "warnings"
CW = "catch_" + "warnings"
AL = "addini" + "value_line"
AW = "alw" + "ays"


@pytest.mark.parametrize(
    "line, flagged",
    [
        (f'warnings.{SF}("default")', True),
        (f"warnings.{RW}()", True),
        (f'with warnings.{CW}(action="{IG}"):', True),
        (f'warnings.filterwarnings(category=DeprecationWarning, action="{IG}")', True),
        (f'warnings.filterwarnings("{AW}")', True),
        (f'config.{AL}("filterwarnings", "{IG}")', True),
        (f"with warnings.{CW}(record=True) as w:", False),
        ("warnings.warn('x', DeprecationWarning)", False),
    ],
)
def test_spec017_tests_may_not_change_warning_filters(qb, tmp_path, monkeypatch, line, flagged):
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_x.py").write_text(_snippet(line))
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert bool(qb.test_warning_problems()) is flagged


def test_root_conftest_is_scanned(qb, tmp_path, monkeypatch):
    (tmp_path / "tests").mkdir()
    (tmp_path / "conftest.py").write_text(f'import warnings\nwarnings.{SF}("{IG}")\n')
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert qb.test_warning_problems() == [
        "conftest.py:2: tests may not ignore warnings",
    ]


NTC = "no_type_" + "check"


@pytest.mark.parametrize(
    "where, flagged", [("src/mod.py", True), ("scripts/s.py", True), ("tests/test_m.py", False)]
)
def test_decorator_skipping_type_checks_is_rejected(qb, tmp_path, monkeypatch, where, flagged):
    path = tmp_path / where
    path.parent.mkdir(parents=True)
    path.write_text(f"from typing import {NTC}\n\n@{NTC}\ndef f(x): return x\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert bool(qb.suppression_problems()) is flagged


PRODUCT_FILES = [
    "mcp_server.py",
    "src/core/gene_search.py",
    "src/core/orthologs.py",
    "src/core/federated.py",
    "src/core/germplasm.py",
    "src/core/protein_function.py",
    "src/core/upstream.py",
    "src/adapters/_http_policy.py",
]
GOOD_SCRIPT = (
    "set -euo pipefail\n"
    '"$PY" -m coverage report --format=total\n'
    '"$PY" -m coverage report --fail-under=94 --include=\\\n' + ",\\\n".join(PRODUCT_FILES) + "\n"
)


def _floor_repo(tmp_path, monkeypatch, qb, whole, product, base_whole=25, base_product=94):
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    monkeypatch.setattr(qb, "PYPROJECT", tmp_path / "pyproject.toml")
    (tmp_path / "scripts").mkdir()
    pyproject = "[tool.coverage.run]\nbranch = true\n[tool.coverage.report]\nfail_under = {}\n"
    script = GOOD_SCRIPT.replace("--fail-under=94", "--fail-under={}")
    (tmp_path / "pyproject.toml").write_text(pyproject.format(whole))
    (tmp_path / qb.COVERAGE_SCRIPT).write_text(script.format(product) if product else "true\n")
    base = {
        "pyproject.toml": pyproject.format(base_whole),
        qb.COVERAGE_SCRIPT: script.format(base_product),
    }
    monkeypatch.setattr(qb, "_git_show", lambda ref, path: base[path])


@pytest.mark.parametrize(
    "whole, product, bad",
    [(25, 94, False), (30, 95, False), (20, 94, True), (25, 90, True), (25, None, True)],
)
def test_coverage_floors_may_not_drop(qb, tmp_path, monkeypatch, whole, product, bad):
    _floor_repo(tmp_path, monkeypatch, qb, whole, product)
    assert bool(qb._floor_problems("origin/main")) is bad


def test_repository_floors_match_main_or_higher(qb):
    import subprocess

    try:
        problems = qb._floor_problems("main")
    except subprocess.CalledProcessError:
        pytest.skip("no local main branch")
    assert problems == []


# -- spec 017 review round 1 ------------------------------------------------


@pytest.mark.parametrize(
    "source",
    [
        f'pytestmark = pytest.mark.filterwarnings(\n    "{IG}::DeprecationWarning"\n)\n',
        f'import warnings\nwith warnings.{CW}(\n    action="{IG}"\n):\n    pass\n',
        f'def pytest_configure(config):\n    config.{AL}(\n        "filterwarnings", "{IG}::X"\n    )\n',
        'import warnings\nwarnings.filters.insert(0, ("x", None, Warning, None, 0))\n',
        "import warnings\nwarnings._filters_" + "mutated()\n",
    ],
)
def test_wrapped_and_direct_filter_changes_are_found(qb, tmp_path, monkeypatch, source):
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "conftest.py").write_text(source)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert qb.test_warning_problems()


@pytest.mark.parametrize("name", ["pytest.toml", ".pytest.toml", ".pytest.ini"])
def test_pytest9_config_files_are_rejected(qb, tmp_path, monkeypatch, name):
    (tmp_path / name).write_text("[pytest]\n")
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert len(qb.alternate_config_problems()) == 1


@pytest.mark.parametrize(
    "addopts",
    [
        '"-v -W ignore"',
        '["-vWignore::DeprecationWarning"]',
        '["-p", "no:unraisableexception"]',
        '["--ignore=tests/test_warnings_canary.py"]',
        '["-k", "not canary"]',
        '["--deselect", "tests/test_warnings_canary.py"]',
    ],
)
def test_addopts_allowlist(qb, addopts):
    text = _with_config().replace('addopts = ["-v", "--strict-markers"]', f"addopts = {addopts}")
    assert any("addopts" in e for e in qb.config_problems(text))


def test_good_coverage_script_parses(qb):
    assert qb._product_floor(GOOD_SCRIPT) == (94.0, [])


def test_repository_coverage_script_parses(qb):
    floor, problems = qb._product_floor((ROOT / qb.COVERAGE_SCRIPT).read_text())
    assert floor is not None and problems == []


@pytest.mark.parametrize(
    "old, new",
    [
        ("src/adapters/_http_policy.py\n", "src/adapters/_http_policy.py || true\n"),
        ("--fail-under=94", '--fail-under="10"'),
        ("--fail-under=94", "--fail-under=94.0e-9"),
        ("src/core/federated.py,\\\n", ""),
        ("set -euo pipefail\n", ""),
        (
            '"$PY" -m coverage report --format=total',
            '"$PY" -m coverage report --format=total; true',
        ),
    ],
)
def test_coverage_script_tricks_are_rejected(qb, old, new):
    assert old in GOOD_SCRIPT
    assert qb._product_floor(GOOD_SCRIPT.replace(old, new))[1]


def test_comment_does_not_count_as_floor(qb):
    script = GOOD_SCRIPT.replace("--fail-under=94 ", "") + "# --fail-under=94\n"
    assert qb._product_floor(script)[0] is None


COV = """[tool.coverage.run]
source = ["src", "mcp_server"]
omit = ["*/tests/*"]
[tool.coverage.report]
fail_under = 25
exclude_lines = ["pragma: no cover"]
"""


@pytest.mark.parametrize(
    "old, new",
    [
        ('omit = ["*/tests/*"]', 'omit = ["*/tests/*", "src/core/*"]'),
        ('exclude_lines = ["pragma: no cover"]', 'exclude_lines = ["pragma: no cover", "def "]'),
        ("fail_under = 25", 'fail_under = 25\nexclude_also = ["def "]'),
        ('source = ["src", "mcp_server"]', 'source = ["src"]'),
    ],
)
def test_coverage_settings_may_not_shrink_what_is_measured(qb, old, new):
    assert qb._coverage_setting_problems(COV, COV.replace(old, new), "main")


# -- spec 017 review round 2 ------------------------------------------------


@pytest.mark.parametrize(
    "source",
    [
        f'QUIET = "{IG}::DeprecationWarning"\npytestmark = pytest.mark.filterwarnings(QUIET)\n',
        f'key = "filter" + "warnings"\nconfig.{AL}(key, "{IG}::X")\n',
        'pytestmark = pytest.mark.filterwarnings("i::DeprecationWarning")\n',
        'pytestmark = pytest.mark.filterwarnings("::DeprecationWarning")\n',
        f'pytestmark = pytest.mark.filterwarnings(" {IG}::DeprecationWarning")\n',
        f"from warnings import {SF} as quiet\n",
        f'getattr(warnings, "{SF}")("{IG}")\n',
        "import warnings as w\nw.filters.insert(0, None)\n",
        f'with warnings.{CW}(**{{"action": "{IG}"}}):\n    pass\n',
        'monkeypatch.setattr(warnings, "warn", lambda *a, **k: None)\n',
    ],
)
def test_round2_filter_changes_are_found(qb, tmp_path, monkeypatch, source):
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_x.py").write_text(source)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert qb.test_warning_problems()


@pytest.mark.parametrize(
    "source",
    [
        'pytestmark = pytest.mark.filterwarnings("error")\n',
        "import warnings\nwarnings.warn('x', DeprecationWarning, stacklevel=1)\n",
        "with pytest.warns(DeprecationWarning):\n    pass\n",
    ],
)
def test_round2_legitimate_code_is_not_flagged(qb, tmp_path, monkeypatch, source):
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_x.py").write_text(source)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert qb.test_warning_problems() == []


@pytest.mark.parametrize(
    "name, content",
    [
        (".coveragerc", "[report]\nfail_under = 1\n"),
        ("setup.cfg", "[coverage:report]\nfail_under = 1\n"),
        ("tox.ini", "[pytest]\naddopts = -p no:warnings\n"),
    ],
)
def test_coverage_and_pytest_side_configs_are_rejected(qb, tmp_path, monkeypatch, name, content):
    (tmp_path / name).write_text(content)
    monkeypatch.setattr(qb, "ROOT", tmp_path)
    assert len(qb.alternate_config_problems()) == 1


@pytest.mark.parametrize(
    "old, new",
    [
        ("set -euo pipefail\n", "set -euo pipefail\nexit 0\n"),
        ("set -euo pipefail\n", "set -euo pipefail\nset +e\n"),
        ("set -euo pipefail\n", "set -euo pipefail\nPY=true\n"),
        ("--fail-under=94 ", "--fail-under=94 --omit=src/core/federated.py "),
        ("--format=total", "--format=total --rcfile=setup.cfg"),
    ],
)
def test_coverage_script_flow_tricks_are_rejected(qb, old, new):
    assert old in GOOD_SCRIPT
    assert qb._product_floor(GOOD_SCRIPT.replace(old, new))[1]


@pytest.mark.parametrize(
    "old, new",
    [
        ("fail_under = 25", 'fail_under = 25\nomit = ["src/core/*"]'),
        ('omit = ["*/tests/*"]', 'omit = ["*/tests/*"]\ninclude = ["src/adapters/*"]'),
    ],
)
def test_more_coverage_settings_may_not_shrink(qb, old, new):
    base = COV.replace("[tool.coverage.run]\n", "[tool.coverage.run]\nbranch = true\n")
    assert qb._coverage_setting_problems(base, base.replace(old, new), "main")


def test_branch_coverage_stays_on(qb):
    base = COV.replace("[tool.coverage.run]\n", "[tool.coverage.run]\nbranch = true\n")
    assert qb._coverage_setting_problems(base, base, "main") == []
    assert qb._coverage_setting_problems(base, base.replace("true", "false"), "main")


@pytest.mark.parametrize(
    "old, new",
    [
        ('python_files = ["test_*.py"]', 'python_files = ["test_w*.py"]'),
        ('addopts = ["-v", "--strict-markers"]', 'addopts = ["-v"]'),
    ],
)
def test_pytest_discovery_and_strict_markers_pinned(qb, old, new):
    text = _with_config()
    assert old in text
    assert qb.config_problems(text.replace(old, new))
