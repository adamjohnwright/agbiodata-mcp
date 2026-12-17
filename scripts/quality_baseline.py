#!/usr/bin/env python3
"""Legacy lint/type baseline for the strict quality gates (spec 013).

Older modules don't meet the strict ruff rules or ``mypy --strict`` yet. Rather
than lower the bar for everyone, pyproject.toml lists exactly which files are
exempt from which ruff rules, and which modules mypy skips. That list may only
shrink.

    python scripts/quality_baseline.py update            # rewrite the lists from current code
    python scripts/quality_baseline.py check [--base REF]  # CI: fail on any violation below

``check`` fails if:
- a listed exemption is no longer needed (fix -> delete it from the list);
- the list exempts a product-path file, or uses a rule that must hold everywhere;
- compared with ``--base`` (e.g. origin/main), the list gained a file, a rule or
  a module, or a coverage floor went down (spec 017);
- anything in src/, mcp_server.py or main.py calls print() outside an
  ``if __name__ == "__main__"`` block or a demo/main function (stdout carries
  MCP protocol messages; constitution II).

``update`` refuses to add entries unless ``--allow-growth`` is given (only for
setting the baseline up; never in a normal PR).
"""

from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
import sys
import tempfile
import tomllib
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
PYPROJECT = ROOT / "pyproject.toml"

# Product path: the MCP tools and what they call. Never exempt.
PRODUCT = [
    "mcp_server.py",
    "src/core/gene_search.py",
    "src/core/orthologs.py",
    "src/core/federated.py",
    "src/core/germplasm.py",
    "src/core/protein_function.py",
    "src/core/upstream.py",
    "src/adapters/_http_policy.py",
]
# Rules that must hold in every file: likely bugs and security problems.
# (print is checked by stray_prints(): legacy adapters print only in __main__ demos.)
FORBIDDEN = re.compile(r"^(F\d|E9|PLE|S\d|B006|B008|B023|PGH)")  # S\d: bandit, not SIM
TYPED_ROOTS = ["mcp_server.py", "main.py", "src", "scripts"]

RUFF_BEGIN = "# BEGIN-LEGACY-RUFF"
RUFF_END = "# END-LEGACY-RUFF"
MYPY_BEGIN = "# BEGIN-LEGACY-MYPY"
MYPY_END = "# END-LEGACY-MYPY"


# ---------------------------------------------------------------- reading


def _section(text: str, begin: str, end: str) -> str:
    start = text.index(begin) + len(begin)
    return text[start : text.index(end, start)]


def read_baseline(text: str) -> tuple[dict[str, set[str]], set[str]]:
    """(ruff: file -> codes, mypy: modules) as listed between the markers."""
    ruff_toml = tomllib.loads("[x]\n" + _section(text, RUFF_BEGIN, RUFF_END))["x"]
    mypy_block = _section(text, MYPY_BEGIN, MYPY_END)
    modules = set(re.findall(r'^\s*"([\w.]+)",', mypy_block, re.M))
    return {f: set(codes) for f, codes in ruff_toml.items()}, modules


def _replace_section(text: str, begin: str, end: str, body: str) -> str:
    """Replace what lies between the two markers (by position, not by value)."""
    start = text.index(begin) + len(begin)
    return text[:start] + body + text[text.index(end, start) :]


def _git_show(ref: str, path: str) -> str:
    return subprocess.run(
        ["git", "show", f"{ref}:{path}"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout


# --------------------------------------------------------------- measuring


def ruff_violations() -> dict[str, set[str]]:
    """Every strict-rule violation, ignoring the legacy exemptions."""
    config = tomllib.loads(PYPROJECT.read_text())["tool"]["ruff"]
    lint = config["lint"]
    static = {f: c for f, c in lint.get("per-file-ignores", {}).items() if f in ALLOWED_STATIC}
    toml = "\n".join(
        [
            f"line-length = {config['line-length']}",
            f"target-version = {json.dumps(config['target-version'])}",
            f"extend-exclude = {json.dumps(config.get('extend-exclude', []))}",
            "respect-gitignore = false",
            "[lint]",
            f"select = {json.dumps(lint['select'])}",
            f"ignore = {json.dumps(lint.get('ignore', []))}",
            "[lint.mccabe]",
            f"max-complexity = {lint['mccabe']['max-complexity']}",
            "[lint.flake8-bugbear]",
            "extend-immutable-calls = "
            + json.dumps(lint["flake8-bugbear"]["extend-immutable-calls"]),
            "[lint.per-file-ignores]",
            *(f"{json.dumps(f)} = {json.dumps(c)}" for f, c in static.items()),
        ]
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ruff.toml"
        path.write_text(toml + "\n")
        out = subprocess.run(
            [sys.executable, "-m", "ruff", "check", "--config", str(path), "--exit-zero",
             "--output-format", "json", "."],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )  # fmt: skip
    found: dict[str, set[str]] = defaultdict(set)
    for item in json.loads(out.stdout):
        found[Path(item["filename"]).relative_to(ROOT).as_posix()].add(item["code"])
    return dict(found)


def mypy_failing_modules() -> set[str]:
    """Modules with ``mypy --strict`` errors, ignoring the legacy list."""
    out = subprocess.run(
        [
            sys.executable,
            "-m",
            "mypy",
            "--strict",
            "--follow-imports=silent",
            "--ignore-missing-imports",
            "--no-error-summary",
            "--config-file=/dev/null",
            "--python-version=3.10",
            *TYPED_ROOTS,
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,  # mypy exits 1 when it finds errors; that's the point
    )
    modules = set()
    for line in out.stdout.splitlines():
        match = re.match(r"^([\w/]+)\.py:\d+: error:", line)
        if match:
            path = match.group(1)
            modules.add(path.removesuffix("/__init__").replace("/", "."))
    return modules


# ------------------------------------------------------------------ prints


def _is_main_guard(node: ast.stmt) -> bool:
    """``if __name__ == "__main__":`` exactly (not ``!=``, not other tests)."""
    if not isinstance(node, ast.If) or not isinstance(node.test, ast.Compare):
        return False
    test = node.test
    return (
        isinstance(test.left, ast.Name)
        and test.left.id == "__name__"
        and len(test.ops) == 1
        and isinstance(test.ops[0], ast.Eq)
        and isinstance(test.comparators[0], ast.Constant)
        and test.comparators[0].value == "__main__"
    )


_SCRIPT_NAMES = re.compile(r"^_?(main|demo\w*)$")
_STDOUT_TARGETS = ("print", "builtins.print", "sys.stdout", "sys.__stdout__")


def _referenced_names(nodes: list[ast.stmt]) -> set[str]:
    return {n.id for node in nodes for n in ast.walk(node) if isinstance(n, ast.Name)}


def _script_only(tree: ast.Module, used_elsewhere: set[str]) -> set[int]:
    """ids of top-level statements that only run as a script: ``__main__``
    guards, and functions named ``main``/``demo...`` that nothing outside
    script-only code refers to."""
    exempt = {id(n) for n in tree.body if _is_main_guard(n)}
    for n in tree.body:
        if (
            isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
            and _SCRIPT_NAMES.match(n.name)
            and n.name not in used_elsewhere
        ):
            exempt.add(id(n))
    return exempt


def _aliases(tree: ast.Module) -> dict[str, str]:
    """Local name -> dotted origin for imports (``import sys as s``,
    ``from sys import stdout as out``, ``from builtins import print as p``)."""
    names = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for a in n.names:
                names[a.asname or a.name.split(".")[0]] = (
                    a.name if a.asname else a.name.split(".")[0]
                )
        elif isinstance(n, ast.ImportFrom) and n.module:
            for a in n.names:
                names[a.asname or a.name] = f"{n.module}.{a.name}"
    return names


def _dotted(node: ast.AST, aliases: dict[str, str]) -> str | None:
    if isinstance(node, ast.Name):
        return aliases.get(node.id, node.id)
    if isinstance(node, ast.Attribute):
        base = _dotted(node.value, aliases)
        return f"{base}.{node.attr}" if base else None
    return None


def _stdout_call(n: ast.Call, aliases: dict[str, str]) -> str | None:
    func = _dotted(n.func, aliases)
    if func in ("print", "builtins.print"):
        target = next((k.value for k in n.keywords if k.arg == "file"), None)
        if target is None or _dotted(target, aliases) in ("sys.stdout", "sys.__stdout__"):
            return "print() writes stdout"
    name = n.args[1] if func == "getattr" and len(n.args) > 1 else None
    if isinstance(name, ast.Constant) and name.value in ("print", "stdout", "__stdout__"):
        return f"getattr(..., {name.value!r}) reaches stdout"
    if func == "__import__":
        return "__import__() is not allowed in server code"
    if (
        func == "os.write"
        and n.args
        and isinstance(n.args[0], ast.Constant)
        and n.args[0].value == 1
    ):
        return "os.write(1, ...) writes stdout"
    return None


def _stdout_uses(node: ast.AST, aliases: dict[str, str]) -> list[tuple[int, str]]:
    """Ways a statement can write to stdout (best effort; the end-to-end test
    tests/test_stdout_protection.py is the guarantee)."""
    found = []
    calls = {id(n.func) for n in ast.walk(node) if isinstance(n, ast.Call)}
    # Reading stdout's properties is harmless: sys.stdout.isatty(), .fileno()
    harmless = {
        id(n.value)
        for n in ast.walk(node)
        if isinstance(n, ast.Attribute) and n.attr in ("isatty", "fileno", "encoding")
    }
    for n in ast.walk(node):
        if isinstance(n, ast.Call):
            what = _stdout_call(n, aliases)
            if what:
                found.append((n.lineno, what))
        elif id(n) in calls or id(n) in harmless:
            continue
        elif isinstance(n, ast.Name) and _dotted(n, aliases) in ("print", "builtins.print"):
            found.append((n.lineno, "print used as a value (alias)"))
        elif (
            isinstance(n, (ast.Name, ast.Attribute))
            and _dotted(n, aliases) in ("sys.stdout", "sys.__stdout__", "builtins.print")
            and (isinstance(n, ast.Attribute) or n.id in aliases)
        ):
            found.append((n.lineno, f"{_dotted(n, aliases)} writes stdout"))
    return sorted(set(found))


def stray_prints() -> list[str]:
    """Writes to stdout outside script-only code in the server's modules.

    stdout carries MCP protocol messages (constitution II). Only ``if __name__
    == "__main__":`` blocks and functions named ``main``/``demo...`` that no
    other code refers to may print.
    """
    files = [ROOT / "mcp_server.py", ROOT / "main.py", *sorted((ROOT / "src").rglob("*.py"))]
    trees = {path: ast.parse(path.read_text()) for path in files}
    used_elsewhere: set[str] = set()
    for tree in trees.values():
        others = [n for n in tree.body if not _is_main_guard(n)]
        # Names used outside guards, excluding each function's own definition.
        for n in others:
            body = n.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) else [n]
            used_elsewhere |= _referenced_names(body)
            used_elsewhere |= {x.attr for x in ast.walk(n) if isinstance(x, ast.Attribute)}
    problems = []
    for path, tree in trees.items():
        exempt = _script_only(tree, used_elsewhere)
        aliases = _aliases(tree)
        rel = path.relative_to(ROOT)
        for node in tree.body:
            if id(node) not in exempt:
                problems += [f"{rel}:{line}: {what}" for line, what in _stdout_uses(node, aliases)]
    return problems


# ----------------------------------------------------------------- config

# Exemptions allowed outside the generated baseline: exactly these.
ALLOWED_STATIC = {
    "tests/**": {"S101", "S603"},
    "examples/**": {"T201"},
    "scripts/*.py": {"T201", "S603", "S607"},
}
REQUIRED_SELECT = {
    "E", "W", "F", "B", "S", "T20", "UP", "SIM", "C90", "RUF", "PLE", "PLW", "ASYNC", "PGH",
}  # fmt: skip
ALLOWED_IGNORE = {"E501"}
ALLOWED_EXCLUDE = {".specify", ".claude", "venv", "build", "dist"}
# Config files ruff or mypy would read instead of (or as well as) pyproject.toml.
ALT_CONFIGS = (
    "ruff.toml", ".ruff.toml", "mypy.ini", ".mypy.ini", ".ignore",
    # pytest reads these before pyproject.toml (pytest 9 adds the TOML ones).
    "pytest.ini", ".pytest.ini", "pytest.toml", ".pytest.toml",
    # coverage reads .coveragerc before pyproject.toml.
    ".coveragerc",
)  # fmt: skip
# Values that would quietly check less (spec 017).
MYPY_PINNED = {"follow_imports": {"silent", "normal"}, "python_version": {"3.10"}}
MYPY_KEYS = {
    "python_version", "files", "strict", "follow_imports", "ignore_missing_imports",
    "warn_unused_configs", "overrides",
}  # fmt: skip


def _ruff_config_problems(ruff_cfg: dict[str, Any], legacy: set[str]) -> list[str]:
    lint = ruff_cfg.get("lint", {})
    errors = []
    missing = REQUIRED_SELECT - set(lint.get("select", []))
    if missing:
        errors.append(f"[tool.ruff.lint] select is missing {sorted(missing)}")
    extra = set(lint.get("ignore", [])) - ALLOWED_IGNORE
    if extra:
        errors.append(
            f"[tool.ruff.lint] ignore may only list {sorted(ALLOWED_IGNORE)}, not {sorted(extra)}"
        )
    for key in ("extend-ignore", "extend-per-file-ignores", "unfixable"):
        if key in lint or key in ruff_cfg:
            errors.append(f"[tool.ruff] {key} is not allowed; use the generated baseline")
    if ruff_cfg.get("respect-gitignore") is not False:
        errors.append("[tool.ruff] respect-gitignore must be false (ignore files can't hide code)")
    excluded = set(ruff_cfg.get("extend-exclude", [])) - ALLOWED_EXCLUDE
    if excluded or "exclude" in ruff_cfg:
        errors.append(f"[tool.ruff] may not exclude more files ({sorted(excluded)})")
    if lint.get("mccabe", {}).get("max-complexity", 99) > 10:
        errors.append("[tool.ruff.lint.mccabe] max-complexity must be <= 10")
    return errors + _per_file_problems(lint.get("per-file-ignores", {}), legacy)


def _per_file_problems(per_file: dict[str, list[str]], legacy: set[str]) -> list[str]:
    """per-file-ignores outside the baseline must be one of the fixed exemptions."""
    return [
        f"per-file-ignores {pattern!r} = {codes} is outside the generated baseline "
        "and not one of the fixed exemptions"
        for pattern, codes in per_file.items()
        if pattern not in legacy
        and (pattern not in ALLOWED_STATIC or not set(codes) <= ALLOWED_STATIC[pattern])
    ]


def _mypy_config_problems(mypy_cfg: dict[str, Any], legacy: set[str]) -> list[str]:
    errors = []
    unknown = set(mypy_cfg) - MYPY_KEYS
    if unknown:
        errors.append(f"[tool.mypy] may not set {sorted(unknown)}")
    if mypy_cfg.get("strict") is not True:
        errors.append("[tool.mypy] strict must be true")
    for key, allowed in MYPY_PINNED.items():
        if key in mypy_cfg and mypy_cfg[key] not in allowed:
            errors.append(f"[tool.mypy] {key} must be one of {sorted(allowed)}")
    missing = set(TYPED_ROOTS) - set(mypy_cfg.get("files", []))
    if missing:
        errors.append(f"[tool.mypy] files is missing {sorted(missing)}")
    overrides = mypy_cfg.get("overrides", [])
    if len(overrides) != 1 or set(overrides[0].get("module", [])) != legacy:
        errors.append("[[tool.mypy.overrides]]: only the generated legacy block is allowed")
    elif set(overrides[0]) != {"module", "ignore_errors"}:
        errors.append("[[tool.mypy.overrides]]: the legacy block may only set ignore_errors")
    return errors


def alternate_config_problems() -> list[str]:
    """Other config files that would change what ruff or mypy check."""
    skip = {".venv", "venv", ".specify", ".claude", ".git", "build", "dist"}
    errors = []
    for path in sorted(ROOT.rglob("*")):
        rel = path.relative_to(ROOT)
        if skip & set(rel.parts) or not path.is_file():
            continue
        if path.name in ALT_CONFIGS:
            errors.append(f"{rel}: lint/type config belongs in pyproject.toml only")
        elif path.name == "pyproject.toml" and rel != Path("pyproject.toml"):
            if re.search(r"^\[tool\.(ruff|mypy)", path.read_text(), re.M):
                errors.append(f"{rel}: nested ruff/mypy config is not allowed")
        elif path.name in ("setup.cfg", "tox.ini") and re.search(
            r"^\[(mypy|flake8|ruff|coverage:|tool:pytest|pytest)", path.read_text(), re.M
        ):
            errors.append(f"{rel}: lint/type/test config belongs in pyproject.toml only")
    return errors


# ignore:<exact message>:<Category>. pytest reads the message as a regex, so
# no regex operators (a '.' is allowed: it only matches itself and any char).
_WARNING_IGNORE = re.compile(r"^ignore:([^:*+?\[\]{}()|^$\\]{10,}):(\w+)$")
# Dots match any character, so the message must be mostly literal text, and
# the category must be specific (spec 017: "ignore:..........:Warning").
_MIN_LETTERS = 10
_BROAD_CATEGORIES = {"Warning", "UserWarning", "Exception", "BaseException"}


def _warning_filter_ok(spec: str) -> bool:
    match = _WARNING_IGNORE.match(spec)
    if not match:
        return False
    message, category = match.groups()
    letters = sum(ch.isalpha() for ch in message)
    return letters >= _MIN_LETTERS and category not in _BROAD_CATEGORIES


def _pytest_config_problems(pytest_cfg: dict[str, Any]) -> list[str]:
    """Warnings stay errors: only exact-message ignores for third-party warnings."""
    errors = []
    filters = pytest_cfg.get("filterwarnings", [])
    if not filters or filters[0] != "error":
        errors.append("[tool.pytest.ini_options] filterwarnings must start with 'error'")
    errors += [
        f"filterwarnings {f!r}: only 'ignore:<exact message>:<Category>' is allowed"
        for f in filters[1:]
        if not _warning_filter_ok(f)
    ]
    for key, value in PYTEST_PINNED.items():
        if pytest_cfg.get(key) != value:
            errors.append(f"[tool.pytest.ini_options] {key} must be {value}")
    return errors + _addopts_problems(pytest_cfg.get("addopts", []))


# Test discovery stays as it is, so tests can't be dropped by renaming rules.
PYTEST_PINNED = {
    "testpaths": ["tests"],
    "python_files": ["test_*.py"],
    "python_classes": ["Test*"],
    "python_functions": ["test_*"],
}


# Every addopts token must be one of these (spec 017 review: a denylist missed
# combined short flags, plugins switched off with -p, --ignore/-k/--deselect).
ADDOPTS_ALLOWED = {"-v", "-q", "-ra", "--strict-markers", "--strict-config", "-m", "not live"}
ADDOPTS_PREFIXES = ("--tb=",)


def _addopts_problems(addopts: object) -> list[str]:
    if not isinstance(addopts, list):
        return ["[tool.pytest.ini_options] addopts must be a list of options"]
    bad = [
        token
        for token in addopts
        if token not in ADDOPTS_ALLOWED and not str(token).startswith(ADDOPTS_PREFIXES)
    ]
    if bad:
        return [f"[tool.pytest.ini_options] addopts may only use {sorted(ADDOPTS_ALLOWED)}: {bad}"]
    if "--strict-markers" not in addopts:
        return ["[tool.pytest.ini_options] addopts must include --strict-markers"]
    return []


# Any change to the warnings filters from test code (spec 017). Calls are
# found in the syntax tree, so line wrapping can't hide them.
_FILTER_CALLS = {"simplefilter", "resetwarnings", "_filters_mutated", "disable_warnings"}
_WARNING_NAMES = {"simplefilter", "resetwarnings", "filters", "_filters_mutated", "filterwarnings"}


def _arg(call: ast.Call, keyword: str) -> ast.expr | None:
    """The first positional argument, or the named one."""
    for kw in call.keywords:
        if kw.arg == keyword:
            return kw.value
    return call.args[0] if call.args else None


def _literal(node: ast.expr | None) -> str | None:
    return str(node.value) if isinstance(node, ast.Constant) else None


def _call_name(call: ast.Call) -> str:
    func = call.func
    return func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", "")


def _is_warnings(node: ast.expr | None) -> bool:
    return isinstance(node, ast.Name) and node.id == "warnings"


def _filter_action_not_error(call: ast.Call) -> bool:
    """warnings.filterwarnings(action) / mark.filterwarnings("action:..."): anything
    but a literal "error" (pytest accepts prefixes such as "i", and "" = default)."""
    value = _literal(_arg(call, "action"))
    return value is None or value.split(":", 1)[0].strip() != "error"


def _call_changes_filters(call: ast.Call) -> bool:
    name = _call_name(call)
    if name in _FILTER_CALLS:
        return True
    if name == "filterwarnings":
        return _filter_action_not_error(call)
    if name == "catch_warnings":
        return any(
            kw.arg in (None, "action")  # None: **kwargs
            or (kw.arg == "record" and _literal(kw.value) != "True")
            for kw in call.keywords
        )
    if name == "addinivalue_line":
        key = _literal(_arg(call, "name"))
        return key is None or key == "filterwarnings"
    if name in ("getattr", "setattr"):  # getattr(warnings, ...), monkeypatch.setattr(warnings, ...)
        target = call.args[0] if call.args else None
        return _is_warnings(target) or (_literal(target) or "").startswith("warnings.")
    return False


def _changes_warning_filters(node: ast.AST) -> bool:
    if isinstance(node, ast.Attribute) and node.attr == "filters":
        return True  # warnings.filters / w.filters
    if isinstance(node, ast.Import):  # import warnings as w
        return any(a.name == "warnings" and a.asname for a in node.names)
    if isinstance(node, ast.ImportFrom) and node.module == "warnings":
        return any(a.name in _WARNING_NAMES or a.asname for a in node.names)
    return isinstance(node, ast.Call) and _call_changes_filters(node)


def _test_files() -> list[Path]:
    """Everything under tests/, plus every conftest.py (a root one runs too)."""
    skip = {".venv", "venv", ".specify", ".claude", ".git", "build", "dist"}
    found = set((ROOT / "tests").rglob("*.py"))
    found |= {p for p in ROOT.rglob("conftest.py") if not skip & set(p.relative_to(ROOT).parts)}
    return sorted(found)


def test_warning_problems() -> list[str]:
    """Tests may not switch warnings off (use pytest.warns to expect one)."""
    problems = []
    for path in _test_files():
        rel = path.relative_to(ROOT)
        try:
            tree = ast.parse(path.read_text())
        except SyntaxError as e:
            problems.append(f"{rel}: cannot parse ({e.msg})")
            continue
        lines = sorted(
            {getattr(n, "lineno", 0) for n in ast.walk(tree) if _changes_warning_filters(n)}
        )
        problems += [f"{rel}:{line}: tests may not ignore warnings" for line in lines]
    return problems


def config_problems(text: str) -> list[str]:
    """Settings outside the baseline that would weaken the gates."""
    tool = tomllib.loads(text)["tool"]
    legacy_ruff, legacy_mypy = read_baseline(text)
    return (
        _ruff_config_problems(tool.get("ruff", {}), set(legacy_ruff))
        + _mypy_config_problems(tool.get("mypy", {}), legacy_mypy)
        + _pytest_config_problems(tool.get("pytest", {}).get("ini_options", {}))
    )


_NOQA = re.compile(r"#\s*noqa\s*:\s*([A-Z]+[0-9]*(?:\s*,\s*[A-Z]+[0-9]*)*)(.*)$", re.I)
_REASON = re.compile(r"[A-Za-z]{3,}(?:\W+[A-Za-z]{2,}){2,}")  # at least three words
_FILE_NOQA = re.compile(r"^\s*#\s*(?:ruff|flake8)\s*:\s*noqa", re.I)
_MYPY_INLINE = re.compile(r"^\s*#\s*mypy\s*:", re.I)
# Split so this line does not match itself.
_NO_TYPE_CHECK = re.compile(r"\bno_type_" r"check(_decorator)?\b")


def _noqa_problems(lines: list[str], i: int, where: str) -> list[str]:
    """``# noqa`` on line ``i``: never-exempt rules need a reason."""
    match = _NOQA.search(lines[i])
    if not match:
        return []
    problems = []
    codes = [c.strip().upper() for c in match.group(1).split(",")]
    for code in (c for c in codes if FORBIDDEN.match(c)):
        above = lines[i - 1].strip() if i else ""
        said_above = above.startswith(f"# {code}:") and _REASON.search(above)
        if not _REASON.search(match.group(2)) and not said_above:
            problems.append(f"{where}: '# noqa: {code}' needs a reason")
    return problems


def _line_problems(rel: Path, lines: list[str], i: int) -> list[str]:
    line, where = lines[i], f"{rel}:{i + 1}"
    problems = []
    if _MYPY_INLINE.match(line):
        problems.append(f"{where}: '# mypy:' comments are not allowed")
    if _NO_TYPE_CHECK.search(line) and rel.parts[0] != "tests":
        problems.append(f"{where}: a decorator that skips type checking is not allowed")
    if _FILE_NOQA.match(line):
        rest = line.split("noqa", 1)[1]
        codes = re.findall(r"[A-Z]+[0-9]*", rest)
        if ":" not in rest or any(FORBIDDEN.match(c) for c in codes):
            problems.append(f"{where}: file-wide noqa may not cover bug/security rules")
    return problems + _noqa_problems(lines, i, where)


def suppression_problems() -> list[str]:
    """Inline comments that would switch the gates off.

    - ``# mypy: ...`` (e.g. ignore-errors) is not allowed anywhere;
    - the decorator that skips type checking is not allowed outside tests;
    - file-wide ``# ruff: noqa`` may not cover never-exempt rules;
    - ``# noqa: <never-exempt rule>`` needs a reason, after the codes or in a
      comment on the line above that names the rule.
    """
    problems = []
    skip = {".venv", "venv", ".specify", ".claude", ".git", "build", "dist"}
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT)
        if skip & set(rel.parts):
            continue
        lines = path.read_text().splitlines()
        for i in range(len(lines)):
            problems += _line_problems(rel, lines, i)
    return problems


# ----------------------------------------------------------------- writing


def render(ruff: dict[str, set[str]], mypy: set[str]) -> tuple[str, str]:
    ruff_lines = "".join(
        f'"{f}" = [{", ".join(json.dumps(c) for c in sorted(codes))}]\n'
        for f, codes in sorted(ruff.items())
    )
    mypy_lines = "".join(f'    "{m}",\n' for m in sorted(mypy))
    return "\n" + ruff_lines, "\nmodule = [\n" + mypy_lines + "]\nignore_errors = true\n"


def update(allow_growth: bool) -> int:
    text = PYPROJECT.read_text()
    old_ruff, old_mypy = read_baseline(text)
    ruff = {f: c for f, c in ruff_violations().items() if f not in PRODUCT}
    mypy = {m for m in mypy_failing_modules() if f"{m.replace('.', '/')}.py" not in PRODUCT}
    grown = [f"{f}: {sorted(c - old_ruff.get(f, set()))}" for f, c in ruff.items()]
    grown = [g for g in grown if not g.endswith("[]")] + sorted(mypy - old_mypy)
    if grown and not allow_growth:
        print("Refusing to grow the baseline (fix the code instead):", *grown, sep="\n  ")
        return 1
    ruff_text, mypy_text = render(ruff, mypy)
    text = _replace_section(text, RUFF_BEGIN, RUFF_END, ruff_text)
    text = _replace_section(text, MYPY_BEGIN, MYPY_END, mypy_text)
    tomllib.loads(text)  # never write a pyproject.toml that doesn't parse
    PYPROJECT.write_text(text)
    print(f"Baseline: {len(ruff)} files exempt from some ruff rules, {len(mypy)} mypy modules.")
    return 0


# ---------------------------------------------------------------- checking


def _rule_problems(ruff: dict[str, set[str]], mypy: set[str]) -> list[str]:
    """Exemptions that are never allowed."""
    errors = []
    for f, codes in ruff.items():
        if f in PRODUCT:
            errors.append(f"{f}: product-path files may not be exempt from lint rules")
        bad = sorted(c for c in codes if FORBIDDEN.match(c))
        if bad:
            errors.append(f"{f}: rules {bad} must hold everywhere; fix the code")
    errors += [
        f"{m}: product-path modules may not skip type checking"
        for m in mypy
        if f"{m.replace('.', '/')}.py" in PRODUCT
    ]
    return errors


def _drift_problems(ruff: dict[str, set[str]], mypy: set[str]) -> list[str]:
    """Differences between the baseline and what the code actually violates."""
    errors = []
    actual = ruff_violations()
    for f in sorted(set(ruff) | set(actual)):
        listed, found = ruff.get(f, set()), actual.get(f, set())
        if listed - found:
            errors.append(f"{f}: no longer violates {sorted(listed - found)}; rerun update")
        if found - listed:
            errors.append(
                f"{f}: violates {sorted(found - listed)}, which the baseline doesn't allow"
            )
    errors += [
        f"{m}: now passes mypy --strict; rerun update"
        for m in sorted(mypy - mypy_failing_modules())
    ]
    return errors


def _growth_problems(ruff: dict[str, set[str]], mypy: set[str], base: str) -> list[str]:
    """Anything added to the baseline compared with ``base``."""
    old_text = _git_show(base, "pyproject.toml")
    if RUFF_BEGIN not in old_text or MYPY_BEGIN not in old_text:
        print(f"{base} has no baseline yet (it is being introduced); growth not checked.")
        return []
    old_ruff, old_mypy = read_baseline(old_text)
    errors = [
        f"{f}: baseline grew by {sorted(codes - old_ruff.get(f, set()))} compared with {base}"
        for f, codes in ruff.items()
        if codes - old_ruff.get(f, set())
    ]
    errors += [
        f"{m}: added to the mypy baseline compared with {base}" for m in sorted(mypy - old_mypy)
    ]
    return errors


COVERAGE_SCRIPT = "scripts/check_coverage.sh"


_SHELL_TRICKS = re.compile(r"[;&|`#$]")  # after removing the "$PY" prefix
# coverage settings that can only shrink what is measured or reported.
COVERAGE_GROW_ONLY = {("run", "source")}
COVERAGE_NO_GROWTH = {
    ("run", "omit"), ("run", "include"), ("report", "omit"), ("report", "include"),
    ("report", "exclude_lines"), ("report", "exclude_also"),
}  # fmt: skip


def _coverage_commands(script_text: str) -> list[str]:
    """`coverage report` command lines, continuations joined, comments dropped."""
    joined = re.sub(r"\\\n", "", script_text)
    lines = [ln.strip() for ln in joined.splitlines()]
    return [ln for ln in lines if "coverage report" in ln and not ln.startswith("#")]


def _product_floor(script_text: str) -> tuple[float | None, list[str]]:
    """The product-path floor, and problems with how the script applies it."""
    problems = []
    floors = []
    for command in _coverage_commands(script_text):
        rest = command.replace('"$PY"', "")
        if _SHELL_TRICKS.search(rest):
            problems.append(f"{COVERAGE_SCRIPT}: coverage command must stand alone: {command!r}")
        match = re.search(r"--fail-under=(\d+)(?:\s|$)", command)
        if "--fail-under" in command and not match:
            problems.append(f"{COVERAGE_SCRIPT}: --fail-under must be a plain integer")
        if match:
            floors.append(float(match.group(1)))
            include = re.search(r"--include=(\S+)", command)
            listed = set(include.group(1).split(",")) if include else set()
            if missing := set(PRODUCT) - listed:
                problems.append(f"{COVERAGE_SCRIPT}: product floor must include {sorted(missing)}")
    if "set -euo pipefail" not in script_text:
        problems.append(f"{COVERAGE_SCRIPT}: must run with set -euo pipefail")
    problems += _script_flow_problems(script_text)
    return (min(floors) if floors else None), problems


_COVERAGE_ARG = re.compile(r"^(--format=total|--fail-under=\d+|--include=\S+)$")
_ALLOWED_PY = {"PY=.venv/bin/python", 'PY="${PYTHON:-python}"'}


def _script_flow_problems(script_text: str) -> list[str]:
    """No early exit, no `set +e`, no other interpreter, no extra coverage options."""
    problems = []
    for line in (ln.strip() for ln in re.sub(r"\\\n", "", script_text).splitlines()):
        if re.match(r"(exit|return)\b|set\s+\+", line):
            problems.append(f"{COVERAGE_SCRIPT}: {line!r} is not allowed")
        if re.match(r"PY\s*=", line) and line not in _ALLOWED_PY:
            problems.append(f"{COVERAGE_SCRIPT}: PY may only be {sorted(_ALLOWED_PY)}")
        if "coverage report" in line and not line.startswith("#"):
            args = line.split("coverage report", 1)[1].split()
            if bad := [a for a in args if not _COVERAGE_ARG.match(a)]:
                problems.append(f"{COVERAGE_SCRIPT}: coverage report option(s) not allowed: {bad}")
    return problems


def _floors(pyproject_text: str, script_text: str) -> dict[str, float | None]:
    report = tomllib.loads(pyproject_text).get("tool", {}).get("coverage", {}).get("report", {})
    whole = report.get("fail_under")
    return {
        "whole codebase (pyproject fail_under)": float(whole) if whole is not None else None,
        f"product path ({COVERAGE_SCRIPT} --fail-under)": _product_floor(script_text)[0],
    }


def _coverage_setting_problems(old_text: str, new_text: str, base: str) -> list[str]:
    def get(text: str, table: str, key: str) -> set[str]:
        cov = tomllib.loads(text).get("tool", {}).get("coverage", {})
        return set(cov.get(table, {}).get(key, []))

    errors = []
    for table, key in sorted(COVERAGE_NO_GROWTH):
        if added := get(new_text, table, key) - get(old_text, table, key):
            errors.append(f"[tool.coverage.{table}] {key} gained {sorted(added)} vs {base}")
    for table, key in sorted(COVERAGE_GROW_ONLY):
        if removed := get(old_text, table, key) - get(new_text, table, key):
            errors.append(f"[tool.coverage.{table}] {key} lost {sorted(removed)} vs {base}")
    run = tomllib.loads(new_text).get("tool", {}).get("coverage", {}).get("run", {})
    if run.get("branch") is not True:
        errors.append("[tool.coverage.run] branch must be true")
    return errors


def _floor_problems(base: str) -> list[str]:
    """Coverage floors may not go down or disappear compared with ``base``."""
    old_pyproject = _git_show(base, "pyproject.toml")
    script = (ROOT / COVERAGE_SCRIPT).read_text()
    old = _floors(old_pyproject, _git_show(base, COVERAGE_SCRIPT))
    new = _floors(PYPROJECT.read_text(), script)
    errors = _product_floor(script)[1]
    errors += _coverage_setting_problems(old_pyproject, PYPROJECT.read_text(), base)
    for name, before in old.items():
        now = new[name]
        if before is not None and (now is None or float(now) < float(before)):
            errors.append(f"coverage floor {name} went from {before} to {now} vs {base}")
    return errors


def check(base: str | None) -> int:
    ruff, mypy = read_baseline(PYPROJECT.read_text())
    text = PYPROJECT.read_text()
    errors = stray_prints() + suppression_problems() + config_problems(text)
    errors += alternate_config_problems() + test_warning_problems()
    errors += _rule_problems(ruff, mypy) + _drift_problems(ruff, mypy)
    if base:
        errors += _growth_problems(ruff, mypy, base) + _floor_problems(base)
    for e in errors:
        print(e)
    print(f"Baseline: {len(ruff)} files, {len(mypy)} mypy modules; {len(errors)} problem(s).")
    return 1 if errors else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    up = sub.add_parser("update")
    up.add_argument("--allow-growth", action="store_true")
    ck = sub.add_parser("check")
    ck.add_argument("--base", help="git ref to compare against, e.g. origin/main")
    args = parser.parse_args()
    if args.command == "update":
        return update(args.allow_growth)
    return check(args.base)


if __name__ == "__main__":
    sys.exit(main())
