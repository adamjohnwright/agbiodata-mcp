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
  a module;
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
TYPED_ROOTS = ["mcp_server.py", "main.py", "src"]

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
    static = {f: c for f, c in lint.get("per-file-ignores", {}).items() if "*" in f}
    toml = "\n".join(
        [
            f"line-length = {config['line-length']}",
            f"target-version = {json.dumps(config['target-version'])}",
            f"extend-exclude = {json.dumps(config.get('extend-exclude', []))}",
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


def stray_prints() -> list[str]:
    """print() calls outside __main__ blocks and demo/main functions."""
    problems = []
    files = [ROOT / "mcp_server.py", ROOT / "main.py", *sorted((ROOT / "src").rglob("*.py"))]
    for path in files:
        tree = ast.parse(path.read_text())
        for node in tree.body:
            is_main = isinstance(node, ast.If) and "__name__" in ast.unparse(node.test)
            is_demo = isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and any(
                word in node.name for word in ("main", "demo", "example")
            )
            if is_main or is_demo:
                continue
            for sub in ast.walk(node):
                if isinstance(sub, ast.Call) and getattr(sub.func, "id", None) == "print":
                    problems.append(f"{path.relative_to(ROOT)}:{sub.lineno}: print() writes stdout")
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


def check(base: str | None) -> int:
    ruff, mypy = read_baseline(PYPROJECT.read_text())
    errors = stray_prints() + _rule_problems(ruff, mypy) + _drift_problems(ruff, mypy)
    if base:
        errors += _growth_problems(ruff, mypy, base)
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
