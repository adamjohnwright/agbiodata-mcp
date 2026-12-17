"""Canary: our own warnings really fail the test run (spec 017).

The quality checker inspects the pytest config and test code statically; this
runs pytest with the repository's real configuration on a test that emits a
DeprecationWarning, and expects a failure. If any setting, plugin or conftest
turned warnings back off, this test fails.
"""

import subprocess
import sys
import uuid
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

CANARY = """\
import warnings


def test_emits_our_own_warning():
    warnings.warn("agbiodata canary: this must be an error", DeprecationWarning, stacklevel=1)
"""


def test_our_deprecation_warning_fails_the_run():
    # Unique name: parallel runs cannot race. Not collected by normal runs
    # (does not match test_*.py), so a leftover after a kill is harmless.
    canary = ROOT / "tests" / f"_canary_{uuid.uuid4().hex}.py"
    canary.write_text(CANARY)
    try:
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(canary)],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
    finally:
        canary.unlink()
    assert proc.returncode == 1, proc.stdout[-2000:]
    assert "agbiodata canary: this must be an error" in proc.stdout
    assert "1 failed" in proc.stdout
