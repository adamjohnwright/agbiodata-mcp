"""Opt-in switch for unsupported components (spec 015).

The optional REST API (`src/api/`) and the browser demo
(`web_test_interface.py`) are switched off: the periodic review of
2026-12-17 found invented statistics, a bypassable rate limit, impolite
upstream polling and no tests. Their code is kept, like the login-only
adapters (spec 009). They start only when ``AGBIODATA_ENABLE_UNSUPPORTED=1``
is set, so nobody runs them by accident. The MCP server is unaffected.
"""

import os

ENV_VAR = "AGBIODATA_ENABLE_UNSUPPORTED"


class UnsupportedComponentError(RuntimeError):
    """Raised when a switched-off component is started without opting in."""


def enabled() -> bool:
    """Whether the user has opted in to unsupported components."""
    return os.environ.get(ENV_VAR, "") == "1"


def require(component: str) -> None:
    """Refuse to start ``component`` unless the user has opted in."""
    if not enabled():
        raise UnsupportedComponentError(
            f"The {component} is switched off and unsupported (see "
            f"docs/reviews/2026-12-17-tooling-packaging-api.md). Use the MCP "
            f"server instead. To start it anyway, set {ENV_VAR}=1."
        )
