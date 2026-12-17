#!/usr/bin/env python3
"""
AgBioData MCP - entry point.

Usage:
    python main.py            Run the MCP server on stdio (default)
    python main.py mcp        Same as above
    python main.py api        Unsupported REST API (switched off; spec 015)
    python main.py web        Unsupported browser demo (switched off; spec 015)
"""

import argparse
import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(
        description="AgBioData MCP - MCP server for agricultural biological databases"
    )
    parser.add_argument(
        "command",
        nargs="?",
        default="mcp",
        choices=["mcp", "api", "web"],
        help="what to run (default: mcp)",
    )
    args = parser.parse_args()

    sys.path.insert(0, str(ROOT))
    if args.command != "mcp":
        from src.unsupported import UnsupportedComponentError, require

        try:
            require("REST API" if args.command == "api" else "web demo")
        except UnsupportedComponentError as e:
            sys.exit(str(e))
    if args.command == "mcp":
        from mcp_server import main as mcp_main

        mcp_main()
    elif args.command == "api":
        from src.api.fastapi_server import main as api_main

        api_main()
    else:
        runpy.run_path(str(ROOT / "web_test_interface.py"), run_name="__main__")


if __name__ == "__main__":
    main()
