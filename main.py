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
import importlib.util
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
        if importlib.util.find_spec("fastapi") is None:
            sys.exit('The REST API needs the api extra: pip install "agbiodata-mcp[api]"')
        from src.api.fastapi_server import main as api_main

        api_main()
    else:
        demo = ROOT / "web_test_interface.py"
        if not demo.is_file():
            sys.exit("The web demo runs only from a source checkout (it is not installed).")
        runpy.run_path(str(demo), run_name="__main__")


if __name__ == "__main__":
    main()
