#!/usr/bin/env python3
"""
AgBioData MPC - Main Entry Point

Run the MPC system with sample data or in production mode.

Usage:
    python main.py demo          - Run demonstration with sample data
    python main.py server        - Start the REST API server
    python main.py server --port 9000 - Start server on custom port
    python main.py stats         - Show system statistics
"""

import argparse
import logging
import sys

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def run_demo():
    """Run the demonstration."""
    from examples.demo import main as demo_main
    demo_main()


def run_server(host: str = "localhost", port: int = 8080):
    """Start the REST API server."""
    from src.core.mpc_node import MPCHub
    from src.api.server import create_app
    from examples.sample_data import create_all_sample_data

    # Create MPC Hub
    hub = MPCHub()

    # Load sample data
    logger.info("Loading sample data...")
    all_data = create_all_sample_data()
    for db_name, entities in all_data.items():
        hub.ingest_database(db_name, entities)
        logger.info(f"Loaded {len(entities)} entities from {db_name}")

    # Create and start server
    server = create_app(hub)
    server.host = host
    server.port = port

    print(f"\nAgBioData MPC API Server")
    print(f"========================")
    print(f"Running on http://{host}:{port}")
    print(f"\nAvailable databases: {', '.join(hub.get_databases())}")
    print(f"\nPress Ctrl+C to stop\n")

    server.start(blocking=True)


def show_stats():
    """Show system statistics."""
    from src.core.mpc_node import MPCHub
    from examples.sample_data import create_all_sample_data

    hub = MPCHub()
    all_data = create_all_sample_data()

    print("\nAgBioData MPC Statistics")
    print("=" * 40)

    for db_name, entities in all_data.items():
        hub.ingest_database(db_name, entities)

    stats = hub.get_statistics()

    print(f"\nDatabases: {stats['num_databases']}")
    print(f"Total Entities: {stats['total_entities']}")

    print("\nPer-Database Breakdown:")
    for db_name, count in stats['databases'].items():
        print(f"  {db_name}: {count} entities")

    print()


def main():
    parser = argparse.ArgumentParser(
        description="AgBioData MPC - Multi-Party Computation for Agricultural Databases"
    )
    subparsers = parser.add_subparsers(dest="command", help="Command to run")

    # Demo command
    demo_parser = subparsers.add_parser("demo", help="Run demonstration")

    # Server command
    server_parser = subparsers.add_parser("server", help="Start REST API server")
    server_parser.add_argument("--host", default="localhost", help="Server host")
    server_parser.add_argument("--port", type=int, default=8080, help="Server port")

    # Stats command
    stats_parser = subparsers.add_parser("stats", help="Show system statistics")

    args = parser.parse_args()

    if args.command == "demo":
        run_demo()
    elif args.command == "server":
        run_server(args.host, args.port)
    elif args.command == "stats":
        show_stats()
    else:
        parser.print_help()
        sys.exit(1)


if __name__ == "__main__":
    main()
