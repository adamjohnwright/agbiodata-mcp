#!/usr/bin/env python3
"""
AgBioData MPC Demo

This script demonstrates the MPC system with sample data from
simulated AgBioData member databases.

Run with: python -m examples.demo
"""

import sys
import os

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.mpc_node import MPCHub
from src.core.entities import EntityType
from src.api.query_engine import QueryEngine, QueryBuilder, QueryOptions, OutputFormat
from examples.sample_data import create_all_sample_data, SHARED_GENES


def print_header(title: str):
    """Print a formatted section header."""
    print("\n" + "=" * 60)
    print(f"  {title}")
    print("=" * 60 + "\n")


def print_subheader(title: str):
    """Print a formatted subsection header."""
    print(f"\n--- {title} ---\n")


def demo_basic_setup():
    """Demonstrate basic MPC setup and data ingestion."""
    print_header("AgBioData MPC Demo")

    print("Creating MPC Hub with 3 computing nodes...")
    hub = MPCHub()

    print("\nLoading sample data from simulated databases:")
    all_data = create_all_sample_data()

    for db_name, entities in all_data.items():
        count = hub.ingest_database(db_name, entities)
        print(f"  - {db_name}: {count} entities ingested")

    print("\nMPC System Statistics:")
    stats = hub.get_statistics()
    print(f"  Total databases: {stats['num_databases']}")
    print(f"  Total entities: {stats['total_entities']}")

    return hub


def demo_existence_queries(engine: QueryEngine):
    """Demonstrate existence queries."""
    print_header("Existence Queries")

    print("Checking if specific genes exist in databases:\n")

    # Check a maize gene in MaizeGDB
    gene_id = "Zm00001eb000010"
    exists = engine.entity_exists(gene_id, "MaizeGDB")
    print(f"  {gene_id} in MaizeGDB: {exists}")

    # Check a soybean gene in SoyBase
    gene_id = "Glyma.01G000100"
    exists = engine.entity_exists(gene_id, "SoyBase")
    print(f"  {gene_id} in SoyBase: {exists}")

    # Check a gene that doesn't exist
    gene_id = "FAKE_GENE_123"
    exists = engine.entity_exists(gene_id, "MaizeGDB")
    print(f"  {gene_id} in MaizeGDB: {exists}")

    # Check cross-database (gene from one DB in another)
    gene_id = "Zm00001eb000010"
    exists = engine.entity_exists(gene_id, "SoyBase")
    print(f"  {gene_id} (maize gene) in SoyBase: {exists}")


def demo_count_queries(engine: QueryEngine):
    """Demonstrate counting queries."""
    print_header("Count Queries")

    print("Counting databases containing specific genes:\n")

    # Count databases with DREB1 (drought response gene)
    # This gene family should appear in multiple databases
    for gene_family, locations in SHARED_GENES.items():
        # Use first identifier from each family
        gene_id = locations[0][1]
        count = engine.count_entity_databases(gene_id)
        print(f"  {gene_family} ({gene_id}): found in {count} database(s)")

    # Try a gene unique to one database
    gene_id = "ENSBTAG00000000001"  # Cattle gene
    count = engine.count_entity_databases(gene_id)
    print(f"  DGAT1 ({gene_id}): found in {count} database(s)")


def demo_intersection_queries(engine: QueryEngine):
    """Demonstrate set intersection queries."""
    print_header("Intersection Queries")

    print_subheader("Intersection Sizes (Cardinality)")

    # Get intersection sizes between pairs of databases
    databases = engine.get_databases()
    for i, db1 in enumerate(databases):
        for db2 in databases[i+1:]:
            size = engine.get_intersection_size(db1, db2)
            if size > 0:
                print(f"  {db1} ∩ {db2}: {size} shared entities")

    print_subheader("Finding Shared Entities")

    # Find actual shared entities between MaizeGDB and Gramene
    shared = engine.find_intersection("MaizeGDB", "Gramene", limit=10)
    print(f"Shared entities between MaizeGDB and Gramene:")
    for entity in shared:
        print(f"  - {entity['identifier']} ({entity['entity_type']})")

    # Find shared entities between SoyBase and Gramene
    shared = engine.find_intersection("SoyBase", "Gramene", limit=10)
    print(f"\nShared entities between SoyBase and Gramene:")
    for entity in shared:
        print(f"  - {entity['identifier']} ({entity['entity_type']})")


def demo_query_builder(engine: QueryEngine):
    """Demonstrate the fluent query builder interface."""
    print_header("Query Builder Interface")

    print("Using the fluent query builder:\n")

    # Example 1: Find shared genes between two databases
    print("Query 1: Find genes shared between MaizeGDB and Gramene")
    response = (QueryBuilder()
        .find_shared_entities()
        .between("MaizeGDB", "Gramene")
        .of_type(EntityType.GENE)
        .limit(5)
        .execute(engine))

    print(f"  Result: {len(response.result) if response.result else 0} genes found")
    print(f"  Execution time: {response.execution_time_ms:.2f}ms")

    # Example 2: Check if entity exists with formatted output
    print("\nQuery 2: Check if ZmBx1 gene exists in MaizeGDB")
    response = (QueryBuilder()
        .find_entity("Zm00001eb000010")
        .exists_in("MaizeGDB")
        .with_options(QueryOptions(output_format=OutputFormat.SUMMARY))
        .execute(engine))

    print(f"  {response.formatted_output}")

    # Example 3: Count with differential privacy
    print("\nQuery 3: Count databases with DREB1 (with differential privacy)")
    response = (QueryBuilder()
        .find_entity("Zm00001eb001000")
        .count_databases()
        .with_differential_privacy(epsilon=1.0)
        .execute(engine))

    print(f"  Noisy count: {response.result}")
    if response.metadata.get("dp_applied"):
        print(f"  (Differential privacy applied with ε={response.metadata.get('dp_epsilon')})")


def demo_privacy_features(engine: QueryEngine):
    """Demonstrate privacy-preserving features."""
    print_header("Privacy Features")

    print_subheader("Secret Sharing Demonstration")
    print("In this MPC system, all data is secret-shared across 3 nodes.")
    print("No single node can see the actual data values.\n")

    print("When a database contributes data:")
    print("  1. Each entity is hashed to a 128-bit value")
    print("  2. The hash is split into 3 additive shares")
    print("  3. Each share goes to a different computing node")
    print("  4. Original data never leaves the database")

    print_subheader("Differential Privacy")
    print("Count queries can have noise added for additional privacy:\n")

    # Same query with and without DP
    gene_id = "Zm00001eb001000"

    response_exact = (QueryBuilder()
        .find_entity(gene_id)
        .count_databases()
        .execute(engine))

    response_dp = (QueryBuilder()
        .find_entity(gene_id)
        .count_databases()
        .with_differential_privacy(epsilon=0.5)
        .execute(engine))

    print(f"  Exact count: {response_exact.result}")
    print(f"  DP count (ε=0.5): {response_dp.result}")
    print("\n  Note: DP adds Laplace noise to protect against membership inference")


def demo_api_preview(hub: MPCHub):
    """Show what the REST API looks like."""
    print_header("REST API Preview")

    print("The MPC system provides a REST API for programmatic access.\n")

    print("Available endpoints:")
    print("  GET  /databases          - List available databases")
    print("  GET  /statistics         - Get system statistics")
    print("  GET  /query/exists       - Check if entity exists")
    print("  GET  /query/count        - Count databases with entity")
    print("  GET  /query/intersection - Find shared entities")
    print("  GET  /query/cardinality  - Get intersection size")
    print("  POST /query              - Generic query endpoint")

    print("\nExample API calls:")
    print('  curl "http://localhost:8080/databases"')
    print('  curl "http://localhost:8080/query/exists?entity_id=Zm00001eb000010&database=MaizeGDB"')
    print('  curl "http://localhost:8080/query/cardinality?database1=MaizeGDB&database2=Gramene"')

    print("\nTo start the API server:")
    print("  python -m src.api.server")


def main():
    """Run the full demo."""
    # Setup
    hub = demo_basic_setup()
    engine = QueryEngine(hub)

    # Run demos
    demo_existence_queries(engine)
    demo_count_queries(engine)
    demo_intersection_queries(engine)
    demo_query_builder(engine)
    demo_privacy_features(engine)
    demo_api_preview(hub)

    print_header("Demo Complete")
    print("This demonstration showed:")
    print("  1. Setting up the MPC system with multiple databases")
    print("  2. Ingesting data while keeping it private")
    print("  3. Running privacy-preserving queries")
    print("  4. Using the query builder for complex queries")
    print("  5. Applying differential privacy to results")
    print("\nFor more information, see the documentation in docs/")


if __name__ == "__main__":
    main()
