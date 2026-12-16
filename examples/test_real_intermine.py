#!/usr/bin/env python3
"""
Test script for real InterMine queries against MaizeGDB and SoyBase.

This script demonstrates the InterMine client capabilities by making
real API calls to agricultural databases.

Run with:
    python examples/test_real_intermine.py

Note: MaizeGDB (MaizeMine) has Cloudflare protection and may not be
accessible programmatically. This script primarily tests SoyBase.
"""

import json
import logging
import os
import sys
from datetime import datetime

# Add src/adapters to path for direct import of intermine_client
# (avoiding relative import issues with other adapters)
script_dir = os.path.dirname(os.path.abspath(__file__))
src_adapters_dir = os.path.join(script_dir, "..", "src", "adapters")
sys.path.insert(0, src_adapters_dir)

from intermine_client import (
    InterMineClient,
    InterMineConnectionError,
    InterMineDatabase,
    InterMineQueryError,
    get_maizegdb_client,
    get_soybase_client,
)


def setup_logging():
    """Configure logging for the test script."""
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s", datefmt="%H:%M:%S"
    )


def print_separator(title: str = ""):
    """Print a visual separator."""
    print("\n" + "=" * 70)
    if title:
        print(f"  {title}")
        print("=" * 70)


def print_gene_info(gene, indent: int = 2):
    """Pretty print gene information."""
    prefix = " " * indent
    print(f"{prefix}ID: {gene.primary_id}")
    if gene.symbol:
        print(f"{prefix}Symbol: {gene.symbol}")
    if gene.name:
        print(f"{prefix}Name: {gene.name}")
    if gene.description:
        desc = gene.description[:100] + "..." if len(gene.description) > 100 else gene.description
        print(f"{prefix}Description: {desc}")
    if gene.organism:
        print(f"{prefix}Organism: {gene.organism}")
    if gene.chromosome:
        location = f"{gene.chromosome}"
        if gene.start and gene.end:
            location += f":{gene.start}-{gene.end}"
        if gene.strand:
            location += f" ({gene.strand})"
        print(f"{prefix}Location: {location}")


def test_soybase_connection(client: InterMineClient) -> bool:
    """Test basic connection to SoyBase."""
    print_separator("Testing SoyBase (GlycineMine) Connection")

    try:
        # List organisms to verify connection
        organisms = client.list_organisms()
        print(f"Successfully connected to SoyBase!")
        print(f"Found {len(organisms)} organisms in database:")
        for org in organisms[:10]:
            print(f"  - {org['short_name']}: {org['name']}")
        if len(organisms) > 10:
            print(f"  ... and {len(organisms) - 10} more")
        return True

    except InterMineConnectionError as e:
        print(f"Connection failed: {e}")
        return False


def test_gene_query_by_id(client: InterMineClient):
    """Test querying a specific gene by ID."""
    print_separator("Test: Query Gene by ID")

    # First, let's find a gene ID to query
    print("Finding a gene to query...")
    results = client.search_genes("photosynthesis", organism="G. max", limit=1)

    if not results:
        print("No genes found for test query")
        return

    gene_id = results[0].primary_id
    print(f"Testing with gene: {gene_id}")
    print()

    # Query the gene with full details
    gene = client.get_gene_by_id(gene_id, include_annotations=True)

    if gene:
        print("Gene details:")
        print_gene_info(gene)
        print()

        if gene.go_annotations:
            print(f"GO Annotations ({len(gene.go_annotations)}):")
            for go in gene.go_annotations[:5]:
                print(f"    {go.go_id}: {go.term_name}")
                if go.namespace:
                    print(f"      Namespace: {go.namespace}")
            if len(gene.go_annotations) > 5:
                print(f"    ... and {len(gene.go_annotations) - 5} more")
        else:
            print("  No GO annotations found")

        print()
        if gene.pathways:
            print(f"Pathways ({len(gene.pathways)}):")
            for pathway in gene.pathways[:5]:
                print(f"    {pathway.pathway_id}: {pathway.pathway_name}")
            if len(gene.pathways) > 5:
                print(f"    ... and {len(gene.pathways) - 5} more")
        else:
            print("  No pathway annotations found")
    else:
        print(f"Gene not found: {gene_id}")


def test_gene_search(client: InterMineClient):
    """Test searching for genes by keyword."""
    print_separator("Test: Search Genes by Keyword")

    search_terms = [
        ("flowering time", "G. max"),
        ("drought tolerance", "G. max"),
        ("disease resistance", None),
    ]

    for query, organism in search_terms:
        org_str = f" (organism: {organism})" if organism else ""
        print(f"\nSearching for '{query}'{org_str}...")

        results = client.search_genes(query, organism=organism, limit=5)

        print(f"Found {len(results)} results:")
        for r in results:
            desc = (
                r.description[:60] + "..."
                if r.description and len(r.description) > 60
                else r.description
            )
            print(f"  - {r.primary_id}")
            if desc:
                print(f"    {desc}")


def test_gene_search_by_symbol(client: InterMineClient):
    """Test searching for genes by symbol pattern."""
    print_separator("Test: Search Genes by Symbol Pattern")

    # Search for FT (flowering time) genes
    print("Searching for genes with symbol containing 'FT'...")
    genes = client.search_genes_by_symbol("FT", organism="G. max", limit=10)

    if genes:
        print(f"Found {len(genes)} genes:")
        for gene in genes[:5]:
            print_gene_info(gene, indent=4)
            print()
    else:
        print("No genes found with symbol pattern 'FT'")

    # Try another pattern
    print("\nSearching for genes with name containing 'Glyma'...")
    genes = client.search_genes_by_name("Glyma", organism="G. max", limit=5)

    if genes:
        print(f"Found {len(genes)} genes:")
        for gene in genes[:3]:
            print_gene_info(gene, indent=4)
            print()


def test_go_annotation_query(client: InterMineClient):
    """Test querying genes by GO term."""
    print_separator("Test: Query Genes by GO Term")

    # GO:0009911 - positive regulation of flower development
    go_term = "GO:0009911"
    print(f"Finding genes annotated with {go_term} (positive regulation of flower development)...")

    genes = client.get_genes_by_go_term(go_term, organism="G. max", limit=10)

    if genes:
        print(f"Found {len(genes)} genes:")
        for gene in genes[:5]:
            print_gene_info(gene, indent=4)
            print()
    else:
        print(f"No genes found with GO term {go_term}")

    # Try a broader term
    print("\nTrying GO:0006412 (translation)...")
    genes = client.get_genes_by_go_term("GO:0006412", organism="G. max", limit=5)
    if genes:
        print(f"Found {len(genes)} genes:")
        for gene in genes[:3]:
            print(
                f"    {gene.primary_id}: {gene.description[:50] if gene.description else 'No desc'}..."
            )


def test_pathway_query(client: InterMineClient):
    """Test querying genes by pathway."""
    print_separator("Test: Query Genes by Pathway")

    # Use a known pathway ID from SoyBase (Jasmonic acid biosynthesis)
    pathway_id = "R-1119332.1"
    pathway_name = "Jasmonic acid biosynthesis"

    print(f"Finding genes in pathway: {pathway_id} ({pathway_name})...")

    genes = client.get_genes_by_pathway(pathway_id, organism="G. max", limit=10)

    if genes:
        print(f"Found {len(genes)} genes in pathway:")
        for gene in genes[:5]:
            print(f"    {gene.primary_id}: {gene.symbol or gene.name or 'unnamed'}")

        # Now test getting annotations for one of these genes
        if genes:
            print(f"\nGetting full annotations for first gene...")
            gene_with_annot = client.get_gene_by_id(genes[0].primary_id, include_annotations=True)
            if gene_with_annot and gene_with_annot.pathways:
                print(f"  Pathways for {gene_with_annot.primary_id}:")
                for p in gene_with_annot.pathways[:3]:
                    print(f"    - {p.pathway_id}: {p.pathway_name}")
    else:
        print("No genes found in pathway")


def test_get_annotations(client: InterMineClient):
    """Test getting all annotations for a gene."""
    print_separator("Test: Get All Gene Annotations")

    # Use a gene known to have GO annotations
    # (Found from testing: glyma.58-161.gnm1.ann1.SoyL04_01G000200)
    gene_id = "glyma.58-161.gnm1.ann1.SoyL04_01G000200"
    print(f"Getting annotations for a known annotated gene: {gene_id}\n")

    annotations = client.get_gene_annotations(gene_id)

    print(f"Gene ID: {annotations['gene_id']}")

    go_annotations = annotations["go_annotations"]
    print(f"\nGO Annotations ({len(go_annotations)}):")
    if go_annotations:
        # Group by namespace
        by_namespace = {}
        for go in go_annotations:
            ns = go.get("namespace", "unknown")
            if ns not in by_namespace:
                by_namespace[ns] = []
            by_namespace[ns].append(go)

        for ns, terms in by_namespace.items():
            print(f"  {ns}:")
            for term in terms[:3]:
                print(f"    - {term['go_id']}: {term['term_name']}")
            if len(terms) > 3:
                print(f"    ... and {len(terms) - 3} more")

    pathways = annotations["pathways"]
    print(f"\nPathways ({len(pathways)}):")
    if pathways:
        for p in pathways[:5]:
            print(f"  - {p['pathway_id']}: {p['pathway_name']}")


def test_multiple_gene_query(client: InterMineClient):
    """Test querying multiple genes at once."""
    print_separator("Test: Query Multiple Genes")

    # Get a few gene IDs first
    print("Finding genes to query...")
    results = client.search_genes("stress response", organism="G. max", limit=5)

    if len(results) < 2:
        print("Not enough genes found for multi-gene test")
        return

    gene_ids = [r.primary_id for r in results[:3]]
    print(f"Querying {len(gene_ids)} genes: {gene_ids}")
    print()

    genes = client.get_genes_by_ids(gene_ids)

    print(f"Retrieved {len(genes)} genes:")
    for gene in genes:
        print_gene_info(gene, indent=4)
        print()


def test_caching(client: InterMineClient):
    """Test that caching works properly."""
    print_separator("Test: Response Caching")

    import time

    # Make a query
    query = "flowering"
    print(f"Making initial query for '{query}'...")
    start = time.time()
    results1 = client.search_genes(query, limit=5)
    time1 = time.time() - start
    print(f"  First query: {len(results1)} results in {time1:.3f}s")

    # Make the same query again (should be cached)
    print(f"Making same query again (should be cached)...")
    start = time.time()
    results2 = client.search_genes(query, limit=5)
    time2 = time.time() - start
    print(f"  Cached query: {len(results2)} results in {time2:.3f}s")

    if time2 < time1:
        print(f"  Cache speedup: {time1/time2:.1f}x faster")

    # Clear cache and query again
    print("Clearing cache and querying again...")
    client.clear_cache()
    start = time.time()
    results3 = client.search_genes(query, limit=5)
    time3 = time.time() - start
    print(f"  After cache clear: {len(results3)} results in {time3:.3f}s")


def test_maizegdb_connection():
    """Test connection to MaizeGDB (likely to fail due to Cloudflare)."""
    print_separator("Testing MaizeGDB (MaizeMine) Connection")

    print("Note: MaizeGDB has Cloudflare protection and may not be accessible.\n")

    try:
        with get_maizegdb_client() as client:
            organisms = client.list_organisms()
            print(f"Successfully connected to MaizeGDB!")
            print(f"Found {len(organisms)} organisms")
            return True

    except InterMineConnectionError as e:
        print(f"Connection failed (expected): {e}")
        return False

    except Exception as e:
        print(f"Unexpected error: {type(e).__name__}: {e}")
        return False


def main():
    """Run all tests."""
    setup_logging()

    print("\n" + "=" * 70)
    print("  InterMine Client Test Suite")
    print("  Testing real API calls to agricultural databases")
    print("  Date:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    print("=" * 70)

    # Test SoyBase (GlycineMine) - should work
    print("\n" + "-" * 70)
    print("  Testing SoyBase (GlycineMine)")
    print("-" * 70)

    try:
        with get_soybase_client() as client:
            # Test connection
            if not test_soybase_connection(client):
                print("\nSoyBase tests skipped due to connection failure")
                return

            # Run all tests
            test_gene_query_by_id(client)
            test_gene_search(client)
            test_gene_search_by_symbol(client)
            test_go_annotation_query(client)
            test_pathway_query(client)
            test_get_annotations(client)
            test_multiple_gene_query(client)
            test_caching(client)

    except Exception as e:
        print(f"\nError during SoyBase tests: {type(e).__name__}: {e}")
        import traceback

        traceback.print_exc()

    # Test MaizeGDB (likely to fail)
    print("\n" + "-" * 70)
    print("  Testing MaizeGDB (MaizeMine)")
    print("-" * 70)
    test_maizegdb_connection()

    print_separator("All Tests Complete")
    print("\nNote: Some features may not be available in all databases.")
    print("The InterMine client adapts to the available data model.")


def demo_usage():
    """Show example usage of the InterMine client."""
    print("\n" + "=" * 70)
    print("  InterMine Client - Example Usage")
    print("=" * 70)

    print("""
Example code for using the InterMine client:

    from adapters.intermine_client import (
        InterMineClient,
        InterMineDatabase,
        get_soybase_client,
    )

    # Create a client for SoyBase
    with get_soybase_client() as client:

        # Search for genes by keyword
        results = client.search_genes("flowering time", limit=10)
        for r in results:
            print(f"{r.primary_id}: {r.description}")

        # Get detailed gene information
        gene = client.get_gene_by_id(
            "glyma.Wm82.gnm4.ann1.Glyma.01G000100",
            include_annotations=True
        )
        print(f"Gene: {gene.symbol}")
        print(f"GO terms: {len(gene.go_annotations)}")

        # Find genes by GO term
        genes = client.get_genes_by_go_term("GO:0009911", limit=20)

        # Find genes in a pathway
        genes = client.get_genes_by_pathway("R-1119332.1", limit=20)

        # Search by symbol pattern
        genes = client.search_genes_by_symbol("FT", organism="G. max")
""")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--demo":
        demo_usage()
    else:
        main()
