#!/usr/bin/env python3
"""
Test script for real NCBI E-utilities queries.

This script demonstrates the NCBI client capabilities by making
real API calls to NCBI databases.

Run with:
    python examples/test_real_ncbi.py

Features tested:
- Searching for genes (e.g., "DREB1" in maize)
- Getting gene details (description, GO terms, orthologs)
- Finding orthologs across species
- Taxonomy information
- Protein sequence searches

Note: NCBI has rate limits. Without an API key, limit is 3 requests/second.
Set NCBI_API_KEY environment variable for 10 requests/second.
"""

import logging
import os
import sys
from datetime import datetime

# Add src/adapters to path for direct import
script_dir = os.path.dirname(os.path.abspath(__file__))
src_adapters_dir = os.path.join(script_dir, "..", "src", "adapters")
sys.path.insert(0, src_adapters_dir)

from ncbi_client import (
    NCBIClient,
    NCBIConfig,
    NCBIConnectionError,
    NCBIError,
    NCBIQueryError,
    get_ncbi_client,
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
    print(f"{prefix}Gene ID: {gene.gene_id}")
    if gene.symbol:
        print(f"{prefix}Symbol: {gene.symbol}")
    if gene.name:
        print(f"{prefix}Name: {gene.name}")
    if gene.description:
        desc = gene.description[:100] + "..." if len(gene.description) > 100 else gene.description
        print(f"{prefix}Description: {desc}")
    if gene.organism:
        print(f"{prefix}Organism: {gene.organism}")
    if gene.taxon_id:
        print(f"{prefix}Taxon ID: {gene.taxon_id}")
    if gene.chromosome:
        print(f"{prefix}Chromosome: {gene.chromosome}")
    if gene.map_location:
        print(f"{prefix}Map Location: {gene.map_location}")
    if gene.gene_type:
        print(f"{prefix}Gene Type: {gene.gene_type}")
    if gene.aliases:
        print(f"{prefix}Aliases: {', '.join(gene.aliases[:5])}")
    if gene.summary:
        summary = gene.summary[:200] + "..." if len(gene.summary) > 200 else gene.summary
        print(f"{prefix}Summary: {summary}")


def test_database_info(client: NCBIClient):
    """Test getting database information."""
    print_separator("Test: Database Information")

    # List some databases
    print("Listing available databases...")
    databases = client.list_databases()
    print(f"Found {len(databases)} databases")
    print(f"Sample databases: {', '.join(databases[:15])}")

    # Get info about the gene database
    print("\nGetting gene database info...")
    gene_info = client.get_database_info("gene")
    print(f"  Database: {gene_info['db_name']}")
    print(
        f"  Total records: {gene_info['count']:,}" if gene_info["count"] else "  Total records: N/A"
    )
    print(f"  Last updated: {gene_info['last_update']}")
    print(f"  Available fields: {len(gene_info['fields'])}")
    if gene_info["fields"]:
        print("  Sample fields:")
        for field in gene_info["fields"][:5]:
            print(f"    - {field['name']}: {field['description']}")


def test_gene_search(client: NCBIClient):
    """Test searching for genes."""
    print_separator("Test: Gene Search")

    # Search for DREB1 in maize
    print("Searching for 'DREB1' in Zea mays (maize)...")
    results = client.search_genes("DREB1", organism="Zea mays", limit=10)

    print(f"Found {len(results)} genes:")
    for r in results:
        desc = (
            r.description[:60] + "..."
            if r.description and len(r.description) > 60
            else r.description
        )
        print(f"  {r.gene_id}: {r.symbol or 'N/A'} - {r.name or 'N/A'}")
        if desc:
            print(f"    Description: {desc}")

    # Search for drought tolerance genes
    print("\nSearching for 'drought tolerance' genes...")
    results = client.search_genes("drought tolerance", limit=5)

    print(f"Found {len(results)} genes:")
    for r in results:
        print(f"  {r.gene_id}: {r.symbol or 'N/A'} ({r.organism})")

    # Search for flowering time genes in Arabidopsis
    print("\nSearching for 'flowering time' in Arabidopsis thaliana...")
    results = client.search_genes("flowering time", organism="Arabidopsis thaliana", limit=5)

    print(f"Found {len(results)} genes:")
    for r in results:
        print(f"  {r.gene_id}: {r.symbol or 'N/A'} - {r.name or 'N/A'}")

    return results


def test_gene_details(client: NCBIClient, gene_id: str = None):
    """Test getting detailed gene information."""
    print_separator("Test: Gene Details with GO Terms and Orthologs")

    # If no gene ID provided, search for one
    if gene_id is None:
        print("Finding a gene to examine in detail...")
        results = client.search_genes("DREB1", organism="Zea mays", limit=1)
        if not results:
            print("No genes found for test")
            return None
        gene_id = results[0].gene_id

    print(f"Getting detailed info for gene: {gene_id}")
    print()

    gene = client.get_gene_info(gene_id, include_go=True, include_orthologs=True)

    if gene is None:
        print(f"Gene {gene_id} not found")
        return None

    print("Gene Details:")
    print_gene_info(gene)

    # Print GO terms
    print()
    if gene.go_terms:
        print(f"GO Term Annotations ({len(gene.go_terms)}):")

        # Group by category
        by_category = {}
        for go in gene.go_terms:
            cat = go.category or "Unknown"
            if cat not in by_category:
                by_category[cat] = []
            by_category[cat].append(go)

        for category, terms in by_category.items():
            print(f"  {category}:")
            for term in terms[:3]:
                print(f"    {term.go_id}: {term.term}")
            if len(terms) > 3:
                print(f"    ... and {len(terms) - 3} more")
    else:
        print("No GO term annotations found")

    # Print orthologs
    print()
    if gene.orthologs:
        print(f"Orthologs ({len(gene.orthologs)}):")
        for orth in gene.orthologs[:10]:
            print(f"  {orth.gene_id}: {orth.symbol} ({orth.organism})")
        if len(gene.orthologs) > 10:
            print(f"  ... and {len(gene.orthologs) - 10} more")
    else:
        print("No orthologs found")

    return gene


def test_ortholog_search(client: NCBIClient, gene: object = None):
    """Test finding orthologs across species."""
    print_separator("Test: Ortholog Analysis Across Species")

    if gene is None or not gene.orthologs:
        # Use a well-known gene with orthologs (TP53 - human tumor protein p53)
        print("Testing ortholog retrieval with TP53 (7157)...")
        gene = client.get_gene_info("7157", include_go=False, include_orthologs=True)
        if gene:
            print(f"Found gene: {gene.symbol or gene.gene_id} ({gene.organism})")

    if gene is None or not gene.orthologs:
        print("Could not find a gene with orthologs for testing")
        print("Note: Many plant genes may not have orthologs annotated in NCBI")
        return

    print(f"\nOrtholog analysis for {gene.symbol or gene.gene_id} ({gene.organism}):")

    # Group orthologs by organism
    by_organism = {}
    for orth in gene.orthologs:
        org = orth.organism or "Unknown"
        if org not in by_organism:
            by_organism[org] = []
        by_organism[org].append(orth)

    print(f"\nFound orthologs in {len(by_organism)} organisms:")
    for organism, orthologs in sorted(by_organism.items()):
        print(f"  {organism}: {len(orthologs)} ortholog(s)")
        for orth in orthologs[:2]:
            taxon = f", taxon: {orth.taxon_id}" if orth.taxon_id else ""
            print(f"    - {orth.gene_id}: {orth.symbol}{taxon}")

    # Get details for one ortholog
    if gene.orthologs:
        print("\nGetting details for first ortholog...")
        orth_gene = client.get_gene_info(
            gene.orthologs[0].gene_id, include_go=True, include_orthologs=False
        )
        if orth_gene:
            print(f"  Symbol: {orth_gene.symbol}")
            print(f"  Organism: {orth_gene.organism}")
            print(f"  Name: {orth_gene.name}")
            if orth_gene.summary:
                summary = (
                    orth_gene.summary[:150] + "..."
                    if len(orth_gene.summary) > 150
                    else orth_gene.summary
                )
                print(f"  Summary: {summary}")
            print(f"  GO terms: {len(orth_gene.go_terms)}")


def test_taxonomy_search(client: NCBIClient):
    """Test taxonomy database searches."""
    print_separator("Test: Taxonomy Search")

    organisms = [
        "Zea mays",
        "Glycine max",
        "Arabidopsis thaliana",
        "Oryza sativa",
        "Triticum aestivum",
    ]

    for org_name in organisms:
        print(f"\nSearching for '{org_name}'...")
        results = client.search_taxonomy(org_name, limit=3)

        if results:
            for t in results:
                common = f" ({t.common_name})" if t.common_name else ""
                print(f"  {t.taxon_id}: {t.scientific_name}{common}")
                if t.rank:
                    print(f"    Rank: {t.rank}")
        else:
            print(f"  No results found")


def test_taxonomy_details(client: NCBIClient):
    """Test getting detailed taxonomy information."""
    print_separator("Test: Taxonomy Details")

    # Get details for Zea mays (maize)
    print("Getting taxonomy details for Zea mays...")
    results = client.search_taxonomy("Zea mays", limit=1)

    if not results:
        print("Could not find Zea mays in taxonomy database")
        return

    tax = client.get_taxonomy_info(results[0].taxon_id)

    if tax:
        print(f"\nTaxonomy ID: {tax.taxon_id}")
        print(f"Scientific Name: {tax.scientific_name}")
        print(f"Common Name: {tax.common_name}")
        print(f"Rank: {tax.rank}")
        print(f"Division: {tax.division}")
        print(f"Genetic Code: {tax.genetic_code}")
        print(f"Mitochondrial Genetic Code: {tax.mito_genetic_code}")
        print(f"Parent Taxon ID: {tax.parent_taxon_id}")

        if tax.lineage:
            print(f"\nLineage ({len(tax.lineage)} levels):")
            # Show last 10 levels of lineage
            for level in tax.lineage[-10:]:
                print(f"  > {level}")


def test_protein_search(client: NCBIClient):
    """Test protein sequence searches."""
    print_separator("Test: Protein Search")

    # Search for DREB proteins
    print("Searching for 'DREB' proteins in Zea mays...")
    results = client.search_proteins("DREB", organism="Zea mays", limit=5)

    print(f"Found {len(results)} proteins:")
    for p in results:
        title = p.title[:60] + "..." if p.title and len(p.title) > 60 else p.title
        print(f"  {p.accession}: {title}")
        print(f"    Organism: {p.organism}, Length: {p.length}")

    # Get a protein sequence
    if results:
        print(f"\nGetting sequence for {results[0].accession}...")
        sequence = client.get_protein_sequence(results[0].accession)
        if sequence:
            lines = sequence.strip().split("\n")
            print(f"  Header: {lines[0]}")
            seq_preview = "".join(lines[1:])[:60]
            print(f"  Sequence: {seq_preview}...")
        else:
            print("  Could not retrieve sequence")


def test_caching(client: NCBIClient):
    """Test that caching works properly."""
    print_separator("Test: Response Caching")

    import time

    # Make a query
    query = "DREB1"
    print(f"Making initial query for '{query}'...")
    start = time.time()
    results1 = client.search_genes(query, organism="Zea mays", limit=5)
    time1 = time.time() - start
    print(f"  First query: {len(results1)} results in {time1:.3f}s")

    # Make the same query again (should be cached)
    print(f"Making same query again (should be cached)...")
    start = time.time()
    results2 = client.search_genes(query, organism="Zea mays", limit=5)
    time2 = time.time() - start
    print(f"  Cached query: {len(results2)} results in {time2:.3f}s")

    if time2 < time1:
        speedup = time1 / time2 if time2 > 0 else float("inf")
        print(f"  Cache speedup: {speedup:.1f}x faster")

    # Clear cache and query again
    print("Clearing cache and querying again...")
    client.clear_cache()
    start = time.time()
    results3 = client.search_genes(query, organism="Zea mays", limit=5)
    time3 = time.time() - start
    print(f"  After cache clear: {len(results3)} results in {time3:.3f}s")


def test_rate_limiting(client: NCBIClient):
    """Test that rate limiting is working."""
    print_separator("Test: Rate Limiting")

    import time

    queries = ["DREB1", "DREB2", "CBF1", "CBF2", "CBF3"]
    print(f"Making {len(queries)} rapid queries to test rate limiting...")

    # Clear cache first
    client.clear_cache()

    start = time.time()
    for q in queries:
        results = client.search_genes(q, limit=1)
        print(f"  Query '{q}': {len(results)} results")
    total_time = time.time() - start

    rate_limit = client.config.rate_limit
    expected_min_time = (len(queries) - 1) / rate_limit

    print(f"\nTotal time: {total_time:.2f}s")
    print(f"Rate limit: {rate_limit} req/sec")
    print(f"Expected minimum time: {expected_min_time:.2f}s")

    if total_time >= expected_min_time * 0.9:  # Allow 10% tolerance
        print("Rate limiting is working correctly!")
    else:
        print("Warning: Queries completed faster than expected")


def main():
    """Run all tests."""
    setup_logging()

    print("\n" + "=" * 70)
    print("  NCBI E-utilities Client Test Suite")
    print("  Testing real API calls to NCBI databases")
    print("  Date:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    print("=" * 70)

    # Check for API key
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        print(f"\nUsing NCBI API key (rate limit: 10 req/sec)")
    else:
        print(f"\nNo NCBI_API_KEY set (rate limit: 3 req/sec)")
        print("Set NCBI_API_KEY environment variable for faster queries")

    try:
        with get_ncbi_client() as client:
            # Run all tests
            test_database_info(client)
            test_gene_search(client)
            gene = test_gene_details(client)
            test_ortholog_search(client, gene)
            test_taxonomy_search(client)
            test_taxonomy_details(client)
            test_protein_search(client)
            test_caching(client)
            test_rate_limiting(client)

    except NCBIConnectionError as e:
        print(f"\nConnection error: {e}")
        print("Please check your internet connection")
        sys.exit(1)

    except NCBIQueryError as e:
        print(f"\nQuery error: {e}")
        sys.exit(1)

    except Exception as e:
        print(f"\nUnexpected error: {type(e).__name__}: {e}")
        import traceback

        traceback.print_exc()
        sys.exit(1)

    print_separator("All Tests Complete")
    print("\nThe NCBI E-utilities client is working correctly!")
    print("\nUsage example:")
    print("""
    from ncbi_client import get_ncbi_client

    with get_ncbi_client() as client:
        # Search for genes
        results = client.search_genes("DREB1", organism="Zea mays")

        # Get gene details with GO terms and orthologs
        gene = client.get_gene_info(results[0].gene_id)

        # Get taxonomy information
        tax = client.get_taxonomy_by_name("Zea mays")

        # Search for proteins
        proteins = client.search_proteins("DREB", organism="Zea mays")
    """)


def demo_dreb1_maize():
    """
    Focused demo: DREB1 genes in maize with orthologs.

    This demonstrates the primary use case requested:
    - Searching for a gene (DREB1 in maize)
    - Getting gene details
    - Finding orthologs
    """
    print("\n" + "=" * 70)
    print("  Demo: DREB1 Genes in Maize")
    print("=" * 70)

    with get_ncbi_client() as client:
        # Step 1: Search for DREB1 genes in maize
        print("\n1. Searching for 'DREB1' genes in Zea mays (maize)...")
        results = client.search_genes("DREB1", organism="Zea mays", limit=10)

        print(f"\nFound {len(results)} genes:")
        for i, r in enumerate(results, 1):
            print(f"  {i}. {r.gene_id}: {r.symbol or 'N/A'} - {r.name or 'N/A'}")

        if not results:
            print("No genes found. Try a different search term.")
            return

        # Step 2: Get details for the first gene
        gene_id = results[0].gene_id
        print(f"\n2. Getting detailed information for gene {gene_id}...")

        gene = client.get_gene_info(gene_id, include_go=True, include_orthologs=True)

        if gene:
            print(f"\n  Symbol: {gene.symbol}")
            print(f"  Name: {gene.name}")
            print(f"  Organism: {gene.organism}")
            print(f"  Chromosome: {gene.chromosome}")
            print(f"  Gene Type: {gene.gene_type}")

            if gene.summary:
                summary = gene.summary[:250] + "..." if len(gene.summary) > 250 else gene.summary
                print(f"  Summary: {summary}")

            if gene.aliases:
                print(f"  Aliases: {', '.join(gene.aliases[:5])}")

            # Step 3: Show GO term annotations
            print(f"\n3. GO Term Annotations ({len(gene.go_terms)} terms):")
            if gene.go_terms:
                # Group by category
                by_cat = {}
                for go in gene.go_terms:
                    cat = go.category or "Unknown"
                    if cat not in by_cat:
                        by_cat[cat] = []
                    by_cat[cat].append(go)

                for cat, terms in sorted(by_cat.items()):
                    print(f"\n  {cat}:")
                    for t in terms[:3]:
                        print(f"    - {t.go_id}: {t.term}")
                    if len(terms) > 3:
                        print(f"    ... and {len(terms) - 3} more")
            else:
                print("  No GO annotations found")

            # Step 4: Show orthologs
            print(f"\n4. Orthologs ({len(gene.orthologs)} found):")
            if gene.orthologs:
                # Group by organism
                by_org = {}
                for orth in gene.orthologs:
                    org = orth.organism or "Unknown"
                    if org not in by_org:
                        by_org[org] = []
                    by_org[org].append(orth)

                print(f"\n  Found orthologs in {len(by_org)} species:")
                for org, orths in sorted(by_org.items())[:10]:
                    print(f"\n  {org}:")
                    for o in orths[:2]:
                        print(f"    - {o.gene_id}: {o.symbol}")
                    if len(orths) > 2:
                        print(f"    ... and {len(orths) - 2} more")
            else:
                print("  No orthologs found")

        print("\n" + "=" * 70)
        print("  Demo Complete!")
        print("=" * 70)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--demo":
        demo_dreb1_maize()
    else:
        main()
