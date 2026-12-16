#!/usr/bin/env python3
"""
Test script for real Ensembl Plants / Gramene API queries.

This script demonstrates the Ensembl Plants client capabilities by making
real API calls to retrieve plant genomic data.

Run with:
    python examples/test_real_ensembl.py

Features demonstrated:
- Querying a maize gene
- Getting GO annotations
- Finding orthologs in rice and soybean

Note: This script makes real HTTP requests to the Ensembl REST API.
The API has a rate limit of 15 requests/second which the client respects.
"""

import logging
import os
import sys
from datetime import datetime

# Add src/adapters to path for direct import
script_dir = os.path.dirname(os.path.abspath(__file__))
src_adapters_dir = os.path.join(script_dir, "..", "src", "adapters")
sys.path.insert(0, src_adapters_dir)

from ensembl_client import (
    PLANT_SPECIES,
    EnsemblConnectionError,
    EnsemblError,
    EnsemblNotFoundError,
    EnsemblPlantsClient,
    EnsemblServer,
    get_ensembl_plants_client,
    get_gramene_client,
    normalize_species_name,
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
    print(f"{prefix}ID: {gene.id}")
    if gene.display_name:
        print(f"{prefix}Display Name: {gene.display_name}")
    if gene.description:
        desc = gene.description[:100] + "..." if len(gene.description) > 100 else gene.description
        print(f"{prefix}Description: {desc}")
    if gene.species:
        print(f"{prefix}Species: {gene.species}")
    if gene.biotype:
        print(f"{prefix}Biotype: {gene.biotype}")
    if gene.location:
        print(f"{prefix}Location: {gene.location}")
    if gene.assembly_name:
        print(f"{prefix}Assembly: {gene.assembly_name}")


def test_connection(client: EnsemblPlantsClient) -> bool:
    """Test basic connection to Ensembl Plants API."""
    print_separator("Testing Ensembl Plants API Connection")

    try:
        # Ping the API
        if client.ping():
            print("API is available and responding!")
        else:
            print("API ping failed")
            return False

        # Get species list to verify full connection
        species = client.get_species_list()
        print(f"Successfully connected! Found {len(species)} plant species.")

        # Show some example species
        print("\nSample plant species available:")
        for sp in species[:10]:
            display = sp.get("display_name", sp.get("name", "Unknown"))
            name = sp.get("name", "")
            print(f"  - {display} ({name})")

        if len(species) > 10:
            print(f"  ... and {len(species) - 10} more")

        return True

    except EnsemblConnectionError as e:
        print(f"Connection failed: {e}")
        return False


def test_maize_gene_lookup(client: EnsemblPlantsClient):
    """Test looking up maize genes."""
    print_separator("Test: Maize Gene Lookup")

    # List of maize gene IDs to try
    # These are from the B73 RefGen_v5 annotation (Zm-B73-REFERENCE-NAM-5.0)
    maize_genes = [
        ("Zm00001eb000010", "First gene on chromosome 1"),
        ("Zm00001eb000020", "Second gene on chromosome 1"),
        ("Zm00001eb367200", "Known flowering time gene"),  # ZCN8/FT-like
    ]

    print("Looking up maize genes from Zea mays (Zm-B73-REFERENCE-NAM-5.0)...\n")

    for gene_id, note in maize_genes:
        print(f"Gene: {gene_id} ({note})")
        try:
            gene = client.lookup_gene(gene_id)
            print_gene_info(gene, indent=4)
            print()
        except EnsemblNotFoundError:
            print(f"    Not found in current Ensembl release")
            print()
        except EnsemblError as e:
            print(f"    Error: {e}")
            print()

    # Try looking up by symbol in maize
    print("\nTrying gene lookup by symbol...")

    # Try some common gene names
    symbols_to_try = ["tb1", "vgt1", "d8"]  # Well-known maize genes

    for symbol in symbols_to_try:
        print(f"\nSearching for '{symbol}' in Zea mays...")
        try:
            gene = client.lookup_symbol("zea_mays", symbol)
            print_gene_info(gene, indent=4)
        except EnsemblNotFoundError:
            print(f"    Symbol '{symbol}' not found")
        except EnsemblError as e:
            print(f"    Error: {e}")


def test_arabidopsis_gene(client: EnsemblPlantsClient):
    """Test with Arabidopsis genes (better annotated for testing)."""
    print_separator("Test: Arabidopsis Gene Lookup (Reference)")

    # Arabidopsis is well-annotated, good for testing
    arabidopsis_genes = [
        ("AT1G01010", "NAC domain transcription factor"),
        ("AT1G01020", "ARV1 family protein"),
        ("AT1G65480", "FT - Flowering Locus T"),  # Well-known flowering gene
    ]

    print("Looking up Arabidopsis thaliana genes (well-annotated reference)...\n")

    for gene_id, description in arabidopsis_genes:
        print(f"Gene: {gene_id} ({description})")
        try:
            gene = client.lookup_gene(gene_id)
            print_gene_info(gene, indent=4)
            print()
        except EnsemblNotFoundError:
            print(f"    Not found")
            print()
        except EnsemblError as e:
            print(f"    Error: {e}")
            print()


def test_go_annotations(client: EnsemblPlantsClient):
    """Test getting GO annotations."""
    print_separator("Test: GO Annotations")

    # Test with Arabidopsis genes (well annotated)
    test_genes = [
        ("AT1G01010", "Arabidopsis NAC domain TF"),
        ("AT1G65480", "Arabidopsis FT"),
    ]

    for gene_id, description in test_genes:
        print(f"\nGO annotations for {gene_id} ({description}):")
        try:
            go_terms = client.get_go_annotations(gene_id)

            if not go_terms:
                print("    No GO annotations found")
                continue

            print(f"    Found {len(go_terms)} GO annotations:")

            # Group by namespace
            by_namespace = {
                "biological_process": [],
                "molecular_function": [],
                "cellular_component": [],
                None: [],
            }

            for go in go_terms:
                ns = go.namespace if go.namespace in by_namespace else None
                by_namespace[ns].append(go)

            for ns, terms in by_namespace.items():
                if terms:
                    ns_name = ns if ns else "unclassified"
                    print(f"\n    {ns_name.upper()}:")
                    for term in terms[:5]:
                        print(f"      - {term.go_id}: {term.term_name}")
                    if len(terms) > 5:
                        print(f"      ... and {len(terms) - 5} more")

        except EnsemblError as e:
            print(f"    Error: {e}")


def test_xrefs(client: EnsemblPlantsClient):
    """Test getting cross-references."""
    print_separator("Test: External Cross-References (Xrefs)")

    gene_id = "AT1G01010"
    print(f"\nGetting all xrefs for {gene_id}...")

    try:
        xrefs = client.get_xrefs(gene_id, all_levels=True)
        print(f"Found {len(xrefs)} cross-references")

        # Group by database
        by_db = {}
        for xref in xrefs:
            db = xref.dbname
            if db not in by_db:
                by_db[db] = []
            by_db[db].append(xref)

        print("\nCross-references by database:")
        for db, refs in sorted(by_db.items()):
            print(f"\n  {db} ({len(refs)} entries):")
            for ref in refs[:3]:
                desc = (
                    f" - {ref.description[:50]}..."
                    if ref.description and len(ref.description) > 50
                    else (f" - {ref.description}" if ref.description else "")
                )
                print(f"    {ref.primary_id}{desc}")
            if len(refs) > 3:
                print(f"    ... and {len(refs) - 3} more")

    except EnsemblError as e:
        print(f"Error: {e}")


def test_orthologs(client: EnsemblPlantsClient):
    """Test finding orthologs."""
    print_separator("Test: Finding Orthologs")

    # Use Arabidopsis FT gene - has orthologs in many plants
    gene_id = "AT1G65480"
    print(f"\nFinding orthologs for {gene_id} (Arabidopsis FT - Flowering Locus T)...\n")

    # Target species to look for
    target_species = [
        ("oryza_sativa", "Rice"),
        ("glycine_max", "Soybean"),
        ("zea_mays", "Maize"),
    ]

    try:
        # Get all orthologs first
        all_orthologs = client.get_orthologs(gene_id)
        print(f"Found {len(all_orthologs)} total orthologs across all species")

        # Count by species
        species_counts = {}
        for orth in all_orthologs:
            sp = orth.target_species or "unknown"
            species_counts[sp] = species_counts.get(sp, 0) + 1

        print("\nOrthologs by species:")
        for sp, count in sorted(species_counts.items()):
            print(f"  - {sp}: {count} ortholog(s)")

        # Get orthologs for specific target species
        for species, common_name in target_species:
            print(f"\n--- Orthologs in {common_name} ({species}) ---")

            orthologs = client.get_orthologs(gene_id, target_species=species)

            if not orthologs:
                print("  No orthologs found")
                continue

            for orth in orthologs[:5]:
                print(f"  Target ID: {orth.target_id}")
                print(f"    Type: {orth.type}")
                if orth.target_description:
                    desc = orth.target_description[:80]
                    print(f"    Description: {desc}")
                if orth.perc_id:
                    print(f"    Identity: {orth.perc_id:.1f}%")
                if orth.perc_pos:
                    print(f"    Positives: {orth.perc_pos:.1f}%")
                if orth.taxonomy_level:
                    print(f"    Taxonomy level: {orth.taxonomy_level}")
                print()

            if len(orthologs) > 5:
                print(f"  ... and {len(orthologs) - 5} more orthologs")

    except EnsemblError as e:
        print(f"Error getting orthologs: {e}")


def test_homology_by_symbol(client: EnsemblPlantsClient):
    """Test getting homology by gene symbol."""
    print_separator("Test: Homology by Gene Symbol")

    # Try to find FT orthologs from Arabidopsis using symbol
    species = "arabidopsis_thaliana"
    symbol = "FT"

    print(f"\nFinding homologs for '{symbol}' in {species}...")

    try:
        homologs = client.get_homology_by_symbol(species, symbol)
        print(f"Found {len(homologs)} homologs")

        # Show some results
        ortho_count = sum(1 for h in homologs if "ortholog" in h.type)
        para_count = sum(1 for h in homologs if "paralog" in h.type)

        print(f"  - Orthologs: {ortho_count}")
        print(f"  - Paralogs: {para_count}")

        if homologs:
            print("\nFirst few homologs:")
            for hom in homologs[:5]:
                print(f"  {hom.target_species}: {hom.target_id} ({hom.type})")

    except EnsemblError as e:
        print(f"Error: {e}")


def test_paralogs(client: EnsemblPlantsClient):
    """Test finding paralogs within a species."""
    print_separator("Test: Finding Paralogs")

    gene_id = "AT1G65480"  # Arabidopsis FT
    print(f"\nFinding paralogs for {gene_id} (within Arabidopsis)...")

    try:
        paralogs = client.get_paralogs(gene_id)
        print(f"Found {len(paralogs)} paralogs")

        for para in paralogs[:5]:
            print(f"\n  Paralog ID: {para.target_id}")
            if para.target_description:
                print(f"    Description: {para.target_description[:80]}")
            if para.perc_id:
                print(f"    Identity: {para.perc_id:.1f}%")

    except EnsemblError as e:
        print(f"Error: {e}")


def test_batch_lookup(client: EnsemblPlantsClient):
    """Test batch gene lookup."""
    print_separator("Test: Batch Gene Lookup")

    gene_ids = [
        "AT1G01010",
        "AT1G01020",
        "AT1G01030",
        "AT1G65480",
        "INVALID_ID_123",  # This should be skipped
    ]

    print(f"Looking up {len(gene_ids)} genes in batch...")

    try:
        results = client.lookup_genes_batch(gene_ids)
        print(f"Successfully retrieved {len(results)} genes")

        for gene_id, gene in results.items():
            print(f"\n  {gene_id}:")
            print(f"    Name: {gene.display_name}")
            print(f"    Biotype: {gene.biotype}")
            if gene.location:
                print(f"    Location: {gene.location}")

        # Note which ones weren't found
        not_found = set(gene_ids) - set(results.keys())
        if not_found:
            print(f"\n  Not found: {', '.join(not_found)}")

    except EnsemblError as e:
        print(f"Error: {e}")


def test_sequence(client: EnsemblPlantsClient):
    """Test getting sequences."""
    print_separator("Test: Sequence Retrieval")

    gene_id = "AT1G01010"
    print(f"\nGetting sequence for {gene_id}...")

    try:
        # Get genomic sequence
        result = client.get_sequence(gene_id, seq_type="genomic")
        seq = result.get("seq", "")
        print(f"\nGenomic sequence:")
        print(f"  Length: {len(seq)} bp")
        print(f"  First 100bp: {seq[:100]}...")

        # Get CDS sequence
        result = client.get_sequence(gene_id, seq_type="cds")
        seq = result.get("seq", "")
        print(f"\nCDS sequence:")
        print(f"  Length: {len(seq)} bp")
        print(f"  First 100bp: {seq[:100]}...")

    except EnsemblError as e:
        print(f"Error: {e}")


def test_caching(client: EnsemblPlantsClient):
    """Test that caching works properly."""
    print_separator("Test: Response Caching")

    import time

    gene_id = "AT1G01010"

    # Make a query
    print(f"Making initial query for {gene_id}...")
    start = time.time()
    gene1 = client.lookup_gene(gene_id)
    time1 = time.time() - start
    print(f"  First query: {time1:.3f}s")

    # Make the same query again (should be cached)
    print("Making same query again (should be cached)...")
    start = time.time()
    gene2 = client.lookup_gene(gene_id)
    time2 = time.time() - start
    print(f"  Cached query: {time2:.3f}s")

    if time2 < time1:
        print(f"  Cache speedup: {time1/max(time2, 0.001):.1f}x faster")

    # Verify same data
    print(f"  Data matches: {gene1.id == gene2.id}")

    # Clear cache and query again
    print("\nClearing cache and querying again...")
    client.clear_cache()
    start = time.time()
    gene3 = client.lookup_gene(gene_id)
    time3 = time.time() - start
    print(f"  After cache clear: {time3:.3f}s")


def demo_maize_workflow(client: EnsemblPlantsClient):
    """
    Demonstrate a complete workflow for querying maize genes.

    This shows how a researcher might use the API to:
    1. Look up a maize gene
    2. Get its GO annotations
    3. Find orthologs in rice and soybean
    """
    print_separator("Demo: Complete Maize Gene Workflow")

    print("""
This demo shows a typical workflow for investigating a maize gene:
1. Look up the gene
2. Get functional annotations (GO terms)
3. Find orthologs in other crop species
""")

    # First, let's find a maize gene by looking up what's available
    # We'll use genes from the current Ensembl Plants release

    print("\nStep 1: Looking up maize genes...")
    print("-" * 50)

    # Try multiple possible gene IDs (different assembly versions)
    maize_test_ids = [
        "Zm00001eb000010",  # NAM 5.0 annotation
        "Zm00001d027230",  # Older annotation
    ]

    maize_gene = None
    for gene_id in maize_test_ids:
        try:
            maize_gene = client.lookup_gene(gene_id)
            print(f"\nFound gene: {gene_id}")
            print_gene_info(maize_gene, indent=2)
            break
        except EnsemblNotFoundError:
            print(f"  {gene_id} not found in current release")
            continue

    if not maize_gene:
        print("\nNote: Maize gene IDs may vary between Ensembl releases.")
        print("Using Arabidopsis FT (AT1G65480) as demo instead...")

        maize_gene = client.lookup_gene("AT1G65480")
        print_gene_info(maize_gene, indent=2)

    print("\n\nStep 2: Getting GO annotations...")
    print("-" * 50)

    try:
        go_terms = client.get_go_annotations(maize_gene.id)
        print(f"\nFound {len(go_terms)} GO annotations for {maize_gene.id}")

        if go_terms:
            # Show by category
            bp = [g for g in go_terms if g.namespace == "biological_process"]
            mf = [g for g in go_terms if g.namespace == "molecular_function"]
            cc = [g for g in go_terms if g.namespace == "cellular_component"]

            if bp:
                print("\nBiological Process:")
                for g in bp[:3]:
                    print(f"  - {g.go_id}: {g.term_name}")

            if mf:
                print("\nMolecular Function:")
                for g in mf[:3]:
                    print(f"  - {g.go_id}: {g.term_name}")

            if cc:
                print("\nCellular Component:")
                for g in cc[:3]:
                    print(f"  - {g.go_id}: {g.term_name}")
    except EnsemblError as e:
        print(f"  Error getting GO terms: {e}")

    print("\n\nStep 3: Finding orthologs in rice and soybean...")
    print("-" * 50)

    target_crops = [
        ("oryza_sativa", "Rice"),
        ("glycine_max", "Soybean"),
    ]

    for species, common_name in target_crops:
        print(f"\n{common_name} ({species}):")
        try:
            orthologs = client.get_orthologs(maize_gene.id, target_species=species)

            if not orthologs:
                print("  No orthologs found")
                continue

            for orth in orthologs[:3]:
                print(f"  - {orth.target_id}")
                if orth.type:
                    print(f"    Type: {orth.type}")
                if orth.perc_id:
                    print(f"    Identity: {orth.perc_id:.1f}%")
                if orth.target_description:
                    print(f"    Description: {orth.target_description[:60]}...")

        except EnsemblError as e:
            print(f"  Error: {e}")

    print("\n\nWorkflow complete!")


def main():
    """Run all tests."""
    setup_logging()

    print("\n" + "=" * 70)
    print("  Ensembl Plants API Client Test Suite")
    print("  Testing real API calls to plants.ensembl.org")
    print("  Date:", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    print("=" * 70)

    try:
        with get_ensembl_plants_client() as client:
            # Test connection first
            if not test_connection(client):
                print("\nTests aborted due to connection failure")
                return

            # Run individual tests
            test_arabidopsis_gene(client)
            test_maize_gene_lookup(client)
            test_go_annotations(client)
            test_xrefs(client)
            test_orthologs(client)
            test_paralogs(client)
            test_homology_by_symbol(client)
            test_batch_lookup(client)
            test_sequence(client)
            test_caching(client)

            # Run the complete workflow demo
            demo_maize_workflow(client)

    except Exception as e:
        print(f"\nError during tests: {type(e).__name__}: {e}")
        import traceback

        traceback.print_exc()

    print_separator("All Tests Complete")


def quick_test():
    """Run a quick connectivity test."""
    print("\n" + "=" * 70)
    print("  Quick Ensembl Plants API Test")
    print("=" * 70)

    with get_ensembl_plants_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   SUCCESS: API is available")
        else:
            print("   FAILED: API not responding")
            return

        # Quick maize gene lookup
        print("\n2. Looking up maize gene (Zm00001eb000010)...")
        try:
            gene = client.lookup_gene("Zm00001eb000010")
            print(f"   SUCCESS: Found gene on {gene.location}")
            print(f"            Species: {gene.species}")
        except EnsemblError as e:
            print(f"   FAILED: {e}")

        # Quick GO annotation test
        print("\n3. Getting GO annotations (AT1G01010)...")
        try:
            go_terms = client.get_go_annotations("AT1G01010")
            print(f"   SUCCESS: Found {len(go_terms)} GO terms")
        except EnsemblError as e:
            print(f"   FAILED: {e}")

        # Quick ortholog query - use FT gene which has many orthologs
        print("\n4. Finding rice orthologs for Arabidopsis FT (AT1G65480)...")
        try:
            orthologs = client.get_orthologs("AT1G65480", target_species="oryza_sativa")
            print(f"   SUCCESS: Found {len(orthologs)} rice orthologs")
            for orth in orthologs[:2]:
                print(f"            - {orth.target_id} ({orth.perc_id:.1f}% identity)")
        except EnsemblError as e:
            print(f"   FAILED: {e}")

        # Quick soybean ortholog test
        print("\n5. Finding soybean orthologs for Arabidopsis FT...")
        try:
            orthologs = client.get_orthologs("AT1G65480", target_species="glycine_max")
            print(f"   SUCCESS: Found {len(orthologs)} soybean orthologs")
            for orth in orthologs[:2]:
                print(f"            - {orth.target_id} ({orth.perc_id:.1f}% identity)")
        except EnsemblError as e:
            print(f"   FAILED: {e}")

    print("\n   Quick test complete!")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--quick":
        quick_test()
    else:
        main()
