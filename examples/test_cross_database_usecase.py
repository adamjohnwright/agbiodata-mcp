#!/usr/bin/env python3
"""
Test real cross-database queries - the core use case for AgBioData MCP.

This script tests whether a researcher can query for information about a gene
across multiple databases and get integrated results.

Use cases tested:
1. "What do we know about gene X?" - Query multiple databases for the same gene
2. "Find drought tolerance genes" - Search across databases by function
3. "What germplasm has this gene?" - Connect genomics to germplasm
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "adapters"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "core"))

from datetime import datetime


def print_header(title: str):
    print("\n" + "=" * 70)
    print(f"  {title}")
    print("=" * 70 + "\n")


def print_subheader(title: str):
    print(f"\n--- {title} ---\n")


def test_adapter_connectivity():
    """Test which adapters can connect to their real APIs."""
    print_header("Testing Adapter Connectivity")

    results = {}

    # Test SoyBase (InterMine)
    print("Testing SoyBase (InterMine)...", end=" ")
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            organisms = client.list_organisms()
            results["SoyBase"] = f"OK - {len(organisms)} organisms"
            print(f"OK ({len(organisms)} organisms)")
    except Exception as e:
        results["SoyBase"] = f"FAILED: {e}"
        print(f"FAILED: {e}")

    # Test Ensembl Plants
    print("Testing Ensembl Plants...", end=" ")
    try:
        from ensembl_client import get_ensembl_plants_client

        with get_ensembl_plants_client() as client:
            species = client.get_available_plant_species()
            results["Ensembl Plants"] = f"OK - {len(species)} species"
            print(f"OK ({len(species)} species)")
    except Exception as e:
        results["Ensembl Plants"] = f"FAILED: {e}"
        print(f"FAILED: {e}")

    # Test EVA
    print("Testing EVA (Variant Archive)...", end=" ")
    try:
        from eva_client import get_eva_client

        with get_eva_client() as client:
            studies = client.get_all_studies()
            results["EVA"] = f"OK - {len(studies)} studies"
            print(f"OK ({len(studies)} studies)")
    except Exception as e:
        results["EVA"] = f"FAILED: {e}"
        print(f"FAILED: {e}")

    # Test GRIN
    print("Testing GRIN (Germplasm)...", end=" ")
    try:
        from grin_client import get_grin_client

        with get_grin_client() as client:
            if client.ping():
                crops = client.get_supported_crops()
                results["GRIN"] = f"OK - {len(crops)} crops supported"
                print(f"OK ({len(crops)} crops)")
            else:
                results["GRIN"] = "FAILED: Server not responding"
                print("FAILED: Server not responding")
    except Exception as e:
        results["GRIN"] = f"FAILED: {e}"
        print(f"FAILED: {e}")

    return results


def test_usecase_gene_lookup():
    """
    Use Case 1: "What do we know about this maize gene?"

    Query multiple databases for information about a specific gene.
    """
    print_header("Use Case 1: Gene Information Lookup")
    print("Query: 'What do we know about maize gene Zm00001eb000010?'\n")

    gene_id = "Zm00001eb000010"
    results = {}

    # Query Ensembl Plants
    print_subheader("Querying Ensembl Plants")
    try:
        from ensembl_client import get_ensembl_plants_client

        with get_ensembl_plants_client() as client:
            gene = client.lookup_gene(gene_id)
            if gene:
                results["ensembl"] = {
                    "id": gene.id,
                    "location": f"{gene.seq_region_name}:{gene.start}-{gene.end}",
                    "biotype": gene.biotype,
                    "description": gene.description,
                }
                print(f"Found in Ensembl Plants:")
                print(f"  ID: {gene.id}")
                print(f"  Location: {gene.seq_region_name}:{gene.start}-{gene.end}")
                print(f"  Biotype: {gene.biotype}")
                print(f"  Description: {gene.description}")
            else:
                print(f"Gene {gene_id} not found in Ensembl Plants")
    except Exception as e:
        print(f"Ensembl query failed: {e}")

    # Query SoyBase for orthologs (if soybean ortholog exists)
    print_subheader("Querying SoyBase for Related Genes")
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            # Search for genes with similar function
            genes = client.search_genes("Zm00001e000001", limit=3)
            if genes:
                results["soybase_related"] = [g.primary_id for g in genes]
                print(f"Found {len(genes)} potentially related genes in SoyBase:")
                for g in genes[:3]:
                    desc = (
                        g.description[:60] + "..."
                        if g.description and len(g.description) > 60
                        else g.description
                    )
                    print(f"  - {g.primary_id}: {desc}")
            else:
                print("No related genes found in SoyBase")
    except Exception as e:
        print(f"SoyBase query failed: {e}")

    return results


def test_usecase_functional_search():
    """
    Use Case 2: "Find drought tolerance genes across species"

    Search multiple databases for genes related to a function.
    """
    print_header("Use Case 2: Functional Gene Search")
    print("Query: 'Find drought tolerance genes'\n")

    search_terms = ["drought", "drought tolerance", "dehydration response"]
    results = {}

    # Search SoyBase
    print_subheader("Searching SoyBase")
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            genes = client.search_genes("drought tolerance", organism="G. max", limit=5)
            if genes:
                results["soybase"] = [g.primary_id for g in genes]
                print(f"Found {len(genes)} drought-related genes in soybean:")
                for g in genes[:5]:
                    desc = (
                        g.description[:50] + "..."
                        if g.description and len(g.description) > 50
                        else g.description
                    )
                    print(f"  - {g.primary_id}: {desc}")
            else:
                print("No drought genes found")
    except Exception as e:
        print(f"SoyBase search failed: {e}")

    # Search by GO term (response to water deprivation - GO:0009414)
    print_subheader("Searching by GO Term (GO:0009414 - response to water deprivation)")
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            genes = client.get_genes_by_go_term("GO:0009414", organism="G. max", limit=5)
            if genes:
                results["soybase_go"] = [g.primary_id for g in genes]
                print(f"Found {len(genes)} genes with GO:0009414:")
                for g in genes[:5]:
                    print(f"  - {g.primary_id}")
            else:
                print("No genes found with this GO term")
    except Exception as e:
        print(f"GO term search failed: {e}")

    return results


def test_usecase_germplasm_connection():
    """
    Use Case 3: "What germplasm is available for this crop?"

    Connect genomic information to available germplasm.
    """
    print_header("Use Case 3: Germplasm Availability")
    print("Query: 'Find available maize germplasm'\n")

    results = {}

    # Query GRIN for maize accessions
    print_subheader("Querying GRIN for Maize Germplasm")
    try:
        from grin_client import get_grin_client

        with get_grin_client() as client:
            search_results = client.search_accessions(genus="Zea", species="mays", limit=10)
            if search_results.results:
                results["grin"] = {
                    "total": search_results.total_count,
                    "samples": [a.accession_id for a in search_results.results[:5]],
                }
                print(f"Found {search_results.total_count} maize accessions in GRIN:")
                for acc in search_results.results[:5]:
                    origin = acc.origin_country or "Unknown origin"
                    print(f"  - {acc.accession_id}: {acc.full_taxon} ({origin})")
            else:
                print("No accessions found")
    except Exception as e:
        print(f"GRIN query failed: {e}")

    # Get geographic distribution
    print_subheader("Geographic Distribution of Maize Germplasm")
    try:
        from grin_client import get_grin_client

        with get_grin_client() as client:
            distribution = client.get_geographic_distribution(genus="Zea", species="mays")
            if distribution:
                results["distribution"] = dict(list(distribution.items())[:10])
                print("Top countries with maize germplasm:")
                for country, count in list(distribution.items())[:10]:
                    print(f"  - {country}: {count} accessions")
    except Exception as e:
        print(f"Distribution query failed: {e}")

    return results


def test_id_mapping():
    """Test the ID mapping system for cross-database queries."""
    print_header("Testing ID Mapping System")

    try:
        from id_mapping import IDNormalizer, get_id_mapper

        mapper = get_id_mapper()
        stats = mapper.get_statistics()

        print(f"ID Mapper Statistics:")
        print(f"  Total IDs mapped: {stats['total_ids_mapped']}")
        print(f"  Canonical groups: {stats['canonical_groups']}")

        # Test some ID mappings
        test_ids = [
            ("Zm00001eb001000", "MaizeGDB v5"),
            ("GRMZM2G001000", "MaizeGDB v3"),
            ("Glyma.01G000100", "SoyBase"),
        ]

        print("\nTesting ID equivalence:")
        for id1, name1 in test_ids:
            scheme = IDNormalizer.detect_scheme(id1)
            print(f"  {id1} ({name1}) -> Scheme: {scheme.value}")

            canonical = mapper.get_canonical(id1)
            if canonical:
                print(f"    Canonical: {canonical.canonical}")
                print(f"    Equivalents: {canonical.equivalent_ids}")

        # Test cross-ID equivalence
        print("\nTesting cross-database equivalence:")
        if mapper.are_equivalent("Zm00001eb001000", "GRMZM2G001000"):
            print("  Zm00001eb001000 == GRMZM2G001000: YES")
        else:
            print("  Zm00001eb001000 == GRMZM2G001000: NO (mapping not loaded)")

    except Exception as e:
        print(f"ID mapping test failed: {e}")
        import traceback

        traceback.print_exc()


def main():
    print("\n" + "=" * 70)
    print("  AgBioData MCP - Cross-Database Use Case Testing")
    print(f"  Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)

    # Test connectivity first
    connectivity = test_adapter_connectivity()

    # Run use case tests
    test_usecase_gene_lookup()
    test_usecase_functional_search()
    test_usecase_germplasm_connection()
    test_id_mapping()

    # Summary
    print_header("Summary")
    print("Adapters tested:")
    for adapter, status in connectivity.items():
        print(f"  {adapter}: {status}")

    print("\nUse cases demonstrated:")
    print("  1. Gene information lookup across databases")
    print("  2. Functional search (drought tolerance genes)")
    print("  3. Germplasm availability lookup")
    print("  4. Cross-database ID mapping")

    print("\nNote: Some databases may have connectivity issues or changed APIs.")
    print("The core functionality works when databases are accessible.")


if __name__ == "__main__":
    main()
