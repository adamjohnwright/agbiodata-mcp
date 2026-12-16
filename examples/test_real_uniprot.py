#!/usr/bin/env python3
"""
Test script for the UniProt REST API client.

This script demonstrates real API calls to UniProt to verify the client works.

Usage:
    python examples/test_real_uniprot.py

Features demonstrated:
    1. Searching for stress-response proteins in soybean
    2. Getting detailed protein information
    3. Getting GO terms (biological process, molecular function, cellular component)
    4. Getting pathway information (Reactome, KEGG)
    5. Getting protein sequences
    6. Searching by taxonomy
    7. Searching by gene name

The script uses the UniProt REST API at https://rest.uniprot.org
"""

import json
import logging
import os
import sys
from pathlib import Path

# Add project root to path for imports
project_root = Path(__file__).parent.parent
sys.path.insert(0, str(project_root))

from src.adapters.uniprot_client import (
    TAXONOMY_IDS,
    UniProtClient,
    UniProtConfig,
    UniProtConnectionError,
    UniProtError,
    UniProtNotFoundError,
    get_uniprot_client,
    search_plant_proteins,
)


def print_separator(title: str = ""):
    """Print a visual separator."""
    print("\n" + "=" * 70)
    if title:
        print(f"  {title}")
        print("=" * 70)


def print_protein_summary(protein):
    """Print a summary of protein information."""
    print(f"  Accession: {protein.accession}")
    print(f"  Entry name: {protein.entry_name}")
    print(f"  Protein name: {protein.protein_name}")
    print(f"  Gene names: {', '.join(protein.gene_names) if protein.gene_names else 'N/A'}")
    print(f"  Organism: {protein.organism_name}")
    print(f"  Length: {protein.length} aa")
    print(f"  Reviewed (Swiss-Prot): {protein.reviewed}")


def test_search_stress_response_soybean(client: UniProtClient) -> list:
    """
    Test 1: Search for stress-response proteins in soybean.

    This demonstrates searching with:
    - Free text query
    - Organism filter
    - Reviewed status filter (Swiss-Prot only)
    """
    print_separator("Test 1: Search for stress-response proteins in soybean")

    print("\nSearching UniProt for stress-response proteins in Glycine max (soybean)...")
    print("Query: stress response")
    print("Organism: soybean (taxonomy ID: 3847)")
    print("Reviewed: True (Swiss-Prot entries only)")
    print()

    try:
        results, total = client.search_proteins(
            query="stress response",
            organism="soybean",
            reviewed=True,
            limit=10,
        )

        print(f"Found {len(results)} Swiss-Prot proteins:\n")

        for i, result in enumerate(results, 1):
            print(f"{i}. {result.accession} - {result.protein_name}")
            if result.gene_names:
                print(f"   Gene: {result.gene_names[0]}")
            print(f"   Organism: {result.organism_name}")
            print(f"   Length: {result.length} aa")
            print()

        return results

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_get_protein_details(client: UniProtClient, accession: str):
    """
    Test 2: Get detailed protein information.

    This demonstrates fetching complete protein information including:
    - Protein name and description
    - Gene names
    - Function annotation
    - Subcellular location
    """
    print_separator(f"Test 2: Get detailed protein info for {accession}")

    try:
        protein = client.get_protein(accession)

        print("\nBasic Information:")
        print_protein_summary(protein)

        print("\nFunction:")
        if protein.function:
            # Wrap long function text
            func_text = protein.function
            if len(func_text) > 200:
                func_text = func_text[:200] + "..."
            print(f"  {func_text}")
        else:
            print("  No function annotation available")

        print("\nSubcellular Location:")
        if protein.subcellular_location:
            print(f"  {protein.subcellular_location}")
        else:
            print("  Not specified")

        print("\nKeywords:")
        if protein.keywords:
            for kw in protein.keywords[:10]:
                print(f"  - {kw}")
            if len(protein.keywords) > 10:
                print(f"  ... and {len(protein.keywords) - 10} more")
        else:
            print("  No keywords")

        return protein

    except UniProtNotFoundError:
        print(f"Protein {accession} not found")
        return None
    except UniProtError as e:
        print(f"Error: {e}")
        return None


def test_get_go_terms(client: UniProtClient, accession: str):
    """
    Test 3: Get GO terms for a protein.

    This demonstrates fetching Gene Ontology annotations:
    - Biological Process (P)
    - Molecular Function (F)
    - Cellular Component (C)
    """
    print_separator(f"Test 3: Get GO terms for {accession}")

    try:
        go_terms = client.get_go_terms(accession)

        print(f"\nFound {len(go_terms)} GO annotations:\n")

        # Group by aspect
        by_aspect = {"P": [], "F": [], "C": [], None: []}
        for go in go_terms:
            aspect = go.aspect if go.aspect in by_aspect else None
            by_aspect[aspect].append(go)

        # Print Biological Process terms
        if by_aspect["P"]:
            print("Biological Process (P):")
            for go in by_aspect["P"][:5]:
                print(f"  - {go.go_id}: {go.term}")
            if len(by_aspect["P"]) > 5:
                print(f"  ... and {len(by_aspect['P']) - 5} more")
            print()

        # Print Molecular Function terms
        if by_aspect["F"]:
            print("Molecular Function (F):")
            for go in by_aspect["F"][:5]:
                print(f"  - {go.go_id}: {go.term}")
            if len(by_aspect["F"]) > 5:
                print(f"  ... and {len(by_aspect['F']) - 5} more")
            print()

        # Print Cellular Component terms
        if by_aspect["C"]:
            print("Cellular Component (C):")
            for go in by_aspect["C"][:5]:
                print(f"  - {go.go_id}: {go.term}")
            if len(by_aspect["C"]) > 5:
                print(f"  ... and {len(by_aspect['C']) - 5} more")
            print()

        # Print unclassified
        if by_aspect[None]:
            print("Other GO terms:")
            for go in by_aspect[None][:5]:
                print(f"  - {go.go_id}: {go.term}")
            print()

        return go_terms

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_get_pathways(client: UniProtClient, accession: str):
    """
    Test 4: Get pathway information for a protein.

    This demonstrates fetching pathway annotations from:
    - Reactome
    - KEGG
    """
    print_separator(f"Test 4: Get pathway info for {accession}")

    try:
        pathways = client.get_pathways(accession)

        if pathways:
            print(f"\nFound {len(pathways)} pathway annotations:\n")

            # Group by database
            reactome = [p for p in pathways if p.database == "Reactome"]
            kegg = [p for p in pathways if p.database == "KEGG"]
            other = [p for p in pathways if p.database not in ["Reactome", "KEGG"]]

            if reactome:
                print("Reactome Pathways:")
                for p in reactome[:5]:
                    name = p.pathway_name or "N/A"
                    print(f"  - {p.pathway_id}: {name}")
                if len(reactome) > 5:
                    print(f"  ... and {len(reactome) - 5} more")
                print()

            if kegg:
                print("KEGG Pathways:")
                for p in kegg[:5]:
                    name = p.pathway_name or "N/A"
                    print(f"  - {p.pathway_id}: {name}")
                if len(kegg) > 5:
                    print(f"  ... and {len(kegg) - 5} more")
                print()

            if other:
                print("Other Pathways:")
                for p in other[:5]:
                    name = p.pathway_name or "N/A"
                    print(f"  - {p.database}: {p.pathway_id}: {name}")
                print()
        else:
            print("\nNo pathway annotations found for this protein.")
            print("Note: Not all proteins have pathway annotations.")

        return pathways

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_get_sequence(client: UniProtClient, accession: str):
    """
    Test 5: Get protein sequence in FASTA format.
    """
    print_separator(f"Test 5: Get sequence for {accession}")

    try:
        fasta = client.get_sequence(accession)

        lines = fasta.strip().split("\n")
        header = lines[0]
        sequence = "".join(lines[1:])

        print(f"\nFASTA header: {header}")
        print(f"Sequence length: {len(sequence)} amino acids")
        print(f"\nFirst 60 residues:")
        print(f"  {sequence[:60]}")
        if len(sequence) > 60:
            print(f"  ...")
            print(f"  {sequence[-60:]}")

        return fasta

    except UniProtError as e:
        print(f"Error: {e}")
        return None


def test_search_by_taxonomy(client: UniProtClient):
    """
    Test 6: Search proteins by taxonomy.

    This demonstrates searching for all plant proteins using
    the Viridiplantae taxonomy ID.
    """
    print_separator("Test 6: Search by taxonomy (Viridiplantae)")

    print("\nAvailable plant taxonomy IDs:")
    for name, taxid in sorted(TAXONOMY_IDS.items())[:10]:
        print(f"  - {name}: {taxid}")
    print()

    print("Searching for drought-related proteins in all plants...")

    try:
        results, total = client.search_proteins(
            query="drought",
            plants_only=True,
            reviewed=True,
            limit=5,
        )

        print(f"\nFound {len(results)} Swiss-Prot plant proteins:\n")

        for result in results:
            print(f"  - {result.accession}: {result.protein_name}")
            print(f"    Organism: {result.organism_name}")
            if result.gene_names:
                print(f"    Gene: {result.gene_names[0]}")
            print()

        return results

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_search_by_gene_name(client: UniProtClient):
    """
    Test 7: Search proteins by gene name.

    This demonstrates searching for HSP (Heat Shock Protein) genes
    in plants, which are well-characterized stress response proteins.
    """
    print_separator("Test 7: Search by gene name (HSP)")

    print("\nSearching for HSP (Heat Shock Protein) genes in plants...")
    print("HSP = Heat shock proteins")
    print("These are molecular chaperones involved in stress response.\n")

    try:
        results, total = client.search_by_gene(
            gene_name="HSP",
            plants_only=True,
            reviewed=True,
            limit=10,
        )

        print(f"Found {len(results)} Swiss-Prot entries:\n")

        for result in results:
            genes = ", ".join(result.gene_names) if result.gene_names else "N/A"
            print(f"  - {result.accession}: {genes}")
            print(f"    {result.protein_name}")
            print(f"    Organism: {result.organism_name}")
            print()

        return results

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_convenience_function():
    """
    Test 8: Use the convenience function for quick searches.
    """
    print_separator("Test 8: Convenience function - search_plant_proteins()")

    print("\nUsing search_plant_proteins() for quick searches...")

    try:
        results = search_plant_proteins(
            query="heat shock protein",
            organism="maize",
            reviewed=True,
            limit=5,
        )

        print(f"Found {len(results)} heat shock proteins in maize:\n")

        for result in results:
            print(f"  - {result.accession}: {result.protein_name}")
            if result.gene_names:
                print(f"    Gene: {result.gene_names[0]}")
            print()

        return results

    except UniProtError as e:
        print(f"Error: {e}")
        return []


def test_batch_query(client: UniProtClient, accessions: list):
    """
    Test 9: Batch query for multiple proteins.
    """
    print_separator("Test 9: Batch query for multiple proteins")

    if not accessions:
        print("\nNo accessions provided for batch query")
        return {}

    print(f"\nFetching {len(accessions)} proteins in batch...")
    print(f"Accessions: {', '.join(accessions)}")

    try:
        proteins = client.get_proteins_batch(accessions)

        print(f"\nRetrieved {len(proteins)} proteins:\n")

        for acc, protein in proteins.items():
            print(f"  {acc}: {protein.protein_name}")
            print(f"    Length: {protein.length} aa, Reviewed: {protein.reviewed}")

        return proteins

    except UniProtError as e:
        print(f"Error: {e}")
        return {}


def run_all_tests():
    """Run all tests with a single client instance."""
    print("\n")
    print("=" * 70)
    print("  UniProt REST API Client - Integration Tests")
    print("=" * 70)
    print("\nThis script tests real API calls to UniProt.")
    print("API endpoint: https://rest.uniprot.org")
    print()

    # Track test results
    results = {
        "passed": 0,
        "failed": 0,
        "tests": [],
    }

    with get_uniprot_client() as client:
        # Test 1: Search stress response in soybean
        try:
            search_results = test_search_stress_response_soybean(client)
            if search_results:
                results["passed"] += 1
                results["tests"].append(("Search stress response in soybean", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(
                    ("Search stress response in soybean", "FAILED - No results")
                )
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Search stress response in soybean", f"FAILED - {e}"))
            search_results = []

        # Get first accession for detailed tests
        test_accession = search_results[0].accession if search_results else None

        # If we didn't find any soybean proteins, try a known accession
        if not test_accession:
            print("\nNo soybean proteins found, using known accession Q9LV66...")
            test_accession = "Q9LV66"  # Known Arabidopsis protein

        # Test 2: Get protein details
        try:
            protein = test_get_protein_details(client, test_accession)
            if protein:
                results["passed"] += 1
                results["tests"].append(("Get protein details", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Get protein details", "FAILED - No protein returned"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Get protein details", f"FAILED - {e}"))

        # Test 3: Get GO terms
        try:
            go_terms = test_get_go_terms(client, test_accession)
            if go_terms:
                results["passed"] += 1
                results["tests"].append(("Get GO terms", "PASSED"))
            else:
                # GO terms might be empty for some proteins
                results["passed"] += 1
                results["tests"].append(("Get GO terms", "PASSED - No GO terms (valid)"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Get GO terms", f"FAILED - {e}"))

        # Test 4: Get pathways
        try:
            pathways = test_get_pathways(client, test_accession)
            # Pathways are optional, so empty result is still a pass
            results["passed"] += 1
            results["tests"].append(("Get pathways", "PASSED"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Get pathways", f"FAILED - {e}"))

        # Test 5: Get sequence
        try:
            sequence = test_get_sequence(client, test_accession)
            if sequence:
                results["passed"] += 1
                results["tests"].append(("Get sequence", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Get sequence", "FAILED - No sequence returned"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Get sequence", f"FAILED - {e}"))

        # Test 6: Search by taxonomy
        try:
            taxonomy_results = test_search_by_taxonomy(client)
            if taxonomy_results:
                results["passed"] += 1
                results["tests"].append(("Search by taxonomy", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Search by taxonomy", "FAILED - No results"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Search by taxonomy", f"FAILED - {e}"))

        # Test 7: Search by gene name
        try:
            gene_results = test_search_by_gene_name(client)
            if gene_results:
                results["passed"] += 1
                results["tests"].append(("Search by gene name", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Search by gene name", "FAILED - No results"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Search by gene name", f"FAILED - {e}"))

        # Test 8: Convenience function
        try:
            convenience_results = test_convenience_function()
            if convenience_results:
                results["passed"] += 1
                results["tests"].append(("Convenience function", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Convenience function", "FAILED - No results"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Convenience function", f"FAILED - {e}"))

        # Test 9: Batch query
        if search_results and len(search_results) >= 3:
            batch_accessions = [r.accession for r in search_results[:3]]
        else:
            batch_accessions = ["Q9LV66", "P0DKK8"]  # Known accessions

        try:
            batch_results = test_batch_query(client, batch_accessions)
            if batch_results:
                results["passed"] += 1
                results["tests"].append(("Batch query", "PASSED"))
            else:
                results["failed"] += 1
                results["tests"].append(("Batch query", "FAILED - No results"))
        except Exception as e:
            results["failed"] += 1
            results["tests"].append(("Batch query", f"FAILED - {e}"))

    # Print summary
    print_separator("Test Summary")
    print()

    total = results["passed"] + results["failed"]
    print(f"Total tests: {total}")
    print(f"Passed: {results['passed']}")
    print(f"Failed: {results['failed']}")
    print()

    print("Individual test results:")
    for test_name, status in results["tests"]:
        status_marker = "[PASS]" if "PASSED" in status else "[FAIL]"
        print(f"  {status_marker} {test_name}: {status}")

    print()

    if results["failed"] == 0:
        print("All tests passed! The UniProt client is working correctly.")
    else:
        print(f"Some tests failed. Please check the errors above.")

    print("\n" + "=" * 70)

    return results


if __name__ == "__main__":
    # Set up logging
    logging.basicConfig(
        level=logging.WARNING, format="%(levelname)s: %(message)s"  # Reduce noise during tests
    )

    # Run all tests
    results = run_all_tests()

    # Exit with error code if any tests failed
    sys.exit(1 if results["failed"] > 0 else 0)
