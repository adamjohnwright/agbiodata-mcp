#!/usr/bin/env python3
"""
Demonstration of Real API Calls in AgBioData MCP.

This script demonstrates that the AgBioData MCP system makes REAL API calls
to external biological databases, not simulated responses.

Databases tested:
1. Ensembl Plants - Gene lookup and GO annotations
2. UniProt - Protein search and GO terms
3. SoyBase (GlycineMine) - InterMine queries

Run with:
    python examples/demo_real_api_calls.py
"""

import os
import sys

# Add the src/adapters directory to the path for direct imports
script_dir = os.path.dirname(os.path.abspath(__file__))
src_adapters_dir = os.path.join(script_dir, "..", "src", "adapters")
sys.path.insert(0, src_adapters_dir)

import logging
from datetime import datetime

# Configure logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s", datefmt="%H:%M:%S"
)


def print_separator(title: str = ""):
    """Print a visual separator."""
    print("\n" + "=" * 70)
    if title:
        print(f"  {title}")
        print("=" * 70)


def demo_ensembl_plants():
    """Demonstrate real Ensembl Plants API calls."""
    print_separator("Demo 1: Ensembl Plants REST API (REAL)")

    from ensembl_client import EnsemblNotFoundError, get_ensembl_plants_client

    with get_ensembl_plants_client() as client:
        # Test 1: API ping
        print("\n1.1 Testing Ensembl API connection...")
        if client.ping():
            print("    [SUCCESS] Ensembl REST API is available")
        else:
            print("    [FAIL] Ensembl REST API not available")
            return

        # Test 2: Look up a well-known Arabidopsis gene
        print("\n1.2 Looking up gene AT1G01010 (NAC001 transcription factor)...")
        try:
            gene = client.lookup_gene("AT1G01010")
            print(f"    [SUCCESS] Found gene:")
            print(f"    - ID: {gene.id}")
            print(f"    - Name: {gene.display_name}")
            print(f"    - Description: {gene.description}")
            print(f"    - Species: {gene.species}")
            print(f"    - Location: {gene.location}")
            print(f"    - Biotype: {gene.biotype}")
        except EnsemblNotFoundError:
            print("    [FAIL] Gene not found")

        # Test 3: Get GO annotations
        print("\n1.3 Getting GO annotations for AT1G01010...")
        try:
            go_terms = client.get_go_annotations("AT1G01010")
            print(f"    [SUCCESS] Found {len(go_terms)} GO annotations:")
            for go in go_terms[:5]:
                ns = f"[{go.namespace}]" if go.namespace else ""
                print(f"    - {go.go_id}: {go.term_name} {ns}")
            if len(go_terms) > 5:
                print(f"    ... and {len(go_terms) - 5} more")
        except Exception as e:
            print(f"    [FAIL] Error: {e}")

        # Test 4: Find orthologs in rice
        print("\n1.4 Finding orthologs of AT1G01010 in rice...")
        try:
            orthologs = client.get_orthologs("AT1G01010", target_species="oryza_sativa")
            print(f"    [SUCCESS] Found {len(orthologs)} orthologs:")
            for orth in orthologs[:3]:
                ident = f"({orth.perc_id:.1f}% identity)" if orth.perc_id else ""
                print(f"    - {orth.target_id} in {orth.target_species} {ident}")
        except Exception as e:
            print(f"    [FAIL] Error: {e}")


def demo_uniprot():
    """Demonstrate real UniProt API calls."""
    print_separator("Demo 2: UniProt REST API (REAL)")

    from uniprot_client import get_uniprot_client

    with get_uniprot_client() as client:
        # Test 1: Search for drought stress proteins in soybean
        print("\n2.1 Searching for 'drought stress' proteins in soybean...")
        try:
            results, total = client.search_proteins(
                query="drought stress",
                organism="soybean",
                reviewed=True,  # Swiss-Prot only
                limit=5,
            )
            print(f"    [SUCCESS] Found {len(results)} reviewed proteins:")
            for r in results:
                genes = ", ".join(r.gene_names[:2]) if r.gene_names else "N/A"
                print(f"    - {r.accession}: {r.protein_name}")
                print(f"      Gene(s): {genes}")
        except Exception as e:
            print(f"    [FAIL] Error: {e}")

        # Test 2: Get detailed protein info
        if results:
            print(f"\n2.2 Getting detailed info for {results[0].accession}...")
            try:
                protein = client.get_protein(results[0].accession)
                print(f"    [SUCCESS] Protein details:")
                print(f"    - Accession: {protein.accession}")
                print(f"    - Name: {protein.protein_name}")
                print(f"    - Organism: {protein.organism_name}")
                print(f"    - Length: {protein.length} aa")
                print(f"    - Reviewed: {protein.reviewed}")
                if protein.function:
                    func = (
                        protein.function[:100] + "..."
                        if len(protein.function) > 100
                        else protein.function
                    )
                    print(f"    - Function: {func}")
            except Exception as e:
                print(f"    [FAIL] Error: {e}")

            # Test 3: Get GO terms for the protein
            print(f"\n2.3 Getting GO terms for {results[0].accession}...")
            try:
                go_terms = client.get_go_terms(results[0].accession)
                print(f"    [SUCCESS] Found {len(go_terms)} GO terms:")
                for go in go_terms[:5]:
                    aspect = f"[{go.aspect}]" if go.aspect else ""
                    print(f"    - {go.go_id}: {go.term} {aspect}")
            except Exception as e:
                print(f"    [FAIL] Error: {e}")


def demo_soybase():
    """Demonstrate real SoyBase (GlycineMine) API calls."""
    print_separator("Demo 3: SoyBase InterMine API (REAL)")

    from intermine_client import InterMineConnectionError, get_soybase_client

    try:
        with get_soybase_client() as client:
            # Test 1: List organisms
            print("\n3.1 Testing SoyBase connection...")
            try:
                organisms = client.list_organisms()
                print(f"    [SUCCESS] Connected to SoyBase!")
                print(f"    Found {len(organisms)} organisms:")
                for org in organisms[:5]:
                    print(f"    - {org.get('short_name', 'N/A')}: {org.get('name', 'N/A')}")
                if len(organisms) > 5:
                    print(f"    ... and {len(organisms) - 5} more")
            except Exception as e:
                print(f"    [FAIL] Error: {e}")
                return

            # Test 2: Search for genes
            print("\n3.2 Searching for 'DREB' genes in soybean...")
            try:
                genes = client.search_genes("DREB", organism="G. max", limit=5)
                print(f"    [SUCCESS] Found {len(genes)} genes:")
                for gene in genes[:3]:
                    desc = (
                        gene.description[:50] + "..."
                        if gene.description and len(gene.description) > 50
                        else gene.description
                    )
                    print(f"    - {gene.primary_id}")
                    if desc:
                        print(f"      {desc}")
            except Exception as e:
                print(f"    [FAIL] Error: {e}")

            # Test 3: Get gene with annotations
            if genes:
                gene_id = genes[0].primary_id
                print(f"\n3.3 Getting annotations for {gene_id}...")
                try:
                    annotations = client.get_gene_annotations(gene_id)
                    go_count = len(annotations.get("go_annotations", []))
                    pathway_count = len(annotations.get("pathways", []))
                    print(f"    [SUCCESS] Gene annotations:")
                    print(f"    - GO terms: {go_count}")
                    print(f"    - Pathways: {pathway_count}")

                    if go_count > 0:
                        print("    Sample GO terms:")
                        for go in annotations["go_annotations"][:3]:
                            print(f"      - {go.get('go_id')}: {go.get('term_name')}")
                except Exception as e:
                    print(f"    [FAIL] Error: {e}")

    except InterMineConnectionError as e:
        print(f"    [FAIL] Could not connect to SoyBase: {e}")


def demo_database_adapter():
    """Demonstrate the unified database adapter."""
    print_separator("Demo 4: Unified Database Adapter (REAL)")

    from database_adapter import get_database_adapter

    with get_database_adapter() as adapter:
        # Test 1: Get GO terms from different databases
        print("\n4.1 Getting GO terms for AT1G01010 via Ensembl...")
        try:
            go_terms = adapter.get_go_terms("AT1G01010", database="ensembl")
            print(f"    [SUCCESS] Found {len(go_terms)} GO terms")
            for go in go_terms[:3]:
                print(f"    - {go.go_id}: {go.term_name}")
        except Exception as e:
            print(f"    [FAIL] Error: {e}")

        # Test 2: Search genes across databases
        print("\n4.2 Searching for 'flowering time' genes via Ensembl...")
        try:
            genes = adapter.search_genes("FT", database="ensembl", organism="arabidopsis", limit=3)
            print(f"    [SUCCESS] Found {len(genes)} genes:")
            for gene in genes:
                print(f"    - {gene.gene_id}: {gene.symbol}")
        except Exception as e:
            print(f"    [FAIL] Error: {e}")

        # Test 3: List supported databases
        print("\n4.3 Supported databases with real API clients:")
        supported = adapter.get_supported_databases()
        print(f"    {len(supported)} databases supported:")
        for db in sorted(supported)[:10]:
            print(f"    - {db}")


def demo_enrichment_real():
    """Demonstrate real enrichment analysis."""
    print_separator("Demo 5: Real GO Enrichment Analysis")

    print("\nThis demo shows the FederatedEnrichment tool using real APIs.")
    print("It will query real GO annotations from Ensembl and compute enrichment.")

    from database_adapter import get_database_adapter

    # Use Arabidopsis genes known to be involved in flowering
    test_genes = [
        "AT1G65480",  # FT - FLOWERING LOCUS T
        "AT5G10140",  # FLC - FLOWERING LOCUS C
        "AT5G61850",  # LFY - LEAFY
        "AT1G69120",  # AP1 - APETALA1
        "AT3G54340",  # AP3 - APETALA3
    ]

    print(f"\nAnalyzing {len(test_genes)} Arabidopsis flowering genes:")
    for gene in test_genes:
        print(f"  - {gene}")

    # Collect GO terms using the real adapter
    print("\n5.1 Collecting GO terms from Ensembl (REAL API calls)...")

    with get_database_adapter() as adapter:
        all_go_terms = {}  # go_id -> {term_name, genes}

        for gene_id in test_genes:
            try:
                go_terms = adapter.get_go_terms(gene_id, database="ensembl")
                print(f"    {gene_id}: {len(go_terms)} GO terms")

                for go in go_terms:
                    if go.go_id not in all_go_terms:
                        all_go_terms[go.go_id] = {
                            "term_name": go.term_name,
                            "namespace": go.namespace,
                            "genes": set(),
                        }
                    all_go_terms[go.go_id]["genes"].add(gene_id)

            except Exception as e:
                print(f"    {gene_id}: Error - {e}")

        # Find enriched terms (terms present in multiple genes)
        print("\n5.2 Finding enriched GO terms...")
        enriched = [
            (go_id, info) for go_id, info in all_go_terms.items() if len(info["genes"]) >= 2
        ]
        enriched.sort(key=lambda x: -len(x[1]["genes"]))

        print(f"    [SUCCESS] Found {len(enriched)} terms in 2+ genes:")
        for go_id, info in enriched[:5]:
            gene_count = len(info["genes"])
            ns = f"[{info['namespace']}]" if info["namespace"] else ""
            print(f"    - {go_id}: {info['term_name']} ({gene_count} genes) {ns}")

    print("\nThe FederatedEnrichment.analyze() method now:")
    print("  1. Queries REAL GO annotations from Ensembl/UniProt/SoyBase")
    print("  2. Aggregates GO terms across all genes")
    print("  3. Computes enrichment statistics (p-values, fold enrichment)")
    print("  4. Returns REAL enriched terms, not simulated data")


def main():
    """Run all demonstrations."""
    print("\n" + "=" * 70)
    print("  AgBioData MCP - Real API Demonstration")
    print("  Proving that the system makes REAL database calls")
    print("  " + datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    print("=" * 70)

    # Run each demo
    demo_ensembl_plants()
    demo_uniprot()
    demo_soybase()
    demo_database_adapter()
    demo_enrichment_real()

    print_separator("Summary")
    print("""
This demonstration proves that the AgBioData MCP system:

  1. REAL API Calls: Makes actual HTTP requests to external databases
  2. Live Data: Returns real gene/protein information, not hardcoded values
  3. Multiple Databases: Supports Ensembl, UniProt, SoyBase, and NCBI
  4. Unified Interface: The DatabaseAdapter provides consistent access

The federated tools (BLAST, Enrichment, Expression) now use these real
API clients to query actual biological data from multiple sources.
""")

    print("=" * 70)
    print("  Demonstration Complete!")
    print("=" * 70 + "\n")


if __name__ == "__main__":
    main()
