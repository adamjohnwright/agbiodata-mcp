#!/usr/bin/env python3
"""
Demonstration of Federated Tool Execution for AgBioData MPC.

This script shows how to run analysis tools across multiple databases:
- BLAST sequence search
- GO/Pathway enrichment
- Gene expression comparison

Usage:
    python examples/demo_tools.py
"""

import asyncio
import sys
sys.path.insert(0, '.')

from src.tools import (
    ToolRegistry, ToolCategory,
    FederatedBLAST, FederatedEnrichment, FederatedExpression,
)
from src.tools.blast import BlastProgram
from src.tools.enrichment import EnrichmentType
from src.core.mpc_node import MPCHub


def print_section(title: str):
    """Print a section header."""
    print(f"\n{'='*60}")
    print(f"  {title}")
    print(f"{'='*60}\n")


async def demo_tool_registry():
    """Demonstrate the tool registry."""
    print_section("Tool Registry")

    registry = ToolRegistry()

    # Get summary
    summary = registry.get_tools_summary()
    print(f"Total registered tools: {summary['total_tools']}")
    print(f"\nTools by category:")
    for cat, count in sorted(summary['by_category'].items()):
        print(f"  - {cat}: {count}")

    print(f"\nTools by database:")
    for db, count in sorted(summary['by_database'].items()):
        print(f"  - {db}: {count}")

    # Find specific tools
    print("\nBLAST tools:")
    blast_tools = registry.find_tools(category=ToolCategory.BLAST)
    for tool in blast_tools:
        print(f"  - {tool.name} ({tool.database})")
        print(f"    {tool.description}")
        print(f"    Organisms: {', '.join(tool.organisms)}")

    print("\nEnrichment tools:")
    enrichment_tools = registry.find_tools(category=ToolCategory.ENRICHMENT)
    for tool in enrichment_tools:
        print(f"  - {tool.name} ({tool.database})")
        print(f"    {tool.description}")


async def demo_federated_blast():
    """Demonstrate federated BLAST search."""
    print_section("Federated BLAST Search")

    # Initialize
    hub = MPCHub()
    blast = FederatedBLAST(hub)

    # Show available databases
    print("Available BLAST databases:")
    for db_info in blast.get_available_databases():
        print(f"  - {db_info['database']}: {db_info['description']}")

    # Example sequence (DREB1A protein - first 100 aa)
    query_sequence = """MPPLPKPAVGSSSFRHTGNQLPQQQQETTSTNSDDKLLFVDPAVSDFTASEDSPTPTPTT
TTETAVAPAVDAAVYAAARAAGKKPRSRGKWVCEVREPNKKSRIWLGTFPTAEMAARAHDV
AALALRGRSACLNFADSAWRLGAAAAAAAAAPPAAAPVAPTPSSSS"""

    print(f"\nSearching with DREB1A-like sequence ({len(query_sequence)} aa)...")
    print("Running BLASTP across all databases...\n")

    # Run federated search
    results = await blast.search(
        query_sequence=query_sequence,
        program=BlastProgram.BLASTP,
        evalue_threshold=1e-10,
        max_hits_per_db=10,
    )

    # Display results
    print(f"Query ID: {results.query_id}")
    print(f"Databases queried: {len(results.databases_queried)}")
    print(f"Databases with hits: {len(results.databases_with_hits)}")
    print(f"Total hits: {results.total_hits}")
    print(f"Best E-value: {results.best_evalue:.2e}")

    print(f"\nTop hits across databases:")
    for i, hit in enumerate(results.top_hits[:10], 1):
        print(f"  {i}. {hit.subject_id} ({hit.database})")
        print(f"     {hit.subject_description}")
        print(f"     Identity: {hit.identity:.1f}%, E-value: {hit.evalue:.2e}, Score: {hit.bit_score}")

    # Find orthologs
    print("\n\nFinding orthologs by organism:")
    orthologs = await blast.find_orthologs(
        query_sequence=query_sequence,
        source_organism="Zea mays",
        evalue_threshold=1e-5,
    )

    for organism, hits in orthologs.items():
        print(f"\n  {organism}:")
        for hit in hits[:3]:
            print(f"    - {hit.subject_id}: {hit.identity:.1f}% identity")


async def demo_federated_enrichment():
    """Demonstrate federated enrichment analysis."""
    print_section("Federated GO Enrichment Analysis")

    # Initialize
    hub = MPCHub()
    enrichment = FederatedEnrichment(hub)

    # Show available tools
    print("Available enrichment tools:")
    for tool_info in enrichment.get_available_tools():
        print(f"  - {tool_info['name']} ({tool_info['database']})")
        print(f"    {tool_info['description']}")

    # Example gene list (stress response genes)
    gene_list = [
        "Zm00001eb001234",  # DREB1A
        "Zm00001eb005678",  # DREB1B
        "Zm00001eb009012",  # LEA protein
        "Zm00001eb003456",  # HSP70
        "Zm00001eb007890",  # Aquaporin
        "Glyma.01G010200",  # Soybean DREB
        "Glyma.03G123400",  # Soybean LEA
    ]

    print(f"\nAnalyzing {len(gene_list)} genes for GO enrichment...")
    print("Running enrichment across databases...\n")

    # Run GO enrichment
    results = await enrichment.analyze(
        gene_ids=gene_list,
        enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
        p_value_threshold=0.05,
    )

    # Display results
    print(f"Query ID: {results.query_id}")
    print(f"Enrichment type: {results.enrichment_type.value}")
    print(f"Databases queried: {len(results.databases_queried)}")
    print(f"Databases with results: {len(results.databases_with_results)}")
    print(f"Total enriched terms: {results.total_enriched_terms}")
    print(f"Terms in multiple databases: {results.terms_in_multiple_dbs}")

    print(f"\nTop enriched GO terms:")
    for i, term in enumerate(results.top_terms[:10], 1):
        print(f"  {i}. {term['term_id']}: {term['term_name']}")
        print(f"     P-value: {term['combined_p_value']:.4f}, "
              f"Databases: {term['num_databases']}, "
              f"Total genes: {term['total_genes']}")

    # Pathway enrichment
    print("\n\nRunning pathway enrichment...")
    pathway_results = await enrichment.analyze(
        gene_ids=gene_list,
        enrichment_type=EnrichmentType.PATHWAY,
        p_value_threshold=0.05,
    )

    print(f"\nTop enriched pathways:")
    for i, term in enumerate(pathway_results.top_terms[:5], 1):
        print(f"  {i}. {term['term_id']}: {term['term_name']}")
        print(f"     P-value: {term['combined_p_value']:.4f}")


async def demo_federated_expression():
    """Demonstrate federated expression analysis."""
    print_section("Federated Gene Expression Comparison")

    # Initialize
    hub = MPCHub()
    expression = FederatedExpression(hub)

    # Show available tools
    print("Available expression tools:")
    for tool_info in expression.get_available_tools():
        print(f"  - {tool_info['name']} ({tool_info['database']})")
        print(f"    {tool_info['description']}")

    # Example genes
    gene_list = [
        "Zm00001eb001234",
        "Zm00001eb005678",
        "Glyma.01G010200",
    ]

    print(f"\nComparing expression for {len(gene_list)} genes...")
    print("Querying expression databases...\n")

    # Get expression comparison
    results = await expression.compare(
        gene_ids=gene_list,
        conditions=["root", "leaf", "seed"],
        include_orthologs=False,
    )

    # Display results
    print(f"Query ID: {results.query_id}")
    print(f"Databases queried: {len(results.databases_queried)}")
    print(f"Databases with data: {len(results.databases_with_data)}")
    print(f"Genes found: {results.genes_found_total}")
    print(f"Genes in multiple DBs: {results.genes_in_multiple_dbs}")
    print(f"Common conditions: {', '.join(results.common_conditions)}")

    print(f"\nExpression profiles:")
    for gene_id, profiles in results.gene_profiles.items():
        print(f"\n  Gene: {gene_id}")
        for profile in profiles:
            print(f"    Database: {profile.database} ({profile.organism})")
            for cond, val in sorted(profile.values.items()):
                print(f"      {cond}: {val.value:.1f} {val.unit.value}")

    # Find coexpressed genes
    print("\n\nFinding coexpressed genes...")
    coexpr = await expression.find_coexpressed(
        gene_id="Zm00001eb001234",
        correlation_threshold=0.8,
    )

    for db, genes in coexpr.items():
        print(f"\n  {db}:")
        for gene, corr in genes[:3]:
            print(f"    - {gene}: r = {corr:.2f}")

    # Differential expression
    print("\n\nComputing differential expression (root vs leaf)...")
    diff_results = await expression.differential_expression(
        gene_ids=gene_list,
        condition1="root",
        condition2="leaf",
        fold_change_threshold=2.0,
    )

    for db, diff_genes in diff_results.items():
        if diff_genes:
            print(f"\n  {db} - differentially expressed genes:")
            for dg in diff_genes[:3]:
                direction = "up" if dg['log2_fold_change'] > 0 else "down"
                print(f"    - {dg['gene_id']}: log2FC = {dg['log2_fold_change']:.2f} ({direction})")


async def main():
    """Run all demonstrations."""
    print("\n" + "="*60)
    print("   AgBioData MPC - Federated Tools Demonstration")
    print("="*60)

    await demo_tool_registry()
    await demo_federated_blast()
    await demo_federated_enrichment()
    await demo_federated_expression()

    print_section("Summary")
    print("The federated tools framework enables:")
    print("  1. Running analysis tools across multiple databases")
    print("  2. Aggregating results while preserving privacy")
    print("  3. Cross-species comparisons via ortholog mapping")
    print("  4. Unified access to diverse bioinformatics resources")
    print("\nIn production:")
    print("  - Tools would make actual HTTP requests to database APIs")
    print("  - Results would include real biological data")
    print("  - Privacy modes would apply differential privacy")
    print("  - Authentication would control access to tools")


if __name__ == "__main__":
    asyncio.run(main())
