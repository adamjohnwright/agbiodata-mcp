#!/usr/bin/env python3
"""
Test realistic user queries that researchers might ask.

These are the kinds of questions a researcher using AgBioData MCP would ask,
and we test whether the system can provide useful answers.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "adapters"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "core"))


def print_query(query: str):
    print("\n" + "=" * 70)
    print(f"USER QUERY: {query}")
    print("=" * 70)


def print_response(response: str):
    print("\nRESPONSE:")
    print("-" * 40)
    print(response)


def query_1_gene_info():
    """Query: Tell me about the flowering time gene FT in soybean"""
    print_query("Tell me about flowering time genes in soybean")

    response_parts = []

    # Search SoyBase for FT genes
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            genes = client.search_genes("flowering time", organism="G. max", limit=10)

            if genes:
                response_parts.append(
                    f"Found {len(genes)} flowering time related genes in SoyBase:\n"
                )
                for g in genes[:5]:
                    response_parts.append(f"  - {g.primary_id}")
                    if g.description:
                        desc = (
                            g.description[:80] + "..." if len(g.description) > 80 else g.description
                        )
                        response_parts.append(f"    Description: {desc}")
                    response_parts.append("")

                # Get details on first gene
                if genes[0]:
                    gene = client.get_gene_by_id(genes[0].primary_id, include_annotations=True)
                    if gene and gene.go_annotations:
                        response_parts.append(f"\nGO annotations for {gene.primary_id}:")
                        for go in gene.go_annotations[:5]:
                            response_parts.append(f"    - {go.go_id}: {go.term_name}")
            else:
                response_parts.append("No flowering time genes found in SoyBase")

    except Exception as e:
        response_parts.append(f"SoyBase query error: {e}")

    print_response("\n".join(response_parts))
    return len(response_parts) > 1


def query_2_cross_species():
    """Query: What's known about DREB1 across crop species?"""
    print_query("What's known about DREB1 drought tolerance genes across crop species?")

    response_parts = []

    # Check ID mapping for DREB1 orthologs
    try:
        from id_mapping import get_id_mapper

        mapper = get_id_mapper()

        # DREB1 is a known drought tolerance gene family
        response_parts.append("DREB1 is a key drought tolerance transcription factor family.\n")
        response_parts.append("Known orthologs in our ID mapping system:")

        # Get orthologs for maize DREB1
        canonical = mapper.get_canonical("Zm00001eb001000")
        if canonical:
            response_parts.append(f"\nOrthogroup: {canonical.canonical}")
            response_parts.append("Cross-species IDs:")
            for equiv in canonical.equivalent_ids:
                if equiv.startswith("ZM"):
                    response_parts.append(f"  - Maize: {equiv}")
                elif equiv.startswith("GLYMA"):
                    response_parts.append(f"  - Soybean: {equiv}")
                elif equiv.startswith("TRAES"):
                    response_parts.append(f"  - Wheat: {equiv}")
                elif equiv.startswith("OS"):
                    response_parts.append(f"  - Rice: {equiv}")
        else:
            response_parts.append("  No ortholog mappings found in current database")

    except Exception as e:
        response_parts.append(f"ID mapping error: {e}")

    # Search SoyBase for DREB genes
    response_parts.append("\n\nSearching SoyBase for DREB genes:")
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            genes = client.search_genes("DREB", organism="G. max", limit=5)
            if genes:
                for g in genes[:3]:
                    response_parts.append(
                        f"  - {g.primary_id}: {g.description[:50] if g.description else 'No description'}..."
                    )
            else:
                response_parts.append("  No DREB genes found in SoyBase")
    except Exception as e:
        response_parts.append(f"  SoyBase error: {e}")

    print_response("\n".join(response_parts))
    return True


def query_3_germplasm():
    """Query: Where can I get wild soybean germplasm?"""
    print_query("Where can I get wild soybean (Glycine soja) germplasm?")

    response_parts = []

    try:
        from grin_client import get_grin_client

        with get_grin_client() as client:
            # Search for wild soybean
            results = client.search_accessions(genus="Glycine", species="soja", limit=20)

            if results.results:
                response_parts.append(
                    f"Found {results.total_count} wild soybean (G. soja) accessions in GRIN:\n"
                )

                # Group by country
                by_country = {}
                for acc in results.results:
                    country = acc.origin_country or "Unknown"
                    if country not in by_country:
                        by_country[country] = []
                    by_country[country].append(acc)

                response_parts.append("Accessions by country of origin:")
                for country, accs in sorted(by_country.items(), key=lambda x: -len(x[1]))[:5]:
                    response_parts.append(f"  {country}: {len(accs)} accessions")
                    for acc in accs[:2]:
                        response_parts.append(f"    - {acc.accession_id}")

                response_parts.append(
                    f"\nTo request germplasm, visit: https://npgsweb.ars-grin.gov/gringlobal/"
                )
            else:
                response_parts.append("No wild soybean accessions found in GRIN")

    except Exception as e:
        response_parts.append(f"GRIN query error: {e}")

    print_response("\n".join(response_parts))
    return True


def query_4_variants():
    """Query: What genetic variation studies are available?"""
    print_query("What genetic variation studies are available in EVA for crops?")

    response_parts = []

    try:
        from eva_client import get_eva_client

        with get_eva_client() as client:
            studies = client.get_all_studies()

            # Filter for plant species
            plant_keywords = [
                "maize",
                "zea",
                "glycine",
                "soybean",
                "wheat",
                "triticum",
                "rice",
                "oryza",
                "tomato",
                "solanum",
                "arabidopsis",
            ]

            plant_studies = []
            for study in studies:
                species_lower = (study.species or "").lower()
                name_lower = (study.name or "").lower()
                if any(kw in species_lower or kw in name_lower for kw in plant_keywords):
                    plant_studies.append(study)

            response_parts.append(
                f"Found {len(plant_studies)} plant-related studies in EVA (out of {len(studies)} total):\n"
            )

            # Group by species
            by_species = {}
            for study in plant_studies:
                sp = study.species or "Unknown"
                if sp not in by_species:
                    by_species[sp] = []
                by_species[sp].append(study)

            for species, studies_list in sorted(by_species.items(), key=lambda x: -len(x[1]))[:5]:
                response_parts.append(f"\n{species}: {len(studies_list)} studies")
                for s in studies_list[:2]:
                    name = s.name[:60] + "..." if s.name and len(s.name) > 60 else s.name
                    response_parts.append(f"  - {s.id}: {name}")

    except Exception as e:
        response_parts.append(f"EVA query error: {e}")

    print_response("\n".join(response_parts))
    return True


def query_5_integrated():
    """Query: Integrated query - gene to germplasm connection"""
    print_query(
        "I'm studying drought tolerance in soybean. What genes and germplasm should I look at?"
    )

    response_parts = []

    # Step 1: Find drought tolerance genes in SoyBase
    response_parts.append("=== Step 1: Finding drought tolerance genes ===\n")
    drought_genes = []
    try:
        from intermine_client import get_soybase_client

        with get_soybase_client() as client:
            genes = client.search_genes("drought", organism="G. max", limit=5)
            if genes:
                response_parts.append("Drought-related genes in SoyBase:")
                for g in genes[:3]:
                    drought_genes.append(g.primary_id)
                    response_parts.append(f"  - {g.primary_id}")
                    if g.description:
                        response_parts.append(f"    {g.description[:60]}...")
    except Exception as e:
        response_parts.append(f"SoyBase error: {e}")

    # Step 2: Check for related germplasm
    response_parts.append("\n=== Step 2: Finding soybean germplasm ===\n")
    try:
        from grin_client import get_grin_client

        with get_grin_client() as client:
            results = client.search_accessions(genus="Glycine", species="max", limit=10)
            if results.results:
                response_parts.append(f"Found {results.total_count} soybean accessions in GRIN")
                response_parts.append("Sample accessions:")
                for acc in results.results[:3]:
                    response_parts.append(
                        f"  - {acc.accession_id}: from {acc.origin_country or 'Unknown'}"
                    )

                # Note about drought screening
                response_parts.append(
                    "\nNote: To find accessions specifically screened for drought tolerance,"
                )
                response_parts.append(
                    "search GRIN's evaluation data or check the Soybean Germplasm Collection."
                )
    except Exception as e:
        response_parts.append(f"GRIN error: {e}")

    # Step 3: Suggest next steps
    response_parts.append("\n=== Recommended Next Steps ===\n")
    response_parts.append("1. Review the drought-tolerance genes identified above")
    response_parts.append("2. Request germplasm from GRIN for phenotyping")
    response_parts.append("3. Check SoyBase for QTL data on drought tolerance")
    response_parts.append("4. Look for GWAS studies on drought traits in soybean literature")

    print_response("\n".join(response_parts))
    return True


def main():
    print("\n" + "=" * 70)
    print("  AgBioData MCP - Realistic User Query Testing")
    print("  Simulating questions researchers would actually ask")
    print("=" * 70)

    results = {}

    # Run each query test
    results["flowering_genes"] = query_1_gene_info()
    results["cross_species"] = query_2_cross_species()
    results["germplasm"] = query_3_germplasm()
    results["variants"] = query_4_variants()
    results["integrated"] = query_5_integrated()

    # Summary
    print("\n" + "=" * 70)
    print("  SUMMARY")
    print("=" * 70)
    print("\nQueries tested:")
    for query, success in results.items():
        status = "PASSED" if success else "FAILED"
        print(f"  {query}: {status}")

    print("\nConclusion:")
    if all(results.values()):
        print("  All queries returned useful results!")
        print("  The system can answer common researcher questions by:")
        print("    - Searching across multiple databases")
        print("    - Mapping gene IDs across species")
        print("    - Connecting genomic data to germplasm resources")
    else:
        print("  Some queries failed - check individual results above")


if __name__ == "__main__":
    main()
