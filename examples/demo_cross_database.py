#!/usr/bin/env python3
"""
AgBioData MPC Cross-Database Matching Demo

This demo shows how the MPC system can match entities across databases
even when they use different identifier schemes, using:
1. ID scheme mappings (e.g., MaizeGDB v5 ↔ v3)
2. Ortholog mappings from resources like PANTHER

Run with: python -m examples.demo_cross_database
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.mpc_node import MPCHub
from src.core.entities import Gene, EntityType, Organism
from src.core.id_mapping import get_id_mapper, register_mapping


def print_header(title: str):
    print("\n" + "=" * 60)
    print(f"  {title}")
    print("=" * 60 + "\n")


def demo_exact_match_mode():
    """Show limitations of exact match mode."""
    print_header("Exact Match Mode (Default)")

    hub = MPCHub(use_canonical_ids=False)

    # Same genes, different ID schemes
    maize_genes = [
        Gene(identifier='Zm00001eb001000', source_database='MaizeGDB',
             organism=Organism.MAIZE, symbol='ZmDREB1'),
    ]
    gramene_genes = [
        Gene(identifier='GRMZM2G001000', source_database='Gramene',
             organism=Organism.MAIZE, symbol='ZmDREB1'),
    ]

    hub.ingest_database('MaizeGDB', maize_genes)
    hub.ingest_database('Gramene', gramene_genes)

    print("Both databases have the same gene (DREB1), but with different IDs:")
    print("  MaizeGDB: Zm00001eb001000")
    print("  Gramene:  GRMZM2G001000")
    print()

    size = hub.intersection_size('MaizeGDB', 'Gramene')
    print(f"Intersection size: {size}")
    print("(No match found because IDs are different)")


def demo_canonical_id_mode():
    """Show cross-database matching with canonical IDs."""
    print_header("Canonical ID Mode (Cross-Database Matching)")

    hub = MPCHub(use_canonical_ids=True)

    # Same data as before
    maize_genes = [
        Gene(identifier='Zm00001eb001000', source_database='MaizeGDB',
             organism=Organism.MAIZE, symbol='ZmDREB1'),
        Gene(identifier='Zm00001eb000010', source_database='MaizeGDB',
             organism=Organism.MAIZE, symbol='ZmBx1'),
    ]
    gramene_genes = [
        Gene(identifier='GRMZM2G001000', source_database='Gramene',
             organism=Organism.MAIZE, symbol='ZmDREB1'),
        Gene(identifier='GRMZM2G000010', source_database='Gramene',
             organism=Organism.MAIZE, symbol='ZmBx1'),
    ]

    hub.ingest_database('MaizeGDB', maize_genes)
    hub.ingest_database('Gramene', gramene_genes)

    print("Same data, but now using canonical ID mode:")
    print()

    size = hub.intersection_size('MaizeGDB', 'Gramene')
    print(f"Intersection size: {size}")

    shared = hub.find_shared_entities('MaizeGDB', 'Gramene')
    print("\nMatched entities:")
    for s in shared:
        print(f"  Gene: {s.get('matched_ids', {}).get('MaizeGDB', s['identifier'])}")
        print(f"    MaizeGDB ID: {s.get('matched_ids', {}).get('MaizeGDB', '?')}")
        print(f"    Gramene ID:  {s.get('matched_ids', {}).get('Gramene', '?')}")
        print()


def demo_cross_species_orthologs():
    """Show matching orthologs across species."""
    print_header("Cross-Species Ortholog Matching")

    hub = MPCHub(use_canonical_ids=True)

    # Genes from different species
    maize_genes = [
        Gene(identifier='Zm00001eb001000', source_database='MaizeGDB',
             organism=Organism.MAIZE, symbol='ZmDREB1',
             description='Drought response transcription factor'),
    ]
    soy_genes = [
        Gene(identifier='Glyma.01G000100', source_database='SoyBase',
             organism=Organism.SOYBEAN, symbol='GmDREB1',
             description='Drought response transcription factor'),
    ]
    wheat_genes = [
        Gene(identifier='TraesCS1A02G000100', source_database='GrainGenes',
             organism=Organism.WHEAT, symbol='TaDREB1-A',
             description='Drought response transcription factor'),
    ]

    hub.ingest_database('MaizeGDB', maize_genes)
    hub.ingest_database('SoyBase', soy_genes)
    hub.ingest_database('GrainGenes', wheat_genes)

    print("DREB1 is a drought-response gene family present in many species.")
    print("The ID mapper knows these are orthologs via PANTHER/Gramene mappings.")
    print()

    # Check pairwise
    pairs = [
        ('MaizeGDB', 'SoyBase'),
        ('MaizeGDB', 'GrainGenes'),
        ('SoyBase', 'GrainGenes'),
    ]

    for db1, db2 in pairs:
        size = hub.intersection_size(db1, db2)
        shared = hub.find_shared_entities(db1, db2)
        print(f"{db1} <-> {db2}: {size} shared ortholog(s)")
        if shared:
            for s in shared:
                ids = s.get('matched_ids', {})
                print(f"  {ids.get(db1, '?')} <-> {ids.get(db2, '?')}")


def demo_loading_panther():
    """Show how to load mappings from PANTHER."""
    print_header("Loading Mappings from PANTHER")

    print("To use PANTHER for ID mapping:")
    print()
    print("1. Download PANTHER data:")
    print("   wget http://data.pantherdb.org/ftp/sequence_classifications/current_release/RefGenomeOrthologs.tar.gz")
    print()
    print("2. Load into the ID mapper:")
    print("   from src.core.id_mapping import get_id_mapper")
    print("   mapper = get_id_mapper()")
    print("   mapper.load_panther_orthologs('RefGenomeOrthologs/Orthologs_PTHR*.tsv')")
    print()
    print("3. Create MPC Hub with canonical IDs:")
    print("   hub = MPCHub(use_canonical_ids=True)")
    print()
    print("The mapper also supports:")
    print("  - mapper.load_gramene_homologs()  # Gramene Compara data")
    print("  - mapper.load_mapping_file()      # Custom TSV/JSON mappings")

    # Show current mapper stats
    mapper = get_id_mapper()
    stats = mapper.get_statistics()
    print()
    print(f"Current mapper has {stats['canonical_groups']} ortholog groups")
    print(f"covering {stats['total_ids_mapped']} gene IDs")


def main():
    print_header("AgBioData MPC Cross-Database Matching Demo")

    print("This demo shows how the MPC system can find matching entities")
    print("across databases even when they use different identifier schemes.")

    demo_exact_match_mode()
    demo_canonical_id_mode()
    demo_cross_species_orthologs()
    demo_loading_panther()

    print_header("Summary")
    print("Key points:")
    print("1. Exact match mode requires identical identifiers")
    print("2. Canonical ID mode uses ID mappings (PANTHER, Gramene, etc.)")
    print("3. Cross-species orthologs can be matched via ortholog groups")
    print("4. Mappings can be loaded from standard resources or custom files")
    print()
    print("This enables queries like:")
    print('  "Find drought tolerance genes present in maize, soy, AND wheat databases"')
    print()


if __name__ == "__main__":
    main()
