"""
Sample data representing AgBioData member databases.

This module provides realistic sample data for demonstrating
the MPC system. Data is modeled after real AgBioData databases
but uses synthetic identifiers.

Databases simulated:
- MaizeGDB: Maize genes and variants
- SoyBase: Soybean genes
- Gramene: Multi-species comparative genomics
- GrainGenes: Wheat and other small grains
- CassavaBase: Cassava breeding data
- AnimalQTLdb: Animal QTL and association data
"""

from typing import List, Dict
from src.core.entities import (
    Entity, Gene, Variant, Accession, Phenotype,
    EntityType, Organism
)


def create_maizegdb_sample() -> List[Entity]:
    """
    Create sample MaizeGDB-like data.

    MaizeGDB contains maize genomic data including genes,
    variants, and functional annotations.
    """
    entities = []

    # Sample maize genes
    # Using realistic-looking gene IDs
    genes = [
        ("Zm00001eb000010", "ZmBx1", "DIMBOA biosynthesis", "1", 100000, 105000),
        ("Zm00001eb000020", "ZmBx2", "DIMBOA biosynthesis", "1", 110000, 115000),
        ("Zm00001eb000030", "ZmSh2", "Shrunken2, starch biosynthesis", "3", 200000, 210000),
        ("Zm00001eb000040", "ZmSu1", "Sugary1, starch debranching", "4", 300000, 308000),
        ("Zm00001eb000050", "ZmWx1", "Waxy1, amylose synthesis", "9", 400000, 412000),
        ("Zm00001eb000060", "ZmY1", "Yellow1, carotenoid biosynthesis", "6", 500000, 505000),
        ("Zm00001eb000070", "ZmVp1", "Viviparous1, ABA signaling", "3", 600000, 620000),
        ("Zm00001eb000080", "ZmAn1", "Anthocyaninless1", "3", 700000, 710000),
        ("Zm00001eb000090", "ZmBz1", "Bronze1, anthocyanin", "9", 800000, 805000),
        ("Zm00001eb000100", "ZmC1", "Colored1, anthocyanin regulation", "9", 850000, 855000),
        # Drought tolerance genes (shared across species)
        ("Zm00001eb001000", "ZmDREB1", "Drought response", "1", 1000000, 1002000),
        ("Zm00001eb001010", "ZmLEA3", "Late embryogenesis abundant", "2", 1100000, 1101500),
        ("Zm00001eb001020", "ZmNAC1", "NAC transcription factor", "5", 1200000, 1205000),
        ("Zm00001eb001030", "ZmP5CS", "Proline biosynthesis", "7", 1300000, 1308000),
        ("Zm00001eb001040", "ZmHSP70", "Heat shock protein", "8", 1400000, 1403000),
    ]

    for gene_id, symbol, desc, chrom, start, end in genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="MaizeGDB",
            organism=Organism.MAIZE,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
            start=start,
            end=end,
            strand="+",
            alternate_ids={f"GRMZM{gene_id[-6:]}"},  # Old ID format
        ))

    # Sample variants
    variants = [
        ("chr1:100500:A:G", "1", 100500, "A", "G", "Zm00001eb000010"),
        ("chr1:112000:C:T", "1", 112000, "C", "T", "Zm00001eb000020"),
        ("chr3:205000:G:A", "3", 205000, "G", "A", "Zm00001eb000030"),
        ("chr9:402500:T:C", "9", 402500, "T", "C", "Zm00001eb000050"),
    ]

    for var_id, chrom, pos, ref, alt, gene in variants:
        entities.append(Variant(
            identifier=var_id,
            source_database="MaizeGDB",
            organism=Organism.MAIZE,
            chromosome=chrom,
            position=pos,
            reference=ref,
            alternate=alt,
            gene_id=gene,
        ))

    return entities


def create_soybase_sample() -> List[Entity]:
    """
    Create sample SoyBase-like data.

    SoyBase contains soybean genomic and genetic data.
    """
    entities = []

    # Sample soybean genes
    genes = [
        ("Glyma.01G000100", "GmDREB1", "Drought response", "01", 50000, 52000),
        ("Glyma.01G000200", "GmLEA3", "Late embryogenesis abundant", "01", 60000, 61500),
        ("Glyma.02G000100", "GmNAC1", "NAC transcription factor", "02", 100000, 105000),
        ("Glyma.03G000100", "GmP5CS", "Proline biosynthesis", "03", 200000, 208000),
        ("Glyma.04G000100", "GmHSP70", "Heat shock protein", "04", 300000, 303000),
        ("Glyma.05G000100", "GmFAD2", "Fatty acid desaturase", "05", 400000, 405000),
        ("Glyma.06G000100", "GmPdh1", "Pod dehiscence", "06", 500000, 510000),
        ("Glyma.07G000100", "GmDt1", "Determinate stem", "07", 600000, 605000),
        ("Glyma.08G000100", "GmE1", "Flowering time", "08", 700000, 708000),
        ("Glyma.09G000100", "GmRhg1", "SCN resistance", "09", 800000, 815000),
    ]

    for gene_id, symbol, desc, chrom, start, end in genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="SoyBase",
            organism=Organism.SOYBEAN,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
            start=start,
            end=end,
        ))

    return entities


def create_gramene_sample() -> List[Entity]:
    """
    Create sample Gramene-like data.

    Gramene is a comparative genomics resource for plants.
    Contains genes from multiple species with orthology relationships.
    """
    entities = []

    # Gramene uses Ensembl-style IDs and contains genes from many species
    # Include maize genes (with Gramene IDs) and ortholog annotations

    # Maize genes (duplicated from MaizeGDB with Gramene IDs)
    maize_genes = [
        ("GRMZM2G000010", "Zm00001eb000010", "ZmBx1", Organism.MAIZE),
        ("GRMZM2G001000", "Zm00001eb001000", "ZmDREB1", Organism.MAIZE),
        ("GRMZM2G001010", "Zm00001eb001010", "ZmLEA3", Organism.MAIZE),
        ("GRMZM2G001020", "Zm00001eb001020", "ZmNAC1", Organism.MAIZE),
    ]

    for gramene_id, maize_id, symbol, organism in maize_genes:
        entities.append(Gene(
            identifier=gramene_id,
            source_database="Gramene",
            organism=organism,
            symbol=symbol,
            alternate_ids={maize_id},
        ))

    # Soybean genes
    soy_genes = [
        ("GLYMA01G000100", "Glyma.01G000100", "GmDREB1", Organism.SOYBEAN),
        ("GLYMA01G000200", "Glyma.01G000200", "GmLEA3", Organism.SOYBEAN),
    ]

    for gramene_id, soybase_id, symbol, organism in soy_genes:
        entities.append(Gene(
            identifier=gramene_id,
            source_database="Gramene",
            organism=organism,
            symbol=symbol,
            alternate_ids={soybase_id},
        ))

    # Rice genes (common orthologs)
    rice_genes = [
        ("OS01G0100100", "OsDREB1", "Drought response", "1"),
        ("OS02G0100100", "OsLEA3", "Late embryogenesis abundant", "2"),
        ("OS03G0100100", "OsNAC1", "NAC transcription factor", "3"),
    ]

    for gene_id, symbol, desc, chrom in rice_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="Gramene",
            organism=Organism.RICE,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
        ))

    # Wheat genes
    wheat_genes = [
        ("TraesCS1A02G000100", "TaDREB1-A", "Drought response", "1A"),
        ("TraesCS1B02G000100", "TaDREB1-B", "Drought response", "1B"),
        ("TraesCS1D02G000100", "TaDREB1-D", "Drought response", "1D"),
    ]

    for gene_id, symbol, desc, chrom in wheat_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="Gramene",
            organism=Organism.WHEAT,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
        ))

    return entities


def create_grainGenes_sample() -> List[Entity]:
    """
    Create sample GrainGenes-like data.

    GrainGenes focuses on wheat, barley, oats, and other small grains.
    """
    entities = []

    # Wheat genes
    wheat_genes = [
        ("TraesCS1A02G000100", "TaDREB1-A", "Drought response", "1A", 100000, 102000),
        ("TraesCS2A02G000100", "TaVrn1-A", "Vernalization", "2A", 200000, 210000),
        ("TraesCS3A02G000100", "TaPpd-A1", "Photoperiod response", "3A", 300000, 305000),
        ("TraesCS5A02G000100", "TaGW2-A", "Grain weight", "5A", 500000, 508000),
        ("TraesCS7A02G000100", "TaHSP70-A", "Heat shock protein", "7A", 700000, 703000),
    ]

    for gene_id, symbol, desc, chrom, start, end in wheat_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="GrainGenes",
            organism=Organism.WHEAT,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
            start=start,
            end=end,
        ))

    # Barley genes
    barley_genes = [
        ("HORVU1Hr1G000100", "HvDREB1", "Drought response", "1H"),
        ("HORVU2Hr1G000100", "HvVrn1", "Vernalization", "2H"),
    ]

    for gene_id, symbol, desc, chrom in barley_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="GrainGenes",
            organism=Organism.BARLEY,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
        ))

    return entities


def create_cassavabase_sample() -> List[Entity]:
    """
    Create sample CassavaBase-like data.

    CassavaBase is a breeding database with germplasm and phenotypes.
    """
    entities = []

    # Germplasm accessions
    accessions = [
        ("IITA-TMS-IBA000001", "TMS-I000001", "Nigeria"),
        ("IITA-TMS-IBA000002", "TMS-I000002", "Nigeria"),
        ("CIAT-CM0001", "CM 0001", "Colombia"),
        ("CIAT-CM0002", "CM 0002", "Colombia"),
        ("NaCRRI-NASE1", "NASE 1", "Uganda"),
        ("NaCRRI-NASE14", "NASE 14", "Uganda"),
    ]

    for acc_id, name, country in accessions:
        entities.append(Accession(
            identifier=acc_id,
            source_database="CassavaBase",
            organism=Organism.CASSAVA,
            name=name,
            country_of_origin=country,
        ))

    # Phenotype observations
    phenotypes = [
        ("PHENO001", "dry_matter_content", 35.5, "IITA-TMS-IBA000001"),
        ("PHENO002", "dry_matter_content", 32.1, "IITA-TMS-IBA000002"),
        ("PHENO003", "fresh_root_yield", 25.3, "IITA-TMS-IBA000001"),
        ("PHENO004", "fresh_root_yield", 28.7, "IITA-TMS-IBA000002"),
        ("PHENO005", "CMD_severity", 2.0, "IITA-TMS-IBA000001"),
        ("PHENO006", "CMD_severity", 3.5, "IITA-TMS-IBA000002"),
    ]

    for pheno_id, trait, value, accession in phenotypes:
        entities.append(Phenotype(
            identifier=pheno_id,
            source_database="CassavaBase",
            organism=Organism.CASSAVA,
            trait_name=trait,
            value=value,
            linked_entity_id=accession,
        ))

    return entities


def create_animalqtldb_sample() -> List[Entity]:
    """
    Create sample Animal QTLdb-like data.

    Animal QTLdb contains QTL and association data for livestock.
    """
    entities = []

    # Cattle QTL genes
    cattle_genes = [
        ("ENSBTAG00000000001", "DGAT1", "Milk fat synthesis", "14"),
        ("ENSBTAG00000000002", "GHR", "Growth hormone receptor", "20"),
        ("ENSBTAG00000000003", "MSTN", "Myostatin, muscle growth", "2"),
        ("ENSBTAG00000000004", "CAPN1", "Calpain 1, meat tenderness", "29"),
        ("ENSBTAG00000000005", "CAST", "Calpastatin, meat tenderness", "7"),
        ("ENSBTAG00000000006", "LEP", "Leptin, feed intake", "4"),
    ]

    for gene_id, symbol, desc, chrom in cattle_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="AnimalQTLdb",
            organism=Organism.CATTLE,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
        ))

    # Pig genes
    pig_genes = [
        ("ENSSSCG00000000001", "MC4R", "Feed intake regulation", "1"),
        ("ENSSSCG00000000002", "IGF2", "Growth, muscle mass", "2"),
        ("ENSSSCG00000000003", "PRKAG3", "Meat quality", "15"),
    ]

    for gene_id, symbol, desc, chrom in pig_genes:
        entities.append(Gene(
            identifier=gene_id,
            source_database="AnimalQTLdb",
            organism=Organism.PIG,
            symbol=symbol,
            description=desc,
            chromosome=chrom,
        ))

    return entities


def create_all_sample_data() -> Dict[str, List[Entity]]:
    """
    Create sample data for all simulated databases.

    Returns dict mapping database name to list of entities.
    """
    return {
        "MaizeGDB": create_maizegdb_sample(),
        "SoyBase": create_soybase_sample(),
        "Gramene": create_gramene_sample(),
        "GrainGenes": create_grainGenes_sample(),
        "CassavaBase": create_cassavabase_sample(),
        "AnimalQTLdb": create_animalqtldb_sample(),
    }


# Shared gene identifiers across databases (for testing intersection)
SHARED_GENES = {
    # DREB1 drought response gene family - present in multiple species/databases
    "DREB1": [
        ("MaizeGDB", "Zm00001eb001000"),
        ("SoyBase", "Glyma.01G000100"),
        ("Gramene", "GRMZM2G001000"),  # Cross-ref to maize
        ("Gramene", "GLYMA01G000100"),  # Cross-ref to soy
        ("Gramene", "OS01G0100100"),    # Rice
        ("GrainGenes", "TraesCS1A02G000100"),  # Wheat
    ],
    # LEA3 gene family
    "LEA3": [
        ("MaizeGDB", "Zm00001eb001010"),
        ("SoyBase", "Glyma.01G000200"),
        ("Gramene", "GRMZM2G001010"),
        ("Gramene", "GLYMA01G000200"),
    ],
    # NAC transcription factor
    "NAC1": [
        ("MaizeGDB", "Zm00001eb001020"),
        ("SoyBase", "Glyma.02G000100"),
        ("Gramene", "GRMZM2G001020"),
    ],
}
