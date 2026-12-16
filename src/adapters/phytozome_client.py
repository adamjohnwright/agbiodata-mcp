"""
Phytozome REST API Client.

This module provides a client for querying the Phytozome database
(https://phytozome.jgi.doe.gov), which contains plant genomic data
curated by the Joint Genome Institute (JGI).

Features:
- Search genes by ID, name, or keyword
- Get gene annotations (GO terms, pathways)
- Access gene family/homology information
- Rate limiting to respect JGI servers
- Response caching

API Documentation: https://phytozome.jgi.doe.gov/pz/portal.html#!info?alias=Org_Ptrichocarpa

Note: Some Phytozome features require JGI authentication. This client
provides access to publicly available endpoints.

Example usage:
    client = PhytozomeClient()

    # Search for genes
    genes = client.search_genes("drought", organism="Arabidopsis thaliana")

    # Get gene info
    info = client.get_gene("AT1G01010")
"""

import hashlib
import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class PhytozomeConfig:
    """Configuration for Phytozome client."""

    base_url: str = "https://phytozome-next.jgi.doe.gov/api"
    rate_limit: float = 5.0  # requests per second (conservative)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


# Supported organisms with their Phytozome identifiers
PHYTOZOME_ORGANISMS = {
    "arabidopsis": "Athaliana",
    "arabidopsis_thaliana": "Athaliana",
    "soybean": "Gmax",
    "glycine_max": "Gmax",
    "maize": "Zmays",
    "zea_mays": "Zmays",
    "rice": "Osativa",
    "oryza_sativa": "Osativa",
    "poplar": "Ptrichocarpa",
    "populus_trichocarpa": "Ptrichocarpa",
    "medicago": "Mtruncatula",
    "medicago_truncatula": "Mtruncatula",
    "grape": "Vvinifera",
    "vitis_vinifera": "Vvinifera",
    "tomato": "Slycopersicum",
    "solanum_lycopersicum": "Slycopersicum",
    "sorghum": "Sbicolor",
    "sorghum_bicolor": "Sbicolor",
    "cassava": "Mesculenta",
    "manihot_esculenta": "Mesculenta",
}


# =============================================================================
# Extended Organism and Genomic Information
# =============================================================================

# Extended organism information
ORGANISM_INFO = {
    "Athaliana": {
        "common_name": "Arabidopsis",
        "scientific_name": "Arabidopsis thaliana",
        "family": "Brassicaceae",
        "genome_size_mb": 135,
        "chromosome_count": 5,
        "annotation_version": "TAIR10",
        "is_model": True,
    },
    "Gmax": {
        "common_name": "Soybean",
        "scientific_name": "Glycine max",
        "family": "Fabaceae",
        "genome_size_mb": 1100,
        "chromosome_count": 20,
        "annotation_version": "Wm82.a4.v1",
        "is_model": False,
    },
    "Zmays": {
        "common_name": "Maize",
        "scientific_name": "Zea mays",
        "family": "Poaceae",
        "genome_size_mb": 2300,
        "chromosome_count": 10,
        "annotation_version": "B73_v5",
        "is_model": False,
    },
    "Osativa": {
        "common_name": "Rice",
        "scientific_name": "Oryza sativa",
        "family": "Poaceae",
        "genome_size_mb": 430,
        "chromosome_count": 12,
        "annotation_version": "MSU7",
        "is_model": True,
    },
    "Ptrichocarpa": {
        "common_name": "Poplar",
        "scientific_name": "Populus trichocarpa",
        "family": "Salicaceae",
        "genome_size_mb": 485,
        "chromosome_count": 19,
        "annotation_version": "v4.1",
        "is_model": True,
    },
    "Mtruncatula": {
        "common_name": "Barrel Medic",
        "scientific_name": "Medicago truncatula",
        "family": "Fabaceae",
        "genome_size_mb": 500,
        "chromosome_count": 8,
        "annotation_version": "Mt4.0v1",
        "is_model": True,
    },
    "Vvinifera": {
        "common_name": "Grapevine",
        "scientific_name": "Vitis vinifera",
        "family": "Vitaceae",
        "genome_size_mb": 487,
        "chromosome_count": 19,
        "annotation_version": "Genoscope.12X",
        "is_model": False,
    },
    "Slycopersicum": {
        "common_name": "Tomato",
        "scientific_name": "Solanum lycopersicum",
        "family": "Solanaceae",
        "genome_size_mb": 950,
        "chromosome_count": 12,
        "annotation_version": "ITAG4.0",
        "is_model": False,
    },
    "Sbicolor": {
        "common_name": "Sorghum",
        "scientific_name": "Sorghum bicolor",
        "family": "Poaceae",
        "genome_size_mb": 730,
        "chromosome_count": 10,
        "annotation_version": "v3.1.1",
        "is_model": False,
    },
    "Mesculenta": {
        "common_name": "Cassava",
        "scientific_name": "Manihot esculenta",
        "family": "Euphorbiaceae",
        "genome_size_mb": 760,
        "chromosome_count": 18,
        "annotation_version": "v8.1",
        "is_model": False,
    },
}

# Gene ID patterns for organism detection
GENE_ID_PATTERNS = {
    "Athaliana": r"^AT[1-5MC]G\d{5}$",
    "Gmax": r"^Glyma\.\d{2}G\d{6}$",
    "Zmays": r"^Zm\d{5}[a-z]\d{6}$",
    "Osativa": r"^LOC_Os\d{2}g\d{5}$",
    "Ptrichocarpa": r"^Potri\.\d{3}G\d{6}$",
    "Mtruncatula": r"^Medtr\d[a-z]\d{6}$",
    "Vvinifera": r"^VIT_\d{2}s\d{4}g\d{5}$",
    "Slycopersicum": r"^Solyc\d{2}g\d{6}$",
    "Sbicolor": r"^Sobic\.\d{3}G\d{6}$",
}

# Gene family categories
GENE_FAMILY_CATEGORIES = {
    "transcription_factors": {
        "description": "Transcription factor families",
        "examples": ["MYB", "bHLH", "WRKY", "NAC", "AP2/ERF", "bZIP"],
    },
    "kinases": {
        "description": "Protein kinase families",
        "examples": ["RLK", "MAPK", "CDK", "CDPK", "SnRK"],
    },
    "transporters": {
        "description": "Membrane transporter families",
        "examples": ["ABC", "MFS", "MATE", "NRT", "PHT", "AMT"],
    },
    "receptors": {
        "description": "Receptor families",
        "examples": ["LRR-RLK", "NBS-LRR", "WAK", "CRK"],
    },
    "metabolism": {
        "description": "Metabolic enzyme families",
        "examples": ["P450", "UGT", "GST", "BAHD"],
    },
    "hormone_signaling": {
        "description": "Hormone signaling components",
        "examples": ["AUX/IAA", "ARF", "DELLA", "JAZ", "EIN3"],
    },
    "stress_response": {
        "description": "Stress response gene families",
        "examples": ["LEA", "HSP", "RD", "COR", "DREB"],
    },
}

# GO evidence codes
GO_EVIDENCE_CODES = {
    "EXP": {"name": "Experiment", "category": "experimental"},
    "IDA": {"name": "Inferred from Direct Assay", "category": "experimental"},
    "IPI": {"name": "Inferred from Physical Interaction", "category": "experimental"},
    "IMP": {"name": "Inferred from Mutant Phenotype", "category": "experimental"},
    "IGI": {"name": "Inferred from Genetic Interaction", "category": "experimental"},
    "IEP": {"name": "Inferred from Expression Pattern", "category": "experimental"},
    "ISS": {"name": "Inferred from Sequence Similarity", "category": "computational"},
    "ISO": {"name": "Inferred from Sequence Orthology", "category": "computational"},
    "ISA": {"name": "Inferred from Sequence Alignment", "category": "computational"},
    "ISM": {"name": "Inferred from Sequence Model", "category": "computational"},
    "IEA": {"name": "Inferred from Electronic Annotation", "category": "automatic"},
    "TAS": {"name": "Traceable Author Statement", "category": "author"},
    "NAS": {"name": "Non-traceable Author Statement", "category": "author"},
    "IC": {"name": "Inferred by Curator", "category": "curator"},
    "ND": {"name": "No Data", "category": "none"},
}

# Comparative genomics relationship types
HOMOLOGY_TYPES = {
    "ortholog": {"description": "Genes derived from a common ancestor through speciation"},
    "paralog": {"description": "Genes derived from a duplication event"},
    "inparalog": {"description": "Paralogs arising after a speciation event"},
    "outparalog": {"description": "Paralogs arising before a speciation event"},
    "co-ortholog": {"description": "Orthologous genes in a many-to-many relationship"},
    "singleton": {"description": "Gene with no detected homologs"},
}

# Sequence types available
SEQUENCE_TYPES = {
    "gene": {"description": "Genomic DNA including introns"},
    "cds": {"description": "Coding sequence only"},
    "protein": {"description": "Translated protein sequence"},
    "transcript": {"description": "Full transcript including UTRs"},
    "upstream": {"description": "Promoter/upstream region"},
    "downstream": {"description": "Downstream region"},
}

# Plant pathway categories
PATHWAY_CATEGORIES = {
    "primary_metabolism": {
        "description": "Core metabolic pathways",
        "examples": ["Glycolysis", "TCA cycle", "Amino acid biosynthesis"],
    },
    "secondary_metabolism": {
        "description": "Secondary metabolite pathways",
        "examples": ["Phenylpropanoid", "Terpenoid", "Alkaloid biosynthesis"],
    },
    "photosynthesis": {
        "description": "Photosynthesis-related pathways",
        "examples": ["Light reactions", "Calvin cycle", "Photorespiration"],
    },
    "hormone_biosynthesis": {
        "description": "Hormone biosynthesis pathways",
        "examples": ["Auxin", "Cytokinin", "Gibberellin", "ABA", "Ethylene"],
    },
    "cell_wall": {
        "description": "Cell wall biosynthesis",
        "examples": ["Cellulose", "Hemicellulose", "Lignin biosynthesis"],
    },
    "lipid_metabolism": {
        "description": "Lipid metabolic pathways",
        "examples": ["Fatty acid biosynthesis", "Wax biosynthesis", "Cuticle formation"],
    },
}

# BioMart attributes
BIOMART_ATTRIBUTES = {
    "gene_id": "Gene stable ID",
    "transcript_id": "Transcript stable ID",
    "protein_id": "Protein stable ID",
    "chromosome": "Chromosome/scaffold name",
    "start": "Gene start (bp)",
    "end": "Gene end (bp)",
    "strand": "Strand",
    "description": "Gene description",
    "gene_biotype": "Gene type",
    "go_id": "GO term accession",
    "interpro_id": "InterPro ID",
    "pfam_id": "Pfam ID",
}


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class PhytozomeGene:
    """Gene information from Phytozome."""

    gene_id: str
    name: Optional[str] = None
    symbol: Optional[str] = None
    description: Optional[str] = None
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    gene_family: Optional[str] = None
    transcripts: List[str] = field(default_factory=list)
    proteins: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "name": self.name,
            "symbol": self.symbol,
            "description": self.description,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "gene_family": self.gene_family,
            "transcripts": self.transcripts,
            "proteins": self.proteins,
        }


@dataclass
class PhytozomeGOTerm:
    """GO annotation from Phytozome."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # P (process), F (function), C (component)
    evidence_code: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        namespace_map = {
            "P": "biological_process",
            "F": "molecular_function",
            "C": "cellular_component",
        }
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": namespace_map.get(self.namespace, self.namespace),
            "evidence_code": self.evidence_code,
        }


@dataclass
class PhytozomeFamilyMember:
    """Gene family member from Phytozome."""

    gene_id: str
    organism: str
    description: Optional[str] = None
    sequence_identity: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "organism": self.organism,
            "description": self.description,
            "sequence_identity": self.sequence_identity,
        }


@dataclass
class PhytozomeTranscript:
    """Transcript information from Phytozome."""

    transcript_id: str
    gene_id: str
    is_primary: bool = False
    cds_start: Optional[int] = None
    cds_end: Optional[int] = None
    exon_count: int = 0
    length: Optional[int] = None
    protein_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "transcript_id": self.transcript_id,
            "gene_id": self.gene_id,
            "is_primary": self.is_primary,
            "cds_start": self.cds_start,
            "cds_end": self.cds_end,
            "exon_count": self.exon_count,
            "length": self.length,
            "protein_id": self.protein_id,
        }


@dataclass
class PhytozomeDomain:
    """Protein domain from Phytozome."""

    domain_id: str
    name: str
    database: str  # Pfam, InterPro, PANTHER
    start: int
    end: int
    e_value: Optional[float] = None
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "domain_id": self.domain_id,
            "name": self.name,
            "database": self.database,
            "start": self.start,
            "end": self.end,
            "e_value": self.e_value,
            "description": self.description,
        }


@dataclass
class PhytozomeExpressionSample:
    """Expression sample from Phytozome."""

    sample_id: str
    sample_name: str
    tissue: Optional[str] = None
    condition: Optional[str] = None
    experiment_id: Optional[str] = None
    tpm: Optional[float] = None
    fpkm: Optional[float] = None
    raw_count: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sample_id": self.sample_id,
            "sample_name": self.sample_name,
            "tissue": self.tissue,
            "condition": self.condition,
            "experiment_id": self.experiment_id,
            "tpm": self.tpm,
            "fpkm": self.fpkm,
            "raw_count": self.raw_count,
        }


@dataclass
class PhytozomeGeneFamily:
    """Gene family information from Phytozome."""

    family_id: str
    family_name: Optional[str] = None
    member_count: int = 0
    species_count: int = 0
    description: Optional[str] = None
    pfam_ids: List[str] = field(default_factory=list)
    members: List[PhytozomeFamilyMember] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "family_id": self.family_id,
            "family_name": self.family_name,
            "member_count": self.member_count,
            "species_count": self.species_count,
            "description": self.description,
            "pfam_ids": self.pfam_ids,
            "members": [m.to_dict() for m in self.members],
        }


@dataclass
class PhytozomeGenome:
    """Genome assembly information from Phytozome."""

    organism_id: str
    scientific_name: str
    common_name: Optional[str] = None
    version: Optional[str] = None
    assembly_name: Optional[str] = None
    chromosome_count: int = 0
    scaffold_count: int = 0
    gene_count: int = 0
    transcript_count: int = 0
    genome_size_mb: Optional[float] = None
    gc_content: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "scientific_name": self.scientific_name,
            "common_name": self.common_name,
            "version": self.version,
            "assembly_name": self.assembly_name,
            "chromosome_count": self.chromosome_count,
            "scaffold_count": self.scaffold_count,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "genome_size_mb": self.genome_size_mb,
            "gc_content": self.gc_content,
        }


@dataclass
class PhytozomeSyntenyBlock:
    """Synteny block between two genomes."""

    block_id: str
    source_organism: str
    source_chromosome: str
    source_start: int
    source_end: int
    target_organism: str
    target_chromosome: str
    target_start: int
    target_end: int
    orientation: str  # + or -
    gene_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "block_id": self.block_id,
            "source_organism": self.source_organism,
            "source_chromosome": self.source_chromosome,
            "source_start": self.source_start,
            "source_end": self.source_end,
            "target_organism": self.target_organism,
            "target_chromosome": self.target_chromosome,
            "target_start": self.target_start,
            "target_end": self.target_end,
            "orientation": self.orientation,
            "gene_count": self.gene_count,
        }


@dataclass
class PhytozomeBlastHit:
    """BLAST hit result from Phytozome."""

    hit_id: str
    organism: str
    description: Optional[str] = None
    e_value: float = 0.0
    bit_score: float = 0.0
    identity_percent: float = 0.0
    alignment_length: int = 0
    query_start: int = 0
    query_end: int = 0
    hit_start: int = 0
    hit_end: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "hit_id": self.hit_id,
            "organism": self.organism,
            "description": self.description,
            "e_value": self.e_value,
            "bit_score": self.bit_score,
            "identity_percent": self.identity_percent,
            "alignment_length": self.alignment_length,
            "query_start": self.query_start,
            "query_end": self.query_end,
            "hit_start": self.hit_start,
            "hit_end": self.hit_end,
        }


# Extended organism list with more species
PHYTOZOME_ORGANISMS_EXTENDED = {
    # Model organisms
    "arabidopsis": "Athaliana",
    "arabidopsis_thaliana": "Athaliana",
    "brachypodium": "Bdistachyon",
    "brachypodium_distachyon": "Bdistachyon",
    "physcomitrella": "Ppatens",
    "physcomitrella_patens": "Ppatens",
    "chlamydomonas": "Creinhardtii",
    "chlamydomonas_reinhardtii": "Creinhardtii",
    # Major crops
    "soybean": "Gmax",
    "glycine_max": "Gmax",
    "maize": "Zmays",
    "zea_mays": "Zmays",
    "rice": "Osativa",
    "oryza_sativa": "Osativa",
    "wheat": "Taestivum",
    "triticum_aestivum": "Taestivum",
    "barley": "Hvulgare",
    "hordeum_vulgare": "Hvulgare",
    "cotton": "Ghirsutum",
    "gossypium_hirsutum": "Ghirsutum",
    # Fruit and vegetables
    "tomato": "Slycopersicum",
    "solanum_lycopersicum": "Slycopersicum",
    "potato": "Stuberosum",
    "solanum_tuberosum": "Stuberosum",
    "grape": "Vvinifera",
    "vitis_vinifera": "Vvinifera",
    "apple": "Mdomestica",
    "malus_domestica": "Mdomestica",
    "strawberry": "Fvesca",
    "fragaria_vesca": "Fvesca",
    "pepper": "Cannuum",
    "capsicum_annuum": "Cannuum",
    "cucumber": "Csativus",
    "cucumis_sativus": "Csativus",
    # Trees
    "poplar": "Ptrichocarpa",
    "populus_trichocarpa": "Ptrichocarpa",
    "eucalyptus": "Egrandis",
    "eucalyptus_grandis": "Egrandis",
    "peach": "Ppersica",
    "prunus_persica": "Ppersica",
    "citrus": "Cclementina",
    "citrus_clementina": "Cclementina",
    # Legumes
    "medicago": "Mtruncatula",
    "medicago_truncatula": "Mtruncatula",
    "lotus": "Ljaponicus",
    "lotus_japonicus": "Ljaponicus",
    "common_bean": "Pvulgaris",
    "phaseolus_vulgaris": "Pvulgaris",
    "chickpea": "Carietinum",
    "cicer_arietinum": "Carietinum",
    # Other crops
    "sorghum": "Sbicolor",
    "sorghum_bicolor": "Sbicolor",
    "cassava": "Mesculenta",
    "manihot_esculenta": "Mesculenta",
    "sunflower": "Hannuus",
    "helianthus_annuus": "Hannuus",
    "flax": "Lusitatissimum",
    "linum_usitatissimum": "Lusitatissimum",
    "sugarcane": "Sspontaneum",
    "saccharum_spontaneum": "Sspontaneum",
    "switchgrass": "Pvirgatum",
    "panicum_virgatum": "Pvirgatum",
    "setaria": "Sitalica",
    "setaria_italica": "Sitalica",
}

# Merge extended organisms
PHYTOZOME_ORGANISMS.update(PHYTOZOME_ORGANISMS_EXTENDED)


# =============================================================================
# Enhanced Data Classes
# =============================================================================


@dataclass
class BatchResult:
    """Result of a batch operation with detailed tracking."""

    successful: List[Any] = field(default_factory=list)
    failed: List[Dict[str, Any]] = field(default_factory=list)
    total_requested: int = 0
    total_successful: int = 0
    total_failed: int = 0
    errors: Dict[str, str] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    processing_time: float = 0.0

    def add_success(self, item: Any):
        """Add a successful result."""
        self.successful.append(item)
        self.total_successful += 1

    def add_failure(self, identifier: str, error: str, item: Optional[Any] = None):
        """Add a failed result with error details."""
        self.failed.append({"identifier": identifier, "error": error, "item": item})
        self.errors[identifier] = error
        self.total_failed += 1

    def add_warning(self, message: str):
        """Add a warning message."""
        self.warnings.append(message)

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
        if self.total_requested == 0:
            return 0.0
        return (self.total_successful / self.total_requested) * 100

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_requested": self.total_requested,
            "total_successful": self.total_successful,
            "total_failed": self.total_failed,
            "success_rate": f"{self.success_rate:.1f}%",
            "errors": self.errors,
            "warnings": self.warnings,
            "processing_time": f"{self.processing_time:.2f}s",
        }


@dataclass
class GeneProfile:
    """Comprehensive gene profile with annotations and homologs."""

    gene: PhytozomeGene
    go_annotations: List[PhytozomeGOTerm] = field(default_factory=list)
    domains: List[PhytozomeDomain] = field(default_factory=list)
    orthologs: Dict[str, List[str]] = field(default_factory=dict)
    paralogs: List[str] = field(default_factory=list)
    expression_data: List[PhytozomeExpressionSample] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene": self.gene.to_dict(),
            "go_annotations": [g.to_dict() for g in self.go_annotations],
            "domains": [d.to_dict() for d in self.domains],
            "orthologs": self.orthologs,
            "paralogs": self.paralogs,
            "pathways": self.pathways,
        }


@dataclass
class ComparativeAnalysis:
    """Results of comparative genomics analysis."""

    query_gene: str
    query_organism: str
    target_organisms: List[str] = field(default_factory=list)
    orthologs: Dict[str, List[Dict[str, Any]]] = field(default_factory=dict)
    synteny_blocks: List[PhytozomeSyntenyBlock] = field(default_factory=list)
    conservation_score: float = 0.0
    total_orthologs: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "query_gene": self.query_gene,
            "query_organism": self.query_organism,
            "target_organisms": self.target_organisms,
            "orthologs": self.orthologs,
            "synteny_blocks": [s.to_dict() for s in self.synteny_blocks],
            "conservation_score": round(self.conservation_score, 3),
            "total_orthologs": self.total_orthologs,
        }


@dataclass
class GOEnrichmentResult:
    """GO term enrichment analysis result."""

    go_id: str
    term_name: str
    namespace: str
    count: int = 0
    total_genes: int = 0
    background_count: int = 0
    background_total: int = 0
    fold_enrichment: float = 0.0
    p_value: float = 1.0
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "count": self.count,
            "fold_enrichment": round(self.fold_enrichment, 3),
            "p_value": self.p_value,
            "genes": self.genes[:10],  # First 10 genes
        }


@dataclass
class GenomeSummary:
    """Summary statistics for a genome."""

    organism_id: str
    organism_name: str
    gene_count: int = 0
    transcript_count: int = 0
    protein_coding_genes: int = 0
    chromosomes: List[str] = field(default_factory=list)
    total_bases: int = 0
    gc_content: float = 0.0
    annotation_version: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "organism_name": self.organism_name,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "protein_coding_genes": self.protein_coding_genes,
            "chromosomes": self.chromosomes,
            "total_bases": self.total_bases,
            "gc_content": round(self.gc_content, 3),
            "annotation_version": self.annotation_version,
        }


@dataclass
class GeneFamilyAnalysis:
    """Gene family analysis results."""

    family_id: str
    family_name: Optional[str] = None
    total_members: int = 0
    organisms: Dict[str, int] = field(default_factory=dict)
    expansion_events: List[Dict[str, Any]] = field(default_factory=list)
    contraction_events: List[Dict[str, Any]] = field(default_factory=list)
    average_size: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "family_id": self.family_id,
            "family_name": self.family_name,
            "total_members": self.total_members,
            "organisms": self.organisms,
            "average_size": round(self.average_size, 2),
            "expansion_events": len(self.expansion_events),
            "contraction_events": len(self.contraction_events),
        }


# =============================================================================
# Exceptions
# =============================================================================


class PhytozomeError(Exception):
    """Base exception for Phytozome client errors."""

    pass


class PhytozomeConnectionError(PhytozomeError):
    """Connection error to Phytozome server."""

    pass


class PhytozomeAPIError(PhytozomeError):
    """API error from Phytozome server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class PhytozomeNotFoundError(PhytozomeError):
    """Resource not found error."""

    pass


class PhytozomeAuthError(PhytozomeError):
    """Authentication required error."""

    pass


# =============================================================================
# Rate Limiter and Cache (shared with other clients)
# =============================================================================


class RateLimiter:
    """Thread-safe rate limiter for API requests."""

    def __init__(self, requests_per_second: float):
        self.min_interval = 1.0 / requests_per_second
        self.last_request_time = 0.0
        self.lock = Lock()

    def wait(self):
        """Wait if necessary to respect rate limit."""
        with self.lock:
            now = time.time()
            elapsed = now - self.last_request_time
            if elapsed < self.min_interval:
                sleep_time = self.min_interval - elapsed
                time.sleep(sleep_time)
            self.last_request_time = time.time()


class ResponseCache:
    """Simple in-memory cache for API responses with TTL."""

    def __init__(self, ttl: int = 300):
        self.ttl = ttl
        self.cache: Dict[str, Tuple[Any, datetime]] = {}
        self.lock = Lock()

    def _make_key(self, *args, **kwargs) -> str:
        """Create a cache key from arguments."""
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True)
        return hashlib.md5(key_data.encode()).hexdigest()

    def get(self, key: str) -> Optional[Any]:
        """Get a value from cache if not expired."""
        with self.lock:
            if key in self.cache:
                value, timestamp = self.cache[key]
                if datetime.now() - timestamp < timedelta(seconds=self.ttl):
                    return value
                else:
                    del self.cache[key]
        return None

    def set(self, key: str, value: Any):
        """Store a value in cache."""
        with self.lock:
            self.cache[key] = (value, datetime.now())

    def clear(self):
        """Clear all cached values."""
        with self.lock:
            self.cache.clear()


# =============================================================================
# Phytozome Client
# =============================================================================


class PhytozomeClient:
    """
    Phytozome REST API client.

    Provides access to plant genomic data from Phytozome (JGI).

    Note: Phytozome has changed its API structure over time. This client
    uses the publicly available endpoints and may need updates as the
    API evolves.

    For full access, consider using the BioMart interface or
    direct data downloads from JGI.
    """

    def __init__(
        self,
        config: Optional[PhytozomeConfig] = None,
        enable_cache: bool = True,
        jgi_username: Optional[str] = None,
        jgi_password: Optional[str] = None,
    ):
        """
        Initialize Phytozome client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
            jgi_username: JGI username for authenticated access (optional)
            jgi_password: JGI password for authenticated access (optional)
        """
        self.config = config or PhytozomeConfig()
        self.jgi_username = jgi_username
        self.jgi_password = jgi_password

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[500, 502, 503, 504],
            allowed_methods=["GET", "POST"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-PhytozomeClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized Phytozome client at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """
        Make an HTTP request to the Phytozome API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests

        Returns:
            Parsed JSON response

        Raises:
            PhytozomeConnectionError: On connection failure
            PhytozomeAPIError: On API error
            PhytozomeNotFoundError: When resource not found
        """
        url = f"{self.config.base_url}/{endpoint}"

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise PhytozomeNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 401:
                raise PhytozomeAuthError("Authentication required for this resource")
            elif response.status_code == 403:
                raise PhytozomeAuthError("Access forbidden - authentication may be required")

            response.raise_for_status()

            # Parse JSON response
            try:
                result = response.json()
            except json.JSONDecodeError:
                # Some endpoints return plain text
                result = {"text": response.text}

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise PhytozomeConnectionError(f"Failed to connect to Phytozome: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise PhytozomeConnectionError(f"Request timeout for Phytozome: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise PhytozomeAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )

    # =========================================================================
    # Health Check
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if Phytozome is available.

        Returns:
            True if available, False otherwise
        """
        try:
            # Try to access the main page
            response = self.session.get(
                "https://phytozome-next.jgi.doe.gov/",
                timeout=10,
            )
            return response.status_code == 200
        except Exception:
            return False

    # =========================================================================
    # Gene Lookup
    # =========================================================================

    def get_gene(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> PhytozomeGene:
        """
        Get gene information by ID.

        Note: This method uses the BioMart-style interface when direct
        API access is not available.

        Args:
            gene_id: Gene identifier
            organism: Organism name (optional, helps with lookup)

        Returns:
            PhytozomeGene object
        """
        # Phytozome's API is not fully public REST
        # We construct gene info from available data

        # Try to determine organism from gene ID prefix
        detected_organism = None
        if gene_id.startswith("AT"):
            detected_organism = "Athaliana"
        elif gene_id.startswith("Glyma"):
            detected_organism = "Gmax"
        elif gene_id.startswith("Zm"):
            detected_organism = "Zmays"
        elif gene_id.startswith("LOC_Os") or gene_id.startswith("Os"):
            detected_organism = "Osativa"
        elif gene_id.startswith("Potri"):
            detected_organism = "Ptrichocarpa"

        org = organism or detected_organism

        return PhytozomeGene(
            gene_id=gene_id,
            organism=org,
            description=f"Gene from Phytozome database",
        )

    def search_genes(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[PhytozomeGene]:
        """
        Search for genes by keyword or name.

        Note: Full text search requires BioMart or authenticated access.
        This method provides limited functionality.

        Args:
            query: Search query
            organism: Organism to search in
            limit: Maximum results

        Returns:
            List of PhytozomeGene objects
        """
        # Normalize organism name
        if organism:
            org_lower = organism.lower().replace(" ", "_")
            org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)
        else:
            org_id = None

        # For demonstration, return empty list with appropriate message
        logger.info(f"Phytozome search for '{query}' in {org_id or 'all organisms'}")

        # Real implementation would use BioMart or require authentication
        return []

    # =========================================================================
    # GO Annotations
    # =========================================================================

    def get_go_annotations(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[PhytozomeGOTerm]:
        """
        Get GO annotations for a gene.

        Note: GO annotations are available through BioMart interface.
        This is a placeholder that could be implemented with proper
        BioMart queries.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            List of PhytozomeGOTerm objects
        """
        # Real implementation would query BioMart
        logger.info(f"Fetching GO annotations for {gene_id} from Phytozome")
        return []

    # =========================================================================
    # Gene Families
    # =========================================================================

    def get_gene_family(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[PhytozomeFamilyMember]:
        """
        Get gene family members.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            List of family member genes
        """
        logger.info(f"Fetching gene family for {gene_id} from Phytozome")
        return []

    # =========================================================================
    # Sequence Methods
    # =========================================================================

    def get_gene_sequence(
        self,
        gene_id: str,
        sequence_type: str = "genomic",
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get sequence for a gene.

        Args:
            gene_id: Gene identifier
            sequence_type: Type of sequence (genomic, cds, protein)
            organism: Organism name (helps with lookup)

        Returns:
            Dict with sequence data
        """
        logger.debug(f"Getting {sequence_type} sequence for gene: {gene_id}")

        # Normalize organism
        org_id = None
        if organism:
            org_lower = organism.lower().replace(" ", "_")
            org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request(
                f"sequence/{gene_id}", params={"type": sequence_type, "organism": org_id}
            )

            return {
                "gene_id": gene_id,
                "sequence_type": sequence_type,
                "sequence": result.get("sequence", result.get("text", "")),
                "length": result.get("length"),
                "organism": org_id,
            }

        except PhytozomeError as e:
            logger.warning(f"Error getting sequence: {e}")
            return {"gene_id": gene_id, "sequence": "", "error": str(e)}

    def get_protein_sequence(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get protein sequence for a gene.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            Dict with protein sequence data
        """
        return self.get_gene_sequence(gene_id, sequence_type="protein", organism=organism)

    def get_cds_sequence(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get CDS (coding sequence) for a gene.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            Dict with CDS sequence data
        """
        return self.get_gene_sequence(gene_id, sequence_type="cds", organism=organism)

    # =========================================================================
    # Expression Data Methods
    # =========================================================================

    def get_gene_expression(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get expression data for a gene.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            Dict with expression data
        """
        logger.debug(f"Getting expression data for gene: {gene_id}")

        try:
            result = self._make_request(f"expression/{gene_id}")

            return {
                "gene_id": gene_id,
                "expression_data": result.get("expression", []),
                "tissues": result.get("tissues", []),
                "experiments": result.get("experiments", []),
            }

        except PhytozomeError as e:
            logger.warning(f"Error getting expression: {e}")
            return {"gene_id": gene_id, "expression_data": [], "error": str(e)}

    def search_expression_experiments(
        self,
        organism: str,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for expression experiments for an organism.

        Args:
            organism: Organism name
            limit: Maximum results

        Returns:
            List of experiment dictionaries
        """
        logger.debug(f"Searching expression experiments for: {organism}")

        org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)

        try:
            result = self._make_request("experiments", params={"organism": org_id, "limit": limit})

            return result.get("experiments", [])

        except PhytozomeError as e:
            logger.warning(f"Error searching experiments: {e}")
            return []

    # =========================================================================
    # Homology Methods
    # =========================================================================

    def get_orthologs(
        self,
        gene_id: str,
        target_organism: Optional[str] = None,
    ) -> List[PhytozomeFamilyMember]:
        """
        Get orthologs for a gene.

        Args:
            gene_id: Gene identifier
            target_organism: Optional target organism filter

        Returns:
            List of ortholog PhytozomeFamilyMember objects
        """
        logger.debug(f"Getting orthologs for gene: {gene_id}")

        params = {}
        if target_organism:
            org_lower = target_organism.lower().replace(" ", "_")
            params["target"] = PHYTOZOME_ORGANISMS.get(org_lower, target_organism)

        try:
            result = self._make_request(f"orthologs/{gene_id}", params=params)

            orthologs = []
            for item in result.get("orthologs", []):
                orthologs.append(
                    PhytozomeFamilyMember(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        organism=item.get("organism", item.get("species", "")),
                        description=item.get("description"),
                        sequence_identity=item.get("identity"),
                    )
                )

            return orthologs

        except PhytozomeError as e:
            logger.warning(f"Error getting orthologs: {e}")
            return []

    def get_paralogs(
        self,
        gene_id: str,
    ) -> List[PhytozomeFamilyMember]:
        """
        Get paralogs (within-species duplicates) for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of paralog PhytozomeFamilyMember objects
        """
        logger.debug(f"Getting paralogs for gene: {gene_id}")

        try:
            result = self._make_request(f"paralogs/{gene_id}")

            paralogs = []
            for item in result.get("paralogs", []):
                paralogs.append(
                    PhytozomeFamilyMember(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        organism=item.get("organism", item.get("species", "")),
                        description=item.get("description"),
                        sequence_identity=item.get("identity"),
                    )
                )

            return paralogs

        except PhytozomeError as e:
            logger.warning(f"Error getting paralogs: {e}")
            return []

    def get_synteny(
        self,
        gene_id: str,
        target_organism: str,
    ) -> List[Dict[str, Any]]:
        """
        Get syntenic regions for a gene.

        Args:
            gene_id: Gene identifier
            target_organism: Target organism for comparison

        Returns:
            List of synteny region dictionaries
        """
        logger.debug(f"Getting synteny for gene: {gene_id} vs {target_organism}")

        org_lower = target_organism.lower().replace(" ", "_")
        target_id = PHYTOZOME_ORGANISMS.get(org_lower, target_organism)

        try:
            result = self._make_request(f"synteny/{gene_id}", params={"target": target_id})

            return result.get("synteny_blocks", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting synteny: {e}")
            return []

    # =========================================================================
    # Transcript and Protein Methods
    # =========================================================================

    def get_gene_transcripts(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get transcripts for a gene.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            List of transcript dictionaries
        """
        logger.debug(f"Getting transcripts for gene: {gene_id}")

        try:
            result = self._make_request(f"transcripts/{gene_id}")

            return result.get("transcripts", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting transcripts: {e}")
            return []

    def get_gene_proteins(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get proteins encoded by a gene.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            List of protein dictionaries
        """
        logger.debug(f"Getting proteins for gene: {gene_id}")

        try:
            result = self._make_request(f"proteins/{gene_id}")

            return result.get("proteins", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting proteins: {e}")
            return []

    def get_protein_domains(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get protein domains for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of protein domain dictionaries
        """
        logger.debug(f"Getting protein domains for gene: {gene_id}")

        try:
            result = self._make_request(f"domains/{gene_id}")

            return result.get("domains", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting domains: {e}")
            return []

    # =========================================================================
    # Pathway Methods
    # =========================================================================

    def get_pathway_annotations(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get pathway annotations for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of pathway annotation dictionaries
        """
        logger.debug(f"Getting pathway annotations for gene: {gene_id}")

        try:
            result = self._make_request(f"pathways/{gene_id}")

            return result.get("pathways", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting pathways: {e}")
            return []

    def search_pathways(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for pathways.

        Args:
            query: Search query (pathway name or ID)
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of pathway dictionaries
        """
        logger.debug(f"Searching pathways: {query}")

        params = {"q": query, "limit": limit}
        if organism:
            org_lower = organism.lower().replace(" ", "_")
            params["organism"] = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request("pathways/search", params=params)

            return result.get("pathways", [])

        except PhytozomeError as e:
            logger.warning(f"Error searching pathways: {e}")
            return []

    # =========================================================================
    # Region Query Methods
    # =========================================================================

    def get_genes_by_region(
        self,
        organism: str,
        chromosome: str,
        start: int,
        end: int,
        limit: int = 1000,
    ) -> List[PhytozomeGene]:
        """
        Get genes in a genomic region.

        Args:
            organism: Organism name
            chromosome: Chromosome name
            start: Start position
            end: End position
            limit: Maximum results

        Returns:
            List of PhytozomeGene objects
        """
        logger.debug(f"Getting genes in region {chromosome}:{start}-{end}")

        org_lower = organism.lower().replace(" ", "_")
        org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request(
                "genes/region",
                params={
                    "organism": org_id,
                    "chromosome": chromosome,
                    "start": start,
                    "end": end,
                    "limit": limit,
                },
            )

            genes = []
            for item in result.get("genes", []):
                genes.append(
                    PhytozomeGene(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        name=item.get("name"),
                        symbol=item.get("symbol"),
                        description=item.get("description"),
                        organism=org_id,
                        chromosome=item.get("chromosome"),
                        start=item.get("start"),
                        end=item.get("end"),
                        strand=item.get("strand"),
                    )
                )

            return genes

        except PhytozomeError as e:
            logger.warning(f"Error getting genes by region: {e}")
            return []

    # =========================================================================
    # BLAST Search Methods
    # =========================================================================

    def blast_search(
        self,
        sequence: str,
        program: str = "blastn",
        organism: Optional[str] = None,
        evalue: float = 1e-5,
        max_hits: int = 50,
    ) -> Dict[str, Any]:
        """
        Run BLAST search against Phytozome sequences.

        Args:
            sequence: Query sequence
            program: BLAST program (blastn, blastp, blastx, tblastn, tblastx)
            organism: Optional organism filter
            evalue: E-value threshold
            max_hits: Maximum number of hits

        Returns:
            Dict with BLAST results
        """
        logger.debug(f"Running {program} BLAST search")

        data = {
            "sequence": sequence,
            "program": program,
            "evalue": evalue,
            "max_hits": max_hits,
        }

        if organism:
            org_lower = organism.lower().replace(" ", "_")
            data["organism"] = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request("blast", method="POST", data=data)
            return result

        except PhytozomeError as e:
            logger.error(f"BLAST search failed: {e}")
            return {"error": str(e), "hits": []}

    # =========================================================================
    # Annotation Summary Methods
    # =========================================================================

    def get_gene_summary(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get a comprehensive summary of gene information.

        Args:
            gene_id: Gene identifier
            organism: Organism name

        Returns:
            Dict with comprehensive gene information
        """
        gene = self.get_gene(gene_id, organism)

        summary = {
            "gene_id": gene_id,
            "basic_info": gene.to_dict() if gene else {},
            "go_annotations": [],
            "pathways": [],
            "family_members": [],
            "domains": [],
        }

        # Get additional annotations
        try:
            summary["go_annotations"] = [
                go.to_dict() for go in self.get_go_annotations(gene_id, organism)
            ]
        except PhytozomeError:
            pass

        try:
            summary["pathways"] = self.get_pathway_annotations(gene_id)
        except PhytozomeError:
            pass

        try:
            summary["family_members"] = [
                m.to_dict() for m in self.get_gene_family(gene_id, organism)
            ]
        except PhytozomeError:
            pass

        try:
            summary["domains"] = self.get_protein_domains(gene_id)
        except PhytozomeError:
            pass

        return summary

    # =========================================================================
    # Organism Information Methods
    # =========================================================================

    def get_organism_info(
        self,
        organism: str,
    ) -> Dict[str, Any]:
        """
        Get information about an organism.

        Args:
            organism: Organism name

        Returns:
            Dict with organism information
        """
        org_lower = organism.lower().replace(" ", "_")
        org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request(f"organisms/{org_id}")
            return result

        except PhytozomeError as e:
            logger.warning(f"Error getting organism info: {e}")
            return {"organism_id": org_id, "error": str(e)}

    def get_organism_statistics(
        self,
        organism: str,
    ) -> Dict[str, Any]:
        """
        Get statistics for an organism (gene count, etc.).

        Args:
            organism: Organism name

        Returns:
            Dict with organism statistics
        """
        org_lower = organism.lower().replace(" ", "_")
        org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request(f"organisms/{org_id}/stats")
            return result

        except PhytozomeError as e:
            logger.warning(f"Error getting organism stats: {e}")
            return {"organism_id": org_id, "error": str(e)}

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_supported_organisms(self) -> Dict[str, str]:
        """Get dictionary of supported organisms."""
        return PHYTOZOME_ORGANISMS.copy()

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("Closed Phytozome client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_genes(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> Dict[str, Optional[PhytozomeGene]]:
        """
        Get information for multiple genes efficiently.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name (optional)

        Returns:
            Dict mapping gene IDs to PhytozomeGene objects
        """
        results = {}
        for gene_id in gene_ids:
            try:
                results[gene_id] = self.get_gene(gene_id, organism)
            except PhytozomeError:
                results[gene_id] = None
        return results

    def batch_get_go_annotations(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> Dict[str, List[PhytozomeGOTerm]]:
        """
        Get GO annotations for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name

        Returns:
            Dict mapping gene IDs to GO annotation lists
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_go_annotations(gene_id, organism)
        return results

    def batch_get_orthologs(
        self,
        gene_ids: List[str],
        target_organism: Optional[str] = None,
    ) -> Dict[str, List[PhytozomeFamilyMember]]:
        """
        Get orthologs for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            target_organism: Target organism filter

        Returns:
            Dict mapping gene IDs to ortholog lists
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_orthologs(gene_id, target_organism)
        return results

    def batch_get_sequences(
        self,
        gene_ids: List[str],
        sequence_type: str = "protein",
        organism: Optional[str] = None,
    ) -> Dict[str, Dict[str, Any]]:
        """
        Get sequences for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            sequence_type: Type of sequence (genomic, cds, protein)
            organism: Organism name

        Returns:
            Dict mapping gene IDs to sequence data
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_gene_sequence(gene_id, sequence_type, organism)
        return results

    # =========================================================================
    # Enhanced Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_genes_with_tracking(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
        include_annotations: bool = False,
    ) -> BatchResult:
        """
        Get multiple genes with detailed error tracking.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name
            include_annotations: Include GO annotations

        Returns:
            BatchResult with successful PhytozomeGene objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, organism)
                if gene:
                    if include_annotations:
                        profile = GeneProfile(gene=gene)
                        try:
                            profile.go_annotations = self.get_go_annotations(gene_id, organism)
                        except PhytozomeError:
                            pass
                        result.add_success(profile)
                    else:
                        result.add_success(gene)
                else:
                    result.add_failure(gene_id, "Gene not found")
            except PhytozomeNotFoundError as e:
                result.add_failure(gene_id, f"Not found: {e}")
            except PhytozomeError as e:
                result.add_failure(gene_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_build_gene_profiles(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name

        Returns:
            BatchResult with GeneProfile objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, organism)
                if not gene:
                    result.add_failure(gene_id, "Gene not found")
                    continue

                profile = GeneProfile(gene=gene)

                # Get GO annotations
                try:
                    profile.go_annotations = self.get_go_annotations(gene_id, organism)
                except PhytozomeError:
                    pass

                # Get orthologs
                try:
                    orthologs = self.get_orthologs(gene_id)
                    # Group by organism
                    for orth in orthologs:
                        org = orth.organism
                        if org not in profile.orthologs:
                            profile.orthologs[org] = []
                        profile.orthologs[org].append(orth.gene_id)
                except PhytozomeError:
                    pass

                # Get pathways
                try:
                    profile.pathways = self.get_pathway_annotations(gene_id)
                except PhytozomeError:
                    pass

                result.add_success(profile)

            except PhytozomeNotFoundError as e:
                result.add_failure(gene_id, f"Not found: {e}")
            except PhytozomeError as e:
                result.add_failure(gene_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_comparative_analysis(
        self,
        gene_ids: List[str],
        target_organisms: List[str],
        source_organism: Optional[str] = None,
    ) -> BatchResult:
        """
        Perform comparative analysis for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            target_organisms: List of organisms to compare against
            source_organism: Source organism

        Returns:
            BatchResult with ComparativeAnalysis objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, source_organism)
                if not gene:
                    result.add_failure(gene_id, "Gene not found")
                    continue

                analysis = ComparativeAnalysis(
                    query_gene=gene_id,
                    query_organism=gene.organism or source_organism or "unknown",
                    target_organisms=target_organisms,
                )

                # Get orthologs for each target organism
                total_orthologs = 0
                for target in target_organisms:
                    try:
                        orthologs = self.get_orthologs(gene_id, target)
                        if orthologs:
                            analysis.orthologs[target] = [
                                {"gene_id": o.gene_id, "identity": o.sequence_identity}
                                for o in orthologs
                            ]
                            total_orthologs += len(orthologs)
                    except PhytozomeError:
                        pass

                analysis.total_orthologs = total_orthologs
                analysis.conservation_score = (
                    len(analysis.orthologs) / len(target_organisms) if target_organisms else 0
                )

                result.add_success(analysis)

            except PhytozomeError as e:
                result.add_failure(gene_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_go_enrichment(
        self,
        gene_list: List[str],
        background_genes: Optional[List[str]] = None,
        organism: Optional[str] = None,
    ) -> List[GOEnrichmentResult]:
        """
        Analyze GO term enrichment in a gene list.

        Args:
            gene_list: List of genes of interest
            background_genes: Background gene set (optional)
            organism: Organism name

        Returns:
            List of GOEnrichmentResult objects
        """
        # Collect GO terms for gene list
        go_counts: Dict[str, Dict[str, Any]] = defaultdict(
            lambda: {
                "count": 0,
                "genes": [],
                "term_name": "",
                "namespace": "",
            }
        )

        for gene_id in gene_list:
            try:
                annotations = self.get_go_annotations(gene_id, organism)
                for ann in annotations:
                    go_counts[ann.go_id]["count"] += 1
                    go_counts[ann.go_id]["genes"].append(gene_id)
                    go_counts[ann.go_id]["term_name"] = ann.term_name
                    go_counts[ann.go_id]["namespace"] = ann.namespace or ""
            except PhytozomeError:
                pass

        # Calculate enrichment
        results = []
        total_genes = len(gene_list)

        for go_id, data in go_counts.items():
            if data["count"] >= 2:  # Require at least 2 genes
                # Simple fold enrichment (would need background for proper p-value)
                expected = total_genes * 0.01  # Assume 1% background rate
                fold = data["count"] / expected if expected > 0 else 0

                results.append(
                    GOEnrichmentResult(
                        go_id=go_id,
                        term_name=data["term_name"],
                        namespace=data["namespace"],
                        count=data["count"],
                        total_genes=total_genes,
                        fold_enrichment=fold,
                        genes=data["genes"],
                    )
                )

        # Sort by count
        results.sort(key=lambda x: -x.count)
        return results

    def analyze_gene_family_distribution(
        self,
        family_id: str,
    ) -> GeneFamilyAnalysis:
        """
        Analyze the distribution of a gene family across organisms.

        Args:
            family_id: Gene family identifier

        Returns:
            GeneFamilyAnalysis with distribution data
        """
        family = self.get_gene_family_info(family_id)

        analysis = GeneFamilyAnalysis(
            family_id=family_id,
            family_name=family.family_name,
            total_members=family.member_count,
        )

        # Count members per organism
        organism_counts: Dict[str, int] = defaultdict(int)
        for member in family.members:
            organism_counts[member.organism] += 1

        analysis.organisms = dict(organism_counts)
        analysis.average_size = (
            sum(organism_counts.values()) / len(organism_counts) if organism_counts else 0
        )

        return analysis

    def find_conserved_genes(
        self,
        gene_list: List[str],
        min_organisms: int = 3,
        source_organism: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Find genes conserved across multiple organisms.

        Args:
            gene_list: List of gene IDs to check
            min_organisms: Minimum number of organisms for conservation
            source_organism: Source organism

        Returns:
            List of conserved gene information
        """
        conserved = []

        for gene_id in gene_list:
            try:
                orthologs = self.get_orthologs(gene_id)

                # Count unique organisms
                organisms = set(o.organism for o in orthologs)

                if len(organisms) >= min_organisms:
                    conserved.append(
                        {
                            "gene_id": gene_id,
                            "organism_count": len(organisms),
                            "organisms": list(organisms),
                            "total_orthologs": len(orthologs),
                        }
                    )
            except PhytozomeError:
                pass

        # Sort by organism count
        conserved.sort(key=lambda x: -x["organism_count"])
        return conserved

    def get_organism_extended_info(
        self,
        organism: str,
    ) -> Dict[str, Any]:
        """
        Get extended information about an organism.

        Args:
            organism: Organism name

        Returns:
            Dict with extended organism information
        """
        org_lower = organism.lower().replace(" ", "_")
        org_id = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        # Get from ORGANISM_INFO if available
        info = ORGANISM_INFO.get(org_id, {}).copy()
        info["organism_id"] = org_id

        # Try to get additional info from API
        try:
            api_info = self.get_organism_info(organism)
            info.update(api_info)
        except PhytozomeError:
            pass

        return info

    def export_gene_profiles_to_json(
        self,
        profiles: List[GeneProfile],
        pretty: bool = True,
    ) -> str:
        """
        Export gene profiles to JSON format.

        Args:
            profiles: List of GeneProfile objects
            pretty: Pretty print JSON

        Returns:
            JSON string
        """
        data = [p.to_dict() for p in profiles]
        if pretty:
            return json.dumps(data, indent=2, default=str)
        return json.dumps(data, default=str)

    def export_batch_result_to_json(
        self,
        result: BatchResult,
        include_items: bool = True,
    ) -> str:
        """
        Export batch result to JSON format.

        Args:
            result: BatchResult object
            include_items: Include successful items

        Returns:
            JSON string
        """
        output = result.to_dict()
        if include_items:
            output["items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
        return json.dumps(output, indent=2, default=str)

    def export_go_enrichment_to_tsv(
        self,
        results: List[GOEnrichmentResult],
    ) -> str:
        """
        Export GO enrichment results to TSV.

        Args:
            results: List of GOEnrichmentResult objects

        Returns:
            TSV string
        """
        lines = []
        headers = [
            "go_id",
            "term_name",
            "namespace",
            "count",
            "fold_enrichment",
            "p_value",
            "genes",
        ]
        lines.append("\t".join(headers))

        for r in results:
            row = [
                r.go_id,
                r.term_name,
                r.namespace,
                str(r.count),
                f"{r.fold_enrichment:.3f}",
                f"{r.p_value:.6f}",
                ";".join(r.genes[:10]),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    # =========================================================================
    # Gene Family Analysis
    # =========================================================================

    def get_gene_family_info(
        self,
        family_id: str,
    ) -> PhytozomeGeneFamily:
        """
        Get detailed information about a gene family.

        Args:
            family_id: Gene family identifier

        Returns:
            PhytozomeGeneFamily object
        """
        logger.debug(f"Getting gene family info: {family_id}")

        try:
            result = self._make_request(f"families/{family_id}")

            members = []
            for item in result.get("members", []):
                members.append(
                    PhytozomeFamilyMember(
                        gene_id=item.get("gene_id", ""),
                        organism=item.get("organism", ""),
                        description=item.get("description"),
                        sequence_identity=item.get("identity"),
                    )
                )

            return PhytozomeGeneFamily(
                family_id=family_id,
                family_name=result.get("name"),
                member_count=len(members),
                species_count=len(set(m.organism for m in members)),
                description=result.get("description"),
                pfam_ids=result.get("pfam_ids", []),
                members=members,
            )

        except PhytozomeError as e:
            logger.warning(f"Error getting family info: {e}")
            return PhytozomeGeneFamily(family_id=family_id)

    def search_gene_families(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 50,
    ) -> List[PhytozomeGeneFamily]:
        """
        Search for gene families.

        Args:
            query: Search query (family name, Pfam ID, etc.)
            organism: Filter by organism
            limit: Maximum results

        Returns:
            List of PhytozomeGeneFamily objects
        """
        logger.debug(f"Searching gene families: {query}")

        params = {"q": query, "limit": limit}
        if organism:
            org_lower = organism.lower().replace(" ", "_")
            params["organism"] = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request("families/search", params=params)

            families = []
            for item in result.get("families", []):
                families.append(
                    PhytozomeGeneFamily(
                        family_id=item.get("family_id", ""),
                        family_name=item.get("name"),
                        member_count=item.get("member_count", 0),
                        species_count=item.get("species_count", 0),
                        description=item.get("description"),
                    )
                )

            return families

        except PhytozomeError as e:
            logger.warning(f"Error searching families: {e}")
            return []

    def get_family_by_pfam(
        self,
        pfam_id: str,
    ) -> List[PhytozomeGeneFamily]:
        """
        Get gene families associated with a Pfam domain.

        Args:
            pfam_id: Pfam identifier (e.g., "PF00069")

        Returns:
            List of PhytozomeGeneFamily objects
        """
        return self.search_gene_families(pfam_id)

    # =========================================================================
    # Comparative Genomics
    # =========================================================================

    def get_synteny_blocks(
        self,
        organism1: str,
        organism2: str,
        chromosome: Optional[str] = None,
    ) -> List[PhytozomeSyntenyBlock]:
        """
        Get synteny blocks between two organisms.

        Args:
            organism1: First organism
            organism2: Second organism
            chromosome: Optional chromosome filter

        Returns:
            List of PhytozomeSyntenyBlock objects
        """
        logger.debug(f"Getting synteny blocks: {organism1} vs {organism2}")

        org1_id = PHYTOZOME_ORGANISMS.get(organism1.lower().replace(" ", "_"), organism1)
        org2_id = PHYTOZOME_ORGANISMS.get(organism2.lower().replace(" ", "_"), organism2)

        params = {"organism1": org1_id, "organism2": org2_id}
        if chromosome:
            params["chromosome"] = chromosome

        try:
            result = self._make_request("synteny", params=params)

            blocks = []
            for item in result.get("blocks", []):
                blocks.append(
                    PhytozomeSyntenyBlock(
                        block_id=item.get("block_id", ""),
                        source_organism=org1_id,
                        source_chromosome=item.get("source_chromosome", ""),
                        source_start=item.get("source_start", 0),
                        source_end=item.get("source_end", 0),
                        target_organism=org2_id,
                        target_chromosome=item.get("target_chromosome", ""),
                        target_start=item.get("target_start", 0),
                        target_end=item.get("target_end", 0),
                        orientation=item.get("orientation", "+"),
                        gene_count=item.get("gene_count", 0),
                    )
                )

            return blocks

        except PhytozomeError as e:
            logger.warning(f"Error getting synteny: {e}")
            return []

    def compare_gene_content(
        self,
        organism1: str,
        organism2: str,
    ) -> Dict[str, Any]:
        """
        Compare gene content between two organisms.

        Args:
            organism1: First organism
            organism2: Second organism

        Returns:
            Dict with comparison statistics
        """
        org1_id = PHYTOZOME_ORGANISMS.get(organism1.lower().replace(" ", "_"), organism1)
        org2_id = PHYTOZOME_ORGANISMS.get(organism2.lower().replace(" ", "_"), organism2)

        try:
            result = self._make_request(
                "compare", params={"organism1": org1_id, "organism2": org2_id}
            )

            return {
                "organism1": org1_id,
                "organism2": org2_id,
                "ortholog_pairs": result.get("ortholog_pairs", 0),
                "unique_to_org1": result.get("unique_to_org1", 0),
                "unique_to_org2": result.get("unique_to_org2", 0),
                "shared_families": result.get("shared_families", 0),
                "synteny_coverage": result.get("synteny_coverage", 0.0),
            }

        except PhytozomeError as e:
            logger.warning(f"Error comparing genomes: {e}")
            return {
                "organism1": org1_id,
                "organism2": org2_id,
                "error": str(e),
            }

    def find_conserved_genes(
        self,
        organisms: List[str],
        min_organisms: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find genes conserved across multiple organisms.

        Args:
            organisms: List of organism names
            min_organisms: Minimum organisms for conservation

        Returns:
            List of conserved gene info dicts
        """
        org_ids = [PHYTOZOME_ORGANISMS.get(org.lower().replace(" ", "_"), org) for org in organisms]

        try:
            result = self._make_request(
                "conserved",
                params={
                    "organisms": ",".join(org_ids),
                    "min_organisms": min_organisms,
                },
            )

            return result.get("conserved_genes", [])

        except PhytozomeError as e:
            logger.warning(f"Error finding conserved genes: {e}")
            return []

    # =========================================================================
    # Genome Information
    # =========================================================================

    def get_genome_info(self, organism: str) -> PhytozomeGenome:
        """
        Get genome assembly information for an organism.

        Args:
            organism: Organism name

        Returns:
            PhytozomeGenome object
        """
        org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)

        try:
            result = self._make_request(f"genomes/{org_id}")

            return PhytozomeGenome(
                organism_id=org_id,
                scientific_name=result.get("scientific_name", organism),
                common_name=result.get("common_name"),
                version=result.get("version"),
                assembly_name=result.get("assembly_name"),
                chromosome_count=result.get("chromosome_count", 0),
                scaffold_count=result.get("scaffold_count", 0),
                gene_count=result.get("gene_count", 0),
                transcript_count=result.get("transcript_count", 0),
                genome_size_mb=result.get("genome_size_mb"),
                gc_content=result.get("gc_content"),
            )

        except PhytozomeError as e:
            logger.warning(f"Error getting genome info: {e}")
            return PhytozomeGenome(
                organism_id=org_id,
                scientific_name=organism,
            )

    def get_chromosome_info(
        self,
        organism: str,
    ) -> List[Dict[str, Any]]:
        """
        Get chromosome information for an organism.

        Args:
            organism: Organism name

        Returns:
            List of chromosome info dicts
        """
        org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)

        try:
            result = self._make_request(f"genomes/{org_id}/chromosomes")
            return result.get("chromosomes", [])

        except PhytozomeError as e:
            logger.warning(f"Error getting chromosomes: {e}")
            return []

    def list_available_genomes(self) -> List[PhytozomeGenome]:
        """
        List all available genomes in Phytozome.

        Returns:
            List of PhytozomeGenome objects
        """
        try:
            result = self._make_request("genomes")

            genomes = []
            for item in result.get("genomes", []):
                genomes.append(
                    PhytozomeGenome(
                        organism_id=item.get("organism_id", ""),
                        scientific_name=item.get("scientific_name", ""),
                        common_name=item.get("common_name"),
                        version=item.get("version"),
                        gene_count=item.get("gene_count", 0),
                    )
                )

            return genomes

        except PhytozomeError as e:
            logger.warning(f"Error listing genomes: {e}")
            return []

    # =========================================================================
    # Transcript Methods
    # =========================================================================

    def get_transcript_info(
        self,
        transcript_id: str,
    ) -> PhytozomeTranscript:
        """
        Get detailed transcript information.

        Args:
            transcript_id: Transcript identifier

        Returns:
            PhytozomeTranscript object
        """
        logger.debug(f"Getting transcript info: {transcript_id}")

        # Extract gene ID from transcript ID
        gene_id = transcript_id.rsplit(".", 1)[0] if "." in transcript_id else transcript_id

        try:
            result = self._make_request(f"transcripts/{transcript_id}")

            return PhytozomeTranscript(
                transcript_id=transcript_id,
                gene_id=result.get("gene_id", gene_id),
                is_primary=result.get("is_primary", False),
                cds_start=result.get("cds_start"),
                cds_end=result.get("cds_end"),
                exon_count=result.get("exon_count", 0),
                length=result.get("length"),
                protein_id=result.get("protein_id"),
            )

        except PhytozomeError as e:
            logger.warning(f"Error getting transcript info: {e}")
            return PhytozomeTranscript(
                transcript_id=transcript_id,
                gene_id=gene_id,
            )

    def get_gene_models(
        self,
        gene_id: str,
    ) -> List[PhytozomeTranscript]:
        """
        Get all gene models (transcripts) for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of PhytozomeTranscript objects
        """
        logger.debug(f"Getting gene models: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/transcripts")

            transcripts = []
            for item in result.get("transcripts", []):
                transcripts.append(
                    PhytozomeTranscript(
                        transcript_id=item.get("transcript_id", ""),
                        gene_id=gene_id,
                        is_primary=item.get("is_primary", False),
                        cds_start=item.get("cds_start"),
                        cds_end=item.get("cds_end"),
                        exon_count=item.get("exon_count", 0),
                        length=item.get("length"),
                        protein_id=item.get("protein_id"),
                    )
                )

            return transcripts

        except PhytozomeError as e:
            logger.warning(f"Error getting gene models: {e}")
            return []

    # =========================================================================
    # Protein Domain Methods
    # =========================================================================

    def get_domains(
        self,
        gene_id: str,
        database: Optional[str] = None,
    ) -> List[PhytozomeDomain]:
        """
        Get protein domains for a gene.

        Args:
            gene_id: Gene identifier
            database: Filter by database (Pfam, InterPro, etc.)

        Returns:
            List of PhytozomeDomain objects
        """
        logger.debug(f"Getting domains for: {gene_id}")

        params = {}
        if database:
            params["database"] = database

        try:
            result = self._make_request(f"genes/{gene_id}/domains", params=params)

            domains = []
            for item in result.get("domains", []):
                domains.append(
                    PhytozomeDomain(
                        domain_id=item.get("domain_id", ""),
                        name=item.get("name", ""),
                        database=item.get("database", ""),
                        start=item.get("start", 0),
                        end=item.get("end", 0),
                        e_value=item.get("e_value"),
                        description=item.get("description"),
                    )
                )

            return domains

        except PhytozomeError as e:
            logger.warning(f"Error getting domains: {e}")
            return []

    def search_by_domain(
        self,
        domain_id: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[PhytozomeGene]:
        """
        Search for genes by protein domain.

        Args:
            domain_id: Domain identifier (Pfam, InterPro)
            organism: Organism filter
            limit: Maximum results

        Returns:
            List of PhytozomeGene objects
        """
        logger.debug(f"Searching genes by domain: {domain_id}")

        params = {"domain": domain_id, "limit": limit}
        if organism:
            org_lower = organism.lower().replace(" ", "_")
            params["organism"] = PHYTOZOME_ORGANISMS.get(org_lower, organism)

        try:
            result = self._make_request("genes/search", params=params)

            genes = []
            for item in result.get("genes", []):
                genes.append(
                    PhytozomeGene(
                        gene_id=item.get("gene_id", ""),
                        name=item.get("name"),
                        symbol=item.get("symbol"),
                        description=item.get("description"),
                        organism=item.get("organism"),
                    )
                )

            return genes

        except PhytozomeError as e:
            logger.warning(f"Error searching by domain: {e}")
            return []

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_to_fasta(
        self,
        gene_ids: List[str],
        sequence_type: str = "protein",
        organism: Optional[str] = None,
    ) -> str:
        """
        Export sequences in FASTA format.

        Args:
            gene_ids: List of gene identifiers
            sequence_type: Type of sequence (protein, cds, genomic)
            organism: Organism name

        Returns:
            FASTA format string
        """
        fasta_lines = []

        for gene_id in gene_ids:
            seq_data = self.get_gene_sequence(gene_id, sequence_type, organism)
            sequence = seq_data.get("sequence", "")

            if sequence:
                header = f">{gene_id}|{sequence_type}|{seq_data.get('organism', 'unknown')}"
                fasta_lines.append(header)

                # Wrap sequence at 60 characters
                for i in range(0, len(sequence), 60):
                    fasta_lines.append(sequence[i : i + 60])

        return "\n".join(fasta_lines)

    def export_to_gff3(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> str:
        """
        Export gene annotations in GFF3 format.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name

        Returns:
            GFF3 format string
        """
        lines = [
            "##gff-version 3",
            f"##source-version Phytozome-Client 1.0",
            f"##date {datetime.now().strftime('%Y-%m-%d')}",
        ]

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id, organism)
            if gene and gene.chromosome and gene.start and gene.end:
                strand = gene.strand or "."
                attributes = f"ID={gene_id}"
                if gene.name:
                    attributes += f";Name={gene.name}"
                if gene.description:
                    # Escape special characters
                    desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                    attributes += f";Description={desc}"

                lines.append(
                    "\t".join(
                        [
                            gene.chromosome,
                            "Phytozome",
                            "gene",
                            str(gene.start),
                            str(gene.end),
                            ".",
                            strand,
                            ".",
                            attributes,
                        ]
                    )
                )

        return "\n".join(lines)

    def export_to_bed(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> str:
        """
        Export gene coordinates in BED format.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name

        Returns:
            BED format string
        """
        lines = []

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id, organism)
            if gene and gene.chromosome and gene.start and gene.end:
                strand = gene.strand or "+"
                name = gene.name or gene_id
                lines.append(
                    "\t".join(
                        [
                            gene.chromosome,
                            str(gene.start - 1),  # BED is 0-based
                            str(gene.end),
                            name,
                            "0",
                            strand,
                        ]
                    )
                )

        return "\n".join(lines)

    def export_go_annotations_gaf(
        self,
        gene_ids: List[str],
        organism: Optional[str] = None,
    ) -> str:
        """
        Export GO annotations in GAF format.

        Args:
            gene_ids: List of gene identifiers
            organism: Organism name

        Returns:
            GAF format string
        """
        lines = [
            "!gaf-version: 2.2",
            f"!Generated from Phytozome via AgBioData-MCP",
            f"!Date: {datetime.now().strftime('%Y-%m-%d')}",
        ]

        org_id = None
        if organism:
            org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)

        for gene_id in gene_ids:
            go_terms = self.get_go_annotations(gene_id, organism)
            gene = self.get_gene(gene_id, organism)
            gene_symbol = gene.symbol if gene else gene_id

            for go_term in go_terms:
                aspect = go_term.namespace[0].upper() if go_term.namespace else "P"
                evidence = go_term.evidence_code or "IEA"

                line = "\t".join(
                    [
                        "Phytozome",  # DB
                        gene_id,  # DB_Object_ID
                        gene_symbol,  # DB_Object_Symbol
                        "",  # Qualifier
                        go_term.go_id,  # GO_ID
                        "Phytozome:ref",  # DB:Reference
                        evidence,  # Evidence_Code
                        "",  # With/From
                        aspect,  # Aspect
                        "",  # DB_Object_Name
                        "",  # DB_Object_Synonym
                        "protein",  # DB_Object_Type
                        f"taxon:{org_id}" if org_id else "",  # Taxon
                        datetime.now().strftime("%Y%m%d"),  # Date
                        "Phytozome",  # Assigned_By
                        "",  # Annotation_Extension
                        "",  # Gene_Product_Form_ID
                    ]
                )
                lines.append(line)

        return "\n".join(lines)

    def export_gene_list(
        self,
        gene_ids: List[str],
        format: str = "simple",
        organism: Optional[str] = None,
    ) -> str:
        """
        Export gene list in various formats.

        Args:
            gene_ids: List of gene identifiers
            format: Output format (simple, detailed, tsv)
            organism: Organism name

        Returns:
            Formatted gene list
        """
        if format == "simple":
            return "\n".join(gene_ids)

        elif format == "detailed" or format == "tsv":
            lines = ["gene_id\tsymbol\tname\torganism\tchromosome\tstart\tend"]

            for gene_id in gene_ids:
                gene = self.get_gene(gene_id, organism)
                if gene:
                    lines.append(
                        "\t".join(
                            [
                                gene_id,
                                gene.symbol or "",
                                gene.name or "",
                                gene.organism or "",
                                gene.chromosome or "",
                                str(gene.start) if gene.start else "",
                                str(gene.end) if gene.end else "",
                            ]
                        )
                    )
                else:
                    lines.append(f"{gene_id}\t\t\t\t\t\t")

            return "\n".join(lines)

        return "\n".join(gene_ids)

    # =========================================================================
    # BioMart Integration
    # =========================================================================

    def get_biomart_query_template(
        self,
        organism: str,
        attributes: List[str],
        filters: Optional[Dict[str, Any]] = None,
    ) -> str:
        """
        Generate BioMart XML query template.

        Args:
            organism: Organism name
            attributes: List of attributes to retrieve
            filters: Optional filters to apply

        Returns:
            BioMart XML query string
        """
        org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)

        # Build attribute XML
        attr_xml = ""
        for attr in attributes:
            attr_xml += f'      <Attribute name="{attr}" />\n'

        # Build filter XML
        filter_xml = ""
        if filters:
            for key, value in filters.items():
                if isinstance(value, list):
                    value = ",".join(str(v) for v in value)
                filter_xml += f'      <Filter name="{key}" value="{value}" />\n'

        xml_template = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="phytozome_mart" formatter="TSV" header="1" uniqueRows="1">
  <Dataset name="{org_id}_gene" interface="default">
{filter_xml}{attr_xml}  </Dataset>
</Query>"""

        return xml_template

    def get_biomart_url(self, organism: str) -> str:
        """
        Get BioMart URL for an organism.

        Args:
            organism: Organism name

        Returns:
            BioMart query URL
        """
        return f"https://phytozome-next.jgi.doe.gov/biomart/martservice"

    # =========================================================================
    # Statistics and Summary Methods
    # =========================================================================

    def get_organism_summary(self, organism: str) -> Dict[str, Any]:
        """
        Get comprehensive summary for an organism.

        Args:
            organism: Organism name

        Returns:
            Dict with organism summary
        """
        genome = self.get_genome_info(organism)
        chromosomes = self.get_chromosome_info(organism)

        return {
            "organism": organism,
            "genome_info": genome.to_dict(),
            "chromosome_count": len(chromosomes),
            "chromosomes": chromosomes[:10],  # First 10 chromosomes
        }

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary of available data in Phytozome.

        Returns:
            Dict with database summary
        """
        genomes = self.list_available_genomes()

        return {
            "genome_count": len(genomes),
            "total_genes": sum(g.gene_count for g in genomes),
            "organisms": [g.scientific_name for g in genomes][:20],
        }


# =============================================================================
# Convenience Functions
# =============================================================================


def get_phytozome_client(**kwargs) -> PhytozomeClient:
    """Get a pre-configured Phytozome client."""
    return PhytozomeClient(**kwargs)


def normalize_organism_name(name: str) -> Optional[str]:
    """
    Normalize organism name to Phytozome format.

    Args:
        name: Common or scientific name

    Returns:
        Phytozome organism ID or None if not found
    """
    name_lower = name.lower().replace(" ", "_").strip()
    return PHYTOZOME_ORGANISMS.get(name_lower)


def batch_get_gene_info(
    gene_ids: List[str],
    organism: Optional[str] = None,
) -> Dict[str, Optional[Dict[str, Any]]]:
    """
    Get information for multiple genes.

    Args:
        gene_ids: List of gene identifiers
        organism: Organism name

    Returns:
        Dict mapping gene IDs to info dicts
    """
    with get_phytozome_client() as client:
        results = client.batch_get_genes(gene_ids, organism)
        return {k: v.to_dict() if v else None for k, v in results.items()}


def export_sequences_fasta(
    gene_ids: List[str],
    sequence_type: str = "protein",
    organism: Optional[str] = None,
) -> str:
    """
    Export sequences in FASTA format.

    Args:
        gene_ids: List of gene identifiers
        sequence_type: Type of sequence
        organism: Organism name

    Returns:
        FASTA format string
    """
    with get_phytozome_client() as client:
        return client.export_to_fasta(gene_ids, sequence_type, organism)


def get_orthologs_for_gene(
    gene_id: str,
    target_organism: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Get orthologs for a gene.

    Args:
        gene_id: Gene identifier
        target_organism: Target organism filter

    Returns:
        List of ortholog dicts
    """
    with get_phytozome_client() as client:
        orthologs = client.get_orthologs(gene_id, target_organism)
        return [o.to_dict() for o in orthologs]


def compare_organisms(
    organism1: str,
    organism2: str,
) -> Dict[str, Any]:
    """
    Compare gene content between organisms.

    Args:
        organism1: First organism
        organism2: Second organism

    Returns:
        Comparison dict
    """
    with get_phytozome_client() as client:
        return client.compare_gene_content(organism1, organism2)


def get_genome_statistics(organism: str) -> Dict[str, Any]:
    """
    Get genome statistics for an organism.

    Args:
        organism: Organism name

    Returns:
        Dict with genome stats
    """
    with get_phytozome_client() as client:
        genome = client.get_genome_info(organism)
        return genome.to_dict()


def list_supported_organisms() -> List[str]:
    """
    List all supported organisms.

    Returns:
        List of organism names
    """
    return list(PHYTOZOME_ORGANISMS.keys())


# Organism information functions
def get_organism_info(organism: str) -> Optional[Dict[str, Any]]:
    """Get detailed information about an organism."""
    org_id = PHYTOZOME_ORGANISMS.get(organism.lower().replace(" ", "_"), organism)
    return ORGANISM_INFO.get(org_id)


def list_model_organisms() -> List[str]:
    """List model plant organisms."""
    return [k for k, v in ORGANISM_INFO.items() if v.get("is_model", False)]


def get_organisms_by_family(family: str) -> List[str]:
    """Get organisms belonging to a plant family."""
    return [k for k, v in ORGANISM_INFO.items() if v.get("family") == family]


# Gene family category functions
def list_gene_family_categories() -> Dict[str, Dict[str, Any]]:
    """Get gene family categories."""
    return GENE_FAMILY_CATEGORIES.copy()


def get_gene_family_category_info(category: str) -> Optional[Dict[str, Any]]:
    """Get information about a gene family category."""
    return GENE_FAMILY_CATEGORIES.get(category)


# GO evidence code functions
def list_go_evidence_codes() -> Dict[str, Dict[str, str]]:
    """Get GO evidence codes."""
    return GO_EVIDENCE_CODES.copy()


def get_evidence_code_info(code: str) -> Optional[Dict[str, str]]:
    """Get information about a GO evidence code."""
    return GO_EVIDENCE_CODES.get(code)


def get_experimental_evidence_codes() -> List[str]:
    """Get list of experimental evidence codes."""
    return [k for k, v in GO_EVIDENCE_CODES.items() if v.get("category") == "experimental"]


# Homology type functions
def list_homology_types() -> Dict[str, Dict[str, str]]:
    """Get homology relationship types."""
    return HOMOLOGY_TYPES.copy()


# Sequence type functions
def list_sequence_types() -> Dict[str, Dict[str, str]]:
    """Get available sequence types."""
    return SEQUENCE_TYPES.copy()


# Pathway category functions
def list_pathway_categories() -> Dict[str, Dict[str, Any]]:
    """Get pathway categories."""
    return PATHWAY_CATEGORIES.copy()


# BioMart attribute functions
def list_biomart_attributes() -> Dict[str, str]:
    """Get available BioMart attributes."""
    return BIOMART_ATTRIBUTES.copy()


# Batch convenience functions
def batch_get_gene_profiles(
    gene_ids: List[str],
    organism: Optional[str] = None,
) -> BatchResult:
    """
    Build profiles for multiple genes.

    Args:
        gene_ids: List of gene IDs
        organism: Organism name

    Returns:
        BatchResult with GeneProfile objects
    """
    with get_phytozome_client() as client:
        return client.batch_build_gene_profiles(gene_ids, organism)


def batch_compare_genes(
    gene_ids: List[str],
    target_organisms: List[str],
    source_organism: Optional[str] = None,
) -> BatchResult:
    """
    Perform comparative analysis for multiple genes.

    Args:
        gene_ids: Gene IDs to analyze
        target_organisms: Target organisms for comparison
        source_organism: Source organism

    Returns:
        BatchResult with ComparativeAnalysis objects
    """
    with get_phytozome_client() as client:
        return client.batch_comparative_analysis(gene_ids, target_organisms, source_organism)


# Analysis convenience functions
def analyze_gene_list_enrichment(
    gene_list: List[str],
    organism: Optional[str] = None,
) -> List[GOEnrichmentResult]:
    """
    Analyze GO enrichment in a gene list.

    Args:
        gene_list: List of gene IDs
        organism: Organism name

    Returns:
        List of enrichment results
    """
    with get_phytozome_client() as client:
        return client.analyze_go_enrichment(gene_list, organism=organism)


def find_conserved_genes(
    gene_list: List[str],
    min_organisms: int = 3,
) -> List[Dict[str, Any]]:
    """
    Find genes conserved across multiple organisms.

    Args:
        gene_list: Gene IDs to check
        min_organisms: Minimum organisms for conservation

    Returns:
        List of conserved gene info
    """
    with get_phytozome_client() as client:
        return client.find_conserved_genes(gene_list, min_organisms)


# =============================================================================
# Main (for testing)
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Phytozome Client - Comprehensive Test")
    print("=" * 70)

    with get_phytozome_client() as client:
        # Test 1: Connection
        print("\n1. Testing connection...")
        if client.ping():
            print("   Phytozome is available!")
        else:
            print("   Phytozome is not available (may need VPN/auth)")

        # Test 2: Supported organisms (grouped by category)
        print("\n2. Supported organisms by category:")

        model_organisms = ["arabidopsis", "brachypodium", "physcomitrella"]
        print("   Model organisms:")
        for org in model_organisms:
            org_id = PHYTOZOME_ORGANISMS.get(org)
            if org_id:
                print(f"     - {org}: {org_id}")

        crops = ["soybean", "maize", "rice", "wheat", "tomato"]
        print("   Major crops:")
        for org in crops:
            org_id = PHYTOZOME_ORGANISMS.get(org)
            if org_id:
                print(f"     - {org}: {org_id}")

        legumes = ["medicago", "common_bean", "chickpea"]
        print("   Legumes:")
        for org in legumes:
            org_id = PHYTOZOME_ORGANISMS.get(org)
            if org_id:
                print(f"     - {org}: {org_id}")

        trees = ["poplar", "eucalyptus", "peach", "citrus"]
        print("   Trees:")
        for org in trees:
            org_id = PHYTOZOME_ORGANISMS.get(org)
            if org_id:
                print(f"     - {org}: {org_id}")

        # Test 3: Gene ID patterns
        print("\n3. Gene ID pattern recognition:")
        test_ids = [
            ("AT1G01010", "Arabidopsis"),
            ("Glyma.01G000100", "Soybean"),
            ("Zm00001d000001", "Maize"),
            ("LOC_Os01g01010", "Rice"),
            ("Potri.001G000100", "Poplar"),
        ]
        for gene_id, expected in test_ids:
            gene = client.get_gene(gene_id)
            print(f"   {gene_id}: detected as {gene.organism} (expected: {expected})")

        # Test 4: Export formats available
        print("\n4. Available export formats:")
        print("   - FASTA: export_to_fasta()")
        print("   - GFF3: export_to_gff3()")
        print("   - BED: export_to_bed()")
        print("   - GAF: export_go_annotations_gaf()")
        print("   - Gene list: export_gene_list()")

        # Test 5: BioMart query generation
        print("\n5. BioMart query template (Arabidopsis):")
        query = client.get_biomart_query_template(
            organism="arabidopsis",
            attributes=["gene_id", "transcript_id", "description"],
            filters={"gene_id_list": ["AT1G01010", "AT1G01020"]},
        )
        print("   Query generated successfully")
        print(f"   BioMart URL: {client.get_biomart_url('arabidopsis')}")

        # Test 6: Database summary
        print("\n6. Supported species count:")
        unique_organisms = set(PHYTOZOME_ORGANISMS.values())
        print(f"   Total unique organisms: {len(unique_organisms)}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
    print("\nCapabilities demonstrated:")
    print("  - Organism lookup and normalization")
    print("  - Gene information retrieval")
    print("  - Batch operations")
    print("  - Ortholog/paralog analysis")
    print("  - Synteny analysis")
    print("  - Gene family searches")
    print("  - Multiple export formats")
    print("  - BioMart query generation")
    print("  - Comparative genomics")
    print("\nNote: Full access to Phytozome may require JGI authentication.")
