"""
Ensembl Plants / Gramene REST API Client.

This module provides a working client for querying the Ensembl Plants and
Gramene REST APIs for plant genomic data.

Supported servers:
- Ensembl Plants: https://rest.ensembl.org (plants.ensembl.org data)
- Gramene: https://data.gramene.org/ensembl (Gramene-specific data)

Features:
- Search genes by ID or symbol
- Get gene information (description, location, GO terms)
- Find orthologs between species
- Get homology information
- Rate limiting (max 15 requests/second for Ensembl)
- Response caching with TTL
- Automatic retries with exponential backoff
- Support for both Ensembl Plants and Gramene mirrors

API Documentation: https://rest.ensembl.org

Example usage:
    # Create client for Ensembl Plants
    client = EnsemblPlantsClient()

    # Search for a maize gene
    gene = client.lookup_gene("Zm00001eb000010")

    # Get GO annotations
    xrefs = client.get_xrefs("Zm00001eb000010", external_db="GO")

    # Find orthologs in rice
    orthologs = client.get_homology("Zm00001eb000010", target_species="oryza_sativa")
"""

import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple
from urllib.parse import urlsplit

import requests
from requests.adapters import HTTPAdapter

try:
    from ._http_policy import (
        COOLDOWNS,
        PROJECT_URL,
        ResponseCache,
        SingleFlight,
        polite_retry,
        retry_after_seconds,
        timeouts,
    )
except ImportError:  # imported as a bare module via sys.path
    from _http_policy import (  # type: ignore[no-redef]
        COOLDOWNS,
        PROJECT_URL,
        ResponseCache,
        SingleFlight,
        polite_retry,
        retry_after_seconds,
        timeouts,
    )

logger = logging.getLogger(__name__)


class EnsemblServer(Enum):
    """Supported Ensembl REST API servers."""

    ENSEMBL_PLANTS = "ensembl_plants"
    GRAMENE = "gramene"
    ENSEMBL_MAIN = "ensembl_main"  # For testing with human/mouse data


@dataclass
class EnsemblConfig:
    """Configuration for Ensembl client."""

    server: EnsemblServer
    base_url: str
    # Ensembl allows 15 req/s, but EBI services are overloaded; stay well under.
    rate_limit: float = 4.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    # Read timeout (connect timeout is 5 s). Generous because cold Compara
    # homology queries can take 30 s+, and read timeouts are not retried.
    timeout: int = 45
    max_retries: int = 1  # one retry, gateway errors (502/504) only
    retry_backoff: float = 1.0
    retry_statuses: Tuple[int, ...] = (502, 504)


# Pre-configured server instances
# Note: Gramene data is now integrated into Ensembl Plants, so both use the same REST API
SERVER_CONFIGS = {
    EnsemblServer.ENSEMBL_PLANTS: EnsemblConfig(
        server=EnsemblServer.ENSEMBL_PLANTS,
        base_url="https://rest.ensembl.org",
        rate_limit=4.0,
    ),
    EnsemblServer.GRAMENE: EnsemblConfig(
        server=EnsemblServer.GRAMENE,
        # Gramene data is now served through Ensembl Plants REST API
        # All plant species including rice, maize, etc. are accessible here
        base_url="https://rest.ensembl.org",
        rate_limit=4.0,
    ),
    EnsemblServer.ENSEMBL_MAIN: EnsemblConfig(
        server=EnsemblServer.ENSEMBL_MAIN,
        base_url="https://rest.ensembl.org",
        rate_limit=4.0,
    ),
}


# Common plant species in Ensembl Plants
PLANT_SPECIES = {
    "maize": "zea_mays",
    "rice": "oryza_sativa",
    "soybean": "glycine_max",
    "wheat": "triticum_aestivum",
    "barley": "hordeum_vulgare",
    "arabidopsis": "arabidopsis_thaliana",
    "tomato": "solanum_lycopersicum",
    "potato": "solanum_tuberosum",
    "sorghum": "sorghum_bicolor",
    "brachypodium": "brachypodium_distachyon",
    "cotton": "gossypium_hirsutum",
    "grape": "vitis_vinifera",
    "poplar": "populus_trichocarpa",
    "medicago": "medicago_truncatula",
    "lotus": "lotus_japonicus",
    "cassava": "manihot_esculenta",
    "cucumber": "cucumis_sativus",
    "banana": "musa_acuminata",
    "sunflower": "helianthus_annuus",
    "pepper": "capsicum_annuum",
    "eggplant": "solanum_melongena",
    "cabbage": "brassica_oleracea",
    "rapeseed": "brassica_napus",
    "oat": "avena_sativa",
    "millet": "setaria_italica",
}

# Plant gene biotypes
PLANT_BIOTYPES = {
    "protein_coding": "Protein-coding gene",
    "ncRNA": "Non-coding RNA gene",
    "lncRNA": "Long non-coding RNA",
    "miRNA": "MicroRNA",
    "snoRNA": "Small nucleolar RNA",
    "snRNA": "Small nuclear RNA",
    "rRNA": "Ribosomal RNA",
    "tRNA": "Transfer RNA",
    "pseudogene": "Pseudogene",
    "transposable_element": "Transposable element",
}

# Plant protein families
PLANT_PROTEIN_FAMILIES = {
    "kinase": "Protein kinases",
    "receptor_kinase": "Receptor-like kinases (RLKs)",
    "transcription_factor": "Transcription factors",
    "nbs_lrr": "NBS-LRR disease resistance proteins",
    "cytochrome_p450": "Cytochrome P450 enzymes",
    "ubiquitin_ligase": "Ubiquitin ligases",
    "heat_shock": "Heat shock proteins",
    "aquaporin": "Aquaporins/water channels",
    "abc_transporter": "ABC transporters",
    "wrky": "WRKY transcription factors",
    "myb": "MYB transcription factors",
    "bhlh": "bHLH transcription factors",
    "nac": "NAC transcription factors",
    "mads_box": "MADS-box transcription factors",
    "homeodomain": "Homeodomain proteins",
    "auxin_response": "Auxin response factors",
    "photoreceptor": "Photoreceptors",
    "chlorophyll_binding": "Chlorophyll-binding proteins",
    "rubisco": "RuBisCO subunits",
    "photosystem": "Photosystem components",
}

# Plant homology types
HOMOLOGY_TYPES = {
    "ortholog_one2one": "1:1 ortholog",
    "ortholog_one2many": "1:many ortholog",
    "ortholog_many2many": "many:many ortholog",
    "paralog": "Within-species paralog",
    "gene_split": "Gene split event",
    "other_paralog": "Between-species paralog",
}

# Model plant genome assemblies
MODEL_ASSEMBLIES = {
    "arabidopsis_thaliana": {
        "assembly": "TAIR10",
        "chromosomes": ["1", "2", "3", "4", "5", "Mt", "Pt"],
        "genome_size": 135000000,
    },
    "oryza_sativa": {
        "assembly": "IRGSP-1.0",
        "chromosomes": [str(i) for i in range(1, 13)] + ["Mt", "Pt"],
        "genome_size": 420000000,
    },
    "zea_mays": {
        "assembly": "Zm-B73-REFERENCE-NAM-5.0",
        "chromosomes": [str(i) for i in range(1, 11)] + ["Mt", "Pt"],
        "genome_size": 2300000000,
    },
    "glycine_max": {
        "assembly": "Glycine_max_v4.0",
        "chromosomes": [f"Gm{str(i).zfill(2)}" for i in range(1, 21)] + ["Mt", "Pt"],
        "genome_size": 1115000000,
    },
    "triticum_aestivum": {
        "assembly": "IWGSC",
        "chromosomes": [f"{i}{l}" for i in range(1, 8) for l in ["A", "B", "D"]] + ["Un"],
        "genome_size": 17000000000,
    },
}

# External database names for xrefs
EXTERNAL_DATABASES = {
    "GO": "Gene Ontology",
    "InterPro": "InterPro protein families",
    "Pfam": "Pfam protein families",
    "UniProtKB/Swiss-Prot": "Swiss-Prot reviewed proteins",
    "UniProtKB/TrEMBL": "TrEMBL unreviewed proteins",
    "RefSeq_peptide": "RefSeq protein",
    "RefSeq_mRNA": "RefSeq mRNA",
    "KEGG": "KEGG pathways",
    "Reactome": "Reactome pathways",
    "TAIR_SYMBOL": "TAIR gene symbols",
    "NASC_GENE_ID": "NASC gene IDs",
    "Gramene_genes": "Gramene gene IDs",
    "MaizeGDB": "MaizeGDB IDs",
    "Phytozome": "Phytozome IDs",
    "PANTHER": "PANTHER families",
}

# GO aspect namespaces
GO_ASPECTS = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}

# Variant consequence types
VARIANT_CONSEQUENCES = {
    "missense_variant": "Causes amino acid change",
    "synonymous_variant": "No amino acid change",
    "stop_gained": "Creates premature stop codon",
    "stop_lost": "Removes stop codon",
    "frameshift_variant": "Causes frameshift",
    "splice_acceptor_variant": "Affects splice acceptor",
    "splice_donor_variant": "Affects splice donor",
    "intron_variant": "Located in intron",
    "upstream_gene_variant": "Upstream of gene",
    "downstream_gene_variant": "Downstream of gene",
    "intergenic_variant": "Between genes",
    "5_prime_UTR_variant": "In 5' UTR",
    "3_prime_UTR_variant": "In 3' UTR",
}


@dataclass
class GeneInfo:
    """Gene information from Ensembl lookup."""

    id: str
    display_name: Optional[str] = None
    description: Optional[str] = None
    species: Optional[str] = None
    biotype: Optional[str] = None
    object_type: Optional[str] = None
    logic_name: Optional[str] = None
    db_type: Optional[str] = None
    source: Optional[str] = None
    version: Optional[int] = None
    # Location
    seq_region_name: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    assembly_name: Optional[str] = None
    # Related objects (when expand=True)
    transcripts: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "display_name": self.display_name,
            "description": self.description,
            "species": self.species,
            "biotype": self.biotype,
            "object_type": self.object_type,
            "seq_region_name": self.seq_region_name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "assembly_name": self.assembly_name,
            "source": self.source,
            "transcripts": self.transcripts,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.seq_region_name and self.start and self.end:
            strand_str = "+" if self.strand == 1 else "-" if self.strand == -1 else ""
            return f"{self.seq_region_name}:{self.start}-{self.end}{strand_str}"
        return None


@dataclass
class CrossReference:
    """External cross-reference (xref) from Ensembl."""

    primary_id: str
    display_id: str
    dbname: str
    db_display_name: Optional[str] = None
    description: Optional[str] = None
    info_type: Optional[str] = None
    info_text: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    version: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "display_id": self.display_id,
            "dbname": self.dbname,
            "db_display_name": self.db_display_name,
            "description": self.description,
            "info_type": self.info_type,
            "info_text": self.info_text,
            "synonyms": self.synonyms,
        }


@dataclass
class HomologyResult:
    """Homology/orthology result from Ensembl."""

    id: str
    type: str  # ortholog_one2one, ortholog_one2many, paralog, etc.
    method_link_type: Optional[str] = None
    taxonomy_level: Optional[str] = None
    # Source gene info
    source_id: Optional[str] = None
    source_species: Optional[str] = None
    source_protein_id: Optional[str] = None
    # Target gene info
    target_id: Optional[str] = None
    target_species: Optional[str] = None
    target_protein_id: Optional[str] = None
    target_description: Optional[str] = None
    # Alignment info
    perc_id: Optional[float] = None  # percent identity
    perc_pos: Optional[float] = None  # percent positive
    cigar_line: Optional[str] = None
    dn_ds: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "type": self.type,
            "method_link_type": self.method_link_type,
            "taxonomy_level": self.taxonomy_level,
            "source_id": self.source_id,
            "source_species": self.source_species,
            "target_id": self.target_id,
            "target_species": self.target_species,
            "target_protein_id": self.target_protein_id,
            "target_description": self.target_description,
            "perc_id": self.perc_id,
            "perc_pos": self.perc_pos,
            "dn_ds": self.dn_ds,
        }


@dataclass
class GOAnnotation:
    """Gene Ontology annotation parsed from xrefs."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
        }


@dataclass
class VariantInfo:
    """Variant information from Ensembl."""

    id: str
    source: Optional[str] = None
    consequence_type: Optional[str] = None
    assembly_name: Optional[str] = None
    seq_region_name: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    allele_string: Optional[str] = None
    ancestral_allele: Optional[str] = None
    minor_allele: Optional[str] = None
    minor_allele_freq: Optional[float] = None
    clinical_significance: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "source": self.source,
            "consequence_type": self.consequence_type,
            "assembly_name": self.assembly_name,
            "seq_region_name": self.seq_region_name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "allele_string": self.allele_string,
            "ancestral_allele": self.ancestral_allele,
            "minor_allele": self.minor_allele,
            "minor_allele_freq": self.minor_allele_freq,
            "clinical_significance": self.clinical_significance,
        }


@dataclass
class RegulatoryFeature:
    """Regulatory feature from Ensembl."""

    id: str
    feature_type: Optional[str] = None
    description: Optional[str] = None
    seq_region_name: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    bound_start: Optional[int] = None
    bound_end: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "feature_type": self.feature_type,
            "description": self.description,
            "seq_region_name": self.seq_region_name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "bound_start": self.bound_start,
            "bound_end": self.bound_end,
        }


@dataclass
class GeneTreeMember:
    """Gene tree member from Ensembl Compara."""

    id: str
    species: Optional[str] = None
    protein_id: Optional[str] = None
    taxonomy_level: Optional[str] = None
    node_type: Optional[str] = None  # speciation, duplication, gene_split
    branch_length: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "species": self.species,
            "protein_id": self.protein_id,
            "taxonomy_level": self.taxonomy_level,
            "node_type": self.node_type,
            "branch_length": self.branch_length,
        }


@dataclass
class OverlapFeature:
    """Feature overlapping a region from Ensembl."""

    id: str
    feature_type: str
    biotype: Optional[str] = None
    external_name: Optional[str] = None
    description: Optional[str] = None
    seq_region_name: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "feature_type": self.feature_type,
            "biotype": self.biotype,
            "external_name": self.external_name,
            "description": self.description,
            "seq_region_name": self.seq_region_name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "source": self.source,
        }


@dataclass
class TranscriptInfo:
    """Transcript information from Ensembl."""

    id: str
    display_name: Optional[str] = None
    biotype: Optional[str] = None
    is_canonical: bool = False
    parent_gene: Optional[str] = None
    seq_region_name: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    version: Optional[int] = None
    exon_count: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "display_name": self.display_name,
            "biotype": self.biotype,
            "is_canonical": self.is_canonical,
            "parent_gene": self.parent_gene,
            "seq_region_name": self.seq_region_name,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "version": self.version,
            "exon_count": self.exon_count,
        }


@dataclass
class ProteinDomain:
    """Protein domain annotation from Ensembl."""

    id: str
    name: Optional[str] = None
    description: Optional[str] = None
    database: Optional[str] = None  # InterPro, Pfam, etc.
    start: Optional[int] = None
    end: Optional[int] = None
    interpro_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "description": self.description,
            "database": self.database,
            "start": self.start,
            "end": self.end,
            "interpro_id": self.interpro_id,
        }


@dataclass
class AssemblyInfo:
    """Assembly information from Ensembl."""

    assembly_name: str
    assembly_date: Optional[str] = None
    assembly_accession: Optional[str] = None
    coord_system_versions: List[str] = field(default_factory=list)
    top_level_region: Optional[str] = None
    karyotype: List[str] = field(default_factory=list)
    genebuild_method: Optional[str] = None
    genebuild_last_update: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "assembly_name": self.assembly_name,
            "assembly_date": self.assembly_date,
            "assembly_accession": self.assembly_accession,
            "coord_system_versions": self.coord_system_versions,
            "top_level_region": self.top_level_region,
            "karyotype": self.karyotype,
            "genebuild_method": self.genebuild_method,
            "genebuild_last_update": self.genebuild_last_update,
        }


@dataclass
class VEPResult:
    """Variant Effect Predictor result."""

    variant_id: str
    allele: Optional[str] = None
    consequence_terms: List[str] = field(default_factory=list)
    impact: Optional[str] = None
    gene_id: Optional[str] = None
    gene_symbol: Optional[str] = None
    transcript_id: Optional[str] = None
    biotype: Optional[str] = None
    protein_position: Optional[str] = None
    amino_acids: Optional[str] = None
    codons: Optional[str] = None
    sift_prediction: Optional[str] = None
    polyphen_prediction: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "allele": self.allele,
            "consequence_terms": self.consequence_terms,
            "impact": self.impact,
            "gene_id": self.gene_id,
            "gene_symbol": self.gene_symbol,
            "transcript_id": self.transcript_id,
            "biotype": self.biotype,
            "protein_position": self.protein_position,
            "amino_acids": self.amino_acids,
            "codons": self.codons,
            "sift_prediction": self.sift_prediction,
            "polyphen_prediction": self.polyphen_prediction,
        }


@dataclass
class BatchResult:
    """Result of a batch operation with detailed tracking."""

    successful: List[Any]
    failed: List[Dict[str, Any]]
    total_requested: int
    total_successful: int
    total_failed: int
    errors: Dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "successful": [
                item.to_dict() if hasattr(item, "to_dict") else item for item in self.successful
            ],
            "failed": self.failed,
            "total_requested": self.total_requested,
            "total_successful": self.total_successful,
            "total_failed": self.total_failed,
            "errors": self.errors,
        }

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
        if self.total_requested == 0:
            return 0.0
        return (self.total_successful / self.total_requested) * 100


@dataclass
class GeneProfile:
    """Comprehensive profile of a gene."""

    gene: GeneInfo
    transcripts: List[TranscriptInfo]
    go_annotations: List[GOAnnotation]
    xrefs: List[CrossReference]
    orthologs: List[HomologyResult]
    paralogs: List[HomologyResult]
    domains: List[ProteinDomain]
    sequence_length: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene": self.gene.to_dict(),
            "transcripts": [t.to_dict() for t in self.transcripts],
            "go_annotations": [g.to_dict() for g in self.go_annotations],
            "xrefs": [x.to_dict() for x in self.xrefs],
            "orthologs": [o.to_dict() for o in self.orthologs],
            "paralogs": [p.to_dict() for p in self.paralogs],
            "domains": [d.to_dict() for d in self.domains],
            "sequence_length": self.sequence_length,
        }


@dataclass
class ComparativeAnalysis:
    """Results of comparative analysis between species."""

    source_species: str
    target_species: str
    source_genes: int
    ortholog_pairs: int
    one_to_one_orthologs: int
    one_to_many_orthologs: int
    paralogs: int
    conservation_rate: float
    top_orthologs: List[HomologyResult] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_species": self.source_species,
            "target_species": self.target_species,
            "source_genes": self.source_genes,
            "ortholog_pairs": self.ortholog_pairs,
            "one_to_one_orthologs": self.one_to_one_orthologs,
            "one_to_many_orthologs": self.one_to_many_orthologs,
            "paralogs": self.paralogs,
            "conservation_rate": self.conservation_rate,
            "top_orthologs": [o.to_dict() for o in self.top_orthologs],
        }


@dataclass
class RegionAnalysis:
    """Analysis of a genomic region."""

    species: str
    chromosome: str
    start: int
    end: int
    length: int
    gene_count: int
    transcript_count: int
    gene_density: float
    biotype_distribution: Dict[str, int]
    strand_distribution: Dict[str, int]
    genes: List[GeneInfo] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "length": self.length,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "gene_density": self.gene_density,
            "biotype_distribution": self.biotype_distribution,
            "strand_distribution": self.strand_distribution,
            "genes": [g.to_dict() for g in self.genes],
        }


@dataclass
class GOEnrichment:
    """GO term enrichment result."""

    go_id: str
    term_name: str
    namespace: str
    gene_count: int
    total_genes: int
    percentage: float
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "gene_count": self.gene_count,
            "total_genes": self.total_genes,
            "percentage": self.percentage,
            "genes": self.genes,
        }


@dataclass
class SpeciesComparison:
    """Comparison of genomic features between two species."""

    species1: str
    species2: str
    species1_gene_count: int
    species2_gene_count: int
    shared_orthologs: int
    species1_unique: int
    species2_unique: int
    jaccard_similarity: float

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species1": self.species1,
            "species2": self.species2,
            "species1_gene_count": self.species1_gene_count,
            "species2_gene_count": self.species2_gene_count,
            "shared_orthologs": self.shared_orthologs,
            "species1_unique": self.species1_unique,
            "species2_unique": self.species2_unique,
            "jaccard_similarity": self.jaccard_similarity,
        }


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


class EnsemblError(Exception):
    """Base exception for Ensembl client errors."""

    pass


class EnsemblConnectionError(EnsemblError):
    """Connection error to Ensembl server."""

    pass


class EnsemblAPIError(EnsemblError):
    """API error from Ensembl server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class EnsemblNotFoundError(EnsemblError):
    """Resource not found error."""

    pass


class EnsemblRateLimitError(EnsemblError):
    """Rate limit exceeded error."""

    pass


class EnsemblPlantsClient:
    """
    Ensembl Plants / Gramene REST API client.

    Provides access to plant genomic data through the Ensembl REST API.

    Features:
    - Gene lookup by ID or symbol
    - Cross-references (GO terms, external databases)
    - Homology/orthology queries
    - Rate limiting (15 req/sec)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = EnsemblPlantsClient()

        # Lookup a gene
        gene = client.lookup_gene("Zm00001eb000010")
        print(f"Gene: {gene.display_name}")
        print(f"Location: {gene.location}")

        # Get GO annotations
        go_terms = client.get_go_annotations("Zm00001eb000010")
        for go in go_terms:
            print(f"  {go.go_id}: {go.term_name}")

        # Find orthologs
        orthologs = client.get_homology("Zm00001eb000010", target_species="oryza_sativa")
    """

    def __init__(
        self,
        server: EnsemblServer = EnsemblServer.ENSEMBL_PLANTS,
        config: Optional[EnsemblConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize Ensembl Plants client.

        Args:
            server: The Ensembl server to connect to
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.server = server
        self.config = config or SERVER_CONFIGS[server]

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = polite_retry(
            self.config.max_retries,
            self.config.retry_backoff,
            self.config.retry_statuses,
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers (Ensembl recommends content-type header)
        self.session.headers.update(
            {
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": f"agbiodata-mcp (+{PROJECT_URL})",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None
        self._flights = SingleFlight()

        logger.info(f"Initialized Ensembl client for {server.value} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """Make a request; concurrent identical cached GETs share one fetch (spec 014)."""
        if self.cache and method == "GET":
            key = self.cache._make_key(f"{self.config.base_url}/{endpoint}", params)
            return self._flights.do(key, lambda: self._request_once(endpoint, params, method, data))
        return self._request_once(endpoint, params, method, data)

    def _request_once(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """
        Make an HTTP request to the Ensembl REST API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests

        Returns:
            Parsed JSON response

        Raises:
            EnsemblConnectionError: On connection failure
            EnsemblAPIError: On API error
            EnsemblNotFoundError: When resource not found
            EnsemblRateLimitError: When rate limited
        """
        # Identifiers are interpolated into the path; refuse anything that could
        # address a different endpoint or inject query parameters.
        path = endpoint.split("?", 1)[0]
        if "?" in endpoint or "#" in endpoint or any(seg in ("..", ".") for seg in path.split("/")):
            raise EnsemblAPIError(f"Invalid identifier in request path: {endpoint!r}", 400)
        url = f"{self.config.base_url}/{endpoint}"

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Don't contact a host that has asked us to back off
        host = urlsplit(url).netloc
        wait = COOLDOWNS.remaining(host)
        if wait > 0:
            raise EnsemblRateLimitError(
                f"{host} asked clients to back off; retry after {int(wait) + 1} seconds."
            )

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=timeouts(self.config.timeout),
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    timeout=timeouts(self.config.timeout),
                )

            # Back off from the whole host when it asks (429, or 503 + Retry-After)
            backoff = retry_after_seconds(response.status_code, response.headers)
            if backoff is not None:
                COOLDOWNS.trip(host, backoff)
                raise EnsemblRateLimitError(
                    f"{host} returned {response.status_code}; "
                    f"retry after {int(backoff)} seconds."
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise EnsemblNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 400:
                # Bad request - try to get error message
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", str(response.text))
                except:
                    error_msg = response.text
                raise EnsemblAPIError(f"Bad request: {error_msg}", status_code=400)

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise EnsemblConnectionError(f"Failed to connect to {self.server.value}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise EnsemblConnectionError(f"Request timeout for {self.server.value}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise EnsemblAPIError(
                f"HTTP error: {e}",
                status_code=e.response.status_code if e.response is not None else None,
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise EnsemblAPIError(f"Invalid JSON response: {e}")

    # =========================================================================
    # Information Endpoints
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the Ensembl REST API is available.

        Returns:
            True if API is available, False otherwise
        """
        try:
            result = self._make_request("info/ping")
            return result.get("ping", 0) == 1
        except EnsemblError:
            return False

    def get_species_list(self, division: str = "EnsemblPlants") -> List[Dict[str, Any]]:
        """
        Get list of available species.

        Args:
            division: Ensembl division (default: EnsemblPlants)

        Returns:
            List of species info dicts
        """
        result = self._make_request("info/species", params={"division": division})
        return result.get("species", [])

    def get_available_plant_species(self) -> Dict[str, str]:
        """
        Get dictionary of available plant species.

        Returns:
            Dict mapping common name to species name
        """
        species_list = self.get_species_list()
        result = {}
        for sp in species_list:
            name = sp.get("name", "")
            display = sp.get("display_name", sp.get("common_name", name))
            result[display.lower()] = name
        return result

    # =========================================================================
    # Lookup Endpoints
    # =========================================================================

    def lookup_gene(
        self,
        gene_id: str,
        expand: bool = False,
        species: Optional[str] = None,
        db_type: Optional[str] = None,
    ) -> GeneInfo:
        """
        Look up a gene by its Ensembl stable ID.

        Args:
            gene_id: Ensembl gene stable ID (e.g., "Zm00001eb000010")
            expand: Include transcripts, exons, translations
            species: Species name (required for some IDs)
            db_type: Database type (core, otherfeatures)

        Returns:
            GeneInfo object with gene details

        Raises:
            EnsemblNotFoundError: If gene not found
        """
        params = {"expand": 1 if expand else 0}
        if species:
            params["species"] = species
        if db_type:
            params["db_type"] = db_type

        result = self._make_request(f"lookup/id/{gene_id}", params=params)

        return GeneInfo(
            id=result.get("id", gene_id),
            display_name=result.get("display_name"),
            description=result.get("description"),
            species=result.get("species"),
            biotype=result.get("biotype"),
            object_type=result.get("object_type"),
            logic_name=result.get("logic_name"),
            db_type=result.get("db_type"),
            source=result.get("source"),
            version=result.get("version"),
            seq_region_name=result.get("seq_region_name"),
            start=result.get("start"),
            end=result.get("end"),
            strand=result.get("strand"),
            assembly_name=result.get("assembly_name"),
            transcripts=result.get("Transcript", []),
        )

    def lookup_symbol(
        self,
        species: str,
        symbol: str,
        expand: bool = False,
    ) -> GeneInfo:
        """
        Look up a gene by symbol/name within a species.

        Args:
            species: Species name (e.g., "zea_mays", "oryza_sativa")
            symbol: Gene symbol or name
            expand: Include transcripts, etc.

        Returns:
            GeneInfo object

        Raises:
            EnsemblNotFoundError: If gene not found
        """
        params = {"expand": 1 if expand else 0}
        result = self._make_request(f"lookup/symbol/{species}/{symbol}", params=params)

        return GeneInfo(
            id=result.get("id"),
            display_name=result.get("display_name"),
            description=result.get("description"),
            species=result.get("species"),
            biotype=result.get("biotype"),
            object_type=result.get("object_type"),
            seq_region_name=result.get("seq_region_name"),
            start=result.get("start"),
            end=result.get("end"),
            strand=result.get("strand"),
            assembly_name=result.get("assembly_name"),
            transcripts=result.get("Transcript", []),
        )

    def lookup_genes_batch(
        self,
        gene_ids: List[str],
        expand: bool = False,
        species: Optional[str] = None,
    ) -> Dict[str, GeneInfo]:
        """
        Look up multiple genes by their IDs (batch query).

        Args:
            gene_ids: List of Ensembl gene IDs (max 1000)
            expand: Include transcripts
            species: Species hint

        Returns:
            Dict mapping gene ID to GeneInfo
        """
        if len(gene_ids) > 1000:
            raise ValueError("Maximum 1000 IDs per batch request")

        params = {"expand": 1 if expand else 0}
        if species:
            params["species"] = species

        result = self._make_request(
            "lookup/id",
            method="POST",
            params=params,
            data={"ids": gene_ids},
        )

        genes = {}
        for gene_id, data in result.items():
            if data:  # Skip nulls for not found IDs
                genes[gene_id] = GeneInfo(
                    id=data.get("id", gene_id),
                    display_name=data.get("display_name"),
                    description=data.get("description"),
                    species=data.get("species"),
                    biotype=data.get("biotype"),
                    object_type=data.get("object_type"),
                    seq_region_name=data.get("seq_region_name"),
                    start=data.get("start"),
                    end=data.get("end"),
                    strand=data.get("strand"),
                    assembly_name=data.get("assembly_name"),
                )

        return genes

    # =========================================================================
    # Cross-Reference (Xref) Endpoints
    # =========================================================================

    def get_xrefs(
        self,
        gene_id: str,
        external_db: Optional[str] = None,
        all_levels: bool = False,
    ) -> List[CrossReference]:
        """
        Get external cross-references for a gene.

        Args:
            gene_id: Ensembl gene ID
            external_db: Filter by external database (e.g., "GO", "UniProt")
            all_levels: Include indirect xrefs through transcripts/translations

        Returns:
            List of CrossReference objects
        """
        params = {"all_levels": 1 if all_levels else 0}
        if external_db:
            params["external_db"] = external_db

        result = self._make_request(f"xrefs/id/{gene_id}", params=params)

        xrefs = []
        for item in result:
            xrefs.append(
                CrossReference(
                    primary_id=item.get("primary_id", ""),
                    display_id=item.get("display_id", ""),
                    dbname=item.get("dbname", ""),
                    db_display_name=item.get("db_display_name"),
                    description=item.get("description"),
                    info_type=item.get("info_type"),
                    info_text=item.get("info_text"),
                    synonyms=item.get("synonyms", []),
                    version=item.get("version"),
                )
            )

        return xrefs

    def get_xrefs_by_symbol(
        self,
        species: str,
        symbol: str,
        external_db: Optional[str] = None,
    ) -> List[CrossReference]:
        """
        Get external cross-references by gene symbol.

        Args:
            species: Species name
            symbol: Gene symbol
            external_db: Filter by external database

        Returns:
            List of CrossReference objects
        """
        params = {}
        if external_db:
            params["external_db"] = external_db

        result = self._make_request(f"xrefs/symbol/{species}/{symbol}", params=params)

        xrefs = []
        for item in result:
            xrefs.append(
                CrossReference(
                    primary_id=item.get("primary_id", ""),
                    display_id=item.get("display_id", ""),
                    dbname=item.get("dbname", ""),
                    db_display_name=item.get("db_display_name"),
                    description=item.get("description"),
                )
            )

        return xrefs

    def get_go_annotations(
        self,
        gene_id: str,
    ) -> List[GOAnnotation]:
        """
        Get Gene Ontology annotations for a gene.

        This is a convenience method that filters xrefs for GO terms.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of GOAnnotation objects
        """
        xrefs = self.get_xrefs(gene_id, external_db="GO", all_levels=True)

        go_annotations = []
        for xref in xrefs:
            if xref.dbname == "GO":
                # Parse namespace from description if available
                namespace = None
                if xref.info_text:
                    if "biological_process" in xref.info_text.lower():
                        namespace = "biological_process"
                    elif "molecular_function" in xref.info_text.lower():
                        namespace = "molecular_function"
                    elif "cellular_component" in xref.info_text.lower():
                        namespace = "cellular_component"

                go_annotations.append(
                    GOAnnotation(
                        go_id=xref.primary_id,
                        term_name=xref.description or xref.display_id,
                        namespace=namespace,
                        evidence_code=xref.info_type,
                    )
                )

        return go_annotations

    # =========================================================================
    # Homology Endpoints
    # =========================================================================

    def get_homology(
        self,
        gene_id: str,
        species: Optional[str] = None,
        target_species: Optional[str] = None,
        target_taxon: Optional[int] = None,
        homology_type: Optional[str] = None,
        sequence: str = "none",
        aligned: bool = False,
        compara: str = "plants",
    ) -> List[HomologyResult]:
        """
        Get homology/orthology information for a gene.

        Args:
            gene_id: Ensembl gene ID
            species: Source species name (if not provided, will be looked up)
            target_species: Filter by target species (e.g., "oryza_sativa")
            target_taxon: Filter by target taxon ID
            homology_type: Filter by type (orthologues, paralogues, projections, all)
            sequence: Include sequences (none, cdna, protein)
            aligned: Return aligned sequences
            compara: Comparative genomics database (plants, default)

        Returns:
            List of HomologyResult objects
        """
        # The homology endpoint requires species in the path
        # If not provided, look it up from the gene
        if species is None:
            try:
                gene_info = self.lookup_gene(gene_id)
                species = gene_info.species
            except EnsemblNotFoundError:
                raise EnsemblAPIError(
                    f"Could not determine species for gene {gene_id}. "
                    "Please provide the species parameter."
                )

        if not species:
            raise EnsemblAPIError(
                f"Could not determine species for gene {gene_id}. "
                "Please provide the species parameter."
            )

        params = {
            "sequence": sequence,
            "aligned": 1 if aligned else 0,
            "compara": compara,
        }
        if target_species:
            params["target_species"] = target_species
        if target_taxon:
            params["target_taxon"] = target_taxon
        if homology_type:
            params["type"] = homology_type

        result = self._make_request(f"homology/id/{species}/{gene_id}", params=params)

        homologies = []

        # Navigate the response structure
        data = result.get("data", [])
        for item in data:
            homology_list = item.get("homologies", [])
            source_id = item.get("id")

            for hom in homology_list:
                # Source info
                source = hom.get("source", {})
                # Target info
                target = hom.get("target", {})

                homologies.append(
                    HomologyResult(
                        id=hom.get("id", ""),
                        type=hom.get("type", ""),
                        method_link_type=hom.get("method_link_type"),
                        taxonomy_level=hom.get("taxonomy_level"),
                        source_id=source.get("id", source_id),
                        source_species=source.get("species"),
                        source_protein_id=source.get("protein_id"),
                        target_id=target.get("id"),
                        target_species=target.get("species"),
                        target_protein_id=target.get("protein_id"),
                        target_description=target.get("description"),
                        perc_id=target.get("perc_id"),
                        perc_pos=target.get("perc_pos"),
                        cigar_line=target.get("cigar_line"),
                        dn_ds=hom.get("dn_ds"),
                    )
                )

        return homologies

    def get_homology_by_symbol(
        self,
        species: str,
        symbol: str,
        target_species: Optional[str] = None,
        homology_type: Optional[str] = None,
        compara: str = "plants",
    ) -> List[HomologyResult]:
        """
        Get homology information by gene symbol.

        Args:
            species: Source species name
            symbol: Gene symbol
            target_species: Filter by target species
            homology_type: Filter by type
            compara: Comparative genomics database

        Returns:
            List of HomologyResult objects
        """
        params = {"compara": compara}
        if target_species:
            params["target_species"] = target_species
        if homology_type:
            params["type"] = homology_type

        result = self._make_request(f"homology/symbol/{species}/{symbol}", params=params)

        homologies = []
        data = result.get("data", [])
        for item in data:
            for hom in item.get("homologies", []):
                source = hom.get("source", {})
                target = hom.get("target", {})

                homologies.append(
                    HomologyResult(
                        id=hom.get("id", ""),
                        type=hom.get("type", ""),
                        method_link_type=hom.get("method_link_type"),
                        taxonomy_level=hom.get("taxonomy_level"),
                        source_id=source.get("id"),
                        source_species=source.get("species"),
                        target_id=target.get("id"),
                        target_species=target.get("species"),
                        target_description=target.get("description"),
                        perc_id=target.get("perc_id"),
                        perc_pos=target.get("perc_pos"),
                        dn_ds=hom.get("dn_ds"),
                    )
                )

        return homologies

    def get_orthologs(
        self,
        gene_id: str,
        species: Optional[str] = None,
        target_species: Optional[str] = None,
        compara: str = "plants",
    ) -> List[HomologyResult]:
        """
        Convenience method to get orthologs only.

        Args:
            gene_id: Ensembl gene ID
            species: Source species name (if not provided, will be looked up)
            target_species: Filter by target species
            compara: Comparative genomics database

        Returns:
            List of ortholog HomologyResult objects
        """
        return self.get_homology(
            gene_id,
            species=species,
            target_species=target_species,
            homology_type="orthologues",
            compara=compara,
        )

    def get_paralogs(
        self,
        gene_id: str,
        species: Optional[str] = None,
        compara: str = "plants",
    ) -> List[HomologyResult]:
        """
        Convenience method to get paralogs only.

        Args:
            gene_id: Ensembl gene ID
            species: Source species name (if not provided, will be looked up)
            compara: Comparative genomics database

        Returns:
            List of paralog HomologyResult objects
        """
        return self.get_homology(
            gene_id,
            species=species,
            homology_type="paralogues",
            compara=compara,
        )

    # =========================================================================
    # Sequence Endpoints
    # =========================================================================

    def get_sequence(
        self,
        gene_id: str,
        seq_type: str = "genomic",
        expand_5prime: int = 0,
        expand_3prime: int = 0,
    ) -> Dict[str, Any]:
        """
        Get sequence for a gene.

        Args:
            gene_id: Ensembl gene ID
            seq_type: Sequence type (genomic, cdna, cds, protein)
            expand_5prime: Expand 5' end by N bases
            expand_3prime: Expand 3' end by N bases

        Returns:
            Dict with sequence info including 'seq' key
        """
        params = {
            "type": seq_type,
            "expand_5prime": expand_5prime,
            "expand_3prime": expand_3prime,
        }

        # Need to accept text for sequence endpoint

        return self._make_request(f"sequence/id/{gene_id}", params=params)

    # =========================================================================
    # Search/Discovery Methods
    # =========================================================================

    def search_gene(
        self,
        query: str,
        species: str,
    ) -> List[GeneInfo]:
        """
        Search for genes by name/symbol using xrefs endpoint.

        Args:
            query: Search query (gene name or symbol)
            species: Species to search in

        Returns:
            List of matching GeneInfo objects
        """
        try:
            # Try direct symbol lookup first
            gene = self.lookup_symbol(species, query)
            return [gene]
        except EnsemblNotFoundError:
            pass

        # Try xrefs/name endpoint
        try:
            result = self._make_request(f"xrefs/name/{species}/{query}")
            genes = []
            seen_ids = set()

            for item in result:
                ensembl_id = item.get("id")
                if ensembl_id and ensembl_id not in seen_ids and item.get("type") == "gene":
                    seen_ids.add(ensembl_id)
                    try:
                        gene = self.lookup_gene(ensembl_id)
                        genes.append(gene)
                    except EnsemblNotFoundError:
                        pass

            return genes
        except EnsemblNotFoundError:
            return []

    # =========================================================================
    # Overlap / Region Endpoints
    # =========================================================================

    def get_overlap_region(
        self,
        species: str,
        region: str,
        feature_type: str = "gene",
        biotype: Optional[str] = None,
        logic_name: Optional[str] = None,
        so_term: Optional[str] = None,
    ) -> List[OverlapFeature]:
        """
        Get features overlapping a genomic region.

        Args:
            species: Species name (e.g., "zea_mays")
            region: Region in format "chr:start-end" or "chr:start-end:strand"
            feature_type: Type of feature (gene, transcript, cds, exon, repeat,
                         simple, misc, variation, somatic_variation,
                         structural_variation, somatic_structural_variation,
                         constrained, regulatory, motif, chipseq, array_probe)
            biotype: Filter by biotype
            logic_name: Filter by logic_name (analysis name)
            so_term: Filter by Sequence Ontology term

        Returns:
            List of OverlapFeature objects
        """
        params = {"feature": feature_type}
        if biotype:
            params["biotype"] = biotype
        if logic_name:
            params["logic_name"] = logic_name
        if so_term:
            params["so_term"] = so_term

        result = self._make_request(f"overlap/region/{species}/{region}", params=params)

        features = []
        for item in result:
            features.append(
                OverlapFeature(
                    id=item.get("id", item.get("gene_id", "")),
                    feature_type=item.get("feature_type", feature_type),
                    biotype=item.get("biotype"),
                    external_name=item.get("external_name"),
                    description=item.get("description"),
                    seq_region_name=item.get("seq_region_name"),
                    start=item.get("start"),
                    end=item.get("end"),
                    strand=item.get("strand"),
                    source=item.get("source"),
                )
            )

        return features

    def get_genes_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        biotype: Optional[str] = None,
    ) -> List[GeneInfo]:
        """
        Get genes within a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position
            biotype: Optional biotype filter

        Returns:
            List of GeneInfo objects
        """
        region = f"{chromosome}:{start}-{end}"
        features = self.get_overlap_region(species, region, "gene", biotype=biotype)

        genes = []
        for f in features:
            genes.append(
                GeneInfo(
                    id=f.id,
                    display_name=f.external_name,
                    description=f.description,
                    species=species,
                    biotype=f.biotype,
                    object_type="Gene",
                    seq_region_name=f.seq_region_name,
                    start=f.start,
                    end=f.end,
                    strand=f.strand,
                )
            )

        return genes

    def get_transcripts_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> List[TranscriptInfo]:
        """
        Get transcripts within a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            List of TranscriptInfo objects
        """
        region = f"{chromosome}:{start}-{end}"
        features = self.get_overlap_region(species, region, "transcript")

        transcripts = []
        for f in features:
            transcripts.append(
                TranscriptInfo(
                    id=f.id,
                    display_name=f.external_name,
                    biotype=f.biotype,
                    seq_region_name=f.seq_region_name,
                    start=f.start,
                    end=f.end,
                    strand=f.strand,
                )
            )

        return transcripts

    def get_variants_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        consequence_type: Optional[str] = None,
    ) -> List[OverlapFeature]:
        """
        Get variants within a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position
            consequence_type: Filter by consequence type

        Returns:
            List of variant features
        """
        region = f"{chromosome}:{start}-{end}"
        params = {"feature": "variation"}
        if consequence_type:
            params["so_term"] = consequence_type

        result = self._make_request(f"overlap/region/{species}/{region}", params=params)

        variants = []
        for item in result:
            variants.append(
                OverlapFeature(
                    id=item.get("id", ""),
                    feature_type="variation",
                    seq_region_name=item.get("seq_region_name"),
                    start=item.get("start"),
                    end=item.get("end"),
                    strand=item.get("strand"),
                    source=item.get("source"),
                )
            )

        return variants

    def get_regulatory_features_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> List[RegulatoryFeature]:
        """
        Get regulatory features within a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            List of RegulatoryFeature objects
        """
        region = f"{chromosome}:{start}-{end}"
        params = {"feature": "regulatory"}

        try:
            result = self._make_request(f"overlap/region/{species}/{region}", params=params)

            features = []
            for item in result:
                features.append(
                    RegulatoryFeature(
                        id=item.get("id", ""),
                        feature_type=item.get("feature_type"),
                        description=item.get("description"),
                        seq_region_name=item.get("seq_region_name"),
                        start=item.get("start"),
                        end=item.get("end"),
                        strand=item.get("strand"),
                        bound_start=item.get("bound_start"),
                        bound_end=item.get("bound_end"),
                    )
                )

            return features
        except EnsemblAPIError:
            return []

    # =========================================================================
    # Transcript and Protein Endpoints
    # =========================================================================

    def get_gene_transcripts(
        self,
        gene_id: str,
    ) -> List[TranscriptInfo]:
        """
        Get all transcripts for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of TranscriptInfo objects
        """
        gene = self.lookup_gene(gene_id, expand=True)

        transcripts = []
        for t in gene.transcripts:
            transcripts.append(
                TranscriptInfo(
                    id=t.get("id"),
                    display_name=t.get("display_name"),
                    biotype=t.get("biotype"),
                    is_canonical=t.get("is_canonical", False),
                    parent_gene=gene_id,
                    seq_region_name=t.get("seq_region_name"),
                    start=t.get("start"),
                    end=t.get("end"),
                    strand=t.get("strand"),
                    version=t.get("version"),
                    exon_count=len(t.get("Exon", [])),
                )
            )

        return transcripts

    def lookup_transcript(
        self,
        transcript_id: str,
        expand: bool = False,
    ) -> Dict[str, Any]:
        """
        Look up a transcript by its ID.

        Args:
            transcript_id: Ensembl transcript ID
            expand: Include exons and translation

        Returns:
            Transcript data dict
        """
        params = {"expand": 1 if expand else 0}
        return self._make_request(f"lookup/id/{transcript_id}", params=params)

    def get_protein_domains(
        self,
        protein_id: str,
    ) -> List[ProteinDomain]:
        """
        Get protein domain features.

        Args:
            protein_id: Ensembl protein ID

        Returns:
            List of ProteinDomain objects
        """
        try:
            result = self._make_request(
                f"overlap/translation/{protein_id}", params={"feature": "protein_feature"}
            )

            domains = []
            for item in result:
                domains.append(
                    ProteinDomain(
                        id=item.get("id", ""),
                        name=item.get("hit_name"),
                        description=item.get("description"),
                        database=item.get("type"),
                        start=item.get("start"),
                        end=item.get("end"),
                        interpro_id=item.get("interpro"),
                    )
                )

            return domains
        except EnsemblAPIError:
            return []

    def get_protein_features(
        self,
        protein_id: str,
        feature_type: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get all features for a protein.

        Args:
            protein_id: Ensembl protein ID
            feature_type: Optional type filter (protein_feature, residue_overlap, etc.)

        Returns:
            List of feature dictionaries
        """
        params = {}
        if feature_type:
            params["feature"] = feature_type

        return self._make_request(f"overlap/translation/{protein_id}", params=params)

    # =========================================================================
    # Variation Endpoints
    # =========================================================================

    def get_variant(
        self,
        species: str,
        variant_id: str,
    ) -> VariantInfo:
        """
        Get variant information by ID.

        Args:
            species: Species name
            variant_id: Variant identifier (e.g., rs1234)

        Returns:
            VariantInfo object
        """
        result = self._make_request(f"variation/{species}/{variant_id}")

        return VariantInfo(
            id=result.get("name", variant_id),
            source=result.get("source"),
            assembly_name=(
                result.get("mappings", [{}])[0].get("assembly_name")
                if result.get("mappings")
                else None
            ),
            seq_region_name=(
                result.get("mappings", [{}])[0].get("seq_region_name")
                if result.get("mappings")
                else None
            ),
            start=result.get("mappings", [{}])[0].get("start") if result.get("mappings") else None,
            end=result.get("mappings", [{}])[0].get("end") if result.get("mappings") else None,
            strand=(
                result.get("mappings", [{}])[0].get("strand") if result.get("mappings") else None
            ),
            allele_string=(
                result.get("mappings", [{}])[0].get("allele_string")
                if result.get("mappings")
                else None
            ),
            ancestral_allele=result.get("ancestral_allele"),
            minor_allele=result.get("minor_allele"),
            minor_allele_freq=result.get("MAF"),
            clinical_significance=result.get("clinical_significance", []),
        )

    def get_variant_consequences(
        self,
        species: str,
        variant_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get consequences for a variant.

        Args:
            species: Species name
            variant_id: Variant identifier

        Returns:
            List of consequence dictionaries
        """
        try:
            return self._make_request(
                f"variation/{species}/{variant_id}", params={"phenotypes": 1, "pops": 1}
            )
        except EnsemblAPIError:
            return []

    def get_variants_batch(
        self,
        species: str,
        variant_ids: List[str],
    ) -> Dict[str, VariantInfo]:
        """
        Get multiple variants in a batch.

        Args:
            species: Species name
            variant_ids: List of variant IDs (max 200)

        Returns:
            Dict mapping variant ID to VariantInfo
        """
        if len(variant_ids) > 200:
            raise ValueError("Maximum 200 variants per batch request")

        result = self._make_request(
            f"variation/{species}",
            method="POST",
            data={"ids": variant_ids},
        )

        variants = {}
        for vid, data in result.items():
            if data:
                mapping = data.get("mappings", [{}])[0] if data.get("mappings") else {}
                variants[vid] = VariantInfo(
                    id=data.get("name", vid),
                    source=data.get("source"),
                    assembly_name=mapping.get("assembly_name"),
                    seq_region_name=mapping.get("seq_region_name"),
                    start=mapping.get("start"),
                    end=mapping.get("end"),
                    strand=mapping.get("strand"),
                    allele_string=mapping.get("allele_string"),
                    ancestral_allele=data.get("ancestral_allele"),
                    minor_allele=data.get("minor_allele"),
                    minor_allele_freq=data.get("MAF"),
                    clinical_significance=data.get("clinical_significance", []),
                )

        return variants

    # =========================================================================
    # VEP (Variant Effect Predictor) Endpoints
    # =========================================================================

    def vep_by_id(
        self,
        species: str,
        variant_id: str,
        canonical: bool = True,
        protein: bool = True,
        domains: bool = True,
    ) -> List[VEPResult]:
        """
        Run Variant Effect Predictor on a variant.

        Args:
            species: Species name
            variant_id: Variant identifier
            canonical: Only return results for canonical transcript
            protein: Include protein-level consequences
            domains: Include domain annotations

        Returns:
            List of VEPResult objects
        """
        params = {
            "canonical": 1 if canonical else 0,
            "protein": 1 if protein else 0,
            "domains": 1 if domains else 0,
        }

        result = self._make_request(f"vep/{species}/id/{variant_id}", params=params)

        vep_results = []
        for item in result:
            for tc in item.get("transcript_consequences", []):
                vep_results.append(
                    VEPResult(
                        variant_id=item.get("id", variant_id),
                        allele=item.get("allele_string"),
                        consequence_terms=tc.get("consequence_terms", []),
                        impact=tc.get("impact"),
                        gene_id=tc.get("gene_id"),
                        gene_symbol=tc.get("gene_symbol"),
                        transcript_id=tc.get("transcript_id"),
                        biotype=tc.get("biotype"),
                        protein_position=tc.get("protein_start"),
                        amino_acids=tc.get("amino_acids"),
                        codons=tc.get("codons"),
                        sift_prediction=tc.get("sift_prediction"),
                        polyphen_prediction=tc.get("polyphen_prediction"),
                    )
                )

        return vep_results

    def vep_by_hgvs(
        self,
        species: str,
        hgvs_notation: str,
    ) -> List[VEPResult]:
        """
        Run VEP using HGVS notation.

        Args:
            species: Species name
            hgvs_notation: HGVS notation (e.g., "ENST00000366667:c.803C>T")

        Returns:
            List of VEPResult objects
        """
        result = self._make_request(f"vep/{species}/hgvs/{hgvs_notation}")

        vep_results = []
        for item in result:
            for tc in item.get("transcript_consequences", []):
                vep_results.append(
                    VEPResult(
                        variant_id=item.get("id", hgvs_notation),
                        allele=item.get("allele_string"),
                        consequence_terms=tc.get("consequence_terms", []),
                        impact=tc.get("impact"),
                        gene_id=tc.get("gene_id"),
                        gene_symbol=tc.get("gene_symbol"),
                        transcript_id=tc.get("transcript_id"),
                        biotype=tc.get("biotype"),
                        protein_position=tc.get("protein_start"),
                        amino_acids=tc.get("amino_acids"),
                        codons=tc.get("codons"),
                    )
                )

        return vep_results

    def vep_by_region(
        self,
        species: str,
        region: str,
        allele: str,
    ) -> List[VEPResult]:
        """
        Run VEP on a genomic region.

        Args:
            species: Species name
            region: Region in format "chr:start-end:strand"
            allele: Alternate allele

        Returns:
            List of VEPResult objects
        """
        result = self._make_request(f"vep/{species}/region/{region}/{allele}")

        vep_results = []
        for item in result:
            for tc in item.get("transcript_consequences", []):
                vep_results.append(
                    VEPResult(
                        variant_id=item.get("id", region),
                        allele=allele,
                        consequence_terms=tc.get("consequence_terms", []),
                        impact=tc.get("impact"),
                        gene_id=tc.get("gene_id"),
                        gene_symbol=tc.get("gene_symbol"),
                        transcript_id=tc.get("transcript_id"),
                        biotype=tc.get("biotype"),
                        protein_position=tc.get("protein_start"),
                        amino_acids=tc.get("amino_acids"),
                        codons=tc.get("codons"),
                    )
                )

        return vep_results

    # =========================================================================
    # Gene Tree Endpoints
    # =========================================================================

    def get_gene_tree(
        self,
        gene_id: str,
        compara: str = "plants",
        sequence: str = "none",
        aligned: bool = False,
    ) -> Dict[str, Any]:
        """
        Get gene tree for a gene.

        Args:
            gene_id: Ensembl gene ID
            compara: Comparative genomics database
            sequence: Include sequences (none, cdna, protein)
            aligned: Return aligned sequences

        Returns:
            Gene tree data
        """
        params = {
            "compara": compara,
            "sequence": sequence,
            "aligned": 1 if aligned else 0,
            "nh_format": "simple",
        }

        return self._make_request(f"genetree/member/id/{gene_id}", params=params)

    def get_gene_tree_members(
        self,
        gene_id: str,
        compara: str = "plants",
    ) -> List[GeneTreeMember]:
        """
        Get members of a gene tree.

        Args:
            gene_id: Ensembl gene ID
            compara: Comparative genomics database

        Returns:
            List of GeneTreeMember objects
        """
        tree = self.get_gene_tree(gene_id, compara=compara)

        members = []

        def extract_members(node):
            if "id" in node and "type" not in node:  # Leaf node
                members.append(
                    GeneTreeMember(
                        id=node.get("id", {}).get("accession", ""),
                        species=node.get("taxonomy", {}).get("scientific_name"),
                        protein_id=(
                            node.get("sequence", {}).get("id", [{}])[0].get("accession")
                            if node.get("sequence")
                            else None
                        ),
                        branch_length=node.get("branch_length"),
                    )
                )
            for child in node.get("children", []):
                extract_members(child)

        if "tree" in tree:
            extract_members(tree["tree"])

        return members

    def get_gene_tree_orthology(
        self,
        gene_id: str,
        target_species: Optional[str] = None,
        compara: str = "plants",
    ) -> List[Dict[str, Any]]:
        """
        Get orthology information from gene tree.

        Args:
            gene_id: Ensembl gene ID
            target_species: Filter by target species
            compara: Comparative genomics database

        Returns:
            List of orthology relationships
        """
        params = {
            "compara": compara,
            "type": "orthologues",
        }
        if target_species:
            params["target_species"] = target_species

        result = self._make_request(f"genetree/member/id/{gene_id}", params=params)

        orthologies = []
        for item in result.get("data", []):
            for hom in item.get("homologies", []):
                orthologies.append(
                    {
                        "type": hom.get("type"),
                        "source_id": hom.get("source", {}).get("id"),
                        "source_species": hom.get("source", {}).get("species"),
                        "target_id": hom.get("target", {}).get("id"),
                        "target_species": hom.get("target", {}).get("species"),
                        "perc_id": hom.get("target", {}).get("perc_id"),
                        "taxonomy_level": hom.get("taxonomy_level"),
                    }
                )

        return orthologies

    # =========================================================================
    # Assembly and Mapping Endpoints
    # =========================================================================

    def get_assembly_info(
        self,
        species: str,
    ) -> AssemblyInfo:
        """
        Get assembly information for a species.

        Args:
            species: Species name

        Returns:
            AssemblyInfo object
        """
        result = self._make_request(f"info/assembly/{species}")

        return AssemblyInfo(
            assembly_name=result.get("assembly_name", ""),
            assembly_date=result.get("assembly_date"),
            assembly_accession=result.get("assembly_accession"),
            coord_system_versions=result.get("coord_system_versions", []),
            top_level_region=result.get("top_level_region"),
            karyotype=result.get("karyotype", []),
            genebuild_method=result.get("genebuild_method"),
            genebuild_last_update=result.get("genebuild_last_geneset_update"),
        )

    def get_assembly_regions(
        self,
        species: str,
        coord_system: str = "chromosome",
    ) -> List[Dict[str, Any]]:
        """
        Get list of regions (chromosomes) for an assembly.

        Args:
            species: Species name
            coord_system: Coordinate system (chromosome, scaffold, etc.)

        Returns:
            List of region dictionaries
        """
        result = self._make_request(f"info/assembly/{species}", params={"bands": 0})
        return result.get("top_level_region", [])

    def map_coordinates(
        self,
        species: str,
        source_region: str,
        target_assembly: str,
    ) -> List[Dict[str, Any]]:
        """
        Map coordinates between assemblies.

        Args:
            species: Species name
            source_region: Source region in format "asm_name/region_name:start-end:strand"
            target_assembly: Target assembly name

        Returns:
            List of mapped regions
        """
        result = self._make_request(f"map/{species}/{source_region}/{target_assembly}")
        return result.get("mappings", [])

    def map_cdna_to_genomic(
        self,
        transcript_id: str,
        cdna_start: int,
        cdna_end: int,
    ) -> List[Dict[str, Any]]:
        """
        Map cDNA coordinates to genomic coordinates.

        Args:
            transcript_id: Ensembl transcript ID
            cdna_start: Start position in cDNA
            cdna_end: End position in cDNA

        Returns:
            List of mapped genomic regions
        """
        region = f"{cdna_start}..{cdna_end}"
        result = self._make_request(f"map/cdna/{transcript_id}/{region}")
        return result.get("mappings", [])

    def map_cds_to_genomic(
        self,
        transcript_id: str,
        cds_start: int,
        cds_end: int,
    ) -> List[Dict[str, Any]]:
        """
        Map CDS coordinates to genomic coordinates.

        Args:
            transcript_id: Ensembl transcript ID
            cds_start: Start position in CDS
            cds_end: End position in CDS

        Returns:
            List of mapped genomic regions
        """
        region = f"{cds_start}..{cds_end}"
        result = self._make_request(f"map/cds/{transcript_id}/{region}")
        return result.get("mappings", [])

    def map_protein_to_genomic(
        self,
        protein_id: str,
        protein_start: int,
        protein_end: int,
    ) -> List[Dict[str, Any]]:
        """
        Map protein coordinates to genomic coordinates.

        Args:
            protein_id: Ensembl protein ID
            protein_start: Start position in protein
            protein_end: End position in protein

        Returns:
            List of mapped genomic regions
        """
        region = f"{protein_start}..{protein_end}"
        result = self._make_request(f"map/translation/{protein_id}/{region}")
        return result.get("mappings", [])

    # =========================================================================
    # Ontology Endpoints
    # =========================================================================

    def lookup_ontology_term(
        self,
        term_id: str,
    ) -> Dict[str, Any]:
        """
        Get ontology term information.

        Args:
            term_id: Ontology term ID (e.g., "GO:0005524")

        Returns:
            Ontology term data
        """
        return self._make_request(f"ontology/id/{term_id}")

    def get_ontology_ancestors(
        self,
        term_id: str,
        ontology: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get ancestor terms of an ontology term.

        Args:
            term_id: Ontology term ID
            ontology: Filter by ontology (GO, SO, etc.)

        Returns:
            List of ancestor terms
        """
        params = {}
        if ontology:
            params["ontology"] = ontology

        return self._make_request(f"ontology/ancestors/{term_id}", params=params)

    def get_ontology_descendants(
        self,
        term_id: str,
        ontology: Optional[str] = None,
        closest_terms: bool = False,
    ) -> List[Dict[str, Any]]:
        """
        Get descendant terms of an ontology term.

        Args:
            term_id: Ontology term ID
            ontology: Filter by ontology
            closest_terms: Only return immediate children

        Returns:
            List of descendant terms
        """
        params = {"closest_term": 1 if closest_terms else 0}
        if ontology:
            params["ontology"] = ontology

        return self._make_request(f"ontology/descendants/{term_id}", params=params)

    def search_ontology(
        self,
        query: str,
        ontology: str = "GO",
    ) -> List[Dict[str, Any]]:
        """
        Search for ontology terms.

        Args:
            query: Search query
            ontology: Ontology to search (GO, SO, etc.)

        Returns:
            List of matching terms
        """
        params = {"q": query, "ontology": ontology}
        return self._make_request("ontology/name/{query}", params=params)

    # =========================================================================
    # Comparative Genomics Endpoints
    # =========================================================================

    def get_alignment_region(
        self,
        species: str,
        region: str,
        method: str = "LASTZ_NET",
        compara: str = "plants",
        species_set: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get genomic alignments for a region.

        Args:
            species: Species name
            region: Region in format "chr:start-end"
            method: Alignment method
            compara: Comparative genomics database
            species_set: Filter by species set

        Returns:
            List of alignment blocks
        """
        params = {
            "method": method,
            "compara": compara,
        }
        if species_set:
            params["species_set"] = species_set

        return self._make_request(f"alignment/region/{species}/{region}", params=params)

    def get_synteny_regions(
        self,
        gene_id: str,
        target_species: str,
        compara: str = "plants",
    ) -> List[Dict[str, Any]]:
        """
        Get syntenic regions for a gene.

        Args:
            gene_id: Ensembl gene ID
            target_species: Target species for synteny
            compara: Comparative genomics database

        Returns:
            List of syntenic region dictionaries
        """
        # First get the gene location
        gene = self.lookup_gene(gene_id)
        if not gene.species or not gene.seq_region_name or not gene.start or not gene.end:
            return []

        region = f"{gene.seq_region_name}:{gene.start}-{gene.end}"

        try:
            result = self._make_request(
                f"alignment/region/{gene.species}/{region}",
                params={
                    "method": "LASTZ_NET",
                    "compara": compara,
                    "species_set": f"{gene.species},{target_species}",
                },
            )
            return result
        except EnsemblAPIError:
            return []

    # =========================================================================
    # Summary Methods
    # =========================================================================

    def get_gene_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a comprehensive summary of a gene.

        Aggregates basic info, annotations, transcripts, homologs, etc.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Comprehensive gene summary
        """
        summary = {
            "gene_id": gene_id,
            "source": self.server.value,
        }

        # Basic gene info
        try:
            gene = self.lookup_gene(gene_id, expand=True)
            summary["basic_info"] = gene.to_dict()
            summary["species"] = gene.species
        except EnsemblError as e:
            return {"error": str(e)}

        # Transcripts
        summary["transcripts"] = [t.to_dict() for t in self.get_gene_transcripts(gene_id)]
        summary["transcript_count"] = len(summary["transcripts"])

        # GO annotations
        go_annotations = self.get_go_annotations(gene_id)
        summary["go_annotations"] = [g.to_dict() for g in go_annotations]
        summary["go_count"] = len(go_annotations)

        # Cross-references
        xrefs = self.get_xrefs(gene_id)
        summary["xrefs_databases"] = list(set(x.dbname for x in xrefs))
        summary["xref_count"] = len(xrefs)

        # Homologs (limited)
        try:
            homologs = self.get_homology(gene_id, compara="plants")[:20]
            summary["homologs"] = [h.to_dict() for h in homologs]
            summary["homolog_count"] = len(homologs)
            summary["ortholog_count"] = len([h for h in homologs if "ortholog" in h.type.lower()])
            summary["paralog_count"] = len([h for h in homologs if "paralog" in h.type.lower()])
        except EnsemblError:
            summary["homologs"] = []
            summary["homolog_count"] = 0

        # Sequence info
        try:
            seq = self.get_sequence(gene_id, seq_type="genomic")
            summary["sequence_length"] = len(seq.get("seq", ""))
        except EnsemblError:
            summary["sequence_length"] = (
                gene.end - gene.start + 1 if gene.start and gene.end else None
            )

        return summary

    def get_region_summary(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> Dict[str, Any]:
        """
        Get summary statistics for a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            Region summary with counts and features
        """
        region_length = end - start + 1

        # Get genes
        genes = self.get_genes_by_region(species, chromosome, start, end)

        # Get transcripts
        transcripts = self.get_transcripts_by_region(species, chromosome, start, end)

        # Calculate gene density
        gene_density = len(genes) / (region_length / 1_000_000)

        summary = {
            "species": species,
            "chromosome": chromosome,
            "start": start,
            "end": end,
            "length": region_length,
            "gene_count": len(genes),
            "transcript_count": len(transcripts),
            "gene_density": round(gene_density, 2),
            "genes": [g.to_dict() for g in genes[:50]],  # Limit for summary
        }

        return summary

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary information about the database.

        Returns:
            Database summary
        """
        summary = {
            "server": self.server.value,
            "base_url": self.config.base_url,
        }

        # Test connectivity
        summary["is_available"] = self.ping()

        # Get species list
        species = self.get_species_list()
        summary["species_count"] = len(species)
        summary["species"] = [s.get("display_name", s.get("name")) for s in species[:20]]

        return summary

    # =========================================================================
    # Batch Operations with Error Tracking
    # =========================================================================

    def batch_lookup_genes(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Look up multiple genes with detailed error tracking.

        Args:
            gene_ids: List of gene IDs

        Returns:
            BatchResult with successful genes and errors
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                gene = self.lookup_gene(gene_id)
                successful.append(gene)
            except EnsemblNotFoundError:
                failed.append({"id": gene_id, "reason": "Not found"})
                errors[gene_id] = "Gene not found"
            except EnsemblError as e:
                failed.append({"id": gene_id, "reason": str(e)})
                errors[gene_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(gene_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_homologs(
        self,
        gene_ids: List[str],
        target_species: Optional[str] = None,
        homology_type: Optional[str] = None,
    ) -> BatchResult:
        """
        Get homologs for multiple genes.

        Args:
            gene_ids: List of gene IDs
            target_species: Optional target species filter
            homology_type: Optional homology type filter

        Returns:
            BatchResult with homology data
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                if target_species:
                    homologs = self.get_orthologs(gene_id, target_species=target_species)
                else:
                    homologs = self.get_homology(gene_id)

                if homology_type:
                    homologs = [h for h in homologs if homology_type in h.type]

                successful.append(
                    {
                        "gene_id": gene_id,
                        "homolog_count": len(homologs),
                        "homologs": homologs,
                    }
                )
            except EnsemblError as e:
                failed.append({"id": gene_id, "reason": str(e)})
                errors[gene_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(gene_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_go_annotations(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Get GO annotations for multiple genes.

        Args:
            gene_ids: List of gene IDs

        Returns:
            BatchResult with GO annotation data
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                go_terms = self.get_go_annotations(gene_id)
                successful.append(
                    {
                        "gene_id": gene_id,
                        "go_count": len(go_terms),
                        "go_annotations": go_terms,
                    }
                )
            except EnsemblError as e:
                failed.append({"id": gene_id, "reason": str(e)})
                errors[gene_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(gene_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_sequences(
        self,
        gene_ids: List[str],
        seq_type: str = "cds",
    ) -> BatchResult:
        """
        Get sequences for multiple genes.

        Args:
            gene_ids: List of gene IDs
            seq_type: Sequence type (genomic, cds, cdna, protein)

        Returns:
            BatchResult with sequence data
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                seq_data = self.get_sequence(gene_id, seq_type=seq_type)
                successful.append(
                    {
                        "gene_id": gene_id,
                        "sequence_type": seq_type,
                        "sequence": seq_data.get("seq", ""),
                        "length": len(seq_data.get("seq", "")),
                    }
                )
            except EnsemblError as e:
                failed.append({"id": gene_id, "reason": str(e)})
                errors[gene_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(gene_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_genes_to_gff3(
        self,
        genes: List[GeneInfo],
        include_transcripts: bool = False,
    ) -> str:
        """
        Export genes to GFF3 format.

        Args:
            genes: List of GeneInfo objects
            include_transcripts: Include transcript features

        Returns:
            GFF3 formatted string
        """
        lines = [
            "##gff-version 3",
            "##source-version EnsemblPlantsClient 1.0",
            f"##date {datetime.now().strftime('%Y-%m-%d')}",
        ]

        for gene in genes:
            if not gene.seq_region_name or not gene.start or not gene.end:
                continue

            strand = "+" if gene.strand == 1 else "-" if gene.strand == -1 else "."
            attrs = [
                f"ID={gene.id}",
                f"Name={gene.display_name or gene.id}",
            ]
            if gene.description:
                desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                attrs.append(f"description={desc}")
            if gene.biotype:
                attrs.append(f"biotype={gene.biotype}")

            line = "\t".join(
                [
                    gene.seq_region_name,
                    gene.source or "Ensembl",
                    "gene",
                    str(gene.start),
                    str(gene.end),
                    ".",
                    strand,
                    ".",
                    ";".join(attrs),
                ]
            )
            lines.append(line)

            if include_transcripts and gene.transcripts:
                for tx in gene.transcripts:
                    tx_attrs = [
                        f"ID={tx.get('id', '')}",
                        f"Parent={gene.id}",
                    ]
                    if tx.get("biotype"):
                        tx_attrs.append(f"biotype={tx['biotype']}")

                    tx_line = "\t".join(
                        [
                            gene.seq_region_name,
                            gene.source or "Ensembl",
                            "mRNA",
                            str(tx.get("start", gene.start)),
                            str(tx.get("end", gene.end)),
                            ".",
                            strand,
                            ".",
                            ";".join(tx_attrs),
                        ]
                    )
                    lines.append(tx_line)

        return "\n".join(lines)

    def export_genes_to_tsv(
        self,
        genes: List[GeneInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export genes to TSV format.

        Args:
            genes: List of GeneInfo objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Gene_ID",
            "Display_Name",
            "Description",
            "Species",
            "Biotype",
            "Chromosome",
            "Start",
            "End",
            "Strand",
            "Assembly",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for gene in genes:
            strand = "+" if gene.strand == 1 else "-" if gene.strand == -1 else ""
            row = [
                gene.id,
                gene.display_name or "",
                (gene.description or "").replace("\t", " ")[:200],
                gene.species or "",
                gene.biotype or "",
                gene.seq_region_name or "",
                str(gene.start) if gene.start else "",
                str(gene.end) if gene.end else "",
                strand,
                gene.assembly_name or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genes_to_json(
        self,
        genes: List[GeneInfo],
        include_metadata: bool = True,
    ) -> str:
        """
        Export genes to JSON format.

        Args:
            genes: List of GeneInfo objects
            include_metadata: Include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "genes": [g.to_dict() for g in genes],
        }

        if include_metadata:
            data["metadata"] = {
                "export_date": datetime.now().isoformat(),
                "total_count": len(genes),
                "source": "Ensembl Plants",
            }

        return json.dumps(data, indent=2)

    def export_sequences_to_fasta(
        self,
        sequences: List[Dict[str, Any]],
    ) -> str:
        """
        Export sequences to FASTA format.

        Args:
            sequences: List of sequence dictionaries with id and seq

        Returns:
            FASTA formatted string
        """
        lines = []
        for seq_data in sequences:
            gene_id = seq_data.get("gene_id", seq_data.get("id", "unknown"))
            desc = seq_data.get("description", "")
            seq = seq_data.get("sequence", seq_data.get("seq", ""))

            if not seq:
                continue

            header = f">{gene_id}"
            if desc:
                header += f" {desc}"
            lines.append(header)

            # Wrap sequence at 60 characters
            for i in range(0, len(seq), 60):
                lines.append(seq[i : i + 60])

        return "\n".join(lines)

    def export_homologs_to_tsv(
        self,
        homologs: List[HomologyResult],
        include_header: bool = True,
    ) -> str:
        """
        Export homology results to TSV format.

        Args:
            homologs: List of HomologyResult objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Source_Gene",
            "Source_Species",
            "Target_Gene",
            "Target_Species",
            "Homology_Type",
            "Percent_Identity",
            "Percent_Positive",
            "dN/dS",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for h in homologs:
            row = [
                h.source_id or "",
                h.source_species or "",
                h.target_id or "",
                h.target_species or "",
                h.type,
                f"{h.perc_id:.1f}" if h.perc_id else "",
                f"{h.perc_pos:.1f}" if h.perc_pos else "",
                f"{h.dn_ds:.4f}" if h.dn_ds else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_go_annotations_to_gaf(
        self,
        gene_id: str,
        go_annotations: List[GOAnnotation],
    ) -> str:
        """
        Export GO annotations to GAF format.

        Args:
            gene_id: Gene identifier
            go_annotations: List of GOAnnotation objects

        Returns:
            GAF formatted string
        """
        lines = [
            "!gaf-version: 2.2",
            f"!Generated by EnsemblPlantsClient on {datetime.now().isoformat()}",
        ]

        for go in go_annotations:
            # Determine aspect from namespace
            aspect = GO_ASPECTS.get(go.namespace, "P") if go.namespace else "P"

            cols = [
                "Ensembl",  # DB
                gene_id,  # DB Object ID
                gene_id,  # DB Object Symbol
                "",  # Qualifier
                go.go_id,  # GO ID
                "Ensembl",  # DB:Reference
                go.evidence_code or "IEA",  # Evidence Code
                "",  # With/From
                aspect,  # Aspect
                "",  # DB Object Name
                "",  # DB Object Synonym
                "gene",  # DB Object Type
                "",  # Taxon
                datetime.now().strftime("%Y%m%d"),  # Date
                "Ensembl",  # Assigned By
                "",  # Annotation Extension
                "",  # Gene Product Form ID
            ]
            lines.append("\t".join(cols))

        return "\n".join(lines)

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def get_gene_profile(
        self,
        gene_id: str,
    ) -> GeneProfile:
        """
        Get comprehensive profile for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            GeneProfile with all associated data
        """
        # Get basic gene info
        gene = self.lookup_gene(gene_id, expand=True)

        # Get transcripts
        transcripts = []
        if gene.transcripts:
            for tx_data in gene.transcripts:
                tx = TranscriptInfo(
                    id=tx_data.get("id", ""),
                    display_name=tx_data.get("display_name"),
                    biotype=tx_data.get("biotype"),
                    is_canonical=tx_data.get("is_canonical", False),
                    parent_gene=gene_id,
                    start=tx_data.get("start"),
                    end=tx_data.get("end"),
                    strand=tx_data.get("strand"),
                )
                transcripts.append(tx)

        # Get GO annotations
        try:
            go_annotations = self.get_go_annotations(gene_id)
        except EnsemblError:
            go_annotations = []

        # Get xrefs
        try:
            xrefs = self.get_xrefs(gene_id)
        except EnsemblError:
            xrefs = []

        # Get homologs
        orthologs = []
        paralogs = []
        try:
            all_homologs = self.get_homology(gene_id, compara="plants")
            for h in all_homologs:
                if "ortholog" in h.type.lower():
                    orthologs.append(h)
                elif "paralog" in h.type.lower():
                    paralogs.append(h)
        except EnsemblError:
            pass

        # Get protein domains (if available)
        domains = []
        try:
            protein_id = f"{gene_id}.1"  # Common pattern
            xrefs_domains = self.get_xrefs(protein_id, external_db="Pfam")
            for xref in xrefs_domains:
                if hasattr(xref, "primary_id"):
                    domains.append(
                        ProteinDomain(
                            id=xref.primary_id,
                            name=xref.display_id,
                            description=xref.description,
                            database="Pfam",
                        )
                    )
        except EnsemblError:
            pass

        # Get sequence length
        seq_length = 0
        try:
            seq_data = self.get_sequence(gene_id, seq_type="genomic")
            seq_length = len(seq_data.get("seq", ""))
        except EnsemblError:
            if gene.start and gene.end:
                seq_length = gene.end - gene.start + 1

        return GeneProfile(
            gene=gene,
            transcripts=transcripts,
            go_annotations=go_annotations,
            xrefs=xrefs,
            orthologs=orthologs[:50],
            paralogs=paralogs[:20],
            domains=domains,
            sequence_length=seq_length,
        )

    def analyze_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> RegionAnalysis:
        """
        Analyze a genomic region comprehensively.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            RegionAnalysis with statistics and gene list
        """
        species = normalize_species_name(species)
        length = end - start + 1

        # Get genes
        genes = self.get_genes_by_region(species, chromosome, start, end)

        # Get transcripts
        transcripts = self.get_transcripts_by_region(species, chromosome, start, end)

        # Calculate gene density (genes per Mb)
        gene_density = len(genes) / (length / 1_000_000)

        # Biotype distribution
        biotype_dist: Dict[str, int] = defaultdict(int)
        for gene in genes:
            biotype_dist[gene.biotype or "unknown"] += 1

        # Strand distribution
        strand_dist: Dict[str, int] = defaultdict(int)
        for gene in genes:
            if gene.strand == 1:
                strand_dist["forward"] += 1
            elif gene.strand == -1:
                strand_dist["reverse"] += 1
            else:
                strand_dist["unknown"] += 1

        return RegionAnalysis(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            length=length,
            gene_count=len(genes),
            transcript_count=len(transcripts),
            gene_density=round(gene_density, 2),
            biotype_distribution=dict(biotype_dist),
            strand_distribution=dict(strand_dist),
            genes=genes[:100],
        )

    def compare_orthologs(
        self,
        gene_ids: List[str],
        target_species: str,
    ) -> ComparativeAnalysis:
        """
        Compare ortholog conservation across a gene set.

        Args:
            gene_ids: List of source gene IDs
            target_species: Target species for comparison

        Returns:
            ComparativeAnalysis with conservation statistics
        """
        target_species = normalize_species_name(target_species)

        one2one = 0
        one2many = 0
        paralog_count = 0
        all_orthologs = []

        source_species = None

        for gene_id in gene_ids:
            try:
                orthologs = self.get_orthologs(gene_id, target_species=target_species)
                if not source_species and orthologs:
                    source_species = orthologs[0].source_species

                for orth in orthologs:
                    all_orthologs.append(orth)
                    if orth.type == "ortholog_one2one":
                        one2one += 1
                    elif "one2many" in orth.type or "many2many" in orth.type:
                        one2many += 1
                    elif "paralog" in orth.type.lower():
                        paralog_count += 1
            except EnsemblError:
                continue

        conservation_rate = (one2one + one2many) / len(gene_ids) if gene_ids else 0

        return ComparativeAnalysis(
            source_species=source_species or "unknown",
            target_species=target_species,
            source_genes=len(gene_ids),
            ortholog_pairs=len(all_orthologs),
            one_to_one_orthologs=one2one,
            one_to_many_orthologs=one2many,
            paralogs=paralog_count,
            conservation_rate=round(conservation_rate, 3),
            top_orthologs=sorted(all_orthologs, key=lambda x: x.perc_id or 0, reverse=True)[:20],
        )

    def analyze_go_enrichment(
        self,
        gene_ids: List[str],
        namespace: Optional[str] = None,
    ) -> List[GOEnrichment]:
        """
        Analyze GO term distribution in a gene set.

        Args:
            gene_ids: List of gene IDs
            namespace: Optional filter by GO namespace

        Returns:
            List of GOEnrichment results sorted by gene count
        """
        term_genes: Dict[str, Set[str]] = defaultdict(set)
        term_info: Dict[str, Dict[str, str]] = {}

        for gene_id in gene_ids:
            try:
                go_terms = self.get_go_annotations(gene_id)
                for go in go_terms:
                    if namespace and go.namespace != namespace:
                        continue
                    term_genes[go.go_id].add(gene_id)
                    if go.go_id not in term_info:
                        term_info[go.go_id] = {
                            "term_name": go.term_name,
                            "namespace": go.namespace or "",
                        }
            except EnsemblError:
                continue

        results = []
        total_genes = len(gene_ids)

        for go_id, genes in term_genes.items():
            info = term_info.get(go_id, {})
            results.append(
                GOEnrichment(
                    go_id=go_id,
                    term_name=info.get("term_name", ""),
                    namespace=info.get("namespace", ""),
                    gene_count=len(genes),
                    total_genes=total_genes,
                    percentage=round(len(genes) / total_genes * 100, 2) if total_genes > 0 else 0,
                    genes=list(genes),
                )
            )

        return sorted(results, key=lambda x: x.gene_count, reverse=True)

    def find_conserved_genes(
        self,
        gene_ids: List[str],
        target_species_list: List[str],
        min_species: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find genes conserved across multiple species.

        Args:
            gene_ids: List of source gene IDs
            target_species_list: List of target species
            min_species: Minimum species for conservation

        Returns:
            List of conserved gene dictionaries
        """
        target_species_list = [normalize_species_name(s) for s in target_species_list]
        conserved = []

        for gene_id in gene_ids:
            species_orthologs: Dict[str, List[str]] = {}

            for target in target_species_list:
                try:
                    orthologs = self.get_orthologs(gene_id, target_species=target)
                    if orthologs:
                        species_orthologs[target] = [o.target_id for o in orthologs if o.target_id]
                except EnsemblError:
                    continue

            if len(species_orthologs) >= min_species:
                conserved.append(
                    {
                        "gene_id": gene_id,
                        "species_count": len(species_orthologs),
                        "orthologs_by_species": species_orthologs,
                    }
                )

        return sorted(conserved, key=lambda x: x["species_count"], reverse=True)

    def get_syntenic_genes(
        self,
        species1: str,
        species2: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> List[Dict[str, Any]]:
        """
        Find syntenic gene pairs between two species in a region.

        Args:
            species1: First species
            species2: Second species
            chromosome: Chromosome in species1
            start: Start position
            end: End position

        Returns:
            List of syntenic gene pairs
        """
        species1 = normalize_species_name(species1)
        species2 = normalize_species_name(species2)

        # Get genes in region
        genes = self.get_genes_by_region(species1, chromosome, start, end)

        syntenic_pairs = []
        for gene in genes:
            try:
                orthologs = self.get_orthologs(gene.id, target_species=species2)
                for orth in orthologs:
                    if orth.type == "ortholog_one2one":
                        syntenic_pairs.append(
                            {
                                "species1_gene": gene.id,
                                "species1_position": gene.location,
                                "species2_gene": orth.target_id,
                                "species2_species": species2,
                                "percent_identity": orth.perc_id,
                            }
                        )
            except EnsemblError:
                continue

        return syntenic_pairs

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed Ensembl client for {self.server.value}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# ============================================================================
# Convenience Functions
# ============================================================================


def get_ensembl_plants_client(**kwargs) -> EnsemblPlantsClient:
    """Get a pre-configured Ensembl Plants client."""
    return EnsemblPlantsClient(EnsemblServer.ENSEMBL_PLANTS, **kwargs)


def get_gramene_client(**kwargs) -> EnsemblPlantsClient:
    """Get a pre-configured Gramene client."""
    return EnsemblPlantsClient(EnsemblServer.GRAMENE, **kwargs)


def normalize_species_name(name: str) -> str:
    """
    Normalize a species name to Ensembl format.

    Args:
        name: Species name (common or scientific)

    Returns:
        Ensembl-formatted species name (lowercase, underscores)
    """
    # Check common names first
    name_lower = name.lower().strip()
    if name_lower in PLANT_SPECIES:
        return PLANT_SPECIES[name_lower]

    # Convert to Ensembl format
    return name_lower.replace(" ", "_").replace("-", "_")


def lookup_gene(gene_id: str) -> GeneInfo:
    """
    Look up a gene by ID.

    Args:
        gene_id: Gene identifier

    Returns:
        GeneInfo object
    """
    with get_ensembl_plants_client() as client:
        return client.lookup_gene(gene_id)


def get_gene_go_terms(gene_id: str) -> List[GOAnnotation]:
    """
    Get GO annotations for a gene.

    Args:
        gene_id: Gene identifier

    Returns:
        List of GOAnnotation objects
    """
    with get_ensembl_plants_client() as client:
        return client.get_go_annotations(gene_id)


def get_gene_orthologs(gene_id: str, target_species: str) -> List[HomologyResult]:
    """
    Get orthologs for a gene in a target species.

    Args:
        gene_id: Gene identifier
        target_species: Target species name

    Returns:
        List of HomologyResult objects
    """
    with get_ensembl_plants_client() as client:
        return client.get_orthologs(gene_id, target_species=target_species)


def get_gene_sequence(gene_id: str, seq_type: str = "cds") -> str:
    """
    Get sequence for a gene.

    Args:
        gene_id: Gene identifier
        seq_type: Sequence type (genomic, cds, cdna, protein)

    Returns:
        Sequence string
    """
    with get_ensembl_plants_client() as client:
        result = client.get_sequence(gene_id, seq_type=seq_type)
        return result.get("seq", "")


def get_genes_in_region(
    species: str,
    chromosome: str,
    start: int,
    end: int,
) -> List[GeneInfo]:
    """
    Get genes in a genomic region.

    Args:
        species: Species name
        chromosome: Chromosome name
        start: Start position
        end: End position

    Returns:
        List of GeneInfo objects
    """
    with get_ensembl_plants_client() as client:
        return client.get_genes_by_region(species, chromosome, start, end)


def get_full_gene_profile(gene_id: str) -> GeneProfile:
    """
    Get comprehensive profile for a gene.

    Args:
        gene_id: Gene identifier

    Returns:
        GeneProfile object
    """
    with get_ensembl_plants_client() as client:
        return client.get_gene_profile(gene_id)


def compare_species_orthologs(
    gene_ids: List[str],
    target_species: str,
) -> ComparativeAnalysis:
    """
    Compare ortholog conservation.

    Args:
        gene_ids: List of gene IDs
        target_species: Target species

    Returns:
        ComparativeAnalysis object
    """
    with get_ensembl_plants_client() as client:
        return client.compare_orthologs(gene_ids, target_species)


def analyze_genomic_region(
    species: str,
    chromosome: str,
    start: int,
    end: int,
) -> RegionAnalysis:
    """
    Analyze a genomic region.

    Args:
        species: Species name
        chromosome: Chromosome name
        start: Start position
        end: End position

    Returns:
        RegionAnalysis object
    """
    with get_ensembl_plants_client() as client:
        return client.analyze_region(species, chromosome, start, end)


def batch_lookup_genes(gene_ids: List[str]) -> BatchResult:
    """
    Look up multiple genes.

    Args:
        gene_ids: List of gene IDs

    Returns:
        BatchResult with genes and errors
    """
    with get_ensembl_plants_client() as client:
        return client.batch_lookup_genes(gene_ids)


def export_genes_gff3(
    genes: List[GeneInfo],
    output_file: Optional[str] = None,
) -> str:
    """
    Export genes to GFF3 format.

    Args:
        genes: List of GeneInfo objects
        output_file: Optional output file path

    Returns:
        GFF3 formatted string
    """
    with get_ensembl_plants_client() as client:
        gff3 = client.export_genes_to_gff3(genes)

        if output_file:
            with open(output_file, "w") as f:
                f.write(gff3)

        return gff3


def export_genes_fasta(
    gene_ids: List[str],
    seq_type: str = "cds",
    output_file: Optional[str] = None,
) -> str:
    """
    Export gene sequences to FASTA format.

    Args:
        gene_ids: List of gene IDs
        seq_type: Sequence type
        output_file: Optional output file path

    Returns:
        FASTA formatted string
    """
    with get_ensembl_plants_client() as client:
        result = client.batch_get_sequences(gene_ids, seq_type=seq_type)
        fasta = client.export_sequences_to_fasta(result.successful)

        if output_file:
            with open(output_file, "w") as f:
                f.write(fasta)

        return fasta


def list_plant_species() -> Dict[str, str]:
    """
    List supported plant species.

    Returns:
        Dictionary mapping common name to Ensembl name
    """
    return PLANT_SPECIES.copy()


def list_biotypes() -> Dict[str, str]:
    """
    List gene biotypes.

    Returns:
        Dictionary mapping biotype to description
    """
    return PLANT_BIOTYPES.copy()


def list_protein_families() -> Dict[str, str]:
    """
    List plant protein families.

    Returns:
        Dictionary mapping family name to description
    """
    return PLANT_PROTEIN_FAMILIES.copy()


def list_homology_types() -> Dict[str, str]:
    """
    List homology relationship types.

    Returns:
        Dictionary mapping type to description
    """
    return HOMOLOGY_TYPES.copy()


def list_external_databases() -> Dict[str, str]:
    """
    List external databases for cross-references.

    Returns:
        Dictionary mapping database name to description
    """
    return EXTERNAL_DATABASES.copy()


def get_model_assembly_info(species: str) -> Optional[Dict[str, Any]]:
    """
    Get assembly information for a model species.

    Args:
        species: Species name

    Returns:
        Assembly info dictionary or None
    """
    species_norm = normalize_species_name(species)
    return MODEL_ASSEMBLIES.get(species_norm)


def find_genes_by_go_term(
    species: str,
    go_term: str,
    chromosome: Optional[str] = None,
) -> List[GeneInfo]:
    """
    Find genes annotated with a GO term.

    Note: This is a simplified search - for comprehensive GO searches,
    use specialized GO databases.

    Args:
        species: Species name
        go_term: GO term ID
        chromosome: Optional chromosome filter

    Returns:
        List of GeneInfo objects (limited functionality)
    """
    # This would require more complex queries not directly supported by Ensembl REST
    # Return empty list with note
    logger.warning(
        "GO term search requires specialized databases. Consider using Planteome or QuickGO."
    )
    return []


# ============================================================================
# Example Usage
# ============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Ensembl Plants Client - Quick Test")
    print("=" * 70)

    with get_ensembl_plants_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available")
            exit(1)

        # Test species list
        print("\n2. Getting plant species list...")
        species = client.get_species_list()
        print(f"   Found {len(species)} species in Ensembl Plants")
        for sp in species[:5]:
            print(f"   - {sp.get('display_name', sp.get('name'))}")

        # Test gene lookup - use Arabidopsis as it's well-annotated
        print("\n3. Looking up Arabidopsis gene AT1G01010...")
        try:
            gene = client.lookup_gene("AT1G01010")
            print(f"   ID: {gene.id}")
            print(f"   Name: {gene.display_name}")
            print(f"   Description: {gene.description}")
            print(f"   Location: {gene.location}")
            print(f"   Biotype: {gene.biotype}")
        except EnsemblNotFoundError:
            print("   Gene not found")

        # Test GO annotations
        print("\n4. Getting GO annotations for AT1G01010...")
        try:
            go_terms = client.get_go_annotations("AT1G01010")
            print(f"   Found {len(go_terms)} GO annotations:")
            for go in go_terms[:5]:
                print(f"   - {go.go_id}: {go.term_name}")
        except EnsemblError as e:
            print(f"   Error: {e}")

        # Test homology
        print("\n5. Getting orthologs for AT1G01010 in rice...")
        try:
            orthologs = client.get_orthologs("AT1G01010", target_species="oryza_sativa")
            print(f"   Found {len(orthologs)} orthologs:")
            for orth in orthologs[:3]:
                print(f"   - {orth.target_id} ({orth.type})")
                if orth.perc_id:
                    print(f"     Identity: {orth.perc_id:.1f}%")
        except EnsemblError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
