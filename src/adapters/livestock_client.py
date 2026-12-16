"""
Livestock Genomics Database Client.

This module provides a unified client for querying livestock genomic databases,
including Ensembl for livestock species and BovineGDB (Tripal-based cattle database).

Supported databases:
- Ensembl: https://rest.ensembl.org (cattle, pig, chicken, sheep, goat, horse)
- BovineGDB: https://bovinegenome.org (cattle-specific, Tripal-based)

Supported species:
- Cattle (Bos taurus)
- Pig (Sus scrofa)
- Chicken (Gallus gallus)
- Sheep (Ovis aries)
- Goat (Capra hircus)
- Horse (Equus caballus)

Features:
- Unified access to livestock genomic data across multiple databases
- Gene information retrieval by ID or symbol
- GO annotations for functional analysis
- Variant/SNP queries via Ensembl Variation API
- Cross-species searches
- Rate limiting (15 req/sec for Ensembl, 5 req/sec for BovineGDB)
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation:
- Ensembl REST: https://rest.ensembl.org
- BovineGDB: https://bovinegenome.org

Example usage:
    # Create unified livestock client
    client = LivestockClient()

    # Search for a cattle gene
    gene = client.get_gene("ENSBTAG00000000005", species="cattle")

    # Get GO annotations
    go_terms = client.get_go_annotations("ENSBTAG00000000005")

    # Search for variants
    variants = client.get_variants_by_region("cattle", "1", 1000000, 1100000)

    # Search by gene name across species
    results = client.search_gene("BRCA1", species="pig")
"""

import hashlib
import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Species and Server Configuration
# =============================================================================


class LivestockSpecies(Enum):
    """Supported livestock species."""

    CATTLE = "cattle"
    PIG = "pig"
    CHICKEN = "chicken"
    SHEEP = "sheep"
    GOAT = "goat"
    HORSE = "horse"


class DataSource(Enum):
    """Available data sources for livestock genomics."""

    ENSEMBL = "ensembl"
    BOVINEGDB = "bovinegdb"


# Species name mappings to Ensembl format
SPECIES_TO_ENSEMBL = {
    LivestockSpecies.CATTLE: "bos_taurus",
    LivestockSpecies.PIG: "sus_scrofa",
    LivestockSpecies.CHICKEN: "gallus_gallus",
    LivestockSpecies.SHEEP: "ovis_aries",
    LivestockSpecies.GOAT: "capra_hircus",
    LivestockSpecies.HORSE: "equus_caballus",
}

# Common name aliases for species lookup
SPECIES_ALIASES = {
    "cattle": LivestockSpecies.CATTLE,
    "cow": LivestockSpecies.CATTLE,
    "bovine": LivestockSpecies.CATTLE,
    "bos_taurus": LivestockSpecies.CATTLE,
    "bos taurus": LivestockSpecies.CATTLE,
    "pig": LivestockSpecies.PIG,
    "swine": LivestockSpecies.PIG,
    "porcine": LivestockSpecies.PIG,
    "sus_scrofa": LivestockSpecies.PIG,
    "sus scrofa": LivestockSpecies.PIG,
    "chicken": LivestockSpecies.CHICKEN,
    "poultry": LivestockSpecies.CHICKEN,
    "gallus_gallus": LivestockSpecies.CHICKEN,
    "gallus gallus": LivestockSpecies.CHICKEN,
    "sheep": LivestockSpecies.SHEEP,
    "ovine": LivestockSpecies.SHEEP,
    "ovis_aries": LivestockSpecies.SHEEP,
    "ovis aries": LivestockSpecies.SHEEP,
    "goat": LivestockSpecies.GOAT,
    "caprine": LivestockSpecies.GOAT,
    "capra_hircus": LivestockSpecies.GOAT,
    "capra hircus": LivestockSpecies.GOAT,
    "horse": LivestockSpecies.HORSE,
    "equine": LivestockSpecies.HORSE,
    "equus_caballus": LivestockSpecies.HORSE,
    "equus caballus": LivestockSpecies.HORSE,
}

# Taxonomy IDs for each species
SPECIES_TAXON_IDS = {
    LivestockSpecies.CATTLE: 9913,
    LivestockSpecies.PIG: 9823,
    LivestockSpecies.CHICKEN: 9031,
    LivestockSpecies.SHEEP: 9940,
    LivestockSpecies.GOAT: 9925,
    LivestockSpecies.HORSE: 9796,
}


# Livestock production traits categories
LIVESTOCK_TRAITS = {
    "cattle": {
        "milk_production": [
            "milk yield",
            "milk fat",
            "milk protein",
            "somatic cell count",
            "lactation",
            "mastitis resistance",
            "udder",
        ],
        "meat_quality": [
            "carcass weight",
            "marbling",
            "tenderness",
            "ribeye area",
            "backfat",
            "intramuscular fat",
            "meat color",
        ],
        "growth": [
            "birth weight",
            "weaning weight",
            "yearling weight",
            "average daily gain",
            "feed efficiency",
            "feed conversion",
        ],
        "reproduction": [
            "fertility",
            "calving",
            "conception rate",
            "scrotal circumference",
            "age at puberty",
            "gestation length",
            "twinning",
        ],
        "health": [
            "disease resistance",
            "immune response",
            "parasite resistance",
            "bovine respiratory disease",
            "mastitis",
            "foot rot",
            "bloat",
        ],
    },
    "pig": {
        "growth": [
            "daily gain",
            "feed efficiency",
            "backfat thickness",
            "loin depth",
            "lean meat percentage",
        ],
        "reproduction": [
            "litter size",
            "piglets born alive",
            "weaning rate",
            "age at first service",
            "farrowing interval",
        ],
        "meat_quality": ["pH", "drip loss", "color", "marbling", "tenderness", "intramuscular fat"],
        "health": ["PRRS resistance", "disease resistance", "immune response"],
    },
    "chicken": {
        "egg_production": [
            "egg number",
            "egg weight",
            "shell quality",
            "yolk color",
            "age at first egg",
        ],
        "growth": ["body weight", "feed conversion", "breast meat yield"],
        "health": ["disease resistance", "Marek's disease", "avian influenza"],
    },
    "sheep": {
        "wool": ["fleece weight", "fiber diameter", "staple length", "wool quality"],
        "meat_quality": ["carcass weight", "fat depth", "muscle depth", "meat yield"],
        "reproduction": ["lambing rate", "litter size", "lamb survival"],
    },
}


# Important livestock disease genes
LIVESTOCK_DISEASE_GENES = {
    "cattle": {
        "BOLA": "Bovine leukocyte antigen (immune response)",
        "PRNP": "Prion protein (BSE susceptibility)",
        "SLC11A1": "Mycobacterial disease resistance",
        "TLR": "Toll-like receptors (innate immunity)",
        "MHC": "Major histocompatibility complex",
        "NOD2": "Johne's disease susceptibility",
        "CD18": "BLAD (bovine leukocyte adhesion deficiency)",
        "ITGB2": "Leukocyte adhesion deficiency",
    },
    "pig": {
        "SLA": "Swine leukocyte antigen",
        "FUT1": "E. coli F18 resistance",
        "MX1": "Influenza resistance",
        "CD163": "PRRS susceptibility",
        "RELA": "African swine fever tolerance",
    },
    "chicken": {
        "Mx": "Avian influenza resistance",
        "Tvb": "Avian leukosis resistance",
        "MHC-B": "Disease resistance",
        "CD1B": "Marek's disease resistance",
    },
}


# Important milk production genes in cattle
CATTLE_MILK_GENES = {
    "DGAT1": "Diacylglycerol acyltransferase 1 (milk fat)",
    "GHR": "Growth hormone receptor (milk yield)",
    "ABCG2": "ATP-binding cassette G2 (milk composition)",
    "SCD": "Stearoyl-CoA desaturase (milk fat)",
    "FASN": "Fatty acid synthase (milk fat)",
    "CSN1S1": "Alpha-S1 casein (milk protein)",
    "CSN2": "Beta-casein (milk protein)",
    "CSN3": "Kappa-casein (milk protein)",
    "LGB": "Beta-lactoglobulin (whey protein)",
    "LALBA": "Alpha-lactalbumin (lactose synthesis)",
}


# Meat quality genes
MEAT_QUALITY_GENES = {
    "cattle": {
        "CAPN1": "Calpain 1 (tenderness)",
        "CAST": "Calpastatin (tenderness)",
        "DGAT1": "Fat deposition",
        "MSTN": "Myostatin (double muscling)",
        "LEP": "Leptin (fat metabolism)",
        "FABP4": "Fatty acid binding protein 4",
    },
    "pig": {
        "RYR1": "Ryanodine receptor (stress susceptibility)",
        "PRKAG3": "RN gene (meat quality)",
        "IGF2": "Insulin-like growth factor 2 (muscle)",
        "MC4R": "Melanocortin 4 receptor (feed intake)",
    },
}


# Known livestock QTL regions
LIVESTOCK_QTL_DATABASES = {
    "cattle": "https://www.animalgenome.org/cgi-bin/QTLdb/BT/index",
    "pig": "https://www.animalgenome.org/cgi-bin/QTLdb/SS/index",
    "chicken": "https://www.animalgenome.org/cgi-bin/QTLdb/GG/index",
    "sheep": "https://www.animalgenome.org/cgi-bin/QTLdb/OA/index",
}


# Breed databases by species
MAJOR_BREEDS = {
    "cattle": [
        "Holstein",
        "Angus",
        "Hereford",
        "Charolais",
        "Limousin",
        "Simmental",
        "Jersey",
        "Brown Swiss",
        "Brahman",
        "Wagyu",
    ],
    "pig": [
        "Yorkshire",
        "Landrace",
        "Duroc",
        "Hampshire",
        "Berkshire",
        "Pietrain",
        "Large White",
        "Meishan",
    ],
    "chicken": [
        "White Leghorn",
        "Rhode Island Red",
        "Plymouth Rock",
        "Cornish",
        "New Hampshire",
        "Broiler",
        "Layer",
    ],
    "sheep": ["Merino", "Suffolk", "Dorper", "Romney", "Texel", "Rambouillet", "Hampshire"],
    "goat": ["Boer", "Nubian", "Alpine", "Saanen", "LaMancha", "Angora"],
    "horse": [
        "Thoroughbred",
        "Quarter Horse",
        "Arabian",
        "Warmblood",
        "Draft",
        "Morgan",
        "Appaloosa",
    ],
}


@dataclass
class LivestockConfig:
    """Configuration for the livestock client."""

    # Ensembl configuration
    ensembl_base_url: str = "https://rest.ensembl.org"
    ensembl_rate_limit: float = 15.0  # requests per second

    # BovineGDB configuration (Tripal-based)
    bovinegdb_base_url: str = "https://bovinegenome.org"
    bovinegdb_web_services_path: str = "/web-services"
    bovinegdb_rate_limit: float = 5.0  # requests per second

    # General settings
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.3


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class GeneInfo:
    """Gene information from livestock databases."""

    id: str
    display_name: Optional[str] = None
    description: Optional[str] = None
    species: Optional[str] = None
    biotype: Optional[str] = None
    source: Optional[str] = None  # ensembl, bovinegdb
    # Location information
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    assembly_name: Optional[str] = None
    # Additional data
    synonyms: List[str] = field(default_factory=list)
    transcripts: List[Dict[str, Any]] = field(default_factory=list)
    external_refs: List[Dict[str, str]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "display_name": self.display_name,
            "description": self.description,
            "species": self.species,
            "biotype": self.biotype,
            "source": self.source,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "assembly_name": self.assembly_name,
            "synonyms": self.synonyms,
            "transcripts": self.transcripts,
            "external_refs": self.external_refs,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.start and self.end:
            strand_str = "+" if self.strand == 1 else "-" if self.strand == -1 else ""
            return f"{self.chromosome}:{self.start}-{self.end}{strand_str}"
        return None


@dataclass
class GOAnnotation:
    """Gene Ontology annotation."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None
    gene_id: Optional[str] = None
    source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
            "gene_id": self.gene_id,
            "source": self.source,
        }


@dataclass
class Variant:
    """Variant/SNP information."""

    id: str
    species: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[int] = None
    alleles: Optional[str] = None  # e.g., "A/G"
    ancestral_allele: Optional[str] = None
    minor_allele: Optional[str] = None
    maf: Optional[float] = None  # minor allele frequency
    consequence_type: Optional[str] = None
    clinical_significance: Optional[str] = None
    source: Optional[str] = None
    # Associated genes
    gene_id: Optional[str] = None
    gene_name: Optional[str] = None
    transcript_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "alleles": self.alleles,
            "ancestral_allele": self.ancestral_allele,
            "minor_allele": self.minor_allele,
            "maf": self.maf,
            "consequence_type": self.consequence_type,
            "clinical_significance": self.clinical_significance,
            "source": self.source,
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "transcript_id": self.transcript_id,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.start:
            end = self.end or self.start
            return f"{self.chromosome}:{self.start}-{end}"
        return None


@dataclass
class CrossReference:
    """External cross-reference."""

    primary_id: str
    display_id: str
    dbname: str
    db_display_name: Optional[str] = None
    description: Optional[str] = None
    info_type: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "display_id": self.display_id,
            "dbname": self.dbname,
            "db_display_name": self.db_display_name,
            "description": self.description,
            "info_type": self.info_type,
            "synonyms": self.synonyms,
        }


@dataclass
class HomologyResult:
    """Homology/orthology result between livestock species."""

    id: str
    type: str  # ortholog_one2one, ortholog_one2many, paralog
    source_id: Optional[str] = None
    source_species: Optional[str] = None
    target_id: Optional[str] = None
    target_species: Optional[str] = None
    target_description: Optional[str] = None
    perc_id: Optional[float] = None  # percent identity
    perc_pos: Optional[float] = None  # percent positive
    dn_ds: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "type": self.type,
            "source_id": self.source_id,
            "source_species": self.source_species,
            "target_id": self.target_id,
            "target_species": self.target_species,
            "target_description": self.target_description,
            "perc_id": self.perc_id,
            "perc_pos": self.perc_pos,
            "dn_ds": self.dn_ds,
        }


@dataclass
class BatchResult:
    """
    Result of a batch operation with error tracking.

    Used for batch queries to track successes and failures.
    """

    successful: List[Any] = field(default_factory=list)
    failed: List[Dict[str, Any]] = field(default_factory=list)
    total_requested: int = 0

    @property
    def success_count(self) -> int:
        return len(self.successful)

    @property
    def failure_count(self) -> int:
        return len(self.failed)

    @property
    def success_rate(self) -> float:
        if self.total_requested == 0:
            return 0.0
        return self.success_count / self.total_requested

    def to_dict(self) -> Dict[str, Any]:
        return {
            "successful": [
                item.to_dict() if hasattr(item, "to_dict") else item for item in self.successful
            ],
            "failed": self.failed,
            "total_requested": self.total_requested,
            "success_count": self.success_count,
            "failure_count": self.failure_count,
            "success_rate": self.success_rate,
        }


@dataclass
class TraitInfo:
    """Trait information from QTL databases."""

    trait_id: str
    trait_name: str
    species: str
    category: Optional[str] = None  # production, health, reproduction, etc.
    description: Optional[str] = None
    ontology_id: Optional[str] = None  # Vertebrate Trait Ontology
    associated_genes: List[str] = field(default_factory=list)
    associated_qtls: List[str] = field(default_factory=list)
    measurement_methods: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "species": self.species,
            "category": self.category,
            "description": self.description,
            "ontology_id": self.ontology_id,
            "associated_genes": self.associated_genes,
            "associated_qtls": self.associated_qtls,
            "measurement_methods": self.measurement_methods,
        }


@dataclass
class QTLInfo:
    """QTL information for livestock."""

    qtl_id: str
    name: str
    species: str
    trait: Optional[str] = None
    trait_category: Optional[str] = None
    chromosome: Optional[str] = None
    start_bp: Optional[int] = None
    end_bp: Optional[int] = None
    peak_bp: Optional[int] = None
    lod_score: Optional[float] = None
    p_value: Optional[float] = None
    breed: Optional[str] = None
    publication_id: Optional[str] = None
    associated_genes: List[str] = field(default_factory=list)
    associated_markers: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "species": self.species,
            "trait": self.trait,
            "trait_category": self.trait_category,
            "chromosome": self.chromosome,
            "start_bp": self.start_bp,
            "end_bp": self.end_bp,
            "peak_bp": self.peak_bp,
            "lod_score": self.lod_score,
            "p_value": self.p_value,
            "breed": self.breed,
            "publication_id": self.publication_id,
            "associated_genes": self.associated_genes,
            "associated_markers": self.associated_markers,
        }


@dataclass
class BreedInfo:
    """Breed information for livestock."""

    breed_name: str
    species: str
    breed_type: Optional[str] = None  # dairy, beef, dual-purpose, etc.
    origin_country: Optional[str] = None
    description: Optional[str] = None
    characteristics: List[str] = field(default_factory=list)
    production_traits: Dict[str, Any] = field(default_factory=dict)
    common_genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "breed_name": self.breed_name,
            "species": self.species,
            "breed_type": self.breed_type,
            "origin_country": self.origin_country,
            "description": self.description,
            "characteristics": self.characteristics,
            "production_traits": self.production_traits,
            "common_genes": self.common_genes,
        }


@dataclass
class ProductionProfile:
    """Production profile for a gene or gene set."""

    gene_id: str
    species: str
    trait_associations: Dict[str, List[str]] = field(default_factory=dict)
    qtl_associations: List[QTLInfo] = field(default_factory=list)
    breed_associations: List[str] = field(default_factory=list)
    is_candidate_gene: bool = False
    literature_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "species": self.species,
            "trait_associations": self.trait_associations,
            "qtl_associations": [q.to_dict() for q in self.qtl_associations],
            "breed_associations": self.breed_associations,
            "is_candidate_gene": self.is_candidate_gene,
            "literature_count": self.literature_count,
        }


@dataclass
class VariantAnnotation:
    """Detailed variant annotation with functional predictions."""

    variant_id: str
    species: str
    chromosome: Optional[str] = None
    position: Optional[int] = None
    alleles: Optional[str] = None
    consequence: Optional[str] = None
    impact: Optional[str] = None  # HIGH, MODERATE, LOW, MODIFIER
    gene_id: Optional[str] = None
    gene_name: Optional[str] = None
    transcript_id: Optional[str] = None
    protein_change: Optional[str] = None
    sift_score: Optional[float] = None
    sift_prediction: Optional[str] = None
    polyphen_score: Optional[float] = None
    polyphen_prediction: Optional[str] = None
    maf: Optional[float] = None
    clinical_significance: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "species": self.species,
            "chromosome": self.chromosome,
            "position": self.position,
            "alleles": self.alleles,
            "consequence": self.consequence,
            "impact": self.impact,
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "transcript_id": self.transcript_id,
            "protein_change": self.protein_change,
            "sift_score": self.sift_score,
            "sift_prediction": self.sift_prediction,
            "polyphen_score": self.polyphen_score,
            "polyphen_prediction": self.polyphen_prediction,
            "maf": self.maf,
            "clinical_significance": self.clinical_significance,
        }


@dataclass
class SpeciesComparison:
    """Comparison results between two livestock species."""

    source_species: str
    target_species: str
    gene_id: Optional[str] = None
    orthologs: List[HomologyResult] = field(default_factory=list)
    syntenic_regions: List[Dict[str, Any]] = field(default_factory=list)
    conserved_domains: List[Dict[str, Any]] = field(default_factory=list)
    sequence_identity: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_species": self.source_species,
            "target_species": self.target_species,
            "gene_id": self.gene_id,
            "orthologs": [o.to_dict() for o in self.orthologs],
            "syntenic_regions": self.syntenic_regions,
            "conserved_domains": self.conserved_domains,
            "sequence_identity": self.sequence_identity,
        }


@dataclass
class GeneSetAnalysis:
    """Analysis results for a set of genes."""

    gene_ids: List[str]
    species: str
    total_genes: int = 0
    valid_genes: int = 0
    go_summary: Dict[str, int] = field(default_factory=dict)
    trait_summary: Dict[str, int] = field(default_factory=dict)
    chromosome_distribution: Dict[str, int] = field(default_factory=dict)
    variant_summary: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_ids": self.gene_ids,
            "species": self.species,
            "total_genes": self.total_genes,
            "valid_genes": self.valid_genes,
            "go_summary": self.go_summary,
            "trait_summary": self.trait_summary,
            "chromosome_distribution": self.chromosome_distribution,
            "variant_summary": self.variant_summary,
        }


@dataclass
class ExternalReference:
    """External database reference."""

    database: str
    identifier: str
    url: Optional[str] = None
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "database": self.database,
            "identifier": self.identifier,
            "url": self.url,
            "description": self.description,
        }


# =============================================================================
# Rate Limiter and Cache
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
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True, default=str)
        return hashlib.md5(key_data.encode(), usedforsecurity=False).hexdigest()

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

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


# =============================================================================
# Exception Classes
# =============================================================================


class LivestockError(Exception):
    """Base exception for livestock client errors."""

    pass


class LivestockConnectionError(LivestockError):
    """Connection error to livestock database server."""

    pass


class LivestockAPIError(LivestockError):
    """API error from livestock database server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class LivestockNotFoundError(LivestockError):
    """Resource not found error."""

    pass


class LivestockRateLimitError(LivestockError):
    """Rate limit exceeded error."""

    pass


class LivestockSpeciesError(LivestockError):
    """Invalid or unsupported species error."""

    pass


# =============================================================================
# Livestock Client
# =============================================================================


class LivestockClient:
    """
    Unified client for livestock genomics databases.

    Provides access to gene information, annotations, and variants for
    livestock species through Ensembl REST API and BovineGDB.

    Features:
    - Gene lookup by ID or symbol
    - GO annotations
    - Variant/SNP queries
    - Cross-species homology searches
    - Rate limiting (configurable per source)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client
        client = LivestockClient()

        # Lookup a cattle gene
        gene = client.get_gene("ENSBTAG00000000005", species="cattle")
        print(f"Gene: {gene.display_name}")
        print(f"Location: {gene.location}")

        # Get GO annotations
        go_terms = client.get_go_annotations("ENSBTAG00000000005")
        for go in go_terms:
            print(f"  {go.go_id}: {go.term_name}")

        # Get variants in a region
        variants = client.get_variants_by_region("cattle", "1", 1000000, 1100000)
    """

    def __init__(
        self,
        config: Optional[LivestockConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize the livestock genomics client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or LivestockConfig()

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
                "User-Agent": "AgBioData-MCP-LivestockClient/1.0",
            }
        )

        # Rate limiters for each data source
        self.ensembl_rate_limiter = RateLimiter(self.config.ensembl_rate_limit)
        self.bovinegdb_rate_limiter = RateLimiter(self.config.bovinegdb_rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info("Initialized Livestock Genomics client")

    # =========================================================================
    # Helper Methods
    # =========================================================================

    def _normalize_species(self, species: Union[str, LivestockSpecies]) -> LivestockSpecies:
        """
        Normalize species input to LivestockSpecies enum.

        Args:
            species: Species name or enum

        Returns:
            LivestockSpecies enum value

        Raises:
            LivestockSpeciesError: If species is not supported
        """
        if isinstance(species, LivestockSpecies):
            return species

        species_lower = species.lower().strip().replace(" ", "_")
        if species_lower in SPECIES_ALIASES:
            return SPECIES_ALIASES[species_lower]

        raise LivestockSpeciesError(
            f"Unsupported species: {species}. "
            f"Supported species: {', '.join(s.value for s in LivestockSpecies)}"
        )

    def _get_ensembl_species(self, species: LivestockSpecies) -> str:
        """Get Ensembl species name."""
        return SPECIES_TO_ENSEMBL[species]

    def _make_ensembl_request(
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
            LivestockConnectionError: On connection failure
            LivestockAPIError: On API error
            LivestockNotFoundError: When resource not found
            LivestockRateLimitError: When rate limited
        """
        url = f"{self.config.ensembl_base_url}/{endpoint}"

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.ensembl_rate_limiter.wait()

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
                raise LivestockNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise LivestockRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", str(response.text))
                except Exception:
                    error_msg = response.text
                raise LivestockAPIError(f"Bad request: {error_msg}", status_code=400)

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise LivestockConnectionError(f"Failed to connect to Ensembl: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise LivestockConnectionError(f"Request timeout for Ensembl: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise LivestockAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise LivestockAPIError(f"Invalid JSON response: {e}")

    def _make_bovinegdb_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
    ) -> Any:
        """
        Make an HTTP request to the BovineGDB (Tripal) API.

        Args:
            endpoint: API endpoint (relative to web services path)
            params: Query parameters
            method: HTTP method (GET or POST)

        Returns:
            Parsed JSON response

        Raises:
            LivestockConnectionError: On connection failure
            LivestockAPIError: On API error
            LivestockNotFoundError: When resource not found
        """
        base = self.config.bovinegdb_base_url.rstrip("/")
        ws_path = self.config.bovinegdb_web_services_path.strip("/")
        endpoint = endpoint.lstrip("/")
        url = f"{base}/{ws_path}/{endpoint}"

        # Clean up params
        if params:
            params = {k: v for k, v in params.items() if v is not None}

        # Check cache
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for BovineGDB {endpoint}")
                return cached

        # Respect rate limit
        self.bovinegdb_rate_limiter.wait()

        try:
            response = self.session.get(
                url,
                params=params,
                timeout=self.config.timeout,
            )

            if response.status_code == 404:
                raise LivestockNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                raise LivestockRateLimitError("BovineGDB rate limit exceeded.")

            response.raise_for_status()

            try:
                result = response.json()
            except json.JSONDecodeError:
                result = {"raw_response": response.text}

            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to BovineGDB {url}: {e}")
            raise LivestockConnectionError(f"Failed to connect to BovineGDB: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for BovineGDB {url}: {e}")
            raise LivestockConnectionError(f"Request timeout for BovineGDB: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for BovineGDB {url}: {e}")
            raise LivestockAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )

    # =========================================================================
    # Information Endpoints
    # =========================================================================

    def ping(self, source: DataSource = DataSource.ENSEMBL) -> bool:
        """
        Check if a data source is available.

        Args:
            source: The data source to check

        Returns:
            True if available, False otherwise
        """
        try:
            if source == DataSource.ENSEMBL:
                result = self._make_ensembl_request("info/ping")
                return result.get("ping", 0) == 1
            elif source == DataSource.BOVINEGDB:
                self._make_bovinegdb_request("content")
                return True
        except LivestockError:
            return False
        return False

    def get_supported_species(self) -> Dict[str, Dict[str, Any]]:
        """
        Get information about supported livestock species.

        Returns:
            Dict mapping species name to species information
        """
        species_info = {}
        for species in LivestockSpecies:
            species_info[species.value] = {
                "ensembl_name": SPECIES_TO_ENSEMBL[species],
                "taxon_id": SPECIES_TAXON_IDS[species],
                "aliases": [alias for alias, sp in SPECIES_ALIASES.items() if sp == species],
            }
        return species_info

    def get_species_info(
        self,
        species: Union[str, LivestockSpecies],
    ) -> Dict[str, Any]:
        """
        Get detailed species information from Ensembl.

        Args:
            species: Species name or enum

        Returns:
            Dict with species information
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        result = self._make_ensembl_request(
            "info/species", params={"division": "EnsemblVertebrates"}
        )

        for sp in result.get("species", []):
            if sp.get("name") == ensembl_name:
                return {
                    "name": sp.get("name"),
                    "display_name": sp.get("display_name"),
                    "common_name": sp.get("common_name"),
                    "taxon_id": sp.get("taxon_id"),
                    "assembly": sp.get("assembly"),
                    "assembly_accession": sp.get("accession"),
                    "strain": sp.get("strain"),
                    "division": sp.get("division"),
                }

        raise LivestockNotFoundError(f"Species not found in Ensembl: {species}")

    # =========================================================================
    # Gene Lookup Endpoints
    # =========================================================================

    def get_gene(
        self,
        gene_id: str,
        species: Optional[Union[str, LivestockSpecies]] = None,
        expand: bool = False,
    ) -> GeneInfo:
        """
        Get gene information by Ensembl ID.

        Args:
            gene_id: Ensembl gene stable ID (e.g., "ENSBTAG00000000005")
            species: Optional species hint (for disambiguation)
            expand: Include transcripts, exons, translations

        Returns:
            GeneInfo object with gene details

        Raises:
            LivestockNotFoundError: If gene not found
        """
        params = {"expand": 1 if expand else 0}
        if species:
            species_enum = self._normalize_species(species)
            params["species"] = self._get_ensembl_species(species_enum)

        result = self._make_ensembl_request(f"lookup/id/{gene_id}", params=params)

        return GeneInfo(
            id=result.get("id", gene_id),
            display_name=result.get("display_name"),
            description=result.get("description"),
            species=result.get("species"),
            biotype=result.get("biotype"),
            source="ensembl",
            chromosome=result.get("seq_region_name"),
            start=result.get("start"),
            end=result.get("end"),
            strand=result.get("strand"),
            assembly_name=result.get("assembly_name"),
            transcripts=result.get("Transcript", []),
        )

    def search_gene(
        self,
        query: str,
        species: Union[str, LivestockSpecies],
        search_bovinegdb: bool = True,
    ) -> List[GeneInfo]:
        """
        Search for genes by name or symbol.

        Args:
            query: Gene name or symbol to search
            species: Species to search in
            search_bovinegdb: Also search BovineGDB for cattle queries

        Returns:
            List of matching GeneInfo objects
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)
        results = []

        # Try Ensembl symbol lookup
        try:
            result = self._make_ensembl_request(
                f"lookup/symbol/{ensembl_name}/{query}", params={"expand": 0}
            )
            results.append(
                GeneInfo(
                    id=result.get("id"),
                    display_name=result.get("display_name"),
                    description=result.get("description"),
                    species=result.get("species"),
                    biotype=result.get("biotype"),
                    source="ensembl",
                    chromosome=result.get("seq_region_name"),
                    start=result.get("start"),
                    end=result.get("end"),
                    strand=result.get("strand"),
                    assembly_name=result.get("assembly_name"),
                )
            )
        except LivestockNotFoundError:
            pass

        # Try xrefs/name endpoint for more results
        try:
            xref_results = self._make_ensembl_request(f"xrefs/name/{ensembl_name}/{query}")
            seen_ids = {g.id for g in results}
            for item in xref_results:
                ensembl_id = item.get("id")
                if ensembl_id and ensembl_id not in seen_ids and item.get("type") == "gene":
                    seen_ids.add(ensembl_id)
                    try:
                        gene = self.get_gene(ensembl_id)
                        results.append(gene)
                    except LivestockNotFoundError:
                        pass
        except LivestockNotFoundError:
            pass

        # Search BovineGDB for cattle
        if search_bovinegdb and species_enum == LivestockSpecies.CATTLE:
            try:
                bovinegdb_results = self._search_bovinegdb(query)
                results.extend(bovinegdb_results)
            except LivestockError as e:
                logger.debug(f"BovineGDB search failed: {e}")

        return results

    def _search_bovinegdb(self, query: str) -> List[GeneInfo]:
        """
        Search BovineGDB for cattle genes.

        Args:
            query: Search query

        Returns:
            List of GeneInfo objects from BovineGDB
        """
        results = []

        # Try different Tripal content endpoints
        for endpoint in ["content/gene", "content/mRNA"]:
            try:
                response = self._make_bovinegdb_request(
                    endpoint, params={"name": query, "limit": 10}
                )

                members = []
                if isinstance(response, dict):
                    members = response.get("member", response.get("data", []))
                elif isinstance(response, list):
                    members = response

                for item in members:
                    if isinstance(item, dict):
                        results.append(
                            GeneInfo(
                                id=str(item.get("uniquename", item.get("id", ""))),
                                display_name=item.get("name", item.get("label")),
                                description=item.get("description"),
                                species="bos_taurus",
                                biotype=item.get("type", "gene"),
                                source="bovinegdb",
                                chromosome=item.get("srcfeature", item.get("chromosome")),
                                start=item.get("fmin", item.get("start")),
                                end=item.get("fmax", item.get("end")),
                                strand=item.get("strand"),
                            )
                        )
            except LivestockNotFoundError:
                continue

        return results

    def lookup_genes_batch(
        self,
        gene_ids: List[str],
        species: Optional[Union[str, LivestockSpecies]] = None,
    ) -> Dict[str, GeneInfo]:
        """
        Look up multiple genes by their IDs (batch query).

        Args:
            gene_ids: List of Ensembl gene IDs (max 1000)
            species: Optional species hint

        Returns:
            Dict mapping gene ID to GeneInfo
        """
        if len(gene_ids) > 1000:
            raise ValueError("Maximum 1000 IDs per batch request")

        params = {}
        if species:
            species_enum = self._normalize_species(species)
            params["species"] = self._get_ensembl_species(species_enum)

        result = self._make_ensembl_request(
            "lookup/id",
            method="POST",
            params=params,
            data={"ids": gene_ids},
        )

        genes = {}
        for gene_id, data in result.items():
            if data:
                genes[gene_id] = GeneInfo(
                    id=data.get("id", gene_id),
                    display_name=data.get("display_name"),
                    description=data.get("description"),
                    species=data.get("species"),
                    biotype=data.get("biotype"),
                    source="ensembl",
                    chromosome=data.get("seq_region_name"),
                    start=data.get("start"),
                    end=data.get("end"),
                    strand=data.get("strand"),
                    assembly_name=data.get("assembly_name"),
                )

        return genes

    # =========================================================================
    # GO Annotation Endpoints
    # =========================================================================

    def get_go_annotations(
        self,
        gene_id: str,
    ) -> List[GOAnnotation]:
        """
        Get Gene Ontology annotations for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of GOAnnotation objects
        """
        xrefs = self._make_ensembl_request(
            f"xrefs/id/{gene_id}", params={"external_db": "GO", "all_levels": 1}
        )

        go_annotations = []
        for xref in xrefs:
            if xref.get("dbname") == "GO":
                # Parse namespace from info_text if available
                namespace = None
                info_text = xref.get("info_text", "")
                if info_text:
                    if "biological_process" in info_text.lower():
                        namespace = "biological_process"
                    elif "molecular_function" in info_text.lower():
                        namespace = "molecular_function"
                    elif "cellular_component" in info_text.lower():
                        namespace = "cellular_component"

                go_annotations.append(
                    GOAnnotation(
                        go_id=xref.get("primary_id", ""),
                        term_name=xref.get("description", xref.get("display_id", "")),
                        namespace=namespace,
                        evidence_code=xref.get("info_type"),
                        gene_id=gene_id,
                        source="ensembl",
                    )
                )

        return go_annotations

    def get_xrefs(
        self,
        gene_id: str,
        external_db: Optional[str] = None,
    ) -> List[CrossReference]:
        """
        Get external cross-references for a gene.

        Args:
            gene_id: Ensembl gene ID
            external_db: Filter by external database (e.g., "GO", "UniProt", "RefSeq")

        Returns:
            List of CrossReference objects
        """
        params = {"all_levels": 1}
        if external_db:
            params["external_db"] = external_db

        result = self._make_ensembl_request(f"xrefs/id/{gene_id}", params=params)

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
                    synonyms=item.get("synonyms", []),
                )
            )

        return xrefs

    # =========================================================================
    # Variant/SNP Endpoints
    # =========================================================================

    def get_variant(
        self,
        variant_id: str,
        species: Union[str, LivestockSpecies],
    ) -> Variant:
        """
        Get variant information by ID.

        Args:
            variant_id: Variant ID (e.g., rs number)
            species: Species name

        Returns:
            Variant object with details

        Raises:
            LivestockNotFoundError: If variant not found
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        result = self._make_ensembl_request(f"variation/{ensembl_name}/{variant_id}")

        # Get mapping information
        mappings = result.get("mappings", [])
        mapping = mappings[0] if mappings else {}

        return Variant(
            id=result.get("name", variant_id),
            species=ensembl_name,
            chromosome=mapping.get("seq_region_name"),
            start=mapping.get("start"),
            end=mapping.get("end"),
            strand=mapping.get("strand"),
            alleles=mapping.get("allele_string"),
            ancestral_allele=result.get("ancestral_allele"),
            minor_allele=result.get("minor_allele"),
            maf=result.get("MAF"),
            consequence_type=result.get("most_severe_consequence"),
            clinical_significance=", ".join(result.get("clinical_significance", [])) or None,
            source="ensembl",
        )

    def get_variants_by_region(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        start: int,
        end: int,
        consequence_type: Optional[str] = None,
    ) -> List[Variant]:
        """
        Get variants in a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position
            consequence_type: Filter by consequence type

        Returns:
            List of Variant objects
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        # Limit region size to avoid timeout
        max_region_size = 5000000  # 5 Mb
        if end - start > max_region_size:
            logger.warning(
                f"Region size exceeds {max_region_size}bp. " f"Results may be incomplete."
            )
            end = start + max_region_size

        region = f"{chromosome}:{start}-{end}"
        params = {}
        if consequence_type:
            params["consequence_type"] = consequence_type

        result = self._make_ensembl_request(
            f"overlap/region/{ensembl_name}/{region}", params={"feature": "variation", **params}
        )

        variants = []
        for item in result:
            variants.append(
                Variant(
                    id=item.get("id", ""),
                    species=ensembl_name,
                    chromosome=item.get("seq_region_name"),
                    start=item.get("start"),
                    end=item.get("end"),
                    strand=item.get("strand"),
                    alleles=item.get("alleles"),
                    consequence_type=item.get("consequence_type"),
                    source="ensembl",
                )
            )

        return variants

    def get_variant_consequences(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        position: int,
        alleles: str,
    ) -> List[Dict[str, Any]]:
        """
        Get predicted consequences for a variant.

        Args:
            species: Species name
            chromosome: Chromosome name
            position: Position
            alleles: Allele string (e.g., "A/G")

        Returns:
            List of consequence predictions
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        # Use VEP (Variant Effect Predictor) endpoint
        region = f"{chromosome}:{position}:{position}/{alleles}"

        result = self._make_ensembl_request(f"vep/{ensembl_name}/region/{region}")

        consequences = []
        for item in result:
            for tc in item.get("transcript_consequences", []):
                consequences.append(
                    {
                        "gene_id": tc.get("gene_id"),
                        "gene_symbol": tc.get("gene_symbol"),
                        "transcript_id": tc.get("transcript_id"),
                        "consequence_terms": tc.get("consequence_terms", []),
                        "impact": tc.get("impact"),
                        "biotype": tc.get("biotype"),
                        "amino_acids": tc.get("amino_acids"),
                        "codons": tc.get("codons"),
                        "protein_position": tc.get("protein_start"),
                        "sift_prediction": tc.get("sift_prediction"),
                        "sift_score": tc.get("sift_score"),
                        "polyphen_prediction": tc.get("polyphen_prediction"),
                        "polyphen_score": tc.get("polyphen_score"),
                    }
                )

        return consequences

    # =========================================================================
    # Homology Endpoints
    # =========================================================================

    def get_homologs(
        self,
        gene_id: str,
        target_species: Optional[Union[str, LivestockSpecies]] = None,
        homology_type: Optional[str] = None,
    ) -> List[HomologyResult]:
        """
        Get homologs (orthologs/paralogs) for a gene.

        Args:
            gene_id: Ensembl gene ID
            target_species: Optional target species to filter results
            homology_type: Type filter (orthologues, paralogues, all)

        Returns:
            List of HomologyResult objects
        """
        # First get gene info to determine source species
        gene = self.get_gene(gene_id)
        source_species = gene.species

        params = {"compara": "vertebrates"}
        if target_species:
            species_enum = self._normalize_species(target_species)
            params["target_species"] = self._get_ensembl_species(species_enum)
        if homology_type:
            params["type"] = homology_type

        result = self._make_ensembl_request(
            f"homology/id/{source_species}/{gene_id}", params=params
        )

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
        target_species: Optional[Union[str, LivestockSpecies]] = None,
    ) -> List[HomologyResult]:
        """
        Get orthologs for a gene.

        Args:
            gene_id: Ensembl gene ID
            target_species: Optional target species

        Returns:
            List of ortholog HomologyResult objects
        """
        return self.get_homologs(
            gene_id,
            target_species=target_species,
            homology_type="orthologues",
        )

    def get_paralogs(
        self,
        gene_id: str,
    ) -> List[HomologyResult]:
        """
        Get paralogs for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of paralog HomologyResult objects
        """
        return self.get_homologs(
            gene_id,
            homology_type="paralogues",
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

        return self._make_ensembl_request(f"sequence/id/{gene_id}", params=params)

    # =========================================================================
    # Transcript and Protein Methods
    # =========================================================================

    def get_transcripts(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get all transcripts for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of transcript dictionaries
        """
        gene = self.get_gene(gene_id, expand=True)
        return gene.transcripts if gene else []

    def get_transcript_details(
        self,
        transcript_id: str,
    ) -> Dict[str, Any]:
        """
        Get detailed information for a specific transcript.

        Args:
            transcript_id: Ensembl transcript ID

        Returns:
            Dict with transcript details
        """
        result = self._make_ensembl_request(f"lookup/id/{transcript_id}", params={"expand": 1})
        return result

    def get_protein_domains(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get protein domain information for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of protein domain dictionaries
        """
        gene = self.get_gene(gene_id, expand=True)
        domains = []

        for transcript in gene.transcripts if gene else []:
            transcript_id = transcript.get("id")
            if transcript_id:
                try:
                    result = self._make_ensembl_request(
                        f"overlap/translation/{transcript_id}",
                        params={"feature": "protein_feature"},
                    )
                    for domain in result:
                        domains.append(
                            {
                                "transcript_id": transcript_id,
                                "description": domain.get("description"),
                                "start": domain.get("start"),
                                "end": domain.get("end"),
                                "id": domain.get("id"),
                                "type": domain.get("type"),
                                "interpro_id": domain.get("interpro", {}).get("id"),
                                "interpro_desc": domain.get("interpro", {}).get("description"),
                            }
                        )
                except LivestockError:
                    continue

        return domains

    def get_protein_sequence(
        self,
        gene_id: str,
    ) -> Optional[str]:
        """
        Get protein sequence for a gene (canonical transcript).

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Protein sequence string or None
        """
        try:
            result = self.get_sequence(gene_id, seq_type="protein")
            return result.get("seq")
        except LivestockError:
            return None

    # =========================================================================
    # Regulatory Region Methods
    # =========================================================================

    def get_regulatory_features(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        start: int,
        end: int,
    ) -> List[Dict[str, Any]]:
        """
        Get regulatory features in a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            List of regulatory feature dictionaries
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        region = f"{chromosome}:{start}-{end}"

        result = self._make_ensembl_request(
            f"overlap/region/{ensembl_name}/{region}", params={"feature": "regulatory"}
        )

        features = []
        for item in result:
            features.append(
                {
                    "id": item.get("id"),
                    "type": item.get("feature_type"),
                    "chromosome": item.get("seq_region_name"),
                    "start": item.get("start"),
                    "end": item.get("end"),
                    "cell_type": item.get("cell_type"),
                    "activity": item.get("activity"),
                }
            )

        return features

    def get_gene_regulatory_features(
        self,
        gene_id: str,
        upstream_bp: int = 5000,
        downstream_bp: int = 1000,
    ) -> List[Dict[str, Any]]:
        """
        Get regulatory features near a gene.

        Args:
            gene_id: Ensembl gene ID
            upstream_bp: Base pairs upstream of gene to search
            downstream_bp: Base pairs downstream of gene to search

        Returns:
            List of regulatory feature dictionaries
        """
        gene = self.get_gene(gene_id)
        if not gene or not gene.chromosome or not gene.start or not gene.end:
            return []

        species = gene.species or "bos_taurus"

        # Calculate search region based on strand
        if gene.strand == 1:
            start = max(1, gene.start - upstream_bp)
            end = gene.end + downstream_bp
        else:
            start = max(1, gene.start - downstream_bp)
            end = gene.end + upstream_bp

        return self.get_regulatory_features(species, gene.chromosome, start, end)

    # =========================================================================
    # Gene Expression Methods
    # =========================================================================

    def get_gene_expression(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get gene expression data from Ensembl.

        Note: Expression data availability varies by species.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Dict with expression data
        """
        try:
            gene = self.get_gene(gene_id)
            if not gene:
                return {"gene_id": gene_id, "error": "Gene not found"}

            species = gene.species or "bos_taurus"

            # Try to get expression from Expression Atlas if available
            result = self._make_ensembl_request(
                f"expression/atlas/id/{gene_id}", params={"species": species}
            )

            return {
                "gene_id": gene_id,
                "gene_name": gene.display_name,
                "species": species,
                "expression_data": result,
            }

        except LivestockError as e:
            return {"gene_id": gene_id, "error": str(e)}

    # =========================================================================
    # Gene Tree/Family Methods
    # =========================================================================

    def get_gene_tree(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get gene tree information for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Dict with gene tree information
        """
        try:
            result = self._make_ensembl_request(
                f"genetree/member/id/{gene_id}", params={"compara": "vertebrates"}
            )
            return result
        except LivestockError as e:
            return {"gene_id": gene_id, "error": str(e)}

    def get_gene_tree_members(
        self,
        gene_id: str,
        target_species: Optional[Union[str, LivestockSpecies]] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get members of the gene tree containing a gene.

        Args:
            gene_id: Ensembl gene ID
            target_species: Optional filter by species

        Returns:
            List of gene tree member dictionaries
        """
        tree = self.get_gene_tree(gene_id)

        if "error" in tree:
            return []

        members = []

        def extract_members(node):
            if isinstance(node, dict):
                if "id" in node and node.get("type") == "gene":
                    species = node.get("species", {}).get("scientific_name", "")
                    if target_species:
                        species_enum = self._normalize_species(target_species)
                        ensembl_name = self._get_ensembl_species(species_enum)
                        if species.lower().replace(" ", "_") != ensembl_name:
                            return
                    members.append(
                        {
                            "gene_id": node.get("id"),
                            "species": species,
                            "protein_id": node.get("protein_id"),
                        }
                    )
                for value in node.values():
                    extract_members(value)
            elif isinstance(node, list):
                for item in node:
                    extract_members(item)

        extract_members(tree)
        return members

    # =========================================================================
    # Comparative Genomics Methods
    # =========================================================================

    def get_alignment(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        start: int,
        end: int,
        target_species: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Get multiple sequence alignment for a genomic region.

        Args:
            species: Source species name
            chromosome: Chromosome name
            start: Start position
            end: End position
            target_species: Optional list of target species to align

        Returns:
            Dict with alignment data
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        region = f"{chromosome}:{start}-{end}"
        params = {
            "compara": "vertebrates",
            "method": "EPO",
        }

        if target_species:
            species_set = [ensembl_name]
            for ts in target_species:
                ts_enum = self._normalize_species(ts)
                species_set.append(self._get_ensembl_species(ts_enum))
            params["species_set"] = ";".join(species_set)

        try:
            result = self._make_ensembl_request(
                f"alignment/region/{ensembl_name}/{region}", params=params
            )
            return result
        except LivestockError as e:
            return {"error": str(e)}

    def get_synteny_regions(
        self,
        gene_id: str,
        target_species: Union[str, LivestockSpecies],
    ) -> List[Dict[str, Any]]:
        """
        Get syntenic regions for a gene in another species.

        Args:
            gene_id: Ensembl gene ID
            target_species: Target species

        Returns:
            List of synteny region dictionaries
        """
        gene = self.get_gene(gene_id)
        if not gene or not gene.chromosome or not gene.start or not gene.end:
            return []

        source_species = gene.species or "bos_taurus"
        target_enum = self._normalize_species(target_species)
        target_name = self._get_ensembl_species(target_enum)

        region = f"{gene.chromosome}:{gene.start}-{gene.end}"

        try:
            result = self._make_ensembl_request(
                f"info/assembly/map/{source_species}/{region}/{target_name}",
            )
            return result.get("mappings", [])
        except LivestockError:
            return []

    # =========================================================================
    # Ontology Methods
    # =========================================================================

    def get_ontology_term(
        self,
        ontology_id: str,
    ) -> Dict[str, Any]:
        """
        Get information about an ontology term (GO, SO, etc.).

        Args:
            ontology_id: Ontology term ID (e.g., "GO:0008150")

        Returns:
            Dict with ontology term information
        """
        try:
            return self._make_ensembl_request(f"ontology/id/{ontology_id}")
        except LivestockError as e:
            return {"ontology_id": ontology_id, "error": str(e)}

    def get_genes_for_ontology_term(
        self,
        ontology_id: str,
        species: Union[str, LivestockSpecies],
        limit: int = 100,
    ) -> List[str]:
        """
        Get genes annotated with a specific ontology term.

        Args:
            ontology_id: Ontology term ID
            species: Species name
            limit: Maximum number of results

        Returns:
            List of gene IDs
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        try:
            result = self._make_ensembl_request(
                f"ontology/id/{ontology_id}", params={"relation": "isa", "species": ensembl_name}
            )

            genes = []
            # Extract gene IDs from the result
            if isinstance(result, dict):
                for item in result.get("genes", [])[:limit]:
                    if isinstance(item, dict):
                        genes.append(item.get("stable_id", ""))
                    elif isinstance(item, str):
                        genes.append(item)

            return genes

        except LivestockError:
            return []

    # =========================================================================
    # Phenotype Methods
    # =========================================================================

    def get_phenotypes_by_gene(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get phenotypes associated with a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of phenotype dictionaries
        """
        gene = self.get_gene(gene_id)
        if not gene:
            return []

        species = gene.species or "bos_taurus"

        try:
            result = self._make_ensembl_request(f"phenotype/gene/{species}/{gene_id}")

            phenotypes = []
            for item in result:
                phenotypes.append(
                    {
                        "description": item.get("description"),
                        "source": item.get("source"),
                        "risk_allele": item.get("risk_allele"),
                        "p_value": item.get("p_value"),
                        "genes": item.get("genes", []),
                        "variants": item.get("variants", []),
                    }
                )

            return phenotypes

        except LivestockError:
            return []

    def get_phenotypes_by_variant(
        self,
        species: Union[str, LivestockSpecies],
        variant_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get phenotypes associated with a variant.

        Args:
            species: Species name
            variant_id: Variant rs ID

        Returns:
            List of phenotype dictionaries
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        try:
            result = self._make_ensembl_request(f"phenotype/variant/{ensembl_name}/{variant_id}")

            phenotypes = []
            for item in result:
                phenotypes.append(
                    {
                        "description": item.get("description"),
                        "source": item.get("source"),
                        "risk_allele": item.get("risk_allele"),
                        "p_value": item.get("p_value"),
                        "ontology_accessions": item.get("ontology_accessions", []),
                    }
                )

            return phenotypes

        except LivestockError:
            return []

    # =========================================================================
    # Archive/History Methods
    # =========================================================================

    def get_gene_archive(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get archived/historical versions of a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Dict with archive information
        """
        try:
            return self._make_ensembl_request(f"archive/id/{gene_id}")
        except LivestockError as e:
            return {"gene_id": gene_id, "error": str(e)}

    # =========================================================================
    # Region Summary Methods
    # =========================================================================

    def get_region_summary(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        start: int,
        end: int,
    ) -> Dict[str, Any]:
        """
        Get a summary of features in a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            Dict with region summary including gene count, variants, etc.
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        region = f"{chromosome}:{start}-{end}"

        summary = {
            "species": ensembl_name,
            "region": region,
            "genes": [],
            "variants": [],
            "regulatory_features": [],
        }

        # Get genes
        try:
            genes_result = self._make_ensembl_request(
                f"overlap/region/{ensembl_name}/{region}", params={"feature": "gene"}
            )
            summary["genes"] = [
                {"id": g.get("id"), "name": g.get("external_name"), "biotype": g.get("biotype")}
                for g in genes_result
            ]
            summary["gene_count"] = len(summary["genes"])
        except LivestockError:
            summary["gene_count"] = 0

        # Get variants
        try:
            variants_result = self._make_ensembl_request(
                f"overlap/region/{ensembl_name}/{region}", params={"feature": "variation"}
            )
            summary["variants"] = variants_result[:100]  # Limit for summary
            summary["variant_count"] = len(variants_result)
        except LivestockError:
            summary["variant_count"] = 0

        # Get regulatory features
        try:
            reg_result = self._make_ensembl_request(
                f"overlap/region/{ensembl_name}/{region}", params={"feature": "regulatory"}
            )
            summary["regulatory_features"] = reg_result
            summary["regulatory_count"] = len(reg_result)
        except LivestockError:
            summary["regulatory_count"] = 0

        return summary

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def get_cache_stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        if self.cache:
            return self.cache.stats()
        return {"size": 0}

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_genes(
        self,
        gene_ids: List[str],
        species: Optional[Union[str, LivestockSpecies]] = None,
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Retrieve multiple genes by their IDs.

        Args:
            gene_ids: List of Ensembl gene IDs
            species: Optional species hint
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful genes and failed requests
        """
        result = BatchResult(total_requested=len(gene_ids))

        # Use batch lookup for efficiency (max 1000)
        for i in range(0, len(gene_ids), 1000):
            batch = gene_ids[i : i + 1000]
            try:
                genes_dict = self.lookup_genes_batch(batch, species)
                for gene_id, gene_info in genes_dict.items():
                    if gene_info:
                        result.successful.append(gene_info)
                    else:
                        result.failed.append(
                            {
                                "gene_id": gene_id,
                                "error": "Not found",
                            }
                        )
            except LivestockError as e:
                if continue_on_error:
                    for gene_id in batch:
                        result.failed.append(
                            {
                                "gene_id": gene_id,
                                "error": str(e),
                            }
                        )
                else:
                    raise

        return result

    def batch_get_go_annotations(
        self,
        gene_ids: List[str],
        continue_on_error: bool = True,
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Get GO annotations for multiple genes.

        Args:
            gene_ids: List of Ensembl gene IDs
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            Dictionary mapping gene ID to list of GO annotations
        """
        results = {}
        for gene_id in gene_ids:
            try:
                annotations = self.get_go_annotations(gene_id)
                results[gene_id] = annotations
            except LivestockError as e:
                if continue_on_error:
                    results[gene_id] = []
                    logger.warning(f"Failed to get GO for {gene_id}: {e}")
                else:
                    raise
        return results

    def batch_get_variants_by_genes(
        self,
        gene_ids: List[str],
        continue_on_error: bool = True,
    ) -> Dict[str, List[Variant]]:
        """
        Get variants for multiple genes.

        Args:
            gene_ids: List of Ensembl gene IDs
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            Dictionary mapping gene ID to list of variants
        """
        results = {}
        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id)
                if gene and gene.chromosome and gene.start and gene.end:
                    variants = self.get_variants_by_region(
                        gene.species or "cattle",
                        gene.chromosome,
                        gene.start,
                        gene.end,
                    )
                    results[gene_id] = variants
                else:
                    results[gene_id] = []
            except LivestockError as e:
                if continue_on_error:
                    results[gene_id] = []
                    logger.warning(f"Failed to get variants for {gene_id}: {e}")
                else:
                    raise
        return results

    def batch_get_orthologs(
        self,
        gene_ids: List[str],
        target_species: Optional[Union[str, LivestockSpecies]] = None,
        continue_on_error: bool = True,
    ) -> Dict[str, List[HomologyResult]]:
        """
        Get orthologs for multiple genes.

        Args:
            gene_ids: List of Ensembl gene IDs
            target_species: Optional target species filter
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            Dictionary mapping gene ID to list of orthologs
        """
        results = {}
        for gene_id in gene_ids:
            try:
                orthologs = self.get_orthologs(gene_id, target_species)
                results[gene_id] = orthologs
            except LivestockError as e:
                if continue_on_error:
                    results[gene_id] = []
                    logger.warning(f"Failed to get orthologs for {gene_id}: {e}")
                else:
                    raise
        return results

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_genes_gff3(
        self,
        genes: List[GeneInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export genes to GFF3 format.

        Args:
            genes: List of GeneInfo objects
            include_header: Whether to include GFF3 header

        Returns:
            GFF3 formatted string
        """
        lines = []

        if include_header:
            lines.append("##gff-version 3")
            lines.append("##source-version LivestockClient 1.0")
            lines.append(f"##date {datetime.now().strftime('%Y-%m-%d')}")

        for gene in genes:
            if not gene.chromosome:
                continue

            seqid = gene.chromosome
            source = gene.source or "Ensembl"
            feature_type = "gene"
            start = gene.start or 1
            end = gene.end or start
            score = "."
            strand = "+" if gene.strand == 1 else "-" if gene.strand == -1 else "."
            phase = "."

            # Build attributes
            attributes = [f"ID={gene.id}"]
            if gene.display_name:
                attributes.append(f"Name={gene.display_name}")
            if gene.description:
                desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                attributes.append(f"description={desc}")
            if gene.biotype:
                attributes.append(f"biotype={gene.biotype}")
            if gene.species:
                attributes.append(f"species={gene.species}")

            attr_str = ";".join(attributes)
            line = f"{seqid}\t{source}\t{feature_type}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attr_str}"
            lines.append(line)

        return "\n".join(lines)

    def export_genes_tsv(
        self,
        genes: List[GeneInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export genes to TSV format.

        Args:
            genes: List of GeneInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "gene_id",
                "display_name",
                "description",
                "species",
                "biotype",
                "chromosome",
                "start",
                "end",
                "strand",
                "source",
            ]
            lines.append("\t".join(headers))

        for gene in genes:
            row = [
                gene.id,
                gene.display_name or "",
                gene.description or "",
                gene.species or "",
                gene.biotype or "",
                gene.chromosome or "",
                str(gene.start or ""),
                str(gene.end or ""),
                str(gene.strand or ""),
                gene.source or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genes_json(
        self,
        genes: List[GeneInfo],
        pretty: bool = True,
    ) -> str:
        """
        Export genes to JSON format.

        Args:
            genes: List of GeneInfo objects
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "Ensembl/Livestock",
            "export_date": datetime.now().isoformat(),
            "count": len(genes),
            "genes": [gene.to_dict() for gene in genes],
        }

        if pretty:
            return json.dumps(data, indent=2)
        return json.dumps(data)

    def export_variants_tsv(
        self,
        variants: List[Variant],
        include_header: bool = True,
    ) -> str:
        """
        Export variants to TSV format.

        Args:
            variants: List of Variant objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "variant_id",
                "species",
                "chromosome",
                "start",
                "end",
                "alleles",
                "maf",
                "consequence_type",
                "gene_id",
                "gene_name",
            ]
            lines.append("\t".join(headers))

        for variant in variants:
            row = [
                variant.id,
                variant.species or "",
                variant.chromosome or "",
                str(variant.start or ""),
                str(variant.end or ""),
                variant.alleles or "",
                str(variant.maf or ""),
                variant.consequence_type or "",
                variant.gene_id or "",
                variant.gene_name or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_sequences_fasta(
        self,
        gene_ids: List[str],
        seq_type: str = "cds",
    ) -> str:
        """
        Export gene sequences to FASTA format.

        Args:
            gene_ids: List of Ensembl gene IDs
            seq_type: Sequence type (genomic, cds, protein)

        Returns:
            FASTA formatted string
        """
        lines = []
        for gene_id in gene_ids:
            try:
                seq_data = self.get_sequence(gene_id, seq_type)
                sequence = seq_data.get("seq", "")
                if sequence:
                    desc = seq_data.get("desc", seq_type)
                    lines.append(f">{gene_id} {desc}")
                    # Wrap sequence at 60 characters
                    for i in range(0, len(sequence), 60):
                        lines.append(sequence[i : i + 60])
            except LivestockError:
                continue

        return "\n".join(lines)

    def export_go_annotations_tsv(
        self,
        annotations: List[GOAnnotation],
        include_header: bool = True,
    ) -> str:
        """
        Export GO annotations to TSV format.

        Args:
            annotations: List of GOAnnotation objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = ["gene_id", "go_id", "term_name", "namespace", "evidence_code", "source"]
            lines.append("\t".join(headers))

        for ann in annotations:
            row = [
                ann.gene_id or "",
                ann.go_id,
                ann.term_name,
                ann.namespace or "",
                ann.evidence_code or "",
                ann.source or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    # =========================================================================
    # Specialized Livestock Analysis Methods
    # =========================================================================

    def search_production_genes(
        self,
        species: Union[str, LivestockSpecies],
        trait_category: str,
    ) -> List[GeneInfo]:
        """
        Search for genes associated with production traits.

        Args:
            species: Livestock species
            trait_category: Trait category (milk_production, meat_quality, growth, etc.)

        Returns:
            List of candidate genes
        """
        species_enum = self._normalize_species(species)
        species_name = species_enum.value

        # Get trait keywords for this category
        traits = LIVESTOCK_TRAITS.get(species_name, {}).get(trait_category, [])
        if not traits:
            return []

        results = []

        # Search for known candidate genes
        if species_name == "cattle" and trait_category == "milk_production":
            for gene_symbol, desc in CATTLE_MILK_GENES.items():
                try:
                    found = self.search_gene(gene_symbol, species)
                    results.extend(found)
                except LivestockError:
                    continue
        elif trait_category in ("meat_quality", "growth"):
            meat_genes = MEAT_QUALITY_GENES.get(species_name, {})
            for gene_symbol in meat_genes.keys():
                try:
                    found = self.search_gene(gene_symbol, species)
                    results.extend(found)
                except LivestockError:
                    continue

        return results

    def search_disease_genes(
        self,
        species: Union[str, LivestockSpecies],
        disease: Optional[str] = None,
    ) -> List[GeneInfo]:
        """
        Search for disease-related genes.

        Args:
            species: Livestock species
            disease: Optional specific disease to search for

        Returns:
            List of disease-related genes
        """
        species_enum = self._normalize_species(species)
        species_name = species_enum.value

        # Get known disease genes for this species
        disease_genes = LIVESTOCK_DISEASE_GENES.get(species_name, {})

        results = []
        for gene_symbol, description in disease_genes.items():
            if disease and disease.lower() not in description.lower():
                continue

            try:
                found = self.search_gene(gene_symbol, species)
                results.extend(found)
            except LivestockError:
                continue

        return results

    def get_production_profile(
        self,
        gene_id: str,
    ) -> ProductionProfile:
        """
        Get production trait profile for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            ProductionProfile with trait associations
        """
        gene = self.get_gene(gene_id)
        species = gene.species.replace("_", " ") if gene and gene.species else "cattle"

        profile = ProductionProfile(
            gene_id=gene_id,
            species=species,
        )

        # Check if this is a known candidate gene
        gene_symbol = gene.display_name if gene else ""
        if gene_symbol:
            # Check milk production genes
            if gene_symbol in CATTLE_MILK_GENES:
                profile.is_candidate_gene = True
                profile.trait_associations["milk_production"] = [CATTLE_MILK_GENES[gene_symbol]]

            # Check meat quality genes
            for sp, genes in MEAT_QUALITY_GENES.items():
                if gene_symbol in genes:
                    profile.is_candidate_gene = True
                    profile.trait_associations["meat_quality"] = [genes[gene_symbol]]

        return profile

    def compare_species_orthologs(
        self,
        gene_id: str,
        target_species: Union[str, LivestockSpecies],
    ) -> SpeciesComparison:
        """
        Compare a gene between two livestock species.

        Args:
            gene_id: Source gene Ensembl ID
            target_species: Target species for comparison

        Returns:
            SpeciesComparison with ortholog and synteny information
        """
        gene = self.get_gene(gene_id)
        source_species = gene.species if gene else "bos_taurus"

        target_enum = self._normalize_species(target_species)
        target_name = self._get_ensembl_species(target_enum)

        comparison = SpeciesComparison(
            source_species=source_species,
            target_species=target_name,
            gene_id=gene_id,
        )

        # Get orthologs
        try:
            comparison.orthologs = self.get_orthologs(gene_id, target_species)
        except LivestockError:
            pass

        # Get syntenic regions
        try:
            comparison.syntenic_regions = self.get_synteny_regions(gene_id, target_species)
        except LivestockError:
            pass

        # Calculate average sequence identity
        if comparison.orthologs:
            identities = [o.perc_id for o in comparison.orthologs if o.perc_id]
            if identities:
                comparison.sequence_identity = sum(identities) / len(identities)

        return comparison

    def get_cross_species_conservation(
        self,
        gene_id: str,
        all_livestock: bool = True,
    ) -> Dict[str, SpeciesComparison]:
        """
        Get conservation across livestock species for a gene.

        Args:
            gene_id: Ensembl gene ID
            all_livestock: Compare with all livestock species

        Returns:
            Dictionary mapping species to SpeciesComparison
        """
        results = {}

        species_list = list(LivestockSpecies) if all_livestock else []

        gene = self.get_gene(gene_id)
        source_species = gene.species if gene else "bos_taurus"

        for species in species_list:
            target_name = self._get_ensembl_species(species)
            if target_name == source_species:
                continue

            try:
                comparison = self.compare_species_orthologs(gene_id, species)
                results[species.value] = comparison
            except LivestockError:
                continue

        return results

    def analyze_gene_set(
        self,
        gene_ids: List[str],
        species: Union[str, LivestockSpecies],
    ) -> GeneSetAnalysis:
        """
        Analyze a set of genes for livestock genomics.

        Args:
            gene_ids: List of Ensembl gene IDs
            species: Species for the genes

        Returns:
            GeneSetAnalysis with comprehensive results
        """
        species_enum = self._normalize_species(species)

        analysis = GeneSetAnalysis(
            gene_ids=gene_ids,
            species=species_enum.value,
            total_genes=len(gene_ids),
        )

        # Get gene information
        batch_result = self.batch_get_genes(gene_ids, species)
        analysis.valid_genes = batch_result.success_count

        # Analyze chromosome distribution
        for gene in batch_result.successful:
            if gene.chromosome:
                analysis.chromosome_distribution[gene.chromosome] = (
                    analysis.chromosome_distribution.get(gene.chromosome, 0) + 1
                )

        # Get GO annotations summary
        go_annotations = self.batch_get_go_annotations(gene_ids[:50])  # Limit for performance
        for gene_id, annotations in go_annotations.items():
            for ann in annotations:
                if ann.namespace:
                    analysis.go_summary[ann.namespace] = (
                        analysis.go_summary.get(ann.namespace, 0) + 1
                    )

        return analysis

    def get_variant_annotation(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: str,
        position: int,
        alleles: str,
    ) -> VariantAnnotation:
        """
        Get detailed annotation for a variant.

        Args:
            species: Species name
            chromosome: Chromosome name
            position: Position
            alleles: Allele string (e.g., "A/G")

        Returns:
            VariantAnnotation with functional predictions
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        annotation = VariantAnnotation(
            variant_id=f"{chromosome}:{position}:{alleles}",
            species=ensembl_name,
            chromosome=chromosome,
            position=position,
            alleles=alleles,
        )

        # Get VEP predictions
        try:
            consequences = self.get_variant_consequences(species, chromosome, position, alleles)
            if consequences:
                top_consequence = consequences[0]
                annotation.consequence = ", ".join(top_consequence.get("consequence_terms", []))
                annotation.impact = top_consequence.get("impact")
                annotation.gene_id = top_consequence.get("gene_id")
                annotation.gene_name = top_consequence.get("gene_symbol")
                annotation.transcript_id = top_consequence.get("transcript_id")
                annotation.protein_change = top_consequence.get("amino_acids")
                annotation.sift_score = top_consequence.get("sift_score")
                annotation.sift_prediction = top_consequence.get("sift_prediction")
                annotation.polyphen_score = top_consequence.get("polyphen_score")
                annotation.polyphen_prediction = top_consequence.get("polyphen_prediction")
        except LivestockError:
            pass

        return annotation

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def get_gene_external_references(
        self,
        gene_id: str,
    ) -> List[ExternalReference]:
        """
        Get external database references for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            List of ExternalReference objects
        """
        gene = self.get_gene(gene_id)
        references = []

        # Ensembl
        references.append(
            ExternalReference(
                database="Ensembl",
                identifier=gene_id,
                url=f"https://www.ensembl.org/id/{gene_id}",
                description="Ensembl Gene Browser",
            )
        )

        # Get xrefs from Ensembl
        try:
            xrefs = self.get_xrefs(gene_id)
            for xref in xrefs:
                url = None
                if xref.dbname == "UniProt/Swiss-Prot" or xref.dbname == "UniProt/TrEMBL":
                    url = f"https://www.uniprot.org/uniprotkb/{xref.primary_id}"
                elif xref.dbname == "RefSeq":
                    url = f"https://www.ncbi.nlm.nih.gov/nuccore/{xref.primary_id}"
                elif xref.dbname == "GO":
                    url = f"https://www.ebi.ac.uk/QuickGO/term/{xref.primary_id}"

                references.append(
                    ExternalReference(
                        database=xref.dbname,
                        identifier=xref.primary_id,
                        url=url,
                        description=xref.description,
                    )
                )
        except LivestockError:
            pass

        # Species-specific databases
        species = gene.species if gene else "bos_taurus"
        if "bos_taurus" in species:
            references.append(
                ExternalReference(
                    database="BovineGDB",
                    identifier=gene.display_name or gene_id,
                    url=f"https://bovinegenome.org/?q={gene.display_name or gene_id}",
                    description="Bovine Genome Database",
                )
            )
            references.append(
                ExternalReference(
                    database="CattleQTLdb",
                    identifier=gene.display_name or gene_id,
                    url=f"https://www.animalgenome.org/cgi-bin/QTLdb/BT/qsearch?symbol={gene.display_name or gene_id}",
                    description="Cattle QTL Database",
                )
            )

        return references

    def build_external_links(
        self,
        gene_id: str,
    ) -> Dict[str, str]:
        """
        Build URLs to external resources for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Dictionary of database names to URLs
        """
        gene = self.get_gene(gene_id)
        gene_name = gene.display_name if gene else gene_id
        species = gene.species if gene else "bos_taurus"

        links = {
            "ensembl": f"https://www.ensembl.org/id/{gene_id}",
            "ucsc": f"https://genome.ucsc.edu/cgi-bin/hgGene?db=bosTau9&hgg_gene={gene_id}",
            "ncbi": f"https://www.ncbi.nlm.nih.gov/gene/?term={gene_name}",
            "uniprot": f"https://www.uniprot.org/uniprotkb?query={gene_name}",
            "string": f"https://string-db.org/cgi/network?identifiers={gene_id}",
        }

        # Add species-specific links
        if "bos_taurus" in species:
            links["bovinegdb"] = f"https://bovinegenome.org/?q={gene_name}"
            links["cattle_qtldb"] = (
                f"https://www.animalgenome.org/cgi-bin/QTLdb/BT/qsearch?symbol={gene_name}"
            )
        elif "sus_scrofa" in species:
            links["pig_qtldb"] = (
                f"https://www.animalgenome.org/cgi-bin/QTLdb/SS/qsearch?symbol={gene_name}"
            )
        elif "gallus_gallus" in species:
            links["chicken_qtldb"] = (
                f"https://www.animalgenome.org/cgi-bin/QTLdb/GG/qsearch?symbol={gene_name}"
            )

        return links

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_gene_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a gene.

        Args:
            gene_id: Ensembl gene ID

        Returns:
            Dictionary with comprehensive gene summary
        """
        summary = {"gene_id": gene_id}

        # Get basic gene info
        try:
            gene = self.get_gene(gene_id, expand=True)
            summary["basic_info"] = gene.to_dict()
        except LivestockError as e:
            summary["basic_info"] = {"error": str(e)}
            return summary

        # Get GO annotations
        try:
            go_terms = self.get_go_annotations(gene_id)
            summary["go_annotations"] = {
                "count": len(go_terms),
                "by_namespace": {},
            }
            for ann in go_terms:
                ns = ann.namespace or "unknown"
                summary["go_annotations"]["by_namespace"][ns] = (
                    summary["go_annotations"]["by_namespace"].get(ns, 0) + 1
                )
        except LivestockError:
            summary["go_annotations"] = {"count": 0}

        # Get ortholog count
        try:
            orthologs = self.get_orthologs(gene_id)
            summary["orthologs"] = {
                "count": len(orthologs),
                "species": list(set(o.target_species for o in orthologs if o.target_species)),
            }
        except LivestockError:
            summary["orthologs"] = {"count": 0}

        # Get production profile
        try:
            profile = self.get_production_profile(gene_id)
            summary["production_profile"] = profile.to_dict()
        except LivestockError:
            summary["production_profile"] = {}

        # Get external links
        summary["external_links"] = self.build_external_links(gene_id)

        return summary

    def get_species_gene_statistics(
        self,
        species: Union[str, LivestockSpecies],
        chromosome: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get gene statistics for a species or chromosome.

        Args:
            species: Species name
            chromosome: Optional chromosome to analyze

        Returns:
            Dictionary with gene statistics
        """
        species_enum = self._normalize_species(species)
        ensembl_name = self._get_ensembl_species(species_enum)

        stats = {
            "species": ensembl_name,
            "chromosome": chromosome,
        }

        if chromosome:
            # Get genes on this chromosome
            try:
                # Use a representative region to estimate
                result = self._make_ensembl_request(
                    f"overlap/region/{ensembl_name}/{chromosome}:1-10000000",
                    params={"feature": "gene"},
                )
                stats["genes_in_region"] = len(result)

                # Biotype distribution
                biotypes = defaultdict(int)
                for gene in result:
                    biotype = gene.get("biotype", "unknown")
                    biotypes[biotype] += 1
                stats["biotype_distribution"] = dict(biotypes)

            except LivestockError as e:
                stats["error"] = str(e)

        return stats

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("Closed Livestock Genomics client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_livestock_client(**kwargs) -> LivestockClient:
    """Get a pre-configured Livestock Genomics client."""
    return LivestockClient(**kwargs)


def normalize_species(name: str) -> LivestockSpecies:
    """
    Normalize a species name to LivestockSpecies enum.

    Args:
        name: Species name (common or scientific)

    Returns:
        LivestockSpecies enum value

    Raises:
        LivestockSpeciesError: If species not recognized
    """
    name_lower = name.lower().strip().replace(" ", "_")
    if name_lower in SPECIES_ALIASES:
        return SPECIES_ALIASES[name_lower]

    raise LivestockSpeciesError(
        f"Unrecognized species: {name}. "
        f"Supported: {', '.join(s.value for s in LivestockSpecies)}"
    )


def get_ensembl_species_name(species: Union[str, LivestockSpecies]) -> str:
    """
    Get the Ensembl-formatted species name.

    Args:
        species: Species name or enum

    Returns:
        Ensembl species name (e.g., "bos_taurus")
    """
    if isinstance(species, LivestockSpecies):
        return SPECIES_TO_ENSEMBL[species]

    species_enum = normalize_species(species)
    return SPECIES_TO_ENSEMBL[species_enum]


def search_gene(
    query: str,
    species: Union[str, LivestockSpecies],
) -> List[GeneInfo]:
    """
    Search for genes by name or symbol.

    Args:
        query: Gene name or symbol
        species: Species to search in

    Returns:
        List of matching genes
    """
    with get_livestock_client() as client:
        return client.search_gene(query, species)


def get_gene_info(
    gene_id: str,
    species: Optional[Union[str, LivestockSpecies]] = None,
) -> GeneInfo:
    """
    Get gene information by Ensembl ID.

    Args:
        gene_id: Ensembl gene ID
        species: Optional species hint

    Returns:
        GeneInfo object
    """
    with get_livestock_client() as client:
        return client.get_gene(gene_id, species)


def get_go_annotations(
    gene_id: str,
) -> List[GOAnnotation]:
    """
    Get GO annotations for a gene.

    Args:
        gene_id: Ensembl gene ID

    Returns:
        List of GO annotations
    """
    with get_livestock_client() as client:
        return client.get_go_annotations(gene_id)


def get_orthologs(
    gene_id: str,
    target_species: Optional[Union[str, LivestockSpecies]] = None,
) -> List[HomologyResult]:
    """
    Get orthologs for a gene.

    Args:
        gene_id: Ensembl gene ID
        target_species: Optional target species filter

    Returns:
        List of ortholog results
    """
    with get_livestock_client() as client:
        return client.get_orthologs(gene_id, target_species)


def get_variants_by_region(
    species: Union[str, LivestockSpecies],
    chromosome: str,
    start: int,
    end: int,
) -> List[Variant]:
    """
    Get variants in a genomic region.

    Args:
        species: Species name
        chromosome: Chromosome name
        start: Start position
        end: End position

    Returns:
        List of variants
    """
    with get_livestock_client() as client:
        return client.get_variants_by_region(species, chromosome, start, end)


def search_milk_production_genes() -> List[GeneInfo]:
    """
    Search for cattle milk production genes.

    Returns:
        List of milk production genes
    """
    with get_livestock_client() as client:
        return client.search_production_genes("cattle", "milk_production")


def search_meat_quality_genes(
    species: Union[str, LivestockSpecies] = "cattle",
) -> List[GeneInfo]:
    """
    Search for meat quality genes.

    Args:
        species: Species (default: cattle)

    Returns:
        List of meat quality genes
    """
    with get_livestock_client() as client:
        return client.search_production_genes(species, "meat_quality")


def search_disease_resistance_genes(
    species: Union[str, LivestockSpecies],
    disease: Optional[str] = None,
) -> List[GeneInfo]:
    """
    Search for disease resistance genes.

    Args:
        species: Species to search
        disease: Optional specific disease

    Returns:
        List of disease-related genes
    """
    with get_livestock_client() as client:
        return client.search_disease_genes(species, disease)


def export_genes_to_gff3(
    gene_ids: List[str],
    species: Optional[Union[str, LivestockSpecies]] = None,
    output_file: Optional[str] = None,
) -> str:
    """
    Export genes to GFF3 format.

    Args:
        gene_ids: List of Ensembl gene IDs
        species: Optional species hint
        output_file: Optional file path to write output

    Returns:
        GFF3 formatted string
    """
    with get_livestock_client() as client:
        batch_result = client.batch_get_genes(gene_ids, species)
        gff3_content = client.export_genes_gff3(batch_result.successful)

        if output_file:
            with open(output_file, "w") as f:
                f.write(gff3_content)

        return gff3_content


def export_genes_to_tsv(
    gene_ids: List[str],
    species: Optional[Union[str, LivestockSpecies]] = None,
    output_file: Optional[str] = None,
) -> str:
    """
    Export genes to TSV format.

    Args:
        gene_ids: List of Ensembl gene IDs
        species: Optional species hint
        output_file: Optional file path to write output

    Returns:
        TSV formatted string
    """
    with get_livestock_client() as client:
        batch_result = client.batch_get_genes(gene_ids, species)
        tsv_content = client.export_genes_tsv(batch_result.successful)

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv_content)

        return tsv_content


def compare_species(
    gene_id: str,
    target_species: Union[str, LivestockSpecies],
) -> SpeciesComparison:
    """
    Compare a gene between two livestock species.

    Args:
        gene_id: Source gene Ensembl ID
        target_species: Target species

    Returns:
        SpeciesComparison object
    """
    with get_livestock_client() as client:
        return client.compare_species_orthologs(gene_id, target_species)


def get_cross_species_conservation(
    gene_id: str,
) -> Dict[str, SpeciesComparison]:
    """
    Get conservation across all livestock species for a gene.

    Args:
        gene_id: Ensembl gene ID

    Returns:
        Dictionary mapping species to comparison results
    """
    with get_livestock_client() as client:
        return client.get_cross_species_conservation(gene_id)


def analyze_gene_set(
    gene_ids: List[str],
    species: Union[str, LivestockSpecies],
) -> GeneSetAnalysis:
    """
    Analyze a set of genes for livestock genomics.

    Args:
        gene_ids: List of Ensembl gene IDs
        species: Species for the genes

    Returns:
        GeneSetAnalysis with comprehensive results
    """
    with get_livestock_client() as client:
        return client.analyze_gene_set(gene_ids, species)


def get_gene_summary(
    gene_id: str,
) -> Dict[str, Any]:
    """
    Get comprehensive summary for a gene.

    Args:
        gene_id: Ensembl gene ID

    Returns:
        Dictionary with comprehensive gene summary
    """
    with get_livestock_client() as client:
        return client.get_gene_summary(gene_id)


def get_livestock_traits(
    species: str,
) -> Dict[str, List[str]]:
    """
    Get production trait categories for a species.

    Args:
        species: Species name

    Returns:
        Dictionary of trait categories and keywords
    """
    return LIVESTOCK_TRAITS.get(species.lower(), {})


def get_major_breeds(
    species: str,
) -> List[str]:
    """
    Get major breeds for a species.

    Args:
        species: Species name

    Returns:
        List of major breed names
    """
    return MAJOR_BREEDS.get(species.lower(), [])


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Livestock Genomics Client - Quick Test")
    print("=" * 70)

    with get_livestock_client() as client:
        # Test ping
        print("\n1. Testing API connections...")
        if client.ping(DataSource.ENSEMBL):
            print("   Ensembl API is available!")
        else:
            print("   Ensembl API is not available")

        # Test supported species
        print("\n2. Supported livestock species:")
        for species, info in client.get_supported_species().items():
            print(f"   - {species}: {info['ensembl_name']} (taxon: {info['taxon_id']})")

        # Test gene lookup for cattle
        print("\n3. Looking up cattle gene ENSBTAG00000000005...")
        try:
            gene = client.get_gene("ENSBTAG00000000005")
            print(f"   ID: {gene.id}")
            print(f"   Name: {gene.display_name}")
            print(f"   Description: {gene.description}")
            print(f"   Location: {gene.location}")
            print(f"   Biotype: {gene.biotype}")
        except LivestockNotFoundError:
            print("   Gene not found")

        # Test GO annotations
        print("\n4. Getting GO annotations...")
        try:
            go_terms = client.get_go_annotations("ENSBTAG00000000005")
            print(f"   Found {len(go_terms)} GO annotations:")
            for go in go_terms[:5]:
                print(f"   - {go.go_id}: {go.term_name}")
        except LivestockError as e:
            print(f"   Error: {e}")

        # Test gene search
        print("\n5. Searching for BRCA1 in cattle...")
        try:
            results = client.search_gene("BRCA1", species="cattle", search_bovinegdb=False)
            print(f"   Found {len(results)} results:")
            for gene in results[:3]:
                print(f"   - {gene.id}: {gene.display_name}")
        except LivestockError as e:
            print(f"   Error: {e}")

        # Test orthologs
        print("\n6. Getting orthologs for cattle gene in pig...")
        try:
            orthologs = client.get_orthologs("ENSBTAG00000000005", target_species="pig")
            print(f"   Found {len(orthologs)} orthologs:")
            for orth in orthologs[:3]:
                print(f"   - {orth.target_id} ({orth.type})")
                if orth.perc_id:
                    print(f"     Identity: {orth.perc_id:.1f}%")
        except LivestockError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
