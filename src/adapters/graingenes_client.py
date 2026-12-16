"""
GrainGenes Database REST API Client.

This module provides a production-ready client for querying the GrainGenes
database, the primary repository for wheat, barley, oat, rye, and other
Triticeae genomic and genetic data.

GrainGenes Website:
- Primary: https://wheat.pw.usda.gov (USDA mirror)
- Secondary: https://graingenes.org

GrainGenes provides:
- Gene/locus data (>2900 curated genes, >4.8 million gene models)
- QTL data (>6200 quantitative trait loci)
- Marker data (>1.4 million genetic loci)
- Trait data (standardized trait ontology)
- Germplasm/accession data
- Genetic and physical maps (>4700 maps)
- Genome browser access (51+ assemblies)

Features:
- Support for GrainGenes web services API (Tripal-based)
- Search genes/loci by name, symbol, or chromosome location
- Search QTLs by trait, chromosome, or mapping population
- Search markers by name, type, or location
- Get trait information and ontology terms
- Access germplasm data
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff

Species covered:
- Wheat (Triticum aestivum and relatives)
- Barley (Hordeum vulgare)
- Oat (Avena sativa)
- Rye (Secale cereale)
- Related wild species

API Documentation:
- GrainGenes uses Tripal/Drupal with Chado database
- Web services: https://graingenes.org/web-services
- Class browsers: https://graingenes.org/GG3/class_browse

Example usage:
    # Create client for GrainGenes
    client = GrainGenesClient()

    # Search for a wheat gene
    genes = client.search_genes("Vrn-A1")

    # Get gene details
    gene = client.get_gene("Vrn-A1")

    # Search QTLs for a trait
    qtls = client.search_qtls(trait="grain yield")

    # Search markers
    markers = client.search_markers(name="Xgwm*", chromosome="1A")
"""

import hashlib
import json
import logging
import re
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


class GrainGenesServer(Enum):
    """Supported GrainGenes server instances."""

    USDA = "usda"  # https://wheat.pw.usda.gov
    PRIMARY = "primary"  # https://graingenes.org
    CUSTOM = "custom"


@dataclass
class GrainGenesConfig:
    """Configuration for GrainGenes client."""

    server: GrainGenesServer
    base_url: str
    name: str
    web_services_path: str = "/web-services"
    class_browse_path: str = "/GG3/class_browse"
    rate_limit: float = 3.0  # requests per second (conservative for USDA server)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes)
    timeout: int = 60  # request timeout in seconds (GrainGenes can be slow)
    max_retries: int = 3
    retry_backoff: float = 1.0


# Pre-configured server instances
SERVER_CONFIGS = {
    GrainGenesServer.USDA: GrainGenesConfig(
        server=GrainGenesServer.USDA,
        base_url="https://wheat.pw.usda.gov",
        name="GrainGenes (USDA)",
        rate_limit=3.0,
    ),
    GrainGenesServer.PRIMARY: GrainGenesConfig(
        server=GrainGenesServer.PRIMARY,
        base_url="https://graingenes.org",
        name="GrainGenes",
        rate_limit=3.0,
    ),
}


# Species supported by GrainGenes
GRAINGENES_SPECIES = {
    "wheat": "Triticum aestivum",
    "bread_wheat": "Triticum aestivum",
    "durum_wheat": "Triticum turgidum subsp. durum",
    "emmer_wheat": "Triticum turgidum subsp. dicoccum",
    "wild_emmer": "Triticum turgidum subsp. dicoccoides",
    "einkorn": "Triticum monococcum",
    "barley": "Hordeum vulgare",
    "wild_barley": "Hordeum spontaneum",
    "oat": "Avena sativa",
    "wild_oat": "Avena sterilis",
    "rye": "Secale cereale",
    "triticale": "x Triticosecale",
    "aegilops": "Aegilops tauschii",
}


# Common wheat chromosomes
WHEAT_CHROMOSOMES = [
    "1A",
    "1B",
    "1D",
    "2A",
    "2B",
    "2D",
    "3A",
    "3B",
    "3D",
    "4A",
    "4B",
    "4D",
    "5A",
    "5B",
    "5D",
    "6A",
    "6B",
    "6D",
    "7A",
    "7B",
    "7D",
]


# Barley chromosomes
BARLEY_CHROMOSOMES = ["1H", "2H", "3H", "4H", "5H", "6H", "7H"]


# Oat chromosomes (diploid and hexaploid)
OAT_CHROMOSOMES = [
    "1A",
    "1C",
    "1D",
    "2A",
    "2C",
    "2D",
    "3A",
    "3C",
    "3D",
    "4A",
    "4C",
    "4D",
    "5A",
    "5C",
    "5D",
    "6A",
    "6C",
    "6D",
    "7A",
    "7C",
    "7D",
]


# Rye chromosomes
RYE_CHROMOSOMES = ["1R", "2R", "3R", "4R", "5R", "6R", "7R"]


# Wheat disease resistance gene prefixes
WHEAT_DISEASE_GENES = {
    "Lr": "Leaf rust resistance",
    "Sr": "Stem rust resistance",
    "Yr": "Yellow (stripe) rust resistance",
    "Pm": "Powdery mildew resistance",
    "Fhb": "Fusarium head blight resistance",
    "Stb": "Septoria tritici blotch resistance",
    "Snn": "Stagonospora nodorum blotch resistance/sensitivity",
    "Tsn": "Tan spot/Stagonospora nodorum sensitivity",
    "Cre": "Cereal cyst nematode resistance",
    "Bdv": "Barley dwarf virus resistance",
    "Wsm": "Wheat streak mosaic resistance",
    "Sb": "Russian wheat aphid resistance",
    "Dn": "Russian wheat aphid resistance (alternate)",
    "H": "Hessian fly resistance",
}


# Wheat phenological/developmental genes
WHEAT_PHENOLOGICAL_GENES = {
    "Vrn": "Vernalization response",
    "Ppd": "Photoperiod response",
    "Eps": "Earliness per se",
    "Rht": "Reduced height (dwarfing)",
    "Gai": "GA-insensitive (dwarfing)",
}


# Wheat quality genes
WHEAT_QUALITY_GENES = {
    "Glu": "High/low molecular weight glutenin",
    "Gli": "Gliadin proteins",
    "Pina": "Puroindoline a (grain hardness)",
    "Pinb": "Puroindoline b (grain hardness)",
    "Ha": "Grain hardness",
    "Gpc": "Grain protein content",
    "Psy": "Phytoene synthase (color)",
    "Lox": "Lipoxygenase",
    "Lpx": "Lipoxygenase alternate",
    "Ppo": "Polyphenol oxidase",
    "Zds": "Zeta-carotene desaturase",
    "Pds": "Phytoene desaturase",
}


# Wheat trait categories for QTL analysis
WHEAT_TRAIT_CATEGORIES = {
    "disease_resistance": [
        "leaf rust",
        "stem rust",
        "stripe rust",
        "yellow rust",
        "powdery mildew",
        "fusarium",
        "FHB",
        "septoria",
        "tan spot",
        "scab",
        "blight",
        "smut",
        "bunts",
    ],
    "abiotic_stress": [
        "drought",
        "heat",
        "cold",
        "frost",
        "salt",
        "salinity",
        "waterlogging",
        "aluminum tolerance",
        "boron tolerance",
    ],
    "quality": [
        "protein",
        "gluten",
        "hardness",
        "starch",
        "flour",
        "bread making",
        "baking",
        "milling",
        "color",
        "yellow",
    ],
    "yield": [
        "grain yield",
        "biomass",
        "harvest index",
        "tiller",
        "spike",
        "kernel",
        "grain weight",
        "test weight",
        "thousand kernel weight",
        "TKW",
    ],
    "morphology": [
        "height",
        "heading",
        "flowering",
        "maturity",
        "awns",
        "glume",
        "spike length",
        "peduncle",
    ],
    "phenology": [
        "vernalization",
        "photoperiod",
        "earliness",
        "heading date",
        "flowering time",
        "maturity",
    ],
}


# Important wheat breeding populations
WHEAT_POPULATIONS = {
    "ITMI": "International Triticeae Mapping Initiative",
    "SynOpDH": "Synthetic x Opata DH population",
    "Arina x Forno": "Swiss winter wheat reference population",
    "Chinese Spring": "Reference genome cultivar",
    "Berkut x Krichauff": "Australian drought tolerance population",
}


# =============================================================================
# Data Classes for GrainGenes Responses
# =============================================================================


@dataclass
class Gene:
    """
    Gene/locus information from GrainGenes.

    Represents curated gene records and gene models from genome assemblies.
    """

    gene_id: str
    name: str
    symbol: Optional[str] = None
    full_name: Optional[str] = None
    description: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    arm: Optional[str] = None  # short (S) or long (L) arm
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    gene_class: Optional[str] = None  # functional class
    phenotype: Optional[str] = None
    source: Optional[str] = None  # Wheat Gene Catalogue, etc.
    # Associated data
    alleles: List[str] = field(default_factory=list)
    aliases: List[str] = field(default_factory=list)
    references: List[Dict[str, str]] = field(default_factory=list)
    associated_markers: List[str] = field(default_factory=list)
    associated_qtls: List[str] = field(default_factory=list)
    cross_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "name": self.name,
            "symbol": self.symbol,
            "full_name": self.full_name,
            "description": self.description,
            "species": self.species,
            "chromosome": self.chromosome,
            "arm": self.arm,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "gene_class": self.gene_class,
            "phenotype": self.phenotype,
            "source": self.source,
            "alleles": self.alleles,
            "aliases": self.aliases,
            "references": self.references,
            "associated_markers": self.associated_markers,
            "associated_qtls": self.associated_qtls,
            "cross_references": self.cross_references,
            "properties": self.properties,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        parts = []
        if self.chromosome:
            parts.append(self.chromosome)
            if self.arm:
                parts.append(self.arm)
        if self.start is not None and self.end is not None:
            if parts:
                return f"{parts[0]}:{self.start}-{self.end}"
            return f"{self.start}-{self.end}"
        return "".join(parts) if parts else None

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.symbol or self.name or self.gene_id


@dataclass
class QTL:
    """
    Quantitative Trait Locus from GrainGenes.

    Represents QTL records with associated trait, map position, and markers.
    """

    qtl_id: str
    name: str
    trait: Optional[str] = None
    trait_category: Optional[str] = None  # yield, disease resistance, etc.
    species: Optional[str] = None
    chromosome: Optional[str] = None
    # Map position
    map_name: Optional[str] = None
    position_start: Optional[float] = None  # cM
    position_end: Optional[float] = None  # cM
    position_peak: Optional[float] = None  # cM
    # Statistics
    lod_score: Optional[float] = None
    r_squared: Optional[float] = None  # R^2, proportion of variance explained
    additive_effect: Optional[float] = None
    # Flanking markers
    marker_left: Optional[str] = None
    marker_right: Optional[str] = None
    marker_peak: Optional[str] = None
    # Population
    mapping_population: Optional[str] = None
    population_type: Optional[str] = None  # RIL, DH, F2, etc.
    population_size: Optional[int] = None
    # Associated data
    associated_genes: List[str] = field(default_factory=list)
    references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "trait": self.trait,
            "trait_category": self.trait_category,
            "species": self.species,
            "chromosome": self.chromosome,
            "map_name": self.map_name,
            "position_start": self.position_start,
            "position_end": self.position_end,
            "position_peak": self.position_peak,
            "lod_score": self.lod_score,
            "r_squared": self.r_squared,
            "additive_effect": self.additive_effect,
            "marker_left": self.marker_left,
            "marker_right": self.marker_right,
            "marker_peak": self.marker_peak,
            "mapping_population": self.mapping_population,
            "population_type": self.population_type,
            "population_size": self.population_size,
            "associated_genes": self.associated_genes,
            "references": self.references,
            "properties": self.properties,
        }

    @property
    def interval(self) -> Optional[str]:
        """Return formatted map interval."""
        if self.position_start is not None and self.position_end is not None:
            return f"{self.position_start:.2f}-{self.position_end:.2f} cM"
        elif self.position_peak is not None:
            return f"{self.position_peak:.2f} cM"
        return None

    @property
    def flanking_markers(self) -> Optional[str]:
        """Return flanking marker interval."""
        if self.marker_left and self.marker_right:
            return f"{self.marker_left} - {self.marker_right}"
        return self.marker_peak


@dataclass
class Marker:
    """
    Genetic marker from GrainGenes.

    Represents SSR, SNP, DArT, and other marker types.
    """

    marker_id: str
    name: str
    marker_type: Optional[str] = None  # SSR, SNP, DArT, RFLP, etc.
    species: Optional[str] = None
    chromosome: Optional[str] = None
    # Map positions (may have multiple)
    map_positions: List[Dict[str, Any]] = field(default_factory=list)
    # Physical position
    physical_chromosome: Optional[str] = None
    physical_start: Optional[int] = None
    physical_end: Optional[int] = None
    # Primer information
    primer_forward: Optional[str] = None
    primer_reverse: Optional[str] = None
    product_size: Optional[str] = None
    annealing_temp: Optional[float] = None
    # Probe information (for RFLP, etc.)
    probe_name: Optional[str] = None
    probe_sequence: Optional[str] = None
    # Associated data
    aliases: List[str] = field(default_factory=list)
    associated_qtls: List[str] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_id": self.marker_id,
            "name": self.name,
            "marker_type": self.marker_type,
            "species": self.species,
            "chromosome": self.chromosome,
            "map_positions": self.map_positions,
            "physical_chromosome": self.physical_chromosome,
            "physical_start": self.physical_start,
            "physical_end": self.physical_end,
            "primer_forward": self.primer_forward,
            "primer_reverse": self.primer_reverse,
            "product_size": self.product_size,
            "annealing_temp": self.annealing_temp,
            "probe_name": self.probe_name,
            "probe_sequence": self.probe_sequence,
            "aliases": self.aliases,
            "associated_qtls": self.associated_qtls,
            "associated_genes": self.associated_genes,
            "references": self.references,
            "properties": self.properties,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.name or self.marker_id

    @property
    def primers(self) -> Optional[str]:
        """Return primer pair as string."""
        if self.primer_forward and self.primer_reverse:
            return f"F: {self.primer_forward}, R: {self.primer_reverse}"
        return None


@dataclass
class Trait:
    """
    Trait information from GrainGenes.

    Represents standardized trait ontology terms.
    """

    trait_id: str
    name: str
    description: Optional[str] = None
    category: Optional[str] = None  # disease resistance, quality, morphology, etc.
    ontology_id: Optional[str] = None  # TO:xxxxxxx
    parent_trait: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    associated_qtls: List[str] = field(default_factory=list)
    measurement_methods: List[str] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "name": self.name,
            "description": self.description,
            "category": self.category,
            "ontology_id": self.ontology_id,
            "parent_trait": self.parent_trait,
            "synonyms": self.synonyms,
            "associated_genes": self.associated_genes,
            "associated_qtls": self.associated_qtls,
            "measurement_methods": self.measurement_methods,
            "properties": self.properties,
        }


@dataclass
class Germplasm:
    """
    Germplasm/accession information from GrainGenes.

    Represents cultivars, landraces, and other genetic stocks.
    """

    germplasm_id: str
    name: str
    species: Optional[str] = None
    germplasm_type: Optional[str] = None  # cultivar, landrace, breeding line, etc.
    origin_country: Optional[str] = None
    pedigree: Optional[str] = None
    year_released: Optional[int] = None
    breeder: Optional[str] = None
    # Associated data
    aliases: List[str] = field(default_factory=list)
    traits: List[Dict[str, Any]] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    genebank_accessions: List[Dict[str, str]] = field(default_factory=list)
    references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_id": self.germplasm_id,
            "name": self.name,
            "species": self.species,
            "germplasm_type": self.germplasm_type,
            "origin_country": self.origin_country,
            "pedigree": self.pedigree,
            "year_released": self.year_released,
            "breeder": self.breeder,
            "aliases": self.aliases,
            "traits": self.traits,
            "associated_genes": self.associated_genes,
            "genebank_accessions": self.genebank_accessions,
            "references": self.references,
            "properties": self.properties,
        }


@dataclass
class GeneticMap:
    """
    Genetic map information from GrainGenes.

    Represents published genetic and physical maps.
    """

    map_id: str
    name: str
    species: Optional[str] = None
    map_type: Optional[str] = None  # genetic, physical, consensus
    population: Optional[str] = None
    population_type: Optional[str] = None
    population_size: Optional[int] = None
    marker_count: Optional[int] = None
    chromosome_count: Optional[int] = None
    total_length: Optional[float] = None  # cM or Mb
    references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "map_id": self.map_id,
            "name": self.name,
            "species": self.species,
            "map_type": self.map_type,
            "population": self.population,
            "population_type": self.population_type,
            "population_size": self.population_size,
            "marker_count": self.marker_count,
            "chromosome_count": self.chromosome_count,
            "total_length": self.total_length,
            "references": self.references,
            "properties": self.properties,
        }


@dataclass
class SearchResult:
    """Generic search result from GrainGenes."""

    result_type: str  # gene, qtl, marker, trait, germplasm, map
    result_id: str
    name: str
    description: Optional[str] = None
    url: Optional[str] = None
    score: Optional[float] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "result_type": self.result_type,
            "result_id": self.result_id,
            "name": self.name,
            "description": self.description,
            "url": self.url,
            "score": self.score,
            "properties": self.properties,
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
class ChromosomeSummary:
    """Summary statistics for a chromosome."""

    chromosome: str
    gene_count: int = 0
    qtl_count: int = 0
    marker_count: int = 0
    total_length_cm: Optional[float] = None
    total_length_bp: Optional[int] = None
    marker_density: Optional[float] = None  # markers per cM
    genes: List[Gene] = field(default_factory=list)
    qtls: List[QTL] = field(default_factory=list)
    markers: List[Marker] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chromosome": self.chromosome,
            "gene_count": self.gene_count,
            "qtl_count": self.qtl_count,
            "marker_count": self.marker_count,
            "total_length_cm": self.total_length_cm,
            "total_length_bp": self.total_length_bp,
            "marker_density": self.marker_density,
            "genes": [g.to_dict() for g in self.genes],
            "qtls": [q.to_dict() for q in self.qtls],
            "markers": [m.to_dict() for m in self.markers],
        }


@dataclass
class QTLComparison:
    """Comparison of QTLs for overlapping regions or traits."""

    qtl1: QTL
    qtl2: QTL
    overlap_type: str  # "physical", "genetic", "trait"
    overlap_region: Optional[str] = None
    shared_markers: List[str] = field(default_factory=list)
    distance_cm: Optional[float] = None
    same_trait: bool = False
    same_chromosome: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl1": self.qtl1.to_dict(),
            "qtl2": self.qtl2.to_dict(),
            "overlap_type": self.overlap_type,
            "overlap_region": self.overlap_region,
            "shared_markers": self.shared_markers,
            "distance_cm": self.distance_cm,
            "same_trait": self.same_trait,
            "same_chromosome": self.same_chromosome,
        }


@dataclass
class MarkerInterval:
    """Genetic interval defined by two markers."""

    marker_left: str
    marker_right: str
    chromosome: str
    start_cm: Optional[float] = None
    end_cm: Optional[float] = None
    start_bp: Optional[int] = None
    end_bp: Optional[int] = None
    map_name: Optional[str] = None
    genes_in_interval: List[Gene] = field(default_factory=list)
    qtls_in_interval: List[QTL] = field(default_factory=list)
    markers_in_interval: List[Marker] = field(default_factory=list)

    @property
    def interval_size_cm(self) -> Optional[float]:
        if self.start_cm is not None and self.end_cm is not None:
            return abs(self.end_cm - self.start_cm)
        return None

    @property
    def interval_size_bp(self) -> Optional[int]:
        if self.start_bp is not None and self.end_bp is not None:
            return abs(self.end_bp - self.start_bp)
        return None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_left": self.marker_left,
            "marker_right": self.marker_right,
            "chromosome": self.chromosome,
            "start_cm": self.start_cm,
            "end_cm": self.end_cm,
            "start_bp": self.start_bp,
            "end_bp": self.end_bp,
            "map_name": self.map_name,
            "interval_size_cm": self.interval_size_cm,
            "interval_size_bp": self.interval_size_bp,
            "genes_in_interval": [g.to_dict() for g in self.genes_in_interval],
            "qtls_in_interval": [q.to_dict() for q in self.qtls_in_interval],
            "markers_in_interval": [m.to_dict() for m in self.markers_in_interval],
        }


@dataclass
class DiseaseResistanceProfile:
    """Disease resistance profile for a germplasm or gene set."""

    germplasm_name: Optional[str] = None
    species: Optional[str] = None
    resistance_genes: Dict[str, List[Gene]] = field(default_factory=dict)
    resistance_qtls: Dict[str, List[QTL]] = field(default_factory=dict)
    markers_linked: Dict[str, List[Marker]] = field(default_factory=dict)
    diseases_covered: List[str] = field(default_factory=list)

    @property
    def total_resistance_genes(self) -> int:
        return sum(len(genes) for genes in self.resistance_genes.values())

    @property
    def total_resistance_qtls(self) -> int:
        return sum(len(qtls) for qtls in self.resistance_qtls.values())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_name": self.germplasm_name,
            "species": self.species,
            "resistance_genes": {
                disease: [g.to_dict() for g in genes]
                for disease, genes in self.resistance_genes.items()
            },
            "resistance_qtls": {
                disease: [q.to_dict() for q in qtls]
                for disease, qtls in self.resistance_qtls.items()
            },
            "markers_linked": {
                disease: [m.to_dict() for m in markers]
                for disease, markers in self.markers_linked.items()
            },
            "diseases_covered": self.diseases_covered,
            "total_resistance_genes": self.total_resistance_genes,
            "total_resistance_qtls": self.total_resistance_qtls,
        }


@dataclass
class PhenologyProfile:
    """Phenological/developmental profile for vernalization and photoperiod."""

    germplasm_name: Optional[str] = None
    species: Optional[str] = None
    vernalization_genes: List[Gene] = field(default_factory=list)
    photoperiod_genes: List[Gene] = field(default_factory=list)
    dwarfing_genes: List[Gene] = field(default_factory=list)
    heading_qtls: List[QTL] = field(default_factory=list)
    flowering_qtls: List[QTL] = field(default_factory=list)
    winter_spring_type: Optional[str] = None  # "winter", "spring", "facultative"
    photoperiod_sensitivity: Optional[str] = None  # "sensitive", "insensitive"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_name": self.germplasm_name,
            "species": self.species,
            "vernalization_genes": [g.to_dict() for g in self.vernalization_genes],
            "photoperiod_genes": [g.to_dict() for g in self.photoperiod_genes],
            "dwarfing_genes": [g.to_dict() for g in self.dwarfing_genes],
            "heading_qtls": [q.to_dict() for q in self.heading_qtls],
            "flowering_qtls": [q.to_dict() for q in self.flowering_qtls],
            "winter_spring_type": self.winter_spring_type,
            "photoperiod_sensitivity": self.photoperiod_sensitivity,
        }


@dataclass
class QualityProfile:
    """Grain quality profile for wheat/Triticeae."""

    germplasm_name: Optional[str] = None
    species: Optional[str] = None
    glutenin_genes: List[Gene] = field(default_factory=list)
    gliadin_genes: List[Gene] = field(default_factory=list)
    hardness_genes: List[Gene] = field(default_factory=list)
    protein_qtls: List[QTL] = field(default_factory=list)
    quality_qtls: List[QTL] = field(default_factory=list)
    hm_glutenin_score: Optional[str] = None  # HMW glutenin allele score
    grain_hardness: Optional[str] = None  # "hard", "soft"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_name": self.germplasm_name,
            "species": self.species,
            "glutenin_genes": [g.to_dict() for g in self.glutenin_genes],
            "gliadin_genes": [g.to_dict() for g in self.gliadin_genes],
            "hardness_genes": [g.to_dict() for g in self.hardness_genes],
            "protein_qtls": [q.to_dict() for q in self.protein_qtls],
            "quality_qtls": [q.to_dict() for q in self.quality_qtls],
            "hm_glutenin_score": self.hm_glutenin_score,
            "grain_hardness": self.grain_hardness,
        }


@dataclass
class SpeciesStatistics:
    """Statistics for a species in GrainGenes."""

    species: str
    scientific_name: Optional[str] = None
    gene_count: int = 0
    qtl_count: int = 0
    marker_count: int = 0
    trait_count: int = 0
    germplasm_count: int = 0
    map_count: int = 0
    chromosomes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species": self.species,
            "scientific_name": self.scientific_name,
            "gene_count": self.gene_count,
            "qtl_count": self.qtl_count,
            "marker_count": self.marker_count,
            "trait_count": self.trait_count,
            "germplasm_count": self.germplasm_count,
            "map_count": self.map_count,
            "chromosomes": self.chromosomes,
        }


@dataclass
class CrossReference:
    """Cross-reference to external database."""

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


@dataclass
class HomoeologGroup:
    """
    Homoeologous gene group across wheat subgenomes.

    In wheat, genes on chromosomes 1A, 1B, and 1D are homoeologous.
    """

    group_id: str
    chromosome_group: int  # 1-7
    genes_a: List[Gene] = field(default_factory=list)
    genes_b: List[Gene] = field(default_factory=list)
    genes_d: List[Gene] = field(default_factory=list)
    function: Optional[str] = None

    @property
    def all_genes(self) -> List[Gene]:
        return self.genes_a + self.genes_b + self.genes_d

    @property
    def subgenome_distribution(self) -> Dict[str, int]:
        return {
            "A": len(self.genes_a),
            "B": len(self.genes_b),
            "D": len(self.genes_d),
        }

    def to_dict(self) -> Dict[str, Any]:
        return {
            "group_id": self.group_id,
            "chromosome_group": self.chromosome_group,
            "genes_a": [g.to_dict() for g in self.genes_a],
            "genes_b": [g.to_dict() for g in self.genes_b],
            "genes_d": [g.to_dict() for g in self.genes_d],
            "function": self.function,
            "subgenome_distribution": self.subgenome_distribution,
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

    def __init__(self, ttl: int = 600):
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


class GrainGenesError(Exception):
    """Base exception for GrainGenes client errors."""

    pass


class GrainGenesConnectionError(GrainGenesError):
    """Connection error to GrainGenes server."""

    pass


class GrainGenesNotFoundError(GrainGenesError):
    """Resource not found error."""

    pass


class GrainGenesValidationError(GrainGenesError):
    """Request validation error."""

    pass


class GrainGenesRateLimitError(GrainGenesError):
    """Rate limit exceeded error."""

    pass


class GrainGenesServerError(GrainGenesError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# GrainGenes Client
# =============================================================================


class GrainGenesClient:
    """
    GrainGenes Database REST API client.

    Provides access to wheat, barley, oat, and rye genomic/genetic data
    through the GrainGenes web services.

    Features:
    - Gene/locus search and retrieval
    - QTL search by trait, chromosome, or population
    - Marker search and primer retrieval
    - Trait ontology access
    - Germplasm information
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client
        client = GrainGenesClient()

        # Search for genes
        genes = client.search_genes("Vrn-A1")

        # Get QTLs for a trait
        qtls = client.search_qtls(trait="stripe rust resistance")

        # Search markers on a chromosome
        markers = client.search_markers(chromosome="1A", marker_type="SSR")
    """

    def __init__(
        self,
        server: Union[GrainGenesServer, str] = GrainGenesServer.PRIMARY,
        config: Optional[GrainGenesConfig] = None,
        base_url: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize GrainGenes client.

        Args:
            server: The GrainGenes server to connect to (enum or string name)
            config: Optional custom configuration (overrides server defaults)
            base_url: Optional base URL (for custom servers)
            enable_cache: Whether to enable response caching
        """
        # Handle string server names
        if isinstance(server, str):
            try:
                server = GrainGenesServer(server.lower())
            except ValueError:
                server = GrainGenesServer.CUSTOM

        self.server = server

        # Use provided config or get from defaults
        if config:
            self.config = config
        elif server == GrainGenesServer.CUSTOM:
            if not base_url:
                raise ValueError("base_url is required for custom GrainGenes servers")
            self.config = GrainGenesConfig(
                server=server,
                base_url=base_url,
                name="Custom GrainGenes Server",
            )
        else:
            self.config = SERVER_CONFIGS[server]

        # Override base_url if provided
        if base_url and server != GrainGenesServer.CUSTOM:
            self.config = GrainGenesConfig(
                server=self.config.server,
                base_url=base_url,
                name=self.config.name,
                web_services_path=self.config.web_services_path,
                class_browse_path=self.config.class_browse_path,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
            )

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
                "Accept": "application/json, text/html, */*",
                "User-Agent": "AgBioData-MCP-GrainGenesClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(
            f"Initialized GrainGenes client for {self.config.name} at {self.config.base_url}"
        )

    def _build_url(self, endpoint: str, use_web_services: bool = True) -> str:
        """
        Build full URL for an endpoint.

        Args:
            endpoint: API endpoint
            use_web_services: Whether to use web services path

        Returns:
            Full URL
        """
        base = self.config.base_url.rstrip("/")
        endpoint = endpoint.lstrip("/")

        if use_web_services:
            ws_path = self.config.web_services_path.strip("/")
            return f"{base}/{ws_path}/{endpoint}"
        else:
            return f"{base}/{endpoint}"

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
        use_web_services: bool = True,
        accept_html: bool = False,
    ) -> Any:
        """
        Make an HTTP request to the GrainGenes server.

        Args:
            endpoint: API endpoint
            method: HTTP method (GET, POST)
            params: Query parameters
            data: Request body for POST requests
            use_cache: Whether to use caching for this request
            use_web_services: Whether to use web services path
            accept_html: Whether to accept HTML response

        Returns:
            Parsed JSON response or HTML text

        Raises:
            GrainGenesConnectionError: On connection failure
            GrainGenesNotFoundError: When resource not found
            GrainGenesRateLimitError: When rate limited
            GrainGenesServerError: On server error
        """
        url = self._build_url(endpoint, use_web_services)

        # Clean up params - remove None values
        if params:
            params = {k: v for k, v in params.items() if v is not None}

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET" and use_cache:
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            logger.debug(f"GrainGenes request: {method} {url}")

            headers = {}
            if accept_html:
                headers["Accept"] = "text/html, application/json"

            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    headers=headers,
                    timeout=self.config.timeout,
                )
            elif method == "POST":
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    headers=headers,
                    timeout=self.config.timeout,
                )
            else:
                raise ValueError(f"Unsupported HTTP method: {method}")

            # Handle specific status codes
            if response.status_code == 404:
                raise GrainGenesNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise GrainGenesRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("message", str(response.text))
                except Exception:
                    error_msg = response.text
                raise GrainGenesValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse response
            content_type = response.headers.get("Content-Type", "")
            if "application/json" in content_type:
                try:
                    result = response.json()
                except json.JSONDecodeError:
                    result = {"raw_response": response.text}
            else:
                # Return HTML or other content as-is
                result = {"html": response.text, "content_type": content_type}

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise GrainGenesConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise GrainGenesConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise GrainGenesServerError(f"HTTP error: {e}", status_code=status_code)

    # =========================================================================
    # Connection and Discovery
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the GrainGenes server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            response = self._make_request(
                "GG3",
                use_web_services=False,
                accept_html=True,
            )
            return "html" in response or response is not None
        except GrainGenesError:
            return False

    def get_available_content_types(self) -> List[str]:
        """
        Get available content types from the web services.

        Returns:
            List of available content type names
        """
        try:
            response = self._make_request("content")
            if isinstance(response, dict):
                return list(response.keys())
            return []
        except GrainGenesError:
            # Return known content types as fallback
            return ["gene", "locus", "qtl", "marker", "trait", "germplasm", "map"]

    # =========================================================================
    # Gene/Locus Endpoints
    # =========================================================================

    def search_genes(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        symbol: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
        gene_class: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Gene]:
        """
        Search for genes/loci in GrainGenes.

        Args:
            query: General search query (searches name, symbol, aliases)
            name: Gene name pattern (supports wildcards with *)
            symbol: Gene symbol pattern
            chromosome: Chromosome (e.g., "1A", "2B")
            species: Species name or common name
            gene_class: Functional gene class
            page: Page number (0-indexed)
            page_size: Results per page

        Returns:
            List of Gene objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        # Build search parameters
        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if symbol:
            params["symbol"] = symbol
        if chromosome:
            params["chromosome"] = chromosome
        if species:
            # Normalize species name
            species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if gene_class:
            params["gene_class"] = gene_class

        # Try Tripal web services endpoint
        try:
            response = self._make_request("content/gene", params=params)
            return self._parse_gene_list(response)
        except GrainGenesNotFoundError:
            pass

        # Try locus endpoint as fallback
        try:
            response = self._make_request("content/locus", params=params)
            return self._parse_gene_list(response)
        except GrainGenesNotFoundError:
            pass

        # Return empty list if no results
        return []

    def get_gene(self, gene_id: str) -> Gene:
        """
        Get detailed information about a specific gene.

        Args:
            gene_id: Gene ID or name

        Returns:
            Gene object with detailed information

        Raises:
            GrainGenesNotFoundError: If gene not found
        """
        # Try direct ID lookup
        for endpoint in [f"content/gene/{gene_id}", f"content/locus/{gene_id}"]:
            try:
                response = self._make_request(endpoint)
                return self._parse_gene(response)
            except GrainGenesNotFoundError:
                continue

        # Try search as fallback
        genes = self.search_genes(name=gene_id, page_size=1)
        if genes:
            return genes[0]

        # Try symbol search
        genes = self.search_genes(symbol=gene_id, page_size=1)
        if genes:
            return genes[0]

        raise GrainGenesNotFoundError(f"Gene not found: {gene_id}")

    def get_gene_alleles(self, gene_id: str) -> List[Dict[str, Any]]:
        """
        Get alleles for a gene.

        Args:
            gene_id: Gene ID or name

        Returns:
            List of allele information dictionaries
        """
        gene = self.get_gene(gene_id)

        alleles = []
        for allele_name in gene.alleles:
            alleles.append(
                {
                    "name": allele_name,
                    "gene": gene.name,
                }
            )

        return alleles

    def _parse_gene_list(self, response: Any) -> List[Gene]:
        """Parse gene list response."""
        genes = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    genes.append(self._parse_gene(item))
            elif members:
                genes.append(self._parse_gene(members))
        elif isinstance(response, list):
            for item in response:
                genes.append(self._parse_gene(item))

        return genes

    def _parse_gene(self, data: Any) -> Gene:
        """Parse gene data into Gene object."""
        if not isinstance(data, dict):
            return Gene(
                gene_id=str(data),
                name=str(data),
            )

        # Extract chromosome and arm from location info
        chromosome = data.get("chromosome", data.get("chr"))
        arm = data.get("arm")

        # Try to parse chromosome from combined field
        if not chromosome and data.get("location"):
            location = data.get("location", "")
            # Pattern like "1AS" -> chromosome "1A", arm "S"
            match = re.match(r"(\d+[ABD])([SL])?", location)
            if match:
                chromosome = match.group(1)
                arm = match.group(2)

        return Gene(
            gene_id=str(data.get("gene_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            symbol=data.get("symbol", data.get("gene_symbol")),
            full_name=data.get("full_name", data.get("fullname")),
            description=data.get("description", data.get("comment")),
            species=data.get("species", data.get("organism")),
            chromosome=chromosome,
            arm=arm,
            start=data.get("start", data.get("fmin")),
            end=data.get("end", data.get("fmax")),
            strand=data.get("strand"),
            gene_class=data.get("gene_class", data.get("class")),
            phenotype=data.get("phenotype"),
            source=data.get("source", data.get("data_source")),
            alleles=data.get("alleles", []),
            aliases=data.get("aliases", data.get("synonyms", [])),
            references=data.get("references", data.get("publications", [])),
            associated_markers=data.get("associated_markers", data.get("markers", [])),
            associated_qtls=data.get("associated_qtls", data.get("qtls", [])),
            cross_references=data.get("cross_references", data.get("dbxrefs", [])),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # QTL Endpoints
    # =========================================================================

    def search_qtls(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        trait: Optional[str] = None,
        trait_category: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
        mapping_population: Optional[str] = None,
        marker: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[QTL]:
        """
        Search for QTLs in GrainGenes.

        Args:
            query: General search query
            name: QTL name pattern
            trait: Trait name (e.g., "grain yield", "stripe rust resistance")
            trait_category: Trait category (e.g., "disease resistance", "quality")
            chromosome: Chromosome location
            species: Species name
            mapping_population: Mapping population name
            marker: Associated marker name
            page: Page number
            page_size: Results per page

        Returns:
            List of QTL objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if trait:
            params["trait"] = trait
        if trait_category:
            params["trait_category"] = trait_category
        if chromosome:
            params["chromosome"] = chromosome
        if species:
            species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if mapping_population:
            params["mapping_population"] = mapping_population
        if marker:
            params["marker"] = marker

        try:
            response = self._make_request("content/qtl", params=params)
            return self._parse_qtl_list(response)
        except GrainGenesNotFoundError:
            return []

    def get_qtl(self, qtl_id: str) -> QTL:
        """
        Get detailed information about a specific QTL.

        Args:
            qtl_id: QTL ID or name

        Returns:
            QTL object with detailed information

        Raises:
            GrainGenesNotFoundError: If QTL not found
        """
        try:
            response = self._make_request(f"content/qtl/{qtl_id}")
            return self._parse_qtl(response)
        except GrainGenesNotFoundError:
            pass

        # Try search as fallback
        qtls = self.search_qtls(name=qtl_id, page_size=1)
        if qtls:
            return qtls[0]

        raise GrainGenesNotFoundError(f"QTL not found: {qtl_id}")

    def get_qtls_by_trait(
        self,
        trait: str,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Get all QTLs for a specific trait.

        Args:
            trait: Trait name
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of QTL objects
        """
        return self.search_qtls(
            trait=trait,
            chromosome=chromosome,
            species=species,
            page_size=1000,
        )

    def get_qtls_by_chromosome(
        self,
        chromosome: str,
        trait: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Get all QTLs on a specific chromosome.

        Args:
            chromosome: Chromosome name (e.g., "1A", "2B")
            trait: Optional trait filter
            species: Optional species filter

        Returns:
            List of QTL objects
        """
        return self.search_qtls(
            chromosome=chromosome,
            trait=trait,
            species=species,
            page_size=1000,
        )

    def _parse_qtl_list(self, response: Any) -> List[QTL]:
        """Parse QTL list response."""
        qtls = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    qtls.append(self._parse_qtl(item))
            elif members:
                qtls.append(self._parse_qtl(members))
        elif isinstance(response, list):
            for item in response:
                qtls.append(self._parse_qtl(item))

        return qtls

    def _parse_qtl(self, data: Any) -> QTL:
        """Parse QTL data into QTL object."""
        if not isinstance(data, dict):
            return QTL(
                qtl_id=str(data),
                name=str(data),
            )

        # Parse position values
        pos_start = data.get("position_start", data.get("start_position"))
        pos_end = data.get("position_end", data.get("end_position"))
        pos_peak = data.get("position_peak", data.get("peak_position"))

        # Try to convert to float
        if pos_start is not None:
            try:
                pos_start = float(pos_start)
            except (ValueError, TypeError):
                pos_start = None
        if pos_end is not None:
            try:
                pos_end = float(pos_end)
            except (ValueError, TypeError):
                pos_end = None
        if pos_peak is not None:
            try:
                pos_peak = float(pos_peak)
            except (ValueError, TypeError):
                pos_peak = None

        return QTL(
            qtl_id=str(data.get("qtl_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            trait=data.get("trait", data.get("trait_name")),
            trait_category=data.get("trait_category", data.get("category")),
            species=data.get("species", data.get("organism")),
            chromosome=data.get("chromosome", data.get("chr")),
            map_name=data.get("map_name", data.get("map")),
            position_start=pos_start,
            position_end=pos_end,
            position_peak=pos_peak,
            lod_score=data.get("lod_score", data.get("lod")),
            r_squared=data.get("r_squared", data.get("r2")),
            additive_effect=data.get("additive_effect"),
            marker_left=data.get("marker_left", data.get("left_marker")),
            marker_right=data.get("marker_right", data.get("right_marker")),
            marker_peak=data.get("marker_peak", data.get("peak_marker")),
            mapping_population=data.get("mapping_population", data.get("population")),
            population_type=data.get("population_type"),
            population_size=data.get("population_size"),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            references=data.get("references", data.get("publications", [])),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Marker Endpoints
    # =========================================================================

    def search_markers(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        marker_type: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
        map_name: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Marker]:
        """
        Search for genetic markers in GrainGenes.

        Args:
            query: General search query
            name: Marker name pattern (supports wildcards with *)
            marker_type: Marker type (SSR, SNP, DArT, RFLP, etc.)
            chromosome: Chromosome location
            species: Species name
            map_name: Genetic map name
            page: Page number
            page_size: Results per page

        Returns:
            List of Marker objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if marker_type:
            params["marker_type"] = marker_type
        if chromosome:
            params["chromosome"] = chromosome
        if species:
            species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if map_name:
            params["map"] = map_name

        try:
            response = self._make_request("content/marker", params=params)
            return self._parse_marker_list(response)
        except GrainGenesNotFoundError:
            pass

        # Try locus endpoint as some markers are stored there
        try:
            if marker_type:
                params["type"] = marker_type
            response = self._make_request("content/locus", params=params)
            return self._parse_marker_list(response)
        except GrainGenesNotFoundError:
            return []

    def get_marker(self, marker_id: str) -> Marker:
        """
        Get detailed information about a specific marker.

        Args:
            marker_id: Marker ID or name

        Returns:
            Marker object with detailed information

        Raises:
            GrainGenesNotFoundError: If marker not found
        """
        for endpoint in [f"content/marker/{marker_id}", f"content/locus/{marker_id}"]:
            try:
                response = self._make_request(endpoint)
                return self._parse_marker(response)
            except GrainGenesNotFoundError:
                continue

        # Try search as fallback
        markers = self.search_markers(name=marker_id, page_size=1)
        if markers:
            return markers[0]

        raise GrainGenesNotFoundError(f"Marker not found: {marker_id}")

    def get_marker_primers(self, marker_id: str) -> Dict[str, Optional[str]]:
        """
        Get primer sequences for a marker.

        Args:
            marker_id: Marker ID or name

        Returns:
            Dictionary with primer_forward, primer_reverse, product_size
        """
        marker = self.get_marker(marker_id)
        return {
            "primer_forward": marker.primer_forward,
            "primer_reverse": marker.primer_reverse,
            "product_size": marker.product_size,
            "annealing_temp": marker.annealing_temp,
        }

    def get_markers_by_chromosome(
        self,
        chromosome: str,
        marker_type: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Marker]:
        """
        Get all markers on a specific chromosome.

        Args:
            chromosome: Chromosome name
            marker_type: Optional marker type filter
            species: Optional species filter

        Returns:
            List of Marker objects
        """
        return self.search_markers(
            chromosome=chromosome,
            marker_type=marker_type,
            species=species,
            page_size=1000,
        )

    def _parse_marker_list(self, response: Any) -> List[Marker]:
        """Parse marker list response."""
        markers = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    markers.append(self._parse_marker(item))
            elif members:
                markers.append(self._parse_marker(members))
        elif isinstance(response, list):
            for item in response:
                markers.append(self._parse_marker(item))

        return markers

    def _parse_marker(self, data: Any) -> Marker:
        """Parse marker data into Marker object."""
        if not isinstance(data, dict):
            return Marker(
                marker_id=str(data),
                name=str(data),
            )

        # Parse map positions
        map_positions = data.get("map_positions", [])
        if not map_positions and data.get("map"):
            map_positions = [
                {
                    "map": data.get("map"),
                    "chromosome": data.get("chromosome"),
                    "position": data.get("position"),
                }
            ]

        return Marker(
            marker_id=str(data.get("marker_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            marker_type=data.get("marker_type", data.get("type")),
            species=data.get("species", data.get("organism")),
            chromosome=data.get("chromosome", data.get("chr")),
            map_positions=map_positions,
            physical_chromosome=data.get("physical_chromosome"),
            physical_start=data.get("physical_start"),
            physical_end=data.get("physical_end"),
            primer_forward=data.get("primer_forward", data.get("forward_primer")),
            primer_reverse=data.get("primer_reverse", data.get("reverse_primer")),
            product_size=data.get("product_size"),
            annealing_temp=data.get("annealing_temp", data.get("annealing_temperature")),
            probe_name=data.get("probe_name"),
            probe_sequence=data.get("probe_sequence"),
            aliases=data.get("aliases", data.get("synonyms", [])),
            associated_qtls=data.get("associated_qtls", data.get("qtls", [])),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            references=data.get("references", data.get("publications", [])),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Trait Endpoints
    # =========================================================================

    def search_traits(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        category: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Trait]:
        """
        Search for traits in GrainGenes.

        Args:
            query: General search query
            name: Trait name pattern
            category: Trait category (disease resistance, quality, etc.)
            page: Page number
            page_size: Results per page

        Returns:
            List of Trait objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if category:
            params["category"] = category

        try:
            response = self._make_request("content/trait", params=params)
            return self._parse_trait_list(response)
        except GrainGenesNotFoundError:
            return []

    def get_trait(self, trait_id: str) -> Trait:
        """
        Get detailed information about a specific trait.

        Args:
            trait_id: Trait ID or name

        Returns:
            Trait object with detailed information

        Raises:
            GrainGenesNotFoundError: If trait not found
        """
        try:
            response = self._make_request(f"content/trait/{trait_id}")
            return self._parse_trait(response)
        except GrainGenesNotFoundError:
            pass

        # Try search as fallback
        traits = self.search_traits(name=trait_id, page_size=1)
        if traits:
            return traits[0]

        raise GrainGenesNotFoundError(f"Trait not found: {trait_id}")

    def get_trait_categories(self) -> List[str]:
        """
        Get list of trait categories.

        Returns:
            List of trait category names
        """
        # Known trait categories from GrainGenes
        return [
            "Agronomic trait",
            "Abiotic stress tolerance",
            "Biotic stress resistance",
            "Disease resistance",
            "Insect resistance",
            "Morphological trait",
            "Quality trait",
            "Yield component",
        ]

    def _parse_trait_list(self, response: Any) -> List[Trait]:
        """Parse trait list response."""
        traits = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    traits.append(self._parse_trait(item))
            elif members:
                traits.append(self._parse_trait(members))
        elif isinstance(response, list):
            for item in response:
                traits.append(self._parse_trait(item))

        return traits

    def _parse_trait(self, data: Any) -> Trait:
        """Parse trait data into Trait object."""
        if not isinstance(data, dict):
            return Trait(
                trait_id=str(data),
                name=str(data),
            )

        return Trait(
            trait_id=str(data.get("trait_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            description=data.get("description", data.get("comment")),
            category=data.get("category", data.get("trait_category")),
            ontology_id=data.get("ontology_id", data.get("to_id")),
            parent_trait=data.get("parent_trait"),
            synonyms=data.get("synonyms", data.get("aliases", [])),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            associated_qtls=data.get("associated_qtls", data.get("qtls", [])),
            measurement_methods=data.get("measurement_methods", []),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Germplasm Endpoints
    # =========================================================================

    def search_germplasm(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        species: Optional[str] = None,
        germplasm_type: Optional[str] = None,
        origin_country: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Germplasm]:
        """
        Search for germplasm/accessions in GrainGenes.

        Args:
            query: General search query
            name: Germplasm name pattern
            species: Species name
            germplasm_type: Type (cultivar, landrace, etc.)
            origin_country: Country of origin
            page: Page number
            page_size: Results per page

        Returns:
            List of Germplasm objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if species:
            species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if germplasm_type:
            params["type"] = germplasm_type
        if origin_country:
            params["country"] = origin_country

        try:
            response = self._make_request("content/germplasm", params=params)
            return self._parse_germplasm_list(response)
        except GrainGenesNotFoundError:
            pass

        # Try stock endpoint as fallback
        try:
            response = self._make_request("content/stock", params=params)
            return self._parse_germplasm_list(response)
        except GrainGenesNotFoundError:
            return []

    def get_germplasm(self, germplasm_id: str) -> Germplasm:
        """
        Get detailed information about a specific germplasm.

        Args:
            germplasm_id: Germplasm ID or name

        Returns:
            Germplasm object with detailed information

        Raises:
            GrainGenesNotFoundError: If germplasm not found
        """
        for endpoint in [f"content/germplasm/{germplasm_id}", f"content/stock/{germplasm_id}"]:
            try:
                response = self._make_request(endpoint)
                return self._parse_germplasm(response)
            except GrainGenesNotFoundError:
                continue

        # Try search as fallback
        germplasms = self.search_germplasm(name=germplasm_id, page_size=1)
        if germplasms:
            return germplasms[0]

        raise GrainGenesNotFoundError(f"Germplasm not found: {germplasm_id}")

    def _parse_germplasm_list(self, response: Any) -> List[Germplasm]:
        """Parse germplasm list response."""
        germplasms = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    germplasms.append(self._parse_germplasm(item))
            elif members:
                germplasms.append(self._parse_germplasm(members))
        elif isinstance(response, list):
            for item in response:
                germplasms.append(self._parse_germplasm(item))

        return germplasms

    def _parse_germplasm(self, data: Any) -> Germplasm:
        """Parse germplasm data into Germplasm object."""
        if not isinstance(data, dict):
            return Germplasm(
                germplasm_id=str(data),
                name=str(data),
            )

        return Germplasm(
            germplasm_id=str(data.get("germplasm_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            species=data.get("species", data.get("organism")),
            germplasm_type=data.get("germplasm_type", data.get("type")),
            origin_country=data.get("origin_country", data.get("country")),
            pedigree=data.get("pedigree"),
            year_released=data.get("year_released", data.get("release_year")),
            breeder=data.get("breeder"),
            aliases=data.get("aliases", data.get("synonyms", [])),
            traits=data.get("traits", []),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            genebank_accessions=data.get("genebank_accessions", []),
            references=data.get("references", data.get("publications", [])),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Genetic Map Endpoints
    # =========================================================================

    def search_maps(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        species: Optional[str] = None,
        map_type: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[GeneticMap]:
        """
        Search for genetic maps in GrainGenes.

        Args:
            query: General search query
            name: Map name pattern
            species: Species name
            map_type: Map type (genetic, physical, consensus)
            page: Page number
            page_size: Results per page

        Returns:
            List of GeneticMap objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        if query:
            params["q"] = query
        if name:
            params["name"] = name
        if species:
            species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if map_type:
            params["type"] = map_type

        try:
            response = self._make_request("content/map", params=params)
            return self._parse_map_list(response)
        except GrainGenesNotFoundError:
            return []

    def get_map(self, map_id: str) -> GeneticMap:
        """
        Get detailed information about a specific genetic map.

        Args:
            map_id: Map ID or name

        Returns:
            GeneticMap object with detailed information

        Raises:
            GrainGenesNotFoundError: If map not found
        """
        try:
            response = self._make_request(f"content/map/{map_id}")
            return self._parse_map(response)
        except GrainGenesNotFoundError:
            pass

        # Try search as fallback
        maps = self.search_maps(name=map_id, page_size=1)
        if maps:
            return maps[0]

        raise GrainGenesNotFoundError(f"Map not found: {map_id}")

    def _parse_map_list(self, response: Any) -> List[GeneticMap]:
        """Parse map list response."""
        maps = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    maps.append(self._parse_map(item))
            elif members:
                maps.append(self._parse_map(members))
        elif isinstance(response, list):
            for item in response:
                maps.append(self._parse_map(item))

        return maps

    def _parse_map(self, data: Any) -> GeneticMap:
        """Parse map data into GeneticMap object."""
        if not isinstance(data, dict):
            return GeneticMap(
                map_id=str(data),
                name=str(data),
            )

        return GeneticMap(
            map_id=str(data.get("map_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("label", "")),
            species=data.get("species", data.get("organism")),
            map_type=data.get("map_type", data.get("type")),
            population=data.get("population", data.get("mapping_population")),
            population_type=data.get("population_type"),
            population_size=data.get("population_size"),
            marker_count=data.get("marker_count", data.get("num_markers")),
            chromosome_count=data.get("chromosome_count", data.get("num_chromosomes")),
            total_length=data.get("total_length", data.get("length")),
            references=data.get("references", data.get("publications", [])),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # General Search
    # =========================================================================

    def search(
        self,
        query: str,
        search_types: Optional[List[str]] = None,
        species: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[SearchResult]:
        """
        General search across all data types.

        Args:
            query: Search query
            search_types: Types to search (gene, qtl, marker, trait, germplasm, map)
            species: Optional species filter
            page: Page number
            page_size: Results per page

        Returns:
            List of SearchResult objects
        """
        if search_types is None:
            search_types = ["gene", "qtl", "marker", "trait", "germplasm", "map"]

        results = []

        for search_type in search_types:
            try:
                if search_type == "gene":
                    items = self.search_genes(
                        query=query, species=species, page=page, page_size=page_size
                    )
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="gene",
                                result_id=item.gene_id,
                                name=item.display_name,
                                description=item.description,
                                properties={"chromosome": item.chromosome, "species": item.species},
                            )
                        )
                elif search_type == "qtl":
                    items = self.search_qtls(
                        query=query, species=species, page=page, page_size=page_size
                    )
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="qtl",
                                result_id=item.qtl_id,
                                name=item.name,
                                description=item.trait,
                                properties={"chromosome": item.chromosome, "trait": item.trait},
                            )
                        )
                elif search_type == "marker":
                    items = self.search_markers(
                        query=query, species=species, page=page, page_size=page_size
                    )
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="marker",
                                result_id=item.marker_id,
                                name=item.display_name,
                                description=item.marker_type,
                                properties={
                                    "chromosome": item.chromosome,
                                    "type": item.marker_type,
                                },
                            )
                        )
                elif search_type == "trait":
                    items = self.search_traits(query=query, page=page, page_size=page_size)
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="trait",
                                result_id=item.trait_id,
                                name=item.name,
                                description=item.description,
                                properties={"category": item.category},
                            )
                        )
                elif search_type == "germplasm":
                    items = self.search_germplasm(
                        query=query, species=species, page=page, page_size=page_size
                    )
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="germplasm",
                                result_id=item.germplasm_id,
                                name=item.name,
                                description=item.germplasm_type,
                                properties={"species": item.species, "type": item.germplasm_type},
                            )
                        )
                elif search_type == "map":
                    items = self.search_maps(
                        query=query, species=species, page=page, page_size=page_size
                    )
                    for item in items:
                        results.append(
                            SearchResult(
                                result_type="map",
                                result_id=item.map_id,
                                name=item.name,
                                description=item.map_type,
                                properties={"species": item.species, "type": item.map_type},
                            )
                        )
            except GrainGenesError as e:
                logger.warning(f"Search failed for type {search_type}: {e}")
                continue

        return results

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_species_list(self) -> Dict[str, str]:
        """
        Get list of supported species.

        Returns:
            Dictionary mapping common names to scientific names
        """
        return GRAINGENES_SPECIES.copy()

    def get_wheat_chromosomes(self) -> List[str]:
        """
        Get list of wheat chromosome names.

        Returns:
            List of chromosome names (e.g., ["1A", "1B", "1D", ...])
        """
        return WHEAT_CHROMOSOMES.copy()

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
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Retrieve multiple genes by their IDs.

        Args:
            gene_ids: List of gene IDs or names
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful genes and failed requests
        """
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id)
                result.successful.append(gene)
            except GrainGenesError as e:
                if continue_on_error:
                    result.failed.append(
                        {
                            "gene_id": gene_id,
                            "error": str(e),
                        }
                    )
                    logger.warning(f"Failed to get gene {gene_id}: {e}")
                else:
                    raise

        return result

    def batch_get_qtls(
        self,
        qtl_ids: List[str],
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Retrieve multiple QTLs by their IDs.

        Args:
            qtl_ids: List of QTL IDs or names
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful QTLs and failed requests
        """
        result = BatchResult(total_requested=len(qtl_ids))

        for qtl_id in qtl_ids:
            try:
                qtl = self.get_qtl(qtl_id)
                result.successful.append(qtl)
            except GrainGenesError as e:
                if continue_on_error:
                    result.failed.append(
                        {
                            "qtl_id": qtl_id,
                            "error": str(e),
                        }
                    )
                    logger.warning(f"Failed to get QTL {qtl_id}: {e}")
                else:
                    raise

        return result

    def batch_get_markers(
        self,
        marker_ids: List[str],
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Retrieve multiple markers by their IDs.

        Args:
            marker_ids: List of marker IDs or names
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful markers and failed requests
        """
        result = BatchResult(total_requested=len(marker_ids))

        for marker_id in marker_ids:
            try:
                marker = self.get_marker(marker_id)
                result.successful.append(marker)
            except GrainGenesError as e:
                if continue_on_error:
                    result.failed.append(
                        {
                            "marker_id": marker_id,
                            "error": str(e),
                        }
                    )
                    logger.warning(f"Failed to get marker {marker_id}: {e}")
                else:
                    raise

        return result

    def batch_search_genes_by_chromosome(
        self,
        chromosomes: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, List[Gene]]:
        """
        Search genes across multiple chromosomes.

        Args:
            chromosomes: List of chromosome names
            species: Optional species filter

        Returns:
            Dictionary mapping chromosome to list of genes
        """
        results = {}
        for chrom in chromosomes:
            try:
                genes = self.search_genes(
                    chromosome=chrom,
                    species=species,
                    page_size=1000,
                )
                results[chrom] = genes
            except GrainGenesError as e:
                logger.warning(f"Failed to search genes on {chrom}: {e}")
                results[chrom] = []
        return results

    def batch_search_qtls_by_trait(
        self,
        traits: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, List[QTL]]:
        """
        Search QTLs for multiple traits.

        Args:
            traits: List of trait names or keywords
            species: Optional species filter

        Returns:
            Dictionary mapping trait to list of QTLs
        """
        results = {}
        for trait in traits:
            try:
                qtls = self.search_qtls(
                    trait=trait,
                    species=species,
                    page_size=1000,
                )
                results[trait] = qtls
            except GrainGenesError as e:
                logger.warning(f"Failed to search QTLs for {trait}: {e}")
                results[trait] = []
        return results

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_genes_gff3(
        self,
        genes: List[Gene],
        include_header: bool = True,
    ) -> str:
        """
        Export genes to GFF3 format.

        Args:
            genes: List of Gene objects
            include_header: Whether to include GFF3 header

        Returns:
            GFF3 formatted string
        """
        lines = []

        if include_header:
            lines.append("##gff-version 3")
            lines.append("##source-version GrainGenes-Client 1.0")
            lines.append(f"##date {datetime.now().strftime('%Y-%m-%d')}")

        for gene in genes:
            if not gene.chromosome:
                continue

            seqid = gene.chromosome
            source = gene.source or "GrainGenes"
            feature_type = "gene"
            start = gene.start or 1
            end = gene.end or start
            score = "."
            strand = gene.strand or "."
            phase = "."

            # Build attributes
            attributes = [f"ID={gene.gene_id}"]
            if gene.name:
                attributes.append(f"Name={gene.name}")
            if gene.symbol:
                attributes.append(f"symbol={gene.symbol}")
            if gene.description:
                desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                attributes.append(f"description={desc}")
            if gene.species:
                attributes.append(f"organism={gene.species}")
            if gene.gene_class:
                attributes.append(f"gene_class={gene.gene_class}")
            if gene.aliases:
                aliases = ",".join(gene.aliases)
                attributes.append(f"aliases={aliases}")

            attr_str = ";".join(attributes)
            line = f"{seqid}\t{source}\t{feature_type}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attr_str}"
            lines.append(line)

        return "\n".join(lines)

    def export_markers_tsv(
        self,
        markers: List[Marker],
        include_header: bool = True,
        include_primers: bool = True,
    ) -> str:
        """
        Export markers to TSV format.

        Args:
            markers: List of Marker objects
            include_header: Whether to include header row
            include_primers: Whether to include primer sequences

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "marker_id",
                "name",
                "marker_type",
                "chromosome",
                "species",
                "physical_start",
                "physical_end",
            ]
            if include_primers:
                headers.extend(
                    ["primer_forward", "primer_reverse", "product_size", "annealing_temp"]
                )
            lines.append("\t".join(headers))

        for marker in markers:
            row = [
                marker.marker_id,
                marker.name,
                marker.marker_type or "",
                marker.chromosome or "",
                marker.species or "",
                str(marker.physical_start or ""),
                str(marker.physical_end or ""),
            ]
            if include_primers:
                row.extend(
                    [
                        marker.primer_forward or "",
                        marker.primer_reverse or "",
                        marker.product_size or "",
                        str(marker.annealing_temp or ""),
                    ]
                )
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_qtls_tsv(
        self,
        qtls: List[QTL],
        include_header: bool = True,
    ) -> str:
        """
        Export QTLs to TSV format.

        Args:
            qtls: List of QTL objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "qtl_id",
                "name",
                "trait",
                "trait_category",
                "chromosome",
                "species",
                "map_name",
                "position_start",
                "position_end",
                "position_peak",
                "lod_score",
                "r_squared",
                "marker_left",
                "marker_right",
                "marker_peak",
                "mapping_population",
                "population_type",
                "population_size",
            ]
            lines.append("\t".join(headers))

        for qtl in qtls:
            row = [
                qtl.qtl_id,
                qtl.name,
                qtl.trait or "",
                qtl.trait_category or "",
                qtl.chromosome or "",
                qtl.species or "",
                qtl.map_name or "",
                str(qtl.position_start or ""),
                str(qtl.position_end or ""),
                str(qtl.position_peak or ""),
                str(qtl.lod_score or ""),
                str(qtl.r_squared or ""),
                qtl.marker_left or "",
                qtl.marker_right or "",
                qtl.marker_peak or "",
                qtl.mapping_population or "",
                qtl.population_type or "",
                str(qtl.population_size or ""),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genes_json(
        self,
        genes: List[Gene],
        pretty: bool = True,
    ) -> str:
        """
        Export genes to JSON format.

        Args:
            genes: List of Gene objects
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "GrainGenes",
            "export_date": datetime.now().isoformat(),
            "count": len(genes),
            "genes": [gene.to_dict() for gene in genes],
        }

        if pretty:
            return json.dumps(data, indent=2, default=str)
        return json.dumps(data, default=str)

    def export_qtls_json(
        self,
        qtls: List[QTL],
        pretty: bool = True,
    ) -> str:
        """
        Export QTLs to JSON format.

        Args:
            qtls: List of QTL objects
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "GrainGenes",
            "export_date": datetime.now().isoformat(),
            "count": len(qtls),
            "qtls": [qtl.to_dict() for qtl in qtls],
        }

        if pretty:
            return json.dumps(data, indent=2, default=str)
        return json.dumps(data, default=str)

    def export_markers_json(
        self,
        markers: List[Marker],
        pretty: bool = True,
    ) -> str:
        """
        Export markers to JSON format.

        Args:
            markers: List of Marker objects
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "GrainGenes",
            "export_date": datetime.now().isoformat(),
            "count": len(markers),
            "markers": [marker.to_dict() for marker in markers],
        }

        if pretty:
            return json.dumps(data, indent=2, default=str)
        return json.dumps(data, default=str)

    def export_marker_primers_fasta(
        self,
        markers: List[Marker],
        primer_type: str = "both",
    ) -> str:
        """
        Export marker primers in FASTA format.

        Args:
            markers: List of Marker objects
            primer_type: "forward", "reverse", or "both"

        Returns:
            FASTA formatted string with primer sequences
        """
        lines = []

        for marker in markers:
            if primer_type in ("both", "forward") and marker.primer_forward:
                lines.append(f">{marker.name}_F {marker.marker_type or 'marker'}")
                lines.append(marker.primer_forward)

            if primer_type in ("both", "reverse") and marker.primer_reverse:
                lines.append(f">{marker.name}_R {marker.marker_type or 'marker'}")
                lines.append(marker.primer_reverse)

        return "\n".join(lines)

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_chromosome_summary(
        self,
        chromosome: str,
        species: Optional[str] = None,
        include_details: bool = False,
    ) -> ChromosomeSummary:
        """
        Get summary statistics for a chromosome.

        Args:
            chromosome: Chromosome name (e.g., "1A")
            species: Optional species filter
            include_details: Whether to include full gene/QTL/marker lists

        Returns:
            ChromosomeSummary with counts and optionally details
        """
        genes = self.search_genes(chromosome=chromosome, species=species, page_size=1000)
        qtls = self.search_qtls(chromosome=chromosome, species=species, page_size=1000)
        markers = self.search_markers(chromosome=chromosome, species=species, page_size=1000)

        summary = ChromosomeSummary(
            chromosome=chromosome,
            gene_count=len(genes),
            qtl_count=len(qtls),
            marker_count=len(markers),
        )

        if include_details:
            summary.genes = genes
            summary.qtls = qtls
            summary.markers = markers

        return summary

    def get_species_statistics(
        self,
        species: str,
    ) -> SpeciesStatistics:
        """
        Get statistics for a species in GrainGenes.

        Args:
            species: Species common name or scientific name

        Returns:
            SpeciesStatistics object
        """
        species_normalized = GRAINGENES_SPECIES.get(species.lower(), species)

        # Get chromosomes for species
        chromosomes = []
        if "triticum" in species_normalized.lower() or species.lower() == "wheat":
            chromosomes = WHEAT_CHROMOSOMES.copy()
        elif "hordeum" in species_normalized.lower() or species.lower() == "barley":
            chromosomes = BARLEY_CHROMOSOMES.copy()
        elif "avena" in species_normalized.lower() or species.lower() == "oat":
            chromosomes = OAT_CHROMOSOMES.copy()
        elif "secale" in species_normalized.lower() or species.lower() == "rye":
            chromosomes = RYE_CHROMOSOMES.copy()

        # Sample counts (actual API may have count endpoints)
        genes = self.search_genes(species=species, page_size=1)
        qtls = self.search_qtls(species=species, page_size=1)
        markers = self.search_markers(species=species, page_size=1)
        germplasms = self.search_germplasm(species=species, page_size=1)
        maps = self.search_maps(species=species, page_size=1)

        return SpeciesStatistics(
            species=species,
            scientific_name=species_normalized,
            gene_count=len(genes),  # Note: actual count may be higher
            qtl_count=len(qtls),
            marker_count=len(markers),
            germplasm_count=len(germplasms),
            map_count=len(maps),
            chromosomes=chromosomes,
        )

    def get_trait_summary(
        self,
        trait: str,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get summary of QTLs and genes for a trait.

        Args:
            trait: Trait name or keyword
            species: Optional species filter

        Returns:
            Dictionary with trait summary
        """
        qtls = self.search_qtls(trait=trait, species=species, page_size=1000)
        genes = self.search_genes(query=trait, species=species, page_size=1000)

        # Group QTLs by chromosome
        qtls_by_chromosome: Dict[str, List[QTL]] = defaultdict(list)
        for qtl in qtls:
            if qtl.chromosome:
                qtls_by_chromosome[qtl.chromosome].append(qtl)

        return {
            "trait": trait,
            "species": species,
            "total_qtls": len(qtls),
            "total_genes": len(genes),
            "qtls_by_chromosome": {
                chrom: len(qlist) for chrom, qlist in qtls_by_chromosome.items()
            },
            "chromosomes_with_qtls": list(qtls_by_chromosome.keys()),
            "qtls": [q.to_dict() for q in qtls[:50]],  # Limit detail output
            "genes": [g.to_dict() for g in genes[:50]],
        }

    # =========================================================================
    # Specialized Wheat/Triticeae Breeding Methods
    # =========================================================================

    def search_disease_resistance_genes(
        self,
        disease: Optional[str] = None,
        gene_prefix: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Gene]:
        """
        Search for disease resistance genes.

        Args:
            disease: Disease name (e.g., "leaf rust", "stripe rust")
            gene_prefix: Gene prefix (e.g., "Lr", "Sr", "Yr")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of disease resistance genes
        """
        results = []

        # If gene prefix specified, search directly
        if gene_prefix:
            genes = self.search_genes(
                name=f"{gene_prefix}*",
                chromosome=chromosome,
                species=species,
                page_size=1000,
            )
            results.extend(genes)
        elif disease:
            # Map disease to gene prefixes
            disease_lower = disease.lower()
            for prefix, desc in WHEAT_DISEASE_GENES.items():
                if disease_lower in desc.lower():
                    genes = self.search_genes(
                        name=f"{prefix}*",
                        chromosome=chromosome,
                        species=species,
                        page_size=500,
                    )
                    results.extend(genes)
        else:
            # Search all disease resistance genes
            for prefix in WHEAT_DISEASE_GENES.keys():
                genes = self.search_genes(
                    name=f"{prefix}*",
                    chromosome=chromosome,
                    species=species,
                    page_size=200,
                )
                results.extend(genes)

        return results

    def search_disease_resistance_qtls(
        self,
        disease: str,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Search for disease resistance QTLs.

        Args:
            disease: Disease name (e.g., "rust", "fusarium", "powdery mildew")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of disease resistance QTLs
        """
        return self.search_qtls(
            trait=disease,
            trait_category="disease resistance",
            chromosome=chromosome,
            species=species,
            page_size=1000,
        )

    def get_disease_resistance_profile(
        self,
        diseases: Optional[List[str]] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> DiseaseResistanceProfile:
        """
        Build a disease resistance profile.

        Args:
            diseases: List of disease names to include
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            DiseaseResistanceProfile with genes and QTLs
        """
        if diseases is None:
            diseases = [
                "leaf rust",
                "stem rust",
                "stripe rust",
                "powdery mildew",
                "fusarium",
                "septoria",
            ]

        profile = DiseaseResistanceProfile(species=species)
        profile.diseases_covered = diseases

        for disease in diseases:
            # Get genes
            genes = self.search_disease_resistance_genes(
                disease=disease,
                chromosome=chromosome,
                species=species,
            )
            if genes:
                profile.resistance_genes[disease] = genes

            # Get QTLs
            qtls = self.search_disease_resistance_qtls(
                disease=disease,
                chromosome=chromosome,
                species=species,
            )
            if qtls:
                profile.resistance_qtls[disease] = qtls

        return profile

    def search_vernalization_genes(
        self,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Gene]:
        """
        Search for vernalization response genes (Vrn genes).

        Args:
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of vernalization genes
        """
        return self.search_genes(
            name="Vrn*",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )

    def search_photoperiod_genes(
        self,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Gene]:
        """
        Search for photoperiod response genes (Ppd genes).

        Args:
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of photoperiod genes
        """
        return self.search_genes(
            name="Ppd*",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )

    def search_dwarfing_genes(
        self,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Gene]:
        """
        Search for dwarfing/height genes (Rht genes).

        Args:
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of dwarfing genes
        """
        genes = []
        for prefix in ["Rht*", "Gai*"]:
            results = self.search_genes(
                name=prefix,
                chromosome=chromosome,
                species=species,
                page_size=200,
            )
            genes.extend(results)
        return genes

    def get_phenology_profile(
        self,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> PhenologyProfile:
        """
        Build a phenological/developmental gene profile.

        Args:
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            PhenologyProfile with vernalization, photoperiod, and dwarfing genes
        """
        profile = PhenologyProfile(species=species)

        profile.vernalization_genes = self.search_vernalization_genes(
            chromosome=chromosome, species=species
        )
        profile.photoperiod_genes = self.search_photoperiod_genes(
            chromosome=chromosome, species=species
        )
        profile.dwarfing_genes = self.search_dwarfing_genes(chromosome=chromosome, species=species)

        # Get heading/flowering QTLs
        profile.heading_qtls = self.search_qtls(
            trait="heading",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )
        profile.flowering_qtls = self.search_qtls(
            trait="flowering",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )

        return profile

    def search_quality_genes(
        self,
        quality_type: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[Gene]:
        """
        Search for grain quality genes.

        Args:
            quality_type: Type of quality (e.g., "glutenin", "hardness", "protein")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of quality-related genes
        """
        results = []

        if quality_type:
            quality_lower = quality_type.lower()
            for prefix, desc in WHEAT_QUALITY_GENES.items():
                if quality_lower in desc.lower() or quality_lower in prefix.lower():
                    genes = self.search_genes(
                        name=f"{prefix}*",
                        chromosome=chromosome,
                        species=species,
                        page_size=200,
                    )
                    results.extend(genes)
        else:
            # Search all quality genes
            for prefix in WHEAT_QUALITY_GENES.keys():
                genes = self.search_genes(
                    name=f"{prefix}*",
                    chromosome=chromosome,
                    species=species,
                    page_size=100,
                )
                results.extend(genes)

        return results

    def search_quality_qtls(
        self,
        quality_trait: str,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Search for grain quality QTLs.

        Args:
            quality_trait: Quality trait (e.g., "protein", "hardness", "gluten")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of quality QTLs
        """
        return self.search_qtls(
            trait=quality_trait,
            trait_category="quality",
            chromosome=chromosome,
            species=species,
            page_size=1000,
        )

    def get_quality_profile(
        self,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> QualityProfile:
        """
        Build a grain quality profile.

        Args:
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            QualityProfile with quality genes and QTLs
        """
        profile = QualityProfile(species=species)

        # Get glutenin genes (Glu)
        profile.glutenin_genes = self.search_genes(
            name="Glu*",
            chromosome=chromosome,
            species=species,
            page_size=200,
        )

        # Get gliadin genes (Gli)
        profile.gliadin_genes = self.search_genes(
            name="Gli*",
            chromosome=chromosome,
            species=species,
            page_size=200,
        )

        # Get hardness genes (Pin, Ha)
        hardness_genes = []
        for prefix in ["Pin*", "Ha*"]:
            genes = self.search_genes(
                name=prefix,
                chromosome=chromosome,
                species=species,
                page_size=100,
            )
            hardness_genes.extend(genes)
        profile.hardness_genes = hardness_genes

        # Get protein content QTLs
        profile.protein_qtls = self.search_qtls(
            trait="protein",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )

        # Get general quality QTLs
        profile.quality_qtls = self.search_qtls(
            trait_category="quality",
            chromosome=chromosome,
            species=species,
            page_size=500,
        )

        return profile

    def search_yield_qtls(
        self,
        yield_component: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Search for yield and yield component QTLs.

        Args:
            yield_component: Component (e.g., "grain weight", "tiller", "spike")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of yield QTLs
        """
        if yield_component:
            return self.search_qtls(
                trait=yield_component,
                chromosome=chromosome,
                species=species,
                page_size=1000,
            )
        else:
            # Search for general yield QTLs
            results = []
            for keyword in WHEAT_TRAIT_CATEGORIES["yield"]:
                qtls = self.search_qtls(
                    trait=keyword,
                    chromosome=chromosome,
                    species=species,
                    page_size=200,
                )
                results.extend(qtls)
            return results

    def search_abiotic_stress_qtls(
        self,
        stress_type: str,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTL]:
        """
        Search for abiotic stress tolerance QTLs.

        Args:
            stress_type: Stress type (e.g., "drought", "heat", "salt")
            chromosome: Optional chromosome filter
            species: Optional species filter

        Returns:
            List of stress tolerance QTLs
        """
        return self.search_qtls(
            trait=stress_type,
            trait_category="abiotic stress",
            chromosome=chromosome,
            species=species,
            page_size=1000,
        )

    # =========================================================================
    # Comparative and Analysis Methods
    # =========================================================================

    def find_qtl_overlaps(
        self,
        qtls: List[QTL],
        overlap_threshold_cm: float = 10.0,
    ) -> List[QTLComparison]:
        """
        Find overlapping QTLs based on genetic position.

        Args:
            qtls: List of QTLs to compare
            overlap_threshold_cm: Maximum distance in cM to consider overlap

        Returns:
            List of QTLComparison objects for overlapping pairs
        """
        comparisons = []

        for i, qtl1 in enumerate(qtls):
            for qtl2 in qtls[i + 1 :]:
                # Check if same chromosome
                if qtl1.chromosome and qtl2.chromosome and qtl1.chromosome == qtl2.chromosome:
                    # Calculate distance
                    if qtl1.position_peak is not None and qtl2.position_peak is not None:
                        distance = abs(qtl1.position_peak - qtl2.position_peak)
                        if distance <= overlap_threshold_cm:
                            # Check for shared markers
                            shared = []
                            if qtl1.marker_left == qtl2.marker_left:
                                shared.append(qtl1.marker_left)
                            if qtl1.marker_right == qtl2.marker_right:
                                shared.append(qtl1.marker_right)

                            comp = QTLComparison(
                                qtl1=qtl1,
                                qtl2=qtl2,
                                overlap_type="genetic",
                                distance_cm=distance,
                                shared_markers=shared,
                                same_chromosome=True,
                                same_trait=(
                                    (qtl1.trait == qtl2.trait)
                                    if qtl1.trait and qtl2.trait
                                    else False
                                ),
                            )
                            comparisons.append(comp)

        return comparisons

    def find_colocalizing_features(
        self,
        chromosome: str,
        position_cm: Optional[float] = None,
        interval_cm: float = 5.0,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Find genes, QTLs, and markers that colocalize at a genetic position.

        Args:
            chromosome: Chromosome name
            position_cm: Genetic position in cM
            interval_cm: Interval around position to search
            species: Optional species filter

        Returns:
            Dictionary with colocalizing features
        """
        # Get all features on chromosome
        genes = self.search_genes(chromosome=chromosome, species=species, page_size=1000)
        qtls = self.search_qtls(chromosome=chromosome, species=species, page_size=1000)
        markers = self.search_markers(chromosome=chromosome, species=species, page_size=1000)

        if position_cm is not None:
            # Filter by position
            filtered_qtls = []
            for qtl in qtls:
                if qtl.position_peak is not None:
                    if abs(qtl.position_peak - position_cm) <= interval_cm:
                        filtered_qtls.append(qtl)
                elif qtl.position_start is not None and qtl.position_end is not None:
                    if qtl.position_start <= position_cm <= qtl.position_end:
                        filtered_qtls.append(qtl)
            qtls = filtered_qtls

        return {
            "chromosome": chromosome,
            "position_cm": position_cm,
            "interval_cm": interval_cm,
            "genes": [g.to_dict() for g in genes],
            "qtls": [q.to_dict() for q in qtls],
            "markers": [m.to_dict() for m in markers],
            "gene_count": len(genes),
            "qtl_count": len(qtls),
            "marker_count": len(markers),
        }

    def get_marker_interval_features(
        self,
        marker_left: str,
        marker_right: str,
        chromosome: str,
        species: Optional[str] = None,
    ) -> MarkerInterval:
        """
        Get features within a marker interval.

        Args:
            marker_left: Left flanking marker name
            marker_right: Right flanking marker name
            chromosome: Chromosome name
            species: Optional species filter

        Returns:
            MarkerInterval with features
        """
        interval = MarkerInterval(
            marker_left=marker_left,
            marker_right=marker_right,
            chromosome=chromosome,
        )

        # Get marker details
        try:
            left_marker = self.get_marker(marker_left)
            if left_marker.map_positions:
                for pos in left_marker.map_positions:
                    if pos.get("chromosome") == chromosome:
                        interval.start_cm = pos.get("position")
                        break
        except GrainGenesError:
            pass

        try:
            right_marker = self.get_marker(marker_right)
            if right_marker.map_positions:
                for pos in right_marker.map_positions:
                    if pos.get("chromosome") == chromosome:
                        interval.end_cm = pos.get("position")
                        break
        except GrainGenesError:
            pass

        # Get QTLs in this interval
        qtls = self.search_qtls(
            marker=marker_left,
            chromosome=chromosome,
            species=species,
            page_size=500,
        )
        interval.qtls_in_interval = qtls

        # Get genes on chromosome
        genes = self.search_genes(
            chromosome=chromosome,
            species=species,
            page_size=500,
        )
        interval.genes_in_interval = genes

        return interval

    def find_homoeologous_groups(
        self,
        gene_symbol: str,
        species: str = "wheat",
    ) -> List[HomoeologGroup]:
        """
        Find homoeologous gene groups in wheat subgenomes.

        In hexaploid wheat, genes are often present on chromosomes from
        all three subgenomes (A, B, D).

        Args:
            gene_symbol: Base gene symbol (e.g., "Vrn1")
            species: Species (default: wheat)

        Returns:
            List of HomoeologGroup objects
        """
        groups = []

        # Parse gene symbol to find base name
        base_name = re.sub(r"[-_]?[ABD]\d*$", "", gene_symbol)

        # Search for genes with this base name
        all_genes = self.search_genes(
            name=f"{base_name}*",
            species=species,
            page_size=500,
        )

        # Group by chromosome group (1-7)
        by_chrom_group: Dict[int, Dict[str, List[Gene]]] = defaultdict(
            lambda: {"A": [], "B": [], "D": []}
        )

        for gene in all_genes:
            if gene.chromosome:
                # Parse chromosome (e.g., "5A" -> group 5, subgenome A)
                match = re.match(r"(\d+)([ABD])", gene.chromosome)
                if match:
                    chrom_group = int(match.group(1))
                    subgenome = match.group(2)
                    by_chrom_group[chrom_group][subgenome].append(gene)

        # Build HomoeologGroup objects
        for chrom_group, subgenomes in sorted(by_chrom_group.items()):
            if any(subgenomes.values()):
                group = HomoeologGroup(
                    group_id=f"{base_name}_chr{chrom_group}",
                    chromosome_group=chrom_group,
                    genes_a=subgenomes["A"],
                    genes_b=subgenomes["B"],
                    genes_d=subgenomes["D"],
                )
                groups.append(group)

        return groups

    def compare_germplasm_traits(
        self,
        germplasm1: str,
        germplasm2: str,
    ) -> Dict[str, Any]:
        """
        Compare traits between two germplasm accessions.

        Args:
            germplasm1: First germplasm name
            germplasm2: Second germplasm name

        Returns:
            Comparison dictionary
        """
        germ1 = self.get_germplasm(germplasm1)
        germ2 = self.get_germplasm(germplasm2)

        # Extract trait names
        traits1 = {t.get("name") or t.get("trait") for t in germ1.traits if isinstance(t, dict)}
        traits2 = {t.get("name") or t.get("trait") for t in germ2.traits if isinstance(t, dict)}

        return {
            "germplasm1": germ1.to_dict(),
            "germplasm2": germ2.to_dict(),
            "shared_traits": list(traits1 & traits2),
            "traits_only_in_1": list(traits1 - traits2),
            "traits_only_in_2": list(traits2 - traits1),
            "shared_genes": list(set(germ1.associated_genes) & set(germ2.associated_genes)),
        }

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def get_gene_cross_references(
        self,
        gene_id: str,
    ) -> List[CrossReference]:
        """
        Get cross-references for a gene to external databases.

        Args:
            gene_id: Gene ID or name

        Returns:
            List of CrossReference objects
        """
        gene = self.get_gene(gene_id)
        references = []

        for xref in gene.cross_references:
            if isinstance(xref, dict):
                references.append(
                    CrossReference(
                        database=xref.get("database", xref.get("db", "unknown")),
                        identifier=xref.get("identifier", xref.get("id", "")),
                        url=xref.get("url"),
                        description=xref.get("description"),
                    )
                )

        # Add known cross-references based on naming patterns
        if gene.name:
            # ENSEMBL wheat genes
            if gene.name.startswith("Traes"):
                references.append(
                    CrossReference(
                        database="Ensembl Plants",
                        identifier=gene.name,
                        url=f"https://plants.ensembl.org/Triticum_aestivum/Gene/Summary?g={gene.name}",
                    )
                )
            # UniProt references
            if gene.symbol:
                references.append(
                    CrossReference(
                        database="UniProt",
                        identifier=gene.symbol,
                        url=f"https://www.uniprot.org/uniprotkb?query={gene.symbol}+wheat",
                    )
                )

        return references

    def build_marker_links(
        self,
        marker_id: str,
    ) -> Dict[str, Any]:
        """
        Build links to external databases for a marker.

        Args:
            marker_id: Marker ID or name

        Returns:
            Dictionary with database links
        """
        marker = self.get_marker(marker_id)
        links = {
            "graingenes": f"https://graingenes.org/GG3/display/{marker.marker_id}",
        }

        # T3 wheat database
        if marker.name:
            links["t3_wheat"] = f"https://triticeaetoolbox.org/wheat/search.php?query={marker.name}"

        # CerealsDB for SNP markers
        if marker.marker_type and "SNP" in marker.marker_type.upper():
            links["cerealsdb"] = (
                f"https://www.cerealsdb.uk.net/cerealgenomics/CerealsDB/search.php?s={marker.name}"
            )

        return {
            "marker": marker.to_dict(),
            "external_links": links,
        }

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed GrainGenes client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_graingenes_client(**kwargs) -> GrainGenesClient:
    """Get a pre-configured GrainGenes client (primary server)."""
    return GrainGenesClient(GrainGenesServer.PRIMARY, **kwargs)


def get_graingenes_usda_client(**kwargs) -> GrainGenesClient:
    """Get a pre-configured GrainGenes client (USDA server)."""
    return GrainGenesClient(GrainGenesServer.USDA, **kwargs)


def normalize_species_name(name: str) -> str:
    """
    Normalize a species name to GrainGenes format.

    Args:
        name: Species name (common or scientific)

    Returns:
        Scientific species name
    """
    name_lower = name.lower().strip()
    if name_lower in GRAINGENES_SPECIES:
        return GRAINGENES_SPECIES[name_lower]
    return name


def normalize_chromosome(chromosome: str) -> str:
    """
    Normalize a chromosome name to standard format.

    Args:
        chromosome: Chromosome name

    Returns:
        Normalized chromosome name (e.g., "1A", "2B")
    """
    # Remove common prefixes
    chrom = chromosome.upper().strip()
    for prefix in ["CHR", "CHROMOSOME", "CH"]:
        if chrom.startswith(prefix):
            chrom = chrom[len(prefix) :].strip()

    # Handle wheat-style chromosomes
    if re.match(r"^\d+[ABD][SL]?$", chrom):
        return chrom

    return chrom


def search_wheat_genes(query: str, **kwargs) -> List[Gene]:
    """
    Search for wheat genes.

    Args:
        query: Gene name or pattern
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of wheat genes
    """
    with GrainGenesClient(**kwargs) as client:
        return client.search_genes(name=query, species="wheat", page_size=100)


def search_rust_resistance_genes(
    rust_type: str = "all",
    chromosome: Optional[str] = None,
    **kwargs,
) -> List[Gene]:
    """
    Search for rust resistance genes in wheat.

    Args:
        rust_type: "leaf", "stem", "stripe", "all"
        chromosome: Optional chromosome filter
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of rust resistance genes
    """
    prefixes = {
        "leaf": ["Lr"],
        "stem": ["Sr"],
        "stripe": ["Yr"],
        "all": ["Lr", "Sr", "Yr"],
    }

    gene_prefixes = prefixes.get(rust_type.lower(), ["Lr", "Sr", "Yr"])

    with GrainGenesClient(**kwargs) as client:
        results = []
        for prefix in gene_prefixes:
            genes = client.search_genes(
                name=f"{prefix}*",
                chromosome=chromosome,
                species="wheat",
                page_size=500,
            )
            results.extend(genes)
        return results


def get_disease_resistance_summary(
    disease: str,
    species: str = "wheat",
    **kwargs,
) -> Dict[str, Any]:
    """
    Get a summary of disease resistance genes and QTLs.

    Args:
        disease: Disease name (e.g., "rust", "fusarium", "powdery mildew")
        species: Species (default: wheat)
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        Dictionary with resistance summary
    """
    with GrainGenesClient(**kwargs) as client:
        profile = client.get_disease_resistance_profile(
            diseases=[disease],
            species=species,
        )
        return profile.to_dict()


def search_yield_qtls(
    species: str = "wheat",
    chromosome: Optional[str] = None,
    **kwargs,
) -> List[QTL]:
    """
    Search for yield QTLs.

    Args:
        species: Species (default: wheat)
        chromosome: Optional chromosome filter
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of yield QTLs
    """
    with GrainGenesClient(**kwargs) as client:
        return client.search_yield_qtls(
            chromosome=chromosome,
            species=species,
        )


def get_vernalization_genes(
    species: str = "wheat",
    **kwargs,
) -> List[Gene]:
    """
    Get vernalization response genes.

    Args:
        species: Species (default: wheat)
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of vernalization genes
    """
    with GrainGenesClient(**kwargs) as client:
        return client.search_vernalization_genes(species=species)


def get_photoperiod_genes(
    species: str = "wheat",
    **kwargs,
) -> List[Gene]:
    """
    Get photoperiod response genes.

    Args:
        species: Species (default: wheat)
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of photoperiod genes
    """
    with GrainGenesClient(**kwargs) as client:
        return client.search_photoperiod_genes(species=species)


def get_wheat_chromosome_summary(
    chromosome: str,
    **kwargs,
) -> ChromosomeSummary:
    """
    Get summary statistics for a wheat chromosome.

    Args:
        chromosome: Chromosome name (e.g., "1A", "2B")
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        ChromosomeSummary object
    """
    with GrainGenesClient(**kwargs) as client:
        return client.get_chromosome_summary(
            chromosome=chromosome,
            species="wheat",
            include_details=True,
        )


def export_genes_to_gff3(
    gene_names: List[str],
    output_file: Optional[str] = None,
    **kwargs,
) -> str:
    """
    Export genes to GFF3 format.

    Args:
        gene_names: List of gene names to export
        output_file: Optional file path to write output
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        GFF3 formatted string
    """
    with GrainGenesClient(**kwargs) as client:
        batch_result = client.batch_get_genes(gene_names)
        gff3_content = client.export_genes_gff3(batch_result.successful)

        if output_file:
            with open(output_file, "w") as f:
                f.write(gff3_content)

        return gff3_content


def export_markers_to_tsv(
    marker_names: List[str],
    output_file: Optional[str] = None,
    include_primers: bool = True,
    **kwargs,
) -> str:
    """
    Export markers to TSV format.

    Args:
        marker_names: List of marker names to export
        output_file: Optional file path to write output
        include_primers: Whether to include primer sequences
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        TSV formatted string
    """
    with GrainGenesClient(**kwargs) as client:
        batch_result = client.batch_get_markers(marker_names)
        tsv_content = client.export_markers_tsv(
            batch_result.successful,
            include_primers=include_primers,
        )

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv_content)

        return tsv_content


def find_markers_for_trait(
    trait: str,
    species: str = "wheat",
    **kwargs,
) -> List[Marker]:
    """
    Find markers associated with QTLs for a trait.

    Args:
        trait: Trait name (e.g., "yield", "rust resistance")
        species: Species (default: wheat)
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of associated markers
    """
    with GrainGenesClient(**kwargs) as client:
        qtls = client.search_qtls(trait=trait, species=species, page_size=500)

        marker_names = set()
        for qtl in qtls:
            if qtl.marker_left:
                marker_names.add(qtl.marker_left)
            if qtl.marker_right:
                marker_names.add(qtl.marker_right)
            if qtl.marker_peak:
                marker_names.add(qtl.marker_peak)

        markers = []
        for marker_name in marker_names:
            try:
                marker = client.get_marker(marker_name)
                markers.append(marker)
            except GrainGenesError:
                continue

        return markers


def get_quality_genes_summary(
    species: str = "wheat",
    **kwargs,
) -> Dict[str, Any]:
    """
    Get a summary of grain quality genes.

    Args:
        species: Species (default: wheat)
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        Dictionary with quality genes summary
    """
    with GrainGenesClient(**kwargs) as client:
        profile = client.get_quality_profile(species=species)
        return profile.to_dict()


def search_barley_genes(
    query: str,
    chromosome: Optional[str] = None,
    **kwargs,
) -> List[Gene]:
    """
    Search for barley genes.

    Args:
        query: Gene name or pattern
        chromosome: Optional chromosome filter (e.g., "1H", "2H")
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of barley genes
    """
    with GrainGenesClient(**kwargs) as client:
        return client.search_genes(
            name=query,
            species="barley",
            chromosome=chromosome,
            page_size=100,
        )


def compare_wheat_chromosomes(
    chromosomes: List[str],
    **kwargs,
) -> Dict[str, ChromosomeSummary]:
    """
    Compare statistics across wheat chromosomes.

    Args:
        chromosomes: List of chromosome names to compare
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        Dictionary mapping chromosome to summary
    """
    with GrainGenesClient(**kwargs) as client:
        summaries = {}
        for chrom in chromosomes:
            summaries[chrom] = client.get_chromosome_summary(
                chromosome=chrom,
                species="wheat",
            )
        return summaries


def get_homoeologous_genes(
    gene_symbol: str,
    **kwargs,
) -> List[HomoeologGroup]:
    """
    Find homoeologous gene groups in wheat subgenomes.

    Args:
        gene_symbol: Base gene symbol (e.g., "Vrn1")
        **kwargs: Additional arguments for GrainGenesClient

    Returns:
        List of HomoeologGroup objects
    """
    with GrainGenesClient(**kwargs) as client:
        return client.find_homoeologous_groups(gene_symbol, species="wheat")


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("GrainGenes Client - Quick Test")
    print("=" * 70)

    with get_graingenes_client() as client:
        # Test connectivity
        print("\n1. Testing connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available")

        # Test gene search
        print("\n2. Searching for genes...")
        try:
            genes = client.search_genes(name="Vrn*", page_size=5)
            print(f"   Found {len(genes)} genes:")
            for gene in genes[:5]:
                print(f"   - {gene.display_name}: {gene.chromosome or 'unknown location'}")
        except GrainGenesError as e:
            print(f"   Error: {e}")

        # Test QTL search
        print("\n3. Searching for QTLs...")
        try:
            qtls = client.search_qtls(trait="yield", page_size=5)
            print(f"   Found {len(qtls)} QTLs:")
            for qtl in qtls[:5]:
                print(f"   - {qtl.name}: {qtl.trait} ({qtl.chromosome or 'unknown'})")
        except GrainGenesError as e:
            print(f"   Error: {e}")

        # Test marker search
        print("\n4. Searching for markers...")
        try:
            markers = client.search_markers(name="Xgwm*", page_size=5)
            print(f"   Found {len(markers)} markers:")
            for marker in markers[:5]:
                print(f"   - {marker.display_name}: {marker.marker_type or 'unknown type'}")
        except GrainGenesError as e:
            print(f"   Error: {e}")

        # Test species list
        print("\n5. Getting species list...")
        species = client.get_species_list()
        print(f"   {len(species)} species supported:")
        for common, scientific in list(species.items())[:5]:
            print(f"   - {common}: {scientific}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
