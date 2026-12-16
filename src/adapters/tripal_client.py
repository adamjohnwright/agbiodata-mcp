"""
Tripal Database REST API Client.

This module provides a production-ready client for querying Tripal-based
agricultural databases. Tripal is a toolkit for construction of online
biological databases built on Drupal with a Chado database backend.

Supported databases:
- CottonGen: https://cottongen.org (Cotton genomics and genetics)
- GDR - Genome Database for Rosaceae: https://rosaceae.org (Tree fruits and nuts)
- CitrusGDB: https://citrusgreening.org (Citrus genomics)
- TreeGenes: https://treegenesdb.org (Forest tree genomics)
- CucurbitGDB: https://cucurbitgenomics.org (Cucurbit genomics)
- VacciniumGDB: https://vacciniumgenomics.org (Blueberry and cranberry)

Tripal databases typically expose:
- Web services API for feature (gene/mRNA) queries
- Chado database schema access
- BLAST services
- JBrowse genome browsers

Features:
- Common Tripal web services endpoint support
- Configurable for different Tripal instances
- Feature (gene, mRNA) search and retrieval
- Organism search
- Annotation retrieval (GO, KEGG, InterPro)
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff
- Support for multiple database instances via configuration

API Documentation:
- Tripal Web Services: https://tripal.info/documentation/tripal-web-services
- Chado Schema: https://gmod.org/wiki/Chado

Example usage:
    # Create client for CottonGen
    client = TripalClient(TripalServer.COTTONGEN)

    # Search for a gene
    features = client.search_features(name="Gohir.A01G000100")

    # Get feature details
    feature = client.get_feature("Gohir.A01G000100")

    # Search organisms
    organisms = client.search_organisms(genus="Gossypium")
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


class TripalServer(Enum):
    """Supported Tripal server instances."""

    COTTONGEN = "cottongen"
    GDR = "gdr"  # Genome Database for Rosaceae
    CITRUSGDB = "citrusgdb"
    TREEGENES = "treegenes"
    CUCURBITGDB = "cucurbitgdb"
    VACCINIUMGDB = "vacciniumgdb"
    CUSTOM = "custom"


@dataclass
class TripalConfig:
    """Configuration for Tripal client."""

    server: TripalServer
    base_url: str
    name: str
    web_services_path: str = "/web-services"
    rate_limit: float = 5.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    api_version: str = "v1"
    # Some Tripal sites use different API structures
    use_content_api: bool = True  # Use /web-services/content endpoints
    use_entity_api: bool = False  # Use /tripal/api/v1 endpoints


# Pre-configured server instances
SERVER_CONFIGS = {
    TripalServer.COTTONGEN: TripalConfig(
        server=TripalServer.COTTONGEN,
        base_url="https://cottongen.org",
        name="CottonGen",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
    TripalServer.GDR: TripalConfig(
        server=TripalServer.GDR,
        base_url="https://www.rosaceae.org",
        name="Genome Database for Rosaceae",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
    TripalServer.CITRUSGDB: TripalConfig(
        server=TripalServer.CITRUSGDB,
        base_url="https://citrusgreening.org",
        name="Citrus Greening Solutions",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
    TripalServer.TREEGENES: TripalConfig(
        server=TripalServer.TREEGENES,
        base_url="https://treegenesdb.org",
        name="TreeGenes",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
    TripalServer.CUCURBITGDB: TripalConfig(
        server=TripalServer.CUCURBITGDB,
        base_url="https://cucurbitgenomics.org",
        name="Cucurbit Genomics Database",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
    TripalServer.VACCINIUMGDB: TripalConfig(
        server=TripalServer.VACCINIUMGDB,
        base_url="https://www.vacciniumgenomics.org",
        name="Vaccinium Genome Database",
        web_services_path="/web-services",
        rate_limit=5.0,
    ),
}


# =============================================================================
# Domain-Specific Dictionaries
# =============================================================================

# Feature types based on Sequence Ontology
FEATURE_TYPES = {
    "gene": {"so_term": "SO:0000704", "description": "Gene region"},
    "mRNA": {"so_term": "SO:0000234", "description": "Messenger RNA"},
    "CDS": {"so_term": "SO:0000316", "description": "Coding sequence"},
    "exon": {"so_term": "SO:0000147", "description": "Exon"},
    "intron": {"so_term": "SO:0000188", "description": "Intron"},
    "polypeptide": {"so_term": "SO:0000104", "description": "Polypeptide/protein"},
    "UTR": {"so_term": "SO:0000203", "description": "Untranslated region"},
    "five_prime_UTR": {"so_term": "SO:0000204", "description": "5' UTR"},
    "three_prime_UTR": {"so_term": "SO:0000205", "description": "3' UTR"},
    "ncRNA": {"so_term": "SO:0000655", "description": "Non-coding RNA"},
    "tRNA": {"so_term": "SO:0000253", "description": "Transfer RNA"},
    "rRNA": {"so_term": "SO:0000252", "description": "Ribosomal RNA"},
    "miRNA": {"so_term": "SO:0000276", "description": "MicroRNA"},
    "lncRNA": {"so_term": "SO:0001877", "description": "Long non-coding RNA"},
    "pseudogene": {"so_term": "SO:0000336", "description": "Pseudogene"},
    "transposable_element": {"so_term": "SO:0000101", "description": "Transposable element"},
}

# Marker types
MARKER_TYPES = {
    "SNP": "Single Nucleotide Polymorphism",
    "SSR": "Simple Sequence Repeat",
    "INDEL": "Insertion/Deletion",
    "STS": "Sequence Tagged Site",
    "CAPS": "Cleaved Amplified Polymorphic Sequence",
    "SCAR": "Sequence Characterized Amplified Region",
    "AFLP": "Amplified Fragment Length Polymorphism",
    "RAPD": "Random Amplified Polymorphic DNA",
    "RFLP": "Restriction Fragment Length Polymorphism",
    "DArT": "Diversity Arrays Technology",
}

# GO evidence codes
GO_EVIDENCE_CODES = {
    "EXP": "Inferred from Experiment",
    "IDA": "Inferred from Direct Assay",
    "IPI": "Inferred from Physical Interaction",
    "IMP": "Inferred from Mutant Phenotype",
    "IGI": "Inferred from Genetic Interaction",
    "IEP": "Inferred from Expression Pattern",
    "ISS": "Inferred from Sequence or Structural Similarity",
    "ISO": "Inferred from Sequence Orthology",
    "ISA": "Inferred from Sequence Alignment",
    "ISM": "Inferred from Sequence Model",
    "IGC": "Inferred from Genomic Context",
    "IBA": "Inferred from Biological aspect of Ancestor",
    "IBD": "Inferred from Biological aspect of Descendant",
    "IKR": "Inferred from Key Residues",
    "IRD": "Inferred from Rapid Divergence",
    "RCA": "Inferred from Reviewed Computational Analysis",
    "TAS": "Traceable Author Statement",
    "NAS": "Non-traceable Author Statement",
    "IC": "Inferred by Curator",
    "ND": "No biological Data available",
    "IEA": "Inferred from Electronic Annotation",
}

# GO namespaces
GO_NAMESPACES = {
    "BP": "biological_process",
    "MF": "molecular_function",
    "CC": "cellular_component",
}

# Database-specific crops and their organisms
DATABASE_CROPS = {
    TripalServer.COTTONGEN: {
        "primary_crops": ["Gossypium hirsutum", "Gossypium barbadense", "Gossypium raimondii"],
        "common_names": {
            "Gossypium hirsutum": "Upland cotton",
            "Gossypium barbadense": "Pima cotton",
        },
    },
    TripalServer.GDR: {
        "primary_crops": [
            "Malus domestica",
            "Prunus persica",
            "Prunus avium",
            "Fragaria x ananassa",
        ],
        "common_names": {
            "Malus domestica": "Apple",
            "Prunus persica": "Peach",
            "Prunus avium": "Sweet cherry",
        },
    },
    TripalServer.CITRUSGDB: {
        "primary_crops": ["Citrus sinensis", "Citrus clementina", "Citrus limon"],
        "common_names": {"Citrus sinensis": "Sweet orange", "Citrus clementina": "Clementine"},
    },
    TripalServer.TREEGENES: {
        "primary_crops": ["Pinus taeda", "Populus trichocarpa", "Eucalyptus grandis"],
        "common_names": {"Pinus taeda": "Loblolly pine", "Populus trichocarpa": "Black cottonwood"},
    },
    TripalServer.CUCURBITGDB: {
        "primary_crops": ["Cucumis sativus", "Cucumis melo", "Citrullus lanatus"],
        "common_names": {
            "Cucumis sativus": "Cucumber",
            "Cucumis melo": "Melon",
            "Citrullus lanatus": "Watermelon",
        },
    },
    TripalServer.VACCINIUMGDB: {
        "primary_crops": ["Vaccinium corymbosum", "Vaccinium macrocarpon"],
        "common_names": {"Vaccinium corymbosum": "Blueberry", "Vaccinium macrocarpon": "Cranberry"},
    },
}

# Common trait categories for crop databases
TRAIT_CATEGORIES = {
    "yield": ["yield", "biomass", "productivity", "harvest_index"],
    "quality": ["fiber_quality", "fruit_quality", "seed_quality", "oil_content", "protein_content"],
    "disease_resistance": ["disease_resistance", "pest_resistance", "pathogen_resistance"],
    "stress_tolerance": ["drought_tolerance", "heat_tolerance", "cold_tolerance", "salt_tolerance"],
    "morphology": ["plant_height", "leaf_shape", "root_architecture", "branching"],
    "phenology": ["flowering_time", "maturity", "dormancy", "vernalization"],
    "physiology": ["photosynthesis", "water_use_efficiency", "nutrient_uptake"],
}

# Chado CV terms
CHADO_CV_TERMS = {
    "sequence": "Sequence Ontology terms",
    "feature_property": "Feature properties",
    "feature_relationship": "Feature relationships",
    "organism_property": "Organism properties",
    "stock_property": "Stock/germplasm properties",
    "stock_relationship": "Stock relationships",
}


# =============================================================================
# Data Classes for Tripal Responses
# =============================================================================


@dataclass
class Feature:
    """
    Biological feature from Tripal (gene, mRNA, polypeptide, etc.).

    Based on Chado feature table structure.
    """

    feature_id: str
    uniquename: str
    name: Optional[str] = None
    feature_type: Optional[str] = None  # gene, mRNA, polypeptide, etc.
    organism: Optional[str] = None
    organism_id: Optional[str] = None
    residues: Optional[str] = None  # sequence
    seqlen: Optional[int] = None
    md5checksum: Optional[str] = None
    is_analysis: Optional[bool] = None
    is_obsolete: Optional[bool] = None
    timeaccessioned: Optional[str] = None
    timelastmodified: Optional[str] = None
    # Location information
    srcfeature: Optional[str] = None  # chromosome/scaffold
    fmin: Optional[int] = None  # start position (0-based, interbase)
    fmax: Optional[int] = None  # end position
    strand: Optional[int] = None  # 1 for forward, -1 for reverse
    phase: Optional[int] = None
    # Additional data
    dbxrefs: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)
    synonyms: List[str] = field(default_factory=list)
    annotations: List[Dict[str, Any]] = field(default_factory=list)
    relationships: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_id": self.feature_id,
            "uniquename": self.uniquename,
            "name": self.name,
            "feature_type": self.feature_type,
            "organism": self.organism,
            "organism_id": self.organism_id,
            "seqlen": self.seqlen,
            "srcfeature": self.srcfeature,
            "fmin": self.fmin,
            "fmax": self.fmax,
            "strand": self.strand,
            "dbxrefs": self.dbxrefs,
            "properties": self.properties,
            "synonyms": self.synonyms,
            "annotations": self.annotations,
            "relationships": self.relationships,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string (1-based coordinates)."""
        if self.srcfeature and self.fmin is not None and self.fmax is not None:
            # Convert from 0-based interbase to 1-based
            start = self.fmin + 1
            end = self.fmax
            strand_str = "+" if self.strand == 1 else "-" if self.strand == -1 else ""
            return f"{self.srcfeature}:{start}-{end}{strand_str}"
        return None

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.name or self.uniquename or self.feature_id


@dataclass
class Organism:
    """Organism information from Tripal/Chado."""

    organism_id: str
    genus: str
    species: str
    abbreviation: Optional[str] = None
    common_name: Optional[str] = None
    infraspecific_name: Optional[str] = None
    type: Optional[str] = None  # cultivar, ecotype, strain, etc.
    comment: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "genus": self.genus,
            "species": self.species,
            "abbreviation": self.abbreviation,
            "common_name": self.common_name,
            "infraspecific_name": self.infraspecific_name,
            "type": self.type,
            "comment": self.comment,
            "properties": self.properties,
        }

    @property
    def scientific_name(self) -> str:
        """Return full scientific name."""
        name = f"{self.genus} {self.species}"
        if self.infraspecific_name:
            name += f" {self.infraspecific_name}"
        return name

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        if self.common_name:
            return f"{self.common_name} ({self.scientific_name})"
        return self.scientific_name


@dataclass
class GOAnnotation:
    """Gene Ontology annotation for a feature."""

    go_id: str
    go_term: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None
    dbxref: Optional[str] = None
    is_not: bool = False  # NOT qualifier
    assigned_by: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "go_term": self.go_term,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
            "dbxref": self.dbxref,
            "is_not": self.is_not,
            "assigned_by": self.assigned_by,
        }


@dataclass
class IPRAnnotation:
    """InterPro annotation for a feature."""

    ipr_id: str
    ipr_name: str
    ipr_type: Optional[str] = None  # Domain, Family, Repeat, etc.
    description: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    score: Optional[float] = None
    dbxref: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "ipr_id": self.ipr_id,
            "ipr_name": self.ipr_name,
            "ipr_type": self.ipr_type,
            "description": self.description,
            "start": self.start,
            "end": self.end,
            "score": self.score,
            "dbxref": self.dbxref,
        }


@dataclass
class KEGGAnnotation:
    """KEGG pathway annotation for a feature."""

    pathway_id: str
    pathway_name: str
    kegg_ortholog: Optional[str] = None
    ec_number: Optional[str] = None
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "pathway_name": self.pathway_name,
            "kegg_ortholog": self.kegg_ortholog,
            "ec_number": self.ec_number,
            "description": self.description,
        }


@dataclass
class Analysis:
    """Analysis record from Tripal/Chado."""

    analysis_id: str
    name: str
    program: Optional[str] = None
    programversion: Optional[str] = None
    algorithm: Optional[str] = None
    sourcename: Optional[str] = None
    sourceversion: Optional[str] = None
    sourceuri: Optional[str] = None
    description: Optional[str] = None
    timeexecuted: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "analysis_id": self.analysis_id,
            "name": self.name,
            "program": self.program,
            "programversion": self.programversion,
            "algorithm": self.algorithm,
            "sourcename": self.sourcename,
            "sourceversion": self.sourceversion,
            "sourceuri": self.sourceuri,
            "description": self.description,
            "timeexecuted": self.timeexecuted,
            "properties": self.properties,
        }


@dataclass
class ContentType:
    """Tripal content type information."""

    type_id: str
    label: str
    description: Optional[str] = None
    url_path: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "type_id": self.type_id,
            "label": self.label,
            "description": self.description,
            "url_path": self.url_path,
        }


@dataclass
class Publication:
    """Publication from Tripal/Chado."""

    pub_id: str
    title: str
    pyear: Optional[int] = None
    authors: Optional[str] = None
    journal: Optional[str] = None
    volume: Optional[str] = None
    issue: Optional[str] = None
    pages: Optional[str] = None
    uniquename: Optional[str] = None  # PMID, DOI, etc.
    pub_type: Optional[str] = None
    abstract: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pub_id": self.pub_id,
            "title": self.title,
            "pyear": self.pyear,
            "authors": self.authors,
            "journal": self.journal,
            "volume": self.volume,
            "issue": self.issue,
            "pages": self.pages,
            "uniquename": self.uniquename,
            "pub_type": self.pub_type,
            "abstract": self.abstract,
        }


@dataclass
class Stock:
    """Stock/germplasm from Tripal/Chado."""

    stock_id: str
    uniquename: str
    name: Optional[str] = None
    organism: Optional[str] = None
    organism_id: Optional[str] = None
    stock_type: Optional[str] = None
    description: Optional[str] = None
    dbxref: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "stock_id": self.stock_id,
            "uniquename": self.uniquename,
            "name": self.name,
            "organism": self.organism,
            "stock_type": self.stock_type,
            "description": self.description,
            "dbxref": self.dbxref,
            "properties": self.properties,
        }


@dataclass
class Marker:
    """Genetic marker from Tripal/Chado."""

    marker_id: str
    name: str
    uniquename: Optional[str] = None
    marker_type: Optional[str] = None  # SNP, SSR, etc.
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    position: Optional[int] = None
    sequence: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_id": self.marker_id,
            "name": self.name,
            "uniquename": self.uniquename,
            "marker_type": self.marker_type,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "position": self.position,
            "properties": self.properties,
        }


@dataclass
class QTL:
    """QTL from Tripal/Chado."""

    qtl_id: str
    name: str
    trait: Optional[str] = None
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    peak: Optional[int] = None
    lod_score: Optional[float] = None
    flanking_markers: List[str] = field(default_factory=list)
    publication: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "trait": self.trait,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "peak": self.peak,
            "lod_score": self.lod_score,
            "flanking_markers": self.flanking_markers,
            "publication": self.publication,
        }


@dataclass
class Phenotype:
    """Phenotype observation from Tripal/Chado."""

    phenotype_id: str
    uniquename: str
    attr: Optional[str] = None  # attribute observed
    value: Optional[str] = None
    observable: Optional[str] = None
    assay: Optional[str] = None
    cvalue: Optional[str] = None  # controlled vocabulary value
    unit: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "phenotype_id": self.phenotype_id,
            "uniquename": self.uniquename,
            "attr": self.attr,
            "value": self.value,
            "observable": self.observable,
            "assay": self.assay,
            "unit": self.unit,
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
        self.successful.append(item)
        self.total_successful += 1

    def add_failure(self, identifier: str, error: str, item: Optional[Any] = None):
        self.failed.append({"identifier": identifier, "error": error, "item": item})
        self.errors[identifier] = error
        self.total_failed += 1

    @property
    def success_rate(self) -> float:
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
            "processing_time": f"{self.processing_time:.2f}s",
        }


@dataclass
class FeatureProfile:
    """Comprehensive feature profile with annotations."""

    feature_id: str
    name: Optional[str] = None
    feature_type: Optional[str] = None
    organism: Optional[str] = None
    go_annotations: List[Dict[str, str]] = field(default_factory=list)
    kegg_annotations: List[str] = field(default_factory=list)
    interpro_annotations: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_id": self.feature_id,
            "name": self.name,
            "feature_type": self.feature_type,
            "organism": self.organism,
            "go_annotations": self.go_annotations,
            "kegg_annotations": self.kegg_annotations,
            "interpro_annotations": self.interpro_annotations,
        }


@dataclass
class OrganismSummary:
    """Summary statistics for an organism."""

    organism_id: str
    genus: str
    species: str
    gene_count: int = 0
    annotation_count: int = 0
    chromosome_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "genus": self.genus,
            "species": self.species,
            "gene_count": self.gene_count,
            "annotation_count": self.annotation_count,
        }


# =============================================================================
# Exception Classes
# =============================================================================


class TripalError(Exception):
    """Base exception for Tripal client errors."""

    pass


class TripalConnectionError(TripalError):
    """Connection error to Tripal server."""

    pass


class TripalAuthenticationError(TripalError):
    """Authentication error with Tripal server."""

    pass


class TripalNotFoundError(TripalError):
    """Resource not found error."""

    pass


class TripalValidationError(TripalError):
    """Request validation error."""

    pass


class TripalRateLimitError(TripalError):
    """Rate limit exceeded error."""

    pass


class TripalServerError(TripalError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# Tripal Client
# =============================================================================


# Tripal 3 web services live under content/v0.1/<Type>, with capitalised type
# names. The client's call sites use short lower-case names; translate them.
_CONTENT_TYPES = {
    "gene": "Gene",
    "mrna": "mRNA",
    "organism": "Organism",
    "analysis": "Analysis",
    "publication": "Publication",
    "stock": "Germplasm",
    "germplasm": "Germplasm",
    "marker": "Genetic_Marker",
    "genetic_marker": "Genetic_Marker",
    "qtl": "QTL",
}


def _content_endpoint(endpoint: str) -> str:
    """Map ``content``/``content/gene/123`` to ``content/v0.1``/``content/v0.1/Gene/123``."""
    parts = endpoint.strip("/").split("/")
    if not parts or parts[0] != "content" or (len(parts) > 1 and parts[1].startswith("v0.")):
        return endpoint
    if len(parts) == 1:
        return "content/v0.1"
    type_name = _CONTENT_TYPES.get(parts[1].lower(), parts[1])
    return "/".join(["content", "v0.1", type_name, *parts[2:]])


class TripalClient:
    """
    Tripal Database REST API client.

    Provides access to genomic features, organisms, and annotations
    through Tripal web services.

    Features:
    - Feature (gene, mRNA) search and retrieval
    - Organism search
    - Annotation retrieval (GO, InterPro, KEGG)
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client for CottonGen
        client = TripalClient(TripalServer.COTTONGEN)

        # Search for features
        features = client.search_features(name="Gohir.A01G000100")

        # Get feature details with annotations
        feature = client.get_feature("feature_id")
        annotations = client.get_feature_annotations("feature_id")
    """

    def __init__(
        self,
        server: Union[TripalServer, str] = TripalServer.COTTONGEN,
        config: Optional[TripalConfig] = None,
        base_url: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize Tripal client.

        Args:
            server: The Tripal server to connect to (enum or string name)
            config: Optional custom configuration (overrides server defaults)
            base_url: Optional base URL (for custom servers)
            enable_cache: Whether to enable response caching
        """
        # Handle string server names
        if isinstance(server, str):
            try:
                server = TripalServer(server.lower())
            except ValueError:
                server = TripalServer.CUSTOM

        self.server = server

        # Use provided config or get from defaults
        if config:
            self.config = config
        elif server == TripalServer.CUSTOM:
            if not base_url:
                raise ValueError("base_url is required for custom Tripal servers")
            self.config = TripalConfig(
                server=server,
                base_url=base_url,
                name="Custom Tripal Server",
            )
        else:
            self.config = SERVER_CONFIGS[server]

        # Override base_url if provided
        if base_url:
            self.config = TripalConfig(
                server=self.config.server,
                base_url=base_url,
                name=self.config.name,
                web_services_path=self.config.web_services_path,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
                api_version=self.config.api_version,
                use_content_api=self.config.use_content_api,
                use_entity_api=self.config.use_entity_api,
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
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-TripalClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized Tripal client for {self.config.name} at {self.config.base_url}")

    def _build_url(self, endpoint: str) -> str:
        """
        Build full URL for an endpoint.

        Args:
            endpoint: API endpoint (relative to web services path)

        Returns:
            Full URL
        """
        base = self.config.base_url.rstrip("/")
        ws_path = self.config.web_services_path.strip("/")
        endpoint = endpoint.lstrip("/")
        return f"{base}/{ws_path}/{endpoint}"

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
    ) -> Any:
        """
        Make an HTTP request to the Tripal server.

        Args:
            endpoint: API endpoint (relative to web services path)
            method: HTTP method (GET, POST)
            params: Query parameters
            data: Request body for POST requests
            use_cache: Whether to use caching for this request

        Returns:
            Parsed JSON response

        Raises:
            TripalConnectionError: On connection failure
            TripalAuthenticationError: On authentication failure
            TripalNotFoundError: When resource not found
            TripalRateLimitError: When rate limited
            TripalServerError: On server error
        """
        endpoint = _content_endpoint(endpoint)
        url = self._build_url(endpoint)

        # Clean up params - remove None values
        if params:
            params = {k: v for k, v in params.items() if v is not None}
        # This client's methods count pages from 0; Tripal web services from 1.
        if params and endpoint.startswith("content/v0.1") and isinstance(params.get("page"), int):
            params["page"] = params["page"] + 1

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
            logger.debug(f"Tripal request: {method} {url}")

            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            elif method == "POST":
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )
            else:
                raise ValueError(f"Unsupported HTTP method: {method}")

            # Handle specific status codes
            if response.status_code == 401:
                raise TripalAuthenticationError("Authentication failed.")
            elif response.status_code == 403:
                raise TripalAuthenticationError("Access forbidden.")
            elif response.status_code == 404:
                raise TripalNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise TripalRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("message", str(response.text))
                except Exception:
                    error_msg = response.text
                raise TripalValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse JSON response
            try:
                result = response.json()
            except json.JSONDecodeError:
                # Some endpoints might return empty or non-JSON responses
                result = {"raw_response": response.text}

            # Tripal reports bad paths/filters as HTTP 200 with an "error" body;
            # surface it instead of parsing the error object as data.
            if isinstance(result, dict) and set(result) & {"error"} and "member" not in result:
                message = str(result.get("error"))
                if any(w in message for w in ("Unsupported", "Invalid", "not found")):
                    raise TripalNotFoundError(f"{endpoint}: {message}")
                raise TripalServerError(f"{endpoint}: {message}")

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise TripalConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise TripalConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response is not None else None
            raise TripalServerError(f"HTTP error: {e}", status_code=status_code)

    # =========================================================================
    # Content Type Discovery
    # =========================================================================

    def get_content_types(self) -> List[ContentType]:
        """
        Get available content types from the Tripal web services.

        Returns:
            List of ContentType objects describing available endpoints
        """
        response = self._make_request("content")

        content_types = []
        if isinstance(response, dict) and isinstance(response.get("member"), list):
            # Tripal 3 web services v0.1: a Hydra collection of content types
            for item in response["member"]:
                content_types.append(
                    ContentType(
                        type_id=str(item.get("@id", "")).rstrip("/").split("/")[-1],
                        label=str(item.get("label", "")).replace(" Collection", ""),
                        description=item.get("description"),
                        url_path=item.get("@id"),
                    )
                )
        elif isinstance(response, dict):
            # Handle Tripal 3 format
            for key, value in response.items():
                if isinstance(value, dict) and "label" in value:
                    content_types.append(
                        ContentType(
                            type_id=key,
                            label=value.get("label", key),
                            description=value.get("description"),
                            url_path=value.get("url"),
                        )
                    )
                elif isinstance(value, str):
                    content_types.append(
                        ContentType(
                            type_id=key,
                            label=value,
                        )
                    )
        elif isinstance(response, list):
            for item in response:
                if isinstance(item, dict):
                    content_types.append(
                        ContentType(
                            type_id=item.get("@id", item.get("id", "")),
                            label=item.get("label", item.get("name", "")),
                            description=item.get("description"),
                        )
                    )

        return content_types

    def ping(self) -> bool:
        """
        Check if the Tripal server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            self.get_content_types()
            return True
        except TripalError:
            return False

    # =========================================================================
    # Feature Endpoints
    # =========================================================================

    def search_features(
        self,
        name: Optional[str] = None,
        uniquename: Optional[str] = None,
        feature_type: Optional[str] = None,
        organism: Optional[str] = None,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        analysis_id: Optional[str] = None,
        srcfeature: Optional[str] = None,
        fmin: Optional[int] = None,
        fmax: Optional[int] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Feature]:
        """
        Search for features (genes, mRNAs, etc.).

        Args:
            name: Feature name pattern (supports wildcards)
            uniquename: Unique name (exact match)
            feature_type: Feature type (gene, mRNA, polypeptide, etc.)
            organism: Organism name
            genus: Genus name
            species: Species name
            analysis_id: Analysis ID
            srcfeature: Source feature (chromosome/scaffold)
            fmin: Minimum position
            fmax: Maximum position
            page: Page number (0-indexed)
            page_size: Results per page

        Returns:
            List of Feature objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }

        # Build query parameters based on what Tripal accepts
        if name:
            params["name"] = name
        if uniquename:
            params["uniquename"] = uniquename
        if feature_type:
            params["type"] = feature_type
        if organism:
            params["organism"] = organism
        if genus:
            params["genus"] = genus
        if species:
            params["species"] = species
        if analysis_id:
            params["analysis_id"] = analysis_id
        if srcfeature:
            params["srcfeature"] = srcfeature
        if fmin is not None:
            params["fmin"] = fmin
        if fmax is not None:
            params["fmax"] = fmax

        # Try different endpoints that Tripal sites commonly use
        try:
            response = self._make_request("content/gene", params=params)
        except TripalNotFoundError:
            try:
                response = self._make_request("content/mRNA", params=params)
            except TripalNotFoundError:
                try:
                    response = self._make_request("content/feature", params=params)
                except TripalNotFoundError:
                    return []

        return self._parse_feature_list(response)

    def get_feature(
        self,
        feature_id: str,
        include_sequence: bool = False,
    ) -> Feature:
        """
        Get detailed information about a specific feature.

        Args:
            feature_id: Feature ID or uniquename
            include_sequence: Whether to include sequence data

        Returns:
            Feature object with detailed information

        Raises:
            TripalNotFoundError: If feature not found
        """
        params = {}
        if include_sequence:
            params["fields"] = "residues"

        # Try different endpoints
        for endpoint in [
            f"content/gene/{feature_id}",
            f"content/mRNA/{feature_id}",
            f"content/feature/{feature_id}",
        ]:
            try:
                response = self._make_request(endpoint, params=params)
                return self._parse_feature(response)
            except TripalNotFoundError:
                continue

        raise TripalNotFoundError(f"Feature not found: {feature_id}")

    def get_feature_by_name(
        self,
        name: str,
        organism: Optional[str] = None,
    ) -> Optional[Feature]:
        """
        Get a feature by its name.

        Args:
            name: Feature name
            organism: Optional organism to narrow search

        Returns:
            Feature if found, None otherwise
        """
        features = self.search_features(
            name=name,
            organism=organism,
            page_size=1,
        )
        return features[0] if features else None

    def get_gene(self, gene_id: str) -> Feature:
        """
        Get gene information by ID.

        Args:
            gene_id: Gene ID or uniquename

        Returns:
            Feature object for the gene

        Raises:
            TripalNotFoundError: If gene not found
        """
        try:
            response = self._make_request(f"content/gene/{gene_id}")
            return self._parse_feature(response)
        except TripalNotFoundError:
            # Try searching by name
            features = self.search_features(
                name=gene_id,
                feature_type="gene",
                page_size=1,
            )
            if features:
                return features[0]
            raise

    def get_mrna(self, mrna_id: str) -> Feature:
        """
        Get mRNA/transcript information by ID.

        Args:
            mrna_id: mRNA ID or uniquename

        Returns:
            Feature object for the mRNA

        Raises:
            TripalNotFoundError: If mRNA not found
        """
        try:
            response = self._make_request(f"content/mRNA/{mrna_id}")
            return self._parse_feature(response)
        except TripalNotFoundError:
            features = self.search_features(
                name=mrna_id,
                feature_type="mRNA",
                page_size=1,
            )
            if features:
                return features[0]
            raise

    def get_gene_transcripts(self, gene_id: str) -> List[Feature]:
        """
        Get all transcripts (mRNAs) for a gene.

        Args:
            gene_id: Gene ID or uniquename

        Returns:
            List of mRNA Feature objects
        """
        # First get the gene to find its relationships
        gene = self.get_gene(gene_id)

        # Look for mRNA relationships
        transcripts = []
        for rel in gene.relationships:
            if rel.get("type") == "part_of" or rel.get("object_type") == "mRNA":
                try:
                    mrna = self.get_mrna(rel.get("object_id") or rel.get("subject_id"))
                    transcripts.append(mrna)
                except TripalNotFoundError:
                    pass

        # If no relationships found, try searching
        if not transcripts:
            # Search for mRNAs with this gene as parent
            mrnas = self.search_features(
                feature_type="mRNA",
                name=f"{gene_id}*",
                page_size=100,
            )
            transcripts.extend(mrnas)

        return transcripts

    def _parse_feature_list(self, response: Any) -> List[Feature]:
        """Parse feature list response."""
        features = []

        if isinstance(response, dict):
            # Tripal 3 format with member array
            members = response.get("member", response.get("data", []))
            if isinstance(members, list):
                for item in members:
                    features.append(self._parse_feature(item))
            elif members:
                features.append(self._parse_feature(members))
        elif isinstance(response, list):
            for item in response:
                features.append(self._parse_feature(item))

        return features

    def _parse_feature(self, data: Any) -> Feature:
        """Parse feature data into Feature object."""
        if not isinstance(data, dict):
            return Feature(
                feature_id=str(data),
                uniquename=str(data),
            )

        # Handle different Tripal response formats
        return Feature(
            feature_id=str(data.get("feature_id", data.get("@id", data.get("id", ""))))
            .rstrip("/")
            .split("/")[-1],
            uniquename=data.get("uniquename", data.get("name", "")),
            name=data.get("name", data.get("label")),
            feature_type=data.get("type", data.get("feature_type", data.get("cvterm_name"))),
            organism=data.get("organism", data.get("organism_name")),
            organism_id=data.get("organism_id"),
            residues=data.get("residues", data.get("sequence")),
            seqlen=data.get("seqlen", data.get("sequence_length")),
            md5checksum=data.get("md5checksum"),
            is_analysis=data.get("is_analysis"),
            is_obsolete=data.get("is_obsolete"),
            timeaccessioned=data.get("timeaccessioned"),
            timelastmodified=data.get("timelastmodified"),
            srcfeature=data.get("srcfeature", data.get("reference", data.get("chromosome"))),
            fmin=data.get("fmin", data.get("start")),
            fmax=data.get("fmax", data.get("end", data.get("stop"))),
            strand=data.get("strand"),
            phase=data.get("phase"),
            dbxrefs=data.get("dbxrefs", data.get("db_references", [])),
            properties=data.get("properties", data.get("featureprop", {})),
            synonyms=data.get("synonyms", []),
            annotations=data.get("annotations", []),
            relationships=data.get("relationships", data.get("feature_relationship", [])),
        )

    # =========================================================================
    # Organism Endpoints
    # =========================================================================

    def search_organisms(
        self,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        common_name: Optional[str] = None,
        abbreviation: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Organism]:
        """
        Search for organisms.

        Args:
            genus: Genus name
            species: Species name
            common_name: Common name
            abbreviation: Organism abbreviation
            page: Page number
            page_size: Results per page

        Returns:
            List of Organism objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if genus:
            params["genus"] = genus
        if species:
            params["species"] = species
        if common_name:
            params["common_name"] = common_name
        if abbreviation:
            params["abbreviation"] = abbreviation

        try:
            response = self._make_request("content/organism", params=params)
        except TripalNotFoundError:
            return []

        return self._parse_organism_list(response)

    def get_organism(self, organism_id: str) -> Organism:
        """
        Get organism details by ID.

        Args:
            organism_id: Organism ID

        Returns:
            Organism object

        Raises:
            TripalNotFoundError: If organism not found
        """
        response = self._make_request(f"content/organism/{organism_id}")
        return self._parse_organism(response)

    def list_organisms(self) -> List[Organism]:
        """
        List all available organisms.

        Returns:
            List of Organism objects
        """
        return self.search_organisms(page_size=1000)

    def _parse_organism_list(self, response: Any) -> List[Organism]:
        """Parse organism list response."""
        organisms = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
            if isinstance(members, list):
                for item in members:
                    organisms.append(self._parse_organism(item))
            elif members:
                organisms.append(self._parse_organism(members))
        elif isinstance(response, list):
            for item in response:
                organisms.append(self._parse_organism(item))

        return organisms

    def _parse_organism(self, data: Any) -> Organism:
        """Parse organism data into Organism object."""
        if not isinstance(data, dict):
            return Organism(
                organism_id=str(data),
                genus="",
                species="",
            )

        return Organism(
            organism_id=str(data.get("organism_id", data.get("@id", data.get("id", "")))),
            genus=data.get("genus", ""),
            species=data.get("species", ""),
            abbreviation=data.get("abbreviation"),
            common_name=data.get("common_name"),
            infraspecific_name=data.get("infraspecific_name"),
            type=data.get("type", data.get("infraspecific_type")),
            comment=data.get("comment", data.get("description")),
            properties=data.get("properties", data.get("organismprop", {})),
        )

    # =========================================================================
    # Annotation Endpoints
    # =========================================================================

    def get_feature_annotations(
        self,
        feature_id: str,
    ) -> Dict[str, List[Any]]:
        """
        Get all annotations for a feature.

        Args:
            feature_id: Feature ID

        Returns:
            Dict with keys 'go', 'interpro', 'kegg' containing annotation lists
        """
        annotations = {
            "go": self.get_go_annotations(feature_id),
            "interpro": self.get_interpro_annotations(feature_id),
            "kegg": self.get_kegg_annotations(feature_id),
        }
        return annotations

    def get_go_annotations(self, feature_id: str) -> List[GOAnnotation]:
        """
        Get Gene Ontology annotations for a feature.

        Args:
            feature_id: Feature ID

        Returns:
            List of GOAnnotation objects
        """
        # Try to get GO annotations from the feature properties
        try:
            feature = self.get_feature(feature_id)
        except TripalNotFoundError:
            return []

        go_annotations = []

        # Check annotations field
        for ann in feature.annotations:
            if isinstance(ann, dict):
                go_id = ann.get("go_id", ann.get("GO", ann.get("accession")))
                if go_id and go_id.startswith("GO:"):
                    go_annotations.append(
                        GOAnnotation(
                            go_id=go_id,
                            go_term=ann.get("go_term", ann.get("name", ann.get("term", ""))),
                            namespace=ann.get("namespace", ann.get("aspect")),
                            evidence_code=ann.get("evidence_code", ann.get("evidence")),
                            dbxref=ann.get("dbxref"),
                            is_not=ann.get("is_not", False),
                            assigned_by=ann.get("assigned_by"),
                        )
                    )

        # Check properties field
        for key, value in feature.properties.items():
            if "go" in key.lower() or "ontology" in key.lower():
                if isinstance(value, list):
                    for item in value:
                        if isinstance(item, str) and item.startswith("GO:"):
                            go_annotations.append(
                                GOAnnotation(
                                    go_id=item,
                                    go_term="",
                                )
                            )
                        elif isinstance(item, dict):
                            go_annotations.append(
                                GOAnnotation(
                                    go_id=item.get("go_id", item.get("accession", "")),
                                    go_term=item.get("name", item.get("term", "")),
                                    namespace=item.get("namespace"),
                                    evidence_code=item.get("evidence_code"),
                                )
                            )

        return go_annotations

    def get_interpro_annotations(self, feature_id: str) -> List[IPRAnnotation]:
        """
        Get InterPro domain annotations for a feature.

        Args:
            feature_id: Feature ID

        Returns:
            List of IPRAnnotation objects
        """
        try:
            feature = self.get_feature(feature_id)
        except TripalNotFoundError:
            return []

        ipr_annotations = []

        # Check annotations field
        for ann in feature.annotations:
            if isinstance(ann, dict):
                ipr_id = ann.get("interpro_id", ann.get("ipr_id", ann.get("accession")))
                if ipr_id and ipr_id.startswith("IPR"):
                    ipr_annotations.append(
                        IPRAnnotation(
                            ipr_id=ipr_id,
                            ipr_name=ann.get("name", ann.get("ipr_name", "")),
                            ipr_type=ann.get("type", ann.get("ipr_type")),
                            description=ann.get("description"),
                            start=ann.get("start", ann.get("fmin")),
                            end=ann.get("end", ann.get("fmax")),
                            score=ann.get("score"),
                            dbxref=ann.get("dbxref"),
                        )
                    )

        # Check properties
        for key, value in feature.properties.items():
            if "interpro" in key.lower() or "ipr" in key.lower():
                if isinstance(value, list):
                    for item in value:
                        if isinstance(item, str) and item.startswith("IPR"):
                            ipr_annotations.append(
                                IPRAnnotation(
                                    ipr_id=item,
                                    ipr_name="",
                                )
                            )
                        elif isinstance(item, dict):
                            ipr_annotations.append(
                                IPRAnnotation(
                                    ipr_id=item.get("ipr_id", item.get("accession", "")),
                                    ipr_name=item.get("name", ""),
                                    ipr_type=item.get("type"),
                                    description=item.get("description"),
                                )
                            )

        return ipr_annotations

    def get_kegg_annotations(self, feature_id: str) -> List[KEGGAnnotation]:
        """
        Get KEGG pathway annotations for a feature.

        Args:
            feature_id: Feature ID

        Returns:
            List of KEGGAnnotation objects
        """
        try:
            feature = self.get_feature(feature_id)
        except TripalNotFoundError:
            return []

        kegg_annotations = []

        # Check annotations field
        for ann in feature.annotations:
            if isinstance(ann, dict):
                pathway_id = ann.get("kegg_id", ann.get("pathway_id", ann.get("accession")))
                if pathway_id and (
                    "map" in pathway_id.lower() or "ko" in pathway_id.lower() or "K0" in pathway_id
                ):
                    kegg_annotations.append(
                        KEGGAnnotation(
                            pathway_id=pathway_id,
                            pathway_name=ann.get("name", ann.get("pathway_name", "")),
                            kegg_ortholog=ann.get("kegg_ortholog", ann.get("ko")),
                            ec_number=ann.get("ec_number", ann.get("ec")),
                            description=ann.get("description"),
                        )
                    )

        # Check properties
        for key, value in feature.properties.items():
            if "kegg" in key.lower() or "pathway" in key.lower():
                if isinstance(value, list):
                    for item in value:
                        if isinstance(item, dict):
                            kegg_annotations.append(
                                KEGGAnnotation(
                                    pathway_id=item.get("pathway_id", item.get("kegg_id", "")),
                                    pathway_name=item.get("name", ""),
                                    kegg_ortholog=item.get("ko"),
                                    ec_number=item.get("ec"),
                                    description=item.get("description"),
                                )
                            )

        return kegg_annotations

    # =========================================================================
    # Analysis Endpoints
    # =========================================================================

    def search_analyses(
        self,
        name: Optional[str] = None,
        program: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Analysis]:
        """
        Search for analyses.

        Args:
            name: Analysis name pattern
            program: Program name
            page: Page number
            page_size: Results per page

        Returns:
            List of Analysis objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if name:
            params["name"] = name
        if program:
            params["program"] = program

        try:
            response = self._make_request("content/analysis", params=params)
        except TripalNotFoundError:
            return []

        return self._parse_analysis_list(response)

    def get_analysis(self, analysis_id: str) -> Analysis:
        """
        Get analysis details by ID.

        Args:
            analysis_id: Analysis ID

        Returns:
            Analysis object

        Raises:
            TripalNotFoundError: If analysis not found
        """
        response = self._make_request(f"content/analysis/{analysis_id}")
        return self._parse_analysis(response)

    def _parse_analysis_list(self, response: Any) -> List[Analysis]:
        """Parse analysis list response."""
        analyses = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
            if isinstance(members, list):
                for item in members:
                    analyses.append(self._parse_analysis(item))
            elif members:
                analyses.append(self._parse_analysis(members))
        elif isinstance(response, list):
            for item in response:
                analyses.append(self._parse_analysis(item))

        return analyses

    def _parse_analysis(self, data: Any) -> Analysis:
        """Parse analysis data into Analysis object."""
        if not isinstance(data, dict):
            return Analysis(
                analysis_id=str(data),
                name=str(data),
            )

        return Analysis(
            analysis_id=str(data.get("analysis_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", ""),
            program=data.get("program"),
            programversion=data.get("programversion"),
            algorithm=data.get("algorithm"),
            sourcename=data.get("sourcename"),
            sourceversion=data.get("sourceversion"),
            sourceuri=data.get("sourceuri"),
            description=data.get("description"),
            timeexecuted=data.get("timeexecuted"),
            properties=data.get("properties", data.get("analysisprop", {})),
        )

    # =========================================================================
    # Sequence Retrieval
    # =========================================================================

    def get_feature_sequence(
        self,
        feature_id: str,
        upstream: int = 0,
        downstream: int = 0,
    ) -> Optional[str]:
        """
        Get the sequence for a feature.

        Args:
            feature_id: Feature ID
            upstream: Number of bases upstream to include
            downstream: Number of bases downstream to include

        Returns:
            Sequence string or None if not available
        """
        params = {}
        if upstream:
            params["upstream"] = upstream
        if downstream:
            params["downstream"] = downstream

        try:
            feature = self.get_feature(feature_id, include_sequence=True)
            return feature.residues
        except TripalNotFoundError:
            return None

    # =========================================================================
    # Region-based Queries
    # =========================================================================

    def get_features_in_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        organism: Optional[str] = None,
        feature_type: Optional[str] = None,
        page_size: int = 100,
    ) -> List[Feature]:
        """
        Get features within a genomic region.

        Args:
            chromosome: Chromosome/scaffold name
            start: Start position (1-based)
            end: End position (1-based)
            organism: Optional organism filter
            feature_type: Optional feature type filter
            page_size: Maximum results to return

        Returns:
            List of Feature objects in the region
        """
        # Convert to 0-based interbase coordinates
        fmin = start - 1
        fmax = end

        return self.search_features(
            srcfeature=chromosome,
            fmin=fmin,
            fmax=fmax,
            organism=organism,
            feature_type=feature_type,
            page_size=page_size,
        )

    def get_genes_in_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        organism: Optional[str] = None,
        page_size: int = 100,
    ) -> List[Feature]:
        """
        Get genes within a genomic region.

        Args:
            chromosome: Chromosome/scaffold name
            start: Start position (1-based)
            end: End position (1-based)
            organism: Optional organism filter
            page_size: Maximum results

        Returns:
            List of gene Feature objects
        """
        return self.get_features_in_region(
            chromosome=chromosome,
            start=start,
            end=end,
            organism=organism,
            feature_type="gene",
            page_size=page_size,
        )

    def get_feature_neighbors(
        self,
        feature_id: str,
        upstream_count: int = 5,
        downstream_count: int = 5,
    ) -> Dict[str, List[Feature]]:
        """
        Get neighboring features for a given feature.

        Args:
            feature_id: Feature ID
            upstream_count: Number of upstream features to return
            downstream_count: Number of downstream features to return

        Returns:
            Dict with 'upstream' and 'downstream' lists of Feature objects
        """
        feature = self.get_feature(feature_id)

        if not feature.srcfeature or feature.fmin is None or feature.fmax is None:
            return {"upstream": [], "downstream": []}

        # Get features upstream
        upstream_features = self.search_features(
            srcfeature=feature.srcfeature,
            fmax=feature.fmin,
            page_size=upstream_count * 2,
        )
        # Sort by position descending and take closest ones
        upstream_features = sorted(
            [f for f in upstream_features if f.fmax and f.fmax < feature.fmin],
            key=lambda f: f.fmax or 0,
            reverse=True,
        )[:upstream_count]

        # Get features downstream
        downstream_features = self.search_features(
            srcfeature=feature.srcfeature,
            fmin=feature.fmax,
            page_size=downstream_count * 2,
        )
        # Sort by position ascending and take closest ones
        downstream_features = sorted(
            [f for f in downstream_features if f.fmin and f.fmin > feature.fmax],
            key=lambda f: f.fmin or 0,
        )[:downstream_count]

        return {
            "upstream": upstream_features,
            "downstream": downstream_features,
        }

    # =========================================================================
    # Publication Endpoints
    # =========================================================================

    def search_publications(
        self,
        title: Optional[str] = None,
        author: Optional[str] = None,
        year: Optional[int] = None,
        journal: Optional[str] = None,
        pmid: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Publication]:
        """
        Search for publications.

        Args:
            title: Title pattern
            author: Author name
            year: Publication year
            journal: Journal name
            pmid: PubMed ID
            page: Page number
            page_size: Results per page

        Returns:
            List of Publication objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if title:
            params["title"] = title
        if author:
            params["author"] = author
        if year:
            params["pyear"] = year
        if journal:
            params["journal"] = journal
        if pmid:
            params["uniquename"] = pmid

        try:
            response = self._make_request("content/publication", params=params)
        except TripalNotFoundError:
            return []

        return self._parse_publication_list(response)

    def get_publication(self, pub_id: str) -> Publication:
        """
        Get publication details.

        Args:
            pub_id: Publication ID or PMID

        Returns:
            Publication object

        Raises:
            TripalNotFoundError: If publication not found
        """
        response = self._make_request(f"content/publication/{pub_id}")
        return self._parse_publication(response)

    def get_features_by_publication(
        self,
        pub_id: str,
        page_size: int = 100,
    ) -> List[Feature]:
        """
        Get features associated with a publication.

        Args:
            pub_id: Publication ID or PMID
            page_size: Maximum results

        Returns:
            List of Feature objects
        """
        params = {
            "pub_id": pub_id,
            "limit": page_size,
        }

        try:
            response = self._make_request("content/gene", params=params)
            return self._parse_feature_list(response)
        except TripalNotFoundError:
            return []

    def _parse_publication_list(self, response: Any) -> List[Publication]:
        """Parse publication list response."""
        publications = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
            if isinstance(members, list):
                for item in members:
                    publications.append(self._parse_publication(item))
            elif members:
                publications.append(self._parse_publication(members))
        elif isinstance(response, list):
            for item in response:
                publications.append(self._parse_publication(item))

        return publications

    def _parse_publication(self, data: Any) -> Publication:
        """Parse publication data."""
        if not isinstance(data, dict):
            return Publication(pub_id=str(data), title=str(data))

        return Publication(
            pub_id=str(data.get("pub_id", data.get("@id", data.get("id", "")))),
            title=data.get("title", ""),
            pyear=data.get("pyear", data.get("year")),
            authors=data.get("authors", data.get("author")),
            journal=data.get("journal", data.get("series_name")),
            volume=data.get("volume"),
            issue=data.get("issue"),
            pages=data.get("pages"),
            uniquename=data.get("uniquename"),
            pub_type=data.get("type", data.get("type_id")),
            abstract=data.get("abstract"),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Stock/Germplasm Endpoints
    # =========================================================================

    def search_stocks(
        self,
        name: Optional[str] = None,
        uniquename: Optional[str] = None,
        organism: Optional[str] = None,
        stock_type: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Stock]:
        """
        Search for stocks/germplasm.

        Args:
            name: Stock name pattern
            uniquename: Unique name (exact match)
            organism: Organism filter
            stock_type: Type filter (cultivar, accession, etc.)
            page: Page number
            page_size: Results per page

        Returns:
            List of Stock objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if name:
            params["name"] = name
        if uniquename:
            params["uniquename"] = uniquename
        if organism:
            params["organism"] = organism
        if stock_type:
            params["type"] = stock_type

        try:
            response = self._make_request("content/stock", params=params)
        except TripalNotFoundError:
            try:
                response = self._make_request("content/germplasm", params=params)
            except TripalNotFoundError:
                return []

        return self._parse_stock_list(response)

    def get_stock(self, stock_id: str) -> Stock:
        """
        Get stock details.

        Args:
            stock_id: Stock ID

        Returns:
            Stock object

        Raises:
            TripalNotFoundError: If stock not found
        """
        try:
            response = self._make_request(f"content/stock/{stock_id}")
        except TripalNotFoundError:
            response = self._make_request(f"content/germplasm/{stock_id}")
        return self._parse_stock(response)

    def _parse_stock_list(self, response: Any) -> List[Stock]:
        """Parse stock list response."""
        stocks = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
            if isinstance(members, list):
                for item in members:
                    stocks.append(self._parse_stock(item))
            elif members:
                stocks.append(self._parse_stock(members))
        elif isinstance(response, list):
            for item in response:
                stocks.append(self._parse_stock(item))

        return stocks

    def _parse_stock(self, data: Any) -> Stock:
        """Parse stock data."""
        if not isinstance(data, dict):
            return Stock(stock_id=str(data), uniquename=str(data))

        return Stock(
            stock_id=str(data.get("stock_id", data.get("@id", data.get("id", "")))),
            uniquename=data.get("uniquename", ""),
            name=data.get("name"),
            organism=data.get("organism", data.get("organism_name")),
            organism_id=data.get("organism_id"),
            stock_type=data.get("type", data.get("stock_type")),
            description=data.get("description"),
            dbxref=data.get("dbxref"),
            properties=data.get("properties", data.get("stockprop", {})),
        )

    # =========================================================================
    # Marker Endpoints
    # =========================================================================

    def search_markers(
        self,
        name: Optional[str] = None,
        marker_type: Optional[str] = None,
        organism: Optional[str] = None,
        chromosome: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Marker]:
        """
        Search for genetic markers.

        Args:
            name: Marker name pattern
            marker_type: Type filter (SNP, SSR, etc.)
            organism: Organism filter
            chromosome: Chromosome filter
            page: Page number
            page_size: Results per page

        Returns:
            List of Marker objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if name:
            params["name"] = name
        if marker_type:
            params["type"] = marker_type
        if organism:
            params["organism"] = organism
        if chromosome:
            params["chromosome"] = chromosome

        try:
            response = self._make_request("content/marker", params=params)
        except TripalNotFoundError:
            try:
                response = self._make_request("content/genetic_marker", params=params)
            except TripalNotFoundError:
                return []

        return self._parse_marker_list(response)

    def get_marker(self, marker_id: str) -> Marker:
        """
        Get marker details.

        Args:
            marker_id: Marker ID

        Returns:
            Marker object

        Raises:
            TripalNotFoundError: If marker not found
        """
        try:
            response = self._make_request(f"content/marker/{marker_id}")
        except TripalNotFoundError:
            response = self._make_request(f"content/genetic_marker/{marker_id}")
        return self._parse_marker(response)

    def _parse_marker_list(self, response: Any) -> List[Marker]:
        """Parse marker list response."""
        markers = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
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
        """Parse marker data."""
        if not isinstance(data, dict):
            return Marker(marker_id=str(data), name=str(data))

        return Marker(
            marker_id=str(data.get("marker_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", ""),
            uniquename=data.get("uniquename"),
            marker_type=data.get("type", data.get("marker_type")),
            organism=data.get("organism"),
            chromosome=data.get("chromosome", data.get("srcfeature")),
            position=data.get("position", data.get("fmin")),
            sequence=data.get("sequence", data.get("residues")),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # QTL Endpoints
    # =========================================================================

    def search_qtls(
        self,
        name: Optional[str] = None,
        trait: Optional[str] = None,
        organism: Optional[str] = None,
        chromosome: Optional[str] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[QTL]:
        """
        Search for QTLs.

        Args:
            name: QTL name pattern
            trait: Trait name
            organism: Organism filter
            chromosome: Chromosome filter
            page: Page number
            page_size: Results per page

        Returns:
            List of QTL objects
        """
        params = {
            "page": page,
            "limit": page_size,
        }
        if name:
            params["name"] = name
        if trait:
            params["trait"] = trait
        if organism:
            params["organism"] = organism
        if chromosome:
            params["chromosome"] = chromosome

        try:
            response = self._make_request("content/qtl", params=params)
        except TripalNotFoundError:
            return []

        return self._parse_qtl_list(response)

    def get_qtl(self, qtl_id: str) -> QTL:
        """
        Get QTL details.

        Args:
            qtl_id: QTL ID

        Returns:
            QTL object

        Raises:
            TripalNotFoundError: If QTL not found
        """
        response = self._make_request(f"content/qtl/{qtl_id}")
        return self._parse_qtl(response)

    def _parse_qtl_list(self, response: Any) -> List[QTL]:
        """Parse QTL list response."""
        qtls = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", []))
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
        """Parse QTL data."""
        if not isinstance(data, dict):
            return QTL(qtl_id=str(data), name=str(data))

        return QTL(
            qtl_id=str(data.get("qtl_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", ""),
            trait=data.get("trait", data.get("trait_name")),
            organism=data.get("organism"),
            chromosome=data.get("chromosome", data.get("srcfeature")),
            start=data.get("start", data.get("fmin")),
            end=data.get("end", data.get("fmax")),
            peak=data.get("peak", data.get("peak_position")),
            lod_score=data.get("lod_score", data.get("lod")),
            flanking_markers=data.get("flanking_markers", []),
            publication=data.get("publication"),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_features(
        self,
        feature_ids: List[str],
    ) -> Dict[str, Optional[Feature]]:
        """
        Get multiple features by ID.

        Args:
            feature_ids: List of feature IDs

        Returns:
            Dictionary mapping feature ID to Feature (None if not found)
        """
        results: Dict[str, Optional[Feature]] = {}

        for feature_id in feature_ids:
            try:
                feature = self.get_feature(feature_id)
                results[feature_id] = feature
            except TripalNotFoundError:
                results[feature_id] = None
            except TripalError as e:
                logger.warning(f"Error fetching feature {feature_id}: {e}")
                results[feature_id] = None

        return results

    def batch_get_annotations(
        self,
        feature_ids: List[str],
    ) -> Dict[str, Dict[str, List[Any]]]:
        """
        Get annotations for multiple features.

        Args:
            feature_ids: List of feature IDs

        Returns:
            Dictionary mapping feature ID to annotation dict
        """
        results: Dict[str, Dict[str, List[Any]]] = {}

        for feature_id in feature_ids:
            results[feature_id] = self.get_feature_annotations(feature_id)

        return results

    def batch_get_sequences(
        self,
        feature_ids: List[str],
    ) -> Dict[str, Optional[str]]:
        """
        Get sequences for multiple features.

        Args:
            feature_ids: List of feature IDs

        Returns:
            Dictionary mapping feature ID to sequence
        """
        results: Dict[str, Optional[str]] = {}

        for feature_id in feature_ids:
            results[feature_id] = self.get_feature_sequence(feature_id)

        return results

    # =========================================================================
    # Relationship Queries
    # =========================================================================

    def get_feature_relationships(
        self,
        feature_id: str,
        relationship_type: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get relationships for a feature.

        Args:
            feature_id: Feature ID
            relationship_type: Optional filter by type (part_of, derives_from, etc.)

        Returns:
            List of relationship dictionaries
        """
        feature = self.get_feature(feature_id)

        relationships = feature.relationships
        if relationship_type:
            relationships = [r for r in relationships if r.get("type") == relationship_type]

        return relationships

    def get_child_features(
        self,
        feature_id: str,
    ) -> List[Feature]:
        """
        Get child features (e.g., exons of a gene).

        Args:
            feature_id: Parent feature ID

        Returns:
            List of child Feature objects
        """
        children = []

        relationships = self.get_feature_relationships(feature_id, "part_of")
        for rel in relationships:
            subject_id = rel.get("subject_id") or rel.get("object_id")
            if subject_id:
                try:
                    child = self.get_feature(subject_id)
                    children.append(child)
                except TripalNotFoundError:
                    pass

        return children

    def get_parent_features(
        self,
        feature_id: str,
    ) -> List[Feature]:
        """
        Get parent features (e.g., gene of an mRNA).

        Args:
            feature_id: Child feature ID

        Returns:
            List of parent Feature objects
        """
        parents = []

        relationships = self.get_feature_relationships(feature_id)
        for rel in relationships:
            if rel.get("type") in ["part_of", "derives_from"]:
                parent_id = rel.get("object_id")
                if parent_id:
                    try:
                        parent = self.get_feature(parent_id)
                        parents.append(parent)
                    except TripalNotFoundError:
                        pass

        return parents

    # =========================================================================
    # Summary Methods
    # =========================================================================

    def get_feature_summary(
        self,
        feature_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a feature.

        Args:
            feature_id: Feature ID

        Returns:
            Dictionary with complete feature information
        """
        feature = self.get_feature(feature_id)
        annotations = self.get_feature_annotations(feature_id)
        sequence = self.get_feature_sequence(feature_id)

        # Get related features
        transcripts = []
        if feature.feature_type == "gene":
            transcripts = self.get_gene_transcripts(feature_id)

        parents = self.get_parent_features(feature_id)

        return {
            "feature": feature.to_dict(),
            "location": feature.location,
            "sequence_length": len(sequence) if sequence else None,
            "sequence": sequence[:100] + "..." if sequence and len(sequence) > 100 else sequence,
            "go_annotations": [a.to_dict() for a in annotations.get("go", [])],
            "interpro_annotations": [a.to_dict() for a in annotations.get("interpro", [])],
            "kegg_annotations": [a.to_dict() for a in annotations.get("kegg", [])],
            "transcripts": [t.to_dict() for t in transcripts],
            "parents": [p.to_dict() for p in parents],
        }

    def get_organism_summary(
        self,
        organism_id: str,
    ) -> Dict[str, Any]:
        """
        Get summary for an organism.

        Args:
            organism_id: Organism ID

        Returns:
            Dictionary with organism information
        """
        organism = self.get_organism(organism_id)

        # Count features by type
        gene_count = len(
            self.search_features(
                organism=organism.scientific_name,
                feature_type="gene",
                page_size=1,
            )
        )

        return {
            "organism": organism.to_dict(),
            "scientific_name": organism.scientific_name,
            "display_name": organism.display_name,
            "gene_count_sample": gene_count,
        }

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary of the database contents.

        Returns:
            Dictionary with database statistics
        """
        summary = {
            "server": self.config.name,
            "base_url": self.config.base_url,
        }

        # Get content types
        try:
            content_types = self.get_content_types()
            summary["content_types"] = len(content_types)
            summary["content_type_names"] = [ct.label for ct in content_types[:10]]
        except TripalError:
            summary["content_types"] = 0

        # Get organism count
        try:
            organisms = self.list_organisms()
            summary["organism_count"] = len(organisms)
            summary["organisms"] = [o.display_name for o in organisms[:10]]
        except TripalError:
            summary["organism_count"] = 0

        return summary

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_features_to_gff(
        self,
        features: List[Feature],
        source: str = "Tripal",
    ) -> str:
        """
        Export features to GFF3 format.

        Args:
            features: List of Feature objects
            source: Source field for GFF

        Returns:
            GFF3 formatted string
        """
        lines = ["##gff-version 3"]

        for feature in features:
            if not feature.srcfeature or feature.fmin is None or feature.fmax is None:
                continue

            # Convert interbase to 1-based
            start = feature.fmin + 1
            end = feature.fmax

            seqid = feature.srcfeature
            ftype = feature.feature_type or "gene"
            score = "."
            strand = "+" if feature.strand == 1 else "-" if feature.strand == -1 else "."
            phase = str(feature.phase) if feature.phase is not None else "."

            attrs = [f"ID={feature.feature_id}"]
            if feature.name:
                attrs.append(f"Name={feature.name}")
            if feature.organism:
                attrs.append(f"organism={feature.organism}")

            attr_str = ";".join(attrs)
            lines.append(
                f"{seqid}\t{source}\t{ftype}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attr_str}"
            )

        return "\n".join(lines)

    def export_features_to_fasta(
        self,
        features: List[Feature],
        include_sequence: bool = True,
    ) -> str:
        """
        Export features to FASTA format.

        Args:
            features: List of Feature objects
            include_sequence: Whether to fetch sequences

        Returns:
            FASTA formatted string
        """
        lines = []

        for feature in features:
            header = f">{feature.feature_id}"
            if feature.name:
                header += f" {feature.name}"
            if feature.location:
                header += f" {feature.location}"

            lines.append(header)

            if include_sequence:
                seq = feature.residues or self.get_feature_sequence(feature.feature_id)
                if seq:
                    # Wrap sequence at 80 characters
                    for i in range(0, len(seq), 80):
                        lines.append(seq[i : i + 80])
                else:
                    lines.append("")

        return "\n".join(lines)

    # =========================================================================
    # JBrowse URL Generation
    # =========================================================================

    def get_jbrowse_url(
        self,
        feature: Feature,
        tracks: Optional[List[str]] = None,
    ) -> Optional[str]:
        """
        Generate JBrowse viewer URL for a feature.

        Args:
            feature: Feature object
            tracks: Optional list of track names to display

        Returns:
            JBrowse URL or None if location not available
        """
        if not feature.location:
            return None

        # Parse location
        parts = feature.location.replace("+", "").replace("-", "").split(":")
        if len(parts) != 2:
            return None

        chrom = parts[0]
        loc_parts = parts[1].split("-")
        if len(loc_parts) != 2:
            return None

        start, end = loc_parts

        # Build JBrowse URL
        base = self.config.base_url.rstrip("/")
        url = f"{base}/jbrowse/?loc={chrom}:{start}..{end}"

        if tracks:
            url += f"&tracks={','.join(tracks)}"

        return url

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_features_with_tracking(
        self,
        feature_ids: List[str],
        include_annotations: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple features with detailed error tracking.

        Args:
            feature_ids: List of feature IDs to retrieve
            include_annotations: Whether to include annotations

        Returns:
            BatchResult with successful features and error tracking
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(feature_ids))

        for feature_id in feature_ids:
            try:
                feature = self.get_feature(feature_id)
                if include_annotations:
                    annotations = self.get_feature_annotations(feature_id)
                    feature.annotations = [a.to_dict() for a in annotations.get("go", [])]
                result.add_success(feature)
            except TripalNotFoundError:
                result.add_failure(feature_id, "Feature not found")
            except TripalError as e:
                result.add_failure(feature_id, str(e))
            except Exception as e:
                result.add_failure(feature_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_get_organisms(
        self,
        organism_ids: Optional[List[str]] = None,
    ) -> BatchResult:
        """
        Retrieve multiple organisms with error tracking.

        Args:
            organism_ids: List of organism IDs (or None for all organisms)

        Returns:
            BatchResult with organisms
        """
        import time as time_module

        start_time = time_module.time()

        if organism_ids is None:
            # Get all organisms
            try:
                organisms = self.list_organisms()
                result = BatchResult(total_requested=len(organisms))
                for org in organisms:
                    result.add_success(org)
            except TripalError as e:
                result = BatchResult(total_requested=0)
                result.warnings.append(f"Failed to list organisms: {e}")
        else:
            result = BatchResult(total_requested=len(organism_ids))
            for org_id in organism_ids:
                try:
                    organism = self.get_organism(org_id)
                    result.add_success(organism)
                except TripalNotFoundError:
                    result.add_failure(org_id, "Organism not found")
                except TripalError as e:
                    result.add_failure(org_id, str(e))

        result.processing_time = time_module.time() - start_time
        return result

    def batch_build_feature_profiles(
        self,
        feature_ids: List[str],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple features.

        Args:
            feature_ids: List of feature IDs

        Returns:
            BatchResult with FeatureProfile objects
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(feature_ids))

        for feature_id in feature_ids:
            try:
                feature = self.get_feature(feature_id)
                annotations = self.get_feature_annotations(feature_id)

                profile = FeatureProfile(
                    feature_id=feature_id,
                    name=feature.name,
                    feature_type=feature.feature_type,
                    organism=feature.organism,
                    go_annotations=[a.to_dict() for a in annotations.get("go", [])],
                    kegg_annotations=[a.pathway_id for a in annotations.get("kegg", [])],
                    interpro_annotations=[a.ipr_id for a in annotations.get("interpro", [])],
                )
                result.add_success(profile)
            except TripalNotFoundError:
                result.add_failure(feature_id, "Feature not found")
            except TripalError as e:
                result.add_failure(feature_id, str(e))
            except Exception as e:
                result.add_failure(feature_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_search_features(
        self,
        queries: List[Dict[str, Any]],
    ) -> BatchResult:
        """
        Execute multiple feature searches with tracking.

        Args:
            queries: List of search parameter dictionaries

        Returns:
            BatchResult with search results
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(queries))

        for i, query in enumerate(queries):
            try:
                features = self.search_features(**query)
                result.add_success(
                    {
                        "query_index": i,
                        "query": query,
                        "results": features,
                        "count": len(features),
                    }
                )
            except TripalError as e:
                result.add_failure(f"query_{i}", str(e), query)
            except Exception as e:
                result.add_failure(f"query_{i}", f"Unexpected error: {e}", query)

        result.processing_time = time_module.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_organism_features(
        self,
        organism: str,
        feature_types: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Analyze feature distribution for an organism.

        Args:
            organism: Organism name or scientific name
            feature_types: Feature types to analyze (defaults to common types)

        Returns:
            Dictionary with feature counts and statistics
        """
        if feature_types is None:
            feature_types = ["gene", "mRNA", "polypeptide", "CDS", "exon"]

        type_counts = {}
        for ftype in feature_types:
            try:
                features = self.search_features(
                    organism=organism,
                    feature_type=ftype,
                    page_size=1,  # Just get count
                )
                type_counts[ftype] = len(features)
            except TripalError:
                type_counts[ftype] = 0

        return {
            "organism": organism,
            "feature_types": type_counts,
            "total_features": sum(type_counts.values()),
        }

    def analyze_go_enrichment(
        self,
        feature_ids: List[str],
        min_count: int = 2,
    ) -> Dict[str, Any]:
        """
        Analyze GO term enrichment across a set of features.

        Args:
            feature_ids: List of feature IDs to analyze
            min_count: Minimum count for a term to be included

        Returns:
            Dictionary with GO term counts by namespace
        """
        go_counts = defaultdict(lambda: defaultdict(int))
        features_with_go = 0

        for feature_id in feature_ids:
            try:
                annotations = self.get_feature_annotations(feature_id)
                go_annots = annotations.get("go", [])
                if go_annots:
                    features_with_go += 1
                    for annot in go_annots:
                        namespace = annot.namespace or "unknown"
                        go_counts[namespace][annot.go_id] += 1
            except TripalError:
                continue

        # Filter by min_count
        enriched = {}
        for namespace, terms in go_counts.items():
            enriched[namespace] = {
                term: count
                for term, count in sorted(terms.items(), key=lambda x: -x[1])
                if count >= min_count
            }

        return {
            "total_features": len(feature_ids),
            "features_with_go": features_with_go,
            "go_terms_by_namespace": enriched,
        }

    def analyze_region_features(
        self,
        chromosome: str,
        start: int,
        end: int,
        feature_types: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Analyze features within a genomic region.

        Args:
            chromosome: Chromosome name
            start: Start position
            end: End position
            feature_types: Feature types to include

        Returns:
            Dictionary with region analysis
        """
        if feature_types is None:
            feature_types = ["gene", "mRNA"]

        features = self.get_features_in_region(
            chromosome=chromosome,
            start=start,
            end=end,
        )

        # Filter by feature type
        if feature_types:
            features = [f for f in features if f.feature_type in feature_types]

        # Count by type
        type_counts = defaultdict(int)
        for f in features:
            type_counts[f.feature_type or "unknown"] += 1

        # Calculate feature density
        region_length = end - start
        density = len(features) / (region_length / 1000000) if region_length > 0 else 0

        return {
            "region": f"{chromosome}:{start}-{end}",
            "region_length_bp": region_length,
            "total_features": len(features),
            "feature_density_per_mb": round(density, 2),
            "features_by_type": dict(type_counts),
            "features": [f.to_dict() for f in features[:50]],  # Limit output
        }

    def compare_organisms(
        self,
        organisms: List[str],
        feature_type: str = "gene",
    ) -> Dict[str, Any]:
        """
        Compare feature counts across organisms.

        Args:
            organisms: List of organism names
            feature_type: Feature type to compare

        Returns:
            Comparison statistics
        """
        counts = {}
        for org in organisms:
            try:
                features = self.search_features(
                    organism=org,
                    feature_type=feature_type,
                    page_size=1,
                )
                counts[org] = len(features)
            except TripalError:
                counts[org] = 0

        return {
            "feature_type": feature_type,
            "organism_counts": counts,
            "total": sum(counts.values()),
        }

    def find_features_by_annotation(
        self,
        go_term: Optional[str] = None,
        interpro_id: Optional[str] = None,
        keyword: Optional[str] = None,
        organism: Optional[str] = None,
        max_results: int = 100,
    ) -> List[Feature]:
        """
        Find features by their annotations.

        Args:
            go_term: GO term ID (e.g., "GO:0008150")
            interpro_id: InterPro ID (e.g., "IPR000001")
            keyword: Keyword to search in descriptions
            organism: Organism to filter by
            max_results: Maximum results to return

        Returns:
            List of features with matching annotations
        """
        results = []

        # Get features to search
        search_params = {"page_size": 100}
        if organism:
            search_params["organism"] = organism

        features = self.search_features(**search_params)

        for feature in features:
            if len(results) >= max_results:
                break

            try:
                annotations = self.get_feature_annotations(feature.feature_id)

                # Check GO terms
                if go_term:
                    go_annots = annotations.get("go", [])
                    if any(a.go_id == go_term for a in go_annots):
                        results.append(feature)
                        continue

                # Check InterPro
                if interpro_id:
                    ipr_annots = annotations.get("interpro", [])
                    if any(a.ipr_id == interpro_id for a in ipr_annots):
                        results.append(feature)
                        continue

                # Check keyword
                if keyword:
                    all_annots = annotations.get("go", []) + annotations.get("kegg", [])
                    for annot in all_annots:
                        if hasattr(annot, "go_term") and keyword.lower() in annot.go_term.lower():
                            results.append(feature)
                            break
                        elif (
                            hasattr(annot, "pathway_name")
                            and keyword.lower() in annot.pathway_name.lower()
                        ):
                            results.append(feature)
                            break

            except TripalError:
                continue

        return results

    # =========================================================================
    # Additional Export Methods
    # =========================================================================

    def export_features_to_tsv(
        self,
        features: List[Feature],
        include_annotations: bool = False,
    ) -> str:
        """
        Export features to TSV format.

        Args:
            features: List of features to export
            include_annotations: Whether to include annotation columns

        Returns:
            TSV formatted string
        """
        headers = [
            "feature_id",
            "name",
            "type",
            "organism",
            "chromosome",
            "start",
            "end",
            "strand",
            "length",
        ]
        if include_annotations:
            headers.extend(["go_terms", "interpro_ids"])

        lines = ["\t".join(headers)]

        for feature in features:
            row = [
                feature.feature_id,
                feature.name or "",
                feature.feature_type or "",
                feature.organism or "",
                feature.srcfeature or "",
                str(feature.fmin + 1 if feature.fmin is not None else ""),
                str(feature.fmax or ""),
                "+" if feature.strand == 1 else "-" if feature.strand == -1 else "",
                str(feature.seqlen or ""),
            ]

            if include_annotations:
                try:
                    annotations = self.get_feature_annotations(feature.feature_id)
                    go_terms = ",".join(a.go_id for a in annotations.get("go", []))
                    ipr_ids = ",".join(a.ipr_id for a in annotations.get("interpro", []))
                    row.extend([go_terms, ipr_ids])
                except TripalError:
                    row.extend(["", ""])

            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_organisms_to_tsv(
        self,
        organisms: List[Organism],
    ) -> str:
        """
        Export organisms to TSV format.

        Args:
            organisms: List of organisms to export

        Returns:
            TSV formatted string
        """
        headers = [
            "organism_id",
            "genus",
            "species",
            "common_name",
            "abbreviation",
            "infraspecific_name",
            "type",
        ]
        lines = ["\t".join(headers)]

        for org in organisms:
            row = [
                org.organism_id,
                org.genus,
                org.species,
                org.common_name or "",
                org.abbreviation or "",
                org.infraspecific_name or "",
                org.type or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_batch_result_to_json(
        self,
        result: BatchResult,
        include_items: bool = True,
    ) -> str:
        """
        Export batch result to JSON format.

        Args:
            result: BatchResult object
            include_items: Whether to include individual items

        Returns:
            JSON formatted string
        """
        data = result.to_dict()
        if include_items:
            data["successful_items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
            data["failed_items"] = result.failed
        return json.dumps(data, indent=2, default=str)

    def export_markers_to_tsv(
        self,
        markers: List[Marker],
    ) -> str:
        """
        Export markers to TSV format.

        Args:
            markers: List of markers to export

        Returns:
            TSV formatted string
        """
        headers = ["marker_id", "name", "type", "organism", "chromosome", "position"]
        lines = ["\t".join(headers)]

        for marker in markers:
            row = [
                marker.marker_id,
                marker.name,
                marker.marker_type or "",
                marker.organism or "",
                marker.chromosome or "",
                str(marker.position or ""),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_qtls_to_tsv(
        self,
        qtls: List[QTL],
    ) -> str:
        """
        Export QTLs to TSV format.

        Args:
            qtls: List of QTLs to export

        Returns:
            TSV formatted string
        """
        headers = [
            "qtl_id",
            "name",
            "trait",
            "organism",
            "chromosome",
            "start",
            "end",
            "peak",
            "lod_score",
            "flanking_markers",
            "publication",
        ]
        lines = ["\t".join(headers)]

        for qtl in qtls:
            row = [
                qtl.qtl_id,
                qtl.name,
                qtl.trait or "",
                qtl.organism or "",
                qtl.chromosome or "",
                str(qtl.start or ""),
                str(qtl.end or ""),
                str(qtl.peak or ""),
                str(qtl.lod_score or ""),
                ",".join(qtl.flanking_markers),
                qtl.publication or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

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

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed Tripal client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_cottongen_client(**kwargs) -> TripalClient:
    """Get a pre-configured CottonGen client."""
    return TripalClient(TripalServer.COTTONGEN, **kwargs)


def get_gdr_client(**kwargs) -> TripalClient:
    """Get a pre-configured GDR (Genome Database for Rosaceae) client."""
    return TripalClient(TripalServer.GDR, **kwargs)


def get_citrusgdb_client(**kwargs) -> TripalClient:
    """Get a pre-configured CitrusGDB client."""
    return TripalClient(TripalServer.CITRUSGDB, **kwargs)


def get_treegenes_client(**kwargs) -> TripalClient:
    """Get a pre-configured TreeGenes client."""
    return TripalClient(TripalServer.TREEGENES, **kwargs)


def get_cucurbitgdb_client(**kwargs) -> TripalClient:
    """Get a pre-configured CucurbitGDB client."""
    return TripalClient(TripalServer.CUCURBITGDB, **kwargs)


def get_vacciniumgdb_client(**kwargs) -> TripalClient:
    """Get a pre-configured VacciniumGDB client."""
    return TripalClient(TripalServer.VACCINIUMGDB, **kwargs)


def create_custom_tripal_client(
    base_url: str, name: str = "Custom Tripal", web_services_path: str = "/web-services", **kwargs
) -> TripalClient:
    """
    Create a client for a custom Tripal server.

    Args:
        base_url: Base URL of the Tripal server (e.g., "https://example.org")
        name: Name for the server
        web_services_path: Path to web services (default: "/web-services")
        **kwargs: Additional arguments passed to TripalClient

    Returns:
        Configured TripalClient instance
    """
    config = TripalConfig(
        server=TripalServer.CUSTOM,
        base_url=base_url,
        name=name,
        web_services_path=web_services_path,
    )
    return TripalClient(TripalServer.CUSTOM, config=config, **kwargs)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Tripal Client - Comprehensive Test")
    print("=" * 70)

    # Test with CottonGen
    print("\nTesting CottonGen...")
    with get_cottongen_client() as client:
        # Test connectivity
        print("\n1. Testing connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available")

        # Test content types
        print("\n2. Getting available content types...")
        try:
            content_types = client.get_content_types()
            print(f"   Found {len(content_types)} content types:")
            for ct in content_types[:5]:
                print(f"   - {ct.label}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test organism listing
        print("\n3. Listing organisms...")
        try:
            organisms = client.list_organisms()
            print(f"   Found {len(organisms)} organisms:")
            for org in organisms[:5]:
                print(f"   - {org.display_name}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test feature search
        print("\n4. Searching for features...")
        try:
            features = client.search_features(
                feature_type="gene",
                page_size=5,
            )
            print(f"   Found {len(features)} features:")
            for f in features[:5]:
                print(f"   - {f.display_name} ({f.feature_type})")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test database summary
        print("\n5. Getting database summary...")
        try:
            summary = client.get_database_summary()
            print(f"   Server: {summary.get('server')}")
            print(f"   Content types: {summary.get('content_types')}")
            print(f"   Organisms: {summary.get('organism_count')}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test region search
        print("\n6. Searching features in region...")
        try:
            region_features = client.get_features_in_region(
                chromosome="A01",
                start=1,
                end=1000000,
                page_size=5,
            )
            print(f"   Found {len(region_features)} features in region")
            for f in region_features[:3]:
                print(f"   - {f.display_name} at {f.location}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test publication search
        print("\n7. Searching publications...")
        try:
            pubs = client.search_publications(page_size=5)
            print(f"   Found {len(pubs)} publications")
            for pub in pubs[:3]:
                print(f"   - {pub.title[:50]}...")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test stock search
        print("\n8. Searching stocks/germplasm...")
        try:
            stocks = client.search_stocks(page_size=5)
            print(f"   Found {len(stocks)} stocks")
            for stock in stocks[:3]:
                print(f"   - {stock.name or stock.uniquename}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test marker search
        print("\n9. Searching markers...")
        try:
            markers = client.search_markers(page_size=5)
            print(f"   Found {len(markers)} markers")
            for marker in markers[:3]:
                print(f"   - {marker.name} ({marker.marker_type})")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test QTL search
        print("\n10. Searching QTLs...")
        try:
            qtls = client.search_qtls(page_size=5)
            print(f"   Found {len(qtls)} QTLs")
            for qtl in qtls[:3]:
                print(f"   - {qtl.name}: {qtl.trait}")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test GFF export
        print("\n11. Testing GFF export...")
        try:
            features = client.search_features(feature_type="gene", page_size=3)
            if features:
                gff = client.export_features_to_gff(features)
                lines = gff.split("\n")
                print(f"   Generated {len(lines)} GFF lines")
        except TripalError as e:
            print(f"   Error: {e}")

        # Test analysis search
        print("\n12. Searching analyses...")
        try:
            analyses = client.search_analyses(page_size=5)
            print(f"   Found {len(analyses)} analyses")
            for analysis in analyses[:3]:
                print(f"   - {analysis.name}")
        except TripalError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Comprehensive test complete!")
    print("=" * 70)
