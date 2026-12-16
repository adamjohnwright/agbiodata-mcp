"""
Bio-Analytic Resource (BAR) REST API Client.

This module provides a client for querying the Bio-Analytic Resource (BAR)
at the University of Toronto, which provides Arabidopsis and other plant data.

Supported features:
- Gene expression data via eFP (electronic Fluorescent Pictograph)
- Protein-protein interaction data via AIV (Arabidopsis Interactions Viewer)
- Subcellular localization predictions via SUBA (SUBcellular localization database for Arabidopsis)
- Gene annotations and information
- PSICQUIC molecular interaction queries

API Base URL: https://bar.utoronto.ca
Documentation: http://bar.utoronto.ca/webservices/

Supported species:
- Arabidopsis thaliana (primary)
- Other plant species via eFP browsers (tomato, maize, rice, etc.)

Features:
- Rate limiting (configurable, default 5 req/sec)
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Comprehensive error handling
- JSON response parsing

Example usage:
    # Create client
    client = BARClient()

    # Get gene expression data
    expression = client.get_expression_data("AT3G24650")

    # Get protein interactions
    interactions = client.get_protein_interactions(["AT1G01010", "AT1G01020"])

    # Get subcellular localization
    localization = client.get_subcellular_localization(["AT1G01010"])

    # Get gene annotation
    annotation = client.get_gene_annotation("AT1G01010")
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
from typing import Any, Dict, List, Optional, Set, Tuple, Union
from urllib.parse import quote, urlencode

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Constants
# =============================================================================

BAR_BASE_URL = "https://bar.utoronto.ca"

# eFP data sources available for different species/experiments
EFP_DATASOURCES = {
    "arabidopsis": {
        "developmental": "Developmental_Map",
        "abiotic_stress": "Abiotic_Stress",
        "biotic_stress": "Biotic_Stress",
        "chemical": "Chemical",
        "hormone": "Hormone",
        "light": "Light_Series",
        "tissue": "Tissue_Specific",
        "seed": "Seed",
        "root": "Root",
        "guard_cell": "Guard_Cell",
        "pollen": "Pollen",
    },
    "maize": {
        "developmental": "Developmental_Atlas",
    },
    "tomato": {
        "developmental": "Developmental_Map",
    },
    "rice": {
        "developmental": "Developmental_Map",
    },
    "soybean": {
        "developmental": "Developmental_Map",
    },
}

# Subcellular compartments tracked by SUBA
SUBCELLULAR_COMPARTMENTS = [
    "cytosol",
    "endoplasmic reticulum",
    "extracellular",
    "golgi",
    "mitochondrion",
    "nucleus",
    "peroxisome",
    "plasma membrane",
    "plastid",
    "vacuole",
]

# Interaction types
INTERACTION_TYPES = {
    "predicted": "predicted",
    "confirmed": "confirmed",
    "protein_dna": "protein_dna",
}


# Arabidopsis chromosome names
ARABIDOPSIS_CHROMOSOMES = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5", "ChrM", "ChrC"]


# Important Arabidopsis gene families for analysis
ARABIDOPSIS_GENE_FAMILIES = {
    "transcription_factors": {
        "NAC": "NAC domain transcription factors",
        "MYB": "MYB transcription factors",
        "WRKY": "WRKY transcription factors",
        "bHLH": "Basic helix-loop-helix transcription factors",
        "ERF": "Ethylene response factors",
        "DREB": "Dehydration-responsive element binding factors",
        "bZIP": "Basic leucine zipper transcription factors",
        "AP2": "AP2 domain transcription factors",
        "HD-ZIP": "Homeodomain-leucine zipper",
        "GATA": "GATA transcription factors",
    },
    "hormone_signaling": {
        "AUX": "Auxin signaling genes",
        "GA": "Gibberellin signaling genes",
        "ABA": "Abscisic acid signaling genes",
        "ETH": "Ethylene signaling genes",
        "JA": "Jasmonic acid signaling genes",
        "SA": "Salicylic acid signaling genes",
        "CK": "Cytokinin signaling genes",
        "BR": "Brassinosteroid signaling genes",
    },
    "stress_response": {
        "HSP": "Heat shock proteins",
        "LEA": "Late embryogenesis abundant proteins",
        "ROS": "Reactive oxygen species related",
        "DREB": "Drought response element binding",
        "CBF": "C-repeat binding factors",
        "COR": "Cold-regulated genes",
        "RD": "Responsive to desiccation",
        "RAB": "RAB/Rab GTPases",
    },
    "development": {
        "MADS": "MADS-box transcription factors",
        "SBP": "SQUAMOSA-promoter binding proteins",
        "LFY": "LEAFY-related genes",
        "AG": "AGAMOUS-like genes",
        "AP1": "APETALA1-like genes",
        "FLC": "FLOWERING LOCUS C related",
        "FT": "FLOWERING LOCUS T related",
    },
}


# GO term categories for Arabidopsis analysis
ARABIDOPSIS_GO_CATEGORIES = {
    "stress_response": [
        "GO:0009651",  # response to salt stress
        "GO:0009408",  # response to heat
        "GO:0009409",  # response to cold
        "GO:0006950",  # response to stress
        "GO:0009414",  # response to water deprivation
        "GO:0006970",  # response to osmotic stress
        "GO:0009615",  # response to virus
        "GO:0042742",  # defense response to bacterium
    ],
    "hormone_signaling": [
        "GO:0009733",  # response to auxin
        "GO:0009739",  # response to gibberellin
        "GO:0009737",  # response to abscisic acid
        "GO:0009723",  # response to ethylene
        "GO:0009753",  # response to jasmonic acid
        "GO:0009751",  # response to salicylic acid
        "GO:0009735",  # response to cytokinin
        "GO:0009741",  # response to brassinosteroid
    ],
    "development": [
        "GO:0048366",  # leaf development
        "GO:0009908",  # flower development
        "GO:0009845",  # seed germination
        "GO:0048767",  # root development
        "GO:0009860",  # pollen tube growth
        "GO:0010154",  # fruit development
    ],
    "metabolism": [
        "GO:0015979",  # photosynthesis
        "GO:0006629",  # lipid metabolic process
        "GO:0006807",  # nitrogen compound metabolic process
        "GO:0019748",  # secondary metabolic process
    ],
}


# Known Arabidopsis stress-responsive pathways
STRESS_PATHWAYS = {
    "drought": {
        "key_genes": ["DREB2A", "RD29A", "RD29B", "NCED3", "ABF2"],
        "go_terms": ["GO:0009414", "GO:0006970"],
        "regulators": ["ABA", "DREB", "bZIP"],
    },
    "salt": {
        "key_genes": ["SOS1", "SOS2", "SOS3", "NHX1", "HKT1"],
        "go_terms": ["GO:0009651", "GO:0006970"],
        "regulators": ["ABA", "MAPK"],
    },
    "cold": {
        "key_genes": ["CBF1", "CBF2", "CBF3", "COR15A", "COR47"],
        "go_terms": ["GO:0009409", "GO:0009631"],
        "regulators": ["ICE1", "CBF", "DREB"],
    },
    "heat": {
        "key_genes": ["HSP70", "HSP90", "HSP101", "HSFA1", "HSFA2"],
        "go_terms": ["GO:0009408", "GO:0006457"],
        "regulators": ["HSFA", "DREB2A"],
    },
    "pathogen": {
        "key_genes": ["PR1", "PR2", "PR5", "NPR1", "PAD4"],
        "go_terms": ["GO:0042742", "GO:0009615"],
        "regulators": ["SA", "JA", "NPR1", "WRKY"],
    },
}


# Important Arabidopsis developmental stages
DEVELOPMENTAL_STAGES = [
    "germination",
    "seedling",
    "rosette",
    "bolting",
    "flowering",
    "silique",
    "seed",
    "senescence",
]


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class BARConfig:
    """Configuration for BAR REST API client."""

    base_url: str = BAR_BASE_URL
    rate_limit: float = 5.0  # requests per second (conservative for shared resource)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    psicquic_port: int = 9090  # PSICQUIC service port


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class ExpressionValue:
    """Gene expression value from eFP."""

    sample_name: str
    expression_level: float
    standard_deviation: Optional[float] = None
    replicate_count: Optional[int] = None
    tissue: Optional[str] = None
    treatment: Optional[str] = None
    developmental_stage: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sample_name": self.sample_name,
            "expression_level": self.expression_level,
            "standard_deviation": self.standard_deviation,
            "replicate_count": self.replicate_count,
            "tissue": self.tissue,
            "treatment": self.treatment,
            "developmental_stage": self.developmental_stage,
        }


@dataclass
class ExpressionProfile:
    """Gene expression profile from eFP."""

    gene_id: str
    datasource: str
    species: str = "arabidopsis"
    expression_values: List[ExpressionValue] = field(default_factory=list)
    max_expression: Optional[float] = None
    min_expression: Optional[float] = None
    mean_expression: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "datasource": self.datasource,
            "species": self.species,
            "expression_values": [v.to_dict() for v in self.expression_values],
            "max_expression": self.max_expression,
            "min_expression": self.min_expression,
            "mean_expression": self.mean_expression,
        }

    def calculate_statistics(self):
        """Calculate expression statistics."""
        if self.expression_values:
            values = [v.expression_level for v in self.expression_values]
            self.max_expression = max(values)
            self.min_expression = min(values)
            self.mean_expression = sum(values) / len(values)


@dataclass
class ProteinInteraction:
    """Protein-protein interaction record."""

    source_gene: str
    target_gene: str
    interaction_type: str  # confirmed, predicted
    confidence_score: Optional[float] = None
    detection_method: Optional[str] = None
    publication_id: Optional[str] = None
    source_database: Optional[str] = None
    correlation_coefficient: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_gene": self.source_gene,
            "target_gene": self.target_gene,
            "interaction_type": self.interaction_type,
            "confidence_score": self.confidence_score,
            "detection_method": self.detection_method,
            "publication_id": self.publication_id,
            "source_database": self.source_database,
            "correlation_coefficient": self.correlation_coefficient,
        }


@dataclass
class SubcellularLocalization:
    """Subcellular localization data from SUBA."""

    gene_id: str
    localizations: Dict[str, float] = field(default_factory=dict)
    primary_localization: Optional[str] = None
    includes_predicted: bool = False
    includes_experimental: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "localizations": self.localizations,
            "primary_localization": self.primary_localization,
            "includes_predicted": self.includes_predicted,
            "includes_experimental": self.includes_experimental,
        }

    def get_primary_localization(self) -> Optional[str]:
        """Get the compartment with highest localization score."""
        if not self.localizations:
            return None
        return max(self.localizations.items(), key=lambda x: x[1])[0]


@dataclass
class GeneAnnotation:
    """Gene annotation from BAR."""

    gene_id: str
    symbol: Optional[str] = None
    full_name: Optional[str] = None
    description: Optional[str] = None
    aliases: List[str] = field(default_factory=list)
    chromosome: Optional[str] = None
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    strand: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "full_name": self.full_name,
            "description": self.description,
            "aliases": self.aliases,
            "chromosome": self.chromosome,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "strand": self.strand,
        }


@dataclass
class InteractionNetwork:
    """Network of protein interactions."""

    query_genes: List[str]
    interactions: List[ProteinInteraction] = field(default_factory=list)
    nodes: List[str] = field(default_factory=list)
    total_interactions: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "query_genes": self.query_genes,
            "interactions": [i.to_dict() for i in self.interactions],
            "nodes": self.nodes,
            "total_interactions": self.total_interactions,
        }

    def get_interaction_partners(self, gene_id: str) -> List[str]:
        """Get all interaction partners for a specific gene."""
        partners = set()
        for interaction in self.interactions:
            if interaction.source_gene.upper() == gene_id.upper():
                partners.add(interaction.target_gene)
            elif interaction.target_gene.upper() == gene_id.upper():
                partners.add(interaction.source_gene)
        return list(partners)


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
class ExpressionComparison:
    """Comparison of expression profiles between genes or conditions."""

    gene1: str
    gene2: str
    datasource: str
    correlation: Optional[float] = None
    shared_samples: int = 0
    expression_ratio: Optional[float] = None
    coexpressed: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene1": self.gene1,
            "gene2": self.gene2,
            "datasource": self.datasource,
            "correlation": self.correlation,
            "shared_samples": self.shared_samples,
            "expression_ratio": self.expression_ratio,
            "coexpressed": self.coexpressed,
        }


@dataclass
class StressResponseProfile:
    """Stress response expression profile for a gene."""

    gene_id: str
    stress_type: str
    control_expression: Optional[float] = None
    stress_expression: Optional[float] = None
    fold_change: Optional[float] = None
    time_points: Dict[str, float] = field(default_factory=dict)
    is_responsive: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "stress_type": self.stress_type,
            "control_expression": self.control_expression,
            "stress_expression": self.stress_expression,
            "fold_change": self.fold_change,
            "time_points": self.time_points,
            "is_responsive": self.is_responsive,
        }


@dataclass
class HormoneResponseProfile:
    """Hormone response profile for a gene."""

    gene_id: str
    hormone: str
    control_expression: Optional[float] = None
    treated_expression: Optional[float] = None
    fold_change: Optional[float] = None
    time_course: Dict[str, float] = field(default_factory=dict)
    is_responsive: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "hormone": self.hormone,
            "control_expression": self.control_expression,
            "treated_expression": self.treated_expression,
            "fold_change": self.fold_change,
            "time_course": self.time_course,
            "is_responsive": self.is_responsive,
        }


@dataclass
class DevelopmentalProfile:
    """Developmental expression profile for a gene."""

    gene_id: str
    stage_expression: Dict[str, float] = field(default_factory=dict)
    max_expression_stage: Optional[str] = None
    min_expression_stage: Optional[str] = None
    is_stage_specific: bool = False
    specificity_index: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "stage_expression": self.stage_expression,
            "max_expression_stage": self.max_expression_stage,
            "min_expression_stage": self.min_expression_stage,
            "is_stage_specific": self.is_stage_specific,
            "specificity_index": self.specificity_index,
        }


@dataclass
class LocalizationComparison:
    """Comparison of subcellular localization between genes."""

    gene1: str
    gene2: str
    shared_compartments: List[str] = field(default_factory=list)
    primary_loc1: Optional[str] = None
    primary_loc2: Optional[str] = None
    colocalized: bool = False
    similarity_score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene1": self.gene1,
            "gene2": self.gene2,
            "shared_compartments": self.shared_compartments,
            "primary_loc1": self.primary_loc1,
            "primary_loc2": self.primary_loc2,
            "colocalized": self.colocalized,
            "similarity_score": self.similarity_score,
        }


@dataclass
class GOEnrichmentResult:
    """GO enrichment analysis result."""

    go_id: str
    term_name: str
    ontology: str  # BP, MF, CC
    p_value: float
    fdr: Optional[float] = None
    fold_enrichment: Optional[float] = None
    gene_count: int = 0
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "ontology": self.ontology,
            "p_value": self.p_value,
            "fdr": self.fdr,
            "fold_enrichment": self.fold_enrichment,
            "gene_count": self.gene_count,
            "genes": self.genes,
        }


@dataclass
class GeneFamilyInfo:
    """Information about a gene family."""

    family_id: str
    family_name: str
    family_type: Optional[str] = None  # transcription_factor, kinase, etc.
    members: List[str] = field(default_factory=list)
    description: Optional[str] = None
    member_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "family_id": self.family_id,
            "family_name": self.family_name,
            "family_type": self.family_type,
            "members": self.members,
            "description": self.description,
            "member_count": self.member_count,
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
class GeneSetAnalysis:
    """Analysis results for a set of genes."""

    gene_ids: List[str]
    total_genes: int = 0
    valid_genes: int = 0
    expression_summary: Dict[str, Any] = field(default_factory=dict)
    localization_summary: Dict[str, int] = field(default_factory=dict)
    go_enrichment: List[GOEnrichmentResult] = field(default_factory=list)
    interaction_summary: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_ids": self.gene_ids,
            "total_genes": self.total_genes,
            "valid_genes": self.valid_genes,
            "expression_summary": self.expression_summary,
            "localization_summary": self.localization_summary,
            "go_enrichment": [g.to_dict() for g in self.go_enrichment],
            "interaction_summary": self.interaction_summary,
        }


# =============================================================================
# Exceptions
# =============================================================================


class BARError(Exception):
    """Base exception for BAR client errors."""

    pass


class BARConnectionError(BARError):
    """Connection error to BAR servers."""

    pass


class BARQueryError(BARError):
    """Query execution error."""

    pass


class BARRateLimitError(BARError):
    """Rate limit exceeded."""

    pass


class BARNotFoundError(BARError):
    """Resource not found."""

    pass


class BARValidationError(BARError):
    """Input validation error."""

    pass


# =============================================================================
# Rate Limiter and Cache
# =============================================================================


class RateLimiter:
    """Thread-safe rate limiter."""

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

    def update_rate(self, requests_per_second: float):
        """Update the rate limit."""
        with self.lock:
            self.min_interval = 1.0 / requests_per_second


class ResponseCache:
    """Simple in-memory cache for API responses with TTL."""

    def __init__(self, ttl: int = 600):
        self.ttl = ttl
        self.cache: Dict[str, Tuple[Any, datetime]] = {}
        self.lock = Lock()

    def make_key(self, *args, **kwargs) -> str:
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

    def remove_expired(self):
        """Remove expired entries from cache."""
        with self.lock:
            now = datetime.now()
            expired_keys = [
                k for k, (_, ts) in self.cache.items() if now - ts >= timedelta(seconds=self.ttl)
            ]
            for k in expired_keys:
                del self.cache[k]

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


# =============================================================================
# BAR REST API Client
# =============================================================================


class BARClient:
    """
    Bio-Analytic Resource (BAR) REST API client.

    Provides access to the BAR database for Arabidopsis and other plant data,
    including gene expression, protein interactions, and subcellular localization.

    Features:
    - Rate limiting (configurable)
    - Response caching with TTL
    - Automatic retries with exponential backoff
    - Comprehensive error handling

    Example usage:
        # Basic usage
        client = BARClient()

        # Get gene expression data
        expression = client.get_expression_data("AT3G24650")

        # Get protein interactions
        interactions = client.get_protein_interactions(["AT1G01010"])

        # Get subcellular localization
        localization = client.get_subcellular_localization(["AT1G01010"])

        # Using context manager
        with BARClient() as client:
            data = client.get_gene_annotation("AT1G01010")
    """

    def __init__(
        self,
        config: Optional[BARConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize BAR REST API client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or BARConfig()

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=["GET", "POST"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "User-Agent": "AgBioData-MCP-BARClient/1.0",
                "Accept": "application/json",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized BAR client (rate limit: {self.config.rate_limit} req/sec)")

    def _validate_agi(self, gene_id: str) -> bool:
        """
        Validate an Arabidopsis Gene Identifier (AGI).

        AGI format: AT[1-5CM]G[0-9]{5}

        Args:
            gene_id: Gene identifier to validate

        Returns:
            True if valid AGI format
        """
        import re

        pattern = r"^AT[1-5CM]G\d{5}$"
        return bool(re.match(pattern, gene_id.upper()))

    def _normalize_agi(self, gene_id: str) -> str:
        """
        Normalize an AGI to uppercase format.

        Args:
            gene_id: Gene identifier

        Returns:
            Normalized gene ID in uppercase
        """
        return gene_id.upper().strip()

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
        accept: str = "application/json",
        base_url: Optional[str] = None,
    ) -> Union[Dict[str, Any], List[Any], str]:
        """
        Make an HTTP request to the BAR REST API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method
            data: Request body for POST requests
            accept: Accept header value
            base_url: Override base URL

        Returns:
            Parsed JSON response or raw text

        Raises:
            BARConnectionError: On connection failure
            BARQueryError: On query error
            BARNotFoundError: When resource not found
            BARRateLimitError: When rate limited
        """
        url = f"{base_url or self.config.base_url}/{endpoint}"

        # Check cache for GET requests with JSON response
        cache_key = None
        if self.cache and method == "GET" and accept == "application/json":
            cache_key = self.cache.make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            headers = {"Accept": accept}
            if method == "POST" and data:
                headers["Content-Type"] = "application/json"

            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    headers=headers,
                    timeout=self.config.timeout,
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    headers=headers,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise BARNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise BARRateLimitError(f"Rate limit exceeded. Retry after {retry_after} seconds.")
            elif response.status_code == 400:
                error_msg = response.text[:500] if response.text else "Bad request"
                raise BARQueryError(f"Bad request: {error_msg}")

            response.raise_for_status()

            # Parse response based on content type
            if accept == "application/json" or "json" in response.headers.get("Content-Type", ""):
                try:
                    result = response.json()
                except json.JSONDecodeError:
                    # Some BAR endpoints return text even with JSON accept
                    result = response.text
            else:
                result = response.text

            # Cache successful JSON responses
            if self.cache and cache_key and isinstance(result, (dict, list)):
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise BARConnectionError(f"Failed to connect to BAR: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise BARConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise BARQueryError(f"HTTP error: {e}")

    # =========================================================================
    # Gene Expression (eFP) Methods
    # =========================================================================

    def get_expression_data(
        self,
        gene_id: str,
        datasource: str = "developmental",
        species: str = "arabidopsis",
    ) -> ExpressionProfile:
        """
        Get gene expression data from eFP Browser.

        Args:
            gene_id: Gene identifier (AGI for Arabidopsis)
            datasource: Data source/experiment type (e.g., "developmental", "abiotic_stress")
            species: Species name (default: "arabidopsis")

        Returns:
            ExpressionProfile with expression values

        Raises:
            BARNotFoundError: If gene not found
            BARValidationError: If invalid gene ID format
        """
        gene_id = self._normalize_agi(gene_id)

        if species == "arabidopsis" and not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid Arabidopsis gene ID format: {gene_id}")

        logger.debug(f"Fetching expression data for {gene_id} from {datasource}")

        # Map datasource name to actual datasource identifier
        datasource_map = EFP_DATASOURCES.get(species, {})
        actual_datasource = datasource_map.get(datasource, datasource)

        # Try the webservice endpoint for expression signals
        try:
            params = {
                "agi": gene_id,
                "datasource": actual_datasource,
            }
            result = self._make_request(
                "webservices/agiToSignal.php",
                params=params,
            )

            profile = ExpressionProfile(
                gene_id=gene_id,
                datasource=datasource,
                species=species,
            )

            # Parse expression values from response
            if isinstance(result, dict):
                for sample_name, data in result.items():
                    if sample_name == "wasSuccessful":
                        continue
                    if isinstance(data, dict):
                        exp_value = ExpressionValue(
                            sample_name=sample_name,
                            expression_level=float(data.get("expression", data.get("value", 0))),
                            standard_deviation=(
                                float(data.get("stddev", 0)) if data.get("stddev") else None
                            ),
                            tissue=data.get("tissue"),
                            treatment=data.get("treatment"),
                        )
                        profile.expression_values.append(exp_value)
                    elif isinstance(data, (int, float)):
                        exp_value = ExpressionValue(
                            sample_name=sample_name,
                            expression_level=float(data),
                        )
                        profile.expression_values.append(exp_value)
            elif isinstance(result, list):
                for item in result:
                    if isinstance(item, dict):
                        exp_value = ExpressionValue(
                            sample_name=item.get("sample", item.get("name", "unknown")),
                            expression_level=float(item.get("expression", item.get("value", 0))),
                            standard_deviation=(
                                float(item.get("stddev", 0)) if item.get("stddev") else None
                            ),
                        )
                        profile.expression_values.append(exp_value)

            profile.calculate_statistics()
            return profile

        except BARNotFoundError:
            raise BARNotFoundError(f"No expression data found for gene {gene_id}")

    def get_expression_samples(
        self,
        gene_id: str,
        species: str = "arabidopsis",
    ) -> List[str]:
        """
        Get available expression samples/experiments for a gene.

        Args:
            gene_id: Gene identifier
            species: Species name

        Returns:
            List of available sample/experiment names
        """
        datasources = EFP_DATASOURCES.get(species, {})
        return list(datasources.keys())

    def compare_expression(
        self,
        gene_ids: List[str],
        datasource: str = "developmental",
        species: str = "arabidopsis",
    ) -> Dict[str, ExpressionProfile]:
        """
        Compare expression profiles for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            datasource: Data source/experiment type
            species: Species name

        Returns:
            Dict mapping gene ID to ExpressionProfile
        """
        profiles = {}
        for gene_id in gene_ids:
            try:
                profile = self.get_expression_data(gene_id, datasource, species)
                profiles[gene_id] = profile
            except BARError as e:
                logger.warning(f"Could not get expression for {gene_id}: {e}")
                profiles[gene_id] = None
        return profiles

    # =========================================================================
    # Protein Interaction Methods
    # =========================================================================

    def get_protein_interactions(
        self,
        gene_ids: List[str],
        include_predicted: bool = True,
        include_confirmed: bool = True,
    ) -> InteractionNetwork:
        """
        Get protein-protein interactions for genes.

        Args:
            gene_ids: List of gene identifiers (AGIs)
            include_predicted: Include predicted interactions
            include_confirmed: Include confirmed/experimental interactions

        Returns:
            InteractionNetwork with interactions

        Raises:
            BARValidationError: If no valid gene IDs provided
        """
        # Normalize and validate gene IDs
        normalized_ids = []
        for gene_id in gene_ids:
            normalized = self._normalize_agi(gene_id)
            if self._validate_agi(normalized):
                normalized_ids.append(normalized)
            else:
                logger.warning(f"Skipping invalid gene ID: {gene_id}")

        if not normalized_ids:
            raise BARValidationError("No valid gene IDs provided")

        logger.debug(f"Fetching protein interactions for {len(normalized_ids)} genes")

        network = InteractionNetwork(query_genes=normalized_ids)
        all_nodes = set(normalized_ids)

        # Try the interactions webservice
        try:
            params = {
                "request": json.dumps({"agi_ids": normalized_ids}),
            }
            result = self._make_request(
                "webservices/aiv/get_interactions.php",
                params=params,
            )

            if isinstance(result, dict):
                for query_gene, interactions_data in result.items():
                    if not isinstance(interactions_data, list):
                        continue
                    for interaction in interactions_data:
                        if isinstance(interaction, dict):
                            target = interaction.get("interactor", interaction.get("target", ""))
                            if target:
                                all_nodes.add(target.upper())
                                ppi = ProteinInteraction(
                                    source_gene=query_gene.upper(),
                                    target_gene=target.upper(),
                                    interaction_type=interaction.get("type", "unknown"),
                                    confidence_score=(
                                        float(interaction.get("score", 0))
                                        if interaction.get("score")
                                        else None
                                    ),
                                    correlation_coefficient=(
                                        float(interaction.get("correlation", 0))
                                        if interaction.get("correlation")
                                        else None
                                    ),
                                    source_database=interaction.get("source"),
                                    publication_id=interaction.get("pubmed"),
                                )
                                network.interactions.append(ppi)

        except BARError as e:
            logger.warning(f"Could not fetch from AIV webservice: {e}")

        # Also try PSICQUIC for additional interactions
        if include_confirmed:
            for gene_id in normalized_ids:
                try:
                    psicquic_interactions = self._get_psicquic_interactions(gene_id)
                    for interaction in psicquic_interactions:
                        # Avoid duplicates
                        existing = False
                        for existing_int in network.interactions:
                            if (
                                existing_int.source_gene == interaction.source_gene
                                and existing_int.target_gene == interaction.target_gene
                            ):
                                existing = True
                                break
                        if not existing:
                            network.interactions.append(interaction)
                            all_nodes.add(interaction.target_gene)
                except BARError:
                    pass  # PSICQUIC may not be available

        network.nodes = list(all_nodes)
        network.total_interactions = len(network.interactions)
        return network

    def _get_psicquic_interactions(self, gene_id: str) -> List[ProteinInteraction]:
        """
        Get interactions from PSICQUIC service.

        Args:
            gene_id: Gene identifier

        Returns:
            List of ProteinInteraction objects
        """
        # PSICQUIC endpoint
        psicquic_url = f"http://bar.utoronto.ca:{self.config.psicquic_port}"
        endpoint = f"psicquic/webservices/current/search/query/{gene_id}"

        try:
            result = self._make_request(
                endpoint,
                base_url=psicquic_url,
                accept="text/plain",
            )

            interactions = []
            if isinstance(result, str):
                # Parse MITAB format
                for line in result.strip().split("\n"):
                    if not line:
                        continue
                    fields = line.split("\t")
                    if len(fields) >= 2:
                        # Extract gene IDs from MITAB format
                        source = self._extract_gene_from_mitab(fields[0])
                        target = self._extract_gene_from_mitab(fields[1])
                        if source and target:
                            interaction = ProteinInteraction(
                                source_gene=source,
                                target_gene=target,
                                interaction_type="confirmed",
                                source_database="PSICQUIC",
                            )
                            if len(fields) > 8:
                                interaction.publication_id = fields[8] if fields[8] != "-" else None
                            interactions.append(interaction)
            return interactions

        except Exception as e:
            logger.debug(f"PSICQUIC query failed: {e}")
            return []

    def _extract_gene_from_mitab(self, field: str) -> Optional[str]:
        """Extract gene ID from MITAB identifier field."""
        import re

        # Look for AGI pattern
        match = re.search(r"(AT[1-5CM]G\d{5})", field.upper())
        if match:
            return match.group(1)
        return None

    def get_interaction_partners(
        self,
        gene_id: str,
        max_partners: int = 50,
    ) -> List[str]:
        """
        Get all interaction partners for a gene.

        Args:
            gene_id: Gene identifier
            max_partners: Maximum number of partners to return

        Returns:
            List of interacting gene IDs
        """
        network = self.get_protein_interactions([gene_id])
        partners = network.get_interaction_partners(gene_id)
        return partners[:max_partners]

    # =========================================================================
    # Subcellular Localization Methods
    # =========================================================================

    def get_subcellular_localization(
        self,
        gene_ids: List[str],
        include_predicted: bool = True,
    ) -> List[SubcellularLocalization]:
        """
        Get subcellular localization data from SUBA.

        Args:
            gene_ids: List of gene identifiers (AGIs)
            include_predicted: Include predicted localizations

        Returns:
            List of SubcellularLocalization objects

        Raises:
            BARValidationError: If no valid gene IDs provided
        """
        # Normalize gene IDs
        normalized_ids = [self._normalize_agi(gid) for gid in gene_ids]
        valid_ids = [gid for gid in normalized_ids if self._validate_agi(gid)]

        if not valid_ids:
            raise BARValidationError("No valid gene IDs provided")

        logger.debug(f"Fetching subcellular localization for {len(valid_ids)} genes")

        localizations = []

        # Try SUBA4 webservice
        try:
            data = {
                "AGI_IDs": valid_ids,
                "include_predicted": include_predicted,
            }
            result = self._make_request(
                "~vlau/testing_suba4.php",
                method="POST",
                data=data,
            )

            if isinstance(result, list):
                for item in result:
                    if isinstance(item, dict) and "id" in item:
                        loc = SubcellularLocalization(
                            gene_id=item.get("id", "").upper(),
                            localizations=item.get("data", {}),
                            includes_predicted=item.get("includes_predicted", "no") == "yes",
                            includes_experimental=item.get("includes_experimental", "no") == "yes",
                        )
                        loc.primary_localization = loc.get_primary_localization()
                        localizations.append(loc)
            elif isinstance(result, dict):
                # Handle single result or error
                if result.get("status") == "fail":
                    raise BARQueryError(result.get("result", "Unknown error"))
                elif "id" in result:
                    loc = SubcellularLocalization(
                        gene_id=result.get("id", "").upper(),
                        localizations=result.get("data", {}),
                        includes_predicted=result.get("includes_predicted", "no") == "yes",
                        includes_experimental=result.get("includes_experimental", "no") == "yes",
                    )
                    loc.primary_localization = loc.get_primary_localization()
                    localizations.append(loc)

        except BARError:
            # Fallback: create empty localizations for requested genes
            for gene_id in valid_ids:
                loc = SubcellularLocalization(gene_id=gene_id)
                localizations.append(loc)

        return localizations

    def get_localization_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a summary of subcellular localization for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dict with localization summary
        """
        localizations = self.get_subcellular_localization([gene_id])
        if not localizations:
            return {"gene_id": gene_id, "error": "No localization data found"}

        loc = localizations[0]
        return {
            "gene_id": loc.gene_id,
            "primary_localization": loc.primary_localization,
            "all_localizations": loc.localizations,
            "data_types": {
                "includes_predicted": loc.includes_predicted,
                "includes_experimental": loc.includes_experimental,
            },
        }

    # =========================================================================
    # Gene Annotation Methods
    # =========================================================================

    def get_gene_annotation(self, gene_id: str) -> GeneAnnotation:
        """
        Get gene annotation from BAR.

        Args:
            gene_id: Gene identifier (AGI)

        Returns:
            GeneAnnotation object

        Raises:
            BARNotFoundError: If gene not found
        """
        gene_id = self._normalize_agi(gene_id)

        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID format: {gene_id}")

        logger.debug(f"Fetching annotation for {gene_id}")

        try:
            params = {"agi": gene_id}
            result = self._make_request(
                "webservices/agiToAnnot.php",
                params=params,
            )

            annotation = GeneAnnotation(gene_id=gene_id)

            if isinstance(result, dict):
                annotation.description = result.get("annotation", result.get("description"))
                annotation.symbol = result.get("symbol", result.get("gene_name"))
                annotation.full_name = result.get("full_name")
                annotation.chromosome = result.get("chromosome")
                annotation.start_position = result.get("start")
                annotation.end_position = result.get("end")
                annotation.strand = result.get("strand")
                if result.get("aliases"):
                    annotation.aliases = result.get("aliases", [])
            elif isinstance(result, str):
                # Simple text annotation
                annotation.description = result

            return annotation

        except BARNotFoundError:
            raise BARNotFoundError(f"No annotation found for gene {gene_id}")

    def get_gene_aliases(self, gene_id: str) -> List[str]:
        """
        Get gene aliases/synonyms.

        Args:
            gene_id: Gene identifier

        Returns:
            List of gene aliases
        """
        annotation = self.get_gene_annotation(gene_id)
        return annotation.aliases

    # =========================================================================
    # Gene Search Methods
    # =========================================================================

    def search_genes(
        self,
        query: str,
        species: str = "arabidopsis",
        limit: int = 25,
    ) -> List[GeneAnnotation]:
        """
        Search for genes by keyword or description.

        Args:
            query: Search query (gene name, keyword, or description)
            species: Species to search in
            limit: Maximum number of results

        Returns:
            List of GeneAnnotation objects matching the query
        """
        logger.debug(f"Searching genes with query: {query}")

        results = []

        # Check if query is an AGI
        if self._validate_agi(query):
            try:
                annotation = self.get_gene_annotation(query)
                results.append(annotation)
            except BARNotFoundError:
                pass
            return results

        # Try ThaleMine search if available
        try:
            # ThaleMine provides InterMine-based search
            params = {
                "query": query,
                "format": "json",
            }
            # Note: This endpoint may vary based on BAR's current implementation
            result = self._make_request(
                "thalemine/service/search",
                params=params,
            )

            if isinstance(result, dict) and "results" in result:
                for item in result["results"][:limit]:
                    if isinstance(item, dict):
                        gene_id = item.get("primaryIdentifier", "")
                        if gene_id and self._validate_agi(gene_id):
                            annotation = GeneAnnotation(
                                gene_id=gene_id,
                                symbol=item.get("symbol"),
                                description=item.get("description"),
                            )
                            results.append(annotation)

        except BARError as e:
            logger.debug(f"ThaleMine search failed: {e}")

        return results[:limit]

    def search_by_function(
        self,
        function_keyword: str,
        limit: int = 25,
    ) -> List[GeneAnnotation]:
        """
        Search for genes by function keyword.

        Args:
            function_keyword: Function-related keyword
            limit: Maximum number of results

        Returns:
            List of GeneAnnotation objects
        """
        return self.search_genes(function_keyword, limit=limit)

    # =========================================================================
    # Coexpression Methods
    # =========================================================================

    def get_coexpressed_genes(
        self,
        gene_id: str,
        correlation_threshold: float = 0.7,
        limit: int = 25,
    ) -> List[Dict[str, Any]]:
        """
        Get genes coexpressed with a query gene.

        Args:
            gene_id: Gene identifier (AGI)
            correlation_threshold: Minimum Pearson correlation coefficient
            limit: Maximum number of results

        Returns:
            List of coexpression records with correlation values
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting coexpressed genes for {gene_id}")

        try:
            params = {
                "agi": gene_id,
                "threshold": correlation_threshold,
            }
            result = self._make_request(
                "webservices/get_coexpressed_genes.php",
                params=params,
            )

            coexpressed = []
            if isinstance(result, dict):
                for target_gene, data in result.items():
                    if target_gene == "wasSuccessful":
                        continue
                    if isinstance(data, dict):
                        coexpressed.append(
                            {
                                "gene_id": target_gene.upper(),
                                "correlation": float(data.get("correlation", data.get("r", 0))),
                                "p_value": (
                                    float(data.get("p_value", 0)) if data.get("p_value") else None
                                ),
                                "sample_count": data.get("samples"),
                            }
                        )
                    elif isinstance(data, (int, float)):
                        coexpressed.append(
                            {
                                "gene_id": target_gene.upper(),
                                "correlation": float(data),
                            }
                        )
            elif isinstance(result, list):
                for item in result:
                    if isinstance(item, dict):
                        coexpressed.append(
                            {
                                "gene_id": item.get("gene", item.get("agi", "")).upper(),
                                "correlation": float(item.get("correlation", item.get("r", 0))),
                                "p_value": (
                                    float(item.get("p_value", 0)) if item.get("p_value") else None
                                ),
                            }
                        )

            # Sort by correlation and limit
            coexpressed.sort(key=lambda x: abs(x.get("correlation", 0)), reverse=True)
            return coexpressed[:limit]

        except BARError:
            return []

    def get_coexpression_network(
        self,
        gene_ids: List[str],
        correlation_threshold: float = 0.7,
    ) -> Dict[str, Any]:
        """
        Build a coexpression network for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            correlation_threshold: Minimum correlation for edges

        Returns:
            Dict with nodes, edges, and network statistics
        """
        nodes = set()
        edges = []

        for gene_id in gene_ids:
            normalized = self._normalize_agi(gene_id)
            if self._validate_agi(normalized):
                nodes.add(normalized)
                coexpressed = self.get_coexpressed_genes(
                    normalized,
                    correlation_threshold=correlation_threshold,
                )
                for coexp in coexpressed:
                    target = coexp.get("gene_id", "")
                    if target:
                        nodes.add(target)
                        edges.append(
                            {
                                "source": normalized,
                                "target": target,
                                "correlation": coexp.get("correlation"),
                            }
                        )

        return {
            "query_genes": gene_ids,
            "nodes": list(nodes),
            "edges": edges,
            "node_count": len(nodes),
            "edge_count": len(edges),
        }

    # =========================================================================
    # Promoter and cis-Element Methods
    # =========================================================================

    def get_promoter_elements(
        self,
        gene_id: str,
        upstream_bp: int = 1000,
    ) -> Dict[str, Any]:
        """
        Get cis-regulatory elements in a gene's promoter.

        Args:
            gene_id: Gene identifier (AGI)
            upstream_bp: Number of base pairs upstream to analyze

        Returns:
            Dict with promoter element information
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting promoter elements for {gene_id}")

        try:
            params = {
                "agi": gene_id,
                "upstream": upstream_bp,
            }
            result = self._make_request(
                "webservices/cis_finder.php",
                params=params,
            )

            elements = []
            if isinstance(result, dict):
                for element_type, element_data in result.items():
                    if element_type in ["wasSuccessful", "error"]:
                        continue
                    if isinstance(element_data, list):
                        for elem in element_data:
                            elements.append(
                                {
                                    "type": element_type,
                                    "position": elem.get("position"),
                                    "sequence": elem.get("sequence"),
                                    "strand": elem.get("strand"),
                                    "score": elem.get("score"),
                                }
                            )
                    elif isinstance(element_data, dict):
                        elements.append(
                            {
                                "type": element_type,
                                **element_data,
                            }
                        )

            return {
                "gene_id": gene_id,
                "upstream_bp": upstream_bp,
                "elements": elements,
                "element_count": len(elements),
            }

        except BARError:
            return {"gene_id": gene_id, "elements": []}

    def search_by_cis_element(
        self,
        element_name: str,
        limit: int = 50,
    ) -> List[str]:
        """
        Search for genes containing a specific cis-element.

        Args:
            element_name: Name of the cis-element (e.g., "ABRE", "W-box")
            limit: Maximum number of genes to return

        Returns:
            List of gene IDs containing the element
        """
        logger.debug(f"Searching genes with cis-element: {element_name}")

        try:
            params = {
                "element": element_name,
                "limit": limit,
            }
            result = self._make_request(
                "webservices/cis_element_search.php",
                params=params,
            )

            genes = []
            if isinstance(result, dict) and "genes" in result:
                genes = [g.upper() for g in result["genes"] if self._validate_agi(g)]
            elif isinstance(result, list):
                genes = [g.upper() for g in result if isinstance(g, str) and self._validate_agi(g)]

            return genes[:limit]

        except BARError:
            return []

    # =========================================================================
    # GO Enrichment Methods
    # =========================================================================

    def run_go_enrichment(
        self,
        gene_ids: List[str],
        p_value_threshold: float = 0.05,
        ontology: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Run GO enrichment analysis on a gene list.

        Args:
            gene_ids: List of gene identifiers
            p_value_threshold: Significance threshold
            ontology: Filter by ontology (BP, MF, CC) or None for all

        Returns:
            Dict with enriched GO terms
        """
        # Validate and normalize gene IDs
        valid_ids = [self._normalize_agi(gid) for gid in gene_ids if self._validate_agi(gid)]

        if not valid_ids:
            raise BARValidationError("No valid gene IDs provided")

        logger.debug(f"Running GO enrichment for {len(valid_ids)} genes")

        try:
            data = {
                "genes": valid_ids,
                "pvalue": p_value_threshold,
            }
            if ontology:
                data["ontology"] = ontology

            result = self._make_request(
                "webservices/go_enrichment.php",
                method="POST",
                data=data,
            )

            enriched_terms = []
            if isinstance(result, dict):
                for go_id, term_data in result.items():
                    if go_id in ["wasSuccessful", "error"]:
                        continue
                    if isinstance(term_data, dict):
                        enriched_terms.append(
                            {
                                "go_id": go_id,
                                "term_name": term_data.get("name", term_data.get("term", "")),
                                "ontology": term_data.get("ontology", term_data.get("namespace")),
                                "p_value": float(term_data.get("pvalue", 0)),
                                "fdr": (
                                    float(term_data.get("fdr", 0)) if term_data.get("fdr") else None
                                ),
                                "gene_count": term_data.get(
                                    "count", term_data.get("genes_in_term")
                                ),
                                "genes": term_data.get("genes", []),
                            }
                        )
            elif isinstance(result, list):
                for item in result:
                    if isinstance(item, dict):
                        enriched_terms.append(
                            {
                                "go_id": item.get("go_id", item.get("id", "")),
                                "term_name": item.get("name", item.get("term", "")),
                                "ontology": item.get("ontology", item.get("namespace")),
                                "p_value": float(item.get("pvalue", item.get("p_value", 0))),
                                "fdr": float(item.get("fdr", 0)) if item.get("fdr") else None,
                                "gene_count": item.get("count"),
                                "genes": item.get("genes", []),
                            }
                        )

            # Sort by p-value
            enriched_terms.sort(key=lambda x: x.get("p_value", 1))

            return {
                "query_genes": len(valid_ids),
                "enriched_terms": enriched_terms,
                "significant_count": len(
                    [t for t in enriched_terms if t["p_value"] <= p_value_threshold]
                ),
            }

        except BARError:
            return {"query_genes": len(valid_ids), "enriched_terms": []}

    # =========================================================================
    # Tissue-Specific Expression Methods
    # =========================================================================

    def get_tissue_expression(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get tissue-specific expression for a gene.

        Args:
            gene_id: Gene identifier (AGI)

        Returns:
            Dict mapping tissue names to expression values
        """
        profile = self.get_expression_data(gene_id, datasource="tissue")

        tissue_expression = {}
        for val in profile.expression_values:
            tissue = val.tissue or val.sample_name
            if tissue:
                tissue_expression[tissue] = {
                    "expression_level": val.expression_level,
                    "std_dev": val.standard_deviation,
                }

        return {
            "gene_id": gene_id,
            "tissues": tissue_expression,
            "max_expression_tissue": (
                max(
                    tissue_expression.items(),
                    key=lambda x: x[1]["expression_level"],
                    default=(None, {}),
                )[0]
                if tissue_expression
                else None
            ),
        }

    def get_stress_responsive_expression(
        self,
        gene_id: str,
        stress_type: str = "abiotic",
    ) -> Dict[str, Any]:
        """
        Get stress-responsive expression data for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            stress_type: Type of stress ("abiotic" or "biotic")

        Returns:
            Dict with stress expression data
        """
        datasource = f"{stress_type}_stress"
        profile = self.get_expression_data(gene_id, datasource=datasource)

        stress_expression = {}
        for val in profile.expression_values:
            condition = val.treatment or val.sample_name
            if condition:
                stress_expression[condition] = {
                    "expression_level": val.expression_level,
                    "std_dev": val.standard_deviation,
                }

        return {
            "gene_id": gene_id,
            "stress_type": stress_type,
            "conditions": stress_expression,
            "max_expression": profile.max_expression,
            "min_expression": profile.min_expression,
        }

    def compare_stress_response(
        self,
        gene_ids: List[str],
        stress_type: str = "abiotic",
    ) -> Dict[str, Any]:
        """
        Compare stress response across multiple genes.

        Args:
            gene_ids: List of gene identifiers
            stress_type: Type of stress to analyze

        Returns:
            Dict with comparative stress response data
        """
        responses = {}
        for gene_id in gene_ids:
            try:
                response = self.get_stress_responsive_expression(gene_id, stress_type)
                responses[gene_id] = response
            except BARError:
                responses[gene_id] = None

        return {
            "stress_type": stress_type,
            "genes": responses,
            "genes_with_data": sum(1 for r in responses.values() if r is not None),
        }

    # =========================================================================
    # Differential Expression Methods
    # =========================================================================

    def get_differential_expression(
        self,
        gene_id: str,
        experiment: str,
    ) -> Dict[str, Any]:
        """
        Get differential expression data for a gene in an experiment.

        Args:
            gene_id: Gene identifier (AGI)
            experiment: Experiment/comparison name

        Returns:
            Dict with differential expression data
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting differential expression for {gene_id} in {experiment}")

        try:
            params = {
                "agi": gene_id,
                "experiment": experiment,
            }
            result = self._make_request(
                "webservices/differential_expression.php",
                params=params,
            )

            if isinstance(result, dict):
                return {
                    "gene_id": gene_id,
                    "experiment": experiment,
                    "log2_fold_change": result.get("log2fc", result.get("fold_change")),
                    "p_value": result.get("pvalue", result.get("p_value")),
                    "adjusted_p_value": result.get("padj", result.get("fdr")),
                    "base_mean": result.get("baseMean"),
                    "is_significant": result.get("significant", False),
                }

            return {"gene_id": gene_id, "experiment": experiment, "error": "No data found"}

        except BARError:
            return {"gene_id": gene_id, "experiment": experiment, "error": "Query failed"}

    # =========================================================================
    # Functional Network Methods
    # =========================================================================

    def get_functional_network(
        self,
        gene_ids: List[str],
        network_type: str = "combined",
    ) -> Dict[str, Any]:
        """
        Get functional association network for genes.

        Args:
            gene_ids: List of gene identifiers
            network_type: Type of network (combined, coexpression, ppi)

        Returns:
            Dict with network nodes and edges
        """
        valid_ids = [self._normalize_agi(gid) for gid in gene_ids if self._validate_agi(gid)]

        if not valid_ids:
            raise BARValidationError("No valid gene IDs provided")

        logger.debug(f"Building functional network for {len(valid_ids)} genes")

        nodes = set(valid_ids)
        edges = []

        # Add coexpression edges
        if network_type in ["combined", "coexpression"]:
            for gene_id in valid_ids:
                try:
                    coexpressed = self.get_coexpressed_genes(gene_id, limit=10)
                    for coexp in coexpressed:
                        target = coexp.get("gene_id")
                        if target:
                            nodes.add(target)
                            edges.append(
                                {
                                    "source": gene_id,
                                    "target": target,
                                    "type": "coexpression",
                                    "weight": coexp.get("correlation"),
                                }
                            )
                except BARError:
                    pass

        # Add protein-protein interaction edges
        if network_type in ["combined", "ppi"]:
            try:
                network = self.get_protein_interactions(valid_ids)
                for interaction in network.interactions:
                    nodes.add(interaction.source_gene)
                    nodes.add(interaction.target_gene)
                    edges.append(
                        {
                            "source": interaction.source_gene,
                            "target": interaction.target_gene,
                            "type": "ppi",
                            "weight": interaction.confidence_score,
                        }
                    )
            except BARError:
                pass

        return {
            "query_genes": valid_ids,
            "network_type": network_type,
            "nodes": list(nodes),
            "edges": edges,
            "node_count": len(nodes),
            "edge_count": len(edges),
        }

    # =========================================================================
    # Gene Family Methods
    # =========================================================================

    def get_gene_family(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get gene family information for a gene.

        Args:
            gene_id: Gene identifier (AGI)

        Returns:
            Dict with gene family information
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting gene family for {gene_id}")

        try:
            result = self._make_request(
                f"webservices/gene_family.php",
                params={"agi": gene_id},
            )

            if isinstance(result, dict):
                return {
                    "gene_id": gene_id,
                    "family_id": result.get("family_id", result.get("family")),
                    "family_name": result.get("family_name", result.get("name")),
                    "family_members": result.get("members", []),
                    "member_count": result.get("member_count", len(result.get("members", []))),
                }

            return {"gene_id": gene_id, "family_id": None}

        except BARError:
            return {"gene_id": gene_id, "family_id": None}

    def search_gene_families(
        self,
        query: str,
        limit: int = 25,
    ) -> List[Dict[str, Any]]:
        """
        Search for gene families by keyword.

        Args:
            query: Search query (family name or description)
            limit: Maximum results

        Returns:
            List of gene family information dicts
        """
        logger.debug(f"Searching gene families: {query}")

        try:
            params = {
                "query": query,
                "limit": limit,
            }
            result = self._make_request(
                "webservices/gene_family_search.php",
                params=params,
            )

            families = []
            if isinstance(result, list):
                for item in result:
                    if isinstance(item, dict):
                        families.append(
                            {
                                "family_id": item.get("family_id", item.get("id")),
                                "family_name": item.get("family_name", item.get("name")),
                                "description": item.get("description"),
                                "member_count": item.get("member_count", item.get("count")),
                            }
                        )
            elif isinstance(result, dict) and "families" in result:
                families = result["families"]

            return families[:limit]

        except BARError:
            return []

    # =========================================================================
    # Sequence Methods
    # =========================================================================

    def get_gene_sequence(
        self,
        gene_id: str,
        sequence_type: str = "genomic",
    ) -> Dict[str, Any]:
        """
        Get sequence for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            sequence_type: Type of sequence (genomic, cds, protein, promoter)

        Returns:
            Dict with sequence data
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting {sequence_type} sequence for {gene_id}")

        try:
            params = {
                "agi": gene_id,
                "type": sequence_type,
            }
            result = self._make_request(
                "webservices/get_sequence.php",
                params=params,
            )

            sequence = ""
            if isinstance(result, dict):
                sequence = result.get("sequence", "")
            elif isinstance(result, str):
                sequence = result

            return {
                "gene_id": gene_id,
                "sequence_type": sequence_type,
                "sequence": sequence,
                "length": len(sequence),
            }

        except BARError:
            return {"gene_id": gene_id, "sequence": ""}

    def get_promoter_sequence(
        self,
        gene_id: str,
        upstream_bp: int = 1000,
    ) -> Dict[str, Any]:
        """
        Get promoter sequence for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            upstream_bp: Number of base pairs upstream to retrieve

        Returns:
            Dict with promoter sequence data
        """
        gene_id = self._normalize_agi(gene_id)
        if not self._validate_agi(gene_id):
            raise BARValidationError(f"Invalid gene ID: {gene_id}")

        logger.debug(f"Getting promoter sequence for {gene_id} ({upstream_bp}bp)")

        try:
            params = {
                "agi": gene_id,
                "type": "promoter",
                "upstream": upstream_bp,
            }
            result = self._make_request(
                "webservices/get_sequence.php",
                params=params,
            )

            sequence = ""
            if isinstance(result, dict):
                sequence = result.get("sequence", "")
            elif isinstance(result, str):
                sequence = result

            return {
                "gene_id": gene_id,
                "upstream_bp": upstream_bp,
                "sequence": sequence,
                "length": len(sequence),
            }

        except BARError:
            return {"gene_id": gene_id, "sequence": ""}

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_available_datasources(self, species: str = "arabidopsis") -> Dict[str, str]:
        """
        Get available eFP datasources for a species.

        Args:
            species: Species name

        Returns:
            Dict mapping datasource names to identifiers
        """
        return EFP_DATASOURCES.get(species, {})

    def get_supported_species(self) -> List[str]:
        """
        Get list of supported species.

        Returns:
            List of species names
        """
        return list(EFP_DATASOURCES.keys())

    def validate_gene_id(self, gene_id: str) -> bool:
        """
        Validate a gene identifier.

        Args:
            gene_id: Gene identifier to validate

        Returns:
            True if valid format
        """
        return self._validate_agi(gene_id)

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

    def batch_get_expression(
        self,
        gene_ids: List[str],
        datasource: str = "developmental",
        species: str = "arabidopsis",
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Get expression data for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            datasource: Data source/experiment type
            species: Species name
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful profiles and failed requests
        """
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                profile = self.get_expression_data(gene_id, datasource, species)
                result.successful.append(profile)
            except BARError as e:
                if continue_on_error:
                    result.failed.append(
                        {
                            "gene_id": gene_id,
                            "error": str(e),
                        }
                    )
                    logger.warning(f"Failed to get expression for {gene_id}: {e}")
                else:
                    raise

        return result

    def batch_get_annotations(
        self,
        gene_ids: List[str],
        continue_on_error: bool = True,
    ) -> BatchResult:
        """
        Get annotations for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            continue_on_error: Whether to continue if individual requests fail

        Returns:
            BatchResult with successful annotations and failed requests
        """
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                annotation = self.get_gene_annotation(gene_id)
                result.successful.append(annotation)
            except BARError as e:
                if continue_on_error:
                    result.failed.append(
                        {
                            "gene_id": gene_id,
                            "error": str(e),
                        }
                    )
                    logger.warning(f"Failed to get annotation for {gene_id}: {e}")
                else:
                    raise

        return result

    def batch_get_localizations(
        self,
        gene_ids: List[str],
        batch_size: int = 50,
    ) -> BatchResult:
        """
        Get subcellular localizations for multiple genes in batches.

        Args:
            gene_ids: List of gene identifiers
            batch_size: Number of genes per batch request

        Returns:
            BatchResult with successful localizations and failed requests
        """
        result = BatchResult(total_requested=len(gene_ids))

        # Process in batches
        for i in range(0, len(gene_ids), batch_size):
            batch = gene_ids[i : i + batch_size]
            try:
                localizations = self.get_subcellular_localization(batch)
                result.successful.extend(localizations)
            except BARError as e:
                for gene_id in batch:
                    result.failed.append(
                        {
                            "gene_id": gene_id,
                            "error": str(e),
                        }
                    )
                logger.warning(f"Failed to get localizations for batch: {e}")

        return result

    def batch_get_coexpression(
        self,
        gene_ids: List[str],
        correlation_threshold: float = 0.7,
        continue_on_error: bool = True,
    ) -> Dict[str, List[Dict[str, Any]]]:
        """
        Get coexpressed genes for multiple query genes.

        Args:
            gene_ids: List of gene identifiers
            correlation_threshold: Minimum correlation coefficient
            continue_on_error: Whether to continue on errors

        Returns:
            Dictionary mapping gene ID to list of coexpressed genes
        """
        results = {}
        for gene_id in gene_ids:
            try:
                coexpressed = self.get_coexpressed_genes(
                    gene_id,
                    correlation_threshold=correlation_threshold,
                )
                results[gene_id] = coexpressed
            except BARError as e:
                if continue_on_error:
                    results[gene_id] = []
                    logger.warning(f"Failed to get coexpression for {gene_id}: {e}")
                else:
                    raise
        return results

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_expression_tsv(
        self,
        profiles: List[ExpressionProfile],
        include_header: bool = True,
    ) -> str:
        """
        Export expression profiles to TSV format.

        Args:
            profiles: List of ExpressionProfile objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "gene_id",
                "datasource",
                "species",
                "sample_name",
                "expression_level",
                "standard_deviation",
                "tissue",
                "treatment",
            ]
            lines.append("\t".join(headers))

        for profile in profiles:
            for val in profile.expression_values:
                row = [
                    profile.gene_id,
                    profile.datasource,
                    profile.species,
                    val.sample_name,
                    str(val.expression_level),
                    str(val.standard_deviation or ""),
                    val.tissue or "",
                    val.treatment or "",
                ]
                lines.append("\t".join(row))

        return "\n".join(lines)

    def export_expression_matrix(
        self,
        profiles: List[ExpressionProfile],
    ) -> str:
        """
        Export expression profiles as a gene x sample matrix.

        Args:
            profiles: List of ExpressionProfile objects

        Returns:
            TSV matrix with genes as rows, samples as columns
        """
        # Collect all unique sample names
        all_samples = set()
        for profile in profiles:
            for val in profile.expression_values:
                all_samples.add(val.sample_name)

        samples = sorted(all_samples)
        lines = []

        # Header
        lines.append("gene_id\t" + "\t".join(samples))

        # Data rows
        for profile in profiles:
            # Build sample to expression mapping
            sample_expr = {
                val.sample_name: val.expression_level for val in profile.expression_values
            }

            row = [profile.gene_id]
            for sample in samples:
                row.append(str(sample_expr.get(sample, "NA")))

            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_interactions_json(
        self,
        network: InteractionNetwork,
        pretty: bool = True,
    ) -> str:
        """
        Export interaction network to JSON format.

        Args:
            network: InteractionNetwork object
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "BAR",
            "export_date": datetime.now().isoformat(),
            "query_genes": network.query_genes,
            "nodes": network.nodes,
            "node_count": len(network.nodes),
            "interactions": [i.to_dict() for i in network.interactions],
            "interaction_count": network.total_interactions,
        }

        if pretty:
            return json.dumps(data, indent=2)
        return json.dumps(data)

    def export_localizations_tsv(
        self,
        localizations: List[SubcellularLocalization],
        include_header: bool = True,
    ) -> str:
        """
        Export subcellular localizations to TSV format.

        Args:
            localizations: List of SubcellularLocalization objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = ["gene_id", "primary_localization"] + SUBCELLULAR_COMPARTMENTS
            lines.append("\t".join(headers))

        for loc in localizations:
            row = [
                loc.gene_id,
                loc.primary_localization or "",
            ]
            for compartment in SUBCELLULAR_COMPARTMENTS:
                score = loc.localizations.get(compartment, 0)
                row.append(f"{score:.4f}" if score else "0")
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_annotations_json(
        self,
        annotations: List[GeneAnnotation],
        pretty: bool = True,
    ) -> str:
        """
        Export gene annotations to JSON format.

        Args:
            annotations: List of GeneAnnotation objects
            pretty: Whether to format JSON with indentation

        Returns:
            JSON formatted string
        """
        data = {
            "source": "BAR",
            "export_date": datetime.now().isoformat(),
            "count": len(annotations),
            "annotations": [a.to_dict() for a in annotations],
        }

        if pretty:
            return json.dumps(data, indent=2)
        return json.dumps(data)

    def export_gene_list_fasta(
        self,
        gene_ids: List[str],
        sequence_type: str = "cds",
    ) -> str:
        """
        Export gene sequences in FASTA format.

        Args:
            gene_ids: List of gene identifiers
            sequence_type: Type of sequence (genomic, cds, protein)

        Returns:
            FASTA formatted string
        """
        lines = []
        for gene_id in gene_ids:
            try:
                seq_data = self.get_gene_sequence(gene_id, sequence_type)
                if seq_data.get("sequence"):
                    lines.append(f">{gene_id} {sequence_type}")
                    # Wrap sequence at 60 characters
                    seq = seq_data["sequence"]
                    for i in range(0, len(seq), 60):
                        lines.append(seq[i : i + 60])
            except BARError:
                continue

        return "\n".join(lines)

    # =========================================================================
    # Specialized Arabidopsis Analysis Methods
    # =========================================================================

    def analyze_stress_response(
        self,
        gene_id: str,
        stress_type: str = "abiotic",
        fold_change_threshold: float = 2.0,
    ) -> StressResponseProfile:
        """
        Analyze stress response for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            stress_type: Type of stress ("abiotic" or "biotic")
            fold_change_threshold: Threshold for considering responsive

        Returns:
            StressResponseProfile with analysis results
        """
        gene_id = self._normalize_agi(gene_id)
        profile = StressResponseProfile(gene_id=gene_id, stress_type=stress_type)

        try:
            expression = self.get_expression_data(gene_id, f"{stress_type}_stress")

            # Parse time points and control/stress values
            for val in expression.expression_values:
                sample = val.sample_name.lower()

                if "control" in sample or "mock" in sample or "0h" in sample:
                    profile.control_expression = val.expression_level
                elif "h" in sample:
                    profile.time_points[val.sample_name] = val.expression_level

            # Find max stress expression
            if profile.time_points:
                max_stress = max(profile.time_points.values())
                profile.stress_expression = max_stress

                if profile.control_expression and profile.control_expression > 0:
                    profile.fold_change = max_stress / profile.control_expression
                    profile.is_responsive = profile.fold_change >= fold_change_threshold

        except BARError:
            pass

        return profile

    def analyze_hormone_response(
        self,
        gene_id: str,
        hormone: str,
        fold_change_threshold: float = 2.0,
    ) -> HormoneResponseProfile:
        """
        Analyze hormone response for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            hormone: Hormone name (e.g., "ABA", "auxin", "ethylene")
            fold_change_threshold: Threshold for considering responsive

        Returns:
            HormoneResponseProfile with analysis results
        """
        gene_id = self._normalize_agi(gene_id)
        profile = HormoneResponseProfile(gene_id=gene_id, hormone=hormone)

        try:
            expression = self.get_expression_data(gene_id, "hormone")

            for val in expression.expression_values:
                sample = val.sample_name.lower()

                # Match hormone-specific samples
                if hormone.lower() in sample:
                    if "control" in sample or "mock" in sample or "0h" in sample:
                        profile.control_expression = val.expression_level
                    else:
                        profile.time_course[val.sample_name] = val.expression_level

            # Calculate fold change
            if profile.time_course:
                max_treated = max(profile.time_course.values())
                profile.treated_expression = max_treated

                if profile.control_expression and profile.control_expression > 0:
                    profile.fold_change = max_treated / profile.control_expression
                    profile.is_responsive = profile.fold_change >= fold_change_threshold

        except BARError:
            pass

        return profile

    def analyze_developmental_expression(
        self,
        gene_id: str,
        specificity_threshold: float = 0.5,
    ) -> DevelopmentalProfile:
        """
        Analyze developmental expression pattern for a gene.

        Args:
            gene_id: Gene identifier (AGI)
            specificity_threshold: Threshold for stage specificity

        Returns:
            DevelopmentalProfile with analysis results
        """
        gene_id = self._normalize_agi(gene_id)
        profile = DevelopmentalProfile(gene_id=gene_id)

        try:
            expression = self.get_expression_data(gene_id, "developmental")

            for val in expression.expression_values:
                sample = val.sample_name.lower()

                # Map to developmental stages
                for stage in DEVELOPMENTAL_STAGES:
                    if stage in sample:
                        profile.stage_expression[stage] = max(
                            profile.stage_expression.get(stage, 0), val.expression_level
                        )
                        break

            if profile.stage_expression:
                # Find max and min stages
                stages_sorted = sorted(
                    profile.stage_expression.items(), key=lambda x: x[1], reverse=True
                )
                profile.max_expression_stage = stages_sorted[0][0]
                profile.min_expression_stage = stages_sorted[-1][0]

                # Calculate specificity index
                max_val = stages_sorted[0][1]
                mean_val = sum(profile.stage_expression.values()) / len(profile.stage_expression)

                if mean_val > 0:
                    profile.specificity_index = max_val / mean_val
                    profile.is_stage_specific = profile.specificity_index >= (
                        1 + specificity_threshold
                    )

        except BARError:
            pass

        return profile

    def find_stress_responsive_genes(
        self,
        stress_type: str,
        gene_ids: Optional[List[str]] = None,
        fold_change_threshold: float = 2.0,
    ) -> List[StressResponseProfile]:
        """
        Find stress-responsive genes from a list.

        Args:
            stress_type: Type of stress to analyze
            gene_ids: List of gene IDs to analyze (or use pathway genes if None)
            fold_change_threshold: Minimum fold change for responsive genes

        Returns:
            List of StressResponseProfile for responsive genes
        """
        if gene_ids is None:
            # Use known stress pathway genes
            pathway = STRESS_PATHWAYS.get(stress_type, {})
            gene_ids = pathway.get("key_genes", [])

        responsive = []
        for gene_id in gene_ids:
            profile = self.analyze_stress_response(
                gene_id,
                stress_type=(
                    "abiotic" if stress_type in ["drought", "salt", "cold", "heat"] else "biotic"
                ),
                fold_change_threshold=fold_change_threshold,
            )
            if profile.is_responsive:
                responsive.append(profile)

        return responsive

    def compare_expression_profiles(
        self,
        gene1: str,
        gene2: str,
        datasource: str = "developmental",
    ) -> ExpressionComparison:
        """
        Compare expression profiles between two genes.

        Args:
            gene1: First gene identifier
            gene2: Second gene identifier
            datasource: Data source for comparison

        Returns:
            ExpressionComparison with similarity metrics
        """
        comparison = ExpressionComparison(
            gene1=gene1,
            gene2=gene2,
            datasource=datasource,
        )

        try:
            profile1 = self.get_expression_data(gene1, datasource)
            profile2 = self.get_expression_data(gene2, datasource)

            # Match samples
            expr1 = {v.sample_name: v.expression_level for v in profile1.expression_values}
            expr2 = {v.sample_name: v.expression_level for v in profile2.expression_values}

            shared_samples = set(expr1.keys()) & set(expr2.keys())
            comparison.shared_samples = len(shared_samples)

            if shared_samples:
                # Calculate correlation
                vals1 = [expr1[s] for s in shared_samples]
                vals2 = [expr2[s] for s in shared_samples]

                if len(vals1) >= 3:
                    # Simple Pearson correlation
                    mean1 = sum(vals1) / len(vals1)
                    mean2 = sum(vals2) / len(vals2)

                    numerator = sum((v1 - mean1) * (v2 - mean2) for v1, v2 in zip(vals1, vals2))
                    denom1 = sum((v - mean1) ** 2 for v in vals1) ** 0.5
                    denom2 = sum((v - mean2) ** 2 for v in vals2) ** 0.5

                    if denom1 > 0 and denom2 > 0:
                        comparison.correlation = numerator / (denom1 * denom2)
                        comparison.coexpressed = comparison.correlation >= 0.7

                # Calculate expression ratio
                if mean2 > 0:
                    comparison.expression_ratio = mean1 / mean2

        except BARError:
            pass

        return comparison

    def compare_localizations(
        self,
        gene1: str,
        gene2: str,
    ) -> LocalizationComparison:
        """
        Compare subcellular localizations between two genes.

        Args:
            gene1: First gene identifier
            gene2: Second gene identifier

        Returns:
            LocalizationComparison with similarity metrics
        """
        comparison = LocalizationComparison(gene1=gene1, gene2=gene2)

        try:
            locs = self.get_subcellular_localization([gene1, gene2])

            if len(locs) >= 2:
                loc1 = locs[0]
                loc2 = locs[1]

                comparison.primary_loc1 = loc1.primary_localization
                comparison.primary_loc2 = loc2.primary_localization
                comparison.colocalized = (
                    comparison.primary_loc1 is not None
                    and comparison.primary_loc1 == comparison.primary_loc2
                )

                # Find shared compartments
                comps1 = set(k for k, v in loc1.localizations.items() if v > 0.1)
                comps2 = set(k for k, v in loc2.localizations.items() if v > 0.1)
                comparison.shared_compartments = list(comps1 & comps2)

                # Calculate similarity score (Jaccard)
                if comps1 or comps2:
                    comparison.similarity_score = len(comps1 & comps2) / len(comps1 | comps2)

        except BARError:
            pass

        return comparison

    def analyze_gene_set(
        self,
        gene_ids: List[str],
        include_go_enrichment: bool = True,
    ) -> GeneSetAnalysis:
        """
        Comprehensive analysis of a gene set.

        Args:
            gene_ids: List of gene identifiers
            include_go_enrichment: Whether to run GO enrichment

        Returns:
            GeneSetAnalysis with comprehensive results
        """
        valid_ids = [g for g in gene_ids if self._validate_agi(g)]

        analysis = GeneSetAnalysis(
            gene_ids=gene_ids,
            total_genes=len(gene_ids),
            valid_genes=len(valid_ids),
        )

        if not valid_ids:
            return analysis

        # Get expression summaries
        try:
            batch_expr = self.batch_get_expression(valid_ids[:20])  # Limit for performance
            if batch_expr.successful:
                all_expr = []
                for profile in batch_expr.successful:
                    if profile.mean_expression is not None:
                        all_expr.append(profile.mean_expression)

                if all_expr:
                    analysis.expression_summary = {
                        "genes_with_data": len(all_expr),
                        "mean_expression": sum(all_expr) / len(all_expr),
                        "max_expression": max(all_expr),
                        "min_expression": min(all_expr),
                    }
        except BARError:
            pass

        # Get localization summary
        try:
            locs = self.get_subcellular_localization(valid_ids[:50])
            for loc in locs:
                if loc.primary_localization:
                    analysis.localization_summary[loc.primary_localization] = (
                        analysis.localization_summary.get(loc.primary_localization, 0) + 1
                    )
        except BARError:
            pass

        # Get GO enrichment
        if include_go_enrichment:
            try:
                enrichment = self.run_go_enrichment(valid_ids)
                for term in enrichment.get("enriched_terms", []):
                    analysis.go_enrichment.append(
                        GOEnrichmentResult(
                            go_id=term.get("go_id", ""),
                            term_name=term.get("term_name", ""),
                            ontology=term.get("ontology", ""),
                            p_value=term.get("p_value", 1.0),
                            fdr=term.get("fdr"),
                            gene_count=term.get("gene_count", 0),
                            genes=term.get("genes", []),
                        )
                    )
            except BARError:
                pass

        # Get interaction summary
        try:
            network = self.get_protein_interactions(valid_ids[:20])
            analysis.interaction_summary = {
                "total_interactions": network.total_interactions,
                "unique_partners": len(network.nodes) - len(valid_ids[:20]),
            }
        except BARError:
            pass

        return analysis

    def find_transcription_factor_targets(
        self,
        tf_gene_id: str,
        correlation_threshold: float = 0.8,
    ) -> List[Dict[str, Any]]:
        """
        Find potential target genes of a transcription factor.

        Args:
            tf_gene_id: Transcription factor gene ID
            correlation_threshold: Minimum correlation for targets

        Returns:
            List of potential target genes with correlation scores
        """
        targets = []

        # Get coexpressed genes
        coexpressed = self.get_coexpressed_genes(
            tf_gene_id,
            correlation_threshold=correlation_threshold,
            limit=50,
        )

        # Get protein-DNA interactions if available
        try:
            params = {"agi": tf_gene_id, "type": "protein_dna"}
            result = self._make_request(
                "webservices/tf_targets.php",
                params=params,
            )
            if isinstance(result, list):
                for item in result:
                    if isinstance(item, dict):
                        targets.append(
                            {
                                "gene_id": item.get("target", item.get("gene_id", "")),
                                "evidence": "protein_dna",
                                "confidence": item.get("score", item.get("confidence")),
                            }
                        )
        except BARError:
            pass

        # Add coexpressed genes as potential targets
        for coexp in coexpressed:
            targets.append(
                {
                    "gene_id": coexp.get("gene_id"),
                    "evidence": "coexpression",
                    "correlation": coexp.get("correlation"),
                }
            )

        return targets

    def get_pathway_genes(
        self,
        pathway_name: str,
    ) -> List[str]:
        """
        Get genes involved in a known stress/signaling pathway.

        Args:
            pathway_name: Name of the pathway (from STRESS_PATHWAYS)

        Returns:
            List of gene IDs in the pathway
        """
        pathway = STRESS_PATHWAYS.get(pathway_name.lower(), {})
        return pathway.get("key_genes", [])

    def search_gene_family_members(
        self,
        family_prefix: str,
        family_type: Optional[str] = None,
    ) -> List[str]:
        """
        Search for members of a gene family by prefix.

        Args:
            family_prefix: Gene family prefix (e.g., "WRKY", "NAC")
            family_type: Optional family type to search in

        Returns:
            List of gene IDs matching the family
        """
        # Check if this is a known family
        if family_type and family_type in ARABIDOPSIS_GENE_FAMILIES:
            families = ARABIDOPSIS_GENE_FAMILIES[family_type]
            if family_prefix in families:
                # Search genes with this prefix
                results = self.search_genes(family_prefix, limit=100)
                return [r.gene_id for r in results]

        # General search
        results = self.search_genes(family_prefix, limit=100)
        return [r.gene_id for r in results]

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
            gene_id: Gene identifier (AGI)

        Returns:
            List of CrossReference objects
        """
        gene_id = self._normalize_agi(gene_id)
        references = []

        # TAIR
        references.append(
            CrossReference(
                database="TAIR",
                identifier=gene_id,
                url=f"https://www.arabidopsis.org/servlets/TairObject?name={gene_id}&type=locus",
                description="The Arabidopsis Information Resource",
            )
        )

        # UniProt
        references.append(
            CrossReference(
                database="UniProt",
                identifier=gene_id,
                url=f"https://www.uniprot.org/uniprotkb?query={gene_id}",
                description="Universal Protein Resource",
            )
        )

        # NCBI Gene
        references.append(
            CrossReference(
                database="NCBI",
                identifier=gene_id,
                url=f"https://www.ncbi.nlm.nih.gov/gene/?term={gene_id}",
                description="NCBI Gene Database",
            )
        )

        # Ensembl Plants
        references.append(
            CrossReference(
                database="Ensembl Plants",
                identifier=gene_id,
                url=f"https://plants.ensembl.org/Arabidopsis_thaliana/Gene/Summary?g={gene_id}",
                description="Ensembl Plants",
            )
        )

        # PLAZA
        references.append(
            CrossReference(
                database="PLAZA",
                identifier=gene_id,
                url=f"https://bioinformatics.psb.ugent.be/plaza/genes/view/{gene_id}",
                description="Plant Comparative Genomics",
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
            gene_id: Gene identifier (AGI)

        Returns:
            Dictionary of database names to URLs
        """
        gene_id = self._normalize_agi(gene_id)

        return {
            "tair": f"https://www.arabidopsis.org/servlets/TairObject?name={gene_id}&type=locus",
            "bar_efp": f"https://bar.utoronto.ca/efp/cgi-bin/efpWeb.cgi?primaryGene={gene_id}",
            "bar_aiv": f"https://bar.utoronto.ca/interactions/cgi-bin/arabidopsis_interactions_viewer.cgi?input={gene_id}",
            "bar_suba": f"https://bar.utoronto.ca/suba4/?agi={gene_id}",
            "uniprot": f"https://www.uniprot.org/uniprotkb?query={gene_id}",
            "ncbi": f"https://www.ncbi.nlm.nih.gov/gene/?term={gene_id}",
            "ensembl": f"https://plants.ensembl.org/Arabidopsis_thaliana/Gene/Summary?g={gene_id}",
            "string": f"https://string-db.org/cgi/network?identifiers={gene_id}&species=3702",
            "phytozome": f"https://phytozome-next.jgi.doe.gov/report/gene/Athaliana_447_Araport11/{gene_id}",
        }

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_expression_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a comprehensive expression summary across all datasources.

        Args:
            gene_id: Gene identifier (AGI)

        Returns:
            Dictionary with expression summary across datasources
        """
        summary = {
            "gene_id": gene_id,
            "datasources": {},
        }

        for datasource in self.get_available_datasources("arabidopsis"):
            try:
                profile = self.get_expression_data(gene_id, datasource)
                summary["datasources"][datasource] = {
                    "sample_count": len(profile.expression_values),
                    "max_expression": profile.max_expression,
                    "min_expression": profile.min_expression,
                    "mean_expression": profile.mean_expression,
                }
            except BARError:
                summary["datasources"][datasource] = {"error": "No data available"}

        return summary

    def get_gene_overview(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive overview of a gene.

        Args:
            gene_id: Gene identifier (AGI)

        Returns:
            Dictionary with comprehensive gene information
        """
        overview = {"gene_id": gene_id}

        # Get annotation
        try:
            annotation = self.get_gene_annotation(gene_id)
            overview["annotation"] = annotation.to_dict()
        except BARError:
            overview["annotation"] = None

        # Get localization
        try:
            locs = self.get_subcellular_localization([gene_id])
            if locs:
                overview["localization"] = locs[0].to_dict()
        except BARError:
            overview["localization"] = None

        # Get interaction count
        try:
            network = self.get_protein_interactions([gene_id])
            overview["interactions"] = {
                "count": network.total_interactions,
                "partners": len(network.nodes) - 1,
            }
        except BARError:
            overview["interactions"] = None

        # Get coexpression count
        try:
            coexpressed = self.get_coexpressed_genes(gene_id, limit=10)
            overview["coexpression"] = {
                "top_coexpressed": len(coexpressed),
            }
        except BARError:
            overview["coexpression"] = None

        # Get external links
        overview["external_links"] = self.build_external_links(gene_id)

        return overview

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("BAR client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_bar_client(**kwargs) -> BARClient:
    """
    Get a BAR client with default configuration.

    Returns:
        Configured BARClient instance
    """
    return BARClient(**kwargs)


def get_expression_data(
    gene_id: str,
    datasource: str = "developmental",
) -> ExpressionProfile:
    """
    Convenience function to get expression data for a gene.

    Args:
        gene_id: Gene identifier
        datasource: Data source/experiment type

    Returns:
        ExpressionProfile with expression values
    """
    with get_bar_client() as client:
        return client.get_expression_data(gene_id, datasource)


def get_protein_interactions(
    gene_ids: List[str],
) -> InteractionNetwork:
    """
    Convenience function to get protein interactions.

    Args:
        gene_ids: List of gene identifiers

    Returns:
        InteractionNetwork with interactions
    """
    with get_bar_client() as client:
        return client.get_protein_interactions(gene_ids)


def get_subcellular_localization(
    gene_ids: List[str],
) -> List[SubcellularLocalization]:
    """
    Convenience function to get subcellular localization data.

    Args:
        gene_ids: List of gene identifiers

    Returns:
        List of SubcellularLocalization objects
    """
    with get_bar_client() as client:
        return client.get_subcellular_localization(gene_ids)


def get_coexpressed_genes(
    gene_id: str,
    correlation_threshold: float = 0.7,
    limit: int = 25,
) -> List[Dict[str, Any]]:
    """
    Get genes coexpressed with a query gene.

    Args:
        gene_id: Gene identifier (AGI)
        correlation_threshold: Minimum correlation coefficient
        limit: Maximum number of results

    Returns:
        List of coexpression records
    """
    with get_bar_client() as client:
        return client.get_coexpressed_genes(gene_id, correlation_threshold, limit)


def analyze_stress_response(
    gene_id: str,
    stress_type: str = "abiotic",
) -> StressResponseProfile:
    """
    Analyze stress response for a gene.

    Args:
        gene_id: Gene identifier (AGI)
        stress_type: Type of stress ("abiotic" or "biotic")

    Returns:
        StressResponseProfile with analysis results
    """
    with get_bar_client() as client:
        return client.analyze_stress_response(gene_id, stress_type)


def analyze_developmental_expression(
    gene_id: str,
) -> DevelopmentalProfile:
    """
    Analyze developmental expression pattern for a gene.

    Args:
        gene_id: Gene identifier (AGI)

    Returns:
        DevelopmentalProfile with analysis results
    """
    with get_bar_client() as client:
        return client.analyze_developmental_expression(gene_id)


def get_gene_overview(
    gene_id: str,
) -> Dict[str, Any]:
    """
    Get comprehensive overview of a gene.

    Args:
        gene_id: Gene identifier (AGI)

    Returns:
        Dictionary with comprehensive gene information
    """
    with get_bar_client() as client:
        return client.get_gene_overview(gene_id)


def run_go_enrichment(
    gene_ids: List[str],
    p_value_threshold: float = 0.05,
) -> Dict[str, Any]:
    """
    Run GO enrichment analysis on a gene list.

    Args:
        gene_ids: List of gene identifiers
        p_value_threshold: Significance threshold

    Returns:
        Dict with enriched GO terms
    """
    with get_bar_client() as client:
        return client.run_go_enrichment(gene_ids, p_value_threshold)


def export_expression_to_tsv(
    gene_ids: List[str],
    datasource: str = "developmental",
    output_file: Optional[str] = None,
) -> str:
    """
    Export expression data for genes to TSV format.

    Args:
        gene_ids: List of gene identifiers
        datasource: Data source for expression
        output_file: Optional file path to write output

    Returns:
        TSV formatted string
    """
    with get_bar_client() as client:
        batch_result = client.batch_get_expression(gene_ids, datasource)
        tsv_content = client.export_expression_tsv(batch_result.successful)

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv_content)

        return tsv_content


def compare_gene_expression(
    gene1: str,
    gene2: str,
    datasource: str = "developmental",
) -> ExpressionComparison:
    """
    Compare expression profiles between two genes.

    Args:
        gene1: First gene identifier
        gene2: Second gene identifier
        datasource: Data source for comparison

    Returns:
        ExpressionComparison with similarity metrics
    """
    with get_bar_client() as client:
        return client.compare_expression_profiles(gene1, gene2, datasource)


def find_drought_responsive_genes(
    gene_ids: List[str],
    fold_change_threshold: float = 2.0,
) -> List[StressResponseProfile]:
    """
    Find drought-responsive genes from a list.

    Args:
        gene_ids: List of gene IDs to analyze
        fold_change_threshold: Minimum fold change for responsive genes

    Returns:
        List of StressResponseProfile for responsive genes
    """
    with get_bar_client() as client:
        return client.find_stress_responsive_genes(
            "drought",
            gene_ids=gene_ids,
            fold_change_threshold=fold_change_threshold,
        )


def get_arabidopsis_gene_families() -> Dict[str, Dict[str, str]]:
    """
    Get dictionary of known Arabidopsis gene families.

    Returns:
        Dictionary of gene family categories and prefixes
    """
    return ARABIDOPSIS_GENE_FAMILIES


def get_stress_pathway_genes(
    pathway_name: str,
) -> List[str]:
    """
    Get genes in a known stress/signaling pathway.

    Args:
        pathway_name: Name of the pathway (drought, salt, cold, heat, pathogen)

    Returns:
        List of gene IDs in the pathway
    """
    with get_bar_client() as client:
        return client.get_pathway_genes(pathway_name)


def build_coexpression_network(
    gene_ids: List[str],
    correlation_threshold: float = 0.7,
) -> Dict[str, Any]:
    """
    Build a coexpression network for multiple genes.

    Args:
        gene_ids: List of gene identifiers
        correlation_threshold: Minimum correlation for edges

    Returns:
        Dict with network nodes, edges, and statistics
    """
    with get_bar_client() as client:
        return client.get_coexpression_network(gene_ids, correlation_threshold)


def analyze_gene_set(
    gene_ids: List[str],
    include_go_enrichment: bool = True,
) -> GeneSetAnalysis:
    """
    Comprehensive analysis of a gene set.

    Args:
        gene_ids: List of gene identifiers
        include_go_enrichment: Whether to run GO enrichment

    Returns:
        GeneSetAnalysis with comprehensive results
    """
    with get_bar_client() as client:
        return client.analyze_gene_set(gene_ids, include_go_enrichment)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("BAR (Bio-Analytic Resource) Client - Quick Test")
    print("=" * 70)

    with get_bar_client() as client:
        # Test 1: Get available datasources
        print("\n1. Available eFP datasources for Arabidopsis:")
        datasources = client.get_available_datasources("arabidopsis")
        for name, identifier in list(datasources.items())[:5]:
            print(f"   - {name}: {identifier}")

        # Test 2: Validate gene IDs
        print("\n2. Validating gene IDs:")
        test_ids = ["AT1G01010", "AT3G24650", "invalid", "at1g01010"]
        for gid in test_ids:
            valid = client.validate_gene_id(gid)
            print(f"   - {gid}: {'valid' if valid else 'invalid'}")

        # Test 3: Get gene annotation
        print("\n3. Getting gene annotation for AT1G01010...")
        try:
            annotation = client.get_gene_annotation("AT1G01010")
            print(f"   Gene ID: {annotation.gene_id}")
            print(f"   Description: {annotation.description}")
            print(f"   Symbol: {annotation.symbol}")
        except BARError as e:
            print(f"   Error: {e}")

        # Test 4: Get expression data
        print("\n4. Getting expression data for AT3G24650...")
        try:
            expression = client.get_expression_data("AT3G24650", "developmental")
            print(f"   Gene: {expression.gene_id}")
            print(f"   Datasource: {expression.datasource}")
            print(f"   Number of samples: {len(expression.expression_values)}")
            if expression.max_expression:
                print(f"   Max expression: {expression.max_expression:.2f}")
            if expression.expression_values:
                print(f"   First few samples:")
                for val in expression.expression_values[:3]:
                    print(f"     - {val.sample_name}: {val.expression_level:.2f}")
        except BARError as e:
            print(f"   Error: {e}")

        # Test 5: Get protein interactions
        print("\n5. Getting protein interactions for AT1G01010...")
        try:
            network = client.get_protein_interactions(["AT1G01010"])
            print(f"   Query genes: {network.query_genes}")
            print(f"   Total interactions: {network.total_interactions}")
            print(f"   Nodes in network: {len(network.nodes)}")
            if network.interactions:
                print(f"   First few interactions:")
                for interaction in network.interactions[:3]:
                    print(f"     - {interaction.source_gene} <-> {interaction.target_gene}")
        except BARError as e:
            print(f"   Error: {e}")

        # Test 6: Get subcellular localization
        print("\n6. Getting subcellular localization for AT1G01010...")
        try:
            localizations = client.get_subcellular_localization(["AT1G01010"])
            if localizations:
                loc = localizations[0]
                print(f"   Gene: {loc.gene_id}")
                print(f"   Primary localization: {loc.primary_localization}")
                if loc.localizations:
                    print(f"   All localizations:")
                    for compartment, score in sorted(
                        loc.localizations.items(), key=lambda x: -x[1]
                    )[:5]:
                        print(f"     - {compartment}: {score:.3f}")
        except BARError as e:
            print(f"   Error: {e}")

        # Test 7: Search genes
        print("\n7. Searching genes with keyword 'NAC'...")
        try:
            results = client.search_genes("NAC", limit=5)
            print(f"   Found {len(results)} results:")
            for result in results[:3]:
                print(
                    f"   - {result.gene_id}: {result.description or result.symbol or 'No description'}"
                )
        except BARError as e:
            print(f"   Error: {e}")

        # Test 8: Cache stats
        print("\n8. Cache statistics:")
        stats = client.get_cache_stats()
        print(f"   Cache size: {stats['size']} entries")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
