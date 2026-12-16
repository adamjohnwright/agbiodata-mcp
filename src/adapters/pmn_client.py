"""
Plant Metabolic Network (PMN) / BioCyc API Client.

This module provides a working client for querying the Plant Metabolic Network
at https://plantcyc.org, which provides metabolic pathway data for plants.

PMN provides:
- PlantCyc - curated plant metabolic pathways
- AraCyc - Arabidopsis thaliana pathways
- Pathway data in BioCyc format
- Compound and reaction information

Supported features:
- Search pathways by name or ID
- Get pathway details (compounds, reactions, enzymes)
- Get genes in a pathway
- Get compounds/metabolites information
- Get reactions information
- Search by gene to find associated pathways
- Foreign ID lookup (KEGG, UniProt, etc.)

API Documentation: https://biocyc.org/web-services.shtml

Features:
- Rate limiting (1 req/sec as per BioCyc guidelines)
- Session-based authentication support
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Support for XML and JSON response formats
"""

import hashlib
import json
import logging
import os
import time
import xml.etree.ElementTree as ET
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
# Configuration
# =============================================================================

PMN_BASE_URL = "https://websvc.biocyc.org"
PMN_WEB_URL = "https://plantcyc.org"

# Default organism IDs for plant databases
DEFAULT_TOOL_NAME = "AgBioData-MCP-PMNClient"

# Rate limit: BioCyc requests limiting to ~1 request per second for bulk queries
RATE_LIMIT = 1.0  # requests per second


class PMNOrganism(Enum):
    """Supported PMN/PlantCyc organism databases."""

    PLANTCYC = "PLANT"  # General plant pathways
    ARACYC = "ARA"  # Arabidopsis thaliana
    CORNCYC = "CORN"  # Zea mays (maize)
    RICECYC = "RICE"  # Oryza sativa (rice)
    SOYBEANCYC = "SOYBEAN"  # Glycine max (soybean)
    POPCYC = "POPLAR"  # Populus trichocarpa (poplar)
    GRAPECYC = "VITIS"  # Vitis vinifera (grape)
    TOMATOCYC = "LYCO"  # Solanum lycopersicum (tomato)
    MEDICAGOCYC = "MEDICAGO"  # Medicago truncatula
    BRACHYCYC = "BRACHY"  # Brachypodium distachyon
    CASSAVACYC = "CASSAVA"  # Manihot esculenta (cassava)
    META = "META"  # MetaCyc - reference database
    ECOLI = "ECOLI"  # E. coli (for testing)


# Mapping of common names to organism IDs
ORGANISM_MAP = {
    "plantcyc": PMNOrganism.PLANTCYC,
    "plant": PMNOrganism.PLANTCYC,
    "arabidopsis": PMNOrganism.ARACYC,
    "aracyc": PMNOrganism.ARACYC,
    "maize": PMNOrganism.CORNCYC,
    "corn": PMNOrganism.CORNCYC,
    "zea_mays": PMNOrganism.CORNCYC,
    "rice": PMNOrganism.RICECYC,
    "oryza_sativa": PMNOrganism.RICECYC,
    "soybean": PMNOrganism.SOYBEANCYC,
    "glycine_max": PMNOrganism.SOYBEANCYC,
    "poplar": PMNOrganism.POPCYC,
    "grape": PMNOrganism.GRAPECYC,
    "vitis": PMNOrganism.GRAPECYC,
    "tomato": PMNOrganism.TOMATOCYC,
    "medicago": PMNOrganism.MEDICAGOCYC,
    "brachypodium": PMNOrganism.BRACHYCYC,
    "cassava": PMNOrganism.CASSAVACYC,
    "metacyc": PMNOrganism.META,
}


@dataclass
class PMNConfig:
    """Configuration for PMN/BioCyc client."""

    email: Optional[str] = None
    password: Optional[str] = None
    default_organism: PMNOrganism = PMNOrganism.PLANTCYC
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 60  # request timeout in seconds (BioCyc can be slow)
    max_retries: int = 3
    retry_backoff: float = 1.0
    rate_limit: float = RATE_LIMIT

    def __post_init__(self):
        # Check for credentials in environment if not provided
        if self.email is None:
            self.email = os.environ.get("PMN_EMAIL") or os.environ.get("BIOCYC_EMAIL")
        if self.password is None:
            self.password = os.environ.get("PMN_PASSWORD") or os.environ.get("BIOCYC_PASSWORD")


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class PathwayInfo:
    """Pathway information from PMN/BioCyc."""

    pathway_id: str
    name: Optional[str] = None
    organism: Optional[str] = None
    common_name: Optional[str] = None
    comment: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    super_pathways: List[str] = field(default_factory=list)
    sub_pathways: List[str] = field(default_factory=list)
    taxonomic_range: Optional[str] = None
    evidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "name": self.name,
            "organism": self.organism,
            "common_name": self.common_name,
            "comment": self.comment,
            "synonyms": self.synonyms,
            "super_pathways": self.super_pathways,
            "sub_pathways": self.sub_pathways,
            "taxonomic_range": self.taxonomic_range,
            "evidence": self.evidence,
        }


@dataclass
class CompoundInfo:
    """Compound/metabolite information from PMN/BioCyc."""

    compound_id: str
    name: Optional[str] = None
    common_name: Optional[str] = None
    formula: Optional[str] = None
    molecular_weight: Optional[float] = None
    monoisotopic_weight: Optional[float] = None
    smiles: Optional[str] = None
    inchi: Optional[str] = None
    inchi_key: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    comment: Optional[str] = None
    # External references
    kegg_id: Optional[str] = None
    pubchem_id: Optional[str] = None
    chebi_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "compound_id": self.compound_id,
            "name": self.name,
            "common_name": self.common_name,
            "formula": self.formula,
            "molecular_weight": self.molecular_weight,
            "monoisotopic_weight": self.monoisotopic_weight,
            "smiles": self.smiles,
            "inchi": self.inchi,
            "inchi_key": self.inchi_key,
            "synonyms": self.synonyms,
            "comment": self.comment,
            "kegg_id": self.kegg_id,
            "pubchem_id": self.pubchem_id,
            "chebi_id": self.chebi_id,
        }


@dataclass
class ReactionInfo:
    """Reaction information from PMN/BioCyc."""

    reaction_id: str
    name: Optional[str] = None
    common_name: Optional[str] = None
    ec_number: Optional[str] = None
    direction: Optional[str] = None  # LEFT-TO-RIGHT, RIGHT-TO-LEFT, REVERSIBLE
    substrates: List[str] = field(default_factory=list)
    products: List[str] = field(default_factory=list)
    enzymes: List[str] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)
    comment: Optional[str] = None
    balanced: Optional[bool] = None
    spontaneous: Optional[bool] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "reaction_id": self.reaction_id,
            "name": self.name,
            "common_name": self.common_name,
            "ec_number": self.ec_number,
            "direction": self.direction,
            "substrates": self.substrates,
            "products": self.products,
            "enzymes": self.enzymes,
            "pathways": self.pathways,
            "comment": self.comment,
            "balanced": self.balanced,
            "spontaneous": self.spontaneous,
        }


@dataclass
class GeneInfo:
    """Gene information from PMN/BioCyc."""

    gene_id: str
    name: Optional[str] = None
    common_name: Optional[str] = None
    organism: Optional[str] = None
    accession: Optional[str] = None
    product: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)
    enzymes: List[str] = field(default_factory=list)
    reactions: List[str] = field(default_factory=list)
    comment: Optional[str] = None
    # Genomic location
    chromosome: Optional[str] = None
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    strand: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "name": self.name,
            "common_name": self.common_name,
            "organism": self.organism,
            "accession": self.accession,
            "product": self.product,
            "synonyms": self.synonyms,
            "pathways": self.pathways,
            "enzymes": self.enzymes,
            "reactions": self.reactions,
            "comment": self.comment,
            "chromosome": self.chromosome,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "strand": self.strand,
        }


@dataclass
class EnzymeInfo:
    """Enzyme (protein) information from PMN/BioCyc."""

    enzyme_id: str
    name: Optional[str] = None
    common_name: Optional[str] = None
    ec_number: Optional[str] = None
    gene: Optional[str] = None
    reactions: List[str] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)
    comment: Optional[str] = None
    molecular_weight: Optional[float] = None
    synonyms: List[str] = field(default_factory=list)
    # External references
    uniprot_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "enzyme_id": self.enzyme_id,
            "name": self.name,
            "common_name": self.common_name,
            "ec_number": self.ec_number,
            "gene": self.gene,
            "reactions": self.reactions,
            "pathways": self.pathways,
            "comment": self.comment,
            "molecular_weight": self.molecular_weight,
            "synonyms": self.synonyms,
            "uniprot_id": self.uniprot_id,
        }


@dataclass
class SearchResult:
    """Generic search result from PMN/BioCyc."""

    object_id: str
    name: Optional[str] = None
    object_type: Optional[str] = None  # Pathway, Compound, Reaction, Gene, etc.
    organism: Optional[str] = None
    score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "object_id": self.object_id,
            "name": self.name,
            "object_type": self.object_type,
            "organism": self.organism,
            "score": self.score,
        }


@dataclass
class BatchResult:
    """Result of a batch operation with error tracking."""

    total_requested: int
    successful: int
    failed: int
    results: Dict[str, Any] = field(default_factory=dict)
    errors: Dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_requested": self.total_requested,
            "successful": self.successful,
            "failed": self.failed,
            "results": self.results,
            "errors": self.errors,
        }


@dataclass
class PathwayComparison:
    """Comparison between two pathways."""

    pathway1_id: str
    pathway2_id: str
    shared_compounds: List[str] = field(default_factory=list)
    shared_reactions: List[str] = field(default_factory=list)
    shared_genes: List[str] = field(default_factory=list)
    shared_enzymes: List[str] = field(default_factory=list)
    unique_to_pathway1: Dict[str, List[str]] = field(default_factory=dict)
    unique_to_pathway2: Dict[str, List[str]] = field(default_factory=dict)
    jaccard_compounds: float = 0.0
    jaccard_reactions: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway1_id": self.pathway1_id,
            "pathway2_id": self.pathway2_id,
            "shared_compounds": self.shared_compounds,
            "shared_reactions": self.shared_reactions,
            "shared_genes": self.shared_genes,
            "shared_enzymes": self.shared_enzymes,
            "unique_to_pathway1": self.unique_to_pathway1,
            "unique_to_pathway2": self.unique_to_pathway2,
            "jaccard_compounds": self.jaccard_compounds,
            "jaccard_reactions": self.jaccard_reactions,
        }


@dataclass
class MetaboliteProfile:
    """Metabolite profile showing pathway involvement."""

    compound_id: str
    name: Optional[str] = None
    formula: Optional[str] = None
    pathways: List[str] = field(default_factory=list)
    reactions_as_substrate: List[str] = field(default_factory=list)
    reactions_as_product: List[str] = field(default_factory=list)
    total_reactions: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "compound_id": self.compound_id,
            "name": self.name,
            "formula": self.formula,
            "pathways": self.pathways,
            "reactions_as_substrate": self.reactions_as_substrate,
            "reactions_as_product": self.reactions_as_product,
            "total_reactions": self.total_reactions,
        }


@dataclass
class PathwaySummary:
    """Summary statistics for a pathway."""

    pathway_id: str
    name: Optional[str] = None
    organism: Optional[str] = None
    gene_count: int = 0
    enzyme_count: int = 0
    reaction_count: int = 0
    compound_count: int = 0
    sub_pathway_count: int = 0
    super_pathway_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "name": self.name,
            "organism": self.organism,
            "gene_count": self.gene_count,
            "enzyme_count": self.enzyme_count,
            "reaction_count": self.reaction_count,
            "compound_count": self.compound_count,
            "sub_pathway_count": self.sub_pathway_count,
            "super_pathway_count": self.super_pathway_count,
        }


@dataclass
class OrganismStatistics:
    """Statistics for an organism database."""

    organism_id: str
    organism_name: Optional[str] = None
    pathway_count: int = 0
    gene_count: int = 0
    enzyme_count: int = 0
    reaction_count: int = 0
    compound_count: int = 0
    top_pathways: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "organism_name": self.organism_name,
            "pathway_count": self.pathway_count,
            "gene_count": self.gene_count,
            "enzyme_count": self.enzyme_count,
            "reaction_count": self.reaction_count,
            "compound_count": self.compound_count,
            "top_pathways": self.top_pathways,
        }


@dataclass
class CrossReference:
    """Cross-reference to external database."""

    source: str
    source_id: str
    target_db: str
    target_id: str
    relationship: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source": self.source,
            "source_id": self.source_id,
            "target_db": self.target_db,
            "target_id": self.target_id,
            "relationship": self.relationship,
        }


@dataclass
class ReactionNetwork:
    """Network of connected reactions."""

    central_compound: str
    reactions: List[ReactionInfo] = field(default_factory=list)
    upstream_compounds: List[str] = field(default_factory=list)
    downstream_compounds: List[str] = field(default_factory=list)
    enzymes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "central_compound": self.central_compound,
            "reactions": [r.to_dict() for r in self.reactions],
            "upstream_compounds": self.upstream_compounds,
            "downstream_compounds": self.downstream_compounds,
            "enzymes": self.enzymes,
        }


# Important plant metabolic pathway categories
PLANT_PATHWAY_CATEGORIES = {
    "photosynthesis": [
        "CALVIN-PWY",  # Calvin-Benson-Bassham cycle
        "PWY-1042",  # glycolysis IV (plant cytosol)
        "PWY-5484",  # photosynthesis light reactions
    ],
    "secondary_metabolism": [
        "PWY-5030",  # flavonoid biosynthesis
        "PWY-5046",  # phenylpropanoid biosynthesis
        "PWY-5035",  # anthocyanin biosynthesis
        "PWY-5154",  # isoflavonoid biosynthesis
        "PWY-5103",  # terpenoid backbone biosynthesis
    ],
    "nitrogen_metabolism": [
        "AMMASSIM-PWY",  # ammonia assimilation cycle
        "PWY-5004",  # glutamine biosynthesis
        "PWY-5005",  # asparagine biosynthesis
        "NITRATE-REDUCT-PWY",  # nitrate reduction
    ],
    "hormone_biosynthesis": [
        "PWY-5035",  # auxin biosynthesis
        "PWY-5034",  # cytokinin biosynthesis
        "PWY-5064",  # ethylene biosynthesis
        "PWY-5073",  # gibberellin biosynthesis
        "PWY-5084",  # abscisic acid biosynthesis
    ],
    "lipid_metabolism": [
        "PWY-401",  # fatty acid biosynthesis
        "PWY-5143",  # sphingolipid metabolism
    ],
    "carbohydrate_metabolism": [
        "GLYCOLYSIS",  # glycolysis
        "PWY-5046",  # gluconeogenesis
        "STARCH-BIOSYNTHESIS",  # starch biosynthesis
        "SUCROSE-BIOSYNTHESIS",  # sucrose biosynthesis
    ],
}


# =============================================================================
# Exceptions
# =============================================================================


class PMNError(Exception):
    """Base exception for PMN client errors."""

    pass


class PMNConnectionError(PMNError):
    """Connection error to PMN/BioCyc servers."""

    pass


class PMNAuthenticationError(PMNError):
    """Authentication error."""

    pass


class PMNQueryError(PMNError):
    """Query execution error."""

    pass


class PMNRateLimitError(PMNError):
    """Rate limit exceeded."""

    pass


class PMNParseError(PMNError):
    """Error parsing PMN response."""

    pass


class PMNNotFoundError(PMNError):
    """Resource not found."""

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

    def __init__(self, ttl: int = 300):
        self.ttl = ttl
        self.cache: Dict[str, Tuple[Any, datetime]] = {}
        self.lock = Lock()

    def make_key(self, *args, **kwargs) -> str:
        """Create a cache key from arguments."""
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True)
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
# PMN/BioCyc Client
# =============================================================================


class PMNClient:
    """
    Plant Metabolic Network (PMN) / BioCyc REST API client.

    Provides access to plant metabolic pathway data through the BioCyc web services.

    Features:
    - Search pathways, compounds, reactions, and genes
    - Get pathway details including genes, compounds, and reactions
    - Find pathways associated with a gene
    - Rate limiting (1 req/sec as recommended by BioCyc)
    - Response caching with configurable TTL
    - Automatic retries with exponential backoff
    - Session-based authentication support

    Example usage:
        # Basic usage
        client = PMNClient()

        # Search for pathways
        results = client.search_pathways("glycolysis", organism=PMNOrganism.ARACYC)

        # Get pathway details
        pathway = client.get_pathway("PWY-1042", organism=PMNOrganism.ARACYC)

        # Get genes in a pathway
        genes = client.get_genes_of_pathway("PWY-1042", organism=PMNOrganism.ARACYC)

        # Find pathways for a gene
        pathways = client.get_pathways_of_gene("AT1G01010", organism=PMNOrganism.ARACYC)

        # With authentication for full access
        client = PMNClient(config=PMNConfig(email="user@example.com", password="pass"))
    """

    def __init__(
        self,
        config: Optional[PMNConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize PMN/BioCyc client.

        Args:
            config: Optional custom configuration (uses defaults if not provided)
            enable_cache: Whether to enable response caching
        """
        self.config = config or PMNConfig()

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
                "User-Agent": f"{DEFAULT_TOOL_NAME}/1.0",
                "Accept": "application/xml, application/json, text/plain",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        # Authentication status
        self._authenticated = False

        logger.info(
            f"Initialized PMN client (organism: {self.config.default_organism.value}, "
            f"rate limit: {self.config.rate_limit} req/sec)"
        )

    def _authenticate(self) -> bool:
        """
        Authenticate with BioCyc servers.

        Returns:
            True if authentication successful
        """
        if not self.config.email or not self.config.password:
            logger.debug("No credentials provided, using unauthenticated access")
            return False

        if self._authenticated:
            return True

        try:
            response = self.session.post(
                f"{PMN_BASE_URL}/credentials/login/",
                data={
                    "email": self.config.email,
                    "password": self.config.password,
                },
                timeout=self.config.timeout,
            )

            if response.status_code == 200:
                self._authenticated = True
                logger.info("Successfully authenticated with BioCyc")
                return True
            else:
                logger.warning(f"Authentication failed: {response.status_code}")
                raise PMNAuthenticationError(
                    f"Authentication failed with status {response.status_code}"
                )
        except requests.exceptions.RequestException as e:
            logger.error(f"Authentication error: {e}")
            raise PMNAuthenticationError(f"Authentication request failed: {e}")

    def _get_organism_id(self, organism: Optional[Union[PMNOrganism, str]] = None) -> str:
        """Get organism ID string from various inputs."""
        if organism is None:
            return self.config.default_organism.value

        if isinstance(organism, PMNOrganism):
            return organism.value

        # Try to map string to organism
        organism_lower = organism.lower().strip()
        if organism_lower in ORGANISM_MAP:
            return ORGANISM_MAP[organism_lower].value

        # Return as-is if not found in map
        return organism.upper()

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        parse_format: str = "xml",
        require_auth: bool = False,
    ) -> Union[ET.Element, Dict, str]:
        """
        Make an HTTP request to BioCyc web services.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            parse_format: Response format ("xml", "json", or "text")
            require_auth: Whether authentication is required

        Returns:
            Parsed response (XML Element, dict, or string)

        Raises:
            PMNConnectionError: On connection failure
            PMNQueryError: On query error
            PMNParseError: On parsing error
        """
        url = f"{PMN_BASE_URL}/{endpoint.lstrip('/')}"

        # Authenticate if required
        if require_auth and self.config.email and not self._authenticated:
            self._authenticate()

        # Check cache
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache.make_key(url, params, parse_format)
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
                    data=params,
                    timeout=self.config.timeout,
                )

            # Handle HTTP errors
            if response.status_code == 404:
                raise PMNNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 401:
                raise PMNAuthenticationError("Authentication required")
            elif response.status_code == 429:
                raise PMNRateLimitError("Rate limit exceeded")

            response.raise_for_status()

            # Parse response based on format
            if parse_format == "xml":
                try:
                    # S314: expat>=2.4.1 blocks entity expansion; no external entities.
                    result = ET.fromstring(response.content)  # noqa: S314
                except ET.ParseError as e:
                    logger.error(f"XML parse error: {e}")
                    raise PMNParseError(f"Failed to parse XML response: {e}")
            elif parse_format == "json":
                try:
                    result = response.json()
                except json.JSONDecodeError as e:
                    logger.error(f"JSON parse error: {e}")
                    raise PMNParseError(f"Failed to parse JSON response: {e}")
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise PMNConnectionError(f"Failed to connect to BioCyc: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise PMNConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise PMNQueryError(f"HTTP error: {e}")

    def _make_api_request(
        self,
        function: str,
        object_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        additional_params: Optional[Dict[str, str]] = None,
    ) -> ET.Element:
        """
        Make a request to the BioCyc API function endpoint.

        Args:
            function: API function name (e.g., "genes-of-pathway")
            object_id: Object ID to query
            organism: Organism database

        Returns:
            Parsed XML response
        """
        org_id = self._get_organism_id(organism)
        full_id = f"{org_id}:{object_id}"

        params = {"fn": function, "id": full_id}
        if additional_params:
            params.update(additional_params)

        return self._make_request("apixml", params=params, parse_format="xml")

    def _extract_text(
        self, element: ET.Element, xpath: str, default: Optional[str] = None
    ) -> Optional[str]:
        """Extract text from an XML element."""
        found = element.find(xpath)
        if found is not None and found.text:
            return found.text.strip()
        return default

    def _extract_all_text(self, element: ET.Element, xpath: str) -> List[str]:
        """Extract text from all matching XML elements."""
        results = []
        for found in element.findall(xpath):
            if found.text:
                results.append(found.text.strip())
        return results

    # =========================================================================
    # Pathway Methods
    # =========================================================================

    def search_pathways(
        self,
        query: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        limit: int = 50,
    ) -> List[SearchResult]:
        """
        Search for pathways by name.

        Args:
            query: Search query (pathway name or partial name)
            organism: Organism database to search
            limit: Maximum number of results

        Returns:
            List of SearchResult objects
        """
        org_id = self._get_organism_id(organism)

        params = {
            "object": query,
            "class": "Pathway",
            "fmt": "json",
        }

        try:
            response = self._make_request(
                f"{org_id}/name-search",
                params=params,
                parse_format="json",
            )
        except PMNNotFoundError:
            return []

        results = []
        if isinstance(response, list):
            for item in response[:limit]:
                if isinstance(item, dict):
                    results.append(
                        SearchResult(
                            object_id=item.get("frameid", ""),
                            name=item.get("name", ""),
                            object_type="Pathway",
                            organism=org_id,
                        )
                    )
                elif isinstance(item, str):
                    results.append(
                        SearchResult(
                            object_id=item,
                            name=item,
                            object_type="Pathway",
                            organism=org_id,
                        )
                    )

        return results

    def get_pathway(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        detail_level: str = "full",
    ) -> Optional[PathwayInfo]:
        """
        Get detailed pathway information.

        Args:
            pathway_id: Pathway frame ID (e.g., "PWY-1042")
            organism: Organism database
            detail_level: Level of detail ("none", "low", "full")

        Returns:
            PathwayInfo object or None if not found
        """
        org_id = self._get_organism_id(organism)

        params = {
            f"{org_id}:{pathway_id}": "",
            "detail": detail_level,
        }

        try:
            root = self._make_request(
                "getxml",
                params=params,
                parse_format="xml",
            )
        except PMNNotFoundError:
            return None

        # Find the pathway element
        pathway_elem = root.find(".//Pathway")
        if pathway_elem is None:
            # Try to find any ptools object
            pathway_elem = root.find(".//*[@frameid]")
            if pathway_elem is None:
                return None

        pathway = PathwayInfo(
            pathway_id=pathway_elem.get("frameid", pathway_id),
            organism=org_id,
        )

        # Extract basic info
        pathway.name = self._extract_text(pathway_elem, ".//common-name")
        pathway.comment = self._extract_text(pathway_elem, ".//comment")

        # Synonyms
        pathway.synonyms = self._extract_all_text(pathway_elem, ".//synonym")

        # Taxonomic range
        pathway.taxonomic_range = self._extract_text(
            pathway_elem, ".//taxonomic-range/Organism/common-name"
        )

        # Super-pathways (pathways that contain this one)
        for super_pw in pathway_elem.findall(".//in-pathway/Pathway"):
            super_id = super_pw.get("frameid")
            if super_id:
                pathway.super_pathways.append(super_id)

        # Sub-pathways (pathways contained in this one)
        for sub_pw in pathway_elem.findall(".//sub-pathways/Pathway"):
            sub_id = sub_pw.get("frameid")
            if sub_id:
                pathway.sub_pathways.append(sub_id)

        return pathway

    def get_pathway_details(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> Dict[str, Any]:
        """
        Get comprehensive pathway details including genes, compounds, and reactions.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            Dict with pathway info, genes, compounds, reactions, and enzymes
        """
        pathway = self.get_pathway(pathway_id, organism)
        if not pathway:
            return {}

        genes = self.get_genes_of_pathway(pathway_id, organism)
        compounds = self.get_compounds_of_pathway(pathway_id, organism)
        reactions = self.get_reactions_of_pathway(pathway_id, organism)
        enzymes = self.get_enzymes_of_pathway(pathway_id, organism)

        return {
            "pathway": pathway.to_dict(),
            "genes": [g.to_dict() for g in genes],
            "compounds": [c.to_dict() for c in compounds],
            "reactions": [r.to_dict() for r in reactions],
            "enzymes": [e.to_dict() for e in enzymes],
        }

    def get_genes_of_pathway(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[GeneInfo]:
        """
        Get all genes associated with a pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            List of GeneInfo objects
        """
        try:
            root = self._make_api_request(
                "genes-of-pathway",
                pathway_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        genes = []
        for gene_elem in root.findall(".//Gene"):
            gene_id = gene_elem.get("frameid")
            if gene_id:
                gene = GeneInfo(
                    gene_id=gene_id,
                    organism=self._get_organism_id(organism),
                )
                gene.name = self._extract_text(gene_elem, ".//common-name")
                gene.accession = self._extract_text(gene_elem, ".//accession-1")
                gene.product = self._extract_text(gene_elem, ".//product/Protein/common-name")
                gene.synonyms = self._extract_all_text(gene_elem, ".//synonym")
                genes.append(gene)

        return genes

    def get_compounds_of_pathway(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[CompoundInfo]:
        """
        Get all compounds/metabolites in a pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            List of CompoundInfo objects
        """
        try:
            root = self._make_api_request(
                "compounds-of-pathway",
                pathway_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        compounds = []
        for cpd_elem in root.findall(".//Compound"):
            cpd_id = cpd_elem.get("frameid")
            if cpd_id:
                compound = CompoundInfo(compound_id=cpd_id)
                compound.name = self._extract_text(cpd_elem, ".//common-name")
                compound.formula = self._extract_text(cpd_elem, ".//molecular-formula")
                compound.smiles = self._extract_text(cpd_elem, ".//smiles")
                compound.inchi = self._extract_text(cpd_elem, ".//inchi")
                compound.synonyms = self._extract_all_text(cpd_elem, ".//synonym")

                # Extract molecular weight
                mw_text = self._extract_text(cpd_elem, ".//molecular-weight")
                if mw_text:
                    try:
                        compound.molecular_weight = float(mw_text)
                    except ValueError:
                        pass

                compounds.append(compound)

        return compounds

    def get_reactions_of_pathway(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[ReactionInfo]:
        """
        Get all reactions in a pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            List of ReactionInfo objects
        """
        org_id = self._get_organism_id(organism)

        # Get the pathway with full details to extract reactions
        params = {
            f"{org_id}:{pathway_id}": "",
            "detail": "full",
        }

        try:
            root = self._make_request(
                "getxml",
                params=params,
                parse_format="xml",
            )
        except PMNNotFoundError:
            return []

        reactions = []
        for rxn_elem in root.findall(".//Reaction"):
            rxn_id = rxn_elem.get("frameid")
            if rxn_id:
                reaction = ReactionInfo(reaction_id=rxn_id)
                reaction.name = self._extract_text(rxn_elem, ".//common-name")
                reaction.ec_number = self._extract_text(rxn_elem, ".//ec-number")
                reaction.direction = self._extract_text(rxn_elem, ".//reaction-direction")

                # Extract substrates (left side)
                for left in rxn_elem.findall(".//left/Compound"):
                    left_id = left.get("frameid")
                    if left_id:
                        reaction.substrates.append(left_id)

                # Extract products (right side)
                for right in rxn_elem.findall(".//right/Compound"):
                    right_id = right.get("frameid")
                    if right_id:
                        reaction.products.append(right_id)

                # Extract enzymes
                for enz in rxn_elem.findall(
                    ".//enzymatic-reaction/Enzymatic-Reaction/enzyme/Protein"
                ):
                    enz_id = enz.get("frameid")
                    if enz_id:
                        reaction.enzymes.append(enz_id)

                reactions.append(reaction)

        return reactions

    def get_enzymes_of_pathway(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[EnzymeInfo]:
        """
        Get all enzymes in a pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            List of EnzymeInfo objects
        """
        try:
            root = self._make_api_request(
                "enzymes-of-pathway",
                pathway_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        enzymes = []
        for enz_elem in root.findall(".//Protein"):
            enz_id = enz_elem.get("frameid")
            if enz_id:
                enzyme = EnzymeInfo(enzyme_id=enz_id)
                enzyme.name = self._extract_text(enz_elem, ".//common-name")
                enzyme.ec_number = self._extract_text(enz_elem, ".//ec-number")
                enzyme.synonyms = self._extract_all_text(enz_elem, ".//synonym")

                # Extract associated gene
                gene_elem = enz_elem.find(".//gene/Gene")
                if gene_elem is not None:
                    enzyme.gene = gene_elem.get("frameid")

                # Extract UniProt ID from dblinks
                for dblink in enz_elem.findall(".//dblink"):
                    db_name = self._extract_text(dblink, ".//dblink-db")
                    db_id = self._extract_text(dblink, ".//dblink-oid")
                    if db_name and db_name.upper() == "UNIPROT" and db_id:
                        enzyme.uniprot_id = db_id
                        break

                enzymes.append(enzyme)

        return enzymes

    # =========================================================================
    # Gene Methods
    # =========================================================================

    def search_genes(
        self,
        query: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        limit: int = 50,
    ) -> List[SearchResult]:
        """
        Search for genes by name or accession.

        Args:
            query: Search query (gene name, symbol, or accession)
            organism: Organism database to search
            limit: Maximum number of results

        Returns:
            List of SearchResult objects
        """
        org_id = self._get_organism_id(organism)

        params = {
            "object": query,
            "class": "Gene",
            "fmt": "json",
        }

        try:
            response = self._make_request(
                f"{org_id}/name-search",
                params=params,
                parse_format="json",
            )
        except PMNNotFoundError:
            return []

        results = []
        if isinstance(response, list):
            for item in response[:limit]:
                if isinstance(item, dict):
                    results.append(
                        SearchResult(
                            object_id=item.get("frameid", ""),
                            name=item.get("name", ""),
                            object_type="Gene",
                            organism=org_id,
                        )
                    )
                elif isinstance(item, str):
                    results.append(
                        SearchResult(
                            object_id=item,
                            name=item,
                            object_type="Gene",
                            organism=org_id,
                        )
                    )

        return results

    def get_gene(
        self,
        gene_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> Optional[GeneInfo]:
        """
        Get detailed gene information.

        Args:
            gene_id: Gene frame ID or accession
            organism: Organism database

        Returns:
            GeneInfo object or None if not found
        """
        org_id = self._get_organism_id(organism)

        params = {
            f"{org_id}:{gene_id}": "",
            "detail": "full",
        }

        try:
            root = self._make_request(
                "getxml",
                params=params,
                parse_format="xml",
            )
        except PMNNotFoundError:
            return None

        gene_elem = root.find(".//Gene")
        if gene_elem is None:
            return None

        gene = GeneInfo(
            gene_id=gene_elem.get("frameid", gene_id),
            organism=org_id,
        )

        gene.name = self._extract_text(gene_elem, ".//common-name")
        gene.accession = self._extract_text(gene_elem, ".//accession-1")
        gene.product = self._extract_text(gene_elem, ".//product/Protein/common-name")
        gene.synonyms = self._extract_all_text(gene_elem, ".//synonym")
        gene.comment = self._extract_text(gene_elem, ".//comment")

        # Genomic location
        gene.chromosome = self._extract_text(gene_elem, ".//transcription-direction")
        left_pos = self._extract_text(gene_elem, ".//left-end-position")
        right_pos = self._extract_text(gene_elem, ".//right-end-position")
        if left_pos:
            try:
                gene.start_position = int(left_pos)
            except ValueError:
                pass
        if right_pos:
            try:
                gene.end_position = int(right_pos)
            except ValueError:
                pass

        return gene

    def get_pathways_of_gene(
        self,
        gene_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get all pathways that a gene participates in.

        Args:
            gene_id: Gene frame ID or accession
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        try:
            root = self._make_api_request(
                "pathways-of-gene",
                gene_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        pathways = []
        for pw_elem in root.findall(".//Pathway"):
            pw_id = pw_elem.get("frameid")
            if pw_id:
                pathway = PathwayInfo(
                    pathway_id=pw_id,
                    organism=self._get_organism_id(organism),
                )
                pathway.name = self._extract_text(pw_elem, ".//common-name")
                pathway.synonyms = self._extract_all_text(pw_elem, ".//synonym")
                pathways.append(pathway)

        return pathways

    def get_enzymes_of_gene(
        self,
        gene_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[EnzymeInfo]:
        """
        Get enzymes encoded by a gene.

        Args:
            gene_id: Gene frame ID
            organism: Organism database

        Returns:
            List of EnzymeInfo objects
        """
        try:
            root = self._make_api_request(
                "enzymes-of-gene",
                gene_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        enzymes = []
        for enz_elem in root.findall(".//Protein"):
            enz_id = enz_elem.get("frameid")
            if enz_id:
                enzyme = EnzymeInfo(enzyme_id=enz_id)
                enzyme.name = self._extract_text(enz_elem, ".//common-name")
                enzyme.gene = gene_id
                enzyme.synonyms = self._extract_all_text(enz_elem, ".//synonym")
                enzymes.append(enzyme)

        return enzymes

    def get_reactions_of_gene(
        self,
        gene_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[ReactionInfo]:
        """
        Get reactions catalyzed by enzymes encoded by a gene.

        Args:
            gene_id: Gene frame ID
            organism: Organism database

        Returns:
            List of ReactionInfo objects
        """
        try:
            root = self._make_api_request(
                "reactions-of-gene",
                gene_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        reactions = []
        for rxn_elem in root.findall(".//Reaction"):
            rxn_id = rxn_elem.get("frameid")
            if rxn_id:
                reaction = ReactionInfo(reaction_id=rxn_id)
                reaction.name = self._extract_text(rxn_elem, ".//common-name")
                reaction.ec_number = self._extract_text(rxn_elem, ".//ec-number")
                reactions.append(reaction)

        return reactions

    # =========================================================================
    # Compound Methods
    # =========================================================================

    def search_compounds(
        self,
        query: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        limit: int = 50,
    ) -> List[SearchResult]:
        """
        Search for compounds/metabolites by name.

        Args:
            query: Search query (compound name)
            organism: Organism database to search
            limit: Maximum number of results

        Returns:
            List of SearchResult objects
        """
        org_id = self._get_organism_id(organism)

        params = {
            "object": query,
            "class": "Compound",
            "fmt": "json",
        }

        try:
            response = self._make_request(
                f"{org_id}/name-search",
                params=params,
                parse_format="json",
            )
        except PMNNotFoundError:
            return []

        results = []
        if isinstance(response, list):
            for item in response[:limit]:
                if isinstance(item, dict):
                    results.append(
                        SearchResult(
                            object_id=item.get("frameid", ""),
                            name=item.get("name", ""),
                            object_type="Compound",
                            organism=org_id,
                        )
                    )
                elif isinstance(item, str):
                    results.append(
                        SearchResult(
                            object_id=item,
                            name=item,
                            object_type="Compound",
                            organism=org_id,
                        )
                    )

        return results

    def get_compound(
        self,
        compound_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> Optional[CompoundInfo]:
        """
        Get detailed compound information.

        Args:
            compound_id: Compound frame ID
            organism: Organism database

        Returns:
            CompoundInfo object or None if not found
        """
        org_id = self._get_organism_id(organism)

        params = {
            f"{org_id}:{compound_id}": "",
            "detail": "full",
        }

        try:
            root = self._make_request(
                "getxml",
                params=params,
                parse_format="xml",
            )
        except PMNNotFoundError:
            return None

        cpd_elem = root.find(".//Compound")
        if cpd_elem is None:
            return None

        compound = CompoundInfo(
            compound_id=cpd_elem.get("frameid", compound_id),
        )

        compound.name = self._extract_text(cpd_elem, ".//common-name")
        compound.formula = self._extract_text(cpd_elem, ".//molecular-formula")
        compound.smiles = self._extract_text(cpd_elem, ".//smiles")
        compound.inchi = self._extract_text(cpd_elem, ".//inchi")
        compound.inchi_key = self._extract_text(cpd_elem, ".//inchi-key")
        compound.comment = self._extract_text(cpd_elem, ".//comment")
        compound.synonyms = self._extract_all_text(cpd_elem, ".//synonym")

        # Molecular weights
        mw_text = self._extract_text(cpd_elem, ".//molecular-weight")
        if mw_text:
            try:
                compound.molecular_weight = float(mw_text)
            except ValueError:
                pass

        mono_mw_text = self._extract_text(cpd_elem, ".//monoisotopic-mw")
        if mono_mw_text:
            try:
                compound.monoisotopic_weight = float(mono_mw_text)
            except ValueError:
                pass

        # External references
        for dblink in cpd_elem.findall(".//dblink"):
            db_name = self._extract_text(dblink, ".//dblink-db")
            db_id = self._extract_text(dblink, ".//dblink-oid")
            if db_name and db_id:
                db_name_upper = db_name.upper()
                if db_name_upper == "LIGAND-CPD" or db_name_upper == "KEGG":
                    compound.kegg_id = db_id
                elif db_name_upper == "PUBCHEM":
                    compound.pubchem_id = db_id
                elif db_name_upper == "CHEBI":
                    compound.chebi_id = db_id

        return compound

    def search_by_formula(
        self,
        formula: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[CompoundInfo]:
        """
        Search for compounds by molecular formula.

        Args:
            formula: Molecular formula (e.g., "C6H12O6")
            organism: Organism database

        Returns:
            List of CompoundInfo objects
        """
        org_id = self._get_organism_id(organism)

        params = {"cfs": formula}

        try:
            response = self._make_request(
                f"{org_id}/CF",
                params=params,
                parse_format="text",
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        compounds = []
        if isinstance(response, str):
            # Parse tab-delimited response
            lines = response.strip().split("\n")
            for line in lines:
                if line and not line.startswith("#"):
                    parts = line.split("\t")
                    if parts:
                        compound = CompoundInfo(
                            compound_id=parts[0],
                            name=parts[1] if len(parts) > 1 else None,
                            formula=formula,
                        )
                        compounds.append(compound)

        return compounds

    def get_reactions_of_compound(
        self,
        compound_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[ReactionInfo]:
        """
        Get reactions involving a compound.

        Args:
            compound_id: Compound frame ID
            organism: Organism database

        Returns:
            List of ReactionInfo objects
        """
        try:
            root = self._make_api_request(
                "reactions-of-compound",
                compound_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        reactions = []
        for rxn_elem in root.findall(".//Reaction"):
            rxn_id = rxn_elem.get("frameid")
            if rxn_id:
                reaction = ReactionInfo(reaction_id=rxn_id)
                reaction.name = self._extract_text(rxn_elem, ".//common-name")
                reaction.ec_number = self._extract_text(rxn_elem, ".//ec-number")
                reactions.append(reaction)

        return reactions

    def get_pathways_of_compound(
        self,
        compound_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get pathways containing a compound.

        Args:
            compound_id: Compound frame ID
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        try:
            root = self._make_api_request(
                "pathways-of-compound",
                compound_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        pathways = []
        for pw_elem in root.findall(".//Pathway"):
            pw_id = pw_elem.get("frameid")
            if pw_id:
                pathway = PathwayInfo(
                    pathway_id=pw_id,
                    organism=self._get_organism_id(organism),
                )
                pathway.name = self._extract_text(pw_elem, ".//common-name")
                pathways.append(pathway)

        return pathways

    # =========================================================================
    # Reaction Methods
    # =========================================================================

    def search_reactions(
        self,
        query: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        limit: int = 50,
    ) -> List[SearchResult]:
        """
        Search for reactions by name or EC number.

        Args:
            query: Search query (reaction name or EC number)
            organism: Organism database to search
            limit: Maximum number of results

        Returns:
            List of SearchResult objects
        """
        org_id = self._get_organism_id(organism)

        params = {
            "object": query,
            "class": "Reaction",
            "fmt": "json",
        }

        try:
            response = self._make_request(
                f"{org_id}/name-search",
                params=params,
                parse_format="json",
            )
        except PMNNotFoundError:
            return []

        results = []
        if isinstance(response, list):
            for item in response[:limit]:
                if isinstance(item, dict):
                    results.append(
                        SearchResult(
                            object_id=item.get("frameid", ""),
                            name=item.get("name", ""),
                            object_type="Reaction",
                            organism=org_id,
                        )
                    )
                elif isinstance(item, str):
                    results.append(
                        SearchResult(
                            object_id=item,
                            name=item,
                            object_type="Reaction",
                            organism=org_id,
                        )
                    )

        return results

    def get_reaction(
        self,
        reaction_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> Optional[ReactionInfo]:
        """
        Get detailed reaction information.

        Args:
            reaction_id: Reaction frame ID
            organism: Organism database

        Returns:
            ReactionInfo object or None if not found
        """
        org_id = self._get_organism_id(organism)

        params = {
            f"{org_id}:{reaction_id}": "",
            "detail": "full",
        }

        try:
            root = self._make_request(
                "getxml",
                params=params,
                parse_format="xml",
            )
        except PMNNotFoundError:
            return None

        rxn_elem = root.find(".//Reaction")
        if rxn_elem is None:
            return None

        reaction = ReactionInfo(
            reaction_id=rxn_elem.get("frameid", reaction_id),
        )

        reaction.name = self._extract_text(rxn_elem, ".//common-name")
        reaction.ec_number = self._extract_text(rxn_elem, ".//ec-number")
        reaction.direction = self._extract_text(rxn_elem, ".//reaction-direction")
        reaction.comment = self._extract_text(rxn_elem, ".//comment")

        # Balanced and spontaneous flags
        balanced = self._extract_text(rxn_elem, ".//balanced")
        if balanced:
            reaction.balanced = balanced.lower() == "true"

        spontaneous = self._extract_text(rxn_elem, ".//spontaneous")
        if spontaneous:
            reaction.spontaneous = spontaneous.lower() == "true"

        # Substrates (left side)
        for left in rxn_elem.findall(".//left/Compound"):
            left_id = left.get("frameid")
            if left_id:
                reaction.substrates.append(left_id)

        # Products (right side)
        for right in rxn_elem.findall(".//right/Compound"):
            right_id = right.get("frameid")
            if right_id:
                reaction.products.append(right_id)

        # Enzymes
        for enz_rxn in rxn_elem.findall(".//enzymatic-reaction/Enzymatic-Reaction"):
            enz = enz_rxn.find(".//enzyme/Protein")
            if enz is not None:
                enz_id = enz.get("frameid")
                if enz_id:
                    reaction.enzymes.append(enz_id)

        # Pathways
        for pw in rxn_elem.findall(".//in-pathway/Pathway"):
            pw_id = pw.get("frameid")
            if pw_id:
                reaction.pathways.append(pw_id)

        return reaction

    def get_enzymes_of_reaction(
        self,
        reaction_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[EnzymeInfo]:
        """
        Get enzymes that catalyze a reaction.

        Args:
            reaction_id: Reaction frame ID
            organism: Organism database

        Returns:
            List of EnzymeInfo objects
        """
        try:
            root = self._make_api_request(
                "enzymes-of-reaction",
                reaction_id,
                organism,
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        enzymes = []
        for enz_elem in root.findall(".//Protein"):
            enz_id = enz_elem.get("frameid")
            if enz_id:
                enzyme = EnzymeInfo(enzyme_id=enz_id)
                enzyme.name = self._extract_text(enz_elem, ".//common-name")
                enzyme.synonyms = self._extract_all_text(enz_elem, ".//synonym")
                enzymes.append(enzyme)

        return enzymes

    # =========================================================================
    # Foreign ID Lookup
    # =========================================================================

    def lookup_by_foreign_id(
        self,
        database: str,
        foreign_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[SearchResult]:
        """
        Look up BioCyc objects by external database ID.

        Supported databases include: KEGG, UniProt, TAIR, Entrez, etc.

        Args:
            database: External database name (e.g., "KEGG", "UNIPROT")
            foreign_id: ID in the external database
            organism: Organism database

        Returns:
            List of SearchResult objects
        """
        org_id = self._get_organism_id(organism)

        params = {"ids": f"{database}:{foreign_id}"}

        try:
            response = self._make_request(
                f"{org_id}/foreignid",
                params=params,
                parse_format="text",
            )
        except (PMNNotFoundError, PMNQueryError):
            return []

        results = []
        if isinstance(response, str):
            lines = response.strip().split("\n")
            for line in lines:
                if line and not line.startswith("#"):
                    parts = line.split("\t")
                    if len(parts) >= 2:
                        results.append(
                            SearchResult(
                                object_id=parts[0],
                                name=parts[1] if len(parts) > 1 else None,
                                object_type=parts[2] if len(parts) > 2 else None,
                                organism=org_id,
                            )
                        )

        return results

    def lookup_by_kegg_id(
        self,
        kegg_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[SearchResult]:
        """
        Look up BioCyc objects by KEGG ID.

        Args:
            kegg_id: KEGG compound or pathway ID
            organism: Organism database

        Returns:
            List of SearchResult objects
        """
        return self.lookup_by_foreign_id("KEGG", kegg_id, organism)

    def lookup_by_uniprot_id(
        self,
        uniprot_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[SearchResult]:
        """
        Look up BioCyc objects by UniProt ID.

        Args:
            uniprot_id: UniProt accession
            organism: Organism database

        Returns:
            List of SearchResult objects
        """
        return self.lookup_by_foreign_id("UNIPROT", uniprot_id, organism)

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_organism_list(self) -> List[Dict[str, str]]:
        """
        Get list of available organism databases.

        Returns:
            List of dicts with organism info
        """
        organisms = []
        for organism in PMNOrganism:
            organisms.append(
                {
                    "id": organism.value,
                    "name": organism.name,
                }
            )
        return organisms

    def ping(self) -> bool:
        """
        Check if the BioCyc API is available.

        Returns:
            True if API is available
        """
        try:
            # Try to get a simple pathway from MetaCyc
            self._make_request(
                "getxml",
                params={"META:GLYCOLYSIS": "", "detail": "none"},
                parse_format="xml",
            )
            return True
        except PMNError:
            return False

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    # =========================================================================
    # Enhanced Batch Operations with Error Tracking
    # =========================================================================

    def get_pathways_batch(
        self,
        pathway_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> BatchResult:
        """
        Get multiple pathways with error tracking.

        Args:
            pathway_ids: List of pathway frame IDs
            organism: Organism database

        Returns:
            BatchResult with pathway data
        """
        results = {}
        errors = {}

        for pathway_id in pathway_ids:
            try:
                pathway = self.get_pathway(pathway_id, organism)
                if pathway:
                    results[pathway_id] = pathway.to_dict()
                else:
                    errors[pathway_id] = "Pathway not found"
            except Exception as e:
                errors[pathway_id] = str(e)

        return BatchResult(
            total_requested=len(pathway_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_genes_batch(
        self,
        gene_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> BatchResult:
        """
        Get multiple genes with error tracking.

        Args:
            gene_ids: List of gene frame IDs
            organism: Organism database

        Returns:
            BatchResult with gene data
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, organism)
                if gene:
                    results[gene_id] = gene.to_dict()
                else:
                    errors[gene_id] = "Gene not found"
            except Exception as e:
                errors[gene_id] = str(e)

        return BatchResult(
            total_requested=len(gene_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_compounds_batch(
        self,
        compound_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> BatchResult:
        """
        Get multiple compounds with error tracking.

        Args:
            compound_ids: List of compound frame IDs
            organism: Organism database

        Returns:
            BatchResult with compound data
        """
        results = {}
        errors = {}

        for compound_id in compound_ids:
            try:
                compound = self.get_compound(compound_id, organism)
                if compound:
                    results[compound_id] = compound.to_dict()
                else:
                    errors[compound_id] = "Compound not found"
            except Exception as e:
                errors[compound_id] = str(e)

        return BatchResult(
            total_requested=len(compound_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_reactions_batch(
        self,
        reaction_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> BatchResult:
        """
        Get multiple reactions with error tracking.

        Args:
            reaction_ids: List of reaction frame IDs
            organism: Organism database

        Returns:
            BatchResult with reaction data
        """
        results = {}
        errors = {}

        for reaction_id in reaction_ids:
            try:
                reaction = self.get_reaction(reaction_id, organism)
                if reaction:
                    results[reaction_id] = reaction.to_dict()
                else:
                    errors[reaction_id] = "Reaction not found"
            except Exception as e:
                errors[reaction_id] = str(e)

        return BatchResult(
            total_requested=len(reaction_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def search_batch(
        self,
        queries: List[str],
        object_type: str = "Pathway",
        organism: Optional[Union[PMNOrganism, str]] = None,
        limit_per_query: int = 20,
    ) -> BatchResult:
        """
        Search multiple queries with error tracking.

        Args:
            queries: List of search queries
            object_type: Type to search (Pathway, Gene, Compound, Reaction)
            organism: Organism database
            limit_per_query: Maximum results per query

        Returns:
            BatchResult with search results
        """
        results = {}
        errors = {}

        for query in queries:
            try:
                if object_type == "Pathway":
                    search_results = self.search_pathways(query, organism, limit=limit_per_query)
                elif object_type == "Gene":
                    search_results = self.search_genes(query, organism, limit=limit_per_query)
                elif object_type == "Compound":
                    search_results = self.search_compounds(query, organism, limit=limit_per_query)
                elif object_type == "Reaction":
                    search_results = self.search_reactions(query, organism, limit=limit_per_query)
                else:
                    errors[query] = f"Unknown object type: {object_type}"
                    continue

                results[query] = [r.to_dict() for r in search_results]
            except Exception as e:
                errors[query] = str(e)

        return BatchResult(
            total_requested=len(queries),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_pathway_json(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        include_details: bool = True,
    ) -> str:
        """
        Export pathway in JSON format.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database
            include_details: Whether to include genes, compounds, reactions

        Returns:
            JSON formatted string
        """
        pathway = self.get_pathway(pathway_id, organism)
        if not pathway:
            return json.dumps({"error": f"Pathway not found: {pathway_id}"})

        export_data = {
            "source": "PMN/BioCyc",
            "export_date": datetime.now().isoformat(),
            "pathway": pathway.to_dict(),
        }

        if include_details:
            export_data["genes"] = [
                g.to_dict() for g in self.get_genes_of_pathway(pathway_id, organism)
            ]
            export_data["compounds"] = [
                c.to_dict() for c in self.get_compounds_of_pathway(pathway_id, organism)
            ]
            export_data["reactions"] = [
                r.to_dict() for r in self.get_reactions_of_pathway(pathway_id, organism)
            ]
            export_data["enzymes"] = [
                e.to_dict() for e in self.get_enzymes_of_pathway(pathway_id, organism)
            ]

        return json.dumps(export_data, indent=2)

    def export_pathways_tsv(
        self,
        pathway_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> str:
        """
        Export pathways in TSV format.

        Args:
            pathway_ids: List of pathway frame IDs
            organism: Organism database

        Returns:
            TSV formatted string
        """
        headers = [
            "pathway_id",
            "name",
            "organism",
            "comment",
            "gene_count",
            "enzyme_count",
            "reaction_count",
            "compound_count",
        ]
        lines = ["\t".join(headers)]

        for pathway_id in pathway_ids:
            pathway = self.get_pathway(pathway_id, organism)
            if not pathway:
                continue

            genes = self.get_genes_of_pathway(pathway_id, organism)
            enzymes = self.get_enzymes_of_pathway(pathway_id, organism)
            reactions = self.get_reactions_of_pathway(pathway_id, organism)
            compounds = self.get_compounds_of_pathway(pathway_id, organism)

            comment = (pathway.comment or "").replace("\t", " ").replace("\n", " ")[:200]

            row = [
                pathway.pathway_id,
                pathway.name or "",
                pathway.organism or "",
                comment,
                str(len(genes)),
                str(len(enzymes)),
                str(len(reactions)),
                str(len(compounds)),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_compounds_tsv(
        self,
        compound_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> str:
        """
        Export compounds in TSV format.

        Args:
            compound_ids: List of compound frame IDs
            organism: Organism database

        Returns:
            TSV formatted string
        """
        headers = [
            "compound_id",
            "name",
            "formula",
            "molecular_weight",
            "smiles",
            "inchi",
            "kegg_id",
            "chebi_id",
        ]
        lines = ["\t".join(headers)]

        for compound_id in compound_ids:
            compound = self.get_compound(compound_id, organism)
            if not compound:
                continue

            row = [
                compound.compound_id,
                compound.name or "",
                compound.formula or "",
                str(compound.molecular_weight) if compound.molecular_weight else "",
                compound.smiles or "",
                compound.inchi or "",
                compound.kegg_id or "",
                compound.chebi_id or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_reactions_tsv(
        self,
        reaction_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> str:
        """
        Export reactions in TSV format.

        Args:
            reaction_ids: List of reaction frame IDs
            organism: Organism database

        Returns:
            TSV formatted string
        """
        headers = [
            "reaction_id",
            "name",
            "ec_number",
            "direction",
            "substrates",
            "products",
            "enzymes",
            "pathways",
        ]
        lines = ["\t".join(headers)]

        for reaction_id in reaction_ids:
            reaction = self.get_reaction(reaction_id, organism)
            if not reaction:
                continue

            row = [
                reaction.reaction_id,
                reaction.name or "",
                reaction.ec_number or "",
                reaction.direction or "",
                ";".join(reaction.substrates),
                ";".join(reaction.products),
                ";".join(reaction.enzymes),
                ";".join(reaction.pathways),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genes_tsv(
        self,
        gene_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> str:
        """
        Export genes in TSV format.

        Args:
            gene_ids: List of gene frame IDs
            organism: Organism database

        Returns:
            TSV formatted string
        """
        headers = ["gene_id", "name", "accession", "product", "organism", "pathways", "reactions"]
        lines = ["\t".join(headers)]

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id, organism)
            if not gene:
                continue

            pathways = self.get_pathways_of_gene(gene_id, organism)
            reactions = self.get_reactions_of_gene(gene_id, organism)

            row = [
                gene.gene_id,
                gene.name or "",
                gene.accession or "",
                gene.product or "",
                gene.organism or "",
                ";".join(p.pathway_id for p in pathways),
                ";".join(r.reaction_id for r in reactions),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_pathway_sbml_lite(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> str:
        """
        Export pathway in simplified SBML-like XML format.

        Note: This is a simplified export, not full SBML compliance.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            XML formatted string
        """
        pathway = self.get_pathway(pathway_id, organism)
        if not pathway:
            return f"<!-- Pathway not found: {pathway_id} -->"

        compounds = self.get_compounds_of_pathway(pathway_id, organism)
        reactions = self.get_reactions_of_pathway(pathway_id, organism)

        lines = ['<?xml version="1.0" encoding="UTF-8"?>']
        lines.append(
            f'<pathway id="{pathway.pathway_id}" name="{pathway.name or pathway_id}" source="PMN">'
        )

        # Species (compounds)
        lines.append("  <listOfSpecies>")
        for cpd in compounds:
            formula_attr = f' formula="{cpd.formula}"' if cpd.formula else ""
            lines.append(
                f'    <species id="{cpd.compound_id}" name="{cpd.name or cpd.compound_id}"{formula_attr}/>'
            )
        lines.append("  </listOfSpecies>")

        # Reactions
        lines.append("  <listOfReactions>")
        for rxn in reactions:
            ec_attr = f' ec="{rxn.ec_number}"' if rxn.ec_number else ""
            lines.append(
                f'    <reaction id="{rxn.reaction_id}" name="{rxn.name or rxn.reaction_id}"{ec_attr}>'
            )

            if rxn.substrates:
                lines.append("      <listOfReactants>")
                for sub in rxn.substrates:
                    lines.append(f'        <speciesReference species="{sub}"/>')
                lines.append("      </listOfReactants>")

            if rxn.products:
                lines.append("      <listOfProducts>")
                for prod in rxn.products:
                    lines.append(f'        <speciesReference species="{prod}"/>')
                lines.append("      </listOfProducts>")

            lines.append("    </reaction>")
        lines.append("  </listOfReactions>")

        lines.append("</pathway>")
        return "\n".join(lines)

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_pathway_summary(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> PathwaySummary:
        """
        Get summary statistics for a pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database

        Returns:
            PathwaySummary object
        """
        pathway = self.get_pathway(pathway_id, organism)
        if not pathway:
            return PathwaySummary(pathway_id=pathway_id)

        genes = self.get_genes_of_pathway(pathway_id, organism)
        enzymes = self.get_enzymes_of_pathway(pathway_id, organism)
        reactions = self.get_reactions_of_pathway(pathway_id, organism)
        compounds = self.get_compounds_of_pathway(pathway_id, organism)

        return PathwaySummary(
            pathway_id=pathway_id,
            name=pathway.name,
            organism=pathway.organism,
            gene_count=len(genes),
            enzyme_count=len(enzymes),
            reaction_count=len(reactions),
            compound_count=len(compounds),
            sub_pathway_count=len(pathway.sub_pathways),
            super_pathway_count=len(pathway.super_pathways),
        )

    def get_multiple_pathway_summaries(
        self,
        pathway_ids: List[str],
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwaySummary]:
        """
        Get summaries for multiple pathways.

        Args:
            pathway_ids: List of pathway frame IDs
            organism: Organism database

        Returns:
            List of PathwaySummary objects
        """
        summaries = []
        for pathway_id in pathway_ids:
            summary = self.get_pathway_summary(pathway_id, organism)
            summaries.append(summary)
        return summaries

    def get_metabolite_profile(
        self,
        compound_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> MetaboliteProfile:
        """
        Get metabolite profile showing pathway involvement.

        Args:
            compound_id: Compound frame ID
            organism: Organism database

        Returns:
            MetaboliteProfile object
        """
        compound = self.get_compound(compound_id, organism)
        pathways = self.get_pathways_of_compound(compound_id, organism)
        reactions = self.get_reactions_of_compound(compound_id, organism)

        substrates = []
        products = []
        for rxn in reactions:
            full_rxn = self.get_reaction(rxn.reaction_id, organism)
            if full_rxn:
                if compound_id in full_rxn.substrates:
                    substrates.append(rxn.reaction_id)
                if compound_id in full_rxn.products:
                    products.append(rxn.reaction_id)

        return MetaboliteProfile(
            compound_id=compound_id,
            name=compound.name if compound else None,
            formula=compound.formula if compound else None,
            pathways=[p.pathway_id for p in pathways],
            reactions_as_substrate=substrates,
            reactions_as_product=products,
            total_reactions=len(reactions),
        )

    # =========================================================================
    # Pathway Comparison and Analysis
    # =========================================================================

    def compare_pathways(
        self,
        pathway_id1: str,
        pathway_id2: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> PathwayComparison:
        """
        Compare two pathways to find shared and unique components.

        Args:
            pathway_id1: First pathway frame ID
            pathway_id2: Second pathway frame ID
            organism: Organism database

        Returns:
            PathwayComparison object
        """
        # Get components of pathway 1
        compounds1 = {c.compound_id for c in self.get_compounds_of_pathway(pathway_id1, organism)}
        reactions1 = {r.reaction_id for r in self.get_reactions_of_pathway(pathway_id1, organism)}
        genes1 = {g.gene_id for g in self.get_genes_of_pathway(pathway_id1, organism)}
        enzymes1 = {e.enzyme_id for e in self.get_enzymes_of_pathway(pathway_id1, organism)}

        # Get components of pathway 2
        compounds2 = {c.compound_id for c in self.get_compounds_of_pathway(pathway_id2, organism)}
        reactions2 = {r.reaction_id for r in self.get_reactions_of_pathway(pathway_id2, organism)}
        genes2 = {g.gene_id for g in self.get_genes_of_pathway(pathway_id2, organism)}
        enzymes2 = {e.enzyme_id for e in self.get_enzymes_of_pathway(pathway_id2, organism)}

        # Calculate shared and unique
        shared_compounds = compounds1 & compounds2
        shared_reactions = reactions1 & reactions2
        shared_genes = genes1 & genes2
        shared_enzymes = enzymes1 & enzymes2

        comparison = PathwayComparison(
            pathway1_id=pathway_id1,
            pathway2_id=pathway_id2,
            shared_compounds=list(shared_compounds),
            shared_reactions=list(shared_reactions),
            shared_genes=list(shared_genes),
            shared_enzymes=list(shared_enzymes),
            unique_to_pathway1={
                "compounds": list(compounds1 - compounds2),
                "reactions": list(reactions1 - reactions2),
                "genes": list(genes1 - genes2),
            },
            unique_to_pathway2={
                "compounds": list(compounds2 - compounds1),
                "reactions": list(reactions2 - reactions1),
                "genes": list(genes2 - genes1),
            },
        )

        # Calculate Jaccard similarity
        if compounds1 | compounds2:
            comparison.jaccard_compounds = len(shared_compounds) / len(compounds1 | compounds2)
        if reactions1 | reactions2:
            comparison.jaccard_reactions = len(shared_reactions) / len(reactions1 | reactions2)

        return comparison

    def find_connected_pathways(
        self,
        pathway_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
        min_shared_compounds: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find pathways that share compounds with the given pathway.

        Args:
            pathway_id: Pathway frame ID
            organism: Organism database
            min_shared_compounds: Minimum shared compounds to be considered connected

        Returns:
            List of connected pathway info dicts
        """
        # Get compounds of the source pathway
        source_compounds = {
            c.compound_id for c in self.get_compounds_of_pathway(pathway_id, organism)
        }

        connected = []
        for cpd_id in source_compounds:
            # Find other pathways containing this compound
            cpd_pathways = self.get_pathways_of_compound(cpd_id, organism)
            for pw in cpd_pathways:
                if pw.pathway_id != pathway_id:
                    # Check how many compounds are shared
                    pw_compounds = {
                        c.compound_id
                        for c in self.get_compounds_of_pathway(pw.pathway_id, organism)
                    }
                    shared = source_compounds & pw_compounds

                    if len(shared) >= min_shared_compounds:
                        connected.append(
                            {
                                "pathway_id": pw.pathway_id,
                                "name": pw.name,
                                "shared_compounds": list(shared),
                                "shared_count": len(shared),
                            }
                        )

        # Deduplicate and sort by shared count
        seen = set()
        unique_connected = []
        for pw in sorted(connected, key=lambda x: x["shared_count"], reverse=True):
            if pw["pathway_id"] not in seen:
                seen.add(pw["pathway_id"])
                unique_connected.append(pw)

        return unique_connected

    def get_reaction_network(
        self,
        compound_id: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> ReactionNetwork:
        """
        Get network of reactions around a compound.

        Args:
            compound_id: Compound frame ID
            organism: Organism database

        Returns:
            ReactionNetwork object
        """
        reactions = self.get_reactions_of_compound(compound_id, organism)
        full_reactions = []
        upstream = set()
        downstream = set()
        enzymes = set()

        for rxn in reactions:
            full_rxn = self.get_reaction(rxn.reaction_id, organism)
            if full_rxn:
                full_reactions.append(full_rxn)

                # Determine upstream/downstream based on compound role
                if compound_id in full_rxn.substrates:
                    downstream.update(full_rxn.products)
                if compound_id in full_rxn.products:
                    upstream.update(full_rxn.substrates)

                enzymes.update(full_rxn.enzymes)

        # Remove the central compound from upstream/downstream
        upstream.discard(compound_id)
        downstream.discard(compound_id)

        return ReactionNetwork(
            central_compound=compound_id,
            reactions=full_reactions,
            upstream_compounds=list(upstream),
            downstream_compounds=list(downstream),
            enzymes=list(enzymes),
        )

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def find_cross_references(
        self,
        object_id: str,
        object_type: str = "auto",
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[CrossReference]:
        """
        Find cross-references for a BioCyc object.

        Args:
            object_id: Object frame ID
            object_type: Type (compound, gene, enzyme) or auto-detect
            organism: Organism database

        Returns:
            List of CrossReference objects
        """
        refs = []

        # Try to get object and extract cross-references
        if object_type == "compound" or object_type == "auto":
            compound = self.get_compound(object_id, organism)
            if compound:
                if compound.kegg_id:
                    refs.append(
                        CrossReference(
                            source="PMN",
                            source_id=object_id,
                            target_db="KEGG",
                            target_id=compound.kegg_id,
                            relationship="same_as",
                        )
                    )
                if compound.pubchem_id:
                    refs.append(
                        CrossReference(
                            source="PMN",
                            source_id=object_id,
                            target_db="PubChem",
                            target_id=compound.pubchem_id,
                            relationship="same_as",
                        )
                    )
                if compound.chebi_id:
                    refs.append(
                        CrossReference(
                            source="PMN",
                            source_id=object_id,
                            target_db="ChEBI",
                            target_id=compound.chebi_id,
                            relationship="same_as",
                        )
                    )
                if compound.inchi_key:
                    refs.append(
                        CrossReference(
                            source="PMN",
                            source_id=object_id,
                            target_db="InChIKey",
                            target_id=compound.inchi_key,
                            relationship="has_identifier",
                        )
                    )

        if object_type == "enzyme" or object_type == "auto":
            # Try enzymes - need to handle this differently
            pass

        return refs

    def get_external_links(
        self,
        object_id: str,
        object_type: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> Dict[str, List[str]]:
        """
        Get URLs to external databases.

        Args:
            object_id: Object frame ID
            object_type: Type (pathway, compound, gene, reaction)
            organism: Organism database

        Returns:
            Dict mapping database names to URLs
        """
        links: Dict[str, List[str]] = defaultdict(list)
        org_id = self._get_organism_id(organism)

        # PMN/BioCyc link
        links["BioCyc"].append(f"https://biocyc.org/{org_id}/NEW-IMAGE?object={object_id}")

        # Cross-references
        refs = self.find_cross_references(object_id, object_type, organism)
        for ref in refs:
            if ref.target_db == "KEGG":
                if object_type == "compound":
                    links["KEGG"].append(f"https://www.kegg.jp/entry/{ref.target_id}")
                elif object_type == "pathway":
                    links["KEGG"].append(f"https://www.kegg.jp/pathway/{ref.target_id}")
            elif ref.target_db == "PubChem":
                links["PubChem"].append(
                    f"https://pubchem.ncbi.nlm.nih.gov/compound/{ref.target_id}"
                )
            elif ref.target_db == "ChEBI":
                links["ChEBI"].append(
                    f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={ref.target_id}"
                )

        return dict(links)

    # =========================================================================
    # Specialized Plant Metabolism Methods
    # =========================================================================

    def get_photosynthesis_pathways(
        self,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get photosynthesis-related pathways.

        Args:
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        pathways = []

        # Search for known photosynthesis pathway IDs
        for pw_id in PLANT_PATHWAY_CATEGORIES.get("photosynthesis", []):
            pathway = self.get_pathway(pw_id, organism)
            if pathway:
                pathways.append(pathway)

        # Also search by keyword
        search_results = self.search_pathways("photosynthesis", organism, limit=20)
        for result in search_results:
            if result.object_id not in [p.pathway_id for p in pathways]:
                pathway = self.get_pathway(result.object_id, organism)
                if pathway:
                    pathways.append(pathway)

        return pathways

    def get_secondary_metabolism_pathways(
        self,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get secondary metabolism pathways (flavonoids, terpenoids, etc.).

        Args:
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        pathways = []
        keywords = ["flavonoid", "phenylpropanoid", "terpenoid", "alkaloid", "anthocyanin"]

        for keyword in keywords:
            search_results = self.search_pathways(keyword, organism, limit=10)
            for result in search_results:
                if result.object_id not in [p.pathway_id for p in pathways]:
                    pathway = self.get_pathway(result.object_id, organism)
                    if pathway:
                        pathways.append(pathway)

        return pathways

    def get_nitrogen_metabolism_pathways(
        self,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get nitrogen metabolism pathways.

        Args:
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        pathways = []
        keywords = ["nitrogen", "ammonia", "nitrate", "glutamine", "asparagine", "amino acid"]

        for keyword in keywords:
            search_results = self.search_pathways(keyword, organism, limit=10)
            for result in search_results:
                if result.object_id not in [p.pathway_id for p in pathways]:
                    pathway = self.get_pathway(result.object_id, organism)
                    if pathway:
                        pathways.append(pathway)

        return pathways

    def get_hormone_biosynthesis_pathways(
        self,
        hormone: Optional[str] = None,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get plant hormone biosynthesis pathways.

        Args:
            hormone: Specific hormone (auxin, cytokinin, ethylene, etc.) or None for all
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        pathways = []
        hormones = [
            "auxin",
            "cytokinin",
            "ethylene",
            "gibberellin",
            "abscisic acid",
            "brassinosteroid",
            "jasmonate",
        ]

        if hormone:
            hormones = [hormone]

        for h in hormones:
            search_results = self.search_pathways(h, organism, limit=10)
            for result in search_results:
                if result.object_id not in [p.pathway_id for p in pathways]:
                    pathway = self.get_pathway(result.object_id, organism)
                    if pathway:
                        pathways.append(pathway)

        return pathways

    def get_carbohydrate_metabolism_pathways(
        self,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get carbohydrate metabolism pathways.

        Args:
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        pathways = []
        keywords = [
            "glycolysis",
            "gluconeogenesis",
            "starch",
            "sucrose",
            "cellulose",
            "pentose phosphate",
        ]

        for keyword in keywords:
            search_results = self.search_pathways(keyword, organism, limit=10)
            for result in search_results:
                if result.object_id not in [p.pathway_id for p in pathways]:
                    pathway = self.get_pathway(result.object_id, organism)
                    if pathway:
                        pathways.append(pathway)

        return pathways

    def get_pathways_by_category(
        self,
        category: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[PathwayInfo]:
        """
        Get pathways by predefined category.

        Args:
            category: Category name (photosynthesis, secondary_metabolism, etc.)
            organism: Organism database

        Returns:
            List of PathwayInfo objects
        """
        category_lower = category.lower().replace(" ", "_")

        if category_lower == "photosynthesis":
            return self.get_photosynthesis_pathways(organism)
        elif category_lower == "secondary_metabolism":
            return self.get_secondary_metabolism_pathways(organism)
        elif category_lower == "nitrogen_metabolism":
            return self.get_nitrogen_metabolism_pathways(organism)
        elif category_lower == "hormone_biosynthesis":
            return self.get_hormone_biosynthesis_pathways(organism=organism)
        elif category_lower == "carbohydrate_metabolism":
            return self.get_carbohydrate_metabolism_pathways(organism)
        else:
            available = ", ".join(
                [
                    "photosynthesis",
                    "secondary_metabolism",
                    "nitrogen_metabolism",
                    "hormone_biosynthesis",
                    "carbohydrate_metabolism",
                ]
            )
            logger.warning(f"Unknown category: {category}. Available: {available}")
            return []

    def find_genes_in_pathway_category(
        self,
        category: str,
        organism: Optional[Union[PMNOrganism, str]] = None,
    ) -> List[GeneInfo]:
        """
        Find all genes in a pathway category.

        Args:
            category: Category name
            organism: Organism database

        Returns:
            List of GeneInfo objects
        """
        pathways = self.get_pathways_by_category(category, organism)

        genes = []
        seen = set()
        for pathway in pathways:
            pw_genes = self.get_genes_of_pathway(pathway.pathway_id, organism)
            for gene in pw_genes:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes

    def compare_organisms_pathway(
        self,
        pathway_id: str,
        organisms: List[Union[PMNOrganism, str]],
    ) -> Dict[str, Any]:
        """
        Compare a pathway across different organisms.

        Args:
            pathway_id: Pathway frame ID
            organisms: List of organisms to compare

        Returns:
            Comparison data dict
        """
        comparison = {
            "pathway_id": pathway_id,
            "organisms": {},
        }

        for org in organisms:
            org_id = self._get_organism_id(org)
            pathway = self.get_pathway(pathway_id, org)

            if pathway:
                genes = self.get_genes_of_pathway(pathway_id, org)
                enzymes = self.get_enzymes_of_pathway(pathway_id, org)
                reactions = self.get_reactions_of_pathway(pathway_id, org)
                compounds = self.get_compounds_of_pathway(pathway_id, org)

                comparison["organisms"][org_id] = {
                    "present": True,
                    "name": pathway.name,
                    "gene_count": len(genes),
                    "enzyme_count": len(enzymes),
                    "reaction_count": len(reactions),
                    "compound_count": len(compounds),
                    "genes": [g.gene_id for g in genes],
                }
            else:
                comparison["organisms"][org_id] = {
                    "present": False,
                }

        return comparison

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("PMN client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_pmn_client(organism: Optional[Union[PMNOrganism, str]] = None, **kwargs) -> PMNClient:
    """
    Get a PMN/BioCyc client with default configuration.

    Args:
        organism: Default organism database
        **kwargs: Additional config options

    Returns:
        Configured PMNClient instance
    """
    config_kwargs = {}

    if organism:
        if isinstance(organism, str):
            organism_lower = organism.lower()
            if organism_lower in ORGANISM_MAP:
                config_kwargs["default_organism"] = ORGANISM_MAP[organism_lower]
            else:
                # Try to create PMNOrganism from string
                try:
                    config_kwargs["default_organism"] = PMNOrganism(organism.upper())
                except ValueError:
                    pass
        else:
            config_kwargs["default_organism"] = organism

    config = PMNConfig(**config_kwargs)
    return PMNClient(config=config, **kwargs)


def get_plantcyc_client(**kwargs) -> PMNClient:
    """Get a client configured for PlantCyc."""
    return get_pmn_client(PMNOrganism.PLANTCYC, **kwargs)


def get_aracyc_client(**kwargs) -> PMNClient:
    """Get a client configured for AraCyc (Arabidopsis)."""
    return get_pmn_client(PMNOrganism.ARACYC, **kwargs)


def get_corncyc_client(**kwargs) -> PMNClient:
    """Get a client configured for CornCyc (maize)."""
    return get_pmn_client(PMNOrganism.CORNCYC, **kwargs)


def get_ricecyc_client(**kwargs) -> PMNClient:
    """Get a client configured for RiceCyc."""
    return get_pmn_client(PMNOrganism.RICECYC, **kwargs)


def normalize_organism_name(name: str) -> Optional[PMNOrganism]:
    """
    Normalize an organism name to PMNOrganism enum.

    Args:
        name: Common name, scientific name, or database ID

    Returns:
        PMNOrganism enum or None if not found
    """
    name_lower = name.lower().strip()
    return ORGANISM_MAP.get(name_lower)


def search_plant_pathways(
    query: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    limit: int = 50,
    **client_kwargs,
) -> List[SearchResult]:
    """
    Convenience function to search plant pathways.

    Args:
        query: Search query
        organism: Organism database
        limit: Maximum results
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of SearchResult objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.search_pathways(query, organism, limit)


def get_pathway_with_details(
    pathway_id: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Get pathway with all associated details.

    Args:
        pathway_id: Pathway frame ID
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        Dict with pathway details
    """
    with PMNClient(**client_kwargs) as client:
        return client.get_pathway_details(pathway_id, organism)


def find_pathways_for_gene(
    gene_id: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[PathwayInfo]:
    """
    Find pathways that include a gene.

    Args:
        gene_id: Gene frame ID or accession
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of PathwayInfo objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.get_pathways_of_gene(gene_id, organism)


def find_reactions_for_compound(
    compound_id: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[ReactionInfo]:
    """
    Find reactions involving a compound.

    Args:
        compound_id: Compound frame ID
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of ReactionInfo objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.get_reactions_of_compound(compound_id, organism)


def compare_two_pathways(
    pathway_id1: str,
    pathway_id2: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> PathwayComparison:
    """
    Compare two pathways.

    Args:
        pathway_id1: First pathway frame ID
        pathway_id2: Second pathway frame ID
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        PathwayComparison object
    """
    with PMNClient(**client_kwargs) as client:
        return client.compare_pathways(pathway_id1, pathway_id2, organism)


def export_pathway_to_file(
    pathway_id: str,
    output_file: str,
    format: str = "json",
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> str:
    """
    Export pathway to a file.

    Args:
        pathway_id: Pathway frame ID
        output_file: Output file path
        format: Export format (json, sbml)
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        Path to exported file
    """
    with PMNClient(**client_kwargs) as client:
        if format == "json":
            content = client.export_pathway_json(pathway_id, organism)
        elif format == "sbml":
            content = client.export_pathway_sbml_lite(pathway_id, organism)
        else:
            raise ValueError(f"Unsupported format: {format}")

        with open(output_file, "w") as f:
            f.write(content)

        return output_file


def get_plant_hormone_genes(
    hormone: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[GeneInfo]:
    """
    Get genes involved in hormone biosynthesis.

    Args:
        hormone: Hormone name (auxin, cytokinin, ethylene, etc.)
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of GeneInfo objects
    """
    with PMNClient(**client_kwargs) as client:
        pathways = client.get_hormone_biosynthesis_pathways(hormone, organism)

        genes = []
        seen = set()
        for pathway in pathways:
            pw_genes = client.get_genes_of_pathway(pathway.pathway_id, organism)
            for gene in pw_genes:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes


def get_secondary_metabolite_genes(
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[GeneInfo]:
    """
    Get genes involved in secondary metabolism.

    Args:
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of GeneInfo objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.find_genes_in_pathway_category("secondary_metabolism", organism)


def batch_get_pathway_summaries(
    pathway_ids: List[str],
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[PathwaySummary]:
    """
    Get summaries for multiple pathways.

    Args:
        pathway_ids: List of pathway frame IDs
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of PathwaySummary objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.get_multiple_pathway_summaries(pathway_ids, organism)


def lookup_kegg_compound(
    kegg_id: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> List[SearchResult]:
    """
    Look up BioCyc compounds by KEGG ID.

    Args:
        kegg_id: KEGG compound ID
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        List of matching SearchResult objects
    """
    with PMNClient(**client_kwargs) as client:
        return client.lookup_by_kegg_id(kegg_id, organism)


def get_metabolite_network(
    compound_id: str,
    organism: Optional[Union[PMNOrganism, str]] = None,
    **client_kwargs,
) -> ReactionNetwork:
    """
    Get reaction network around a metabolite.

    Args:
        compound_id: Compound frame ID
        organism: Organism database
        **client_kwargs: Arguments to pass to PMNClient

    Returns:
        ReactionNetwork object
    """
    with PMNClient(**client_kwargs) as client:
        return client.get_reaction_network(compound_id, organism)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("PMN/BioCyc Client - Quick Test")
    print("=" * 70)

    with get_pmn_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available")

        # Test pathway search
        print("\n2. Searching for glycolysis pathways in PlantCyc...")
        results = client.search_pathways("glycolysis", organism=PMNOrganism.PLANTCYC)
        print(f"   Found {len(results)} results:")
        for r in results[:5]:
            print(f"   - {r.object_id}: {r.name}")

        # Test pathway details
        if results:
            print(f"\n3. Getting details for pathway: {results[0].object_id}...")
            pathway = client.get_pathway(results[0].object_id, organism=PMNOrganism.PLANTCYC)
            if pathway:
                print(f"   Name: {pathway.name}")
                print(f"   Comment: {pathway.comment[:100] if pathway.comment else 'N/A'}...")

        # Test getting genes of pathway
        print("\n4. Getting genes in glycolysis pathway (AraCyc)...")
        genes = client.get_genes_of_pathway("GLYCOLYSIS", organism=PMNOrganism.ARACYC)
        print(f"   Found {len(genes)} genes:")
        for g in genes[:5]:
            print(f"   - {g.gene_id}: {g.name or g.product or 'N/A'}")

        # Test compound search
        print("\n5. Searching for glucose compounds...")
        compounds = client.search_compounds("glucose", organism=PMNOrganism.PLANTCYC)
        print(f"   Found {len(compounds)} results:")
        for c in compounds[:5]:
            print(f"   - {c.object_id}: {c.name}")

        # Test getting pathways of gene
        print("\n6. Finding pathways for gene AT1G01010 (AraCyc)...")
        try:
            pathways = client.get_pathways_of_gene("AT1G01010", organism=PMNOrganism.ARACYC)
            print(f"   Found {len(pathways)} pathways:")
            for p in pathways[:5]:
                print(f"   - {p.pathway_id}: {p.name}")
        except PMNError as e:
            print(f"   Error: {e}")

        # Test reaction search
        print("\n7. Searching for reactions with EC 2.7.1.1...")
        reactions = client.search_reactions("2.7.1.1", organism=PMNOrganism.PLANTCYC)
        print(f"   Found {len(reactions)} results:")
        for r in reactions[:5]:
            print(f"   - {r.object_id}: {r.name}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
