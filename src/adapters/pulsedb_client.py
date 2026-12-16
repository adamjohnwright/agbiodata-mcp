"""
PulseDB REST API Client for Pulse Crop Genomics.

This module provides a client for querying PulseDB (https://www.pulsedb.org),
a comprehensive database for pulse crop genomics including lentil, chickpea,
common bean, pea, and other pulse crops.

Data available:
- Gene/transcript information and annotations
- Molecular markers (SSR, SNP, etc.)
- Gene expression data
- Pathway information
- Cross-species comparisons

Features:
- Search genes by ID, symbol, or keyword
- Get gene annotations (GO terms, functional descriptions)
- Search molecular markers
- Retrieve expression data
- Get pathway information
- Rate limiting (respects server limits)
- Response caching with TTL
- Automatic retries with exponential backoff

Supported species:
- Lens culinaris (lentil)
- Cicer arietinum (chickpea)
- Phaseolus vulgaris (common bean)
- Pisum sativum (pea)
- Vigna radiata (mung bean)
- Vigna unguiculata (cowpea)
- Cajanus cajan (pigeon pea)

Example usage:
    # Create client
    client = PulseDBClient()

    # Search for genes
    genes = client.search_genes("drought", species="lentil")

    # Get gene details
    gene = client.get_gene("Lc12345")

    # Get gene annotations
    annotations = client.get_gene_annotations("Lc12345")

    # Search markers
    markers = client.search_markers(chromosome="Chr1", species="chickpea")

    # Get expression data
    expression = client.get_expression_data("Lc12345")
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
from typing import Any, Dict, List, Optional, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# PulseDB base URL
PULSEDB_BASE_URL = "https://www.pulsedb.org"


class PulseSpecies(Enum):
    """Supported pulse crop species in PulseDB."""

    LENTIL = "lens_culinaris"
    CHICKPEA = "cicer_arietinum"
    COMMON_BEAN = "phaseolus_vulgaris"
    PEA = "pisum_sativum"
    MUNG_BEAN = "vigna_radiata"
    COWPEA = "vigna_unguiculata"
    PIGEON_PEA = "cajanus_cajan"


# Common name to scientific name mapping
PULSE_SPECIES_MAP = {
    "lentil": "lens_culinaris",
    "lens": "lens_culinaris",
    "chickpea": "cicer_arietinum",
    "cicer": "cicer_arietinum",
    "common_bean": "phaseolus_vulgaris",
    "bean": "phaseolus_vulgaris",
    "phaseolus": "phaseolus_vulgaris",
    "pea": "pisum_sativum",
    "pisum": "pisum_sativum",
    "mung_bean": "vigna_radiata",
    "mungbean": "vigna_radiata",
    "cowpea": "vigna_unguiculata",
    "pigeon_pea": "cajanus_cajan",
    "pigeonpea": "cajanus_cajan",
}


class MarkerType(Enum):
    """Types of molecular markers."""

    SSR = "ssr"
    SNP = "snp"
    INDEL = "indel"
    CAPS = "caps"
    SCAR = "scar"
    RAPD = "rapd"
    AFLP = "aflp"
    ALL = "all"


@dataclass
class PulseDBConfig:
    """Configuration for PulseDB client."""

    base_url: str = PULSEDB_BASE_URL
    rate_limit: float = 5.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


@dataclass
class GeneInfo:
    """Gene information from PulseDB."""

    gene_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    description: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    biotype: Optional[str] = None
    transcript_count: Optional[int] = None
    source_database: str = "pulsedb"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "name": self.name,
            "description": self.description,
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "biotype": self.biotype,
            "transcript_count": self.transcript_count,
            "source_database": self.source_database,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.start and self.end:
            strand_str = f"({self.strand})" if self.strand else ""
            return f"{self.chromosome}:{self.start}-{self.end}{strand_str}"
        return None


@dataclass
class TranscriptInfo:
    """Transcript information from PulseDB."""

    transcript_id: str
    gene_id: str
    name: Optional[str] = None
    biotype: Optional[str] = None
    length: Optional[int] = None
    cds_length: Optional[int] = None
    exon_count: Optional[int] = None
    protein_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "transcript_id": self.transcript_id,
            "gene_id": self.gene_id,
            "name": self.name,
            "biotype": self.biotype,
            "length": self.length,
            "cds_length": self.cds_length,
            "exon_count": self.exon_count,
            "protein_id": self.protein_id,
        }


@dataclass
class GOAnnotation:
    """Gene Ontology annotation."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None
    assigned_by: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
            "assigned_by": self.assigned_by,
        }


@dataclass
class MarkerInfo:
    """Molecular marker information from PulseDB."""

    marker_id: str
    marker_type: str
    name: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    position: Optional[int] = None
    primer_forward: Optional[str] = None
    primer_reverse: Optional[str] = None
    product_size: Optional[int] = None
    alleles: Optional[str] = None
    polymorphism_info: Optional[str] = None
    associated_trait: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_id": self.marker_id,
            "marker_type": self.marker_type,
            "name": self.name,
            "species": self.species,
            "chromosome": self.chromosome,
            "position": self.position,
            "primer_forward": self.primer_forward,
            "primer_reverse": self.primer_reverse,
            "product_size": self.product_size,
            "alleles": self.alleles,
            "polymorphism_info": self.polymorphism_info,
            "associated_trait": self.associated_trait,
        }


@dataclass
class ExpressionData:
    """Gene expression data from PulseDB."""

    gene_id: str
    experiment_id: str
    sample_id: Optional[str] = None
    tissue: Optional[str] = None
    condition: Optional[str] = None
    expression_value: Optional[float] = None
    expression_unit: Optional[str] = None  # e.g., "FPKM", "TPM", "counts"
    replicate: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "experiment_id": self.experiment_id,
            "sample_id": self.sample_id,
            "tissue": self.tissue,
            "condition": self.condition,
            "expression_value": self.expression_value,
            "expression_unit": self.expression_unit,
            "replicate": self.replicate,
        }


@dataclass
class PathwayInfo:
    """Pathway information from PulseDB."""

    pathway_id: str
    name: str
    description: Optional[str] = None
    source: Optional[str] = None  # e.g., "KEGG", "PlantCyc", "Reactome"
    gene_count: Optional[int] = None
    category: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "name": self.name,
            "description": self.description,
            "source": self.source,
            "gene_count": self.gene_count,
            "category": self.category,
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
class QTLInfo:
    """QTL (Quantitative Trait Locus) information."""

    qtl_id: str
    name: Optional[str] = None
    trait: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    lod_score: Optional[float] = None
    r_squared: Optional[float] = None
    peak_marker: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "trait": self.trait,
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "lod_score": self.lod_score,
            "r_squared": self.r_squared,
            "peak_marker": self.peak_marker,
        }


@dataclass
class SNPInfo:
    """SNP (Single Nucleotide Polymorphism) information."""

    snp_id: str
    species: Optional[str] = None
    chromosome: Optional[str] = None
    position: Optional[int] = None
    ref_allele: Optional[str] = None
    alt_allele: Optional[str] = None
    gene_id: Optional[str] = None
    effect: Optional[str] = None  # synonymous, missense, etc.
    maf: Optional[float] = None  # minor allele frequency

    def to_dict(self) -> Dict[str, Any]:
        return {
            "snp_id": self.snp_id,
            "species": self.species,
            "chromosome": self.chromosome,
            "position": self.position,
            "ref_allele": self.ref_allele,
            "alt_allele": self.alt_allele,
            "gene_id": self.gene_id,
            "effect": self.effect,
            "maf": self.maf,
        }


@dataclass
class ExpressionProfile:
    """Aggregated expression profile for a gene."""

    gene_id: str
    tissues: List[str] = field(default_factory=list)
    conditions: List[str] = field(default_factory=list)
    experiments: List[str] = field(default_factory=list)
    expression_data: List[ExpressionData] = field(default_factory=list)
    min_value: Optional[float] = None
    max_value: Optional[float] = None
    mean_value: Optional[float] = None
    tissue_specificity: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "tissues": self.tissues,
            "conditions": self.conditions,
            "experiments": self.experiments,
            "expression_data": [e.to_dict() for e in self.expression_data],
            "min_value": self.min_value,
            "max_value": self.max_value,
            "mean_value": self.mean_value,
            "tissue_specificity": self.tissue_specificity,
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
class GeneFamilyInfo:
    """Gene family information."""

    family_id: str
    name: Optional[str] = None
    description: Optional[str] = None
    member_count: int = 0
    members: List[Dict[str, Any]] = field(default_factory=list)
    species_distribution: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "family_id": self.family_id,
            "name": self.name,
            "description": self.description,
            "member_count": self.member_count,
            "members": self.members,
            "species_distribution": self.species_distribution,
        }


@dataclass
class GeneComparisonResult:
    """Result of comparing multiple genes."""

    genes: List[str]
    shared_go_terms: List[str] = field(default_factory=list)
    shared_domains: List[str] = field(default_factory=list)
    shared_pathways: List[str] = field(default_factory=list)
    homology_relationships: List[Dict[str, Any]] = field(default_factory=list)
    similarity_scores: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "genes": self.genes,
            "shared_go_terms": self.shared_go_terms,
            "shared_domains": self.shared_domains,
            "shared_pathways": self.shared_pathways,
            "homology_relationships": self.homology_relationships,
            "similarity_scores": self.similarity_scores,
        }


@dataclass
class SpeciesStatistics:
    """Statistics for a species in PulseDB."""

    species: str
    common_name: Optional[str] = None
    gene_count: int = 0
    transcript_count: int = 0
    marker_count: int = 0
    snp_count: int = 0
    qtl_count: int = 0
    experiment_count: int = 0
    pathway_count: int = 0
    chromosome_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species": self.species,
            "common_name": self.common_name,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "marker_count": self.marker_count,
            "snp_count": self.snp_count,
            "qtl_count": self.qtl_count,
            "experiment_count": self.experiment_count,
            "pathway_count": self.pathway_count,
            "chromosome_count": self.chromosome_count,
        }


@dataclass
class RegionSummary:
    """Summary of features in a genomic region."""

    species: str
    chromosome: str
    start: int
    end: int
    genes: List[GeneInfo] = field(default_factory=list)
    markers: List[MarkerInfo] = field(default_factory=list)
    snps: List[SNPInfo] = field(default_factory=list)
    qtls: List[QTLInfo] = field(default_factory=list)
    gene_density: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "genes": [g.to_dict() for g in self.genes],
            "markers": [m.to_dict() for m in self.markers],
            "snps": [s.to_dict() for s in self.snps],
            "qtls": [q.to_dict() for q in self.qtls],
            "gene_count": len(self.genes),
            "marker_count": len(self.markers),
            "snp_count": len(self.snps),
            "qtl_count": len(self.qtls),
            "gene_density": self.gene_density,
        }


# Important GO terms for pulse crop research
PULSE_CROP_GO_TERMS = {
    "drought_tolerance": "GO:0009414",  # response to water deprivation
    "heat_tolerance": "GO:0009408",  # response to heat
    "cold_tolerance": "GO:0009409",  # response to cold
    "salt_tolerance": "GO:0009651",  # response to salt stress
    "disease_resistance": "GO:0006952",  # defense response
    "nitrogen_fixation": "GO:0009399",  # nitrogen fixation
    "nodulation": "GO:0009877",  # nodulation
    "symbiosis": "GO:0044403",  # symbiotic process
    "seed_development": "GO:0048316",  # seed development
    "flowering_time": "GO:0009908",  # flower development
    "pod_development": "GO:0048467",  # post-embryonic development
    "root_development": "GO:0048364",  # root development
    "nutrient_transport": "GO:0015893",  # drug transport (includes nutrients)
    "protein_storage": "GO:0045735",  # nutrient reservoir activity
    "starch_biosynthesis": "GO:0019252",  # starch biosynthetic process
}

# Disease resistance genes common in pulse crops
PULSE_DISEASE_RESISTANCE_KEYWORDS = [
    "nbs-lrr",
    "cc-nbs-lrr",
    "tir-nbs-lrr",
    "resistance",
    "r gene",
    "disease",
    "pathogen",
    "fusarium",
    "ascochyta",
    "anthracnose",
    "rust",
    "blight",
]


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

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


class PulseDBError(Exception):
    """Base exception for PulseDB client errors."""

    pass


class PulseDBConnectionError(PulseDBError):
    """Connection error to PulseDB server."""

    pass


class PulseDBAPIError(PulseDBError):
    """API error from PulseDB server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class PulseDBNotFoundError(PulseDBError):
    """Resource not found error."""

    pass


class PulseDBRateLimitError(PulseDBError):
    """Rate limit exceeded error."""

    pass


class PulseDBClient:
    """
    PulseDB REST API client for pulse crop genomics.

    Provides access to genomic data for pulse crops including lentil,
    chickpea, common bean, pea, and other legumes.

    Features:
    - Gene search and lookup
    - Gene annotations (GO terms, functional descriptions)
    - Molecular marker search
    - Expression data retrieval
    - Pathway information
    - Rate limiting
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = PulseDBClient()

        # Search for genes
        genes = client.search_genes("drought", species="lentil")

        # Get gene details
        gene = client.get_gene("Lc12345")

        # Get annotations
        annotations = client.get_gene_annotations("Lc12345")

        # Search markers
        markers = client.search_markers(chromosome="Chr1")

        # Get expression data
        expression = client.get_expression_data("Lc12345")
    """

    def __init__(
        self,
        config: Optional[PulseDBConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize PulseDB client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or PulseDBConfig()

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
                "Accept": "application/json",
                "Content-Type": "application/json",
                "User-Agent": "AgBioData-MCP-PulseDBClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized PulseDB client at {self.config.base_url}")

    def _normalize_species(self, species: Optional[str]) -> Optional[str]:
        """
        Normalize species name to scientific format.

        Args:
            species: Species name (common or scientific)

        Returns:
            Normalized species name in lowercase with underscores
        """
        if species is None:
            return None

        species_lower = species.lower().strip().replace(" ", "_").replace("-", "_")

        # Check common name mapping
        if species_lower in PULSE_SPECIES_MAP:
            return PULSE_SPECIES_MAP[species_lower]

        # Check if it's already a valid scientific name
        for sci_name in PULSE_SPECIES_MAP.values():
            if species_lower == sci_name:
                return sci_name

        # Return as-is if not found
        return species_lower

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """
        Make an HTTP request to the PulseDB API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests

        Returns:
            Parsed JSON response

        Raises:
            PulseDBConnectionError: On connection failure
            PulseDBAPIError: On API error
            PulseDBNotFoundError: When resource not found
            PulseDBRateLimitError: When rate limited
        """
        url = f"{self.config.base_url}/api/{endpoint}"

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
                raise PulseDBNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise PulseDBRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", str(response.text))
                except Exception:
                    error_msg = response.text
                raise PulseDBAPIError(f"Bad request: {error_msg}", status_code=400)

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise PulseDBConnectionError(f"Failed to connect to PulseDB: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise PulseDBConnectionError(f"Request timeout for PulseDB: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise PulseDBAPIError(f"HTTP error: {e}", status_code=status_code)
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise PulseDBAPIError(f"Invalid JSON response: {e}")

    # =========================================================================
    # Gene Methods
    # =========================================================================

    def search_genes(
        self,
        query: str,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 100,
        offset: int = 0,
    ) -> List[GeneInfo]:
        """
        Search for genes by keyword, ID, or symbol.

        Args:
            query: Search query (gene ID, symbol, name, or keyword)
            species: Filter by species (common or scientific name)
            chromosome: Filter by chromosome
            limit: Maximum results to return
            offset: Starting offset for pagination

        Returns:
            List of GeneInfo objects
        """
        logger.debug(f"Searching genes for: {query}")

        params = {
            "q": query,
            "limit": limit,
            "offset": offset,
        }

        if species:
            params["species"] = self._normalize_species(species)
        if chromosome:
            params["chromosome"] = chromosome

        try:
            result = self._make_request("genes/search", params=params)

            genes = []
            for item in result.get("results", result.get("genes", [])):
                genes.append(
                    GeneInfo(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        symbol=item.get("symbol"),
                        name=item.get("name"),
                        description=item.get("description"),
                        species=item.get("species"),
                        chromosome=item.get("chromosome"),
                        start=item.get("start"),
                        end=item.get("end"),
                        strand=item.get("strand"),
                        biotype=item.get("biotype"),
                        transcript_count=item.get("transcript_count"),
                    )
                )

            return genes

        except PulseDBNotFoundError:
            return []

    def get_gene(
        self,
        gene_id: str,
        include_transcripts: bool = False,
    ) -> Optional[GeneInfo]:
        """
        Get detailed gene information by ID.

        Args:
            gene_id: Gene identifier
            include_transcripts: Whether to include transcript information

        Returns:
            GeneInfo object or None if not found
        """
        logger.debug(f"Getting gene: {gene_id}")

        params = {}
        if include_transcripts:
            params["expand"] = "transcripts"

        try:
            result = self._make_request(f"genes/{gene_id}", params=params)

            return GeneInfo(
                gene_id=result.get("gene_id", result.get("id", gene_id)),
                symbol=result.get("symbol"),
                name=result.get("name"),
                description=result.get("description"),
                species=result.get("species"),
                chromosome=result.get("chromosome"),
                start=result.get("start"),
                end=result.get("end"),
                strand=result.get("strand"),
                biotype=result.get("biotype"),
                transcript_count=result.get("transcript_count"),
            )

        except PulseDBNotFoundError:
            return None

    def get_gene_transcripts(
        self,
        gene_id: str,
    ) -> List[TranscriptInfo]:
        """
        Get transcripts for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of TranscriptInfo objects
        """
        logger.debug(f"Getting transcripts for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/transcripts")

            transcripts = []
            for item in result.get("transcripts", result.get("results", [])):
                transcripts.append(
                    TranscriptInfo(
                        transcript_id=item.get("transcript_id", item.get("id", "")),
                        gene_id=gene_id,
                        name=item.get("name"),
                        biotype=item.get("biotype"),
                        length=item.get("length"),
                        cds_length=item.get("cds_length"),
                        exon_count=item.get("exon_count"),
                        protein_id=item.get("protein_id"),
                    )
                )

            return transcripts

        except PulseDBNotFoundError:
            return []

    def get_gene_annotations(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get all annotations for a gene including GO terms.

        Args:
            gene_id: Gene identifier

        Returns:
            Dict containing gene_id and lists of annotations
        """
        logger.debug(f"Getting annotations for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/annotations")

            go_annotations = []
            for item in result.get("go_annotations", result.get("go_terms", [])):
                go_annotations.append(
                    GOAnnotation(
                        go_id=item.get("go_id", item.get("id", "")),
                        term_name=item.get("term_name", item.get("name", "")),
                        namespace=item.get("namespace", item.get("ontology")),
                        evidence_code=item.get("evidence_code"),
                        assigned_by=item.get("assigned_by"),
                    )
                )

            return {
                "gene_id": gene_id,
                "go_annotations": [go.to_dict() for go in go_annotations],
                "functional_description": result.get("functional_description"),
                "interpro_domains": result.get("interpro_domains", []),
                "pfam_domains": result.get("pfam_domains", []),
                "kegg_orthologs": result.get("kegg_orthologs", []),
            }

        except PulseDBNotFoundError:
            return {"gene_id": gene_id, "go_annotations": []}

    def get_go_annotations(
        self,
        gene_id: str,
    ) -> List[GOAnnotation]:
        """
        Get Gene Ontology annotations for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of GOAnnotation objects
        """
        annotations = self.get_gene_annotations(gene_id)
        return [
            GOAnnotation(**go) if isinstance(go, dict) else go
            for go in annotations.get("go_annotations", [])
        ]

    # =========================================================================
    # Marker Methods
    # =========================================================================

    def search_markers(
        self,
        query: Optional[str] = None,
        marker_type: Optional[str] = None,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        trait: Optional[str] = None,
        limit: int = 100,
        offset: int = 0,
    ) -> List[MarkerInfo]:
        """
        Search for molecular markers.

        Args:
            query: Search query (marker ID or name)
            marker_type: Filter by marker type (ssr, snp, indel, etc.)
            species: Filter by species
            chromosome: Filter by chromosome
            start: Start position for region search
            end: End position for region search
            trait: Filter by associated trait
            limit: Maximum results to return
            offset: Starting offset for pagination

        Returns:
            List of MarkerInfo objects
        """
        logger.debug(f"Searching markers")

        params = {
            "limit": limit,
            "offset": offset,
        }

        if query:
            params["q"] = query
        if marker_type:
            params["type"] = marker_type.lower()
        if species:
            params["species"] = self._normalize_species(species)
        if chromosome:
            params["chromosome"] = chromosome
        if start is not None:
            params["start"] = start
        if end is not None:
            params["end"] = end
        if trait:
            params["trait"] = trait

        try:
            result = self._make_request("markers/search", params=params)

            markers = []
            for item in result.get("results", result.get("markers", [])):
                markers.append(
                    MarkerInfo(
                        marker_id=item.get("marker_id", item.get("id", "")),
                        marker_type=item.get("marker_type", item.get("type", "")),
                        name=item.get("name"),
                        species=item.get("species"),
                        chromosome=item.get("chromosome"),
                        position=item.get("position"),
                        primer_forward=item.get("primer_forward", item.get("forward_primer")),
                        primer_reverse=item.get("primer_reverse", item.get("reverse_primer")),
                        product_size=item.get("product_size"),
                        alleles=item.get("alleles"),
                        polymorphism_info=item.get("polymorphism_info"),
                        associated_trait=item.get("associated_trait", item.get("trait")),
                    )
                )

            return markers

        except PulseDBNotFoundError:
            return []

    def get_marker(
        self,
        marker_id: str,
    ) -> Optional[MarkerInfo]:
        """
        Get detailed marker information by ID.

        Args:
            marker_id: Marker identifier

        Returns:
            MarkerInfo object or None if not found
        """
        logger.debug(f"Getting marker: {marker_id}")

        try:
            result = self._make_request(f"markers/{marker_id}")

            return MarkerInfo(
                marker_id=result.get("marker_id", result.get("id", marker_id)),
                marker_type=result.get("marker_type", result.get("type", "")),
                name=result.get("name"),
                species=result.get("species"),
                chromosome=result.get("chromosome"),
                position=result.get("position"),
                primer_forward=result.get("primer_forward", result.get("forward_primer")),
                primer_reverse=result.get("primer_reverse", result.get("reverse_primer")),
                product_size=result.get("product_size"),
                alleles=result.get("alleles"),
                polymorphism_info=result.get("polymorphism_info"),
                associated_trait=result.get("associated_trait", result.get("trait")),
            )

        except PulseDBNotFoundError:
            return None

    def get_markers_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        marker_type: Optional[str] = None,
    ) -> List[MarkerInfo]:
        """
        Get markers within a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome name
            start: Start position
            end: End position
            marker_type: Optional filter by marker type

        Returns:
            List of MarkerInfo objects
        """
        return self.search_markers(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            marker_type=marker_type,
        )

    # =========================================================================
    # Expression Methods
    # =========================================================================

    def get_expression_data(
        self,
        gene_id: str,
        experiment_id: Optional[str] = None,
        tissue: Optional[str] = None,
        condition: Optional[str] = None,
    ) -> List[ExpressionData]:
        """
        Get expression data for a gene.

        Args:
            gene_id: Gene identifier
            experiment_id: Optional filter by experiment
            tissue: Optional filter by tissue type
            condition: Optional filter by experimental condition

        Returns:
            List of ExpressionData objects
        """
        logger.debug(f"Getting expression data for gene: {gene_id}")

        params = {}
        if experiment_id:
            params["experiment"] = experiment_id
        if tissue:
            params["tissue"] = tissue
        if condition:
            params["condition"] = condition

        try:
            result = self._make_request(f"genes/{gene_id}/expression", params=params)

            expression_data = []
            for item in result.get("expression", result.get("results", [])):
                expression_data.append(
                    ExpressionData(
                        gene_id=gene_id,
                        experiment_id=item.get("experiment_id", item.get("experiment", "")),
                        sample_id=item.get("sample_id", item.get("sample")),
                        tissue=item.get("tissue"),
                        condition=item.get("condition"),
                        expression_value=item.get("expression_value", item.get("value")),
                        expression_unit=item.get("expression_unit", item.get("unit")),
                        replicate=item.get("replicate"),
                    )
                )

            return expression_data

        except PulseDBNotFoundError:
            return []

    def list_experiments(
        self,
        species: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        List available expression experiments.

        Args:
            species: Optional filter by species

        Returns:
            List of experiment info dicts
        """
        logger.debug("Listing expression experiments")

        params = {}
        if species:
            params["species"] = self._normalize_species(species)

        try:
            result = self._make_request("experiments", params=params)
            return result.get("experiments", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def get_experiment_details(
        self,
        experiment_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get details for a specific experiment.

        Args:
            experiment_id: Experiment identifier

        Returns:
            Experiment details dict or None if not found
        """
        logger.debug(f"Getting experiment details: {experiment_id}")

        try:
            return self._make_request(f"experiments/{experiment_id}")
        except PulseDBNotFoundError:
            return None

    # =========================================================================
    # Pathway Methods
    # =========================================================================

    def search_pathways(
        self,
        query: Optional[str] = None,
        species: Optional[str] = None,
        source: Optional[str] = None,
        limit: int = 100,
    ) -> List[PathwayInfo]:
        """
        Search for pathways.

        Args:
            query: Search query (pathway name or ID)
            species: Filter by species
            source: Filter by source database (KEGG, PlantCyc, etc.)
            limit: Maximum results to return

        Returns:
            List of PathwayInfo objects
        """
        logger.debug(f"Searching pathways: {query}")

        params = {"limit": limit}
        if query:
            params["q"] = query
        if species:
            params["species"] = self._normalize_species(species)
        if source:
            params["source"] = source

        try:
            result = self._make_request("pathways/search", params=params)

            pathways = []
            for item in result.get("results", result.get("pathways", [])):
                pathways.append(
                    PathwayInfo(
                        pathway_id=item.get("pathway_id", item.get("id", "")),
                        name=item.get("name", ""),
                        description=item.get("description"),
                        source=item.get("source"),
                        gene_count=item.get("gene_count"),
                        category=item.get("category"),
                    )
                )

            return pathways

        except PulseDBNotFoundError:
            return []

    def get_pathway(
        self,
        pathway_id: str,
    ) -> Optional[PathwayInfo]:
        """
        Get pathway details by ID.

        Args:
            pathway_id: Pathway identifier

        Returns:
            PathwayInfo object or None if not found
        """
        logger.debug(f"Getting pathway: {pathway_id}")

        try:
            result = self._make_request(f"pathways/{pathway_id}")

            return PathwayInfo(
                pathway_id=result.get("pathway_id", result.get("id", pathway_id)),
                name=result.get("name", ""),
                description=result.get("description"),
                source=result.get("source"),
                gene_count=result.get("gene_count"),
                category=result.get("category"),
            )

        except PulseDBNotFoundError:
            return None

    def get_pathway_genes(
        self,
        pathway_id: str,
        species: Optional[str] = None,
    ) -> List[GeneInfo]:
        """
        Get genes associated with a pathway.

        Args:
            pathway_id: Pathway identifier
            species: Optional filter by species

        Returns:
            List of GeneInfo objects
        """
        logger.debug(f"Getting genes for pathway: {pathway_id}")

        params = {}
        if species:
            params["species"] = self._normalize_species(species)

        try:
            result = self._make_request(f"pathways/{pathway_id}/genes", params=params)

            genes = []
            for item in result.get("genes", result.get("results", [])):
                genes.append(
                    GeneInfo(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        symbol=item.get("symbol"),
                        name=item.get("name"),
                        description=item.get("description"),
                        species=item.get("species"),
                    )
                )

            return genes

        except PulseDBNotFoundError:
            return []

    def get_gene_pathways(
        self,
        gene_id: str,
    ) -> List[PathwayInfo]:
        """
        Get pathways that include a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of PathwayInfo objects
        """
        logger.debug(f"Getting pathways for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/pathways")

            pathways = []
            for item in result.get("pathways", result.get("results", [])):
                pathways.append(
                    PathwayInfo(
                        pathway_id=item.get("pathway_id", item.get("id", "")),
                        name=item.get("name", ""),
                        description=item.get("description"),
                        source=item.get("source"),
                        gene_count=item.get("gene_count"),
                        category=item.get("category"),
                    )
                )

            return pathways

        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # Sequence Methods
    # =========================================================================

    def get_gene_sequence(
        self,
        gene_id: str,
        sequence_type: str = "genomic",
    ) -> Optional[Dict[str, Any]]:
        """
        Get sequence for a gene.

        Args:
            gene_id: Gene identifier
            sequence_type: Type of sequence (genomic, cds, protein)

        Returns:
            Dict with sequence data or None if not found
        """
        logger.debug(f"Getting {sequence_type} sequence for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/sequence", params={"type": sequence_type})
            return {
                "gene_id": gene_id,
                "sequence_type": sequence_type,
                "sequence": result.get("sequence", ""),
                "length": result.get("length", len(result.get("sequence", ""))),
                "description": result.get("description"),
            }
        except PulseDBNotFoundError:
            return None

    def get_transcript_sequence(
        self,
        transcript_id: str,
        sequence_type: str = "cds",
    ) -> Optional[Dict[str, Any]]:
        """
        Get sequence for a transcript.

        Args:
            transcript_id: Transcript identifier
            sequence_type: Type of sequence (cds, protein, exons)

        Returns:
            Dict with sequence data or None if not found
        """
        logger.debug(f"Getting {sequence_type} sequence for transcript: {transcript_id}")

        try:
            result = self._make_request(
                f"transcripts/{transcript_id}/sequence", params={"type": sequence_type}
            )
            return {
                "transcript_id": transcript_id,
                "sequence_type": sequence_type,
                "sequence": result.get("sequence", ""),
                "length": result.get("length", len(result.get("sequence", ""))),
            }
        except PulseDBNotFoundError:
            return None

    def get_protein_sequence(
        self,
        gene_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get protein sequence for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dict with protein sequence data or None if not found
        """
        return self.get_gene_sequence(gene_id, sequence_type="protein")

    # =========================================================================
    # Homolog and Ortholog Methods
    # =========================================================================

    def get_gene_homologs(
        self,
        gene_id: str,
        target_species: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get homologs for a gene.

        Args:
            gene_id: Gene identifier
            target_species: Optional filter by target species

        Returns:
            List of homolog information dicts
        """
        logger.debug(f"Getting homologs for gene: {gene_id}")

        params = {}
        if target_species:
            params["target_species"] = self._normalize_species(target_species)

        try:
            result = self._make_request(f"genes/{gene_id}/homologs", params=params)
            return result.get("homologs", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def get_gene_orthologs(
        self,
        gene_id: str,
        target_species: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get orthologs (cross-species equivalents) for a gene.

        Args:
            gene_id: Gene identifier
            target_species: Optional filter by target species

        Returns:
            List of ortholog information dicts
        """
        logger.debug(f"Getting orthologs for gene: {gene_id}")

        params = {"type": "ortholog"}
        if target_species:
            params["target_species"] = self._normalize_species(target_species)

        try:
            result = self._make_request(f"genes/{gene_id}/homologs", params=params)
            return result.get("orthologs", result.get("homologs", result.get("results", [])))
        except PulseDBNotFoundError:
            return []

    def get_gene_paralogs(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get paralogs (within-species duplicates) for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of paralog information dicts
        """
        logger.debug(f"Getting paralogs for gene: {gene_id}")

        params = {"type": "paralog"}

        try:
            result = self._make_request(f"genes/{gene_id}/homologs", params=params)
            return result.get("paralogs", result.get("homologs", result.get("results", [])))
        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # SNP and Variant Methods
    # =========================================================================

    def search_snps(
        self,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        gene_id: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for SNPs/variants.

        Args:
            species: Filter by species
            chromosome: Filter by chromosome
            start: Start position for region search
            end: End position for region search
            gene_id: Filter by gene
            limit: Maximum results

        Returns:
            List of SNP information dicts
        """
        logger.debug("Searching SNPs")

        params = {"limit": limit}
        if species:
            params["species"] = self._normalize_species(species)
        if chromosome:
            params["chromosome"] = chromosome
        if start is not None:
            params["start"] = start
        if end is not None:
            params["end"] = end
        if gene_id:
            params["gene"] = gene_id

        try:
            result = self._make_request("snps/search", params=params)
            return result.get("snps", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def get_snp(
        self,
        snp_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get SNP details by ID.

        Args:
            snp_id: SNP identifier

        Returns:
            SNP information dict or None if not found
        """
        logger.debug(f"Getting SNP: {snp_id}")

        try:
            return self._make_request(f"snps/{snp_id}")
        except PulseDBNotFoundError:
            return None

    def get_gene_snps(
        self,
        gene_id: str,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Get SNPs associated with a gene.

        Args:
            gene_id: Gene identifier
            limit: Maximum results

        Returns:
            List of SNP information dicts
        """
        return self.search_snps(gene_id=gene_id, limit=limit)

    # =========================================================================
    # QTL Methods
    # =========================================================================

    def search_qtls(
        self,
        trait: Optional[str] = None,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for QTLs.

        Args:
            trait: Filter by trait keyword
            species: Filter by species
            chromosome: Filter by chromosome
            limit: Maximum results

        Returns:
            List of QTL information dicts
        """
        logger.debug(f"Searching QTLs for trait: {trait}")

        params = {"limit": limit}
        if trait:
            params["trait"] = trait
        if species:
            params["species"] = self._normalize_species(species)
        if chromosome:
            params["chromosome"] = chromosome

        try:
            result = self._make_request("qtls/search", params=params)
            return result.get("qtls", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def get_qtl(
        self,
        qtl_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get QTL details by ID.

        Args:
            qtl_id: QTL identifier

        Returns:
            QTL information dict or None if not found
        """
        logger.debug(f"Getting QTL: {qtl_id}")

        try:
            return self._make_request(f"qtls/{qtl_id}")
        except PulseDBNotFoundError:
            return None

    def get_qtl_genes(
        self,
        qtl_id: str,
    ) -> List[GeneInfo]:
        """
        Get genes within a QTL region.

        Args:
            qtl_id: QTL identifier

        Returns:
            List of GeneInfo objects
        """
        logger.debug(f"Getting genes for QTL: {qtl_id}")

        try:
            result = self._make_request(f"qtls/{qtl_id}/genes")
            genes = []
            for item in result.get("genes", result.get("results", [])):
                genes.append(
                    GeneInfo(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        symbol=item.get("symbol"),
                        name=item.get("name"),
                        description=item.get("description"),
                        species=item.get("species"),
                        chromosome=item.get("chromosome"),
                        start=item.get("start"),
                        end=item.get("end"),
                    )
                )
            return genes
        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # Germplasm Methods
    # =========================================================================

    def search_germplasm(
        self,
        query: Optional[str] = None,
        species: Optional[str] = None,
        country: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for germplasm accessions.

        Args:
            query: Search query (accession name or ID)
            species: Filter by species
            country: Filter by country of origin
            limit: Maximum results

        Returns:
            List of germplasm information dicts
        """
        logger.debug(f"Searching germplasm: {query}")

        params = {"limit": limit}
        if query:
            params["q"] = query
        if species:
            params["species"] = self._normalize_species(species)
        if country:
            params["country"] = country

        try:
            result = self._make_request("germplasm/search", params=params)
            return result.get("germplasm", result.get("accessions", result.get("results", [])))
        except PulseDBNotFoundError:
            return []

    def get_germplasm(
        self,
        accession_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get germplasm accession details.

        Args:
            accession_id: Germplasm accession identifier

        Returns:
            Germplasm information dict or None if not found
        """
        logger.debug(f"Getting germplasm: {accession_id}")

        try:
            return self._make_request(f"germplasm/{accession_id}")
        except PulseDBNotFoundError:
            return None

    # =========================================================================
    # Publication Methods
    # =========================================================================

    def get_gene_publications(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get publications associated with a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of publication information dicts
        """
        logger.debug(f"Getting publications for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/publications")
            return result.get("publications", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def search_publications(
        self,
        query: str,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for publications.

        Args:
            query: Search query (title, author, keyword)
            limit: Maximum results

        Returns:
            List of publication information dicts
        """
        logger.debug(f"Searching publications: {query}")

        try:
            result = self._make_request("publications/search", params={"q": query, "limit": limit})
            return result.get("publications", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # Cross-species Comparison Methods
    # =========================================================================

    def get_synteny(
        self,
        gene_id: str,
        target_species: str,
    ) -> List[Dict[str, Any]]:
        """
        Get synteny information for a gene.

        Args:
            gene_id: Gene identifier
            target_species: Target species for comparison

        Returns:
            List of synteny block information dicts
        """
        logger.debug(f"Getting synteny for {gene_id} vs {target_species}")

        params = {"target": self._normalize_species(target_species)}

        try:
            result = self._make_request(f"genes/{gene_id}/synteny", params=params)
            return result.get("synteny_blocks", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def compare_genes(
        self,
        gene_ids: List[str],
    ) -> Dict[str, Any]:
        """
        Compare multiple genes across species.

        Args:
            gene_ids: List of gene identifiers to compare

        Returns:
            Dict with comparison data
        """
        logger.debug(f"Comparing genes: {gene_ids}")

        try:
            result = self._make_request(
                "genes/compare",
                method="POST",
                data={"gene_ids": gene_ids},
            )
            return result
        except PulseDBNotFoundError:
            return {"gene_ids": gene_ids, "comparison": {}}

    # =========================================================================
    # Functional Domain Methods
    # =========================================================================

    def get_gene_domains(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get protein domains for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of protein domain information dicts
        """
        logger.debug(f"Getting domains for gene: {gene_id}")

        try:
            result = self._make_request(f"genes/{gene_id}/domains")
            return result.get("domains", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    def search_by_domain(
        self,
        domain_id: str,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Search for genes by protein domain.

        Args:
            domain_id: Protein domain ID (InterPro, Pfam, etc.)
            species: Optional filter by species
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        logger.debug(f"Searching genes with domain: {domain_id}")

        params = {"limit": limit}
        if species:
            params["species"] = self._normalize_species(species)

        try:
            result = self._make_request(f"domains/{domain_id}/genes", params=params)
            genes = []
            for item in result.get("genes", result.get("results", [])):
                genes.append(
                    GeneInfo(
                        gene_id=item.get("gene_id", item.get("id", "")),
                        symbol=item.get("symbol"),
                        name=item.get("name"),
                        description=item.get("description"),
                        species=item.get("species"),
                    )
                )
            return genes
        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # BLAST Methods
    # =========================================================================

    def blast_sequence(
        self,
        sequence: str,
        program: str = "blastn",
        database: str = "genes",
        species: Optional[str] = None,
        evalue: float = 1e-5,
        max_hits: int = 50,
    ) -> Dict[str, Any]:
        """
        Run BLAST search against PulseDB sequences.

        Args:
            sequence: Query sequence (nucleotide or protein)
            program: BLAST program (blastn, blastp, blastx, tblastn, tblastx)
            database: Target database (genes, transcripts, proteins)
            species: Optional filter by species
            evalue: E-value threshold
            max_hits: Maximum number of hits

        Returns:
            Dict with BLAST results
        """
        logger.debug(f"Running {program} BLAST search")

        data = {
            "sequence": sequence,
            "program": program,
            "database": database,
            "evalue": evalue,
            "max_hits": max_hits,
        }
        if species:
            data["species"] = self._normalize_species(species)

        try:
            result = self._make_request("blast", method="POST", data=data)
            return result
        except PulseDBError as e:
            logger.error(f"BLAST search failed: {e}")
            return {"error": str(e), "hits": []}

    # =========================================================================
    # Coexpression Methods
    # =========================================================================

    def get_coexpressed_genes(
        self,
        gene_id: str,
        correlation_threshold: float = 0.7,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Get genes coexpressed with a given gene.

        Args:
            gene_id: Gene identifier
            correlation_threshold: Minimum correlation coefficient
            limit: Maximum results

        Returns:
            List of coexpression information dicts
        """
        logger.debug(f"Getting coexpressed genes for: {gene_id}")

        params = {
            "threshold": correlation_threshold,
            "limit": limit,
        }

        try:
            result = self._make_request(f"genes/{gene_id}/coexpression", params=params)
            return result.get("coexpressed_genes", result.get("results", []))
        except PulseDBNotFoundError:
            return []

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def list_species(self) -> List[Dict[str, Any]]:
        """
        List all available species in PulseDB.

        Returns:
            List of species info dicts
        """
        logger.debug("Listing species")

        try:
            result = self._make_request("species")
            return result.get("species", result.get("results", []))
        except PulseDBError as e:
            logger.error(f"Error listing species: {e}")
            # Return known pulse species if API fails
            return [
                {"name": "Lens culinaris", "common_name": "lentil"},
                {"name": "Cicer arietinum", "common_name": "chickpea"},
                {"name": "Phaseolus vulgaris", "common_name": "common bean"},
                {"name": "Pisum sativum", "common_name": "pea"},
                {"name": "Vigna radiata", "common_name": "mung bean"},
                {"name": "Vigna unguiculata", "common_name": "cowpea"},
                {"name": "Cajanus cajan", "common_name": "pigeon pea"},
            ]

    def get_database_info(self) -> Dict[str, Any]:
        """
        Get PulseDB database information and statistics.

        Returns:
            Dict with database info
        """
        logger.debug("Getting database info")

        try:
            return self._make_request("info")
        except PulseDBError:
            return {
                "name": "PulseDB",
                "url": self.config.base_url,
                "description": "Comprehensive database for pulse crop genomics",
            }

    def ping(self) -> bool:
        """
        Check if PulseDB API is available.

        Returns:
            True if API is responding, False otherwise
        """
        try:
            self._make_request("ping")
            return True
        except PulseDBError:
            try:
                # Try alternative health endpoint
                self._make_request("health")
                return True
            except PulseDBError:
                return False

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    # =========================================================================
    # Enhanced Batch Operations with Error Tracking
    # =========================================================================

    def get_genes_batch_detailed(
        self,
        gene_ids: List[str],
        include_annotations: bool = False,
        include_homologs: bool = False,
    ) -> BatchResult:
        """
        Get multiple genes with detailed error tracking.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Whether to fetch annotations
            include_homologs: Whether to fetch homologs

        Returns:
            BatchResult with results and error details
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id)
                if gene:
                    gene_data = gene.to_dict()
                    if include_annotations:
                        annotations = self.get_gene_annotations(gene_id)
                        gene_data["annotations"] = annotations
                    if include_homologs:
                        homologs = self.get_gene_homologs(gene_id)
                        gene_data["homologs"] = homologs
                    results[gene_id] = gene_data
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

    def get_markers_batch(
        self,
        marker_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple markers with error tracking.

        Args:
            marker_ids: List of marker identifiers

        Returns:
            BatchResult with marker data
        """
        results = {}
        errors = {}

        for marker_id in marker_ids:
            try:
                marker = self.get_marker(marker_id)
                if marker:
                    results[marker_id] = marker.to_dict()
                else:
                    errors[marker_id] = "Marker not found"
            except Exception as e:
                errors[marker_id] = str(e)

        return BatchResult(
            total_requested=len(marker_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def search_genes_batch(
        self,
        queries: List[str],
        species: Optional[str] = None,
        limit_per_query: int = 50,
    ) -> BatchResult:
        """
        Search genes with multiple queries.

        Args:
            queries: List of search queries
            species: Optional species filter
            limit_per_query: Maximum results per query

        Returns:
            BatchResult with search results
        """
        results = {}
        errors = {}

        for query in queries:
            try:
                genes = self.search_genes(query, species=species, limit=limit_per_query)
                results[query] = [g.to_dict() for g in genes]
            except Exception as e:
                errors[query] = str(e)

        return BatchResult(
            total_requested=len(queries),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_expression_batch(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Get expression data for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            BatchResult with expression data
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                expression = self.get_expression_data(gene_id)
                results[gene_id] = [e.to_dict() for e in expression]
            except Exception as e:
                errors[gene_id] = str(e)

        return BatchResult(
            total_requested=len(gene_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_annotations_batch(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Get annotations for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            BatchResult with annotation data
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                annotations = self.get_gene_annotations(gene_id)
                results[gene_id] = annotations
            except Exception as e:
                errors[gene_id] = str(e)

        return BatchResult(
            total_requested=len(gene_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_genes_gff3(
        self,
        gene_ids: List[str],
        include_transcripts: bool = True,
    ) -> str:
        """
        Export genes in GFF3 format.

        Args:
            gene_ids: List of gene identifiers
            include_transcripts: Whether to include transcript features

        Returns:
            GFF3 formatted string
        """
        lines = ["##gff-version 3"]
        lines.append(f"##source-database PulseDB")
        lines.append(f"##date {datetime.now().strftime('%Y-%m-%d')}")

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            # Gene feature
            seqid = gene.chromosome or "."
            start = gene.start or 0
            end = gene.end or 0
            strand = gene.strand or "."
            attributes = f"ID={gene.gene_id}"
            if gene.name:
                attributes += f";Name={gene.name}"
            if gene.symbol:
                attributes += f";gene={gene.symbol}"
            if gene.description:
                desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                attributes += f";description={desc}"
            if gene.species:
                attributes += f";species={gene.species}"

            lines.append(f"{seqid}\tPulseDB\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attributes}")

            if include_transcripts:
                transcripts = self.get_gene_transcripts(gene_id)
                for i, tr in enumerate(transcripts, 1):
                    tr_id = tr.transcript_id
                    tr_attrs = f"ID={tr_id};Parent={gene.gene_id}"
                    if tr.biotype:
                        tr_attrs += f";biotype={tr.biotype}"
                    lines.append(
                        f"{seqid}\tPulseDB\tmRNA\t{start}\t{end}\t.\t{strand}\t.\t{tr_attrs}"
                    )

        return "\n".join(lines)

    def export_genes_fasta(
        self,
        gene_ids: List[str],
        sequence_type: str = "genomic",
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
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            seq_data = self.get_gene_sequence(gene_id, sequence_type=sequence_type)
            if seq_data and seq_data.get("sequence"):
                header = f">{gene_id}"
                if gene.symbol:
                    header += f" {gene.symbol}"
                if gene.species:
                    header += f" [{gene.species}]"
                if gene.description:
                    header += f" {gene.description[:80]}"

                lines.append(header)
                seq = seq_data["sequence"]
                # Wrap sequence at 80 characters
                for i in range(0, len(seq), 80):
                    lines.append(seq[i : i + 80])

        return "\n".join(lines)

    def export_genes_tsv(
        self,
        gene_ids: List[str],
        include_annotations: bool = False,
    ) -> str:
        """
        Export genes in TSV format.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Whether to include GO annotation count

        Returns:
            TSV formatted string
        """
        headers = [
            "gene_id",
            "symbol",
            "name",
            "description",
            "species",
            "chromosome",
            "start",
            "end",
            "strand",
            "biotype",
        ]
        if include_annotations:
            headers.extend(["go_bp_count", "go_mf_count", "go_cc_count"])

        lines = ["\t".join(headers)]

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            row = [
                gene.gene_id,
                gene.symbol or "",
                gene.name or "",
                (gene.description or "").replace("\t", " ").replace("\n", " "),
                gene.species or "",
                gene.chromosome or "",
                str(gene.start) if gene.start else "",
                str(gene.end) if gene.end else "",
                gene.strand or "",
                gene.biotype or "",
            ]

            if include_annotations:
                annotations = self.get_gene_annotations(gene_id)
                go_annotations = annotations.get("go_annotations", [])
                bp_count = sum(
                    1
                    for go in go_annotations
                    if go.get("namespace", "").lower() == "biological_process"
                )
                mf_count = sum(
                    1
                    for go in go_annotations
                    if go.get("namespace", "").lower() == "molecular_function"
                )
                cc_count = sum(
                    1
                    for go in go_annotations
                    if go.get("namespace", "").lower() == "cellular_component"
                )
                row.extend([str(bp_count), str(mf_count), str(cc_count)])

            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genes_json(
        self,
        gene_ids: List[str],
        include_annotations: bool = True,
        include_homologs: bool = False,
    ) -> str:
        """
        Export genes in JSON format.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Whether to include annotations
            include_homologs: Whether to include homologs

        Returns:
            JSON formatted string
        """
        export_data = {
            "source": "PulseDB",
            "export_date": datetime.now().isoformat(),
            "gene_count": len(gene_ids),
            "genes": [],
        }

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            gene_data = gene.to_dict()

            if include_annotations:
                gene_data["annotations"] = self.get_gene_annotations(gene_id)

            if include_homologs:
                gene_data["homologs"] = self.get_gene_homologs(gene_id)

            export_data["genes"].append(gene_data)

        return json.dumps(export_data, indent=2)

    def export_markers_tsv(
        self,
        species: Optional[str] = None,
        marker_type: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 1000,
    ) -> str:
        """
        Export markers in TSV format.

        Args:
            species: Filter by species
            marker_type: Filter by marker type
            chromosome: Filter by chromosome
            limit: Maximum markers

        Returns:
            TSV formatted string
        """
        headers = [
            "marker_id",
            "name",
            "marker_type",
            "species",
            "chromosome",
            "position",
            "primer_forward",
            "primer_reverse",
            "product_size",
            "alleles",
            "associated_trait",
        ]
        lines = ["\t".join(headers)]

        markers = self.search_markers(
            species=species,
            marker_type=marker_type,
            chromosome=chromosome,
            limit=limit,
        )

        for marker in markers:
            row = [
                marker.marker_id,
                marker.name or "",
                marker.marker_type,
                marker.species or "",
                marker.chromosome or "",
                str(marker.position) if marker.position else "",
                marker.primer_forward or "",
                marker.primer_reverse or "",
                str(marker.product_size) if marker.product_size else "",
                marker.alleles or "",
                marker.associated_trait or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_expression_matrix(
        self,
        gene_ids: List[str],
        experiment_id: Optional[str] = None,
    ) -> str:
        """
        Export expression data as a matrix (genes x samples).

        Args:
            gene_ids: List of gene identifiers
            experiment_id: Optional experiment filter

        Returns:
            TSV formatted expression matrix
        """
        # Collect all expression data
        all_samples: set = set()
        gene_expression: Dict[str, Dict[str, float]] = {}

        for gene_id in gene_ids:
            expression = self.get_expression_data(gene_id, experiment_id=experiment_id)
            gene_expression[gene_id] = {}
            for exp in expression:
                sample_key = exp.sample_id or f"{exp.tissue}_{exp.condition}"
                if sample_key:
                    all_samples.add(sample_key)
                    if exp.expression_value is not None:
                        gene_expression[gene_id][sample_key] = exp.expression_value

        # Build matrix
        sorted_samples = sorted(all_samples)
        headers = ["gene_id"] + sorted_samples
        lines = ["\t".join(headers)]

        for gene_id in gene_ids:
            row = [gene_id]
            for sample in sorted_samples:
                value = gene_expression.get(gene_id, {}).get(sample)
                row.append(str(value) if value is not None else "NA")
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_annotations_gaf(
        self,
        gene_ids: List[str],
        species: str = "unknown",
    ) -> str:
        """
        Export GO annotations in GAF 2.2 format.

        Args:
            gene_ids: List of gene identifiers
            species: Species name for taxon ID

        Returns:
            GAF formatted string
        """
        lines = ["!gaf-version: 2.2"]
        lines.append(f"!date-generated: {datetime.now().strftime('%Y-%m-%d')}")
        lines.append("!generated-by: PulseDB-MCP")

        taxon_map = {
            "lens_culinaris": "3864",
            "cicer_arietinum": "3827",
            "phaseolus_vulgaris": "3885",
            "pisum_sativum": "3888",
            "vigna_radiata": "3916",
            "vigna_unguiculata": "3917",
            "cajanus_cajan": "3821",
        }

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            annotations = self.get_gene_annotations(gene_id)
            for go in annotations.get("go_annotations", []):
                db = "PulseDB"
                db_object_id = gene_id
                db_object_symbol = gene.symbol or gene_id
                qualifier = ""
                go_id = go.get("go_id", "")
                db_ref = "PulseDB"
                evidence_code = go.get("evidence_code", "IEA")
                with_from = ""

                ns = go.get("namespace", "")
                if "biological" in ns.lower():
                    aspect = "P"
                elif "molecular" in ns.lower():
                    aspect = "F"
                elif "cellular" in ns.lower():
                    aspect = "C"
                else:
                    aspect = ""

                db_object_name = gene.name or ""
                db_object_synonym = ""
                db_object_type = "gene"

                sp = self._normalize_species(gene.species or species)
                taxon_id = taxon_map.get(sp, "0")
                taxon = f"taxon:{taxon_id}"

                date = datetime.now().strftime("%Y%m%d")
                assigned_by = go.get("assigned_by", "PulseDB")

                gaf_line = "\t".join(
                    [
                        db,
                        db_object_id,
                        db_object_symbol,
                        qualifier,
                        go_id,
                        db_ref,
                        evidence_code,
                        with_from,
                        aspect,
                        db_object_name,
                        db_object_synonym,
                        db_object_type,
                        taxon,
                        date,
                        assigned_by,
                        "",
                        "",
                    ]
                )
                lines.append(gaf_line)

        return "\n".join(lines)

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_gene_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a comprehensive summary of a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dict with comprehensive gene information
        """
        gene = self.get_gene(gene_id)
        if not gene:
            return {"error": f"Gene not found: {gene_id}"}

        summary = {
            "gene_id": gene_id,
            "basic_info": gene.to_dict(),
            "source_database": "pulsedb",
        }

        # Transcripts
        transcripts = self.get_gene_transcripts(gene_id)
        summary["transcripts"] = [t.to_dict() for t in transcripts]
        summary["transcript_count"] = len(transcripts)

        # Annotations
        annotations = self.get_gene_annotations(gene_id)
        summary["annotations"] = annotations
        summary["go_annotation_count"] = len(annotations.get("go_annotations", []))

        # Domains
        domains = self.get_gene_domains(gene_id)
        summary["domains"] = domains
        summary["domain_count"] = len(domains)

        # Pathways
        pathways = self.get_gene_pathways(gene_id)
        summary["pathways"] = [p.to_dict() for p in pathways]
        summary["pathway_count"] = len(pathways)

        # Expression
        expression = self.get_expression_data(gene_id)
        summary["expression_sample_count"] = len(expression)
        tissues = list(set(e.tissue for e in expression if e.tissue))
        summary["expressed_tissues"] = tissues

        # Homologs
        homologs = self.get_gene_homologs(gene_id)
        summary["homolog_count"] = len(homologs)

        # Publications
        publications = self.get_gene_publications(gene_id)
        summary["publication_count"] = len(publications)

        return summary

    def get_region_summary(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> RegionSummary:
        """
        Get summary of features in a genomic region.

        Args:
            species: Species name
            chromosome: Chromosome
            start: Start position
            end: End position

        Returns:
            RegionSummary object
        """
        # Get genes
        genes = self.search_genes(
            query="",
            species=species,
            chromosome=chromosome,
            limit=1000,
        )
        # Filter to region
        genes_in_region = [g for g in genes if g.start and g.end and start <= g.start <= end]

        # Get markers
        markers = self.get_markers_by_region(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
        )

        # Get SNPs
        snps_data = self.search_snps(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            limit=1000,
        )
        snps = [
            SNPInfo(
                snp_id=s.get("snp_id", s.get("id", "")),
                species=species,
                chromosome=chromosome,
                position=s.get("position"),
                ref_allele=s.get("ref_allele", s.get("ref")),
                alt_allele=s.get("alt_allele", s.get("alt")),
                gene_id=s.get("gene_id"),
                effect=s.get("effect"),
                maf=s.get("maf"),
            )
            for s in snps_data
        ]

        # Get QTLs
        qtls_data = self.search_qtls(species=species, chromosome=chromosome)
        qtls = [
            QTLInfo(
                qtl_id=q.get("qtl_id", q.get("id", "")),
                name=q.get("name"),
                trait=q.get("trait"),
                species=species,
                chromosome=chromosome,
                start=q.get("start"),
                end=q.get("end"),
                lod_score=q.get("lod_score", q.get("lod")),
            )
            for q in qtls_data
            if q.get("start") and start <= q.get("start", 0) <= end
        ]

        # Calculate gene density
        region_mb = (end - start + 1) / 1_000_000
        gene_density = len(genes_in_region) / region_mb if region_mb > 0 else 0

        return RegionSummary(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            genes=genes_in_region,
            markers=markers,
            snps=snps,
            qtls=qtls,
            gene_density=round(gene_density, 2),
        )

    def get_species_statistics(
        self,
        species: str,
    ) -> SpeciesStatistics:
        """
        Get statistics for a species.

        Args:
            species: Species name

        Returns:
            SpeciesStatistics object
        """
        normalized_species = self._normalize_species(species)

        # Get various counts (note: these may need to be estimated)
        genes = self.search_genes("", species=species, limit=1)
        markers = self.search_markers(species=species, limit=1)
        snps = self.search_snps(species=species, limit=1)
        qtls = self.search_qtls(species=species, limit=1)
        experiments = self.list_experiments(species=species)

        # Common name mapping
        common_names = {
            "lens_culinaris": "lentil",
            "cicer_arietinum": "chickpea",
            "phaseolus_vulgaris": "common bean",
            "pisum_sativum": "pea",
            "vigna_radiata": "mung bean",
            "vigna_unguiculata": "cowpea",
            "cajanus_cajan": "pigeon pea",
        }

        return SpeciesStatistics(
            species=normalized_species,
            common_name=common_names.get(normalized_species),
            experiment_count=len(experiments),
        )

    def get_go_term_summary(
        self,
        gene_ids: List[str],
    ) -> Dict[str, Any]:
        """
        Get GO term summary across a list of genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            Summary of GO term distribution
        """
        go_counts: Dict[str, Dict[str, int]] = {
            "biological_process": defaultdict(int),
            "molecular_function": defaultdict(int),
            "cellular_component": defaultdict(int),
        }
        go_names: Dict[str, str] = {}
        gene_go_map: Dict[str, List[str]] = {}

        for gene_id in gene_ids:
            annotations = self.get_gene_annotations(gene_id)
            gene_go_map[gene_id] = []

            for go in annotations.get("go_annotations", []):
                go_id = go.get("go_id", "")
                go_names[go_id] = go.get("term_name", "")
                gene_go_map[gene_id].append(go_id)

                ns = (go.get("namespace", "") or "").lower()
                if "biological" in ns or ns == "p":
                    go_counts["biological_process"][go_id] += 1
                elif "molecular" in ns or ns == "f":
                    go_counts["molecular_function"][go_id] += 1
                elif "cellular" in ns or ns == "c":
                    go_counts["cellular_component"][go_id] += 1

        # Find most common terms
        summary = {
            "total_genes": len(gene_ids),
            "genes_with_annotations": len([g for g in gene_go_map.values() if g]),
            "namespaces": {},
        }

        for namespace, counts in go_counts.items():
            sorted_terms = sorted(counts.items(), key=lambda x: x[1], reverse=True)
            summary["namespaces"][namespace] = {
                "unique_terms": len(counts),
                "top_terms": [
                    {"go_id": go_id, "name": go_names.get(go_id, ""), "count": count}
                    for go_id, count in sorted_terms[:10]
                ],
            }

        return summary

    # =========================================================================
    # Cross-Reference and Integration Methods
    # =========================================================================

    def find_cross_references(
        self,
        gene_id: str,
    ) -> List[CrossReference]:
        """
        Find cross-references to external databases for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            List of CrossReference objects
        """
        logger.debug(f"Finding cross-references for: {gene_id}")
        refs = []

        # Get annotations for external references
        annotations = self.get_gene_annotations(gene_id)

        # InterPro domains
        for domain in annotations.get("interpro_domains", []):
            domain_id = domain.get("id", domain.get("interpro_id", ""))
            if domain_id:
                refs.append(
                    CrossReference(
                        source="PulseDB",
                        source_id=gene_id,
                        target_db="InterPro",
                        target_id=domain_id,
                        relationship="has_domain",
                    )
                )

        # Pfam domains
        for domain in annotations.get("pfam_domains", []):
            domain_id = domain.get("id", domain.get("pfam_id", ""))
            if domain_id:
                refs.append(
                    CrossReference(
                        source="PulseDB",
                        source_id=gene_id,
                        target_db="Pfam",
                        target_id=domain_id,
                        relationship="has_domain",
                    )
                )

        # KEGG orthologs
        for ko in annotations.get("kegg_orthologs", []):
            ko_id = ko.get("id", ko.get("kegg_id", ""))
            if ko_id:
                refs.append(
                    CrossReference(
                        source="PulseDB",
                        source_id=gene_id,
                        target_db="KEGG",
                        target_id=ko_id,
                        relationship="ortholog",
                    )
                )

        # Publications
        publications = self.get_gene_publications(gene_id)
        for pub in publications:
            pmid = pub.get("pubmed_id", pub.get("pmid", ""))
            if pmid:
                refs.append(
                    CrossReference(
                        source="PulseDB",
                        source_id=gene_id,
                        target_db="PubMed",
                        target_id=str(pmid),
                        relationship="mentioned_in",
                    )
                )

        return refs

    def get_external_links(
        self,
        gene_id: str,
    ) -> Dict[str, List[str]]:
        """
        Get URLs to external databases for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dict mapping database names to lists of URLs
        """
        links: Dict[str, List[str]] = defaultdict(list)

        refs = self.find_cross_references(gene_id)
        for ref in refs:
            if ref.target_db == "InterPro":
                links["InterPro"].append(
                    f"https://www.ebi.ac.uk/interpro/entry/InterPro/{ref.target_id}"
                )
            elif ref.target_db == "Pfam":
                links["Pfam"].append(f"https://www.ebi.ac.uk/interpro/entry/pfam/{ref.target_id}")
            elif ref.target_db == "KEGG":
                links["KEGG"].append(f"https://www.kegg.jp/entry/{ref.target_id}")
            elif ref.target_db == "PubMed":
                links["PubMed"].append(f"https://pubmed.ncbi.nlm.nih.gov/{ref.target_id}")

        # Add PulseDB link
        links["PulseDB"].append(f"https://www.pulsedb.org/gene/{gene_id}")

        # Add LIS link for legumes
        links["LIS"].append(f"https://legumeinfo.org/gene/{gene_id}")

        return dict(links)

    # =========================================================================
    # Expression Profile Analysis
    # =========================================================================

    def get_expression_profile(
        self,
        gene_id: str,
    ) -> ExpressionProfile:
        """
        Get aggregated expression profile for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            ExpressionProfile object
        """
        expression_data = self.get_expression_data(gene_id)

        tissues: set = set()
        conditions: set = set()
        experiments: set = set()
        values: List[float] = []

        for exp in expression_data:
            if exp.tissue:
                tissues.add(exp.tissue)
            if exp.condition:
                conditions.add(exp.condition)
            if exp.experiment_id:
                experiments.add(exp.experiment_id)
            if exp.expression_value is not None:
                values.append(exp.expression_value)

        profile = ExpressionProfile(
            gene_id=gene_id,
            tissues=list(tissues),
            conditions=list(conditions),
            experiments=list(experiments),
            expression_data=expression_data,
        )

        if values:
            profile.min_value = min(values)
            profile.max_value = max(values)
            profile.mean_value = sum(values) / len(values)

            # Determine tissue specificity (simple heuristic)
            if len(tissues) == 1:
                profile.tissue_specificity = f"specific to {list(tissues)[0]}"
            elif len(tissues) <= 3:
                profile.tissue_specificity = "selective"
            else:
                profile.tissue_specificity = "broadly expressed"

        return profile

    def find_differentially_expressed_genes(
        self,
        species: str,
        condition1: str,
        condition2: str,
        fold_change_threshold: float = 2.0,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Find genes differentially expressed between two conditions.

        Note: This is a simplified approach that compares average expression.

        Args:
            species: Species name
            condition1: First condition
            condition2: Second condition
            fold_change_threshold: Minimum fold change
            limit: Maximum results

        Returns:
            List of differentially expressed gene info
        """
        # This would typically require more sophisticated analysis
        # Here we provide a basic framework
        logger.debug(f"Finding DE genes between {condition1} and {condition2}")

        # Get genes for the species
        genes = self.search_genes("", species=species, limit=limit * 2)

        de_genes = []
        for gene in genes[:limit]:
            exp1 = self.get_expression_data(gene.gene_id, condition=condition1)
            exp2 = self.get_expression_data(gene.gene_id, condition=condition2)

            if exp1 and exp2:
                avg1 = (
                    sum(e.expression_value for e in exp1 if e.expression_value) / len(exp1)
                    if exp1
                    else 0
                )
                avg2 = (
                    sum(e.expression_value for e in exp2 if e.expression_value) / len(exp2)
                    if exp2
                    else 0
                )

                if avg1 > 0 and avg2 > 0:
                    fold_change = avg2 / avg1 if avg1 != 0 else 0
                    if abs(fold_change) >= fold_change_threshold or (
                        fold_change != 0 and abs(1 / fold_change) >= fold_change_threshold
                    ):
                        de_genes.append(
                            {
                                "gene_id": gene.gene_id,
                                "symbol": gene.symbol,
                                "expression_condition1": avg1,
                                "expression_condition2": avg2,
                                "fold_change": fold_change,
                            }
                        )

        # Sort by absolute fold change
        de_genes.sort(key=lambda x: abs(x["fold_change"]), reverse=True)
        return de_genes[:limit]

    # =========================================================================
    # Gene Set Analysis Methods
    # =========================================================================

    def compare_gene_sets(
        self,
        gene_set1: List[str],
        gene_set2: List[str],
    ) -> GeneComparisonResult:
        """
        Compare two sets of genes.

        Args:
            gene_set1: First list of gene identifiers
            gene_set2: Second list of gene identifiers

        Returns:
            GeneComparisonResult object
        """
        # Get GO terms for each set
        go_set1: set = set()
        go_set2: set = set()

        for gene_id in gene_set1:
            annotations = self.get_gene_annotations(gene_id)
            for go in annotations.get("go_annotations", []):
                go_set1.add(go.get("go_id", ""))

        for gene_id in gene_set2:
            annotations = self.get_gene_annotations(gene_id)
            for go in annotations.get("go_annotations", []):
                go_set2.add(go.get("go_id", ""))

        # Get domains for each set
        domains_set1: set = set()
        domains_set2: set = set()

        for gene_id in gene_set1:
            domains = self.get_gene_domains(gene_id)
            for d in domains:
                domains_set1.add(d.get("id", d.get("domain_id", "")))

        for gene_id in gene_set2:
            domains = self.get_gene_domains(gene_id)
            for d in domains:
                domains_set2.add(d.get("id", d.get("domain_id", "")))

        # Get pathways for each set
        pathways_set1: set = set()
        pathways_set2: set = set()

        for gene_id in gene_set1:
            pathways = self.get_gene_pathways(gene_id)
            for p in pathways:
                pathways_set1.add(p.pathway_id)

        for gene_id in gene_set2:
            pathways = self.get_gene_pathways(gene_id)
            for p in pathways:
                pathways_set2.add(p.pathway_id)

        # Calculate shared elements
        shared_go = go_set1 & go_set2
        shared_domains = domains_set1 & domains_set2
        shared_pathways = pathways_set1 & pathways_set2

        # Calculate similarity scores
        similarity_scores = {
            "jaccard_go": len(shared_go) / len(go_set1 | go_set2) if (go_set1 | go_set2) else 0,
            "jaccard_domains": (
                len(shared_domains) / len(domains_set1 | domains_set2)
                if (domains_set1 | domains_set2)
                else 0
            ),
            "jaccard_pathways": (
                len(shared_pathways) / len(pathways_set1 | pathways_set2)
                if (pathways_set1 | pathways_set2)
                else 0
            ),
        }

        return GeneComparisonResult(
            genes=gene_set1 + gene_set2,
            shared_go_terms=list(shared_go),
            shared_domains=list(shared_domains),
            shared_pathways=list(shared_pathways),
            similarity_scores=similarity_scores,
        )

    def find_conserved_genes(
        self,
        gene_ids: List[str],
        min_species: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find genes that have orthologs in multiple species.

        Args:
            gene_ids: List of gene identifiers
            min_species: Minimum number of species with orthologs

        Returns:
            List of conserved gene information
        """
        conserved = []

        for gene_id in gene_ids:
            orthologs = self.get_gene_orthologs(gene_id)

            # Count species
            species: set = set()
            for h in orthologs:
                sp = h.get("species", h.get("target_species", ""))
                if sp:
                    species.add(sp)

            if len(species) >= min_species:
                conserved.append(
                    {
                        "gene_id": gene_id,
                        "ortholog_count": len(orthologs),
                        "species_count": len(species),
                        "species": list(species),
                    }
                )

        # Sort by conservation level
        conserved.sort(key=lambda x: x["species_count"], reverse=True)
        return conserved

    # =========================================================================
    # Specialized Pulse Crop Methods
    # =========================================================================

    def get_drought_tolerance_genes(
        self,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes associated with drought tolerance.

        Args:
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = ["drought", "water stress", "dehydration", "desiccation", "ABA"]
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords))
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_disease_resistance_genes(
        self,
        species: Optional[str] = None,
        disease: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get disease resistance genes.

        Args:
            species: Optional species filter
            disease: Specific disease (fusarium, ascochyta, etc.)
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = (
            PULSE_DISEASE_RESISTANCE_KEYWORDS if not disease else [disease, "resistance", "R gene"]
        )
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords) + 1)
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_nitrogen_fixation_genes(
        self,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes involved in nitrogen fixation and nodulation.

        Args:
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = [
            "nodulation",
            "nitrogen fixation",
            "nod factor",
            "symbiosis",
            "rhizobium",
            "leghaemoglobin",
        ]
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords) + 1)
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_seed_development_genes(
        self,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes involved in seed development.

        Args:
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = [
            "seed development",
            "seed storage",
            "embryo",
            "cotyledon",
            "seed coat",
            "protein storage",
        ]
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords) + 1)
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_flowering_time_genes(
        self,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes involved in flowering time regulation.

        Args:
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = [
            "flowering",
            "photoperiod",
            "vernalization",
            "CONSTANS",
            "FT",
            "floral transition",
        ]
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords) + 1)
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_nutritional_quality_genes(
        self,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes related to nutritional quality in pulse crops.

        Args:
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        keywords = [
            "protein content",
            "amino acid",
            "lysine",
            "methionine",
            "iron",
            "zinc",
            "antinutrient",
            "phytate",
            "trypsin inhibitor",
        ]
        genes: List[GeneInfo] = []
        seen: set = set()

        for keyword in keywords:
            results = self.search_genes(keyword, species=species, limit=limit // len(keywords) + 1)
            for gene in results:
                if gene.gene_id not in seen:
                    seen.add(gene.gene_id)
                    genes.append(gene)

        return genes[:limit]

    def get_genes_by_trait_go(
        self,
        trait_name: str,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneInfo]:
        """
        Get genes by a predefined trait GO term.

        Args:
            trait_name: Trait name (see PULSE_CROP_GO_TERMS)
            species: Optional species filter
            limit: Maximum results

        Returns:
            List of GeneInfo objects
        """
        go_term = PULSE_CROP_GO_TERMS.get(trait_name.lower().replace(" ", "_"))
        if not go_term:
            available = ", ".join(PULSE_CROP_GO_TERMS.keys())
            logger.warning(f"Unknown trait: {trait_name}. Available: {available}")
            return []

        # Search by GO term keyword
        return self.search_genes(go_term, species=species, limit=limit)

    def compare_species_orthologs(
        self,
        gene_id: str,
        target_species: List[str],
    ) -> Dict[str, Any]:
        """
        Compare orthologs across multiple species.

        Args:
            gene_id: Gene identifier
            target_species: List of species to compare

        Returns:
            Dict with ortholog comparison data
        """
        species_orthologs: Dict[str, List[Dict[str, Any]]] = {}

        for species in target_species:
            orthologs = self.get_gene_orthologs(gene_id, target_species=species)
            species_orthologs[species] = orthologs

        return {
            "source_gene": gene_id,
            "target_species": target_species,
            "orthologs_by_species": species_orthologs,
            "species_with_orthologs": [s for s, o in species_orthologs.items() if o],
            "total_orthologs": sum(len(o) for o in species_orthologs.values()),
        }

    def get_pulse_crop_summary(self) -> Dict[str, Any]:
        """
        Get summary of all pulse crop species in database.

        Returns:
            Summary with species statistics
        """
        species_list = self.list_species()

        summary = {
            "database": "PulseDB",
            "species_count": len(species_list),
            "species": species_list,
            "common_species": [
                {"scientific": "Lens culinaris", "common": "lentil"},
                {"scientific": "Cicer arietinum", "common": "chickpea"},
                {"scientific": "Phaseolus vulgaris", "common": "common bean"},
                {"scientific": "Pisum sativum", "common": "pea"},
                {"scientific": "Vigna radiata", "common": "mung bean"},
                {"scientific": "Vigna unguiculata", "common": "cowpea"},
                {"scientific": "Cajanus cajan", "common": "pigeon pea"},
            ],
        }

        return summary

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("Closed PulseDB client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# ============================================================================
# Convenience Functions
# ============================================================================


def get_pulsedb_client(**kwargs) -> PulseDBClient:
    """
    Get a pre-configured PulseDB client.

    Returns:
        PulseDBClient instance
    """
    return PulseDBClient(**kwargs)


def normalize_species_name(name: str) -> str:
    """
    Normalize a species name to PulseDB format.

    Args:
        name: Species name (common or scientific)

    Returns:
        Normalized species name (lowercase, underscores)
    """
    name_lower = name.lower().strip().replace(" ", "_").replace("-", "_")

    if name_lower in PULSE_SPECIES_MAP:
        return PULSE_SPECIES_MAP[name_lower]

    return name_lower


def search_pulse_crop_genes(
    query: str,
    species: Optional[str] = None,
    limit: int = 100,
    **client_kwargs,
) -> List[GeneInfo]:
    """
    Convenience function to search genes across pulse crops.

    Args:
        query: Search query
        species: Optional species filter
        limit: Maximum results
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        List of GeneInfo objects
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.search_genes(query, species=species, limit=limit)


def get_gene_with_annotations(
    gene_id: str,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Convenience function to get gene with full annotations.

    Args:
        gene_id: Gene identifier
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        Gene information with annotations
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.get_gene_summary(gene_id)


def search_markers_by_trait(
    trait: str,
    species: Optional[str] = None,
    marker_type: Optional[str] = None,
    limit: int = 100,
    **client_kwargs,
) -> List[MarkerInfo]:
    """
    Convenience function to search markers by trait.

    Args:
        trait: Trait keyword
        species: Optional species filter
        marker_type: Optional marker type filter
        limit: Maximum results
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        List of MarkerInfo objects
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.search_markers(
            trait=trait,
            species=species,
            marker_type=marker_type,
            limit=limit,
        )


def export_genes_to_file(
    gene_ids: List[str],
    output_file: str,
    format: str = "tsv",
    **client_kwargs,
) -> str:
    """
    Export genes to a file in various formats.

    Args:
        gene_ids: List of gene identifiers
        output_file: Output file path
        format: Export format (tsv, json, gff3, fasta, gaf)
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        Path to exported file
    """
    with PulseDBClient(**client_kwargs) as client:
        if format == "tsv":
            content = client.export_genes_tsv(gene_ids, include_annotations=True)
        elif format == "json":
            content = client.export_genes_json(gene_ids)
        elif format == "gff3":
            content = client.export_genes_gff3(gene_ids)
        elif format == "fasta":
            content = client.export_genes_fasta(gene_ids)
        elif format == "gaf":
            content = client.export_annotations_gaf(gene_ids)
        else:
            raise ValueError(f"Unsupported format: {format}")

        with open(output_file, "w") as f:
            f.write(content)

        return output_file


def get_region_features(
    species: str,
    chromosome: str,
    start: int,
    end: int,
    **client_kwargs,
) -> RegionSummary:
    """
    Get all features in a genomic region.

    Args:
        species: Species name
        chromosome: Chromosome
        start: Start position
        end: End position
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        RegionSummary object
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.get_region_summary(species, chromosome, start, end)


def find_drought_tolerance_markers(
    species: Optional[str] = None,
    limit: int = 100,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Find markers and genes associated with drought tolerance.

    Args:
        species: Optional species filter
        limit: Maximum results
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        Dict with genes, markers, and QTLs
    """
    with PulseDBClient(**client_kwargs) as client:
        genes = client.get_drought_tolerance_genes(species=species, limit=limit)
        markers = client.search_markers(trait="drought", species=species, limit=limit)
        qtls = client.search_qtls(trait="drought", species=species, limit=limit)

        return {
            "genes": [g.to_dict() for g in genes],
            "markers": [m.to_dict() for m in markers],
            "qtls": qtls,
            "gene_count": len(genes),
            "marker_count": len(markers),
            "qtl_count": len(qtls),
        }


def compare_pulse_species_orthologs(
    gene_id: str,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Compare orthologs across common pulse crop species.

    Args:
        gene_id: Gene identifier
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        Ortholog comparison data
    """
    target_species = [
        "lens_culinaris",
        "cicer_arietinum",
        "phaseolus_vulgaris",
        "pisum_sativum",
        "vigna_radiata",
        "vigna_unguiculata",
        "cajanus_cajan",
    ]

    with PulseDBClient(**client_kwargs) as client:
        return client.compare_species_orthologs(gene_id, target_species)


def batch_get_gene_annotations(
    gene_ids: List[str],
    **client_kwargs,
) -> BatchResult:
    """
    Get annotations for multiple genes.

    Args:
        gene_ids: List of gene identifiers
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        BatchResult with annotation data
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.get_annotations_batch(gene_ids)


def get_expression_profile_summary(
    gene_id: str,
    **client_kwargs,
) -> ExpressionProfile:
    """
    Get expression profile summary for a gene.

    Args:
        gene_id: Gene identifier
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        ExpressionProfile object
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.get_expression_profile(gene_id)


def find_legume_specific_genes(
    gene_ids: List[str],
    **client_kwargs,
) -> List[Dict[str, Any]]:
    """
    Find genes that are conserved across legume species.

    Args:
        gene_ids: List of gene identifiers to check
        **client_kwargs: Arguments to pass to PulseDBClient

    Returns:
        List of conserved gene information
    """
    with PulseDBClient(**client_kwargs) as client:
        return client.find_conserved_genes(gene_ids, min_species=3)


# ============================================================================
# Example Usage
# ============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("PulseDB Client - Quick Test")
    print("=" * 70)

    with get_pulsedb_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available (may need to check URL)")

        # Test species list
        print("\n2. Getting species list...")
        species = client.list_species()
        print(f"   Found {len(species)} species:")
        for sp in species[:5]:
            name = sp.get("name", sp.get("scientific_name", "Unknown"))
            common = sp.get("common_name", "")
            print(f"   - {name} ({common})")

        # Test gene search
        print("\n3. Searching for drought-related genes in lentil...")
        try:
            genes = client.search_genes("drought", species="lentil", limit=5)
            print(f"   Found {len(genes)} genes")
            for gene in genes[:3]:
                print(f"   - {gene.gene_id}: {gene.symbol or gene.name or 'No name'}")
        except PulseDBError as e:
            print(f"   Error: {e}")

        # Test marker search
        print("\n4. Searching for SSR markers in chickpea...")
        try:
            markers = client.search_markers(species="chickpea", marker_type="ssr", limit=5)
            print(f"   Found {len(markers)} markers")
            for marker in markers[:3]:
                print(f"   - {marker.marker_id}: {marker.name or 'No name'}")
        except PulseDBError as e:
            print(f"   Error: {e}")

        # Test pathway search
        print("\n5. Searching for nitrogen pathways...")
        try:
            pathways = client.search_pathways("nitrogen", limit=5)
            print(f"   Found {len(pathways)} pathways")
            for pathway in pathways[:3]:
                print(f"   - {pathway.pathway_id}: {pathway.name}")
        except PulseDBError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
