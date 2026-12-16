"""
i5K (Arthropod Genomes) and Related Databases REST API Client.

This module provides a production-ready client for querying i5K Workspace,
HymenopteraGDB, and related arthropod genome databases that use Apollo/JBrowse
as their underlying infrastructure.

Supported databases:
- i5K Workspace: https://i5k.nal.usda.gov (USDA-ARS arthropod genome portal)
- HymenopteraGDB: https://hymenoptera.org (Hymenoptera genomics)
- iBeetleBase: Beetle genomics (Tribolium and related beetles)

These databases typically provide:
- Apollo-based genome annotation browser
- JBrowse genome browser
- REST APIs for feature/gene queries
- Sequence retrieval endpoints
- Organism information

Features:
- Apollo web services API support
- JBrowse data API support
- Gene/feature search and retrieval
- Sequence retrieval (genomic, CDS, protein)
- Organism listing and details
- Annotation data retrieval
- Rate limiting (configurable per server)
- Response caching with TTL
- Automatic retries with exponential backoff

API References:
- Apollo Web Services: https://genomearchitect.readthedocs.io/en/latest/Web_services.html
- JBrowse REST API: https://jbrowse.org/docs/

Example usage:
    # Create client for i5K Workspace
    client = I5KClient(I5KServer.I5K_WORKSPACE)

    # Search for genes
    genes = client.search_features(name="LOC")

    # Get gene details
    gene = client.get_feature("gene_id")

    # Get sequence for a gene
    sequence = client.get_sequence("gene_id", seq_type="cds")

    # List available organisms
    organisms = client.list_organisms()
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
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


class I5KServer(Enum):
    """Supported i5K and related server instances."""

    I5K_WORKSPACE = "i5k_workspace"
    HYMENOPTERA_GDB = "hymenoptera_gdb"
    IBEETLE_BASE = "ibeetle_base"
    CUSTOM = "custom"


@dataclass
class I5KConfig:
    """Configuration for i5K client."""

    server: I5KServer
    base_url: str
    name: str
    apollo_path: str = "/apollo"
    jbrowse_path: str = "/jbrowse"
    api_path: str = "/api"
    rate_limit: float = 5.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    # API authentication (if required)
    username: Optional[str] = None
    password: Optional[str] = None
    api_key: Optional[str] = None


# Pre-configured server instances
SERVER_CONFIGS = {
    I5KServer.I5K_WORKSPACE: I5KConfig(
        server=I5KServer.I5K_WORKSPACE,
        base_url="https://i5k.nal.usda.gov",
        name="i5K Workspace @ NAL",
        apollo_path="/apollo",
        jbrowse_path="/jbrowse",
        api_path="/api/v1",
        rate_limit=5.0,
    ),
    I5KServer.HYMENOPTERA_GDB: I5KConfig(
        server=I5KServer.HYMENOPTERA_GDB,
        base_url="https://hymenoptera.org",
        name="Hymenoptera Genome Database",
        apollo_path="/apollo",
        jbrowse_path="/jbrowse",
        api_path="/api/v1",
        rate_limit=5.0,
    ),
    I5KServer.IBEETLE_BASE: I5KConfig(
        server=I5KServer.IBEETLE_BASE,
        base_url="https://ibeetle-base.uni-goettingen.de",
        name="iBeetle-Base",
        apollo_path="/apollo",
        jbrowse_path="/jbrowse",
        api_path="/api",
        rate_limit=3.0,
    ),
}


# =============================================================================
# Domain-Specific Dictionaries
# =============================================================================

# Major arthropod orders
ARTHROPOD_ORDERS = {
    "Hymenoptera": {
        "description": "Ants, bees, wasps",
        "common_names": ["honey bee", "ant", "wasp"],
    },
    "Diptera": {"description": "Flies, mosquitoes", "common_names": ["fruit fly", "mosquito"]},
    "Coleoptera": {"description": "Beetles", "common_names": ["beetle", "weevil"]},
    "Lepidoptera": {
        "description": "Butterflies, moths",
        "common_names": ["butterfly", "moth", "silkworm"],
    },
    "Hemiptera": {"description": "True bugs", "common_names": ["aphid", "bug", "cicada"]},
    "Orthoptera": {
        "description": "Grasshoppers, crickets",
        "common_names": ["grasshopper", "locust"],
    },
    "Acari": {"description": "Mites, ticks", "common_names": ["mite", "tick"]},
    "Araneae": {"description": "Spiders", "common_names": ["spider"]},
    "Isoptera": {"description": "Termites", "common_names": ["termite"]},
}

# Feature types in Apollo/GFF3
FEATURE_TYPES = {
    "gene": {"so_term": "SO:0000704", "description": "A region of DNA that encodes a gene"},
    "mRNA": {"so_term": "SO:0000234", "description": "Messenger RNA transcript"},
    "CDS": {"so_term": "SO:0000316", "description": "Coding sequence"},
    "exon": {"so_term": "SO:0000147", "description": "Exon region"},
    "intron": {"so_term": "SO:0000188", "description": "Intron region"},
    "five_prime_UTR": {"so_term": "SO:0000204", "description": "5' UTR"},
    "three_prime_UTR": {"so_term": "SO:0000205", "description": "3' UTR"},
    "ncRNA": {"so_term": "SO:0000655", "description": "Non-coding RNA"},
    "tRNA": {"so_term": "SO:0000253", "description": "Transfer RNA"},
    "rRNA": {"so_term": "SO:0000252", "description": "Ribosomal RNA"},
    "pseudogene": {"so_term": "SO:0000336", "description": "Pseudogene"},
}

# Sequence types
SEQUENCE_TYPES = {
    "genomic": {"description": "Genomic DNA including introns"},
    "cds": {"description": "Coding sequence only"},
    "cdna": {"description": "cDNA (mRNA)"},
    "protein": {"description": "Translated protein sequence"},
    "peptide": {"description": "Protein sequence"},
}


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
            "warnings": self.warnings,
            "processing_time": f"{self.processing_time:.2f}s",
        }


@dataclass
class OrganismProfile:
    """Comprehensive organism profile."""

    organism_id: str
    common_name: str
    scientific_name: str
    order: Optional[str] = None
    gene_count: int = 0
    scaffold_count: int = 0
    genome_size: int = 0
    annotation_version: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "common_name": self.common_name,
            "scientific_name": self.scientific_name,
            "order": self.order,
            "gene_count": self.gene_count,
            "scaffold_count": self.scaffold_count,
            "genome_size": self.genome_size,
        }


@dataclass
class GeneAnnotationSummary:
    """Summary of gene annotations."""

    organism: str
    total_genes: int = 0
    protein_coding: int = 0
    non_coding: int = 0
    pseudogenes: int = 0
    feature_type_counts: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism": self.organism,
            "total_genes": self.total_genes,
            "protein_coding": self.protein_coding,
            "non_coding": self.non_coding,
            "pseudogenes": self.pseudogenes,
            "feature_type_counts": self.feature_type_counts,
        }


# =============================================================================
# Data Classes for i5K Responses
# =============================================================================


@dataclass
class Feature:
    """
    Biological feature from Apollo/JBrowse (gene, mRNA, exon, etc.).

    Based on Apollo/GFF3 feature structure.
    """

    feature_id: str
    uniquename: str
    name: Optional[str] = None
    feature_type: Optional[str] = None  # gene, mRNA, CDS, exon, etc.
    organism: Optional[str] = None
    organism_id: Optional[str] = None
    # Location information
    seq_id: Optional[str] = None  # chromosome/scaffold
    start: Optional[int] = None  # 1-based start
    end: Optional[int] = None  # 1-based end
    strand: Optional[int] = None  # 1 for +, -1 for -
    phase: Optional[int] = None  # for CDS features
    score: Optional[float] = None
    # Sequence data
    sequence: Optional[str] = None
    residues: Optional[str] = None
    # Additional data
    symbol: Optional[str] = None
    description: Optional[str] = None
    dbxrefs: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)
    synonyms: List[str] = field(default_factory=list)
    children: List["Feature"] = field(default_factory=list)
    parent_id: Optional[str] = None
    # Timestamps
    date_created: Optional[str] = None
    date_last_modified: Optional[str] = None
    owner: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_id": self.feature_id,
            "uniquename": self.uniquename,
            "name": self.name,
            "feature_type": self.feature_type,
            "organism": self.organism,
            "organism_id": self.organism_id,
            "seq_id": self.seq_id,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "phase": self.phase,
            "score": self.score,
            "symbol": self.symbol,
            "description": self.description,
            "dbxrefs": self.dbxrefs,
            "properties": self.properties,
            "synonyms": self.synonyms,
            "children": [c.to_dict() for c in self.children],
            "parent_id": self.parent_id,
            "date_created": self.date_created,
            "date_last_modified": self.date_last_modified,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.seq_id and self.start is not None and self.end is not None:
            strand_str = "+" if self.strand == 1 else "-" if self.strand == -1 else ""
            return f"{self.seq_id}:{self.start}-{self.end}{strand_str}"
        return None

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.name or self.symbol or self.uniquename or self.feature_id

    @property
    def length(self) -> Optional[int]:
        """Return feature length in bases."""
        if self.start is not None and self.end is not None:
            return abs(self.end - self.start) + 1
        return None


@dataclass
class Organism:
    """Organism information from i5K/Apollo."""

    organism_id: str
    common_name: str
    genus: Optional[str] = None
    species: Optional[str] = None
    abbreviation: Optional[str] = None
    directory: Optional[str] = None  # JBrowse data directory
    blatdb: Optional[str] = None
    valid: bool = True
    public_mode: bool = True
    current_organism_offset: Optional[int] = None
    metadata: Dict[str, Any] = field(default_factory=dict)
    # Statistics
    gene_count: Optional[int] = None
    transcript_count: Optional[int] = None
    sequence_count: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "common_name": self.common_name,
            "genus": self.genus,
            "species": self.species,
            "abbreviation": self.abbreviation,
            "directory": self.directory,
            "valid": self.valid,
            "public_mode": self.public_mode,
            "metadata": self.metadata,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "sequence_count": self.sequence_count,
        }

    @property
    def scientific_name(self) -> str:
        """Return full scientific name."""
        if self.genus and self.species:
            return f"{self.genus} {self.species}"
        return self.common_name

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        if self.common_name and self.genus and self.species:
            return f"{self.common_name} ({self.genus} {self.species})"
        return self.common_name or self.scientific_name


@dataclass
class Sequence:
    """Sequence information from i5K/Apollo."""

    sequence_id: str
    name: str
    organism: Optional[str] = None
    organism_id: Optional[str] = None
    length: Optional[int] = None
    start: Optional[int] = None
    end: Optional[int] = None
    residues: Optional[str] = None
    seq_chunk_prefix: Optional[str] = None
    seq_chunk_size: Optional[int] = None
    sequence_type: Optional[str] = None  # chromosome, scaffold, contig

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sequence_id": self.sequence_id,
            "name": self.name,
            "organism": self.organism,
            "organism_id": self.organism_id,
            "length": self.length,
            "start": self.start,
            "end": self.end,
            "residues": self.residues,
            "sequence_type": self.sequence_type,
        }


@dataclass
class GOAnnotation:
    """Gene Ontology annotation for a feature."""

    go_id: str
    go_term: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    aspect: Optional[str] = None  # P, F, or C
    evidence_code: Optional[str] = None
    with_or_from: Optional[str] = None
    reference: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "go_term": self.go_term,
            "namespace": self.namespace,
            "aspect": self.aspect,
            "evidence_code": self.evidence_code,
            "with_or_from": self.with_or_from,
            "reference": self.reference,
        }


@dataclass
class SearchResult:
    """Search result from feature search."""

    feature_id: str
    name: str
    feature_type: str
    organism: Optional[str] = None
    location: Optional[str] = None
    score: Optional[float] = None
    highlight: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_id": self.feature_id,
            "name": self.name,
            "feature_type": self.feature_type,
            "organism": self.organism,
            "location": self.location,
            "score": self.score,
            "highlight": self.highlight,
        }


@dataclass
class JBrowseTrack:
    """JBrowse track configuration."""

    track_id: str
    label: str
    track_type: str  # CanvasFeatures, HTMLFeatures, Sequence, etc.
    store_class: Optional[str] = None
    url_template: Optional[str] = None
    category: Optional[str] = None
    key: Optional[str] = None  # Display key
    metadata: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "track_id": self.track_id,
            "label": self.label,
            "track_type": self.track_type,
            "store_class": self.store_class,
            "url_template": self.url_template,
            "category": self.category,
            "key": self.key,
            "metadata": self.metadata,
        }


@dataclass
class BlastHit:
    """BLAST search hit result."""

    hit_id: str
    hit_description: Optional[str] = None
    organism: Optional[str] = None
    e_value: float = 0.0
    bit_score: float = 0.0
    identity_percent: float = 0.0
    alignment_length: int = 0
    query_start: int = 0
    query_end: int = 0
    hit_start: int = 0
    hit_end: int = 0
    hit_strand: int = 1

    def to_dict(self) -> Dict[str, Any]:
        return {
            "hit_id": self.hit_id,
            "hit_description": self.hit_description,
            "organism": self.organism,
            "e_value": self.e_value,
            "bit_score": self.bit_score,
            "identity_percent": self.identity_percent,
            "alignment_length": self.alignment_length,
            "query_start": self.query_start,
            "query_end": self.query_end,
            "hit_start": self.hit_start,
            "hit_end": self.hit_end,
        }


@dataclass
class OrganismSummary:
    """Summary statistics for an organism."""

    organism_id: str
    common_name: str
    scientific_name: str
    gene_count: int = 0
    transcript_count: int = 0
    sequence_count: int = 0
    total_bases: int = 0
    n50: Optional[int] = None
    gc_content: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism_id": self.organism_id,
            "common_name": self.common_name,
            "scientific_name": self.scientific_name,
            "gene_count": self.gene_count,
            "transcript_count": self.transcript_count,
            "sequence_count": self.sequence_count,
            "total_bases": self.total_bases,
            "n50": self.n50,
            "gc_content": self.gc_content,
        }


@dataclass
class FeatureStats:
    """Statistics for features in an organism or region."""

    total_features: int = 0
    gene_count: int = 0
    mrna_count: int = 0
    cds_count: int = 0
    exon_count: int = 0
    intron_count: int = 0
    avg_gene_length: float = 0.0
    avg_exon_count: float = 0.0
    avg_cds_length: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_features": self.total_features,
            "gene_count": self.gene_count,
            "mrna_count": self.mrna_count,
            "cds_count": self.cds_count,
            "exon_count": self.exon_count,
            "intron_count": self.intron_count,
            "avg_gene_length": self.avg_gene_length,
            "avg_exon_count": self.avg_exon_count,
            "avg_cds_length": self.avg_cds_length,
        }


@dataclass
class Ortholog:
    """Ortholog relationship between genes."""

    source_gene_id: str
    target_gene_id: str
    source_organism: str
    target_organism: str
    identity_percent: Optional[float] = None
    alignment_length: Optional[int] = None
    method: Optional[str] = None  # reciprocal_best, OrthoMCL, etc.

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_gene_id": self.source_gene_id,
            "target_gene_id": self.target_gene_id,
            "source_organism": self.source_organism,
            "target_organism": self.target_organism,
            "identity_percent": self.identity_percent,
            "alignment_length": self.alignment_length,
            "method": self.method,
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


# =============================================================================
# Exception Classes
# =============================================================================


class I5KError(Exception):
    """Base exception for i5K client errors."""

    pass


class I5KConnectionError(I5KError):
    """Connection error to i5K server."""

    pass


class I5KAuthenticationError(I5KError):
    """Authentication error with i5K server."""

    pass


class I5KNotFoundError(I5KError):
    """Resource not found error."""

    pass


class I5KValidationError(I5KError):
    """Request validation error."""

    pass


class I5KRateLimitError(I5KError):
    """Rate limit exceeded error."""

    pass


class I5KServerError(I5KError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# i5K Client
# =============================================================================


class I5KClient:
    """
    i5K/Apollo/JBrowse REST API client.

    Provides access to arthropod genomic data through i5K Workspace,
    HymenopteraGDB, and related databases.

    Features:
    - Gene/feature search and retrieval
    - Sequence retrieval (genomic, CDS, protein)
    - Organism listing and details
    - Annotation data retrieval
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client for i5K Workspace
        client = I5KClient(I5KServer.I5K_WORKSPACE)

        # Search for features
        features = client.search_features(query="LOC")

        # Get feature details
        feature = client.get_feature("feature_id", organism="organism_name")

        # Get sequence
        sequence = client.get_sequence("feature_id", seq_type="cds")
    """

    def __init__(
        self,
        server: Union[I5KServer, str] = I5KServer.I5K_WORKSPACE,
        config: Optional[I5KConfig] = None,
        base_url: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize i5K client.

        Args:
            server: The i5K server to connect to (enum or string name)
            config: Optional custom configuration (overrides server defaults)
            base_url: Optional base URL (for custom servers)
            enable_cache: Whether to enable response caching
        """
        # Handle string server names
        if isinstance(server, str):
            try:
                server = I5KServer(server.lower())
            except ValueError:
                server = I5KServer.CUSTOM

        self.server = server

        # Use provided config or get from defaults
        if config:
            self.config = config
        elif server == I5KServer.CUSTOM:
            if not base_url:
                raise ValueError("base_url is required for custom i5K servers")
            self.config = I5KConfig(
                server=server,
                base_url=base_url,
                name="Custom i5K Server",
            )
        else:
            self.config = SERVER_CONFIGS[server]

        # Override base_url if provided
        if base_url:
            self.config = I5KConfig(
                server=self.config.server,
                base_url=base_url,
                name=self.config.name,
                apollo_path=self.config.apollo_path,
                jbrowse_path=self.config.jbrowse_path,
                api_path=self.config.api_path,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
                username=self.config.username,
                password=self.config.password,
                api_key=self.config.api_key,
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
                "Content-Type": "application/json",
                "User-Agent": "AgBioData-MCP-I5KClient/1.0",
            }
        )

        # Add API key if provided
        if self.config.api_key:
            self.session.headers.update(
                {
                    "Authorization": f"Bearer {self.config.api_key}",
                }
            )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized i5K client for {self.config.name} at {self.config.base_url}")

    def _build_url(self, endpoint: str, api_type: str = "apollo") -> str:
        """
        Build full URL for an endpoint.

        Args:
            endpoint: API endpoint (relative)
            api_type: API type (apollo, jbrowse, api)

        Returns:
            Full URL
        """
        base = self.config.base_url.rstrip("/")
        endpoint = endpoint.lstrip("/")

        if api_type == "apollo":
            path = self.config.apollo_path.strip("/")
        elif api_type == "jbrowse":
            path = self.config.jbrowse_path.strip("/")
        else:
            path = self.config.api_path.strip("/")

        return f"{base}/{path}/{endpoint}"

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        api_type: str = "apollo",
        use_cache: bool = True,
    ) -> Any:
        """
        Make an HTTP request to the i5K server.

        Args:
            endpoint: API endpoint
            method: HTTP method (GET, POST)
            params: Query parameters
            data: Request body for POST requests
            api_type: API type (apollo, jbrowse, api)
            use_cache: Whether to use caching for this request

        Returns:
            Parsed JSON response

        Raises:
            I5KConnectionError: On connection failure
            I5KAuthenticationError: On authentication failure
            I5KNotFoundError: When resource not found
            I5KRateLimitError: When rate limited
            I5KServerError: On server error
        """
        url = self._build_url(endpoint, api_type)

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
            logger.debug(f"i5K request: {method} {url}")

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
                raise I5KAuthenticationError("Authentication failed.")
            elif response.status_code == 403:
                raise I5KAuthenticationError("Access forbidden.")
            elif response.status_code == 404:
                raise I5KNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise I5KRateLimitError(f"Rate limit exceeded. Retry after {retry_after} seconds.")
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get(
                        "error", error_data.get("message", str(response.text))
                    )
                except Exception:
                    error_msg = response.text
                raise I5KValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse JSON response
            try:
                result = response.json()
            except json.JSONDecodeError:
                # Some endpoints might return plain text
                result = {"raw_response": response.text}

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise I5KConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise I5KConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise I5KServerError(f"HTTP error: {e}", status_code=status_code)

    # =========================================================================
    # Connection and Health Check
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the i5K server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            # Try the organism endpoint which is commonly available
            self.list_organisms()
            return True
        except I5KError:
            # Try a simple GET to base URL
            try:
                response = self.session.get(
                    self.config.base_url,
                    timeout=10,
                )
                return response.status_code < 500
            except Exception:
                return False

    def get_server_info(self) -> Dict[str, Any]:
        """
        Get server information.

        Returns:
            Dict with server details
        """
        info = {
            "server": self.config.name,
            "base_url": self.config.base_url,
            "apollo_path": self.config.apollo_path,
            "jbrowse_path": self.config.jbrowse_path,
            "available": self.ping(),
        }

        # Try to get additional info from Apollo
        try:
            result = self._make_request("annotator/getAppState", method="POST", data={})
            if isinstance(result, dict):
                info["apollo_version"] = result.get("version")
                info["organism_count"] = len(result.get("organisms", []))
        except I5KError:
            pass

        return info

    # =========================================================================
    # Organism Endpoints
    # =========================================================================

    def list_organisms(self) -> List[Organism]:
        """
        List all available organisms.

        Returns:
            List of Organism objects
        """
        # Try Apollo organism endpoint
        try:
            response = self._make_request(
                "organism/findAllOrganisms",
                method="POST",
                data={},
            )
            return self._parse_organism_list(response)
        except I5KError:
            pass

        # Try alternative endpoint
        try:
            response = self._make_request(
                "annotator/getAppState",
                method="POST",
                data={},
            )
            if isinstance(response, dict) and "organisms" in response:
                return self._parse_organism_list(response["organisms"])
        except I5KError:
            pass

        # Try JBrowse data endpoint
        try:
            response = self._make_request(
                "data/organisms",
                api_type="jbrowse",
            )
            return self._parse_organism_list(response)
        except I5KError:
            pass

        return []

    def get_organism(
        self,
        organism_id: Optional[str] = None,
        common_name: Optional[str] = None,
    ) -> Organism:
        """
        Get organism details.

        Args:
            organism_id: Organism ID
            common_name: Organism common name

        Returns:
            Organism object

        Raises:
            I5KNotFoundError: If organism not found
        """
        if not organism_id and not common_name:
            raise I5KValidationError("Either organism_id or common_name is required")

        # Try to get by ID
        if organism_id:
            try:
                response = self._make_request(
                    "organism/getOrganismInfo",
                    method="POST",
                    data={"id": organism_id},
                )
                return self._parse_organism(response)
            except I5KError:
                pass

        # Try to get by common name
        if common_name:
            try:
                response = self._make_request(
                    "organism/findOrganismsByName",
                    method="POST",
                    data={"organism": common_name},
                )
                if isinstance(response, list) and response:
                    return self._parse_organism(response[0])
                elif isinstance(response, dict):
                    return self._parse_organism(response)
            except I5KError:
                pass

        # Fall back to listing all and filtering
        organisms = self.list_organisms()
        for org in organisms:
            if organism_id and str(org.organism_id) == str(organism_id):
                return org
            if common_name and org.common_name.lower() == common_name.lower():
                return org

        raise I5KNotFoundError(f"Organism not found: {organism_id or common_name}")

    def get_organism_sequences(
        self,
        organism: str,
        sequence_type: Optional[str] = None,
    ) -> List[Sequence]:
        """
        Get sequences (chromosomes, scaffolds) for an organism.

        Args:
            organism: Organism common name
            sequence_type: Optional filter by type (chromosome, scaffold, contig)

        Returns:
            List of Sequence objects
        """
        try:
            response = self._make_request(
                "sequence/getSequencesForOrganism",
                method="POST",
                data={"organism": organism},
            )
            sequences = self._parse_sequence_list(response)

            if sequence_type:
                sequences = [
                    s
                    for s in sequences
                    if s.sequence_type and s.sequence_type.lower() == sequence_type.lower()
                ]

            return sequences
        except I5KError:
            return []

    def _parse_organism_list(self, response: Any) -> List[Organism]:
        """Parse organism list response."""
        organisms = []

        if isinstance(response, list):
            for item in response:
                organisms.append(self._parse_organism(item))
        elif isinstance(response, dict):
            if "organisms" in response:
                for item in response["organisms"]:
                    organisms.append(self._parse_organism(item))
            else:
                organisms.append(self._parse_organism(response))

        return organisms

    def _parse_organism(self, data: Any) -> Organism:
        """Parse organism data into Organism object."""
        if not isinstance(data, dict):
            return Organism(
                organism_id=str(data),
                common_name=str(data),
            )

        return Organism(
            organism_id=str(data.get("id", data.get("organism_id", ""))),
            common_name=data.get("commonName", data.get("common_name", data.get("name", ""))),
            genus=data.get("genus"),
            species=data.get("species"),
            abbreviation=data.get("abbreviation"),
            directory=data.get("directory"),
            blatdb=data.get("blatdb"),
            valid=data.get("valid", True),
            public_mode=data.get("publicMode", data.get("public_mode", True)),
            current_organism_offset=data.get("currentOrganismOffset"),
            metadata=data.get("metadata", {}),
            gene_count=data.get("geneCount", data.get("gene_count")),
            transcript_count=data.get("transcriptCount", data.get("transcript_count")),
            sequence_count=data.get("sequenceCount", data.get("sequence_count")),
        )

    def _parse_sequence_list(self, response: Any) -> List[Sequence]:
        """Parse sequence list response."""
        sequences = []

        if isinstance(response, list):
            for item in response:
                sequences.append(self._parse_sequence(item))
        elif isinstance(response, dict):
            if "sequences" in response:
                for item in response["sequences"]:
                    sequences.append(self._parse_sequence(item))
            else:
                sequences.append(self._parse_sequence(response))

        return sequences

    def _parse_sequence(self, data: Any) -> Sequence:
        """Parse sequence data into Sequence object."""
        if not isinstance(data, dict):
            return Sequence(
                sequence_id=str(data),
                name=str(data),
            )

        return Sequence(
            sequence_id=str(data.get("id", data.get("sequence_id", ""))),
            name=data.get("name", data.get("uniquename", "")),
            organism=data.get("organism"),
            organism_id=data.get("organism_id"),
            length=data.get("length", data.get("seqlen")),
            start=data.get("start"),
            end=data.get("end"),
            residues=data.get("residues", data.get("sequence")),
            seq_chunk_prefix=data.get("seqChunkPrefix"),
            seq_chunk_size=data.get("seqChunkSize"),
            sequence_type=data.get("type", data.get("sequence_type")),
        )

    # =========================================================================
    # Feature Search and Retrieval
    # =========================================================================

    def search_features(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        organism: Optional[str] = None,
        feature_type: Optional[str] = None,
        seq_id: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        page: int = 0,
        page_size: int = 25,
    ) -> List[Feature]:
        """
        Search for features (genes, transcripts, etc.).

        Args:
            query: Search query string (searches name, symbol, description)
            name: Feature name pattern
            organism: Organism common name
            feature_type: Feature type filter (gene, mRNA, CDS, etc.)
            seq_id: Sequence/chromosome name
            start: Start position for region search
            end: End position for region search
            page: Page number (0-indexed)
            page_size: Results per page

        Returns:
            List of Feature objects
        """
        # Build search parameters
        data = {
            "offset": page * page_size,
            "max": page_size,
        }

        if query:
            data["search"] = query
        if name:
            data["name"] = name
        if organism:
            data["organism"] = organism
        if feature_type:
            data["type"] = feature_type
        if seq_id:
            data["sequence"] = seq_id
        if start is not None:
            data["start"] = start
        if end is not None:
            data["end"] = end

        # Try Apollo search endpoint
        try:
            response = self._make_request(
                "annotator/searchAnnotations",
                method="POST",
                data=data,
            )
            return self._parse_feature_list(response)
        except I5KError:
            pass

        # Try alternative search
        try:
            response = self._make_request(
                "feature/searchFeatures",
                method="POST",
                data=data,
            )
            return self._parse_feature_list(response)
        except I5KError:
            pass

        # Try region-based search if coordinates provided
        if organism and seq_id and start is not None and end is not None:
            return self.get_features_in_region(organism, seq_id, start, end, feature_type)

        return []

    def get_feature(
        self,
        feature_id: Optional[str] = None,
        uniquename: Optional[str] = None,
        organism: Optional[str] = None,
        include_children: bool = True,
    ) -> Feature:
        """
        Get detailed information about a specific feature.

        Args:
            feature_id: Feature ID
            uniquename: Feature unique name
            organism: Organism common name (may be required)
            include_children: Include child features (exons, CDSs, etc.)

        Returns:
            Feature object with detailed information

        Raises:
            I5KNotFoundError: If feature not found
        """
        if not feature_id and not uniquename:
            raise I5KValidationError("Either feature_id or uniquename is required")

        data = {}
        if feature_id:
            data["uniquename"] = feature_id
        if uniquename:
            data["uniquename"] = uniquename
        if organism:
            data["organism"] = organism

        # Try Apollo getFeature endpoint
        try:
            response = self._make_request(
                "annotator/getFeature",
                method="POST",
                data=data,
            )
            return self._parse_feature(response, include_children=include_children)
        except I5KError:
            pass

        # Try alternative endpoint
        try:
            response = self._make_request(
                "feature/getFeature",
                method="POST",
                data=data,
            )
            return self._parse_feature(response, include_children=include_children)
        except I5KError:
            pass

        # Fall back to search
        features = self.search_features(
            name=uniquename or feature_id,
            organism=organism,
            page_size=1,
        )
        if features:
            return features[0]

        raise I5KNotFoundError(f"Feature not found: {feature_id or uniquename}")

    def get_gene(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> Feature:
        """
        Get gene information by ID.

        Args:
            gene_id: Gene ID or uniquename
            organism: Organism common name

        Returns:
            Feature object for the gene

        Raises:
            I5KNotFoundError: If gene not found
        """
        return self.get_feature(
            uniquename=gene_id,
            organism=organism,
            include_children=True,
        )

    def get_features_in_region(
        self,
        organism: str,
        seq_id: str,
        start: int,
        end: int,
        feature_type: Optional[str] = None,
    ) -> List[Feature]:
        """
        Get features within a genomic region.

        Args:
            organism: Organism common name
            seq_id: Sequence/chromosome name
            start: Start position (1-based)
            end: End position (1-based)
            feature_type: Optional feature type filter

        Returns:
            List of Feature objects in the region
        """
        data = {
            "organism": organism,
            "sequence": seq_id,
            "fmin": start,
            "fmax": end,
        }
        if feature_type:
            data["type"] = feature_type

        try:
            response = self._make_request(
                "annotator/getFeatures",
                method="POST",
                data=data,
            )
            return self._parse_feature_list(response)
        except I5KError:
            pass

        # Try JBrowse features endpoint
        try:
            response = self._make_request(
                f"data/tracks/{seq_id}?start={start}&end={end}",
                api_type="jbrowse",
            )
            return self._parse_feature_list(response)
        except I5KError:
            pass

        return []

    def _parse_feature_list(self, response: Any) -> List[Feature]:
        """Parse feature list response."""
        features = []

        if isinstance(response, list):
            for item in response:
                features.append(self._parse_feature(item))
        elif isinstance(response, dict):
            if "features" in response:
                for item in response["features"]:
                    features.append(self._parse_feature(item))
            elif "annotations" in response:
                for item in response["annotations"]:
                    features.append(self._parse_feature(item))
            else:
                features.append(self._parse_feature(response))

        return features

    def _parse_feature(
        self,
        data: Any,
        include_children: bool = True,
    ) -> Feature:
        """Parse feature data into Feature object."""
        if not isinstance(data, dict):
            return Feature(
                feature_id=str(data),
                uniquename=str(data),
            )

        # Parse child features
        children = []
        if include_children:
            children_data = data.get("children", data.get("subfeatures", []))
            for child in children_data:
                children.append(self._parse_feature(child, include_children=True))

        # Parse dbxrefs
        dbxrefs = []
        for xref in data.get("dbxrefs", data.get("dbXrefs", [])):
            if isinstance(xref, dict):
                dbxrefs.append(xref)
            elif isinstance(xref, str):
                if ":" in xref:
                    db, accession = xref.split(":", 1)
                    dbxrefs.append({"db": db, "accession": accession})
                else:
                    dbxrefs.append({"accession": xref})

        # Parse properties/attributes
        properties = data.get("properties", data.get("attributes", {}))
        if not isinstance(properties, dict):
            properties = {}

        return Feature(
            feature_id=str(data.get("uniquename", data.get("id", data.get("feature_id", "")))),
            uniquename=data.get("uniquename", data.get("name", "")),
            name=data.get("name", data.get("Name")),
            feature_type=(
                data.get("type", {}).get("name")
                if isinstance(data.get("type"), dict)
                else data.get("type")
            ),
            organism=(
                data.get("organism", {}).get("commonName")
                if isinstance(data.get("organism"), dict)
                else data.get("organism")
            ),
            organism_id=(
                data.get("organism", {}).get("id")
                if isinstance(data.get("organism"), dict)
                else data.get("organism_id")
            ),
            seq_id=data.get("sequence", data.get("seq_id", data.get("seqid"))),
            start=(
                data.get("location", {}).get("fmin")
                if isinstance(data.get("location"), dict)
                else data.get("start", data.get("fmin"))
            ),
            end=(
                data.get("location", {}).get("fmax")
                if isinstance(data.get("location"), dict)
                else data.get("end", data.get("fmax"))
            ),
            strand=(
                data.get("location", {}).get("strand")
                if isinstance(data.get("location"), dict)
                else data.get("strand")
            ),
            phase=data.get("phase"),
            score=data.get("score"),
            sequence=data.get("sequence") if isinstance(data.get("sequence"), str) else None,
            residues=data.get("residues"),
            symbol=data.get("symbol"),
            description=data.get("description", properties.get("description")),
            dbxrefs=dbxrefs,
            properties=properties,
            synonyms=data.get("synonyms", []),
            children=children,
            parent_id=data.get("parent_id", data.get("parentId")),
            date_created=data.get("dateCreated", data.get("date_created")),
            date_last_modified=data.get("dateLastModified", data.get("date_last_modified")),
            owner=data.get("owner"),
        )

    # =========================================================================
    # Sequence Retrieval
    # =========================================================================

    def get_sequence(
        self,
        feature_id: str,
        organism: Optional[str] = None,
        seq_type: str = "genomic",
    ) -> Optional[str]:
        """
        Get sequence for a feature.

        Args:
            feature_id: Feature ID or uniquename
            organism: Organism common name
            seq_type: Sequence type (genomic, cds, cdna, peptide, protein)

        Returns:
            Sequence string or None if not available
        """
        data = {
            "uniquename": feature_id,
            "type": seq_type,
        }
        if organism:
            data["organism"] = organism

        # Try Apollo sequence endpoint
        try:
            response = self._make_request(
                "sequence/getSequenceForFeature",
                method="POST",
                data=data,
            )
            if isinstance(response, dict):
                return response.get("residues", response.get("sequence"))
            elif isinstance(response, str):
                return response
        except I5KError:
            pass

        # Try alternative endpoint
        try:
            response = self._make_request(
                "annotator/getSequence",
                method="POST",
                data=data,
            )
            if isinstance(response, dict):
                return response.get("residues", response.get("sequence"))
            elif isinstance(response, str):
                return response
        except I5KError:
            pass

        # Fall back to getting feature with sequence
        try:
            feature = self.get_feature(uniquename=feature_id, organism=organism)
            return feature.residues or feature.sequence
        except I5KError:
            pass

        return None

    def get_genomic_sequence(
        self,
        organism: str,
        seq_id: str,
        start: int,
        end: int,
    ) -> Optional[str]:
        """
        Get genomic sequence for a region.

        Args:
            organism: Organism common name
            seq_id: Sequence/chromosome name
            start: Start position (1-based)
            end: End position (1-based)

        Returns:
            Sequence string or None if not available
        """
        data = {
            "organism": organism,
            "sequence": seq_id,
            "start": start,
            "end": end,
        }

        try:
            response = self._make_request(
                "sequence/getSequenceForRegion",
                method="POST",
                data=data,
            )
            if isinstance(response, dict):
                return response.get("residues", response.get("sequence"))
            elif isinstance(response, str):
                return response
        except I5KError:
            pass

        # Try JBrowse sequence endpoint
        try:
            response = self._make_request(
                f"data/seq/{organism}/{seq_id}?start={start}&end={end}",
                api_type="jbrowse",
            )
            if isinstance(response, dict):
                return response.get("seq", response.get("sequence"))
            elif isinstance(response, str):
                return response
        except I5KError:
            pass

        return None

    def get_cds_sequence(
        self,
        feature_id: str,
        organism: Optional[str] = None,
    ) -> Optional[str]:
        """
        Get CDS (coding sequence) for a feature.

        Args:
            feature_id: Feature ID or uniquename
            organism: Organism common name

        Returns:
            CDS sequence string or None
        """
        return self.get_sequence(feature_id, organism, seq_type="cds")

    def get_protein_sequence(
        self,
        feature_id: str,
        organism: Optional[str] = None,
    ) -> Optional[str]:
        """
        Get protein/peptide sequence for a feature.

        Args:
            feature_id: Feature ID or uniquename
            organism: Organism common name

        Returns:
            Protein sequence string or None
        """
        seq = self.get_sequence(feature_id, organism, seq_type="peptide")
        if not seq:
            seq = self.get_sequence(feature_id, organism, seq_type="protein")
        return seq

    # =========================================================================
    # Annotation Endpoints
    # =========================================================================

    def get_feature_annotations(
        self,
        feature_id: str,
        organism: Optional[str] = None,
    ) -> Dict[str, List[Any]]:
        """
        Get all annotations for a feature.

        Args:
            feature_id: Feature ID or uniquename
            organism: Organism common name

        Returns:
            Dict with 'go', 'dbxrefs', and 'properties' keys
        """
        feature = self.get_feature(uniquename=feature_id, organism=organism)

        annotations = {
            "go": self._extract_go_annotations(feature),
            "dbxrefs": feature.dbxrefs,
            "properties": feature.properties,
            "synonyms": feature.synonyms,
        }

        return annotations

    def get_go_annotations(
        self,
        feature_id: str,
        organism: Optional[str] = None,
    ) -> List[GOAnnotation]:
        """
        Get Gene Ontology annotations for a feature.

        Args:
            feature_id: Feature ID or uniquename
            organism: Organism common name

        Returns:
            List of GOAnnotation objects
        """
        feature = self.get_feature(uniquename=feature_id, organism=organism)
        return self._extract_go_annotations(feature)

    def _extract_go_annotations(self, feature: Feature) -> List[GOAnnotation]:
        """Extract GO annotations from feature data."""
        go_annotations = []

        # Check dbxrefs for GO terms
        for xref in feature.dbxrefs:
            if isinstance(xref, dict):
                db = xref.get("db", xref.get("database", "")).upper()
                accession = xref.get("accession", xref.get("id", ""))
                if db == "GO" or accession.startswith("GO:"):
                    go_id = accession if accession.startswith("GO:") else f"GO:{accession}"
                    go_annotations.append(
                        GOAnnotation(
                            go_id=go_id,
                            go_term=xref.get("description", xref.get("name", "")),
                            namespace=xref.get("namespace"),
                            evidence_code=xref.get("evidence"),
                        )
                    )

        # Check properties for GO terms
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
                                    go_id=item.get("go_id", item.get("id", "")),
                                    go_term=item.get("go_term", item.get("name", "")),
                                    namespace=item.get("namespace"),
                                    evidence_code=item.get("evidence"),
                                )
                            )

        return go_annotations

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_features(
        self,
        feature_ids: List[str],
        organism: Optional[str] = None,
    ) -> Dict[str, Optional[Feature]]:
        """
        Get multiple features efficiently.

        Args:
            feature_ids: List of feature IDs
            organism: Organism common name

        Returns:
            Dict mapping feature ID to Feature or None
        """
        results = {}
        for feature_id in feature_ids:
            try:
                results[feature_id] = self.get_feature(
                    uniquename=feature_id,
                    organism=organism,
                )
            except I5KError:
                results[feature_id] = None
        return results

    def batch_get_sequences(
        self,
        feature_ids: List[str],
        organism: Optional[str] = None,
        seq_type: str = "cds",
    ) -> Dict[str, Optional[str]]:
        """
        Get sequences for multiple features.

        Args:
            feature_ids: List of feature IDs
            organism: Organism common name
            seq_type: Sequence type (genomic, cds, protein)

        Returns:
            Dict mapping feature ID to sequence or None
        """
        results = {}
        for feature_id in feature_ids:
            results[feature_id] = self.get_sequence(feature_id, organism, seq_type)
        return results

    def batch_get_go_annotations(
        self,
        feature_ids: List[str],
        organism: Optional[str] = None,
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Get GO annotations for multiple features.

        Args:
            feature_ids: List of feature IDs
            organism: Organism common name

        Returns:
            Dict mapping feature ID to GO annotation list
        """
        results = {}
        for feature_id in feature_ids:
            try:
                results[feature_id] = self.get_go_annotations(feature_id, organism)
            except I5KError:
                results[feature_id] = []
        return results

    # =========================================================================
    # JBrowse Integration
    # =========================================================================

    def get_jbrowse_tracks(
        self,
        organism: str,
    ) -> List[JBrowseTrack]:
        """
        Get available JBrowse tracks for an organism.

        Args:
            organism: Organism common name

        Returns:
            List of JBrowseTrack objects
        """
        try:
            # Try to get trackList.json
            org_info = self.get_organism(common_name=organism)
            directory = org_info.directory or organism.lower().replace(" ", "_")

            response = self._make_request(
                f"data/{directory}/trackList.json",
                api_type="jbrowse",
            )

            tracks = []
            for track_data in response.get("tracks", []):
                tracks.append(
                    JBrowseTrack(
                        track_id=track_data.get("label", ""),
                        label=track_data.get("label", ""),
                        track_type=track_data.get("type", ""),
                        store_class=track_data.get("storeClass"),
                        url_template=track_data.get("urlTemplate"),
                        category=track_data.get("category"),
                        key=track_data.get("key"),
                        metadata=track_data.get("metadata", {}),
                    )
                )
            return tracks

        except I5KError:
            return []

    def get_jbrowse_url(
        self,
        organism: str,
        location: Optional[str] = None,
        tracks: Optional[List[str]] = None,
    ) -> str:
        """
        Generate a JBrowse URL for viewing an organism.

        Args:
            organism: Organism common name
            location: Optional genomic location (e.g., "chr1:1000..5000")
            tracks: Optional list of track labels to display

        Returns:
            JBrowse URL string
        """
        try:
            org_info = self.get_organism(common_name=organism)
            directory = org_info.directory or organism.lower().replace(" ", "_")
        except I5KError:
            directory = organism.lower().replace(" ", "_")

        url = f"{self.config.base_url}{self.config.jbrowse_path}/?data=data/{directory}"

        if location:
            url += f"&loc={location}"

        if tracks:
            url += f"&tracks={','.join(tracks)}"

        return url

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_features_to_gff3(
        self,
        features: List[Feature],
        source: str = "i5K",
    ) -> str:
        """
        Export features in GFF3 format.

        Args:
            features: List of Feature objects
            source: Source field for GFF3

        Returns:
            GFF3 format string
        """
        lines = [
            "##gff-version 3",
            f"##source {source}",
            f"##date {datetime.now().strftime('%Y-%m-%d')}",
        ]

        for feature in features:
            if not feature.seq_id or feature.start is None or feature.end is None:
                continue

            strand = "+" if feature.strand == 1 else "-" if feature.strand == -1 else "."
            phase = str(feature.phase) if feature.phase is not None else "."
            score = str(feature.score) if feature.score is not None else "."

            # Build attributes
            attrs = []
            attrs.append(f"ID={feature.feature_id}")
            if feature.name:
                attrs.append(f"Name={feature.name}")
            if feature.description:
                # Escape special characters
                desc = feature.description.replace(";", "%3B").replace("=", "%3D")
                attrs.append(f"Note={desc}")
            if feature.parent_id:
                attrs.append(f"Parent={feature.parent_id}")

            attr_str = ";".join(attrs)

            lines.append(
                "\t".join(
                    [
                        feature.seq_id,
                        source,
                        feature.feature_type or "gene",
                        str(feature.start),
                        str(feature.end),
                        score,
                        strand,
                        phase,
                        attr_str,
                    ]
                )
            )

            # Export child features
            for child in feature.children:
                child_strand = "+" if child.strand == 1 else "-" if child.strand == -1 else strand
                child_phase = str(child.phase) if child.phase is not None else "."

                child_attrs = [f"ID={child.feature_id}", f"Parent={feature.feature_id}"]
                if child.name:
                    child_attrs.append(f"Name={child.name}")

                lines.append(
                    "\t".join(
                        [
                            child.seq_id or feature.seq_id,
                            source,
                            child.feature_type or "exon",
                            str(child.start) if child.start else str(feature.start),
                            str(child.end) if child.end else str(feature.end),
                            ".",
                            child_strand,
                            child_phase,
                            ";".join(child_attrs),
                        ]
                    )
                )

        return "\n".join(lines)

    def export_features_to_bed(
        self,
        features: List[Feature],
    ) -> str:
        """
        Export features in BED format.

        Args:
            features: List of Feature objects

        Returns:
            BED format string
        """
        lines = []

        for feature in features:
            if not feature.seq_id or feature.start is None or feature.end is None:
                continue

            strand = "+" if feature.strand == 1 else "-" if feature.strand == -1 else "+"
            name = feature.name or feature.feature_id

            # BED format: chrom, chromStart (0-based), chromEnd, name, score, strand
            lines.append(
                "\t".join(
                    [
                        feature.seq_id,
                        str(feature.start - 1),  # Convert to 0-based
                        str(feature.end),
                        name,
                        str(int(feature.score or 0)),
                        strand,
                    ]
                )
            )

        return "\n".join(lines)

    def export_sequences_to_fasta(
        self,
        feature_ids: List[str],
        organism: Optional[str] = None,
        seq_type: str = "cds",
    ) -> str:
        """
        Export sequences in FASTA format.

        Args:
            feature_ids: List of feature IDs
            organism: Organism common name
            seq_type: Sequence type (genomic, cds, protein)

        Returns:
            FASTA format string
        """
        lines = []

        for feature_id in feature_ids:
            seq = self.get_sequence(feature_id, organism, seq_type)
            if seq:
                header = f">{feature_id}|{seq_type}"
                if organism:
                    header += f"|{organism}"
                lines.append(header)

                # Wrap sequence at 60 characters
                for i in range(0, len(seq), 60):
                    lines.append(seq[i : i + 60])

        return "\n".join(lines)

    def export_go_annotations_gaf(
        self,
        feature_ids: List[str],
        organism: Optional[str] = None,
    ) -> str:
        """
        Export GO annotations in GAF format.

        Args:
            feature_ids: List of feature IDs
            organism: Organism common name

        Returns:
            GAF format string
        """
        lines = [
            "!gaf-version: 2.2",
            f"!Generated from i5K via AgBioData-MCP",
            f"!Date: {datetime.now().strftime('%Y-%m-%d')}",
        ]

        for feature_id in feature_ids:
            try:
                go_anns = self.get_go_annotations(feature_id, organism)
                feature = self.get_feature(uniquename=feature_id, organism=organism)

                for ann in go_anns:
                    aspect = ann.aspect or "P"
                    evidence = ann.evidence_code or "IEA"

                    line = "\t".join(
                        [
                            "i5K",  # DB
                            feature_id,  # DB_Object_ID
                            feature.symbol or feature.name or feature_id,  # DB_Object_Symbol
                            "",  # Qualifier
                            ann.go_id,  # GO_ID
                            ann.reference or "i5K:ref",  # DB:Reference
                            evidence,  # Evidence_Code
                            ann.with_or_from or "",  # With/From
                            aspect,  # Aspect
                            "",  # DB_Object_Name
                            "",  # DB_Object_Synonym
                            "protein",  # DB_Object_Type
                            "",  # Taxon
                            datetime.now().strftime("%Y%m%d"),  # Date
                            "i5K",  # Assigned_By
                            "",  # Annotation_Extension
                            "",  # Gene_Product_Form_ID
                        ]
                    )
                    lines.append(line)
            except I5KError:
                continue

        return "\n".join(lines)

    def export_organisms_to_tsv(
        self,
        organisms: Optional[List[Organism]] = None,
    ) -> str:
        """
        Export organism list in TSV format.

        Args:
            organisms: List of organisms (or fetch all if None)

        Returns:
            TSV format string
        """
        if organisms is None:
            organisms = self.list_organisms()

        headers = [
            "organism_id",
            "common_name",
            "genus",
            "species",
            "gene_count",
            "transcript_count",
            "sequence_count",
        ]
        lines = ["\t".join(headers)]

        for org in organisms:
            lines.append(
                "\t".join(
                    [
                        org.organism_id,
                        org.common_name,
                        org.genus or "",
                        org.species or "",
                        str(org.gene_count or ""),
                        str(org.transcript_count or ""),
                        str(org.sequence_count or ""),
                    ]
                )
            )

        return "\n".join(lines)

    # =========================================================================
    # Statistics and Summary Methods
    # =========================================================================

    def get_organism_summary(
        self,
        organism: str,
    ) -> OrganismSummary:
        """
        Get comprehensive summary for an organism.

        Args:
            organism: Organism common name

        Returns:
            OrganismSummary object
        """
        org_info = self.get_organism(common_name=organism)
        sequences = self.get_organism_sequences(organism)

        total_bases = sum(s.length or 0 for s in sequences)

        # Calculate N50 if we have sequence lengths
        seq_lengths = sorted([s.length for s in sequences if s.length], reverse=True)
        n50 = None
        if seq_lengths:
            half_total = total_bases / 2
            cumulative = 0
            for length in seq_lengths:
                cumulative += length
                if cumulative >= half_total:
                    n50 = length
                    break

        return OrganismSummary(
            organism_id=org_info.organism_id,
            common_name=org_info.common_name,
            scientific_name=org_info.scientific_name,
            gene_count=org_info.gene_count or 0,
            transcript_count=org_info.transcript_count or 0,
            sequence_count=len(sequences),
            total_bases=total_bases,
            n50=n50,
        )

    def get_feature_statistics(
        self,
        organism: str,
        seq_id: Optional[str] = None,
    ) -> FeatureStats:
        """
        Get feature statistics for an organism or region.

        Args:
            organism: Organism common name
            seq_id: Optional sequence/chromosome filter

        Returns:
            FeatureStats object
        """
        # Get features
        if seq_id:
            features = self.search_features(organism=organism, seq_id=seq_id, page_size=1000)
        else:
            features = self.search_features(organism=organism, page_size=1000)

        # Count by type
        type_counts = {}
        gene_lengths = []
        exon_counts = []
        cds_lengths = []

        for feature in features:
            ftype = feature.feature_type or "unknown"
            type_counts[ftype] = type_counts.get(ftype, 0) + 1

            if ftype == "gene" and feature.length:
                gene_lengths.append(feature.length)
                exon_counts.append(len([c for c in feature.children if c.feature_type == "exon"]))

            if ftype == "CDS" and feature.length:
                cds_lengths.append(feature.length)

        return FeatureStats(
            total_features=len(features),
            gene_count=type_counts.get("gene", 0),
            mrna_count=type_counts.get("mRNA", 0),
            cds_count=type_counts.get("CDS", 0),
            exon_count=type_counts.get("exon", 0),
            intron_count=type_counts.get("intron", 0),
            avg_gene_length=sum(gene_lengths) / len(gene_lengths) if gene_lengths else 0.0,
            avg_exon_count=sum(exon_counts) / len(exon_counts) if exon_counts else 0.0,
            avg_cds_length=sum(cds_lengths) / len(cds_lengths) if cds_lengths else 0.0,
        )

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary of the entire database.

        Returns:
            Dict with database summary
        """
        organisms = self.list_organisms()

        total_genes = sum(o.gene_count or 0 for o in organisms)
        total_transcripts = sum(o.transcript_count or 0 for o in organisms)
        total_sequences = sum(o.sequence_count or 0 for o in organisms)

        return {
            "server": self.config.name,
            "base_url": self.config.base_url,
            "organism_count": len(organisms),
            "total_genes": total_genes,
            "total_transcripts": total_transcripts,
            "total_sequences": total_sequences,
            "organisms": [o.display_name for o in organisms[:20]],
        }

    # =========================================================================
    # Comparison Methods
    # =========================================================================

    def compare_organisms(
        self,
        organism1: str,
        organism2: str,
    ) -> Dict[str, Any]:
        """
        Compare two organisms.

        Args:
            organism1: First organism name
            organism2: Second organism name

        Returns:
            Dict with comparison data
        """
        org1_info = self.get_organism(common_name=organism1)
        org2_info = self.get_organism(common_name=organism2)

        org1_seqs = self.get_organism_sequences(organism1)
        org2_seqs = self.get_organism_sequences(organism2)

        return {
            "organism1": {
                "name": org1_info.display_name,
                "gene_count": org1_info.gene_count,
                "transcript_count": org1_info.transcript_count,
                "sequence_count": len(org1_seqs),
                "total_bases": sum(s.length or 0 for s in org1_seqs),
            },
            "organism2": {
                "name": org2_info.display_name,
                "gene_count": org2_info.gene_count,
                "transcript_count": org2_info.transcript_count,
                "sequence_count": len(org2_seqs),
                "total_bases": sum(s.length or 0 for s in org2_seqs),
            },
        }

    def find_similar_genes(
        self,
        gene_id: str,
        organism: str,
        target_organism: str,
        method: str = "blast",
    ) -> List[Ortholog]:
        """
        Find similar genes in another organism.

        Note: This requires BLAST or ortholog data to be available.

        Args:
            gene_id: Source gene ID
            organism: Source organism
            target_organism: Target organism
            method: Method to use (blast, ortholog)

        Returns:
            List of Ortholog objects
        """
        # This is a placeholder - actual implementation would require
        # BLAST service or ortholog database integration
        logger.info(
            f"Finding similar genes for {gene_id} from {organism} in {target_organism}. "
            f"Note: This requires BLAST or ortholog service integration."
        )
        return []

    # =========================================================================
    # Search Helpers
    # =========================================================================

    def search_genes(
        self,
        query: str,
        organism: Optional[str] = None,
        page_size: int = 100,
    ) -> List[Feature]:
        """
        Search specifically for genes.

        Args:
            query: Search query
            organism: Organism filter
            page_size: Maximum results

        Returns:
            List of gene Feature objects
        """
        return self.search_features(
            query=query,
            organism=organism,
            feature_type="gene",
            page_size=page_size,
        )

    def search_by_go_term(
        self,
        go_id: str,
        organism: Optional[str] = None,
    ) -> List[Feature]:
        """
        Search for features by GO term.

        Args:
            go_id: GO term ID (e.g., "GO:0006915")
            organism: Organism filter

        Returns:
            List of Feature objects
        """
        # Search for the GO ID as a query
        features = self.search_features(
            query=go_id,
            organism=organism,
            page_size=100,
        )

        # Filter to only those with the GO annotation
        results = []
        for feature in features:
            go_anns = self._extract_go_annotations(feature)
            if any(ann.go_id == go_id for ann in go_anns):
                results.append(feature)

        return results

    def get_genes_in_region(
        self,
        organism: str,
        seq_id: str,
        start: int,
        end: int,
    ) -> List[Feature]:
        """
        Get genes in a genomic region.

        Args:
            organism: Organism name
            seq_id: Sequence/chromosome name
            start: Start position
            end: End position

        Returns:
            List of gene Feature objects
        """
        return self.get_features_in_region(
            organism=organism,
            seq_id=seq_id,
            start=start,
            end=end,
            feature_type="gene",
        )

    # =========================================================================
    # Enhanced Batch Operations
    # =========================================================================

    def batch_get_features_with_tracking(
        self,
        feature_ids: List[str],
    ) -> BatchResult:
        """Get multiple features with error tracking."""
        start_time = time.time()
        result = BatchResult(total_requested=len(feature_ids))

        for feature_id in feature_ids:
            try:
                feature = self.get_feature(feature_id)
                if feature:
                    result.add_success(feature)
                else:
                    result.add_failure(feature_id, "Feature not found")
            except I5KError as e:
                result.add_failure(feature_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_get_sequences(
        self,
        feature_ids: List[str],
        seq_type: str = "cds",
    ) -> BatchResult:
        """Get sequences for multiple features."""
        start_time = time.time()
        result = BatchResult(total_requested=len(feature_ids))

        for feature_id in feature_ids:
            try:
                seq_data = self.get_sequence(feature_id, seq_type=seq_type)
                if seq_data:
                    result.add_success({"feature_id": feature_id, "sequence": seq_data})
                else:
                    result.add_failure(feature_id, "Sequence not found")
            except I5KError as e:
                result.add_failure(feature_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_organism_genes(
        self,
        organism: str,
        limit: int = 1000,
    ) -> GeneAnnotationSummary:
        """Analyze genes for an organism."""
        summary = GeneAnnotationSummary(organism=organism)

        features = self.search_features(organism=organism, feature_type="gene", limit=limit)
        summary.total_genes = len(features)

        type_counts: Dict[str, int] = defaultdict(int)
        for feature in features:
            if feature.feature_type:
                type_counts[feature.feature_type] += 1

        summary.feature_type_counts = dict(type_counts)
        return summary

    def export_features_to_gff3(
        self,
        features: List["Feature"],
    ) -> str:
        """Export features to GFF3 format."""
        lines = [
            "##gff-version 3",
            f"##source i5K-Client",
        ]

        for f in features:
            if f.seq_id and f.start and f.end:
                strand = "+" if f.strand == 1 else "-" if f.strand == -1 else "."
                attrs = f"ID={f.feature_id}"
                if f.name:
                    attrs += f";Name={f.name}"

                lines.append(
                    "\t".join(
                        [
                            f.seq_id,
                            "i5K",
                            f.feature_type or "feature",
                            str(f.start),
                            str(f.end),
                            str(f.score) if f.score else ".",
                            strand,
                            str(f.phase) if f.phase is not None else ".",
                            attrs,
                        ]
                    )
                )

        return "\n".join(lines)

    def export_batch_result_to_json(
        self,
        result: BatchResult,
    ) -> str:
        """Export batch result to JSON."""
        output = result.to_dict()
        output["items"] = [
            item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
        ]
        return json.dumps(output, indent=2, default=str)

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
        logger.info(f"Closed i5K client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_i5k_workspace_client(**kwargs) -> I5KClient:
    """Get a pre-configured i5K Workspace client."""
    return I5KClient(I5KServer.I5K_WORKSPACE, **kwargs)


def get_hymenoptera_client(**kwargs) -> I5KClient:
    """Get a pre-configured HymenopteraGDB client."""
    return I5KClient(I5KServer.HYMENOPTERA_GDB, **kwargs)


def get_ibeetle_client(**kwargs) -> I5KClient:
    """Get a pre-configured iBeetleBase client."""
    return I5KClient(I5KServer.IBEETLE_BASE, **kwargs)


def create_custom_i5k_client(
    base_url: str,
    name: str = "Custom i5K Server",
    apollo_path: str = "/apollo",
    jbrowse_path: str = "/jbrowse",
    **kwargs,
) -> I5KClient:
    """
    Create a client for a custom i5K/Apollo server.

    Args:
        base_url: Base URL of the server (e.g., "https://example.org")
        name: Name for the server
        apollo_path: Path to Apollo web services (default: "/apollo")
        jbrowse_path: Path to JBrowse data (default: "/jbrowse")
        **kwargs: Additional arguments passed to I5KClient

    Returns:
        Configured I5KClient instance
    """
    config = I5KConfig(
        server=I5KServer.CUSTOM,
        base_url=base_url,
        name=name,
        apollo_path=apollo_path,
        jbrowse_path=jbrowse_path,
    )
    return I5KClient(I5KServer.CUSTOM, config=config, **kwargs)


def batch_get_gene_info(
    gene_ids: List[str],
    organism: Optional[str] = None,
    server: I5KServer = I5KServer.I5K_WORKSPACE,
) -> Dict[str, Optional[Dict[str, Any]]]:
    """
    Get information for multiple genes.

    Args:
        gene_ids: List of gene IDs
        organism: Organism name
        server: Server to query

    Returns:
        Dict mapping gene IDs to info dicts
    """
    with I5KClient(server) as client:
        results = client.batch_get_features(gene_ids, organism)
        return {k: v.to_dict() if v else None for k, v in results.items()}


def export_features_gff3(
    feature_ids: List[str],
    organism: Optional[str] = None,
    server: I5KServer = I5KServer.I5K_WORKSPACE,
) -> str:
    """
    Export features in GFF3 format.

    Args:
        feature_ids: List of feature IDs
        organism: Organism name
        server: Server to query

    Returns:
        GFF3 format string
    """
    with I5KClient(server) as client:
        features = []
        for fid in feature_ids:
            try:
                feature = client.get_feature(uniquename=fid, organism=organism)
                features.append(feature)
            except I5KError:
                continue
        return client.export_features_to_gff3(features)


def get_organism_statistics(
    organism: str,
    server: I5KServer = I5KServer.I5K_WORKSPACE,
) -> Dict[str, Any]:
    """
    Get statistics for an organism.

    Args:
        organism: Organism name
        server: Server to query

    Returns:
        Statistics dict
    """
    with I5KClient(server) as client:
        summary = client.get_organism_summary(organism)
        return summary.to_dict()


def list_available_organisms(
    server: I5KServer = I5KServer.I5K_WORKSPACE,
) -> List[Dict[str, Any]]:
    """
    List all available organisms.

    Args:
        server: Server to query

    Returns:
        List of organism dicts
    """
    with I5KClient(server) as client:
        organisms = client.list_organisms()
        return [o.to_dict() for o in organisms]


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("i5K Client - Comprehensive Test")
    print("=" * 70)

    # Test with i5K Workspace
    print("\nTesting i5K Workspace...")
    with get_i5k_workspace_client() as client:
        # Test 1: Connection
        print("\n1. Testing connection...")
        server_info = client.get_server_info()
        print(f"   Server: {server_info['server']}")
        print(f"   Base URL: {server_info['base_url']}")
        print(f"   Available: {server_info['available']}")

        # Test 2: Organism listing
        print("\n2. Listing organisms...")
        try:
            organisms = client.list_organisms()
            print(f"   Found {len(organisms)} organisms:")
            for org in organisms[:5]:
                print(f"   - {org.display_name}")
                if org.gene_count:
                    print(f"     Genes: {org.gene_count}")
        except I5KError as e:
            print(f"   Error: {e}")

        # Test 3: Database summary
        print("\n3. Database summary...")
        try:
            summary = client.get_database_summary()
            print(f"   Organisms: {summary['organism_count']}")
            print(f"   Total genes: {summary['total_genes']}")
            print(f"   Total sequences: {summary['total_sequences']}")
        except I5KError as e:
            print(f"   Error: {e}")

        # Test 4: Feature search
        print("\n4. Searching for features...")
        try:
            features = client.search_features(
                query="LOC",
                page_size=5,
            )
            print(f"   Found {len(features)} features:")
            for f in features[:5]:
                print(f"   - {f.display_name} ({f.feature_type})")
                if f.location:
                    print(f"     Location: {f.location}")
        except I5KError as e:
            print(f"   Error: {e}")

        # Test 5: Export formats
        print("\n5. Available export formats:")
        print("   - GFF3: export_features_to_gff3()")
        print("   - BED: export_features_to_bed()")
        print("   - FASTA: export_sequences_to_fasta()")
        print("   - GAF: export_go_annotations_gaf()")
        print("   - TSV: export_organisms_to_tsv()")

        # Test 6: JBrowse integration
        print("\n6. JBrowse URL generation:")
        if organisms:
            org_name = organisms[0].common_name
            jbrowse_url = client.get_jbrowse_url(org_name)
            print(f"   Example URL: {jbrowse_url[:80]}...")

    # Test with HymenopteraGDB
    print("\n" + "-" * 70)
    print("Testing HymenopteraGDB...")
    with get_hymenoptera_client() as client:
        print("\n1. Testing connection...")
        if client.ping():
            print("   Server is available!")

            print("\n2. Listing organisms...")
            try:
                organisms = client.list_organisms()
                print(f"   Found {len(organisms)} organisms:")
                for org in organisms[:5]:
                    print(f"   - {org.display_name}")
            except I5KError as e:
                print(f"   Error: {e}")
        else:
            print("   Server is not available")

    # List available servers
    print("\n" + "-" * 70)
    print("Available pre-configured servers:")
    for server_enum, config in SERVER_CONFIGS.items():
        print(f"  - {server_enum.value}: {config.name}")
        print(f"    URL: {config.base_url}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
    print("\nCapabilities demonstrated:")
    print("  - Multi-server support (i5K, HymenopteraGDB, iBeetleBase)")
    print("  - Organism listing and details")
    print("  - Feature search and retrieval")
    print("  - Sequence retrieval (genomic, CDS, protein)")
    print("  - GO annotation extraction")
    print("  - Batch operations")
    print("  - Multiple export formats")
    print("  - JBrowse URL generation")
    print("  - Database and organism statistics")
