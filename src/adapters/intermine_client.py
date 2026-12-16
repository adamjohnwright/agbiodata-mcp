"""
Real InterMine Client for MaizeGDB and SoyBase.

This module provides a working InterMine client that queries real data
from agricultural databases using the InterMine REST API.

Supported databases:
- MaizeGDB (MaizeMine): https://maizemine.maizegdb.org/maizemine
- SoyBase (GlycineMine): https://mines.legumeinfo.org/glycinemine

Features:
- Query genes by ID
- Get gene annotations (GO terms, pathways)
- Search genes by name/symbol
- Rate limiting to avoid overwhelming servers
- Response caching to reduce duplicate requests
- Proper error handling with retries
"""

import hashlib
import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from functools import wraps
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


class InterMineDatabase(Enum):
    """Supported InterMine database instances."""

    MAIZEGDB = "maizegdb"
    SOYBASE = "soybase"


@dataclass
class InterMineConfig:
    """Configuration for InterMine client."""

    database: InterMineDatabase
    base_url: str
    rate_limit: float = 2.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


# Pre-configured database instances
DATABASE_CONFIGS = {
    InterMineDatabase.MAIZEGDB: InterMineConfig(
        database=InterMineDatabase.MAIZEGDB,
        base_url="https://maizemine.maizegdb.org/maizemine",
        rate_limit=1.0,  # MaizeMine has Cloudflare protection, be gentle
    ),
    InterMineDatabase.SOYBASE: InterMineConfig(
        database=InterMineDatabase.SOYBASE,
        base_url="https://mines.legumeinfo.org/glycinemine",
        rate_limit=2.0,
    ),
}


# =============================================================================
# Domain-Specific Dictionaries
# =============================================================================

# Maize chromosome information
MAIZE_CHROMOSOMES = {
    "1": {"length_mb": 307.0, "genes": 5000},
    "2": {"length_mb": 244.4, "genes": 4500},
    "3": {"length_mb": 236.8, "genes": 4300},
    "4": {"length_mb": 247.3, "genes": 4200},
    "5": {"length_mb": 226.0, "genes": 4000},
    "6": {"length_mb": 174.4, "genes": 3200},
    "7": {"length_mb": 182.5, "genes": 3100},
    "8": {"length_mb": 181.5, "genes": 3000},
    "9": {"length_mb": 160.5, "genes": 2900},
    "10": {"length_mb": 152.3, "genes": 2800},
}

# Soybean chromosome information
SOYBEAN_CHROMOSOMES = {str(i): {"length_mb": 50 + i * 2} for i in range(1, 21)}

# GO evidence codes
GO_EVIDENCE_CODES = {
    "EXP": {"name": "Experiment", "category": "experimental"},
    "IDA": {"name": "Inferred from Direct Assay", "category": "experimental"},
    "IMP": {"name": "Inferred from Mutant Phenotype", "category": "experimental"},
    "IGI": {"name": "Inferred from Genetic Interaction", "category": "experimental"},
    "IEP": {"name": "Inferred from Expression Pattern", "category": "experimental"},
    "ISS": {"name": "Inferred from Sequence Similarity", "category": "computational"},
    "ISO": {"name": "Inferred from Sequence Orthology", "category": "computational"},
    "IEA": {"name": "Inferred from Electronic Annotation", "category": "automatic"},
    "TAS": {"name": "Traceable Author Statement", "category": "author"},
    "NAS": {"name": "Non-traceable Author Statement", "category": "author"},
}

# Gene biotypes
GENE_BIOTYPES = {
    "protein_coding": {"description": "Protein-coding gene"},
    "pseudogene": {"description": "Pseudogene"},
    "ncRNA": {"description": "Non-coding RNA gene"},
    "miRNA": {"description": "MicroRNA gene"},
    "tRNA": {"description": "Transfer RNA gene"},
    "rRNA": {"description": "Ribosomal RNA gene"},
    "lncRNA": {"description": "Long non-coding RNA"},
    "snoRNA": {"description": "Small nucleolar RNA"},
}

# Query templates for common operations
QUERY_TEMPLATES = {
    "gene_by_id": """
        <query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand">
            <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
        </query>
    """,
    "genes_by_chromosome": """
        <query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end">
            <constraint path="Gene.chromosome.primaryIdentifier" op="=" value="{chromosome}"/>
        </query>
    """,
}


@dataclass
class GOAnnotation:
    """Gene Ontology annotation."""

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
class PathwayAnnotation:
    """Pathway annotation."""

    pathway_id: str
    pathway_name: str
    source: Optional[str] = None  # e.g., "KEGG", "Reactome", "PlantCyc"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "pathway_name": self.pathway_name,
            "source": self.source,
        }


@dataclass
class GeneResult:
    """Gene query result with annotations."""

    primary_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    description: Optional[str] = None
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    go_annotations: List[GOAnnotation] = field(default_factory=list)
    pathways: List[PathwayAnnotation] = field(default_factory=list)
    source_database: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "symbol": self.symbol,
            "name": self.name,
            "description": self.description,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "go_annotations": [go.to_dict() for go in self.go_annotations],
            "pathways": [p.to_dict() for p in self.pathways],
            "source_database": self.source_database,
        }


@dataclass
class SearchResult:
    """Search result item."""

    id: int
    type: str
    primary_id: str
    name: Optional[str] = None
    description: Optional[str] = None
    organism: Optional[str] = None
    relevance: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "type": self.type,
            "primary_id": self.primary_id,
            "name": self.name,
            "description": self.description,
            "organism": self.organism,
            "relevance": self.relevance,
        }


@dataclass
class TranscriptResult:
    """Transcript query result."""

    primary_id: str
    gene_id: Optional[str] = None
    symbol: Optional[str] = None
    length: Optional[int] = None
    biotype: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "length": self.length,
            "biotype": self.biotype,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
        }


@dataclass
class ProteinResult:
    """Protein query result."""

    primary_id: str
    gene_id: Optional[str] = None
    symbol: Optional[str] = None
    length: Optional[int] = None
    sequence: Optional[str] = None
    molecular_weight: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "length": self.length,
            "sequence": self.sequence,
            "molecular_weight": self.molecular_weight,
        }


@dataclass
class SequenceResult:
    """Sequence retrieval result."""

    primary_id: str
    sequence_type: str  # genomic, CDS, protein
    sequence: str
    length: int
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "sequence_type": self.sequence_type,
            "sequence": self.sequence,
            "length": self.length,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
        }


@dataclass
class HomologResult:
    """Homolog query result."""

    source_gene_id: str
    target_gene_id: str
    target_symbol: Optional[str] = None
    target_organism: Optional[str] = None
    homolog_type: Optional[str] = None  # ortholog, paralog
    identity_percent: Optional[float] = None
    similarity_percent: Optional[float] = None
    alignment_length: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_gene_id": self.source_gene_id,
            "target_gene_id": self.target_gene_id,
            "target_symbol": self.target_symbol,
            "target_organism": self.target_organism,
            "homolog_type": self.homolog_type,
            "identity_percent": self.identity_percent,
            "similarity_percent": self.similarity_percent,
            "alignment_length": self.alignment_length,
        }


@dataclass
class DomainAnnotation:
    """Protein domain annotation."""

    domain_id: str
    domain_name: str
    database: Optional[str] = None  # InterPro, Pfam, etc.
    start: Optional[int] = None
    end: Optional[int] = None
    e_value: Optional[float] = None
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "domain_id": self.domain_id,
            "domain_name": self.domain_name,
            "database": self.database,
            "start": self.start,
            "end": self.end,
            "e_value": self.e_value,
            "description": self.description,
        }


@dataclass
class ExpressionResult:
    """Gene expression result."""

    gene_id: str
    experiment_id: Optional[str] = None
    tissue: Optional[str] = None
    condition: Optional[str] = None
    expression_value: Optional[float] = None
    expression_unit: Optional[str] = None
    time_point: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "experiment_id": self.experiment_id,
            "tissue": self.tissue,
            "condition": self.condition,
            "expression_value": self.expression_value,
            "expression_unit": self.expression_unit,
            "time_point": self.time_point,
        }


@dataclass
class PublicationResult:
    """Publication/literature result."""

    pubmed_id: Optional[str] = None
    title: Optional[str] = None
    authors: Optional[str] = None
    journal: Optional[str] = None
    year: Optional[int] = None
    doi: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pubmed_id": self.pubmed_id,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "doi": self.doi,
        }


@dataclass
class ChromosomeInfo:
    """Chromosome information."""

    primary_id: str
    name: Optional[str] = None
    length: Optional[int] = None
    organism: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "name": self.name,
            "length": self.length,
            "organism": self.organism,
        }


@dataclass
class QTLResult:
    """QTL query result."""

    primary_id: str
    name: Optional[str] = None
    trait: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    peak_marker: Optional[str] = None
    lod_score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "name": self.name,
            "trait": self.trait,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "peak_marker": self.peak_marker,
            "lod_score": self.lod_score,
        }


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


class ResponseCache:
    """Simple in-memory cache for API responses."""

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

    def add_warning(self, message: str):
        self.warnings.append(message)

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
class GeneProfile:
    """Comprehensive gene profile with all annotations."""

    gene: GeneResult
    homologs: List[str] = field(default_factory=list)
    expression_data: Dict[str, Any] = field(default_factory=dict)
    protein_info: Dict[str, Any] = field(default_factory=dict)
    publications: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene": self.gene.to_dict(),
            "homologs": self.homologs,
            "expression_data": self.expression_data,
            "protein_info": self.protein_info,
            "publications": self.publications,
        }


@dataclass
class GOEnrichmentResult:
    """GO enrichment analysis result."""

    go_id: str
    term_name: str
    namespace: str
    count: int = 0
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
            "genes": self.genes[:10],
        }


@dataclass
class ChromosomeSummary:
    """Summary statistics for a chromosome."""

    chromosome: str
    gene_count: int = 0
    total_bases: int = 0
    go_term_counts: Dict[str, int] = field(default_factory=dict)
    pathway_counts: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chromosome": self.chromosome,
            "gene_count": self.gene_count,
            "total_bases": self.total_bases,
            "go_term_counts": dict(sorted(self.go_term_counts.items(), key=lambda x: -x[1])[:10]),
            "pathway_counts": dict(sorted(self.pathway_counts.items(), key=lambda x: -x[1])[:10]),
        }


class InterMineError(Exception):
    """Base exception for InterMine client errors."""

    pass


class InterMineConnectionError(InterMineError):
    """Connection error to InterMine server."""

    pass


class InterMineQueryError(InterMineError):
    """Query execution error."""

    pass


class InterMineClient:
    """
    InterMine REST API client for querying biological databases.

    Supports MaizeGDB (MaizeMine) and SoyBase (GlycineMine).

    Features:
    - Query genes by ID
    - Get gene annotations (GO terms, pathways)
    - Search genes by name/symbol/keyword
    - Rate limiting
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Using SoyBase
        client = InterMineClient(InterMineDatabase.SOYBASE)

        # Query a gene by ID
        gene = client.get_gene_by_id("glyma.Wm82.gnm4.ann1.Glyma.01G000100")

        # Get GO annotations
        annotations = client.get_gene_annotations("glyma.Wm82.gnm4.ann1.Glyma.01G000100")

        # Search for genes
        results = client.search_genes("flowering time", limit=10)
    """

    def __init__(
        self,
        database: InterMineDatabase,
        config: Optional[InterMineConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize InterMine client.

        Args:
            database: The InterMine database to connect to
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.database = database
        self.config = config or DATABASE_CONFIGS[database]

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
                "User-Agent": "AgBioData-MCP-InterMineClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        # Model cache (stores database schema)
        self._model_cache: Optional[Dict[str, Any]] = None

        logger.info(f"Initialized InterMine client for {database.value} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
    ) -> Dict[str, Any]:
        """
        Make an HTTP request to the InterMine API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method

        Returns:
            Parsed JSON response

        Raises:
            InterMineConnectionError: On connection failure
            InterMineQueryError: On query error
        """
        url = f"{self.config.base_url}/service/{endpoint}"

        # Check cache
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
                    data=params,
                    timeout=self.config.timeout,
                )

            response.raise_for_status()

            # Parse JSON response
            data = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, data)

            return data

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise InterMineConnectionError(f"Failed to connect to {self.database.value}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise InterMineConnectionError(f"Request timeout for {self.database.value}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            if e.response.status_code == 403:
                raise InterMineConnectionError(
                    f"Access denied to {self.database.value}. "
                    "The server may have Cloudflare protection enabled."
                )
            raise InterMineQueryError(f"HTTP error: {e}")
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise InterMineQueryError(f"Invalid JSON response: {e}")

    def _execute_query(
        self,
        query_xml: str,
        size: Optional[int] = None,
        start: int = 0,
    ) -> Dict[str, Any]:
        """
        Execute an InterMine PathQuery.

        Args:
            query_xml: XML query string
            size: Maximum results to return
            start: Starting offset

        Returns:
            Query results as dict
        """
        params = {
            "query": query_xml,
            "format": "json",
        }
        if size is not None:
            params["size"] = size
        if start > 0:
            params["start"] = start

        result = self._make_request("query/results", params)

        if not result.get("wasSuccessful", True):
            error = result.get("error", "Unknown error")
            raise InterMineQueryError(f"Query failed: {error}")

        return result

    def get_version(self) -> str:
        """
        Get the InterMine version.

        Returns:
            Version string
        """
        response = self._make_request("version")
        # Version endpoint returns just the version number as text
        if isinstance(response, dict):
            return str(response.get("version", "unknown"))
        return str(response)

    def get_model(self) -> Dict[str, Any]:
        """
        Get the data model (schema) for this InterMine instance.

        Returns:
            Model definition including classes and their attributes
        """
        if self._model_cache is None:
            self._model_cache = self._make_request("model")
        return self._model_cache

    def get_gene_by_id(
        self,
        gene_id: str,
        include_annotations: bool = False,
    ) -> Optional[GeneResult]:
        """
        Query a gene by its primary identifier.

        Args:
            gene_id: Primary gene identifier
            include_annotations: Whether to fetch GO and pathway annotations

        Returns:
            GeneResult or None if not found
        """
        logger.debug(f"Querying gene by ID: {gene_id}")

        # Build query for basic gene info
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)

            if not result.get("results"):
                logger.debug(f"Gene not found: {gene_id}")
                return None

            row = result["results"][0]
            gene = GeneResult(
                primary_id=row[0],
                symbol=row[1],
                name=row[2],
                description=row[3],
                organism=row[4],
                chromosome=row[5],
                start=row[6],
                end=row[7],
                strand=row[8],
                source_database=self.database.value,
            )

            # Fetch annotations if requested
            if include_annotations:
                gene.go_annotations = self.get_go_annotations(gene_id)
                gene.pathways = self.get_pathway_annotations(gene_id)

            return gene

        except InterMineQueryError as e:
            logger.error(f"Error querying gene {gene_id}: {e}")
            raise

    def get_genes_by_ids(
        self,
        gene_ids: List[str],
        include_annotations: bool = False,
    ) -> List[GeneResult]:
        """
        Query multiple genes by their identifiers.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Whether to fetch annotations

        Returns:
            List of GeneResult objects
        """
        if not gene_ids:
            return []

        # Build constraint for multiple IDs
        id_constraints = " ".join(
            [
                f'<constraint path="Gene.primaryIdentifier" op="=" value="{gid}" code="{chr(65+i)}"/>'
                for i, gid in enumerate(gene_ids[:26])  # Max 26 constraints (A-Z)
            ]
        )
        logic = " OR ".join([chr(65 + i) for i in range(min(len(gene_ids), 26))])

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {id_constraints}
</query>"""

        result = self._execute_query(query_xml)

        genes = []
        for row in result.get("results", []):
            gene = GeneResult(
                primary_id=row[0],
                symbol=row[1],
                name=row[2],
                description=row[3],
                organism=row[4],
                chromosome=row[5],
                start=row[6],
                end=row[7],
                strand=row[8],
                source_database=self.database.value,
            )

            if include_annotations:
                gene.go_annotations = self.get_go_annotations(gene.primary_id)
                gene.pathways = self.get_pathway_annotations(gene.primary_id)

            genes.append(gene)

        return genes

    def get_go_annotations(
        self,
        gene_id: str,
        include_other_ontologies: bool = False,
    ) -> List[GOAnnotation]:
        """
        Get GO annotations for a gene.

        Args:
            gene_id: Primary gene identifier
            include_other_ontologies: If True, include non-GO ontology terms
                                      (e.g., PANTHER, InterPro)

        Returns:
            List of GOAnnotation objects
        """
        logger.debug(f"Fetching GO annotations for: {gene_id}")

        # Build query - optionally filter to only GO: terms
        if include_other_ontologies:
            query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.ontologyAnnotations.ontologyTerm.identifier Gene.ontologyAnnotations.ontologyTerm.name Gene.ontologyAnnotations.ontologyTerm.namespace">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""
        else:
            query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.ontologyAnnotations.ontologyTerm.identifier Gene.ontologyAnnotations.ontologyTerm.name Gene.ontologyAnnotations.ontologyTerm.namespace">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
  <constraint path="Gene.ontologyAnnotations.ontologyTerm.identifier" op="CONTAINS" value="GO:"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            annotations = []
            for row in result.get("results", []):
                annotations.append(
                    GOAnnotation(
                        go_id=row[1],
                        term_name=row[2],
                        namespace=row[3],
                        evidence_code=None,  # Evidence code query can fail, fetch separately if needed
                    )
                )

            return annotations

        except InterMineQueryError as e:
            logger.warning(f"Error fetching GO annotations for {gene_id}: {e}")
            return []

    def get_pathway_annotations(self, gene_id: str) -> List[PathwayAnnotation]:
        """
        Get pathway annotations for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of PathwayAnnotation objects
        """
        logger.debug(f"Fetching pathway annotations for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.pathways.primaryIdentifier Gene.pathways.name">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
  <constraint path="Gene.pathways" op="IS NOT NULL"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            pathways = []
            for row in result.get("results", []):
                pathways.append(
                    PathwayAnnotation(
                        pathway_id=row[1],
                        pathway_name=row[2],
                    )
                )

            return pathways

        except InterMineQueryError as e:
            logger.warning(f"Error fetching pathway annotations for {gene_id}: {e}")
            return []

    def get_gene_annotations(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get all annotations (GO terms and pathways) for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            Dict with 'go_annotations' and 'pathways' lists
        """
        return {
            "gene_id": gene_id,
            "go_annotations": [go.to_dict() for go in self.get_go_annotations(gene_id)],
            "pathways": [p.to_dict() for p in self.get_pathway_annotations(gene_id)],
        }

    def search_genes(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[SearchResult]:
        """
        Search for genes by keyword.

        Uses the InterMine keyword search endpoint to find genes
        matching the query string in name, symbol, or description.

        Args:
            query: Search query string
            organism: Optional organism filter (e.g., "G. max")
            limit: Maximum results to return

        Returns:
            List of SearchResult objects
        """
        logger.debug(f"Searching genes for: {query}")

        params = {
            "q": query,
            "format": "json",
            "size": limit,
            "facet_Category": "Gene",  # Only search for genes
        }

        if organism:
            params["facet_organism.shortName"] = organism

        result = self._make_request("search", params)

        search_results = []
        for item in result.get("results", []):
            if item.get("type") == "Gene":
                fields = item.get("fields", {})
                search_results.append(
                    SearchResult(
                        id=item.get("id", 0),
                        type=item.get("type", "Gene"),
                        primary_id=fields.get("primaryIdentifier", ""),
                        name=fields.get("name"),
                        description=fields.get("description"),
                        organism=fields.get("organism.name"),
                        relevance=item.get("relevance", 0.0),
                    )
                )

        return search_results

    def search_genes_by_symbol(
        self,
        symbol_pattern: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Search for genes by symbol pattern.

        Args:
            symbol_pattern: Symbol pattern to match (supports wildcards)
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        constraints = [
            f'<constraint path="Gene.symbol" op="CONTAINS" value="{symbol_pattern}" code="A"/>'
        ]
        logic = "A"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        result = self._execute_query(query_xml, size=limit)

        genes = []
        for row in result.get("results", []):
            genes.append(
                GeneResult(
                    primary_id=row[0],
                    symbol=row[1],
                    name=row[2],
                    description=row[3],
                    organism=row[4],
                    chromosome=row[5],
                    start=row[6],
                    end=row[7],
                    strand=row[8],
                    source_database=self.database.value,
                )
            )

        return genes

    def search_genes_by_name(
        self,
        name_pattern: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Search for genes by name pattern.

        Args:
            name_pattern: Name pattern to match
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        constraints = [
            f'<constraint path="Gene.name" op="CONTAINS" value="{name_pattern}" code="A"/>'
        ]
        logic = "A"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        result = self._execute_query(query_xml, size=limit)

        genes = []
        for row in result.get("results", []):
            genes.append(
                GeneResult(
                    primary_id=row[0],
                    symbol=row[1],
                    name=row[2],
                    description=row[3],
                    organism=row[4],
                    chromosome=row[5],
                    start=row[6],
                    end=row[7],
                    strand=row[8],
                    source_database=self.database.value,
                )
            )

        return genes

    def get_genes_by_go_term(
        self,
        go_term: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Find genes annotated with a specific GO term.

        Args:
            go_term: GO term identifier (e.g., "GO:0009911")
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        constraints = [
            f'<constraint path="Gene.ontologyAnnotations.ontologyTerm.identifier" op="=" value="{go_term}" code="A"/>'
        ]
        logic = "A"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        result = self._execute_query(query_xml, size=limit)

        genes = []
        for row in result.get("results", []):
            genes.append(
                GeneResult(
                    primary_id=row[0],
                    symbol=row[1],
                    name=row[2],
                    description=row[3],
                    organism=row[4],
                    chromosome=row[5],
                    start=row[6],
                    end=row[7],
                    strand=row[8],
                    source_database=self.database.value,
                )
            )

        return genes

    def get_genes_by_pathway(
        self,
        pathway_id: str,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Find genes in a specific pathway.

        Args:
            pathway_id: Pathway identifier
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        constraints = [
            f'<constraint path="Gene.pathways.primaryIdentifier" op="=" value="{pathway_id}" code="A"/>'
        ]
        logic = "A"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        result = self._execute_query(query_xml, size=limit)

        genes = []
        for row in result.get("results", []):
            genes.append(
                GeneResult(
                    primary_id=row[0],
                    symbol=row[1],
                    name=row[2],
                    description=row[3],
                    organism=row[4],
                    chromosome=row[5],
                    start=row[6],
                    end=row[7],
                    strand=row[8],
                    source_database=self.database.value,
                )
            )

        return genes

    def list_organisms(self) -> List[Dict[str, Any]]:
        """
        List all organisms in the database.

        Returns:
            List of organism dicts with name and shortName
        """
        query_xml = """<query model="genomic" view="Organism.name Organism.shortName Organism.taxonId" sortOrder="Organism.name ASC">
</query>"""

        result = self._execute_query(query_xml)

        organisms = []
        for row in result.get("results", []):
            organisms.append(
                {
                    "name": row[0],
                    "short_name": row[1],
                    "taxon_id": row[2],
                }
            )

        return organisms

    # ==================== Sequence Retrieval Methods ====================

    def get_gene_sequence(
        self,
        gene_id: str,
        sequence_type: str = "genomic",
    ) -> Optional[SequenceResult]:
        """
        Get the sequence for a gene.

        Args:
            gene_id: Primary gene identifier
            sequence_type: Type of sequence ('genomic', 'CDS', 'protein')

        Returns:
            SequenceResult or None if not found
        """
        logger.debug(f"Fetching {sequence_type} sequence for: {gene_id}")

        # Different queries for different sequence types
        if sequence_type == "protein":
            return self._get_protein_sequence(gene_id)
        elif sequence_type == "CDS":
            return self._get_cds_sequence(gene_id)
        else:
            return self._get_genomic_sequence(gene_id)

    def _get_genomic_sequence(self, gene_id: str) -> Optional[SequenceResult]:
        """Get genomic sequence for a gene."""
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.sequence.residues Gene.sequence.length Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)
            if not result.get("results"):
                return None

            row = result["results"][0]
            return SequenceResult(
                primary_id=row[0],
                sequence_type="genomic",
                sequence=row[1] or "",
                length=row[2] or 0,
                organism=row[3],
                chromosome=row[4],
                start=row[5],
                end=row[6],
            )
        except InterMineQueryError as e:
            logger.warning(f"Error fetching genomic sequence for {gene_id}: {e}")
            return None

    def _get_cds_sequence(self, gene_id: str) -> Optional[SequenceResult]:
        """Get CDS sequence for a gene via its transcripts."""
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.transcripts.primaryIdentifier Gene.transcripts.CDSs.sequence.residues Gene.transcripts.CDSs.sequence.length Gene.organism.shortName">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)
            if not result.get("results"):
                return None

            row = result["results"][0]
            return SequenceResult(
                primary_id=row[0],
                sequence_type="CDS",
                sequence=row[2] or "",
                length=row[3] or 0,
                organism=row[4],
            )
        except InterMineQueryError as e:
            logger.warning(f"Error fetching CDS sequence for {gene_id}: {e}")
            return None

    def _get_protein_sequence(self, gene_id: str) -> Optional[SequenceResult]:
        """Get protein sequence for a gene."""
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.proteins.primaryIdentifier Gene.proteins.sequence.residues Gene.proteins.sequence.length Gene.organism.shortName">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)
            if not result.get("results"):
                return None

            row = result["results"][0]
            return SequenceResult(
                primary_id=row[0],
                sequence_type="protein",
                sequence=row[2] or "",
                length=row[3] or 0,
                organism=row[4],
            )
        except InterMineQueryError as e:
            logger.warning(f"Error fetching protein sequence for {gene_id}: {e}")
            return None

    def get_sequences_by_ids(
        self,
        gene_ids: List[str],
        sequence_type: str = "genomic",
    ) -> List[SequenceResult]:
        """
        Get sequences for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            sequence_type: Type of sequence

        Returns:
            List of SequenceResult objects
        """
        results = []
        for gene_id in gene_ids:
            seq = self.get_gene_sequence(gene_id, sequence_type)
            if seq:
                results.append(seq)
        return results

    # ==================== Region Query Methods ====================

    def get_genes_by_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        organism: Optional[str] = None,
        limit: int = 500,
    ) -> List[GeneResult]:
        """
        Get genes within a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of GeneResult objects in the region
        """
        logger.debug(f"Querying genes in region {chromosome}:{start}-{end}")

        constraints = [
            f'<constraint path="Gene.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="A"/>',
            f'<constraint path="Gene.chromosomeLocation.start" op="&gt;=" value="{start}" code="B"/>',
            f'<constraint path="Gene.chromosomeLocation.end" op="&lt;=" value="{end}" code="C"/>',
        ]
        logic = "A AND B AND C"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="D"/>'
            )
            logic = "A AND B AND C AND D"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        result = self._execute_query(query_xml, size=limit)

        genes = []
        for row in result.get("results", []):
            genes.append(
                GeneResult(
                    primary_id=row[0],
                    symbol=row[1],
                    name=row[2],
                    description=row[3],
                    organism=row[4],
                    chromosome=row[5],
                    start=row[6],
                    end=row[7],
                    strand=row[8],
                    source_database=self.database.value,
                )
            )

        return genes

    def get_features_by_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        feature_type: str = "SequenceFeature",
        organism: Optional[str] = None,
        limit: int = 500,
    ) -> List[Dict[str, Any]]:
        """
        Get any type of sequence features within a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            feature_type: Type of feature (Gene, MRNA, Exon, etc.)
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of feature dictionaries
        """
        constraints = [
            f'<constraint path="{feature_type}.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="A"/>',
            f'<constraint path="{feature_type}.chromosomeLocation.start" op="&gt;=" value="{start}" code="B"/>',
            f'<constraint path="{feature_type}.chromosomeLocation.end" op="&lt;=" value="{end}" code="C"/>',
        ]
        logic = "A AND B AND C"

        if organism:
            constraints.append(
                f'<constraint path="{feature_type}.organism.shortName" op="=" value="{organism}" code="D"/>'
            )
            logic = "A AND B AND C AND D"

        query_xml = f"""<query model="genomic" view="{feature_type}.primaryIdentifier {feature_type}.symbol {feature_type}.chromosomeLocation.start {feature_type}.chromosomeLocation.end {feature_type}.chromosomeLocation.strand" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            features = []
            for row in result.get("results", []):
                features.append(
                    {
                        "primary_id": row[0],
                        "symbol": row[1],
                        "start": row[2],
                        "end": row[3],
                        "strand": row[4],
                        "feature_type": feature_type,
                    }
                )

            return features
        except InterMineQueryError as e:
            logger.warning(f"Error fetching features in region: {e}")
            return []

    def get_overlapping_genes(
        self,
        gene_id: str,
        flank_size: int = 0,
    ) -> List[GeneResult]:
        """
        Get genes that overlap with a given gene.

        Args:
            gene_id: Gene identifier to find overlapping genes
            flank_size: Additional flanking region in bp

        Returns:
            List of overlapping GeneResult objects
        """
        # First get the gene's location
        gene = self.get_gene_by_id(gene_id)
        if not gene or not gene.chromosome or gene.start is None or gene.end is None:
            return []

        start = max(1, gene.start - flank_size)
        end = gene.end + flank_size

        # Get all genes in that region
        all_genes = self.get_genes_by_region(
            gene.chromosome,
            start,
            end,
            organism=gene.organism,
        )

        # Filter out the query gene itself
        return [g for g in all_genes if g.primary_id != gene_id]

    # ==================== Chromosome Methods ====================

    def list_chromosomes(
        self,
        organism: Optional[str] = None,
    ) -> List[ChromosomeInfo]:
        """
        List all chromosomes in the database.

        Args:
            organism: Optional organism filter

        Returns:
            List of ChromosomeInfo objects
        """
        constraints = []
        logic = ""

        if organism:
            constraints.append(
                f'<constraint path="Chromosome.organism.shortName" op="=" value="{organism}" code="A"/>'
            )
            logic = ' constraintLogic="A"'

        query_xml = f"""<query model="genomic" view="Chromosome.primaryIdentifier Chromosome.name Chromosome.length Chromosome.organism.shortName" sortOrder="Chromosome.primaryIdentifier ASC"{logic}>
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml)

            chromosomes = []
            for row in result.get("results", []):
                chromosomes.append(
                    ChromosomeInfo(
                        primary_id=row[0],
                        name=row[1],
                        length=row[2],
                        organism=row[3],
                    )
                )

            return chromosomes
        except InterMineQueryError as e:
            logger.warning(f"Error listing chromosomes: {e}")
            return []

    def get_chromosome_info(
        self,
        chromosome_id: str,
    ) -> Optional[ChromosomeInfo]:
        """
        Get information about a specific chromosome.

        Args:
            chromosome_id: Chromosome identifier

        Returns:
            ChromosomeInfo or None if not found
        """
        query_xml = f"""<query model="genomic" view="Chromosome.primaryIdentifier Chromosome.name Chromosome.length Chromosome.organism.shortName">
  <constraint path="Chromosome.primaryIdentifier" op="=" value="{chromosome_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)
            if not result.get("results"):
                return None

            row = result["results"][0]
            return ChromosomeInfo(
                primary_id=row[0],
                name=row[1],
                length=row[2],
                organism=row[3],
            )
        except InterMineQueryError as e:
            logger.warning(f"Error getting chromosome info for {chromosome_id}: {e}")
            return None

    # ==================== Transcript and Protein Methods ====================

    def get_gene_transcripts(
        self,
        gene_id: str,
    ) -> List[TranscriptResult]:
        """
        Get all transcripts for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of TranscriptResult objects
        """
        logger.debug(f"Fetching transcripts for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.transcripts.primaryIdentifier Gene.transcripts.symbol Gene.transcripts.length Gene.transcripts.chromosome.primaryIdentifier Gene.transcripts.chromosomeLocation.start Gene.transcripts.chromosomeLocation.end Gene.transcripts.chromosomeLocation.strand">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            transcripts = []
            for row in result.get("results", []):
                transcripts.append(
                    TranscriptResult(
                        primary_id=row[1],
                        gene_id=row[0],
                        symbol=row[2],
                        length=row[3],
                        chromosome=row[4],
                        start=row[5],
                        end=row[6],
                        strand=row[7],
                    )
                )

            return transcripts
        except InterMineQueryError as e:
            logger.warning(f"Error fetching transcripts for {gene_id}: {e}")
            return []

    def get_gene_proteins(
        self,
        gene_id: str,
    ) -> List[ProteinResult]:
        """
        Get all proteins for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of ProteinResult objects
        """
        logger.debug(f"Fetching proteins for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.proteins.primaryIdentifier Gene.proteins.symbol Gene.proteins.length Gene.proteins.molecularWeight">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            proteins = []
            for row in result.get("results", []):
                proteins.append(
                    ProteinResult(
                        primary_id=row[1],
                        gene_id=row[0],
                        symbol=row[2],
                        length=row[3],
                        molecular_weight=row[4],
                    )
                )

            return proteins
        except InterMineQueryError as e:
            logger.warning(f"Error fetching proteins for {gene_id}: {e}")
            return []

    def get_protein_domains(
        self,
        gene_id: str,
    ) -> List[DomainAnnotation]:
        """
        Get protein domain annotations for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of DomainAnnotation objects
        """
        logger.debug(f"Fetching protein domains for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.proteins.proteinDomainRegions.proteinDomain.primaryIdentifier Gene.proteins.proteinDomainRegions.proteinDomain.name Gene.proteins.proteinDomainRegions.proteinDomain.description Gene.proteins.proteinDomainRegions.start Gene.proteins.proteinDomainRegions.end">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            domains = []
            seen = set()  # Avoid duplicates
            for row in result.get("results", []):
                domain_key = (row[1], row[4], row[5])
                if domain_key not in seen:
                    seen.add(domain_key)
                    domains.append(
                        DomainAnnotation(
                            domain_id=row[1],
                            domain_name=row[2],
                            description=row[3],
                            start=row[4],
                            end=row[5],
                        )
                    )

            return domains
        except InterMineQueryError as e:
            logger.warning(f"Error fetching protein domains for {gene_id}: {e}")
            return []

    # ==================== Homolog Methods ====================

    def get_homologs(
        self,
        gene_id: str,
        target_organism: Optional[str] = None,
        homolog_type: Optional[str] = None,
        limit: int = 100,
    ) -> List[HomologResult]:
        """
        Get homologs for a gene.

        Args:
            gene_id: Primary gene identifier
            target_organism: Optional target organism filter
            homolog_type: Optional type filter ('ortholog', 'paralog')
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        logger.debug(f"Fetching homologs for: {gene_id}")

        constraints = [
            f'<constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}" code="A"/>',
        ]
        logic = "A"

        if target_organism:
            constraints.append(
                f'<constraint path="Gene.homologues.homologue.organism.shortName" op="=" value="{target_organism}" code="B"/>'
            )
            logic = "A AND B"

        if homolog_type:
            constraints.append(
                f'<constraint path="Gene.homologues.type" op="=" value="{homolog_type}" code="C"/>'
            )
            if "B" in logic:
                logic = "A AND B AND C"
            else:
                logic = "A AND C"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.homologues.homologue.primaryIdentifier Gene.homologues.homologue.symbol Gene.homologues.homologue.organism.shortName Gene.homologues.type" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            homologs = []
            for row in result.get("results", []):
                homologs.append(
                    HomologResult(
                        source_gene_id=row[0],
                        target_gene_id=row[1],
                        target_symbol=row[2],
                        target_organism=row[3],
                        homolog_type=row[4],
                    )
                )

            return homologs
        except InterMineQueryError as e:
            logger.warning(f"Error fetching homologs for {gene_id}: {e}")
            return []

    def get_orthologs(
        self,
        gene_id: str,
        target_organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[HomologResult]:
        """
        Get orthologs for a gene (homologs in different species).

        Args:
            gene_id: Primary gene identifier
            target_organism: Optional target organism filter
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        return self.get_homologs(gene_id, target_organism, "ortholog", limit)

    def get_paralogs(
        self,
        gene_id: str,
        limit: int = 100,
    ) -> List[HomologResult]:
        """
        Get paralogs for a gene (homologs in same species).

        Args:
            gene_id: Primary gene identifier
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        return self.get_homologs(gene_id, homolog_type="paralog", limit=limit)

    def get_syntenic_genes(
        self,
        gene_id: str,
        target_organism: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Get genes in syntenic regions for a given gene.

        Args:
            gene_id: Primary gene identifier
            target_organism: Target organism for synteny comparison
            limit: Maximum results

        Returns:
            List of syntenic region dictionaries
        """
        logger.debug(f"Fetching syntenic genes for: {gene_id}")

        constraints = [
            f'<constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}" code="A"/>',
        ]
        logic = "A"

        if target_organism:
            constraints.append(
                f'<constraint path="Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.organism.shortName" op="=" value="{target_organism}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.syntenicRegions.syntenyBlock.primaryIdentifier Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.primaryIdentifier Gene.syntenicRegions.syntenyBlock.syntenicRegions.start Gene.syntenicRegions.syntenyBlock.syntenicRegions.end Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.organism.shortName" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            syntenic_regions = []
            for row in result.get("results", []):
                syntenic_regions.append(
                    {
                        "source_gene_id": row[0],
                        "synteny_block_id": row[1],
                        "target_chromosome": row[2],
                        "target_start": row[3],
                        "target_end": row[4],
                        "target_organism": row[5],
                    }
                )

            return syntenic_regions
        except InterMineQueryError as e:
            logger.warning(f"Error fetching syntenic genes for {gene_id}: {e}")
            return []

    # ==================== Expression Methods ====================

    def get_gene_expression(
        self,
        gene_id: str,
        limit: int = 100,
    ) -> List[ExpressionResult]:
        """
        Get expression data for a gene.

        Args:
            gene_id: Primary gene identifier
            limit: Maximum results

        Returns:
            List of ExpressionResult objects
        """
        logger.debug(f"Fetching expression data for: {gene_id}")

        # Try different expression data structures that may exist
        # Different InterMine instances may have different schemas
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.expressionResults.experiment.primaryIdentifier Gene.expressionResults.tissue Gene.expressionResults.condition Gene.expressionResults.value Gene.expressionResults.units">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            expression_data = []
            for row in result.get("results", []):
                expression_data.append(
                    ExpressionResult(
                        gene_id=row[0],
                        experiment_id=row[1],
                        tissue=row[2],
                        condition=row[3],
                        expression_value=row[4],
                        expression_unit=row[5],
                    )
                )

            return expression_data
        except InterMineQueryError as e:
            logger.debug(f"No expression data found for {gene_id}: {e}")
            return []

    def get_expressed_genes_by_tissue(
        self,
        tissue: str,
        organism: Optional[str] = None,
        min_expression: Optional[float] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Get genes expressed in a specific tissue.

        Args:
            tissue: Tissue name or identifier
            organism: Optional organism filter
            min_expression: Minimum expression level
            limit: Maximum results

        Returns:
            List of gene expression dictionaries
        """
        constraints = [
            f'<constraint path="Gene.expressionResults.tissue" op="CONTAINS" value="{tissue}" code="A"/>',
        ]
        logic = "A"

        if organism:
            constraints.append(
                f'<constraint path="Gene.organism.shortName" op="=" value="{organism}" code="B"/>'
            )
            logic = "A AND B"

        if min_expression is not None:
            constraints.append(
                f'<constraint path="Gene.expressionResults.value" op="&gt;=" value="{min_expression}" code="C"/>'
            )
            if "B" in logic:
                logic = "A AND B AND C"
            else:
                logic = "A AND C"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.expressionResults.tissue Gene.expressionResults.value Gene.expressionResults.units" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            genes = []
            for row in result.get("results", []):
                genes.append(
                    {
                        "gene_id": row[0],
                        "symbol": row[1],
                        "tissue": row[2],
                        "expression_value": row[3],
                        "expression_unit": row[4],
                    }
                )

            return genes
        except InterMineQueryError as e:
            logger.debug(f"Error fetching expressed genes for tissue {tissue}: {e}")
            return []

    # ==================== Publication Methods ====================

    def get_gene_publications(
        self,
        gene_id: str,
        limit: int = 50,
    ) -> List[PublicationResult]:
        """
        Get publications associated with a gene.

        Args:
            gene_id: Primary gene identifier
            limit: Maximum results

        Returns:
            List of PublicationResult objects
        """
        logger.debug(f"Fetching publications for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.publications.pubMedId Gene.publications.title Gene.publications.firstAuthor Gene.publications.journal Gene.publications.year Gene.publications.doi">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            publications = []
            seen = set()
            for row in result.get("results", []):
                pubmed_id = row[1]
                if pubmed_id and pubmed_id not in seen:
                    seen.add(pubmed_id)
                    publications.append(
                        PublicationResult(
                            pubmed_id=pubmed_id,
                            title=row[2],
                            authors=row[3],
                            journal=row[4],
                            year=row[5],
                            doi=row[6],
                        )
                    )

            return publications
        except InterMineQueryError as e:
            logger.warning(f"Error fetching publications for {gene_id}: {e}")
            return []

    def search_publications(
        self,
        query: str,
        limit: int = 50,
    ) -> List[PublicationResult]:
        """
        Search publications by keyword.

        Args:
            query: Search query (title, author, etc.)
            limit: Maximum results

        Returns:
            List of PublicationResult objects
        """
        query_xml = f"""<query model="genomic" view="Publication.pubMedId Publication.title Publication.firstAuthor Publication.journal Publication.year Publication.doi">
  <constraint path="Publication.title" op="CONTAINS" value="{query}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            publications = []
            for row in result.get("results", []):
                publications.append(
                    PublicationResult(
                        pubmed_id=row[0],
                        title=row[1],
                        authors=row[2],
                        journal=row[3],
                        year=row[4],
                        doi=row[5],
                    )
                )

            return publications
        except InterMineQueryError as e:
            logger.warning(f"Error searching publications for '{query}': {e}")
            return []

    # ==================== QTL Methods ====================

    def search_qtls(
        self,
        trait: Optional[str] = None,
        chromosome: Optional[str] = None,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[QTLResult]:
        """
        Search for QTLs by trait or chromosome.

        Args:
            trait: Optional trait name to search
            chromosome: Optional chromosome filter
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of QTLResult objects
        """
        constraints = []
        codes = []

        if trait:
            constraints.append(
                f'<constraint path="QTL.trait.primaryIdentifier" op="CONTAINS" value="{trait}" code="A"/>'
            )
            codes.append("A")

        if chromosome:
            constraints.append(
                f'<constraint path="QTL.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="B"/>'
            )
            codes.append("B")

        if organism:
            constraints.append(
                f'<constraint path="QTL.organism.shortName" op="=" value="{organism}" code="C"/>'
            )
            codes.append("C")

        logic = " AND ".join(codes) if codes else ""
        logic_attr = f' constraintLogic="{logic}"' if logic else ""

        query_xml = f"""<query model="genomic" view="QTL.primaryIdentifier QTL.name QTL.trait.primaryIdentifier QTL.chromosome.primaryIdentifier QTL.chromosomeLocation.start QTL.chromosomeLocation.end QTL.lodScore"{logic_attr}>
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            qtls = []
            for row in result.get("results", []):
                qtls.append(
                    QTLResult(
                        primary_id=row[0],
                        name=row[1],
                        trait=row[2],
                        chromosome=row[3],
                        start=row[4],
                        end=row[5],
                        lod_score=row[6],
                    )
                )

            return qtls
        except InterMineQueryError as e:
            logger.debug(f"Error searching QTLs: {e}")
            return []

    def get_qtls_by_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[QTLResult]:
        """
        Get QTLs within a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of QTLResult objects
        """
        constraints = [
            f'<constraint path="QTL.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="A"/>',
            f'<constraint path="QTL.chromosomeLocation.start" op="&gt;=" value="{start}" code="B"/>',
            f'<constraint path="QTL.chromosomeLocation.end" op="&lt;=" value="{end}" code="C"/>',
        ]
        logic = "A AND B AND C"

        if organism:
            constraints.append(
                f'<constraint path="QTL.organism.shortName" op="=" value="{organism}" code="D"/>'
            )
            logic = "A AND B AND C AND D"

        query_xml = f"""<query model="genomic" view="QTL.primaryIdentifier QTL.name QTL.trait.primaryIdentifier QTL.chromosome.primaryIdentifier QTL.chromosomeLocation.start QTL.chromosomeLocation.end QTL.lodScore" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            qtls = []
            for row in result.get("results", []):
                qtls.append(
                    QTLResult(
                        primary_id=row[0],
                        name=row[1],
                        trait=row[2],
                        chromosome=row[3],
                        start=row[4],
                        end=row[5],
                        lod_score=row[6],
                    )
                )

            return qtls
        except InterMineQueryError as e:
            logger.debug(f"Error fetching QTLs in region: {e}")
            return []

    # ==================== Template Query Methods ====================

    def list_templates(self) -> List[Dict[str, Any]]:
        """
        List all available query templates.

        Returns:
            List of template definitions
        """
        try:
            result = self._make_request("templates")
            templates = []

            for name, template in result.get("templates", {}).items():
                templates.append(
                    {
                        "name": name,
                        "title": template.get("title", ""),
                        "description": template.get("description", ""),
                        "comment": template.get("comment", ""),
                    }
                )

            return templates
        except InterMineQueryError as e:
            logger.warning(f"Error listing templates: {e}")
            return []

    def get_template(self, template_name: str) -> Optional[Dict[str, Any]]:
        """
        Get a specific template definition.

        Args:
            template_name: Name of the template

        Returns:
            Template definition dict or None
        """
        try:
            result = self._make_request(f"templates/{template_name}")
            return result.get("template")
        except InterMineQueryError as e:
            logger.warning(f"Error getting template {template_name}: {e}")
            return None

    def run_template(
        self,
        template_name: str,
        constraint_values: Dict[str, str],
        size: Optional[int] = None,
    ) -> List[List[Any]]:
        """
        Execute a template query with provided values.

        Args:
            template_name: Name of the template
            constraint_values: Dict mapping constraint codes to values
            size: Maximum results

        Returns:
            List of result rows
        """
        params = {
            "name": template_name,
            "format": "json",
        }

        # Add constraint values
        for code, value in constraint_values.items():
            params[f"constraint{code}"] = value

        if size is not None:
            params["size"] = size

        try:
            result = self._make_request("template/results", params)
            return result.get("results", [])
        except InterMineQueryError as e:
            logger.warning(f"Error running template {template_name}: {e}")
            return []

    # ==================== List Methods ====================

    def list_classes(self) -> List[Dict[str, Any]]:
        """
        List all data classes in the model.

        Returns:
            List of class definitions
        """
        model = self.get_model()
        classes = []

        for class_name, class_def in model.get("model", {}).get("classes", {}).items():
            classes.append(
                {
                    "name": class_name,
                    "extends": class_def.get("extends", []),
                    "attributes": list(class_def.get("attributes", {}).keys()),
                    "references": list(class_def.get("references", {}).keys()),
                    "collections": list(class_def.get("collections", {}).keys()),
                }
            )

        return classes

    def get_class_info(self, class_name: str) -> Optional[Dict[str, Any]]:
        """
        Get detailed information about a data class.

        Args:
            class_name: Name of the class (e.g., "Gene", "Protein")

        Returns:
            Class definition dict or None
        """
        model = self.get_model()
        classes = model.get("model", {}).get("classes", {})
        return classes.get(class_name)

    def list_pathways(
        self,
        organism: Optional[str] = None,
        limit: int = 500,
    ) -> List[PathwayAnnotation]:
        """
        List all pathways in the database.

        Args:
            organism: Optional organism filter
            limit: Maximum results

        Returns:
            List of PathwayAnnotation objects
        """
        constraints = []
        logic = ""

        if organism:
            constraints.append(
                f'<constraint path="Pathway.genes.organism.shortName" op="=" value="{organism}" code="A"/>'
            )
            logic = ' constraintLogic="A"'

        query_xml = f"""<query model="genomic" view="Pathway.primaryIdentifier Pathway.name" sortOrder="Pathway.name ASC"{logic}>
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            pathways = []
            seen = set()
            for row in result.get("results", []):
                if row[0] not in seen:
                    seen.add(row[0])
                    pathways.append(
                        PathwayAnnotation(
                            pathway_id=row[0],
                            pathway_name=row[1],
                        )
                    )

            return pathways
        except InterMineQueryError as e:
            logger.warning(f"Error listing pathways: {e}")
            return []

    def list_go_terms(
        self,
        namespace: Optional[str] = None,
        limit: int = 500,
    ) -> List[GOAnnotation]:
        """
        List GO terms in the database.

        Args:
            namespace: Optional namespace filter (biological_process, molecular_function, cellular_component)
            limit: Maximum results

        Returns:
            List of GOAnnotation objects
        """
        constraints = [
            '<constraint path="OntologyTerm.identifier" op="CONTAINS" value="GO:" code="A"/>',
        ]
        logic = "A"

        if namespace:
            constraints.append(
                f'<constraint path="OntologyTerm.namespace" op="=" value="{namespace}" code="B"/>'
            )
            logic = "A AND B"

        query_xml = f"""<query model="genomic" view="OntologyTerm.identifier OntologyTerm.name OntologyTerm.namespace" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            terms = []
            for row in result.get("results", []):
                terms.append(
                    GOAnnotation(
                        go_id=row[0],
                        term_name=row[1],
                        namespace=row[2],
                    )
                )

            return terms
        except InterMineQueryError as e:
            logger.warning(f"Error listing GO terms: {e}")
            return []

    # ==================== Summary and Statistics Methods ====================

    def get_gene_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a comprehensive summary of a gene.

        Aggregates basic info, annotations, transcripts, proteins,
        domains, homologs, and publications.

        Args:
            gene_id: Primary gene identifier

        Returns:
            Comprehensive gene summary dictionary
        """
        logger.debug(f"Getting comprehensive summary for: {gene_id}")

        # Get basic gene info
        gene = self.get_gene_by_id(gene_id, include_annotations=True)
        if not gene:
            return {"error": f"Gene not found: {gene_id}"}

        summary = {
            "gene_id": gene_id,
            "basic_info": gene.to_dict(),
            "source_database": self.database.value,
        }

        # Get transcripts
        transcripts = self.get_gene_transcripts(gene_id)
        summary["transcripts"] = [t.to_dict() for t in transcripts]
        summary["transcript_count"] = len(transcripts)

        # Get proteins
        proteins = self.get_gene_proteins(gene_id)
        summary["proteins"] = [p.to_dict() for p in proteins]
        summary["protein_count"] = len(proteins)

        # Get protein domains
        domains = self.get_protein_domains(gene_id)
        summary["protein_domains"] = [d.to_dict() for d in domains]
        summary["domain_count"] = len(domains)

        # Get homologs
        homologs = self.get_homologs(gene_id, limit=20)
        summary["homologs"] = [h.to_dict() for h in homologs]
        summary["homolog_count"] = len(homologs)

        # Separate orthologs and paralogs
        summary["ortholog_count"] = len([h for h in homologs if h.homolog_type == "ortholog"])
        summary["paralog_count"] = len([h for h in homologs if h.homolog_type == "paralog"])

        # Get publications
        publications = self.get_gene_publications(gene_id, limit=10)
        summary["publications"] = [p.to_dict() for p in publications]
        summary["publication_count"] = len(publications)

        # Get sequence info (without full sequence for summary)
        seq = self.get_gene_sequence(gene_id, "genomic")
        if seq:
            summary["sequence_length"] = seq.length

        return summary

    def get_region_summary(
        self,
        chromosome: str,
        start: int,
        end: int,
        organism: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get summary statistics for a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            organism: Optional organism filter

        Returns:
            Region summary with counts and gene list
        """
        # Get genes in region
        genes = self.get_genes_by_region(chromosome, start, end, organism)

        # Get QTLs in region
        qtls = self.get_qtls_by_region(chromosome, start, end, organism)

        summary = {
            "chromosome": chromosome,
            "start": start,
            "end": end,
            "length": end - start + 1,
            "organism": organism,
            "gene_count": len(genes),
            "qtl_count": len(qtls),
            "genes": [g.to_dict() for g in genes[:50]],  # Limit to 50 for summary
            "qtls": [q.to_dict() for q in qtls[:20]],
        }

        # Calculate gene density (genes per Mb)
        region_mb = (end - start + 1) / 1_000_000
        summary["gene_density"] = round(len(genes) / region_mb, 2) if region_mb > 0 else 0

        return summary

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary statistics for the database.

        Returns:
            Database summary with counts
        """
        summary = {
            "database": self.database.value,
            "base_url": self.config.base_url,
        }

        # Get organism count
        organisms = self.list_organisms()
        summary["organism_count"] = len(organisms)
        summary["organisms"] = organisms

        # Try to get gene count
        query_xml = """<query model="genomic" view="Gene.primaryIdentifier">
</query>"""
        try:
            result = self._execute_query(query_xml, size=0)
            # The total count might be in the response
            summary["gene_count"] = result.get("totalSize", "Unknown")
        except InterMineQueryError:
            summary["gene_count"] = "Unknown"

        # Get available templates
        templates = self.list_templates()
        summary["template_count"] = len(templates)

        # Get data classes
        classes = self.list_classes()
        summary["class_count"] = len(classes)
        summary["classes"] = [c["name"] for c in classes[:30]]

        return summary

    def count_genes_by_go_term(
        self,
        go_term: str,
        organism: Optional[str] = None,
    ) -> int:
        """
        Count genes annotated with a specific GO term.

        Args:
            go_term: GO term identifier
            organism: Optional organism filter

        Returns:
            Count of genes
        """
        genes = self.get_genes_by_go_term(go_term, organism, limit=10000)
        return len(genes)

    def count_genes_by_pathway(
        self,
        pathway_id: str,
        organism: Optional[str] = None,
    ) -> int:
        """
        Count genes in a specific pathway.

        Args:
            pathway_id: Pathway identifier
            organism: Optional organism filter

        Returns:
            Count of genes
        """
        genes = self.get_genes_by_pathway(pathway_id, organism, limit=10000)
        return len(genes)

    # ==================== Batch Query Methods ====================

    def batch_get_annotations(
        self,
        gene_ids: List[str],
    ) -> Dict[str, Dict[str, Any]]:
        """
        Get annotations for multiple genes in batch.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            Dict mapping gene_id to annotations
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_gene_annotations(gene_id)
        return results

    def batch_get_homologs(
        self,
        gene_ids: List[str],
        target_organism: Optional[str] = None,
    ) -> Dict[str, List[HomologResult]]:
        """
        Get homologs for multiple genes in batch.

        Args:
            gene_ids: List of gene identifiers
            target_organism: Optional target organism filter

        Returns:
            Dict mapping gene_id to list of homologs
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_homologs(gene_id, target_organism)
        return results

    def batch_get_summaries(
        self,
        gene_ids: List[str],
    ) -> Dict[str, Dict[str, Any]]:
        """
        Get comprehensive summaries for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            Dict mapping gene_id to summary
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_gene_summary(gene_id)
        return results

    # =========================================================================
    # Enhanced Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_genes_with_tracking(
        self,
        gene_ids: List[str],
        include_annotations: bool = True,
    ) -> BatchResult:
        """
        Get multiple genes with detailed error tracking.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Include GO and pathway annotations

        Returns:
            BatchResult with GeneResult objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, include_annotations=include_annotations)
                if gene:
                    result.add_success(gene)
                else:
                    result.add_failure(gene_id, "Gene not found")
            except InterMineError as e:
                result.add_failure(gene_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_build_gene_profiles(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            BatchResult with GeneProfile objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_ids))

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, include_annotations=True)
                if not gene:
                    result.add_failure(gene_id, "Gene not found")
                    continue

                profile = GeneProfile(gene=gene)

                # Get homologs
                try:
                    homologs = self.get_homologs(gene_id)
                    profile.homologs = [h.get("primary_id", "") for h in homologs]
                except InterMineError:
                    pass

                result.add_success(profile)

            except InterMineError as e:
                result.add_failure(gene_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_go_enrichment(
        self,
        gene_list: List[str],
    ) -> List[GOEnrichmentResult]:
        """
        Analyze GO term enrichment in a gene list.

        Args:
            gene_list: List of gene IDs

        Returns:
            List of GOEnrichmentResult objects
        """
        go_counts: Dict[str, Dict[str, Any]] = defaultdict(
            lambda: {"count": 0, "genes": [], "term_name": "", "namespace": ""}
        )

        for gene_id in gene_list:
            try:
                gene = self.get_gene(gene_id, include_annotations=True)
                if gene:
                    for ann in gene.go_annotations:
                        go_counts[ann.go_id]["count"] += 1
                        go_counts[ann.go_id]["genes"].append(gene_id)
                        go_counts[ann.go_id]["term_name"] = ann.term_name
                        go_counts[ann.go_id]["namespace"] = ann.namespace or ""
            except InterMineError:
                pass

        results = []
        total_genes = len(gene_list)

        for go_id, data in go_counts.items():
            if data["count"] >= 2:
                expected = total_genes * 0.01
                fold = data["count"] / expected if expected > 0 else 0

                results.append(
                    GOEnrichmentResult(
                        go_id=go_id,
                        term_name=data["term_name"],
                        namespace=data["namespace"],
                        count=data["count"],
                        fold_enrichment=fold,
                        genes=data["genes"],
                    )
                )

        results.sort(key=lambda x: -x.count)
        return results

    def analyze_chromosome(
        self,
        chromosome: str,
        limit: int = 1000,
    ) -> ChromosomeSummary:
        """
        Analyze genes on a chromosome.

        Args:
            chromosome: Chromosome name
            limit: Maximum genes to analyze

        Returns:
            ChromosomeSummary with statistics
        """
        summary = ChromosomeSummary(chromosome=chromosome)

        genes = self.get_genes_by_chromosome(chromosome, limit=limit)
        summary.gene_count = len(genes)

        go_counts: Dict[str, int] = defaultdict(int)
        pathway_counts: Dict[str, int] = defaultdict(int)

        for gene in genes:
            if gene.start and gene.end:
                summary.total_bases += gene.end - gene.start

            for ann in gene.go_annotations:
                go_counts[ann.term_name] += 1

            for pathway in gene.pathways:
                pathway_counts[pathway.pathway_name] += 1

        summary.go_term_counts = dict(go_counts)
        summary.pathway_counts = dict(pathway_counts)

        return summary

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_genes_to_tsv(
        self,
        genes: List[GeneResult],
        include_header: bool = True,
    ) -> str:
        """Export genes to TSV format."""
        lines = []
        if include_header:
            headers = [
                "gene_id",
                "symbol",
                "name",
                "description",
                "chromosome",
                "start",
                "end",
                "strand",
            ]
            lines.append("\t".join(headers))

        for g in genes:
            row = [
                g.primary_id,
                g.symbol or "",
                g.name or "",
                g.description or "",
                g.chromosome or "",
                str(g.start) if g.start else "",
                str(g.end) if g.end else "",
                g.strand or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_batch_result_to_json(
        self,
        result: BatchResult,
        include_items: bool = True,
    ) -> str:
        """Export batch result to JSON."""
        output = result.to_dict()
        if include_items:
            output["items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
        return json.dumps(output, indent=2, default=str)

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed InterMine client for {self.database.value}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# Convenience functions for quick access


def get_soybase_client(**kwargs) -> InterMineClient:
    """Get a pre-configured SoyBase (GlycineMine) client."""
    return InterMineClient(InterMineDatabase.SOYBASE, **kwargs)


def get_maizegdb_client(**kwargs) -> InterMineClient:
    """
    Get a pre-configured MaizeGDB (MaizeMine) client.

    Note: MaizeMine has Cloudflare protection which may block
    programmatic access. Use with caution.
    """
    return InterMineClient(InterMineDatabase.MAIZEGDB, **kwargs)


# Example usage
if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    # Test with SoyBase
    print("Testing SoyBase (GlycineMine)...")
    with get_soybase_client() as client:
        # List organisms
        print("\nOrganisms:")
        organisms = client.list_organisms()
        for org in organisms[:5]:
            print(f"  {org['short_name']}: {org['name']}")

        # Search for genes
        print("\nSearching for 'flowering time'...")
        results = client.search_genes("flowering time", limit=5)
        for r in results:
            print(
                f"  {r.primary_id}: {r.description[:60] if r.description else 'No description'}..."
            )

        # Get gene details with annotations
        if results:
            gene_id = results[0].primary_id
            print(f"\nGetting details for {gene_id}...")
            gene = client.get_gene_by_id(gene_id, include_annotations=True)
            if gene:
                print(f"  Symbol: {gene.symbol}")
                print(f"  Description: {gene.description[:100] if gene.description else 'None'}...")
                print(f"  GO annotations: {len(gene.go_annotations)}")
                print(f"  Pathways: {len(gene.pathways)}")
