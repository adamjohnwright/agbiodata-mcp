"""
MedicagoMine Client for Medicago truncatula resources.

This module provides an InterMine client that queries real data
from MedicMine (Medicago truncatula Mine) via the LIS Mines infrastructure.

Data sources:
- MedicMine (LIS Mines): https://mines.legumeinfo.org/medicmine
- JCVI (J. Craig Venter Institute) - genomic resources

Features:
- Query genes by ID or symbol
- Get gene annotations (GO terms)
- Search genes by keyword
- Get homologs (orthologs and paralogs)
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
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# MedicMine base URL
MEDICMINE_BASE_URL = "https://mines.legumeinfo.org/medicmine"


@dataclass
class MedicagoConfig:
    """Configuration for MedicagoMine client."""

    base_url: str = MEDICMINE_BASE_URL
    rate_limit: float = 2.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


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
class HomologResult:
    """Homolog query result."""

    gene_id: str
    homolog_id: str
    homolog_symbol: Optional[str] = None
    homolog_organism: Optional[str] = None
    homolog_type: Optional[str] = None  # ortholog, paralog, etc.
    data_source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "homolog_id": self.homolog_id,
            "homolog_symbol": self.homolog_symbol,
            "homolog_organism": self.homolog_organism,
            "homolog_type": self.homolog_type,
            "data_source": self.data_source,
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
    source_database: str = "medicmine"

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
class ProteinInfo:
    """Detailed protein information."""

    primary_id: str
    accession: Optional[str] = None
    name: Optional[str] = None
    length: Optional[int] = None
    molecular_weight: Optional[float] = None
    sequence: Optional[str] = None
    gene_id: Optional[str] = None
    domains: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "primary_id": self.primary_id,
            "accession": self.accession,
            "name": self.name,
            "length": self.length,
            "molecular_weight": self.molecular_weight,
            "sequence": self.sequence,
            "gene_id": self.gene_id,
            "domains": self.domains,
        }


@dataclass
class PathwayInfo:
    """Pathway information."""

    pathway_id: str
    name: Optional[str] = None
    description: Optional[str] = None
    data_source: Optional[str] = None
    gene_count: int = 0
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pathway_id": self.pathway_id,
            "name": self.name,
            "description": self.description,
            "data_source": self.data_source,
            "gene_count": self.gene_count,
            "genes": self.genes,
        }


@dataclass
class ExpressionProfile:
    """Gene expression profile across conditions."""

    gene_id: str
    expression_data: List[Dict[str, Any]] = field(default_factory=list)
    tissues: List[str] = field(default_factory=list)
    conditions: List[str] = field(default_factory=list)
    min_value: Optional[float] = None
    max_value: Optional[float] = None
    mean_value: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "expression_data": self.expression_data,
            "tissues": self.tissues,
            "conditions": self.conditions,
            "min_value": self.min_value,
            "max_value": self.max_value,
            "mean_value": self.mean_value,
        }


@dataclass
class GeneFamilyInfo:
    """Gene family information."""

    family_id: str
    description: Optional[str] = None
    member_count: int = 0
    members: List[Dict[str, Any]] = field(default_factory=list)
    organisms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "family_id": self.family_id,
            "description": self.description,
            "member_count": self.member_count,
            "members": self.members,
            "organisms": self.organisms,
        }


@dataclass
class SyntenyBlock:
    """Synteny block information."""

    block_id: Optional[str] = None
    source_chromosome: Optional[str] = None
    source_organism: Optional[str] = None
    source_start: Optional[int] = None
    source_end: Optional[int] = None
    target_chromosome: Optional[str] = None
    target_organism: Optional[str] = None
    target_start: Optional[int] = None
    target_end: Optional[int] = None
    gene_pairs: List[Tuple[str, str]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "block_id": self.block_id,
            "source_chromosome": self.source_chromosome,
            "source_organism": self.source_organism,
            "source_start": self.source_start,
            "source_end": self.source_end,
            "target_chromosome": self.target_chromosome,
            "target_organism": self.target_organism,
            "target_start": self.target_start,
            "target_end": self.target_end,
            "gene_pairs": self.gene_pairs,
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
class GOEnrichmentResult:
    """GO term enrichment result."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None
    gene_count: int = 0
    background_count: int = 0
    p_value: Optional[float] = None
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "gene_count": self.gene_count,
            "background_count": self.background_count,
            "p_value": self.p_value,
            "genes": self.genes,
        }


@dataclass
class GeneComparisonResult:
    """Result of comparing two or more genes."""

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
class RegionFeatures:
    """Features within a genomic region."""

    chromosome: str
    start: int
    end: int
    genes: List[GeneResult] = field(default_factory=list)
    qtls: List[Dict[str, Any]] = field(default_factory=list)
    markers: List[Dict[str, Any]] = field(default_factory=list)
    gene_density: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "genes": [g.to_dict() for g in self.genes],
            "qtls": self.qtls,
            "markers": self.markers,
            "gene_density": self.gene_density,
        }


class GONamespace(Enum):
    """GO term namespaces."""

    BIOLOGICAL_PROCESS = "biological_process"
    MOLECULAR_FUNCTION = "molecular_function"
    CELLULAR_COMPONENT = "cellular_component"


# Important GO terms for Medicago research
MEDICAGO_GO_TERMS = {
    "nodulation": "GO:0009877",
    "nitrogen_fixation": "GO:0009399",
    "symbiosis": "GO:0044403",
    "root_development": "GO:0048364",
    "response_to_bacterium": "GO:0009617",
    "flavonoid_biosynthesis": "GO:0009813",
    "isoflavonoid_biosynthesis": "GO:0009717",
    "defense_response": "GO:0006952",
    "response_to_stress": "GO:0006950",
    "hormone_signaling": "GO:0009755",
    "auxin_signaling": "GO:0009734",
    "cytokinin_signaling": "GO:0009736",
    "cell_wall_biogenesis": "GO:0042546",
    "secondary_metabolism": "GO:0019748",
    "transcription_regulation": "GO:0006355",
}

# Organisms commonly compared with Medicago
LEGUME_ORGANISMS = {
    "M. truncatula": "Medicago truncatula",
    "G. max": "Glycine max",
    "L. japonicus": "Lotus japonicus",
    "P. vulgaris": "Phaseolus vulgaris",
    "C. arietinum": "Cicer arietinum",
    "A. thaliana": "Arabidopsis thaliana",
    "O. sativa": "Oryza sativa",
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


class MedicagoError(Exception):
    """Base exception for MedicagoMine client errors."""

    pass


class MedicagoConnectionError(MedicagoError):
    """Connection error to MedicagoMine server."""

    pass


class MedicagoQueryError(MedicagoError):
    """Query execution error."""

    pass


class MedicagoClient:
    """
    InterMine REST API client for querying MedicMine (Medicago truncatula).

    MedicMine is part of the Legume Information System (LIS) Mines and provides
    access to Medicago truncatula genomic data, including genes, proteins,
    annotations, and homology information.

    Features:
    - Query genes by ID or symbol
    - Get gene annotations (GO terms)
    - Search genes by keyword
    - Get homologs (orthologs and paralogs)
    - Rate limiting
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client
        client = MedicagoClient()

        # Search for genes by keyword
        results = client.search_by_keyword("nodulation", limit=10)

        # Get gene details
        gene = client.get_gene("medtr.A17_HM341.gnm4.ann2.MtrunA17_Chr1g0129811")

        # Get GO annotations
        annotations = client.get_gene_annotations("medtr.A17_HM341.gnm4.ann2.MtrunA17_Chr1g0129811")

        # Get homologs
        homologs = client.get_homologs("medtr.A17_HM341.gnm4.ann2.MtrunA17_Chr1g0129811")
    """

    def __init__(
        self,
        config: Optional[MedicagoConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize MedicagoMine client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or MedicagoConfig()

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
                "User-Agent": "AgBioData-MCP-MedicagoClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        # Model cache (stores database schema)
        self._model_cache: Optional[Dict[str, Any]] = None

        logger.info(f"Initialized MedicagoMine client at {self.config.base_url}")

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
            MedicagoConnectionError: On connection failure
            MedicagoQueryError: On query error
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
            raise MedicagoConnectionError(f"Failed to connect to MedicMine: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise MedicagoConnectionError(f"Request timeout for MedicMine: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            if e.response.status_code == 403:
                raise MedicagoConnectionError(
                    "Access denied to MedicMine. " "The server may have protection enabled."
                )
            raise MedicagoQueryError(f"HTTP error: {e}")
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise MedicagoQueryError(f"Invalid JSON response: {e}")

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
            raise MedicagoQueryError(f"Query failed: {error}")

        return result

    def get_version(self) -> str:
        """
        Get the InterMine version.

        Returns:
            Version string
        """
        response = self._make_request("version")
        if isinstance(response, dict):
            return str(response.get("version", "unknown"))
        return str(response)

    def get_model(self) -> Dict[str, Any]:
        """
        Get the data model (schema) for MedicMine.

        Returns:
            Model definition including classes and their attributes
        """
        if self._model_cache is None:
            self._model_cache = self._make_request("model")
        return self._model_cache

    def search_genes(
        self,
        query: str,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Search for genes by ID, symbol, or name pattern.

        Args:
            query: Search query (gene ID, symbol, or name pattern)
            limit: Maximum results to return

        Returns:
            List of GeneResult objects
        """
        logger.debug(f"Searching genes for: {query}")

        # Try searching in primaryIdentifier, symbol, and name
        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="A OR B OR C">
  <constraint path="Gene.primaryIdentifier" op="CONTAINS" value="{query}" code="A"/>
  <constraint path="Gene.symbol" op="CONTAINS" value="{query}" code="B"/>
  <constraint path="Gene.name" op="CONTAINS" value="{query}" code="C"/>
</query>"""

        try:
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
                        source_database="medicmine",
                    )
                )

            return genes

        except MedicagoQueryError as e:
            logger.error(f"Error searching genes for {query}: {e}")
            raise

    def get_gene(
        self,
        gene_id: str,
        include_annotations: bool = False,
    ) -> Optional[GeneResult]:
        """
        Get a gene by its primary identifier.

        Args:
            gene_id: Primary gene identifier
            include_annotations: Whether to fetch GO annotations

        Returns:
            GeneResult or None if not found
        """
        logger.debug(f"Getting gene by ID: {gene_id}")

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
                source_database="medicmine",
            )

            if include_annotations:
                gene.go_annotations = self.get_go_annotations(gene_id)

            return gene

        except MedicagoQueryError as e:
            logger.error(f"Error getting gene {gene_id}: {e}")
            raise

    def get_gene_annotations(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get all annotations (GO terms) for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            Dict with 'gene_id' and 'go_annotations' list
        """
        return {
            "gene_id": gene_id,
            "go_annotations": [go.to_dict() for go in self.get_go_annotations(gene_id)],
        }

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

        Returns:
            List of GOAnnotation objects
        """
        logger.debug(f"Fetching GO annotations for: {gene_id}")

        if include_other_ontologies:
            query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.ontologyAnnotations.ontologyTerm.identifier Gene.ontologyAnnotations.ontologyTerm.name Gene.ontologyAnnotations.ontologyTerm.namespace Gene.ontologyAnnotations.evidence.code.code">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""
        else:
            query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.ontologyAnnotations.ontologyTerm.identifier Gene.ontologyAnnotations.ontologyTerm.name Gene.ontologyAnnotations.ontologyTerm.namespace Gene.ontologyAnnotations.evidence.code.code">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
  <constraint path="Gene.ontologyAnnotations.ontologyTerm.identifier" op="CONTAINS" value="GO:"/>
</query>"""

        try:
            result = self._execute_query(query_xml)

            annotations = []
            seen_go_ids = set()  # Deduplicate by GO ID
            for row in result.get("results", []):
                go_id = row[1]
                if go_id and go_id not in seen_go_ids:
                    seen_go_ids.add(go_id)
                    annotations.append(
                        GOAnnotation(
                            go_id=go_id,
                            term_name=row[2],
                            namespace=row[3],
                            evidence_code=row[4] if len(row) > 4 else None,
                        )
                    )

            return annotations

        except MedicagoQueryError as e:
            logger.warning(f"Error fetching GO annotations for {gene_id}: {e}")
            return []

    def get_homologs(
        self,
        gene_id: str,
        homolog_type: Optional[str] = None,
        target_organism: Optional[str] = None,
        limit: int = 100,
    ) -> List[HomologResult]:
        """
        Get homologs (orthologs and paralogs) for a gene.

        Args:
            gene_id: Primary gene identifier
            homolog_type: Filter by homolog type (e.g., "ortholog", "paralog")
            target_organism: Filter by target organism (e.g., "G. max", "A. thaliana")
            limit: Maximum results to return

        Returns:
            List of HomologResult objects
        """
        logger.debug(f"Fetching homologs for: {gene_id}")

        # Build constraints
        constraints = [
            f'<constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}" code="A"/>'
        ]
        logic_parts = ["A"]

        if homolog_type:
            constraints.append(
                f'<constraint path="Gene.homologues.type" op="CONTAINS" value="{homolog_type}" code="B"/>'
            )
            logic_parts.append("B")

        if target_organism:
            constraints.append(
                f'<constraint path="Gene.homologues.homologue.organism.shortName" op="=" value="{target_organism}" code="C"/>'
            )
            logic_parts.append("C")

        logic = " AND ".join(logic_parts)

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.homologues.homologue.primaryIdentifier Gene.homologues.homologue.symbol Gene.homologues.homologue.organism.shortName Gene.homologues.type Gene.homologues.dataSets.name" constraintLogic="{logic}">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)

            homologs = []
            for row in result.get("results", []):
                homologs.append(
                    HomologResult(
                        gene_id=row[0],
                        homolog_id=row[1],
                        homolog_symbol=row[2],
                        homolog_organism=row[3],
                        homolog_type=row[4],
                        data_source=row[5] if len(row) > 5 else None,
                    )
                )

            return homologs

        except MedicagoQueryError as e:
            logger.warning(f"Error fetching homologs for {gene_id}: {e}")
            return []

    def search_by_keyword(
        self,
        keyword: str,
        facet_type: str = "Gene",
        limit: int = 100,
    ) -> List[SearchResult]:
        """
        Search MedicMine by keyword using the full-text search endpoint.

        This searches across all indexed fields including gene names,
        descriptions, symbols, and annotations.

        Args:
            keyword: Search keyword or phrase
            facet_type: Type of entity to search for (default: "Gene")
            limit: Maximum results to return

        Returns:
            List of SearchResult objects
        """
        logger.debug(f"Searching by keyword: {keyword}")

        params = {
            "q": keyword,
            "format": "json",
            "size": limit,
            "facet_Category": facet_type,
        }

        result = self._make_request("search", params)

        search_results = []
        for item in result.get("results", []):
            fields = item.get("fields", {})
            search_results.append(
                SearchResult(
                    id=item.get("id", 0),
                    type=item.get("type", facet_type),
                    primary_id=fields.get("primaryIdentifier", ""),
                    name=fields.get("name"),
                    description=fields.get("description"),
                    organism=fields.get("organism.name"),
                    relevance=item.get("relevance", 0.0),
                )
            )

        return search_results

    def get_genes_by_go_term(
        self,
        go_term: str,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Find genes annotated with a specific GO term.

        Args:
            go_term: GO term identifier (e.g., "GO:0009877" for nodulation)
            limit: Maximum results to return

        Returns:
            List of GeneResult objects
        """
        logger.debug(f"Searching genes by GO term: {go_term}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand">
  <constraint path="Gene.ontologyAnnotations.ontologyTerm.identifier" op="=" value="{go_term}"/>
</query>"""

        try:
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
                        source_database="medicmine",
                    )
                )

            return genes

        except MedicagoQueryError as e:
            logger.error(f"Error searching genes by GO term {go_term}: {e}")
            raise

    def list_organisms(self) -> List[Dict[str, Any]]:
        """
        List all organisms in MedicMine.

        Returns:
            List of organism dicts with name, shortName, and taxonId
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

    def get_gene_transcripts(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get all transcripts (mRNAs) for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of transcript dicts with id, symbol, length, etc.
        """
        logger.debug(f"Fetching transcripts for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.transcripts.primaryIdentifier Gene.transcripts.symbol Gene.transcripts.length Gene.transcripts.chromosomeLocation.start Gene.transcripts.chromosomeLocation.end">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            transcripts = []
            for row in result.get("results", []):
                transcripts.append(
                    {
                        "primary_id": row[0],
                        "symbol": row[1],
                        "length": row[2],
                        "start": row[3],
                        "end": row[4],
                    }
                )
            return transcripts
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching transcripts for {gene_id}: {e}")
            return []

    def get_gene_proteins(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get all proteins encoded by a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of protein dicts with id, length, molecular weight, etc.
        """
        logger.debug(f"Fetching proteins for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.proteins.primaryIdentifier Gene.proteins.primaryAccession Gene.proteins.length Gene.proteins.molecularWeight Gene.proteins.name">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            proteins = []
            for row in result.get("results", []):
                proteins.append(
                    {
                        "primary_id": row[0],
                        "accession": row[1],
                        "length": row[2],
                        "molecular_weight": row[3],
                        "name": row[4],
                    }
                )
            return proteins
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching proteins for {gene_id}: {e}")
            return []

    def get_gene_pathways(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get pathways containing a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of pathway dicts with id, name, and data source
        """
        logger.debug(f"Fetching pathways for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.pathways.identifier Gene.pathways.name Gene.pathways.dataSets.name">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            pathways = []
            seen = set()
            for row in result.get("results", []):
                pw_id = row[0]
                if pw_id and pw_id not in seen:
                    seen.add(pw_id)
                    pathways.append(
                        {
                            "pathway_id": pw_id,
                            "name": row[1],
                            "data_source": row[2] if len(row) > 2 else None,
                        }
                    )
            return pathways
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching pathways for {gene_id}: {e}")
            return []

    def get_protein_domains(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get protein domains (InterPro) for a gene's proteins.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of domain dicts with InterPro id, name, type, etc.
        """
        logger.debug(f"Fetching protein domains for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.proteins.proteinDomainRegions.proteinDomain.primaryIdentifier Gene.proteins.proteinDomainRegions.proteinDomain.name Gene.proteins.proteinDomainRegions.proteinDomain.type Gene.proteins.proteinDomainRegions.start Gene.proteins.proteinDomainRegions.end">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            domains = []
            for row in result.get("results", []):
                domains.append(
                    {
                        "domain_id": row[0],
                        "name": row[1],
                        "type": row[2],
                        "start": row[3],
                        "end": row[4],
                    }
                )
            return domains
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching protein domains for {gene_id}: {e}")
            return []

    def get_gene_expression(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get expression data for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of expression data dicts
        """
        logger.debug(f"Fetching expression data for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.expressionValues.sample.primaryIdentifier Gene.expressionValues.sample.tissue Gene.expressionValues.sample.condition Gene.expressionValues.value Gene.expressionValues.unit">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            expression = []
            for row in result.get("results", []):
                expression.append(
                    {
                        "sample_id": row[0],
                        "tissue": row[1],
                        "condition": row[2],
                        "value": row[3],
                        "unit": row[4] if len(row) > 4 else None,
                    }
                )
            return expression
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching expression for {gene_id}: {e}")
            return []

    def get_gene_publications(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get publications mentioning a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of publication dicts with pubmed id, title, authors, etc.
        """
        logger.debug(f"Fetching publications for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.publications.pubMedId Gene.publications.title Gene.publications.firstAuthor Gene.publications.year Gene.publications.journal">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            publications = []
            seen = set()
            for row in result.get("results", []):
                pmid = row[0]
                if pmid and pmid not in seen:
                    seen.add(pmid)
                    publications.append(
                        {
                            "pubmed_id": pmid,
                            "title": row[1],
                            "first_author": row[2],
                            "year": row[3],
                            "journal": row[4] if len(row) > 4 else None,
                        }
                    )
            return publications
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching publications for {gene_id}: {e}")
            return []

    def get_synteny_blocks(
        self,
        gene_id: str,
        target_organism: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get syntenic regions containing a gene.

        Args:
            gene_id: Primary gene identifier
            target_organism: Filter by target organism

        Returns:
            List of synteny block dicts
        """
        logger.debug(f"Fetching synteny for gene: {gene_id}")

        constraints = [
            f'<constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}" code="A"/>'
        ]
        if target_organism:
            constraints.append(
                f'<constraint path="Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.organism.shortName" op="=" value="{target_organism}" code="B"/>'
            )

        query_xml = f"""<query model="genomic" view="Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.primaryIdentifier Gene.syntenicRegions.syntenyBlock.syntenicRegions.chromosome.organism.shortName Gene.syntenicRegions.syntenyBlock.syntenicRegions.start Gene.syntenicRegions.syntenyBlock.syntenicRegions.end">
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml)
            synteny = []
            for row in result.get("results", []):
                synteny.append(
                    {
                        "target_chromosome": row[0],
                        "target_organism": row[1],
                        "start": row[2],
                        "end": row[3],
                    }
                )
            return synteny
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching synteny for {gene_id}: {e}")
            return []

    def get_gene_flanking_regions(
        self,
        gene_id: str,
        direction: str = "both",
        length: int = 1000,
    ) -> Dict[str, Any]:
        """
        Get flanking regions (upstream/downstream) for a gene.

        Args:
            gene_id: Primary gene identifier
            direction: "upstream", "downstream", or "both"
            length: Length of flanking region in bp

        Returns:
            Dict with upstream and/or downstream sequence info
        """
        logger.debug(f"Fetching flanking regions for gene: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.flankingRegions.primaryIdentifier Gene.flankingRegions.direction Gene.flankingRegions.distance Gene.flankingRegions.includeGene Gene.flankingRegions.length">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            regions = {"upstream": None, "downstream": None}
            for row in result.get("results", []):
                dir_str = row[1] if row[1] else ""
                if "upstream" in dir_str.lower():
                    regions["upstream"] = {
                        "id": row[0],
                        "distance": row[2],
                        "include_gene": row[3],
                        "length": row[4],
                    }
                elif "downstream" in dir_str.lower():
                    regions["downstream"] = {
                        "id": row[0],
                        "distance": row[2],
                        "include_gene": row[3],
                        "length": row[4],
                    }
            return regions
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching flanking regions for {gene_id}: {e}")
            return {"upstream": None, "downstream": None}

    def get_gene_sequence(
        self,
        gene_id: str,
        include_flanking: bool = False,
        flank_length: int = 0,
    ) -> Optional[str]:
        """
        Get the DNA sequence of a gene.

        Args:
            gene_id: Primary gene identifier
            include_flanking: Whether to include flanking regions
            flank_length: Length of flanking regions to include

        Returns:
            DNA sequence string or None
        """
        logger.debug(f"Fetching sequence for gene: {gene_id}")

        params = {
            "query": f"""<query model="genomic" view="Gene.primaryIdentifier Gene.sequence.residues">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>""",
            "format": "json",
        }

        try:
            result = self._make_request("query/results", params)
            if result.get("results") and len(result["results"]) > 0:
                return result["results"][0][1]
            return None
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching sequence for {gene_id}: {e}")
            return None

    def get_chromosome_genes(
        self,
        chromosome: str,
        start: Optional[int] = None,
        end: Optional[int] = None,
        limit: int = 1000,
    ) -> List[GeneResult]:
        """
        Get all genes on a chromosome, optionally within a region.

        Args:
            chromosome: Chromosome identifier
            start: Start position (optional)
            end: End position (optional)
            limit: Maximum genes to return

        Returns:
            List of GeneResult objects
        """
        logger.debug(f"Fetching genes on chromosome: {chromosome}")

        constraints = [
            f'<constraint path="Gene.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="A"/>'
        ]
        logic = "A"

        if start is not None:
            constraints.append(
                f'<constraint path="Gene.chromosomeLocation.start" op="&gt;=" value="{start}" code="B"/>'
            )
            logic += " AND B"

        if end is not None:
            constraints.append(
                f'<constraint path="Gene.chromosomeLocation.end" op="&lt;=" value="{end}" code="C"/>'
            )
            logic += " AND C"

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand" constraintLogic="{logic}" sortOrder="Gene.chromosomeLocation.start ASC">
  {" ".join(constraints)}
</query>"""

        try:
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
                        source_database="medicmine",
                    )
                )
            return genes
        except MedicagoQueryError as e:
            logger.error(f"Error fetching genes on {chromosome}: {e}")
            return []

    def get_gene_family(
        self,
        gene_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get gene family information for a gene.

        Args:
            gene_id: Primary gene identifier

        Returns:
            List of gene family member dicts
        """
        logger.debug(f"Fetching gene family for: {gene_id}")

        query_xml = f"""<query model="genomic" view="Gene.geneFamily.primaryIdentifier Gene.geneFamily.description Gene.geneFamily.genes.primaryIdentifier Gene.geneFamily.genes.organism.shortName">
  <constraint path="Gene.primaryIdentifier" op="=" value="{gene_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml)
            families = []
            current_family = None
            for row in result.get("results", []):
                family_id = row[0]
                if current_family is None or current_family["family_id"] != family_id:
                    if current_family:
                        families.append(current_family)
                    current_family = {"family_id": family_id, "description": row[1], "members": []}
                current_family["members"].append(
                    {
                        "gene_id": row[2],
                        "organism": row[3],
                    }
                )
            if current_family:
                families.append(current_family)
            return families
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching gene family for {gene_id}: {e}")
            return []

    def search_by_protein_domain(
        self,
        domain_id: str,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Find genes with proteins containing a specific domain.

        Args:
            domain_id: InterPro domain identifier
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        logger.debug(f"Searching genes by protein domain: {domain_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand">
  <constraint path="Gene.proteins.proteinDomainRegions.proteinDomain.primaryIdentifier" op="=" value="{domain_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)
            genes = []
            seen = set()
            for row in result.get("results", []):
                gene_id = row[0]
                if gene_id not in seen:
                    seen.add(gene_id)
                    genes.append(
                        GeneResult(
                            primary_id=gene_id,
                            symbol=row[1],
                            name=row[2],
                            description=row[3],
                            organism=row[4],
                            chromosome=row[5],
                            start=row[6],
                            end=row[7],
                            strand=row[8],
                            source_database="medicmine",
                        )
                    )
            return genes
        except MedicagoQueryError as e:
            logger.error(f"Error searching by domain {domain_id}: {e}")
            return []

    def get_lists(self) -> List[Dict[str, Any]]:
        """
        Get all public lists (gene sets) in MedicMine.

        Returns:
            List of list metadata dicts
        """
        result = self._make_request("lists")
        lists = []
        for lst in result.get("lists", []):
            lists.append(
                {
                    "name": lst.get("name"),
                    "title": lst.get("title"),
                    "description": lst.get("description"),
                    "size": lst.get("size"),
                    "type": lst.get("type"),
                    "status": lst.get("status"),
                }
            )
        return lists

    def get_list_contents(
        self,
        list_name: str,
        limit: int = 1000,
    ) -> List[str]:
        """
        Get the contents (IDs) of a public list.

        Args:
            list_name: Name of the list
            limit: Maximum items to return

        Returns:
            List of primary identifiers
        """
        params = {
            "name": list_name,
            "format": "json",
            "size": limit,
        }
        result = self._make_request("list/results", params)
        return [
            item.get("primaryIdentifier")
            for item in result.get("results", [])
            if item.get("primaryIdentifier")
        ]

    def get_templates(self) -> List[Dict[str, Any]]:
        """
        Get available query templates.

        Returns:
            List of template metadata dicts
        """
        result = self._make_request("templates")
        templates = []
        for name, tpl in result.get("templates", {}).items():
            templates.append(
                {
                    "name": name,
                    "title": tpl.get("title"),
                    "description": tpl.get("description"),
                    "comment": tpl.get("comment"),
                }
            )
        return templates

    # =========================================================================
    # QTL and Marker Methods
    # =========================================================================

    def search_qtls(
        self,
        trait: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for QTLs by trait or chromosome.

        Args:
            trait: Trait name to search
            chromosome: Chromosome to filter by
            limit: Maximum results

        Returns:
            List of QTL dictionaries
        """
        logger.debug(f"Searching QTLs for trait: {trait}, chromosome: {chromosome}")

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

        logic = " AND ".join(codes) if codes else ""
        logic_attr = f' constraintLogic="{logic}"' if logic else ""

        query_xml = f"""<query model="genomic" view="QTL.primaryIdentifier QTL.name QTL.trait.primaryIdentifier QTL.chromosome.primaryIdentifier QTL.chromosomeLocation.start QTL.chromosomeLocation.end QTL.lod"{logic_attr}>
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)
            qtls = []
            for row in result.get("results", []):
                qtls.append(
                    {
                        "qtl_id": row[0],
                        "name": row[1],
                        "trait": row[2],
                        "chromosome": row[3],
                        "start": row[4],
                        "end": row[5],
                        "lod": row[6] if len(row) > 6 else None,
                    }
                )
            return qtls
        except MedicagoQueryError as e:
            logger.warning(f"Error searching QTLs: {e}")
            return []

    def get_qtls_by_region(
        self,
        chromosome: str,
        start: int,
        end: int,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Get QTLs within a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            limit: Maximum results

        Returns:
            List of QTL dictionaries
        """
        query_xml = f"""<query model="genomic" view="QTL.primaryIdentifier QTL.name QTL.trait.primaryIdentifier QTL.chromosome.primaryIdentifier QTL.chromosomeLocation.start QTL.chromosomeLocation.end QTL.lod" constraintLogic="A AND B AND C">
  <constraint path="QTL.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="A"/>
  <constraint path="QTL.chromosomeLocation.start" op="&gt;=" value="{start}" code="B"/>
  <constraint path="QTL.chromosomeLocation.end" op="&lt;=" value="{end}" code="C"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)
            qtls = []
            for row in result.get("results", []):
                qtls.append(
                    {
                        "qtl_id": row[0],
                        "name": row[1],
                        "trait": row[2],
                        "chromosome": row[3],
                        "start": row[4],
                        "end": row[5],
                        "lod": row[6] if len(row) > 6 else None,
                    }
                )
            return qtls
        except MedicagoQueryError as e:
            logger.warning(f"Error fetching QTLs in region: {e}")
            return []

    def search_genetic_markers(
        self,
        query: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for genetic markers.

        Args:
            query: Marker name pattern
            chromosome: Chromosome filter
            limit: Maximum results

        Returns:
            List of marker dictionaries
        """
        constraints = []
        codes = []

        if query:
            constraints.append(
                f'<constraint path="GeneticMarker.primaryIdentifier" op="CONTAINS" value="{query}" code="A"/>'
            )
            codes.append("A")

        if chromosome:
            constraints.append(
                f'<constraint path="GeneticMarker.chromosome.primaryIdentifier" op="=" value="{chromosome}" code="B"/>'
            )
            codes.append("B")

        logic = " AND ".join(codes) if codes else ""
        logic_attr = f' constraintLogic="{logic}"' if logic else ""

        query_xml = f"""<query model="genomic" view="GeneticMarker.primaryIdentifier GeneticMarker.name GeneticMarker.type GeneticMarker.chromosome.primaryIdentifier GeneticMarker.chromosomeLocation.start GeneticMarker.chromosomeLocation.end"{logic_attr}>
  {" ".join(constraints)}
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)
            markers = []
            for row in result.get("results", []):
                markers.append(
                    {
                        "marker_id": row[0],
                        "name": row[1],
                        "type": row[2],
                        "chromosome": row[3],
                        "start": row[4],
                        "end": row[5],
                    }
                )
            return markers
        except MedicagoQueryError as e:
            logger.warning(f"Error searching markers: {e}")
            return []

    def get_gene_linked_markers(
        self,
        gene_id: str,
        distance: int = 100000,
    ) -> List[Dict[str, Any]]:
        """
        Get genetic markers on the same chromosome as a gene.

        Known limitation: ``distance`` is not applied yet; this returns up to
        100 markers from the gene's chromosome, not only nearby ones.

        Args:
            gene_id: Gene identifier
            distance: Intended search window in bp (currently unused)

        Returns:
            List of marker dictionaries
        """
        # First get gene location
        gene = self.get_gene(gene_id)
        if not gene or not gene.chromosome or gene.start is None:
            return []

        return self.search_genetic_markers(
            chromosome=gene.chromosome,
            limit=100,
        )

    # =========================================================================
    # Chromosome and Assembly Methods
    # =========================================================================

    def list_chromosomes(self) -> List[Dict[str, Any]]:
        """
        List all chromosomes in the database.

        Returns:
            List of chromosome dictionaries
        """
        query_xml = """<query model="genomic" view="Chromosome.primaryIdentifier Chromosome.name Chromosome.length Chromosome.organism.shortName" sortOrder="Chromosome.primaryIdentifier ASC">
</query>"""

        try:
            result = self._execute_query(query_xml)
            chromosomes = []
            for row in result.get("results", []):
                chromosomes.append(
                    {
                        "chromosome_id": row[0],
                        "name": row[1],
                        "length": row[2],
                        "organism": row[3],
                    }
                )
            return chromosomes
        except MedicagoQueryError as e:
            logger.warning(f"Error listing chromosomes: {e}")
            return []

    def get_chromosome_info(
        self,
        chromosome_id: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get information about a specific chromosome.

        Args:
            chromosome_id: Chromosome identifier

        Returns:
            Chromosome info dict or None
        """
        query_xml = f"""<query model="genomic" view="Chromosome.primaryIdentifier Chromosome.name Chromosome.length Chromosome.organism.shortName">
  <constraint path="Chromosome.primaryIdentifier" op="=" value="{chromosome_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=1)
            if result.get("results"):
                row = result["results"][0]
                return {
                    "chromosome_id": row[0],
                    "name": row[1],
                    "length": row[2],
                    "organism": row[3],
                }
            return None
        except MedicagoQueryError as e:
            logger.warning(f"Error getting chromosome info: {e}")
            return None

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def get_genes_batch(
        self,
        gene_ids: List[str],
        include_annotations: bool = False,
    ) -> Dict[str, Optional[GeneResult]]:
        """
        Get multiple genes by their IDs.

        Args:
            gene_ids: List of gene identifiers
            include_annotations: Whether to fetch GO annotations

        Returns:
            Dict mapping gene_id to GeneResult
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_gene(gene_id, include_annotations)
        return results

    def get_annotations_batch(
        self,
        gene_ids: List[str],
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Get GO annotations for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            Dict mapping gene_id to list of GOAnnotation
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_go_annotations(gene_id)
        return results

    def get_homologs_batch(
        self,
        gene_ids: List[str],
        target_organism: Optional[str] = None,
    ) -> Dict[str, List[HomologResult]]:
        """
        Get homologs for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            target_organism: Optional target organism filter

        Returns:
            Dict mapping gene_id to list of HomologResult
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_homologs(gene_id, target_organism=target_organism)
        return results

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
        gene = self.get_gene(gene_id, include_annotations=True)
        if not gene:
            return {"error": f"Gene not found: {gene_id}"}

        summary = {
            "gene_id": gene_id,
            "basic_info": gene.to_dict(),
            "source_database": "medicmine",
        }

        # Transcripts
        transcripts = self.get_gene_transcripts(gene_id)
        summary["transcripts"] = transcripts
        summary["transcript_count"] = len(transcripts)

        # Proteins
        proteins = self.get_gene_proteins(gene_id)
        summary["proteins"] = proteins
        summary["protein_count"] = len(proteins)

        # Domains
        domains = self.get_protein_domains(gene_id)
        summary["domains"] = domains
        summary["domain_count"] = len(domains)

        # Pathways
        pathways = self.get_gene_pathways(gene_id)
        summary["pathways"] = pathways
        summary["pathway_count"] = len(pathways)

        # Homologs
        homologs = self.get_homologs(gene_id, limit=20)
        summary["homologs"] = [h.to_dict() for h in homologs]
        summary["homolog_count"] = len(homologs)

        # Separate orthologs and paralogs
        summary["ortholog_count"] = len(
            [h for h in homologs if h.homolog_type and "ortholog" in h.homolog_type.lower()]
        )
        summary["paralog_count"] = len(
            [h for h in homologs if h.homolog_type and "paralog" in h.homolog_type.lower()]
        )

        # Publications
        publications = self.get_gene_publications(gene_id)
        summary["publications"] = publications
        summary["publication_count"] = len(publications)

        # Gene family
        families = self.get_gene_family(gene_id)
        summary["gene_families"] = families

        return summary

    def get_region_summary(
        self,
        chromosome: str,
        start: int,
        end: int,
    ) -> Dict[str, Any]:
        """
        Get summary statistics for a genomic region.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position

        Returns:
            Region summary with counts and features
        """
        # Get genes in region
        genes = self.get_chromosome_genes(chromosome, start, end)

        # Get QTLs in region
        qtls = self.get_qtls_by_region(chromosome, start, end)

        # Get markers in region
        markers = self.search_genetic_markers(chromosome=chromosome)
        # Filter to region
        markers = [m for m in markers if m.get("start") and start <= m["start"] <= end]

        summary = {
            "chromosome": chromosome,
            "start": start,
            "end": end,
            "length": end - start + 1,
            "gene_count": len(genes),
            "qtl_count": len(qtls),
            "marker_count": len(markers),
            "genes": [g.to_dict() for g in genes[:50]],
            "qtls": qtls[:20],
            "markers": markers[:20],
        }

        # Calculate gene density
        region_mb = (end - start + 1) / 1_000_000
        summary["gene_density"] = round(len(genes) / region_mb, 2) if region_mb > 0 else 0

        return summary

    def get_database_statistics(self) -> Dict[str, Any]:
        """
        Get database statistics.

        Returns:
            Statistics dictionary
        """
        stats = {
            "database": "MedicMine",
            "base_url": self.config.base_url,
        }

        # Get organisms
        organisms = self.list_organisms()
        stats["organism_count"] = len(organisms)
        stats["organisms"] = organisms

        # Get chromosomes
        chromosomes = self.list_chromosomes()
        stats["chromosome_count"] = len(chromosomes)

        # Get templates
        templates = self.get_templates()
        stats["template_count"] = len(templates)

        # Get lists
        lists = self.get_lists()
        stats["list_count"] = len(lists)

        return stats

    def compare_genes(
        self,
        gene_id1: str,
        gene_id2: str,
    ) -> Dict[str, Any]:
        """
        Compare two genes.

        Args:
            gene_id1: First gene identifier
            gene_id2: Second gene identifier

        Returns:
            Comparison results
        """
        gene1 = self.get_gene(gene_id1, include_annotations=True)
        gene2 = self.get_gene(gene_id2, include_annotations=True)

        if not gene1 or not gene2:
            return {"error": "One or both genes not found"}

        # Compare GO terms
        go1_ids = {go.go_id for go in gene1.go_annotations}
        go2_ids = {go.go_id for go in gene2.go_annotations}
        shared_go = go1_ids & go2_ids

        # Get domains
        domains1 = self.get_protein_domains(gene_id1)
        domains2 = self.get_protein_domains(gene_id2)
        domain1_ids = {d["domain_id"] for d in domains1 if d.get("domain_id")}
        domain2_ids = {d["domain_id"] for d in domains2 if d.get("domain_id")}
        shared_domains = domain1_ids & domain2_ids

        return {
            "gene1": {
                "gene_id": gene1.primary_id,
                "symbol": gene1.symbol,
                "organism": gene1.organism,
                "chromosome": gene1.chromosome,
            },
            "gene2": {
                "gene_id": gene2.primary_id,
                "symbol": gene2.symbol,
                "organism": gene2.organism,
                "chromosome": gene2.chromosome,
            },
            "same_organism": gene1.organism == gene2.organism,
            "same_chromosome": gene1.chromosome == gene2.chromosome,
            "shared_go_terms": list(shared_go),
            "shared_go_count": len(shared_go),
            "shared_domains": list(shared_domains),
            "shared_domain_count": len(shared_domains),
            "jaccard_go": len(shared_go) / len(go1_ids | go2_ids) if (go1_ids | go2_ids) else 0,
        }

    def get_nodulation_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in nodulation (specialized for Medicago).

        This is a convenience method for the most important trait
        in Medicago truncatula research.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        # Search by nodulation-related GO terms
        nodulation_go = "GO:0009877"  # nodulation
        return self.get_genes_by_go_term(nodulation_go, limit=limit)

    def get_symbiosis_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in symbiosis (specialized for Medicago).

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        # Search by symbiosis keyword
        results = self.search_by_keyword("symbiosis", limit=limit)
        gene_ids = [r.primary_id for r in results if r.type == "Gene"]

        genes = []
        for gene_id in gene_ids[:limit]:
            gene = self.get_gene(gene_id)
            if gene:
                genes.append(gene)

        return genes

    def get_nitrogen_fixation_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in nitrogen fixation.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        nif_go = "GO:0009399"  # nitrogen fixation
        return self.get_genes_by_go_term(nif_go, limit=limit)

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
            include_annotations: Whether to fetch GO annotations
            include_homologs: Whether to fetch homologs

        Returns:
            BatchResult with results and error details
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                gene = self.get_gene(gene_id, include_annotations=include_annotations)
                if gene:
                    gene_data = gene.to_dict()
                    if include_homologs:
                        homologs = self.get_homologs(gene_id, limit=20)
                        gene_data["homologs"] = [h.to_dict() for h in homologs]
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

    def get_proteins_batch(
        self,
        gene_ids: List[str],
        include_domains: bool = True,
    ) -> BatchResult:
        """
        Get proteins for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            include_domains: Whether to include domain information

        Returns:
            BatchResult with protein data
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                proteins = self.get_gene_proteins(gene_id)
                if include_domains:
                    domains = self.get_protein_domains(gene_id)
                    for protein in proteins:
                        protein["domains"] = [d for d in domains]
                results[gene_id] = proteins
            except Exception as e:
                errors[gene_id] = str(e)

        return BatchResult(
            total_requested=len(gene_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def get_pathways_batch(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Get pathways for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            BatchResult with pathway data
        """
        results = {}
        errors = {}

        for gene_id in gene_ids:
            try:
                pathways = self.get_gene_pathways(gene_id)
                results[gene_id] = pathways
            except Exception as e:
                errors[gene_id] = str(e)

        return BatchResult(
            total_requested=len(gene_ids),
            successful=len(results),
            failed=len(errors),
            results=results,
            errors=errors,
        )

    def search_genes_batch(
        self,
        queries: List[str],
        limit_per_query: int = 50,
    ) -> BatchResult:
        """
        Search genes with multiple queries.

        Args:
            queries: List of search queries
            limit_per_query: Maximum results per query

        Returns:
            BatchResult with search results
        """
        results = {}
        errors = {}

        for query in queries:
            try:
                genes = self.search_genes(query, limit=limit_per_query)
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
        lines.append("##source-database MedicMine")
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
            attributes = f"ID={gene.primary_id}"
            if gene.name:
                attributes += f";Name={gene.name}"
            if gene.symbol:
                attributes += f";gene={gene.symbol}"
            if gene.description:
                desc = gene.description.replace(";", "%3B").replace("=", "%3D")
                attributes += f";description={desc}"

            lines.append(f"{seqid}\tMedicMine\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attributes}")

            if include_transcripts:
                transcripts = self.get_gene_transcripts(gene_id)
                for i, tr in enumerate(transcripts, 1):
                    tr_id = tr.get("primary_id", f"{gene_id}.t{i}")
                    tr_start = tr.get("start", start)
                    tr_end = tr.get("end", end)
                    tr_attrs = f"ID={tr_id};Parent={gene.primary_id}"
                    lines.append(
                        f"{seqid}\tMedicMine\tmRNA\t{tr_start}\t{tr_end}\t.\t{strand}\t.\t{tr_attrs}"
                    )

        return "\n".join(lines)

    def export_genes_fasta(
        self,
        gene_ids: List[str],
        sequence_type: str = "gene",
    ) -> str:
        """
        Export gene sequences in FASTA format.

        Args:
            gene_ids: List of gene identifiers
            sequence_type: "gene" for genomic, "protein" for protein sequences

        Returns:
            FASTA formatted string
        """
        lines = []

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            if sequence_type == "gene":
                seq = self.get_gene_sequence(gene_id)
                if seq:
                    header = f">{gene_id}"
                    if gene.symbol:
                        header += f" {gene.symbol}"
                    if gene.description:
                        header += f" {gene.description[:80]}"
                    lines.append(header)
                    # Wrap sequence at 80 characters
                    for i in range(0, len(seq), 80):
                        lines.append(seq[i : i + 80])

            elif sequence_type == "protein":
                proteins = self.get_gene_proteins(gene_id)
                for prot in proteins:
                    # Try to get protein sequence if available
                    prot_id = prot.get("primary_id", gene_id)
                    header = f">{prot_id}"
                    if prot.get("name"):
                        header += f" {prot['name']}"
                    lines.append(header)
                    # Note: actual protein sequence would need separate query
                    lines.append(f"# Protein length: {prot.get('length', 'unknown')} aa")

        return "\n".join(lines)

    def export_annotations_gaf(
        self,
        gene_ids: List[str],
    ) -> str:
        """
        Export GO annotations in GAF (Gene Association Format) 2.2.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            GAF formatted string
        """
        lines = ["!gaf-version: 2.2"]
        lines.append(f"!date-generated: {datetime.now().strftime('%Y-%m-%d')}")
        lines.append("!generated-by: MedicMine-MCP")

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id)
            if not gene:
                continue

            annotations = self.get_go_annotations(gene_id)
            for go in annotations:
                # GAF columns (simplified)
                db = "MedicMine"
                db_object_id = gene_id
                db_object_symbol = gene.symbol or gene_id
                qualifier = ""
                go_id = go.go_id
                db_ref = "MedicMine"
                evidence_code = go.evidence_code or "IEA"
                with_from = ""
                aspect = self._get_go_aspect(go.namespace)
                db_object_name = gene.name or ""
                db_object_synonym = ""
                db_object_type = "gene"
                taxon = "taxon:3880"  # Medicago truncatula
                date = datetime.now().strftime("%Y%m%d")
                assigned_by = "MedicMine"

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

    def _get_go_aspect(self, namespace: Optional[str]) -> str:
        """Convert GO namespace to GAF aspect code."""
        if not namespace:
            return ""
        ns_lower = namespace.lower()
        if "biological" in ns_lower or "process" in ns_lower:
            return "P"
        elif "molecular" in ns_lower or "function" in ns_lower:
            return "F"
        elif "cellular" in ns_lower or "component" in ns_lower:
            return "C"
        return ""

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
            "organism",
            "chromosome",
            "start",
            "end",
            "strand",
        ]
        if include_annotations:
            headers.extend(["go_bp_count", "go_mf_count", "go_cc_count"])

        lines = ["\t".join(headers)]

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id, include_annotations=include_annotations)
            if not gene:
                continue

            row = [
                gene.primary_id,
                gene.symbol or "",
                gene.name or "",
                (gene.description or "").replace("\t", " ").replace("\n", " "),
                gene.organism or "",
                gene.chromosome or "",
                str(gene.start) if gene.start else "",
                str(gene.end) if gene.end else "",
                gene.strand or "",
            ]

            if include_annotations:
                bp_count = sum(
                    1
                    for go in gene.go_annotations
                    if go.namespace and "biological" in go.namespace.lower()
                )
                mf_count = sum(
                    1
                    for go in gene.go_annotations
                    if go.namespace and "molecular" in go.namespace.lower()
                )
                cc_count = sum(
                    1
                    for go in gene.go_annotations
                    if go.namespace and "cellular" in go.namespace.lower()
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
            include_annotations: Whether to include GO annotations
            include_homologs: Whether to include homologs

        Returns:
            JSON formatted string
        """
        export_data = {
            "source": "MedicMine",
            "export_date": datetime.now().isoformat(),
            "gene_count": len(gene_ids),
            "genes": [],
        }

        for gene_id in gene_ids:
            gene = self.get_gene(gene_id, include_annotations=include_annotations)
            if not gene:
                continue

            gene_data = gene.to_dict()

            if include_homologs:
                homologs = self.get_homologs(gene_id, limit=50)
                gene_data["homologs"] = [h.to_dict() for h in homologs]

            export_data["genes"].append(gene_data)

        return json.dumps(export_data, indent=2)

    def export_homologs_tsv(
        self,
        gene_ids: List[str],
        target_organism: Optional[str] = None,
    ) -> str:
        """
        Export homolog relationships in TSV format.

        Args:
            gene_ids: List of gene identifiers
            target_organism: Filter by target organism

        Returns:
            TSV formatted string
        """
        headers = [
            "source_gene",
            "homolog_gene",
            "homolog_symbol",
            "homolog_organism",
            "homolog_type",
            "data_source",
        ]
        lines = ["\t".join(headers)]

        for gene_id in gene_ids:
            homologs = self.get_homologs(gene_id, target_organism=target_organism)
            for h in homologs:
                row = [
                    h.gene_id,
                    h.homolog_id,
                    h.homolog_symbol or "",
                    h.homolog_organism or "",
                    h.homolog_type or "",
                    h.data_source or "",
                ]
                lines.append("\t".join(row))

        return "\n".join(lines)

    def export_region_bed(
        self,
        chromosome: str,
        start: int,
        end: int,
        feature_type: str = "genes",
    ) -> str:
        """
        Export features in a region as BED format.

        Args:
            chromosome: Chromosome identifier
            start: Start position
            end: End position
            feature_type: "genes", "qtls", or "markers"

        Returns:
            BED formatted string
        """
        lines = [f'track name=MedicMine_{feature_type} description="{feature_type} from MedicMine"']

        if feature_type == "genes":
            genes = self.get_chromosome_genes(chromosome, start, end)
            for gene in genes:
                if gene.start and gene.end:
                    strand = gene.strand or "."
                    name = gene.symbol or gene.primary_id
                    # BED format: chrom, start (0-based), end, name, score, strand
                    lines.append(
                        f"{gene.chromosome}\t{gene.start-1}\t{gene.end}\t{name}\t0\t{strand}"
                    )

        elif feature_type == "qtls":
            qtls = self.get_qtls_by_region(chromosome, start, end)
            for qtl in qtls:
                if qtl.get("start") and qtl.get("end"):
                    name = qtl.get("name") or qtl.get("qtl_id", "QTL")
                    lines.append(f"{chromosome}\t{qtl['start']-1}\t{qtl['end']}\t{name}\t0\t.")

        elif feature_type == "markers":
            markers = self.search_genetic_markers(chromosome=chromosome)
            for m in markers:
                if m.get("start") and m.get("end") and start <= m["start"] <= end:
                    name = m.get("name") or m.get("marker_id", "marker")
                    lines.append(f"{chromosome}\t{m['start']-1}\t{m['end']}\t{name}\t0\t.")

        return "\n".join(lines)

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

        # Get gene to check for external IDs
        gene = self.get_gene(gene_id)
        if not gene:
            return refs

        # Check proteins for UniProt references
        proteins = self.get_gene_proteins(gene_id)
        for prot in proteins:
            if prot.get("accession"):
                refs.append(
                    CrossReference(
                        source="MedicMine",
                        source_id=gene_id,
                        target_db="UniProt",
                        target_id=prot["accession"],
                        relationship="encodes",
                    )
                )

        # Check domains for InterPro references
        domains = self.get_protein_domains(gene_id)
        for domain in domains:
            if domain.get("domain_id"):
                refs.append(
                    CrossReference(
                        source="MedicMine",
                        source_id=gene_id,
                        target_db="InterPro",
                        target_id=domain["domain_id"],
                        relationship="has_domain",
                    )
                )

        # Check publications for PubMed references
        publications = self.get_gene_publications(gene_id)
        for pub in publications:
            if pub.get("pubmed_id"):
                refs.append(
                    CrossReference(
                        source="MedicMine",
                        source_id=gene_id,
                        target_db="PubMed",
                        target_id=str(pub["pubmed_id"]),
                        relationship="mentioned_in",
                    )
                )

        # Check pathways for pathway database references
        pathways = self.get_gene_pathways(gene_id)
        for pw in pathways:
            if pw.get("pathway_id"):
                db_name = "Pathway"
                if pw.get("data_source"):
                    db_name = pw["data_source"]
                refs.append(
                    CrossReference(
                        source="MedicMine",
                        source_id=gene_id,
                        target_db=db_name,
                        target_id=pw["pathway_id"],
                        relationship="participates_in",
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
            if ref.target_db == "UniProt":
                links["UniProt"].append(f"https://www.uniprot.org/uniprotkb/{ref.target_id}")
            elif ref.target_db == "InterPro":
                links["InterPro"].append(
                    f"https://www.ebi.ac.uk/interpro/entry/InterPro/{ref.target_id}"
                )
            elif ref.target_db == "PubMed":
                links["PubMed"].append(f"https://pubmed.ncbi.nlm.nih.gov/{ref.target_id}")
            elif "KEGG" in ref.target_db:
                links["KEGG"].append(f"https://www.kegg.jp/entry/{ref.target_id}")

        # Add LIS link
        links["LIS"].append(f"https://legumeinfo.org/gene/{gene_id}")

        # Add Phytozome link (if gene format matches)
        if "medtr" in gene_id.lower():
            links["Phytozome"].append(f"https://phytozome-next.jgi.doe.gov/gene/{gene_id}")

        return dict(links)

    def find_arabidopsis_orthologs(
        self,
        gene_id: str,
        limit: int = 50,
    ) -> List[HomologResult]:
        """
        Find Arabidopsis orthologs for a Medicago gene.

        Args:
            gene_id: Medicago gene identifier
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        return self.get_homologs(
            gene_id,
            homolog_type="ortholog",
            target_organism="A. thaliana",
            limit=limit,
        )

    def find_soybean_orthologs(
        self,
        gene_id: str,
        limit: int = 50,
    ) -> List[HomologResult]:
        """
        Find soybean (Glycine max) orthologs for a Medicago gene.

        Args:
            gene_id: Medicago gene identifier
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        return self.get_homologs(
            gene_id,
            homolog_type="ortholog",
            target_organism="G. max",
            limit=limit,
        )

    def find_lotus_orthologs(
        self,
        gene_id: str,
        limit: int = 50,
    ) -> List[HomologResult]:
        """
        Find Lotus japonicus orthologs for a Medicago gene.

        Args:
            gene_id: Medicago gene identifier
            limit: Maximum results

        Returns:
            List of HomologResult objects
        """
        return self.get_homologs(
            gene_id,
            homolog_type="ortholog",
            target_organism="L. japonicus",
            limit=limit,
        )

    def find_legume_orthologs(
        self,
        gene_id: str,
        limit_per_species: int = 10,
    ) -> Dict[str, List[HomologResult]]:
        """
        Find orthologs across legume species.

        Args:
            gene_id: Medicago gene identifier
            limit_per_species: Maximum results per species

        Returns:
            Dict mapping organism to list of HomologResult
        """
        legume_species = ["G. max", "L. japonicus", "P. vulgaris", "C. arietinum"]
        results = {}

        for species in legume_species:
            orthologs = self.get_homologs(
                gene_id,
                homolog_type="ortholog",
                target_organism=species,
                limit=limit_per_species,
            )
            if orthologs:
                results[species] = orthologs

        return results

    # =========================================================================
    # Enhanced Analysis Methods
    # =========================================================================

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
            annotations = self.get_go_annotations(gene_id)
            gene_go_map[gene_id] = []

            for go in annotations:
                go_names[go.go_id] = go.term_name
                gene_go_map[gene_id].append(go.go_id)

                ns = go.namespace or ""
                if "biological" in ns.lower():
                    go_counts["biological_process"][go.go_id] += 1
                elif "molecular" in ns.lower():
                    go_counts["molecular_function"][go.go_id] += 1
                elif "cellular" in ns.lower():
                    go_counts["cellular_component"][go.go_id] += 1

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
        expression_data = self.get_gene_expression(gene_id)

        tissues = set()
        conditions = set()
        values = []

        for exp in expression_data:
            if exp.get("tissue"):
                tissues.add(exp["tissue"])
            if exp.get("condition"):
                conditions.add(exp["condition"])
            if exp.get("value") is not None:
                try:
                    values.append(float(exp["value"]))
                except (ValueError, TypeError):
                    pass

        profile = ExpressionProfile(
            gene_id=gene_id,
            expression_data=expression_data,
            tissues=list(tissues),
            conditions=list(conditions),
        )

        if values:
            profile.min_value = min(values)
            profile.max_value = max(values)
            profile.mean_value = sum(values) / len(values)

        return profile

    def find_coexpressed_genes(
        self,
        gene_id: str,
        tissue: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Find genes with similar expression patterns.

        Note: This is a simplified version that finds genes
        expressed in the same tissues/conditions.

        Args:
            gene_id: Gene identifier
            tissue: Filter by tissue
            limit: Maximum results

        Returns:
            List of potentially coexpressed genes
        """
        # Get expression profile of query gene
        profile = self.get_expression_profile(gene_id)

        if not profile.tissues:
            return []

        # Search for genes expressed in the same tissues
        coexpressed = []
        for t in profile.tissues[:3]:  # Use first 3 tissues
            if tissue and t != tissue:
                continue

            # Search genes by keyword matching tissue
            results = self.search_by_keyword(t, facet_type="Gene", limit=limit)
            for r in results:
                if r.primary_id != gene_id:
                    coexpressed.append(
                        {
                            "gene_id": r.primary_id,
                            "name": r.name,
                            "shared_tissue": t,
                        }
                    )

        # Deduplicate
        seen = set()
        unique_coexpressed = []
        for gene in coexpressed:
            if gene["gene_id"] not in seen:
                seen.add(gene["gene_id"])
                unique_coexpressed.append(gene)

        return unique_coexpressed[:limit]

    def analyze_gene_family(
        self,
        gene_id: str,
    ) -> GeneFamilyInfo:
        """
        Analyze gene family membership.

        Args:
            gene_id: Gene identifier

        Returns:
            GeneFamilyInfo object
        """
        families = self.get_gene_family(gene_id)

        if not families:
            return GeneFamilyInfo(family_id="", description="No family found")

        # Use first family if multiple
        family = families[0]
        organisms = list(set(m.get("organism", "") for m in family.get("members", [])))

        return GeneFamilyInfo(
            family_id=family.get("family_id", ""),
            description=family.get("description"),
            member_count=len(family.get("members", [])),
            members=family.get("members", []),
            organisms=organisms,
        )

    def get_pathway_genes(
        self,
        pathway_id: str,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get all genes in a pathway.

        Args:
            pathway_id: Pathway identifier
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        logger.debug(f"Getting genes in pathway: {pathway_id}")

        query_xml = f"""<query model="genomic" view="Gene.primaryIdentifier Gene.symbol Gene.name Gene.description Gene.organism.shortName Gene.chromosome.primaryIdentifier Gene.chromosomeLocation.start Gene.chromosomeLocation.end Gene.chromosomeLocation.strand">
  <constraint path="Gene.pathways.identifier" op="=" value="{pathway_id}"/>
</query>"""

        try:
            result = self._execute_query(query_xml, size=limit)
            genes = []
            seen = set()
            for row in result.get("results", []):
                gene_id = row[0]
                if gene_id not in seen:
                    seen.add(gene_id)
                    genes.append(
                        GeneResult(
                            primary_id=gene_id,
                            symbol=row[1],
                            name=row[2],
                            description=row[3],
                            organism=row[4],
                            chromosome=row[5],
                            start=row[6],
                            end=row[7],
                            strand=row[8],
                            source_database="medicmine",
                        )
                    )
            return genes
        except MedicagoQueryError as e:
            logger.warning(f"Error getting pathway genes: {e}")
            return []

    def compare_gene_sets(
        self,
        gene_set1: List[str],
        gene_set2: List[str],
    ) -> Dict[str, Any]:
        """
        Compare two sets of genes.

        Args:
            gene_set1: First list of gene identifiers
            gene_set2: Second list of gene identifiers

        Returns:
            Comparison results
        """
        # Get GO terms for each set
        go_set1: set = set()
        go_set2: set = set()

        for gene_id in gene_set1:
            annotations = self.get_go_annotations(gene_id)
            go_set1.update(go.go_id for go in annotations)

        for gene_id in gene_set2:
            annotations = self.get_go_annotations(gene_id)
            go_set2.update(go.go_id for go in annotations)

        # Get pathways for each set
        pathways_set1: set = set()
        pathways_set2: set = set()

        for gene_id in gene_set1:
            pathways = self.get_gene_pathways(gene_id)
            pathways_set1.update(p.get("pathway_id", "") for p in pathways if p.get("pathway_id"))

        for gene_id in gene_set2:
            pathways = self.get_gene_pathways(gene_id)
            pathways_set2.update(p.get("pathway_id", "") for p in pathways if p.get("pathway_id"))

        # Calculate overlaps
        shared_go = go_set1 & go_set2
        shared_pathways = pathways_set1 & pathways_set2

        return {
            "set1_size": len(gene_set1),
            "set2_size": len(gene_set2),
            "set1_go_terms": len(go_set1),
            "set2_go_terms": len(go_set2),
            "shared_go_terms": list(shared_go),
            "shared_go_count": len(shared_go),
            "set1_pathways": len(pathways_set1),
            "set2_pathways": len(pathways_set2),
            "shared_pathways": list(shared_pathways),
            "shared_pathway_count": len(shared_pathways),
            "jaccard_go": len(shared_go) / len(go_set1 | go_set2) if (go_set1 | go_set2) else 0,
            "jaccard_pathways": (
                len(shared_pathways) / len(pathways_set1 | pathways_set2)
                if (pathways_set1 | pathways_set2)
                else 0
            ),
        }

    def find_conserved_genes(
        self,
        gene_ids: List[str],
        min_species: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find genes that have orthologs in multiple species.

        Args:
            gene_ids: List of Medicago gene identifiers
            min_species: Minimum number of species with orthologs

        Returns:
            List of conserved gene information
        """
        conserved = []

        for gene_id in gene_ids:
            homologs = self.get_homologs(gene_id, homolog_type="ortholog", limit=100)

            # Count species
            species = set()
            for h in homologs:
                if h.homolog_organism:
                    species.add(h.homolog_organism)

            if len(species) >= min_species:
                conserved.append(
                    {
                        "gene_id": gene_id,
                        "ortholog_count": len(homologs),
                        "species_count": len(species),
                        "species": list(species),
                    }
                )

        # Sort by conservation level
        conserved.sort(key=lambda x: x["species_count"], reverse=True)
        return conserved

    # =========================================================================
    # Specialized Medicago/Legume Methods
    # =========================================================================

    def get_genes_by_go_process(
        self,
        process_name: str,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes by a predefined important GO process.

        Args:
            process_name: Name of process (see MEDICAGO_GO_TERMS)
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        go_term = MEDICAGO_GO_TERMS.get(process_name.lower().replace(" ", "_"))
        if not go_term:
            available = ", ".join(MEDICAGO_GO_TERMS.keys())
            logger.warning(f"Unknown process: {process_name}. Available: {available}")
            return []

        return self.get_genes_by_go_term(go_term, limit=limit)

    def get_flavonoid_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in flavonoid/isoflavonoid biosynthesis.

        Flavonoids are important for nodulation signaling in legumes.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        # Search by both flavonoid and isoflavonoid GO terms
        flav_genes = self.get_genes_by_go_term(
            MEDICAGO_GO_TERMS["flavonoid_biosynthesis"], limit=limit
        )
        isoflav_genes = self.get_genes_by_go_term(
            MEDICAGO_GO_TERMS["isoflavonoid_biosynthesis"], limit=limit
        )

        # Combine and deduplicate
        seen = set()
        combined = []
        for gene in flav_genes + isoflav_genes:
            if gene.primary_id not in seen:
                seen.add(gene.primary_id)
                combined.append(gene)

        return combined[:limit]

    def get_root_development_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in root development.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        return self.get_genes_by_go_term(MEDICAGO_GO_TERMS["root_development"], limit=limit)

    def get_stress_response_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in stress response.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        return self.get_genes_by_go_term(MEDICAGO_GO_TERMS["response_to_stress"], limit=limit)

    def get_defense_genes(
        self,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in defense response.

        Args:
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        return self.get_genes_by_go_term(MEDICAGO_GO_TERMS["defense_response"], limit=limit)

    def get_hormone_signaling_genes(
        self,
        hormone: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get genes involved in hormone signaling.

        Args:
            hormone: Specific hormone ("auxin", "cytokinin") or None for general
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        if hormone:
            hormone_lower = hormone.lower()
            if hormone_lower == "auxin":
                return self.get_genes_by_go_term(MEDICAGO_GO_TERMS["auxin_signaling"], limit=limit)
            elif hormone_lower == "cytokinin":
                return self.get_genes_by_go_term(
                    MEDICAGO_GO_TERMS["cytokinin_signaling"], limit=limit
                )

        return self.get_genes_by_go_term(MEDICAGO_GO_TERMS["hormone_signaling"], limit=limit)

    def get_transcription_factors(
        self,
        family: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneResult]:
        """
        Get transcription factor genes.

        Args:
            family: Optional TF family name to filter
            limit: Maximum results

        Returns:
            List of GeneResult objects
        """
        # Search by transcription regulation GO term
        genes = self.get_genes_by_go_term(
            MEDICAGO_GO_TERMS["transcription_regulation"], limit=limit
        )

        if family:
            # Filter by family name in description or symbol
            family_lower = family.lower()
            genes = [
                g
                for g in genes
                if (
                    (g.description and family_lower in g.description.lower())
                    or (g.symbol and family_lower in g.symbol.lower())
                    or (g.name and family_lower in g.name.lower())
                )
            ]

        return genes

    def get_nodulation_pathway_summary(self) -> Dict[str, Any]:
        """
        Get summary of nodulation-related genes and pathways.

        Returns:
            Summary dictionary
        """
        # Get nodulation genes
        nod_genes = self.get_nodulation_genes(limit=200)

        # Get symbiosis genes
        sym_genes = self.get_symbiosis_genes(limit=100)

        # Get nitrogen fixation genes
        nif_genes = self.get_nitrogen_fixation_genes(limit=100)

        # Combine unique genes
        all_gene_ids = set()
        for gene in nod_genes + sym_genes + nif_genes:
            all_gene_ids.add(gene.primary_id)

        # Get GO term summary
        go_summary = self.get_go_term_summary(list(all_gene_ids)[:50])

        return {
            "nodulation_gene_count": len(nod_genes),
            "symbiosis_gene_count": len(sym_genes),
            "nitrogen_fixation_gene_count": len(nif_genes),
            "unique_genes": len(all_gene_ids),
            "go_term_summary": go_summary,
            "top_nodulation_genes": [g.to_dict() for g in nod_genes[:10]],
        }

    def find_synteny_with_species(
        self,
        gene_id: str,
        target_species: str,
    ) -> List[SyntenyBlock]:
        """
        Find syntenic regions with a target species.

        Args:
            gene_id: Medicago gene identifier
            target_species: Target organism (e.g., "G. max", "L. japonicus")

        Returns:
            List of SyntenyBlock objects
        """
        synteny_data = self.get_synteny_blocks(gene_id, target_organism=target_species)

        blocks = []
        for syn in synteny_data:
            block = SyntenyBlock(
                target_chromosome=syn.get("target_chromosome"),
                target_organism=syn.get("target_organism"),
                target_start=syn.get("start"),
                target_end=syn.get("end"),
            )
            blocks.append(block)

        return blocks

    def get_species_comparison_summary(
        self,
        gene_ids: List[str],
        target_organisms: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Get summary of ortholog distribution across species.

        Args:
            gene_ids: List of Medicago gene identifiers
            target_organisms: List of organisms to compare (default: common legumes)

        Returns:
            Comparison summary
        """
        if target_organisms is None:
            target_organisms = ["A. thaliana", "G. max", "L. japonicus", "P. vulgaris"]

        species_counts: Dict[str, int] = defaultdict(int)
        gene_species_map: Dict[str, List[str]] = {}

        for gene_id in gene_ids:
            homologs = self.get_homologs(gene_id, homolog_type="ortholog", limit=100)
            gene_species_map[gene_id] = []

            for h in homologs:
                if h.homolog_organism:
                    species_counts[h.homolog_organism] += 1
                    if h.homolog_organism not in gene_species_map[gene_id]:
                        gene_species_map[gene_id].append(h.homolog_organism)

        # Calculate conservation rates
        conservation = {}
        for org in target_organisms:
            genes_with_ortholog = sum(
                1 for species_list in gene_species_map.values() if org in species_list
            )
            conservation[org] = {
                "ortholog_count": species_counts.get(org, 0),
                "genes_with_ortholog": genes_with_ortholog,
                "conservation_rate": genes_with_ortholog / len(gene_ids) if gene_ids else 0,
            }

        return {
            "total_genes": len(gene_ids),
            "target_organisms": target_organisms,
            "species_ortholog_counts": dict(species_counts),
            "conservation_by_species": conservation,
        }

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("Closed MedicagoMine client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# Convenience functions for quick access


def get_medicago_client(**kwargs) -> MedicagoClient:
    """
    Get a pre-configured MedicagoMine client.

    Returns:
        MedicagoClient instance configured for MedicMine
    """
    return MedicagoClient(**kwargs)


def get_medicmine_client(**kwargs) -> MedicagoClient:
    """
    Alias for get_medicago_client.

    Returns:
        MedicagoClient instance configured for MedicMine
    """
    return MedicagoClient(**kwargs)


def search_nodulation_genes(
    keyword: Optional[str] = None,
    limit: int = 100,
    **client_kwargs,
) -> List[GeneResult]:
    """
    Convenience function to search nodulation-related genes.

    Args:
        keyword: Optional additional keyword filter
        limit: Maximum results
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        List of GeneResult objects
    """
    with MedicagoClient(**client_kwargs) as client:
        genes = client.get_nodulation_genes(limit=limit)

        if keyword:
            keyword_lower = keyword.lower()
            genes = [
                g
                for g in genes
                if (
                    (g.description and keyword_lower in g.description.lower())
                    or (g.name and keyword_lower in g.name.lower())
                    or (g.symbol and keyword_lower in g.symbol.lower())
                )
            ]

        return genes


def search_legume_orthologs(
    gene_id: str,
    **client_kwargs,
) -> Dict[str, List[HomologResult]]:
    """
    Convenience function to find orthologs across legume species.

    Args:
        gene_id: Medicago gene identifier
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Dict mapping species to list of orthologs
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.find_legume_orthologs(gene_id)


def export_gene_set(
    gene_ids: List[str],
    format: str = "tsv",
    output_file: Optional[str] = None,
    **client_kwargs,
) -> str:
    """
    Convenience function to export genes in various formats.

    Args:
        gene_ids: List of gene identifiers
        format: Output format ("tsv", "json", "gff3", "fasta", "gaf")
        output_file: Optional file path to write output
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Formatted string
    """
    with MedicagoClient(**client_kwargs) as client:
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

        if output_file:
            with open(output_file, "w") as f:
                f.write(content)

        return content


def get_gene_with_full_annotations(
    gene_id: str,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Convenience function to get complete gene information.

    Args:
        gene_id: Gene identifier
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Complete gene information dictionary
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.get_gene_summary(gene_id)


def compare_medicago_genes(
    gene_id1: str,
    gene_id2: str,
    **client_kwargs,
) -> Dict[str, Any]:
    """
    Convenience function to compare two genes.

    Args:
        gene_id1: First gene identifier
        gene_id2: Second gene identifier
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Comparison results
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.compare_genes(gene_id1, gene_id2)


def get_genes_in_region(
    chromosome: str,
    start: int,
    end: int,
    **client_kwargs,
) -> RegionFeatures:
    """
    Convenience function to get all features in a genomic region.

    Args:
        chromosome: Chromosome identifier
        start: Start position
        end: End position
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        RegionFeatures object
    """
    with MedicagoClient(**client_kwargs) as client:
        genes = client.get_chromosome_genes(chromosome, start, end)
        qtls = client.get_qtls_by_region(chromosome, start, end)
        markers = client.search_genetic_markers(chromosome=chromosome)
        markers = [m for m in markers if m.get("start") and start <= m["start"] <= end]

        region_mb = (end - start + 1) / 1_000_000
        gene_density = len(genes) / region_mb if region_mb > 0 else 0

        return RegionFeatures(
            chromosome=chromosome,
            start=start,
            end=end,
            genes=genes,
            qtls=qtls,
            markers=markers,
            gene_density=round(gene_density, 2),
        )


def batch_get_homologs(
    gene_ids: List[str],
    target_organism: Optional[str] = None,
    **client_kwargs,
) -> Dict[str, List[HomologResult]]:
    """
    Convenience function to get homologs for multiple genes.

    Args:
        gene_ids: List of gene identifiers
        target_organism: Optional target organism filter
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Dict mapping gene_id to list of HomologResult
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.get_homologs_batch(gene_ids, target_organism=target_organism)


def get_nodulation_pathway_genes(**client_kwargs) -> Dict[str, Any]:
    """
    Convenience function to get nodulation pathway summary.

    Args:
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Nodulation pathway summary
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.get_nodulation_pathway_summary()


def find_genes_by_domain(
    domain_id: str,
    limit: int = 100,
    **client_kwargs,
) -> List[GeneResult]:
    """
    Convenience function to find genes by protein domain.

    Args:
        domain_id: InterPro domain identifier
        limit: Maximum results
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        List of GeneResult objects
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.search_by_protein_domain(domain_id, limit=limit)


def get_database_info(**client_kwargs) -> Dict[str, Any]:
    """
    Convenience function to get database statistics.

    Args:
        **client_kwargs: Arguments to pass to MedicagoClient

    Returns:
        Database statistics
    """
    with MedicagoClient(**client_kwargs) as client:
        return client.get_database_statistics()


# Example usage
if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("Testing MedicagoMine Client...")
    with get_medicago_client() as client:
        # List organisms
        print("\nOrganisms in MedicMine:")
        try:
            organisms = client.list_organisms()
            for org in organisms[:5]:
                print(f"  {org['short_name']}: {org['name']}")
        except Exception as e:
            print(f"  Error listing organisms: {e}")

        # Search by keyword
        print("\nSearching for 'nodulation'...")
        try:
            results = client.search_by_keyword("nodulation", limit=5)
            for r in results:
                desc = r.description[:60] if r.description else "No description"
                print(f"  {r.primary_id}: {desc}...")
        except Exception as e:
            print(f"  Error searching: {e}")

        # Search genes
        print("\nSearching genes for 'NIN'...")
        try:
            genes = client.search_genes("NIN", limit=5)
            for gene in genes:
                print(f"  {gene.primary_id}: {gene.symbol} - {gene.name}")
        except Exception as e:
            print(f"  Error searching genes: {e}")

        # Get gene with annotations
        if genes:
            gene_id = genes[0].primary_id
            print(f"\nGetting details for {gene_id}...")
            try:
                gene = client.get_gene(gene_id, include_annotations=True)
                if gene:
                    print(f"  Symbol: {gene.symbol}")
                    desc = gene.description[:100] if gene.description else "None"
                    print(f"  Description: {desc}...")
                    print(f"  GO annotations: {len(gene.go_annotations)}")

                    # Get homologs
                    print(f"\nGetting homologs for {gene_id}...")
                    homologs = client.get_homologs(gene_id, limit=5)
                    print(f"  Found {len(homologs)} homologs")
                    for h in homologs[:3]:
                        print(f"    {h.homolog_id} ({h.homolog_organism}) - {h.homolog_type}")
            except Exception as e:
                print(f"  Error: {e}")
