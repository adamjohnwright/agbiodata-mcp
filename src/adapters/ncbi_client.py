"""
NCBI E-utilities Client for biological database queries.

This module provides a working client for querying NCBI databases through
the E-utilities REST API.

Supported features:
- Search for genes by name/symbol in the Gene database
- Get gene information (description, GO terms, orthologs)
- Search for protein sequences
- Get taxonomy information for organisms

API Documentation: https://www.ncbi.nlm.nih.gov/books/NBK25499/

Features:
- Rate limiting (3 req/sec without API key, 10 req/sec with key)
- Support for NCBI_API_KEY environment variable
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Proper XML parsing of NCBI responses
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
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================

NCBI_BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Tool and email are required by NCBI E-utilities usage policy
DEFAULT_TOOL_NAME = "AgBioData-MCP-NCBIClient"
DEFAULT_EMAIL = "agbiodata-mcp@example.com"

# Rate limits
RATE_LIMIT_NO_KEY = 3.0  # requests per second without API key
RATE_LIMIT_WITH_KEY = 10.0  # requests per second with API key

# NCBI databases for plant research
PLANT_DATABASES = {
    "gene": "NCBI Gene - Gene records with nomenclature, map location, gene products",
    "protein": "NCBI Protein - Protein sequences from various sources",
    "nuccore": "NCBI Nucleotide - Nucleotide sequences",
    "nucest": "NCBI EST - Expressed Sequence Tags",
    "nucgss": "NCBI GSS - Genome Survey Sequences",
    "taxonomy": "NCBI Taxonomy - Organism classification",
    "snp": "dbSNP - Single Nucleotide Polymorphisms",
    "pubmed": "PubMed - Biomedical literature",
    "pmc": "PubMed Central - Full-text articles",
    "biosample": "BioSample - Sample metadata",
    "bioproject": "BioProject - Research project data",
    "sra": "SRA - Sequence Read Archive",
    "assembly": "Assembly - Genome assemblies",
    "genome": "Genome - Complete genome records",
}

# Important plant taxon IDs
PLANT_TAXON_IDS = {
    "arabidopsis": "3702",
    "rice": "4530",
    "maize": "4577",
    "wheat": "4565",
    "barley": "4513",
    "soybean": "3847",
    "tomato": "4081",
    "potato": "4113",
    "sorghum": "4558",
    "brachypodium": "15368",
    "grape": "29760",
    "poplar": "3694",
    "cotton": "3635",
    "cassava": "3983",
    "sunflower": "4232",
    "common_bean": "3885",
    "chickpea": "3827",
    "lentil": "3864",
    "pea": "3888",
    "alfalfa": "3879",
    "medicago": "3880",
    "lotus": "34305",
    "strawberry": "3747",
    "apple": "3750",
    "peach": "3760",
    "pepper": "4072",
    "cucumber": "3659",
    "melon": "3656",
    "lettuce": "4236",
    "spinach": "3562",
    "carrot": "4039",
}

# Gene types in NCBI
GENE_TYPES = {
    "protein-coding": "Protein-coding gene",
    "pseudo": "Pseudogene",
    "ncRNA": "Non-coding RNA",
    "rRNA": "Ribosomal RNA",
    "tRNA": "Transfer RNA",
    "snRNA": "Small nuclear RNA",
    "snoRNA": "Small nucleolar RNA",
    "miRNA": "MicroRNA",
    "scRNA": "Small cytoplasmic RNA",
    "other": "Other RNA",
    "unknown": "Unknown type",
}

# GO evidence codes
GO_EVIDENCE_CODES = {
    "EXP": "Inferred from Experiment",
    "IDA": "Inferred from Direct Assay",
    "IPI": "Inferred from Physical Interaction",
    "IMP": "Inferred from Mutant Phenotype",
    "IGI": "Inferred from Genetic Interaction",
    "IEP": "Inferred from Expression Pattern",
    "ISS": "Inferred from Sequence/Structural Similarity",
    "ISO": "Inferred from Sequence Orthology",
    "ISA": "Inferred from Sequence Alignment",
    "ISM": "Inferred from Sequence Model",
    "IGC": "Inferred from Genomic Context",
    "IBA": "Inferred from Biological Ancestor",
    "IBD": "Inferred from Biological Descendant",
    "IKR": "Inferred from Key Residues",
    "IRD": "Inferred from Rapid Divergence",
    "RCA": "Inferred from Reviewed Computational Analysis",
    "TAS": "Traceable Author Statement",
    "NAS": "Non-traceable Author Statement",
    "IC": "Inferred by Curator",
    "ND": "No biological Data available",
    "IEA": "Inferred from Electronic Annotation",
}

# SNP functional classes
SNP_FUNCTIONAL_CLASSES = {
    "missense": "Missense variant - amino acid change",
    "nonsense": "Nonsense variant - creates stop codon",
    "frameshift": "Frameshift variant",
    "splice-3": "Splice acceptor variant",
    "splice-5": "Splice donor variant",
    "coding-synonymous": "Synonymous coding variant",
    "intron": "Intronic variant",
    "utr-3": "3' UTR variant",
    "utr-5": "5' UTR variant",
    "upstream": "Upstream variant",
    "downstream": "Downstream variant",
    "intergenic": "Intergenic variant",
}

# Publication types
PUBLICATION_TYPES = {
    "Journal Article": "Published in peer-reviewed journal",
    "Review": "Review article",
    "Comparative Study": "Comparative study",
    "Research Support": "Research supported by grants",
    "Case Reports": "Case report",
    "Clinical Trial": "Clinical trial",
    "Meta-Analysis": "Meta-analysis",
    "Systematic Review": "Systematic review",
}


@dataclass
class NCBIConfig:
    """Configuration for NCBI E-utilities client."""

    api_key: Optional[str] = None
    tool: str = DEFAULT_TOOL_NAME
    email: str = DEFAULT_EMAIL
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5

    def __post_init__(self):
        # Check for API key in environment if not provided
        if self.api_key is None:
            self.api_key = os.environ.get("NCBI_API_KEY")

    @property
    def rate_limit(self) -> float:
        """Get rate limit based on whether API key is present."""
        return RATE_LIMIT_WITH_KEY if self.api_key else RATE_LIMIT_NO_KEY


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class GOTerm:
    """Gene Ontology term associated with a gene."""

    go_id: str
    term: str
    category: Optional[str] = None  # Function, Process, Component
    evidence: Optional[str] = None
    pmid: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term": self.term,
            "category": self.category,
            "evidence": self.evidence,
            "pmid": self.pmid,
        }


@dataclass
class Ortholog:
    """Ortholog relationship from NCBI Gene."""

    gene_id: str
    symbol: str
    organism: str
    taxon_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "organism": self.organism,
            "taxon_id": self.taxon_id,
        }


@dataclass
class GeneInfo:
    """Gene information from NCBI Gene database."""

    gene_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    description: Optional[str] = None
    summary: Optional[str] = None
    organism: Optional[str] = None
    taxon_id: Optional[str] = None
    chromosome: Optional[str] = None
    map_location: Optional[str] = None
    gene_type: Optional[str] = None
    aliases: List[str] = field(default_factory=list)
    go_terms: List[GOTerm] = field(default_factory=list)
    orthologs: List[Ortholog] = field(default_factory=list)
    other_designations: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "name": self.name,
            "description": self.description,
            "summary": self.summary,
            "organism": self.organism,
            "taxon_id": self.taxon_id,
            "chromosome": self.chromosome,
            "map_location": self.map_location,
            "gene_type": self.gene_type,
            "aliases": self.aliases,
            "go_terms": [go.to_dict() for go in self.go_terms],
            "orthologs": [orth.to_dict() for orth in self.orthologs],
            "other_designations": self.other_designations,
        }


@dataclass
class GeneSearchResult:
    """Search result from NCBI Gene database."""

    gene_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    organism: Optional[str] = None
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "name": self.name,
            "organism": self.organism,
            "description": self.description,
        }


@dataclass
class ProteinInfo:
    """Protein information from NCBI Protein database."""

    accession: str
    gi: Optional[str] = None
    title: Optional[str] = None
    organism: Optional[str] = None
    taxon_id: Optional[str] = None
    length: Optional[int] = None
    sequence: Optional[str] = None
    create_date: Optional[str] = None
    update_date: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "gi": self.gi,
            "title": self.title,
            "organism": self.organism,
            "taxon_id": self.taxon_id,
            "length": self.length,
            "sequence": self.sequence,
            "create_date": self.create_date,
            "update_date": self.update_date,
        }


@dataclass
class TaxonomyInfo:
    """Taxonomy information from NCBI Taxonomy database."""

    taxon_id: str
    scientific_name: str
    common_name: Optional[str] = None
    rank: Optional[str] = None
    division: Optional[str] = None
    genetic_code: Optional[str] = None
    mito_genetic_code: Optional[str] = None
    lineage: List[str] = field(default_factory=list)
    parent_taxon_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "taxon_id": self.taxon_id,
            "scientific_name": self.scientific_name,
            "common_name": self.common_name,
            "rank": self.rank,
            "division": self.division,
            "genetic_code": self.genetic_code,
            "mito_genetic_code": self.mito_genetic_code,
            "lineage": self.lineage,
            "parent_taxon_id": self.parent_taxon_id,
        }


@dataclass
class NucleotideInfo:
    """Nucleotide sequence information from NCBI."""

    accession: str
    gi: Optional[str] = None
    title: Optional[str] = None
    organism: Optional[str] = None
    taxon_id: Optional[str] = None
    length: Optional[int] = None
    mol_type: Optional[str] = None
    sequence: Optional[str] = None
    create_date: Optional[str] = None
    update_date: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "gi": self.gi,
            "title": self.title,
            "organism": self.organism,
            "taxon_id": self.taxon_id,
            "length": self.length,
            "mol_type": self.mol_type,
            "sequence": self.sequence,
            "create_date": self.create_date,
            "update_date": self.update_date,
        }


@dataclass
class SNPInfo:
    """SNP information from dbSNP."""

    rs_id: str
    chromosome: Optional[str] = None
    position: Optional[int] = None
    alleles: Optional[str] = None
    ref_allele: Optional[str] = None
    alt_allele: Optional[str] = None
    minor_allele: Optional[str] = None
    minor_allele_freq: Optional[float] = None
    gene_id: Optional[str] = None
    gene_symbol: Optional[str] = None
    clinical_significance: Optional[str] = None
    organism: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "rs_id": self.rs_id,
            "chromosome": self.chromosome,
            "position": self.position,
            "alleles": self.alleles,
            "ref_allele": self.ref_allele,
            "alt_allele": self.alt_allele,
            "minor_allele": self.minor_allele,
            "minor_allele_freq": self.minor_allele_freq,
            "gene_id": self.gene_id,
            "gene_symbol": self.gene_symbol,
            "clinical_significance": self.clinical_significance,
            "organism": self.organism,
        }


@dataclass
class PubMedArticle:
    """PubMed article information."""

    pmid: str
    title: Optional[str] = None
    abstract: Optional[str] = None
    authors: List[str] = field(default_factory=list)
    journal: Optional[str] = None
    year: Optional[int] = None
    doi: Optional[str] = None
    pmc_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pmid": self.pmid,
            "title": self.title,
            "abstract": self.abstract,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "doi": self.doi,
            "pmc_id": self.pmc_id,
        }


@dataclass
class HomologeneGroup:
    """Homologene group information."""

    hid: str
    title: Optional[str] = None
    genes: List[Dict[str, Any]] = field(default_factory=list)
    taxon_ids: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "hid": self.hid,
            "title": self.title,
            "genes": self.genes,
            "taxon_ids": self.taxon_ids,
        }


@dataclass
class LinkResult:
    """Result from ELink cross-database linking."""

    source_db: str
    source_id: str
    target_db: str
    target_ids: List[str] = field(default_factory=list)
    link_name: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_db": self.source_db,
            "source_id": self.source_id,
            "target_db": self.target_db,
            "target_ids": self.target_ids,
            "link_name": self.link_name,
        }


@dataclass
class GeneExpressionProfile:
    """Gene expression data from GEO."""

    gene_id: str
    dataset_id: Optional[str] = None
    sample_id: Optional[str] = None
    value: Optional[float] = None
    tissue: Optional[str] = None
    condition: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "dataset_id": self.dataset_id,
            "sample_id": self.sample_id,
            "value": self.value,
            "tissue": self.tissue,
            "condition": self.condition,
        }


@dataclass
class AssemblyInfo:
    """Genome assembly information."""

    assembly_accession: str
    name: Optional[str] = None
    organism: Optional[str] = None
    taxon_id: Optional[str] = None
    status: Optional[str] = None
    coverage: Optional[str] = None
    scaffold_count: Optional[int] = None
    contig_count: Optional[int] = None
    total_length: Optional[int] = None
    submitter: Optional[str] = None
    submission_date: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "assembly_accession": self.assembly_accession,
            "name": self.name,
            "organism": self.organism,
            "taxon_id": self.taxon_id,
            "status": self.status,
            "coverage": self.coverage,
            "scaffold_count": self.scaffold_count,
            "contig_count": self.contig_count,
            "total_length": self.total_length,
            "submitter": self.submitter,
            "submission_date": self.submission_date,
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
    proteins: List[ProteinInfo]
    snps: List[SNPInfo]
    publications: List[PubMedArticle]
    expression_data: List[GeneExpressionProfile]
    go_summary: Dict[str, List[str]]
    ortholog_summary: Dict[str, int]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene": self.gene.to_dict(),
            "proteins": [p.to_dict() for p in self.proteins],
            "snps": [s.to_dict() for s in self.snps],
            "publications": [p.to_dict() for p in self.publications],
            "expression_data": [e.to_dict() for e in self.expression_data],
            "go_summary": self.go_summary,
            "ortholog_summary": self.ortholog_summary,
        }


@dataclass
class OrganismProfile:
    """Comprehensive profile of an organism."""

    taxonomy: TaxonomyInfo
    gene_count: int
    protein_count: int
    assembly_count: int
    assemblies: List[AssemblyInfo]
    publication_count: int

    def to_dict(self) -> Dict[str, Any]:
        return {
            "taxonomy": self.taxonomy.to_dict(),
            "gene_count": self.gene_count,
            "protein_count": self.protein_count,
            "assembly_count": self.assembly_count,
            "assemblies": [a.to_dict() for a in self.assemblies],
            "publication_count": self.publication_count,
        }


@dataclass
class GOAnalysis:
    """GO term analysis results."""

    gene_ids: List[str]
    total_genes: int
    biological_process: Dict[str, int]
    molecular_function: Dict[str, int]
    cellular_component: Dict[str, int]
    top_terms: List[Dict[str, Any]]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_ids": self.gene_ids,
            "total_genes": self.total_genes,
            "biological_process": self.biological_process,
            "molecular_function": self.molecular_function,
            "cellular_component": self.cellular_component,
            "top_terms": self.top_terms,
        }


@dataclass
class CrossReference:
    """Cross-reference between databases."""

    source_db: str
    source_id: str
    target_db: str
    target_id: str
    relationship: str

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_db": self.source_db,
            "source_id": self.source_id,
            "target_db": self.target_db,
            "target_id": self.target_id,
            "relationship": self.relationship,
        }


# =============================================================================
# Exceptions
# =============================================================================


class NCBIError(Exception):
    """Base exception for NCBI client errors."""

    pass


class NCBIConnectionError(NCBIError):
    """Connection error to NCBI servers."""

    pass


class NCBIQueryError(NCBIError):
    """Query execution error."""

    pass


class NCBIRateLimitError(NCBIError):
    """Rate limit exceeded."""

    pass


class NCBIParseError(NCBIError):
    """Error parsing NCBI response."""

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
        import json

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


# =============================================================================
# NCBI E-utilities Client
# =============================================================================


class NCBIClient:
    """
    NCBI E-utilities REST API client.

    Provides access to NCBI databases including Gene, Protein, and Taxonomy.

    Features:
    - Rate limiting (3 req/sec without API key, 10 req/sec with key)
    - Support for NCBI_API_KEY environment variable
    - Response caching with configurable TTL
    - Automatic retries with exponential backoff
    - Proper XML parsing of NCBI responses

    Example usage:
        # Basic usage (will use NCBI_API_KEY env var if set)
        client = NCBIClient()

        # Search for genes
        results = client.search_genes("DREB1", organism="Zea mays")

        # Get gene details
        gene = client.get_gene_info("542374")

        # Get taxonomy information
        taxonomy = client.get_taxonomy_info("4577")  # Zea mays
    """

    def __init__(
        self,
        config: Optional[NCBIConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize NCBI E-utilities client.

        Args:
            config: Optional custom configuration (uses defaults if not provided)
            enable_cache: Whether to enable response caching
        """
        self.config = config or NCBIConfig()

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
                "User-Agent": f"{self.config.tool}/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(
            f"Initialized NCBI client (API key: {'set' if self.config.api_key else 'not set'}, "
            f"rate limit: {self.config.rate_limit} req/sec)"
        )

    def _build_params(self, **kwargs) -> Dict[str, str]:
        """Build request parameters with required fields."""
        params = {
            "tool": self.config.tool,
            "email": self.config.email,
        }
        if self.config.api_key:
            params["api_key"] = self.config.api_key

        # Add additional parameters
        for key, value in kwargs.items():
            if value is not None:
                params[key] = str(value)

        return params

    def _make_request(
        self,
        endpoint: str,
        params: Dict[str, str],
        method: str = "GET",
        parse_xml: bool = True,
    ) -> Union[ET.Element, str]:
        """
        Make an HTTP request to NCBI E-utilities.

        Args:
            endpoint: E-utility endpoint (e.g., "esearch.fcgi")
            params: Query parameters
            method: HTTP method
            parse_xml: Whether to parse response as XML

        Returns:
            Parsed XML Element or raw text response

        Raises:
            NCBIConnectionError: On connection failure
            NCBIQueryError: On query error
            NCBIParseError: On XML parsing error
        """
        url = f"{NCBI_BASE_URL}/{endpoint}"

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache.make_key(url, params)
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

            # Parse response
            if parse_xml:
                try:
                    # S314: expat>=2.4.1 blocks entity expansion; no external entities.
                    root = ET.fromstring(response.content)  # noqa: S314
                except ET.ParseError as e:
                    logger.error(f"XML parse error for {url}: {e}")
                    raise NCBIParseError(f"Failed to parse XML response: {e}")

                # Check for NCBI error messages in XML
                error_elem = root.find(".//ERROR")
                if error_elem is not None and error_elem.text:
                    raise NCBIQueryError(f"NCBI error: {error_elem.text}")

                result = root
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise NCBIConnectionError(f"Failed to connect to NCBI: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise NCBIConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            if e.response.status_code == 429:
                raise NCBIRateLimitError("NCBI rate limit exceeded")
            raise NCBIQueryError(f"HTTP error: {e}")

    # =========================================================================
    # EInfo - Database information
    # =========================================================================

    def get_database_info(self, db: str) -> Dict[str, Any]:
        """
        Get information about an NCBI database.

        Args:
            db: Database name (e.g., "gene", "protein", "taxonomy")

        Returns:
            Dict with database statistics and field information
        """
        params = self._build_params(db=db)
        root = self._make_request("einfo.fcgi", params)

        info = {
            "db_name": db,
            "count": None,
            "last_update": None,
            "fields": [],
            "links": [],
        }

        db_info = root.find(".//DbInfo")
        if db_info is not None:
            count = db_info.find("Count")
            if count is not None:
                info["count"] = int(count.text) if count.text else None

            last_update = db_info.find("LastUpdate")
            if last_update is not None:
                info["last_update"] = last_update.text

            # Get field list
            for field_elem in db_info.findall(".//Field"):
                name = field_elem.find("Name")
                desc = field_elem.find("FullName")
                if name is not None:
                    info["fields"].append(
                        {
                            "name": name.text,
                            "description": desc.text if desc is not None else None,
                        }
                    )

        return info

    def list_databases(self) -> List[str]:
        """
        List all available NCBI databases.

        Returns:
            List of database names
        """
        params = self._build_params()
        root = self._make_request("einfo.fcgi", params)

        databases = []
        for db_elem in root.findall(".//DbName"):
            if db_elem.text:
                databases.append(db_elem.text)

        return databases

    # =========================================================================
    # ESearch - Search databases
    # =========================================================================

    def _esearch(
        self,
        db: str,
        term: str,
        retmax: int = 20,
        retstart: int = 0,
        sort: Optional[str] = None,
        datetype: Optional[str] = None,
        reldate: Optional[int] = None,
        mindate: Optional[str] = None,
        maxdate: Optional[str] = None,
    ) -> Tuple[List[str], int]:
        """
        Perform an ESearch query.

        Args:
            db: Database to search
            term: Search term
            retmax: Maximum number of IDs to return
            retstart: Starting index
            sort: Sort order (database-specific)
            datetype: Date type for date filters
            reldate: Number of days for relative date filter
            mindate: Minimum date (YYYY/MM/DD)
            maxdate: Maximum date (YYYY/MM/DD)

        Returns:
            Tuple of (list of IDs, total count)
        """
        params = self._build_params(
            db=db,
            term=term,
            retmax=retmax,
            retstart=retstart,
            sort=sort,
            datetype=datetype,
            reldate=reldate,
            mindate=mindate,
            maxdate=maxdate,
        )

        root = self._make_request("esearch.fcgi", params)

        # Extract IDs
        id_list = []
        for id_elem in root.findall(".//Id"):
            if id_elem.text:
                id_list.append(id_elem.text)

        # Extract count
        count_elem = root.find(".//Count")
        count = int(count_elem.text) if count_elem is not None and count_elem.text else 0

        return id_list, count

    # =========================================================================
    # Gene Database Functions
    # =========================================================================

    def search_genes(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 20,
        offset: int = 0,
    ) -> List[GeneSearchResult]:
        """
        Search for genes by name, symbol, or keyword.

        Args:
            query: Search query (gene name, symbol, or keyword)
            organism: Optional organism filter (scientific name or common name)
            limit: Maximum number of results
            offset: Starting offset for pagination

        Returns:
            List of GeneSearchResult objects
        """
        # Build search term
        if organism:
            term = f"({query}) AND {organism}[Organism]"
        else:
            term = query

        logger.debug(f"Searching genes: {term}")

        # Search for gene IDs
        gene_ids, total = self._esearch(
            db="gene",
            term=term,
            retmax=limit,
            retstart=offset,
        )

        if not gene_ids:
            return []

        # Get summaries for found genes
        return self._get_gene_summaries(gene_ids)

    def _get_gene_summaries(self, gene_ids: List[str]) -> List[GeneSearchResult]:
        """Get summary information for a list of gene IDs."""
        if not gene_ids:
            return []

        params = self._build_params(
            db="gene",
            id=",".join(gene_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []
        for doc_sum in root.findall(".//DocumentSummary"):
            uid = doc_sum.get("uid", "")

            # Extract fields
            symbol = None
            name = None
            organism = None
            description = None

            for item in doc_sum:
                if item.tag == "Name":
                    symbol = item.text
                elif item.tag == "Description":
                    name = item.text
                elif item.tag == "Organism":
                    org_elem = item.find("ScientificName")
                    organism = org_elem.text if org_elem is not None else item.text
                elif item.tag == "OtherDesignations":
                    description = item.text

            results.append(
                GeneSearchResult(
                    gene_id=uid,
                    symbol=symbol,
                    name=name,
                    organism=organism,
                    description=description,
                )
            )

        return results

    def get_gene_info(
        self,
        gene_id: str,
        include_go: bool = True,
        include_orthologs: bool = True,
    ) -> Optional[GeneInfo]:
        """
        Get detailed information for a gene.

        Args:
            gene_id: NCBI Gene ID
            include_go: Whether to fetch GO term annotations
            include_orthologs: Whether to fetch ortholog information

        Returns:
            GeneInfo object or None if not found
        """
        logger.debug(f"Fetching gene info for: {gene_id}")

        params = self._build_params(
            db="gene",
            id=gene_id,
            retmode="xml",
        )

        root = self._make_request("efetch.fcgi", params)

        # Find the gene entry
        entrezgene = root.find(".//Entrezgene")
        if entrezgene is None:
            return None

        gene_info = GeneInfo(gene_id=gene_id)

        # Basic gene info
        gene_elem = entrezgene.find(".//Gene-ref")
        if gene_elem is not None:
            locus = gene_elem.find("Gene-ref_locus")
            if locus is not None:
                gene_info.symbol = locus.text

            desc = gene_elem.find("Gene-ref_desc")
            if desc is not None:
                gene_info.name = desc.text

            # Aliases
            syn_elem = gene_elem.find("Gene-ref_syn")
            if syn_elem is not None:
                for syn in syn_elem.findall("Gene-ref_syn_E"):
                    if syn.text:
                        gene_info.aliases.append(syn.text)

            # Map location
            maploc = gene_elem.find("Gene-ref_maploc")
            if maploc is not None:
                gene_info.map_location = maploc.text

        # Source organism
        source = entrezgene.find(".//BioSource/BioSource_org/Org-ref")
        if source is not None:
            taxname = source.find("Org-ref_taxname")
            if taxname is not None:
                gene_info.organism = taxname.text

            db_elem = source.find(".//Dbtag/Dbtag_tag/Object-id/Object-id_id")
            if db_elem is not None:
                gene_info.taxon_id = db_elem.text

        # Gene type
        gene_type = entrezgene.find(".//Entrezgene_type")
        if gene_type is not None:
            type_val = gene_type.get("value")
            gene_info.gene_type = type_val

        # Summary (comment)
        for comment in entrezgene.findall(".//Entrezgene_summary"):
            if comment.text:
                gene_info.summary = comment.text
                break

        # Description from prot elem
        prot_elem = entrezgene.find(".//Prot-ref")
        if prot_elem is not None:
            prot_desc = prot_elem.find("Prot-ref_desc")
            if prot_desc is not None:
                gene_info.description = prot_desc.text

        # Chromosome location
        gene_source = entrezgene.find(".//Entrezgene_source/BioSource")
        if gene_source is not None:
            for subtype in gene_source.findall(".//SubSource"):
                subtype_elem = subtype.find("SubSource_subtype")
                name_elem = subtype.find("SubSource_name")
                if subtype_elem is not None and subtype_elem.get("value") == "chromosome":
                    if name_elem is not None:
                        gene_info.chromosome = name_elem.text

        # Other designations
        props = entrezgene.find(".//Entrezgene_properties")
        if props is not None:
            for gene_commentary in props.findall(".//Gene-commentary"):
                label = gene_commentary.find("Gene-commentary_label")
                text = gene_commentary.find("Gene-commentary_text")
                if label is not None and label.text == "Official Full Name":
                    if text is not None and text.text:
                        gene_info.other_designations.append(text.text)

        # GO Terms
        if include_go:
            gene_info.go_terms = self._extract_go_terms(entrezgene)

        # Orthologs
        if include_orthologs:
            gene_info.orthologs = self.get_gene_orthologs(gene_id)

        return gene_info

    def _extract_go_terms(self, entrezgene: ET.Element) -> List[GOTerm]:
        """Extract GO terms from an Entrezgene element."""
        go_terms = []

        # Look for GO annotations in gene commentary
        for commentary in entrezgene.findall(".//Gene-commentary"):
            heading = commentary.find("Gene-commentary_heading")
            if heading is not None and heading.text == "GeneOntology":
                # Process GO term entries
                for go_entry in commentary.findall(".//Gene-commentary"):
                    label = go_entry.find("Gene-commentary_label")
                    if label is None:
                        continue

                    category = label.text  # Function, Process, or Component

                    # Get GO terms under this category
                    for term_entry in go_entry.findall(".//Gene-commentary"):
                        term_text = term_entry.find("Gene-commentary_text")
                        source = term_entry.find(".//Gene-commentary_source")

                        if term_text is not None and term_text.text:
                            go_id = None
                            # Extract GO ID from source
                            if source is not None:
                                for other_source in source.findall(".//Other-source"):
                                    src_elem = other_source.find("Other-source_src/Dbtag")
                                    if src_elem is not None:
                                        db = src_elem.find("Dbtag_db")
                                        if db is not None and db.text == "GO":
                                            tag = src_elem.find("Dbtag_tag/Object-id/Object-id_id")
                                            if tag is not None:
                                                go_id = f"GO:{tag.text}"

                            if go_id:
                                go_terms.append(
                                    GOTerm(
                                        go_id=go_id,
                                        term=term_text.text,
                                        category=category,
                                    )
                                )

        return go_terms

    def get_gene_orthologs(self, gene_id: str) -> List[Ortholog]:
        """
        Get orthologs for a gene from the gene record.

        Orthologs are extracted from the "Orthologs from Annotation Pipeline"
        section of the gene record.

        Args:
            gene_id: NCBI Gene ID

        Returns:
            List of Ortholog objects
        """
        logger.debug(f"Fetching orthologs for gene: {gene_id}")

        # Fetch the gene record
        params = self._build_params(
            db="gene",
            id=gene_id,
            retmode="xml",
        )

        try:
            root = self._make_request("efetch.fcgi", params)
        except NCBIQueryError:
            return []

        orthologs = []
        seen_ids = set()
        seen_ids.add(gene_id)  # Don't include the query gene itself

        # Find the Orthologs section
        for commentary in root.findall(".//Gene-commentary"):
            heading = commentary.find("Gene-commentary_heading")
            if heading is None or "Ortholog" not in (heading.text or ""):
                continue

            # Parse each ortholog entry
            for sub_comment in commentary.findall(".//Gene-commentary_comment/Gene-commentary"):
                for other_source in sub_comment.findall(".//Other-source"):
                    pre_text = other_source.find("Other-source_pre-text")
                    anchor = other_source.find("Other-source_anchor")

                    # Look for gene ID in Dbtag
                    gene_db = other_source.find(".//Dbtag")
                    if gene_db is not None:
                        db_name = gene_db.find("Dbtag_db")
                        obj_id = gene_db.find(".//Object-id_id")

                        if db_name is not None and db_name.text == "GeneID" and obj_id is not None:
                            orth_gene_id = obj_id.text
                            if orth_gene_id and orth_gene_id not in seen_ids:
                                symbol = pre_text.text if pre_text is not None else ""
                                organism = anchor.text if anchor is not None else ""

                                orthologs.append(
                                    Ortholog(
                                        gene_id=orth_gene_id,
                                        symbol=symbol,
                                        organism=organism,
                                        taxon_id=None,  # We could extract this but would need extra parsing
                                    )
                                )
                                seen_ids.add(orth_gene_id)

        # If we found orthologs, get their taxonomy IDs via esummary
        if orthologs:
            orth_ids = [o.gene_id for o in orthologs[:50]]  # Limit to 50
            params = self._build_params(
                db="gene",
                id=",".join(orth_ids),
                retmode="xml",
            )

            try:
                summary_root = self._make_request("esummary.fcgi", params)

                # Build a map of gene_id -> taxon_id
                taxon_map = {}
                for doc_sum in summary_root.findall(".//DocumentSummary"):
                    uid = doc_sum.get("uid", "")
                    organism_elem = doc_sum.find("Organism")
                    if organism_elem is not None:
                        sci_name = organism_elem.find("ScientificName")
                        taxid_elem = organism_elem.find("TaxID")
                        if taxid_elem is not None:
                            taxon_map[uid] = taxid_elem.text
                        # Also update organism name if we have a better one
                        if sci_name is not None:
                            for orth in orthologs:
                                if orth.gene_id == uid:
                                    orth.organism = sci_name.text or orth.organism

                # Update orthologs with taxon IDs
                for orth in orthologs:
                    if orth.gene_id in taxon_map:
                        orth.taxon_id = taxon_map[orth.gene_id]
            except NCBIQueryError:
                pass  # Continue without taxon IDs

        return orthologs

    # =========================================================================
    # Protein Database Functions
    # =========================================================================

    def search_proteins(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 20,
        offset: int = 0,
    ) -> List[ProteinInfo]:
        """
        Search for proteins by keyword or accession.

        Args:
            query: Search query
            organism: Optional organism filter
            limit: Maximum number of results
            offset: Starting offset

        Returns:
            List of ProteinInfo objects
        """
        # Build search term
        if organism:
            term = f"({query}) AND {organism}[Organism]"
        else:
            term = query

        logger.debug(f"Searching proteins: {term}")

        # Search for protein IDs
        protein_ids, total = self._esearch(
            db="protein",
            term=term,
            retmax=limit,
            retstart=offset,
        )

        if not protein_ids:
            return []

        return self._get_protein_summaries(protein_ids)

    def _get_protein_summaries(self, protein_ids: List[str]) -> List[ProteinInfo]:
        """Get summary information for a list of protein IDs."""
        if not protein_ids:
            return []

        params = self._build_params(
            db="protein",
            id=",".join(protein_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []

        # Protein database uses older DocSum/Item format
        for doc_sum in root.findall(".//DocSum"):
            uid = ""
            accession = None
            title = None
            organism = None
            taxon_id = None
            length = None
            create_date = None
            update_date = None

            # Get the ID
            id_elem = doc_sum.find("Id")
            if id_elem is not None:
                uid = id_elem.text or ""

            # Parse Item elements
            for item in doc_sum.findall("Item"):
                name = item.get("Name", "")
                value = item.text

                if name == "Caption":
                    accession = value
                elif name == "Title":
                    title = value
                elif name == "TaxId":
                    taxon_id = value
                elif name == "Length":
                    length = int(value) if value else None
                elif name == "CreateDate":
                    create_date = value
                elif name == "UpdateDate":
                    update_date = value

            # Extract organism from title (format: "protein name [Organism]")
            if title and "[" in title:
                org_match = title[title.rfind("[") + 1 : title.rfind("]")]
                if org_match:
                    organism = org_match

            results.append(
                ProteinInfo(
                    accession=accession or uid,
                    gi=uid,
                    title=title,
                    organism=organism,
                    taxon_id=taxon_id,
                    length=length,
                    create_date=create_date,
                    update_date=update_date,
                )
            )

        return results

    def get_protein_sequence(
        self,
        accession: str,
        format: str = "fasta",
    ) -> Optional[str]:
        """
        Get protein sequence.

        Args:
            accession: Protein accession number
            format: Output format ("fasta" or "genbank")

        Returns:
            Sequence in requested format or None if not found
        """
        rettype = "fasta" if format == "fasta" else "gb"

        params = self._build_params(
            db="protein",
            id=accession,
            rettype=rettype,
            retmode="text",
        )

        try:
            response = self._make_request("efetch.fcgi", params, parse_xml=False)
            return response if response else None
        except NCBIQueryError:
            return None

    # =========================================================================
    # Taxonomy Database Functions
    # =========================================================================

    def search_taxonomy(
        self,
        query: str,
        limit: int = 20,
        offset: int = 0,
    ) -> List[TaxonomyInfo]:
        """
        Search for organisms in the taxonomy database.

        Args:
            query: Search query (scientific name, common name, or taxon ID)
            limit: Maximum number of results
            offset: Starting offset

        Returns:
            List of TaxonomyInfo objects
        """
        logger.debug(f"Searching taxonomy: {query}")

        # Search for taxon IDs
        taxon_ids, total = self._esearch(
            db="taxonomy",
            term=query,
            retmax=limit,
            retstart=offset,
        )

        if not taxon_ids:
            return []

        return self._get_taxonomy_summaries(taxon_ids)

    def _get_taxonomy_summaries(self, taxon_ids: List[str]) -> List[TaxonomyInfo]:
        """Get summary information for a list of taxon IDs."""
        if not taxon_ids:
            return []

        params = self._build_params(
            db="taxonomy",
            id=",".join(taxon_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []

        # Taxonomy database uses older DocSum/Item format
        for doc_sum in root.findall(".//DocSum"):
            uid = ""
            scientific_name = ""
            common_name = None
            rank = None
            division = None

            # Get the ID
            id_elem = doc_sum.find("Id")
            if id_elem is not None:
                uid = id_elem.text or ""

            # Parse Item elements
            for item in doc_sum.findall("Item"):
                name = item.get("Name", "")
                value = item.text

                if name == "ScientificName":
                    scientific_name = value or ""
                elif name == "CommonName":
                    common_name = value
                elif name == "Rank":
                    rank = value
                elif name == "Division":
                    division = value

            results.append(
                TaxonomyInfo(
                    taxon_id=uid,
                    scientific_name=scientific_name,
                    common_name=common_name,
                    rank=rank,
                    division=division,
                )
            )

        return results

    def get_taxonomy_info(self, taxon_id: str) -> Optional[TaxonomyInfo]:
        """
        Get detailed taxonomy information for a taxon.

        Args:
            taxon_id: NCBI Taxonomy ID

        Returns:
            TaxonomyInfo object or None if not found
        """
        logger.debug(f"Fetching taxonomy info for: {taxon_id}")

        params = self._build_params(
            db="taxonomy",
            id=taxon_id,
            retmode="xml",
        )

        root = self._make_request("efetch.fcgi", params)

        taxon = root.find(".//Taxon")
        if taxon is None:
            return None

        tax_info = TaxonomyInfo(
            taxon_id=taxon_id,
            scientific_name="",
        )

        # Basic info
        sci_name = taxon.find("ScientificName")
        if sci_name is not None:
            tax_info.scientific_name = sci_name.text or ""

        other_names = taxon.find("OtherNames")
        if other_names is not None:
            common = other_names.find("GenbankCommonName")
            if common is not None:
                tax_info.common_name = common.text
            if tax_info.common_name is None:
                common = other_names.find("CommonName")
                if common is not None:
                    tax_info.common_name = common.text

        rank = taxon.find("Rank")
        if rank is not None:
            tax_info.rank = rank.text

        division = taxon.find("Division")
        if division is not None:
            tax_info.division = division.text

        parent = taxon.find("ParentTaxId")
        if parent is not None:
            tax_info.parent_taxon_id = parent.text

        # Genetic codes
        genetic_code = taxon.find("GeneticCode/GCId")
        if genetic_code is not None:
            tax_info.genetic_code = genetic_code.text

        mito_code = taxon.find("MitoGeneticCode/MGCId")
        if mito_code is not None:
            tax_info.mito_genetic_code = mito_code.text

        # Lineage
        lineage_elem = taxon.find("Lineage")
        if lineage_elem is not None and lineage_elem.text:
            tax_info.lineage = [l.strip() for l in lineage_elem.text.split(";")]

        return tax_info

    def get_taxonomy_by_name(self, name: str) -> Optional[TaxonomyInfo]:
        """
        Get taxonomy information by scientific or common name.

        Args:
            name: Scientific name or common name

        Returns:
            TaxonomyInfo object or None if not found
        """
        results = self.search_taxonomy(name, limit=1)
        if results:
            return self.get_taxonomy_info(results[0].taxon_id)
        return None

    # =========================================================================
    # Nucleotide Database Functions
    # =========================================================================

    def search_nucleotides(
        self,
        query: str,
        organism: Optional[str] = None,
        mol_type: Optional[str] = None,
        limit: int = 20,
        offset: int = 0,
    ) -> List[NucleotideInfo]:
        """
        Search for nucleotide sequences.

        Args:
            query: Search query
            organism: Optional organism filter
            mol_type: Molecule type filter (mRNA, genomic, etc.)
            limit: Maximum number of results
            offset: Starting offset

        Returns:
            List of NucleotideInfo objects
        """
        terms = [query]
        if organism:
            terms.append(f"{organism}[Organism]")
        if mol_type:
            terms.append(f"{mol_type}[PROP]")

        term = " AND ".join(terms)
        logger.debug(f"Searching nucleotides: {term}")

        nucl_ids, total = self._esearch(
            db="nuccore",
            term=term,
            retmax=limit,
            retstart=offset,
        )

        if not nucl_ids:
            return []

        return self._get_nucleotide_summaries(nucl_ids)

    def _get_nucleotide_summaries(self, nucl_ids: List[str]) -> List[NucleotideInfo]:
        """Get summary information for nucleotide IDs."""
        if not nucl_ids:
            return []

        params = self._build_params(
            db="nuccore",
            id=",".join(nucl_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []
        for doc_sum in root.findall(".//DocSum"):
            uid = ""
            accession = None
            title = None
            organism = None
            taxon_id = None
            length = None
            mol_type = None
            create_date = None

            id_elem = doc_sum.find("Id")
            if id_elem is not None:
                uid = id_elem.text or ""

            for item in doc_sum.findall("Item"):
                name = item.get("Name", "")
                value = item.text

                if name == "Caption":
                    accession = value
                elif name == "Title":
                    title = value
                elif name == "TaxId":
                    taxon_id = value
                elif name == "Length":
                    length = int(value) if value else None
                elif name == "MolType":
                    mol_type = value
                elif name == "CreateDate":
                    create_date = value

            if title and "[" in title:
                org_match = title[title.rfind("[") + 1 : title.rfind("]")]
                if org_match:
                    organism = org_match

            results.append(
                NucleotideInfo(
                    accession=accession or uid,
                    gi=uid,
                    title=title,
                    organism=organism,
                    taxon_id=taxon_id,
                    length=length,
                    mol_type=mol_type,
                    create_date=create_date,
                )
            )

        return results

    def get_nucleotide_sequence(
        self,
        accession: str,
        format: str = "fasta",
        seq_start: Optional[int] = None,
        seq_stop: Optional[int] = None,
    ) -> Optional[str]:
        """
        Get nucleotide sequence.

        Args:
            accession: Nucleotide accession number
            format: Output format ("fasta" or "genbank")
            seq_start: Start position (1-based)
            seq_stop: Stop position

        Returns:
            Sequence in requested format or None
        """
        rettype = "fasta" if format == "fasta" else "gb"

        params = self._build_params(
            db="nuccore",
            id=accession,
            rettype=rettype,
            retmode="text",
        )

        if seq_start is not None:
            params["seq_start"] = str(seq_start)
        if seq_stop is not None:
            params["seq_stop"] = str(seq_stop)

        try:
            response = self._make_request("efetch.fcgi", params, parse_xml=False)
            return response if response else None
        except NCBIQueryError:
            return None

    def get_gene_nucleotide_sequences(
        self,
        gene_id: str,
        limit: int = 10,
    ) -> List[NucleotideInfo]:
        """
        Get nucleotide sequences linked to a gene.

        Args:
            gene_id: NCBI Gene ID
            limit: Maximum sequences to return

        Returns:
            List of NucleotideInfo objects
        """
        links = self._elink(
            db_from="gene",
            db_to="nuccore",
            id_list=[gene_id],
        )

        if not links:
            return []

        nucl_ids = links[0].target_ids[:limit]
        return self._get_nucleotide_summaries(nucl_ids) if nucl_ids else []

    # =========================================================================
    # SNP Database Functions
    # =========================================================================

    def search_snps(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 20,
        offset: int = 0,
    ) -> List[SNPInfo]:
        """
        Search for SNPs in dbSNP.

        Args:
            query: Search query (gene name, rs ID, etc.)
            organism: Optional organism filter
            limit: Maximum results
            offset: Starting offset

        Returns:
            List of SNPInfo objects
        """
        terms = [query]
        if organism:
            terms.append(f"{organism}[Organism]")

        term = " AND ".join(terms)
        logger.debug(f"Searching SNPs: {term}")

        snp_ids, total = self._esearch(
            db="snp",
            term=term,
            retmax=limit,
            retstart=offset,
        )

        if not snp_ids:
            return []

        return self._get_snp_summaries(snp_ids)

    def _get_snp_summaries(self, snp_ids: List[str]) -> List[SNPInfo]:
        """Get summary information for SNP IDs."""
        if not snp_ids:
            return []

        params = self._build_params(
            db="snp",
            id=",".join(snp_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []
        for doc_sum in root.findall(".//DocumentSummary"):
            uid = doc_sum.get("uid", "")

            snp_info = SNPInfo(rs_id=f"rs{uid}")

            for child in doc_sum:
                tag = child.tag
                text = child.text

                if tag == "CHR":
                    snp_info.chromosome = text
                elif tag == "CHRPOS":
                    snp_info.position = int(text) if text else None
                elif tag == "DOCSUM":
                    snp_info.alleles = text
                elif tag == "GENE_NAME":
                    snp_info.gene_symbol = text
                elif tag == "GENES":
                    for gene in child.findall("GENE_E"):
                        gene_id = gene.find("GENE_ID")
                        if gene_id is not None:
                            snp_info.gene_id = gene_id.text
                elif tag == "CLINICAL_SIGNIFICANCE":
                    snp_info.clinical_significance = text
                elif tag == "TAX_ID":
                    snp_info.organism = text

            results.append(snp_info)

        return results

    def get_snp_info(self, rs_id: str) -> Optional[SNPInfo]:
        """
        Get detailed SNP information.

        Args:
            rs_id: RS identifier (with or without 'rs' prefix)

        Returns:
            SNPInfo object or None
        """
        if rs_id.lower().startswith("rs"):
            rs_id = rs_id[2:]

        results = self._get_snp_summaries([rs_id])
        return results[0] if results else None

    def get_gene_snps(
        self,
        gene_id: str,
        limit: int = 50,
    ) -> List[SNPInfo]:
        """
        Get SNPs associated with a gene.

        Args:
            gene_id: NCBI Gene ID
            limit: Maximum SNPs to return

        Returns:
            List of SNPInfo objects
        """
        links = self._elink(
            db_from="gene",
            db_to="snp",
            id_list=[gene_id],
        )

        if not links:
            return []

        snp_ids = links[0].target_ids[:limit]
        return self._get_snp_summaries(snp_ids) if snp_ids else []

    # =========================================================================
    # PubMed Database Functions
    # =========================================================================

    def search_pubmed(
        self,
        query: str,
        limit: int = 20,
        offset: int = 0,
        sort: str = "relevance",
    ) -> List[PubMedArticle]:
        """
        Search PubMed for articles.

        Args:
            query: Search query
            limit: Maximum results
            offset: Starting offset
            sort: Sort order (relevance, pub_date, etc.)

        Returns:
            List of PubMedArticle objects
        """
        logger.debug(f"Searching PubMed: {query}")

        pmids, total = self._esearch(
            db="pubmed",
            term=query,
            retmax=limit,
            retstart=offset,
            sort=sort,
        )

        if not pmids:
            return []

        return self._get_pubmed_summaries(pmids)

    def _get_pubmed_summaries(self, pmids: List[str]) -> List[PubMedArticle]:
        """Get summary information for PubMed IDs."""
        if not pmids:
            return []

        params = self._build_params(
            db="pubmed",
            id=",".join(pmids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []
        for doc_sum in root.findall(".//DocSum"):
            uid = ""
            title = None
            authors = []
            journal = None
            year = None
            doi = None
            pmc_id = None

            id_elem = doc_sum.find("Id")
            if id_elem is not None:
                uid = id_elem.text or ""

            for item in doc_sum.findall("Item"):
                name = item.get("Name", "")
                value = item.text

                if name == "Title":
                    title = value
                elif name == "Source":
                    journal = value
                elif name == "PubDate":
                    if value:
                        try:
                            year = int(value.split()[0])
                        except (ValueError, IndexError):
                            pass
                elif name == "DOI":
                    doi = value
                elif name == "ArticleIds":
                    for sub_item in item.findall("Item"):
                        sub_name = sub_item.get("Name", "")
                        if sub_name == "pmc":
                            pmc_id = sub_item.text
                        elif sub_name == "doi":
                            doi = sub_item.text
                elif name == "AuthorList":
                    for author in item.findall("Item"):
                        if author.text:
                            authors.append(author.text)

            results.append(
                PubMedArticle(
                    pmid=uid,
                    title=title,
                    authors=authors,
                    journal=journal,
                    year=year,
                    doi=doi,
                    pmc_id=pmc_id,
                )
            )

        return results

    def get_pubmed_article(self, pmid: str) -> Optional[PubMedArticle]:
        """
        Get detailed PubMed article with abstract.

        Args:
            pmid: PubMed ID

        Returns:
            PubMedArticle object or None
        """
        params = self._build_params(
            db="pubmed",
            id=pmid,
            retmode="xml",
        )

        root = self._make_request("efetch.fcgi", params)

        article_elem = root.find(".//PubmedArticle")
        if article_elem is None:
            return None

        article = PubMedArticle(pmid=pmid)

        # Title
        title_elem = article_elem.find(".//ArticleTitle")
        if title_elem is not None:
            article.title = title_elem.text

        # Abstract
        abstract_parts = []
        for abstract_text in article_elem.findall(".//AbstractText"):
            if abstract_text.text:
                abstract_parts.append(abstract_text.text)
        article.abstract = " ".join(abstract_parts)

        # Authors
        for author in article_elem.findall(".//Author"):
            last_name = author.find("LastName")
            fore_name = author.find("ForeName")
            if last_name is not None:
                name = last_name.text or ""
                if fore_name is not None and fore_name.text:
                    name = f"{fore_name.text} {name}"
                article.authors.append(name)

        # Journal
        journal_elem = article_elem.find(".//Journal/Title")
        if journal_elem is not None:
            article.journal = journal_elem.text

        # Year
        year_elem = article_elem.find(".//PubDate/Year")
        if year_elem is not None and year_elem.text:
            try:
                article.year = int(year_elem.text)
            except ValueError:
                pass

        # DOI
        for article_id in article_elem.findall(".//ArticleId"):
            id_type = article_id.get("IdType", "")
            if id_type == "doi":
                article.doi = article_id.text
            elif id_type == "pmc":
                article.pmc_id = article_id.text

        return article

    def get_gene_publications(
        self,
        gene_id: str,
        limit: int = 20,
    ) -> List[PubMedArticle]:
        """
        Get publications linked to a gene.

        Args:
            gene_id: NCBI Gene ID
            limit: Maximum publications

        Returns:
            List of PubMedArticle objects
        """
        links = self._elink(
            db_from="gene",
            db_to="pubmed",
            id_list=[gene_id],
        )

        if not links:
            return []

        pmids = links[0].target_ids[:limit]
        return self._get_pubmed_summaries(pmids) if pmids else []

    # =========================================================================
    # Assembly Database Functions
    # =========================================================================

    def search_assemblies(
        self,
        query: str,
        organism: Optional[str] = None,
        limit: int = 20,
        offset: int = 0,
    ) -> List[AssemblyInfo]:
        """
        Search for genome assemblies.

        Args:
            query: Search query
            organism: Optional organism filter
            limit: Maximum results
            offset: Starting offset

        Returns:
            List of AssemblyInfo objects
        """
        terms = [query]
        if organism:
            terms.append(f"{organism}[Organism]")

        term = " AND ".join(terms)
        logger.debug(f"Searching assemblies: {term}")

        assembly_ids, total = self._esearch(
            db="assembly",
            term=term,
            retmax=limit,
            retstart=offset,
        )

        if not assembly_ids:
            return []

        return self._get_assembly_summaries(assembly_ids)

    def _get_assembly_summaries(self, assembly_ids: List[str]) -> List[AssemblyInfo]:
        """Get summary information for assembly IDs."""
        if not assembly_ids:
            return []

        params = self._build_params(
            db="assembly",
            id=",".join(assembly_ids),
            retmode="xml",
        )

        root = self._make_request("esummary.fcgi", params)

        results = []
        for doc_sum in root.findall(".//DocumentSummary"):
            uid = doc_sum.get("uid", "")

            assembly_info = AssemblyInfo(assembly_accession=uid)

            for child in doc_sum:
                tag = child.tag
                text = child.text

                if tag == "AssemblyAccession":
                    assembly_info.assembly_accession = text or uid
                elif tag == "AssemblyName":
                    assembly_info.name = text
                elif tag == "Organism":
                    assembly_info.organism = text
                elif tag == "Taxid":
                    assembly_info.taxon_id = text
                elif tag == "AssemblyStatus":
                    assembly_info.status = text
                elif tag == "Coverage":
                    assembly_info.coverage = text
                elif tag == "ScaffoldN50":
                    pass  # Could add
                elif tag == "Submitter":
                    assembly_info.submitter = text
                elif tag == "SubmissionDate":
                    assembly_info.submission_date = text

            results.append(assembly_info)

        return results

    def get_organism_assemblies(
        self,
        organism: str,
        reference_only: bool = False,
        limit: int = 10,
    ) -> List[AssemblyInfo]:
        """
        Get genome assemblies for an organism.

        Args:
            organism: Organism name or taxon ID
            reference_only: Only return reference/representative assemblies
            limit: Maximum results

        Returns:
            List of AssemblyInfo objects
        """
        query = f'"{organism}"[Organism]'
        if reference_only:
            query += ' AND "representative genome"[filter]'

        return self.search_assemblies(query, limit=limit)

    # =========================================================================
    # ELink - Cross-database linking
    # =========================================================================

    def _elink(
        self,
        db_from: str,
        db_to: str,
        id_list: List[str],
        link_name: Optional[str] = None,
    ) -> List[LinkResult]:
        """
        Perform ELink to find related records in another database.

        Args:
            db_from: Source database
            db_to: Target database
            id_list: List of source IDs
            link_name: Optional specific link type

        Returns:
            List of LinkResult objects
        """
        params = self._build_params(
            dbfrom=db_from,
            db=db_to,
            id=",".join(id_list),
        )
        if link_name:
            params["linkname"] = link_name

        root = self._make_request("elink.fcgi", params)

        results = []
        for link_set in root.findall(".//LinkSet"):
            source_id = ""
            id_list_elem = link_set.find("IdList/Id")
            if id_list_elem is not None:
                source_id = id_list_elem.text or ""

            for link_set_db in link_set.findall(".//LinkSetDb"):
                link_name_elem = link_set_db.find("LinkName")
                l_name = link_name_elem.text if link_name_elem is not None else None

                target_ids = []
                for id_elem in link_set_db.findall(".//Link/Id"):
                    if id_elem.text:
                        target_ids.append(id_elem.text)

                if target_ids:
                    results.append(
                        LinkResult(
                            source_db=db_from,
                            source_id=source_id,
                            target_db=db_to,
                            target_ids=target_ids,
                            link_name=l_name,
                        )
                    )

        return results

    def link_gene_to_protein(self, gene_id: str) -> List[str]:
        """
        Get protein IDs linked to a gene.

        Args:
            gene_id: NCBI Gene ID

        Returns:
            List of protein accessions
        """
        links = self._elink(
            db_from="gene",
            db_to="protein",
            id_list=[gene_id],
        )
        return links[0].target_ids if links else []

    def link_protein_to_gene(self, protein_id: str) -> List[str]:
        """
        Get gene IDs linked to a protein.

        Args:
            protein_id: Protein GI or accession

        Returns:
            List of gene IDs
        """
        links = self._elink(
            db_from="protein",
            db_to="gene",
            id_list=[protein_id],
        )
        return links[0].target_ids if links else []

    def get_related_genes(
        self,
        gene_id: str,
        link_type: str = "gene_gene_neighbors",
    ) -> List[str]:
        """
        Get related genes via specified link type.

        Args:
            gene_id: NCBI Gene ID
            link_type: Link type (gene_gene_neighbors, gene_gene_homologues_all, etc.)

        Returns:
            List of related gene IDs
        """
        links = self._elink(
            db_from="gene",
            db_to="gene",
            id_list=[gene_id],
            link_name=link_type,
        )
        return links[0].target_ids if links else []

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def get_genes_batch(
        self,
        gene_ids: List[str],
        include_go: bool = False,
        include_orthologs: bool = False,
    ) -> Dict[str, Optional[GeneInfo]]:
        """
        Get information for multiple genes.

        Args:
            gene_ids: List of NCBI Gene IDs
            include_go: Whether to fetch GO terms
            include_orthologs: Whether to fetch orthologs

        Returns:
            Dict mapping gene_id to GeneInfo
        """
        results = {}
        for gene_id in gene_ids:
            results[gene_id] = self.get_gene_info(
                gene_id,
                include_go=include_go,
                include_orthologs=include_orthologs,
            )
        return results

    def get_proteins_batch(
        self,
        protein_ids: List[str],
    ) -> Dict[str, Optional[ProteinInfo]]:
        """
        Get information for multiple proteins.

        Args:
            protein_ids: List of protein accessions

        Returns:
            Dict mapping protein_id to ProteinInfo
        """
        summaries = self._get_protein_summaries(protein_ids)
        return {p.accession: p for p in summaries}

    def search_genes_batch(
        self,
        queries: List[str],
        organism: Optional[str] = None,
        limit_per_query: int = 5,
    ) -> Dict[str, List[GeneSearchResult]]:
        """
        Search for multiple gene queries.

        Args:
            queries: List of search queries
            organism: Optional organism filter
            limit_per_query: Maximum results per query

        Returns:
            Dict mapping query to list of results
        """
        results = {}
        for query in queries:
            results[query] = self.search_genes(
                query,
                organism=organism,
                limit=limit_per_query,
            )
        return results

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_gene_summary(self, gene_id: str) -> Dict[str, Any]:
        """
        Get comprehensive gene summary.

        Args:
            gene_id: NCBI Gene ID

        Returns:
            Comprehensive summary dictionary
        """
        gene = self.get_gene_info(gene_id, include_go=True, include_orthologs=True)
        if gene is None:
            return {"error": f"Gene not found: {gene_id}"}

        summary = gene.to_dict()
        summary["go_count"] = len(gene.go_terms)
        summary["ortholog_count"] = len(gene.orthologs)

        # Get linked proteins
        protein_ids = self.link_gene_to_protein(gene_id)
        summary["protein_count"] = len(protein_ids)
        summary["protein_ids"] = protein_ids[:10]

        # Get linked publications
        publications = self.get_gene_publications(gene_id, limit=5)
        summary["recent_publications"] = [p.to_dict() for p in publications]
        summary["publication_count"] = len(publications)

        # Get linked SNPs count
        snps = self.get_gene_snps(gene_id, limit=100)
        summary["snp_count"] = len(snps)

        return summary

    def get_organism_gene_count(self, organism: str) -> int:
        """
        Get the number of genes for an organism.

        Args:
            organism: Organism name

        Returns:
            Gene count
        """
        term = f"{organism}[Organism]"
        _, count = self._esearch(db="gene", term=term, retmax=0)
        return count

    def get_organism_protein_count(self, organism: str) -> int:
        """
        Get the number of proteins for an organism.

        Args:
            organism: Organism name

        Returns:
            Protein count
        """
        term = f"{organism}[Organism]"
        _, count = self._esearch(db="protein", term=term, retmax=0)
        return count

    def get_database_statistics(self) -> Dict[str, Any]:
        """
        Get NCBI database statistics.

        Returns:
            Statistics dictionary
        """
        stats = {
            "api_key_configured": bool(self.config.api_key),
            "rate_limit": self.config.rate_limit,
            "databases": {},
        }

        # Get counts for key databases
        for db in ["gene", "protein", "taxonomy", "nuccore", "snp", "pubmed"]:
            try:
                info = self.get_database_info(db)
                stats["databases"][db] = {
                    "count": info.get("count"),
                    "last_update": info.get("last_update"),
                }
            except NCBIQueryError:
                stats["databases"][db] = {"count": None, "error": "failed to fetch"}

        return stats

    def compare_genes(
        self,
        gene_id1: str,
        gene_id2: str,
    ) -> Dict[str, Any]:
        """
        Compare two genes.

        Args:
            gene_id1: First gene ID
            gene_id2: Second gene ID

        Returns:
            Comparison results
        """
        g1 = self.get_gene_info(gene_id1, include_go=True)
        g2 = self.get_gene_info(gene_id2, include_go=True)

        if g1 is None or g2 is None:
            return {"error": "One or both genes not found"}

        # Compare GO terms
        go1_ids = {g.go_id for g in g1.go_terms}
        go2_ids = {g.go_id for g in g2.go_terms}
        shared_go = go1_ids & go2_ids

        return {
            "gene1": {
                "gene_id": g1.gene_id,
                "symbol": g1.symbol,
                "organism": g1.organism,
            },
            "gene2": {
                "gene_id": g2.gene_id,
                "symbol": g2.symbol,
                "organism": g2.organism,
            },
            "same_organism": g1.taxon_id == g2.taxon_id,
            "same_chromosome": (
                g1.chromosome == g2.chromosome if g1.chromosome and g2.chromosome else None
            ),
            "shared_go_terms": list(shared_go),
            "shared_go_count": len(shared_go),
            "jaccard_go": len(shared_go) / len(go1_ids | go2_ids) if (go1_ids | go2_ids) else 0,
        }

    # =========================================================================
    # Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_genes(
        self,
        gene_ids: List[str],
        include_go: bool = True,
    ) -> BatchResult:
        """
        Get multiple genes with detailed error tracking.

        Args:
            gene_ids: List of gene IDs
            include_go: Include GO annotations

        Returns:
            BatchResult with genes and errors
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                gene = self.get_gene_info(gene_id, include_go=include_go)
                if gene:
                    successful.append(gene)
                else:
                    failed.append({"id": gene_id, "reason": "Not found"})
                    errors[gene_id] = "Gene not found"
            except NCBIError as e:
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

    def batch_get_proteins(
        self,
        accessions: List[str],
        include_sequence: bool = False,
    ) -> BatchResult:
        """
        Get multiple proteins with error tracking.

        Args:
            accessions: List of protein accessions
            include_sequence: Include sequence data

        Returns:
            BatchResult with proteins and errors
        """
        successful = []
        failed = []
        errors = {}

        for acc in accessions:
            try:
                protein = self.get_protein_info(acc, include_sequence=include_sequence)
                if protein:
                    successful.append(protein)
                else:
                    failed.append({"id": acc, "reason": "Not found"})
                    errors[acc] = "Protein not found"
            except NCBIError as e:
                failed.append({"id": acc, "reason": str(e)})
                errors[acc] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(accessions),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_search_genes(
        self,
        queries: List[Dict[str, Any]],
        limit_per_query: int = 20,
    ) -> BatchResult:
        """
        Execute multiple gene searches.

        Args:
            queries: List of query parameter dictionaries
            limit_per_query: Maximum results per query

        Returns:
            BatchResult with search results
        """
        successful = []
        failed = []
        errors = {}

        for i, query in enumerate(queries):
            query_id = query.get("id", f"query_{i}")
            try:
                results = self.search_genes(
                    query=query.get("query", ""),
                    organism=query.get("organism"),
                    limit=limit_per_query,
                )
                successful.append(
                    {
                        "query": query,
                        "count": len(results),
                        "results": results,
                    }
                )
            except NCBIError as e:
                failed.append({"query": query, "reason": str(e)})
                errors[query_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(queries),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_taxonomies(
        self,
        taxon_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple taxonomy records.

        Args:
            taxon_ids: List of taxon IDs

        Returns:
            BatchResult with taxonomy records
        """
        successful = []
        failed = []
        errors = {}

        for taxon_id in taxon_ids:
            try:
                taxonomy = self.get_taxonomy_info(taxon_id)
                if taxonomy:
                    successful.append(taxonomy)
                else:
                    failed.append({"id": taxon_id, "reason": "Not found"})
                    errors[taxon_id] = "Taxon not found"
            except NCBIError as e:
                failed.append({"id": taxon_id, "reason": str(e)})
                errors[taxon_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(taxon_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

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
            "Symbol",
            "Name",
            "Organism",
            "Taxon_ID",
            "Chromosome",
            "Gene_Type",
            "Description",
            "GO_Count",
            "Ortholog_Count",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for gene in genes:
            row = [
                gene.gene_id,
                gene.symbol or "",
                gene.name or "",
                gene.organism or "",
                gene.taxon_id or "",
                gene.chromosome or "",
                gene.gene_type or "",
                (gene.description or "").replace("\t", " ")[:200],
                str(len(gene.go_terms)),
                str(len(gene.orthologs)),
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
                "source": "NCBI Gene",
            }

        return json.dumps(data, indent=2)

    def export_proteins_to_fasta(
        self,
        proteins: List[ProteinInfo],
    ) -> str:
        """
        Export proteins to FASTA format.

        Args:
            proteins: List of ProteinInfo objects with sequences

        Returns:
            FASTA formatted string
        """
        lines = []
        for protein in proteins:
            if not protein.sequence:
                continue

            header = f">{protein.accession}"
            if protein.title:
                header += f" {protein.title}"
            if protein.organism:
                header += f" [{protein.organism}]"
            lines.append(header)

            # Wrap sequence at 60 characters
            seq = protein.sequence
            for i in range(0, len(seq), 60):
                lines.append(seq[i : i + 60])

        return "\n".join(lines)

    def export_snps_to_tsv(
        self,
        snps: List[SNPInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export SNPs to TSV format.

        Args:
            snps: List of SNPInfo objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "RS_ID",
            "Chromosome",
            "Position",
            "Ref_Allele",
            "Alt_Allele",
            "Minor_Allele",
            "MAF",
            "Gene_ID",
            "Gene_Symbol",
            "Clinical_Significance",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for snp in snps:
            row = [
                snp.rs_id,
                snp.chromosome or "",
                str(snp.position) if snp.position else "",
                snp.ref_allele or "",
                snp.alt_allele or "",
                snp.minor_allele or "",
                f"{snp.minor_allele_freq:.4f}" if snp.minor_allele_freq else "",
                snp.gene_id or "",
                snp.gene_symbol or "",
                snp.clinical_significance or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_publications_to_tsv(
        self,
        articles: List[PubMedArticle],
        include_header: bool = True,
    ) -> str:
        """
        Export PubMed articles to TSV format.

        Args:
            articles: List of PubMedArticle objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        headers = ["PMID", "Title", "Authors", "Journal", "Year", "DOI", "PMC_ID"]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for article in articles:
            authors = "; ".join(article.authors[:5])
            if len(article.authors) > 5:
                authors += f" et al. (+{len(article.authors) - 5})"

            row = [
                article.pmid,
                (article.title or "").replace("\t", " "),
                authors,
                article.journal or "",
                str(article.year) if article.year else "",
                article.doi or "",
                article.pmc_id or "",
            ]
            lines.append("\t".join(row))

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
            gene_id: NCBI Gene ID

        Returns:
            GeneProfile with all associated data
        """
        # Get basic gene info
        gene = self.get_gene_info(gene_id, include_go=True, include_orthologs=True)
        if not gene:
            raise NCBIQueryError(f"Gene not found: {gene_id}")

        # Get linked proteins
        protein_ids = self.link_gene_to_protein(gene_id)
        proteins = []
        for pid in protein_ids[:10]:
            try:
                protein = self.get_protein_info(pid)
                if protein:
                    proteins.append(protein)
            except NCBIError:
                pass

        # Get linked SNPs
        snps = self.get_gene_snps(gene_id, limit=50)

        # Get publications
        publications = self.get_gene_publications(gene_id, limit=20)

        # GO summary
        go_summary: Dict[str, List[str]] = defaultdict(list)
        for go in gene.go_terms:
            category = go.category or "Unknown"
            go_summary[category].append(f"{go.go_id}: {go.term}")

        # Ortholog summary
        ortholog_summary: Dict[str, int] = defaultdict(int)
        for orth in gene.orthologs:
            ortholog_summary[orth.organism] += 1

        return GeneProfile(
            gene=gene,
            proteins=proteins,
            snps=snps,
            publications=publications,
            expression_data=[],
            go_summary=dict(go_summary),
            ortholog_summary=dict(ortholog_summary),
        )

    def get_organism_profile(
        self,
        organism: str,
    ) -> OrganismProfile:
        """
        Get comprehensive profile for an organism.

        Args:
            organism: Organism name or taxon ID

        Returns:
            OrganismProfile with statistics
        """
        # Get taxonomy info
        if organism.isdigit():
            taxonomy = self.get_taxonomy_info(organism)
        else:
            results = self.search_taxonomy(organism, limit=1)
            if not results:
                raise NCBIQueryError(f"Organism not found: {organism}")
            taxonomy = results[0]

        # Get counts
        gene_count = self.get_organism_gene_count(taxonomy.scientific_name)
        protein_count = self.get_organism_protein_count(taxonomy.scientific_name)

        # Get assemblies
        assemblies = self.search_assemblies(taxonomy.scientific_name, limit=10)

        # Get publication count
        try:
            _, pub_count = self._esearch(
                db="pubmed",
                term=f"{taxonomy.scientific_name}[Organism]",
                retmax=0,
            )
        except NCBIError:
            pub_count = 0

        return OrganismProfile(
            taxonomy=taxonomy,
            gene_count=gene_count,
            protein_count=protein_count,
            assembly_count=len(assemblies),
            assemblies=assemblies,
            publication_count=pub_count,
        )

    def analyze_go_terms(
        self,
        gene_ids: List[str],
    ) -> GOAnalysis:
        """
        Analyze GO term distribution in a gene set.

        Args:
            gene_ids: List of gene IDs

        Returns:
            GOAnalysis with term distributions
        """
        bp_counts: Dict[str, int] = defaultdict(int)
        mf_counts: Dict[str, int] = defaultdict(int)
        cc_counts: Dict[str, int] = defaultdict(int)
        all_terms: Dict[str, Dict[str, Any]] = {}

        for gene_id in gene_ids:
            try:
                gene = self.get_gene_info(gene_id, include_go=True)
                if not gene:
                    continue

                for go in gene.go_terms:
                    term_key = f"{go.go_id}: {go.term}"
                    category = (go.category or "").lower()

                    if "process" in category:
                        bp_counts[term_key] += 1
                    elif "function" in category:
                        mf_counts[term_key] += 1
                    elif "component" in category:
                        cc_counts[term_key] += 1

                    if go.go_id not in all_terms:
                        all_terms[go.go_id] = {
                            "go_id": go.go_id,
                            "term": go.term,
                            "category": go.category,
                            "count": 0,
                        }
                    all_terms[go.go_id]["count"] += 1

            except NCBIError:
                continue

        # Get top terms
        top_terms = sorted(all_terms.values(), key=lambda x: x["count"], reverse=True)[:20]

        return GOAnalysis(
            gene_ids=gene_ids,
            total_genes=len(gene_ids),
            biological_process=dict(bp_counts),
            molecular_function=dict(mf_counts),
            cellular_component=dict(cc_counts),
            top_terms=top_terms,
        )

    def find_orthologs_across_species(
        self,
        gene_id: str,
        target_organisms: Optional[List[str]] = None,
    ) -> Dict[str, List[Ortholog]]:
        """
        Find orthologs in multiple species.

        Args:
            gene_id: Source gene ID
            target_organisms: Optional list of target organisms

        Returns:
            Dictionary mapping organism to ortholog list
        """
        gene = self.get_gene_info(gene_id, include_orthologs=True)
        if not gene:
            return {}

        orthologs_by_organism: Dict[str, List[Ortholog]] = defaultdict(list)

        for orth in gene.orthologs:
            if target_organisms is None or orth.organism in target_organisms:
                orthologs_by_organism[orth.organism].append(orth)

        return dict(orthologs_by_organism)

    def search_plant_genes(
        self,
        query: str,
        species: Optional[str] = None,
        limit: int = 100,
    ) -> List[GeneSearchResult]:
        """
        Search for plant genes using predefined taxon IDs.

        Args:
            query: Search query
            species: Optional species key from PLANT_TAXON_IDS
            limit: Maximum results

        Returns:
            List of GeneSearchResult objects
        """
        if species:
            species_lower = species.lower()
            if species_lower in PLANT_TAXON_IDS:
                taxon_id = PLANT_TAXON_IDS[species_lower]
                organism = f"txid{taxon_id}[Organism]"
            else:
                organism = species
        else:
            # Search in all plants (Viridiplantae)
            organism = "txid33090[Organism]"

        return self.search_genes(query, organism=organism, limit=limit)

    def get_snp_statistics(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get SNP statistics for a gene.

        Args:
            gene_id: NCBI Gene ID

        Returns:
            SNP statistics dictionary
        """
        snps = self.get_gene_snps(gene_id, limit=500)

        # Categorize by functional class
        by_function: Dict[str, int] = defaultdict(int)
        with_maf: List[float] = []

        for snp in snps:
            # Count by clinical significance
            if snp.clinical_significance:
                by_function[snp.clinical_significance] += 1
            else:
                by_function["unknown"] += 1

            if snp.minor_allele_freq:
                with_maf.append(snp.minor_allele_freq)

        # Calculate MAF statistics
        avg_maf = sum(with_maf) / len(with_maf) if with_maf else 0

        return {
            "gene_id": gene_id,
            "total_snps": len(snps),
            "by_clinical_significance": dict(by_function),
            "snps_with_maf": len(with_maf),
            "average_maf": round(avg_maf, 4) if avg_maf else None,
        }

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
        logger.info("NCBI client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_ncbi_client(**kwargs) -> NCBIClient:
    """
    Get an NCBI client with default configuration.

    Uses NCBI_API_KEY environment variable if set.

    Returns:
        Configured NCBIClient instance
    """
    return NCBIClient(**kwargs)


def search_genes(
    query: str, organism: Optional[str] = None, limit: int = 20
) -> List[GeneSearchResult]:
    """
    Search for genes in NCBI Gene database.

    Args:
        query: Search query
        organism: Optional organism filter
        limit: Maximum results

    Returns:
        List of GeneSearchResult objects
    """
    with get_ncbi_client() as client:
        return client.search_genes(query, organism=organism, limit=limit)


def get_gene_details(gene_id: str) -> Optional[GeneInfo]:
    """
    Get detailed gene information.

    Args:
        gene_id: NCBI Gene ID

    Returns:
        GeneInfo object or None
    """
    with get_ncbi_client() as client:
        return client.get_gene_info(gene_id, include_go=True, include_orthologs=True)


def get_full_gene_profile(gene_id: str) -> GeneProfile:
    """
    Get comprehensive gene profile.

    Args:
        gene_id: NCBI Gene ID

    Returns:
        GeneProfile object
    """
    with get_ncbi_client() as client:
        return client.get_gene_profile(gene_id)


def search_plant_genes(
    query: str, species: Optional[str] = None, limit: int = 50
) -> List[GeneSearchResult]:
    """
    Search for plant genes.

    Args:
        query: Search query
        species: Optional species name
        limit: Maximum results

    Returns:
        List of GeneSearchResult objects
    """
    with get_ncbi_client() as client:
        return client.search_plant_genes(query, species=species, limit=limit)


def get_taxonomy_details(taxon_id: str) -> Optional[TaxonomyInfo]:
    """
    Get taxonomy information.

    Args:
        taxon_id: NCBI Taxon ID

    Returns:
        TaxonomyInfo object or None
    """
    with get_ncbi_client() as client:
        return client.get_taxonomy_info(taxon_id)


def get_organism_details(organism: str) -> OrganismProfile:
    """
    Get comprehensive organism profile.

    Args:
        organism: Organism name or taxon ID

    Returns:
        OrganismProfile object
    """
    with get_ncbi_client() as client:
        return client.get_organism_profile(organism)


def get_protein_details(accession: str, include_sequence: bool = False) -> Optional[ProteinInfo]:
    """
    Get protein information.

    Args:
        accession: Protein accession
        include_sequence: Include sequence data

    Returns:
        ProteinInfo object or None
    """
    with get_ncbi_client() as client:
        return client.get_protein_info(accession, include_sequence=include_sequence)


def batch_get_genes(gene_ids: List[str]) -> BatchResult:
    """
    Get multiple genes.

    Args:
        gene_ids: List of gene IDs

    Returns:
        BatchResult with genes and errors
    """
    with get_ncbi_client() as client:
        return client.batch_get_genes(gene_ids)


def export_genes_tsv(genes: List[GeneInfo], output_file: Optional[str] = None) -> str:
    """
    Export genes to TSV format.

    Args:
        genes: List of GeneInfo objects
        output_file: Optional output file path

    Returns:
        TSV formatted string
    """
    with get_ncbi_client() as client:
        tsv = client.export_genes_to_tsv(genes)

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv)

        return tsv


def export_proteins_fasta(proteins: List[ProteinInfo], output_file: Optional[str] = None) -> str:
    """
    Export proteins to FASTA format.

    Args:
        proteins: List of ProteinInfo objects
        output_file: Optional output file path

    Returns:
        FASTA formatted string
    """
    with get_ncbi_client() as client:
        fasta = client.export_proteins_to_fasta(proteins)

        if output_file:
            with open(output_file, "w") as f:
                f.write(fasta)

        return fasta


def analyze_go_terms(gene_ids: List[str]) -> GOAnalysis:
    """
    Analyze GO term distribution.

    Args:
        gene_ids: List of gene IDs

    Returns:
        GOAnalysis object
    """
    with get_ncbi_client() as client:
        return client.analyze_go_terms(gene_ids)


def find_orthologs(
    gene_id: str, species_list: Optional[List[str]] = None
) -> Dict[str, List[Ortholog]]:
    """
    Find orthologs across species.

    Args:
        gene_id: Source gene ID
        species_list: Optional list of target species

    Returns:
        Dictionary mapping organism to orthologs
    """
    with get_ncbi_client() as client:
        return client.find_orthologs_across_species(gene_id, target_organisms=species_list)


def list_plant_taxon_ids() -> Dict[str, str]:
    """
    List predefined plant taxon IDs.

    Returns:
        Dictionary mapping species name to taxon ID
    """
    return PLANT_TAXON_IDS.copy()


def list_plant_databases() -> Dict[str, str]:
    """
    List NCBI databases relevant for plant research.

    Returns:
        Dictionary mapping database name to description
    """
    return PLANT_DATABASES.copy()


def list_gene_types() -> Dict[str, str]:
    """
    List NCBI gene types.

    Returns:
        Dictionary mapping type to description
    """
    return GENE_TYPES.copy()


def list_go_evidence_codes() -> Dict[str, str]:
    """
    List GO evidence codes.

    Returns:
        Dictionary mapping code to description
    """
    return GO_EVIDENCE_CODES.copy()


def get_snp_statistics(gene_id: str) -> Dict[str, Any]:
    """
    Get SNP statistics for a gene.

    Args:
        gene_id: NCBI Gene ID

    Returns:
        Statistics dictionary
    """
    with get_ncbi_client() as client:
        return client.get_snp_statistics(gene_id)


def compare_genes(gene_id1: str, gene_id2: str) -> Dict[str, Any]:
    """
    Compare two genes.

    Args:
        gene_id1: First gene ID
        gene_id2: Second gene ID

    Returns:
        Comparison results
    """
    with get_ncbi_client() as client:
        return client.compare_genes(gene_id1, gene_id2)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("Testing NCBI E-utilities Client...")

    with get_ncbi_client() as client:
        # List available databases
        print("\n--- Available Databases ---")
        databases = client.list_databases()
        print(f"Found {len(databases)} databases")
        print(f"Sample: {databases[:10]}")

        # Search for genes
        print("\n--- Gene Search: DREB1 in maize ---")
        results = client.search_genes("DREB1", organism="Zea mays", limit=5)
        for r in results:
            print(f"  {r.gene_id}: {r.symbol} - {r.name} ({r.organism})")

        # Get gene details
        if results:
            print(f"\n--- Gene Details: {results[0].gene_id} ---")
            gene = client.get_gene_info(results[0].gene_id)
            if gene:
                print(f"  Symbol: {gene.symbol}")
                print(f"  Name: {gene.name}")
                print(f"  Organism: {gene.organism}")
                print(f"  Summary: {gene.summary[:100] if gene.summary else 'N/A'}...")
                print(f"  GO terms: {len(gene.go_terms)}")
                for go in gene.go_terms[:3]:
                    print(f"    {go.go_id}: {go.term}")
                print(f"  Orthologs: {len(gene.orthologs)}")
                for orth in gene.orthologs[:3]:
                    print(f"    {orth.gene_id}: {orth.symbol} ({orth.organism})")

        # Search taxonomy
        print("\n--- Taxonomy Search: Zea mays ---")
        tax_results = client.search_taxonomy("Zea mays", limit=3)
        for t in tax_results:
            print(f"  {t.taxon_id}: {t.scientific_name} ({t.common_name})")

        # Get taxonomy details
        if tax_results:
            print(f"\n--- Taxonomy Details: {tax_results[0].taxon_id} ---")
            tax = client.get_taxonomy_info(tax_results[0].taxon_id)
            if tax:
                print(f"  Scientific name: {tax.scientific_name}")
                print(f"  Common name: {tax.common_name}")
                print(f"  Rank: {tax.rank}")
                print(f"  Division: {tax.division}")
                print(f"  Lineage: {' > '.join(tax.lineage[-5:])}")

    print("\nDone!")
