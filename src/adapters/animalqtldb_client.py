"""
AnimalQTLdb REST API Client.

This module provides a client for querying the Animal QTL Database (AnimalQTLdb)
maintained at Iowa State University. The database contains QTL and association
data for livestock species.

Database URL: https://www.animalgenome.org/cgi-bin/QTLdb/index

Supported species:
- Cattle (Bos taurus)
- Pig (Sus scrofa)
- Chicken (Gallus gallus)
- Sheep (Ovis aries)
- Horse (Equus caballus)
- Goat (Capra hircus)
- Rainbow Trout (Oncorhynchus mykiss)
- Rabbit (Oryctolagus cuniculus)

Features:
- Search QTLs by species, trait, chromosome, and genomic position
- Get QTL details by ID
- Search and browse traits
- Get association/GWAS data
- Rate limiting (max 5 requests/second)
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation: https://www.animalgenome.org/QTLdb/API/

Example usage:
    # Create client
    client = AnimalQTLdbClient()

    # Search for milk yield QTLs in cattle
    qtls = client.search_qtls(species="cattle", trait="milk yield")

    # Get QTL details
    qtl = client.get_qtl(species="cattle", qtl_id="12345")

    # Search traits
    traits = client.search_traits(species="cattle", query="milk")
"""

import hashlib
import json
import logging
import re
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


class AnimalSpecies(Enum):
    """Supported species in AnimalQTLdb."""

    CATTLE = "cattle"
    PIG = "pig"
    CHICKEN = "chicken"
    SHEEP = "sheep"
    HORSE = "horse"
    GOAT = "goat"
    RAINBOW_TROUT = "rainbow_trout"
    RABBIT = "rabbit"


# Species code mappings used in API calls
SPECIES_CODES = {
    AnimalSpecies.CATTLE: "BT",  # Bos taurus
    AnimalSpecies.PIG: "SS",  # Sus scrofa
    AnimalSpecies.CHICKEN: "GG",  # Gallus gallus
    AnimalSpecies.SHEEP: "OA",  # Ovis aries
    AnimalSpecies.HORSE: "EC",  # Equus caballus
    AnimalSpecies.GOAT: "CH",  # Capra hircus
    AnimalSpecies.RAINBOW_TROUT: "OM",  # Oncorhynchus mykiss
    AnimalSpecies.RABBIT: "OC",  # Oryctolagus cuniculus
}

# Reverse mapping from code to species
CODE_TO_SPECIES = {v: k for k, v in SPECIES_CODES.items()}

# Species common names to AnimalSpecies enum
SPECIES_ALIASES = {
    "cow": AnimalSpecies.CATTLE,
    "cows": AnimalSpecies.CATTLE,
    "bovine": AnimalSpecies.CATTLE,
    "bos taurus": AnimalSpecies.CATTLE,
    "swine": AnimalSpecies.PIG,
    "pigs": AnimalSpecies.PIG,
    "porcine": AnimalSpecies.PIG,
    "sus scrofa": AnimalSpecies.PIG,
    "poultry": AnimalSpecies.CHICKEN,
    "chickens": AnimalSpecies.CHICKEN,
    "gallus gallus": AnimalSpecies.CHICKEN,
    "ovine": AnimalSpecies.SHEEP,
    "ovis aries": AnimalSpecies.SHEEP,
    "equine": AnimalSpecies.HORSE,
    "horses": AnimalSpecies.HORSE,
    "equus caballus": AnimalSpecies.HORSE,
    "caprine": AnimalSpecies.GOAT,
    "goats": AnimalSpecies.GOAT,
    "capra hircus": AnimalSpecies.GOAT,
    "trout": AnimalSpecies.RAINBOW_TROUT,
    "oncorhynchus mykiss": AnimalSpecies.RAINBOW_TROUT,
    "rabbits": AnimalSpecies.RABBIT,
    "oryctolagus cuniculus": AnimalSpecies.RABBIT,
}


@dataclass
class AnimalQTLdbConfig:
    """Configuration for AnimalQTLdb client."""

    base_url: str = "https://www.animalgenome.org"
    api_path: str = "/cgi-bin/QTLdb"
    rate_limit: float = 5.0  # requests per second (conservative limit)
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


@dataclass
class QTLInfo:
    """QTL information from AnimalQTLdb."""

    qtl_id: str
    species: str
    symbol: Optional[str] = None
    trait: Optional[str] = None
    trait_id: Optional[str] = None
    chromosome: Optional[str] = None
    start_bp: Optional[int] = None
    end_bp: Optional[int] = None
    start_cm: Optional[float] = None
    end_cm: Optional[float] = None
    peak_cm: Optional[float] = None
    peak_bp: Optional[int] = None
    lod_score: Optional[float] = None
    p_value: Optional[float] = None
    variance_explained: Optional[float] = None
    additive_effect: Optional[float] = None
    dominance_effect: Optional[float] = None
    breed: Optional[str] = None
    pubmed_id: Optional[str] = None
    publication: Optional[str] = None
    model: Optional[str] = None
    test_statistic: Optional[str] = None
    significance_level: Optional[str] = None
    flank_marker_1: Optional[str] = None
    flank_marker_2: Optional[str] = None
    peak_marker: Optional[str] = None
    candidate_gene: Optional[str] = None
    gene_id: Optional[str] = None
    assembly: Optional[str] = None
    notes: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "qtl_id": self.qtl_id,
            "species": self.species,
            "symbol": self.symbol,
            "trait": self.trait,
            "trait_id": self.trait_id,
            "chromosome": self.chromosome,
            "start_bp": self.start_bp,
            "end_bp": self.end_bp,
            "start_cm": self.start_cm,
            "end_cm": self.end_cm,
            "peak_cm": self.peak_cm,
            "peak_bp": self.peak_bp,
            "lod_score": self.lod_score,
            "p_value": self.p_value,
            "variance_explained": self.variance_explained,
            "additive_effect": self.additive_effect,
            "dominance_effect": self.dominance_effect,
            "breed": self.breed,
            "pubmed_id": self.pubmed_id,
            "publication": self.publication,
            "model": self.model,
            "flank_marker_1": self.flank_marker_1,
            "flank_marker_2": self.flank_marker_2,
            "peak_marker": self.peak_marker,
            "candidate_gene": self.candidate_gene,
            "gene_id": self.gene_id,
            "assembly": self.assembly,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted genomic location string."""
        if self.chromosome and self.start_bp and self.end_bp:
            return f"{self.chromosome}:{self.start_bp}-{self.end_bp}"
        elif self.chromosome:
            return self.chromosome
        return None

    @property
    def location_cm(self) -> Optional[str]:
        """Return formatted genetic map location string (centiMorgans)."""
        if self.chromosome and self.start_cm is not None and self.end_cm is not None:
            return f"{self.chromosome}:{self.start_cm:.2f}-{self.end_cm:.2f} cM"
        return None


@dataclass
class AssociationInfo:
    """Association/GWAS data from AnimalQTLdb."""

    association_id: str
    species: str
    trait: Optional[str] = None
    trait_id: Optional[str] = None
    chromosome: Optional[str] = None
    position_bp: Optional[int] = None
    snp_id: Optional[str] = None
    snp_name: Optional[str] = None
    p_value: Optional[float] = None
    adjusted_p_value: Optional[float] = None
    effect_size: Optional[float] = None
    maf: Optional[float] = None  # Minor allele frequency
    breed: Optional[str] = None
    population_size: Optional[int] = None
    pubmed_id: Optional[str] = None
    publication: Optional[str] = None
    study_type: Optional[str] = None
    gene_id: Optional[str] = None
    candidate_gene: Optional[str] = None
    assembly: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "association_id": self.association_id,
            "species": self.species,
            "trait": self.trait,
            "trait_id": self.trait_id,
            "chromosome": self.chromosome,
            "position_bp": self.position_bp,
            "snp_id": self.snp_id,
            "snp_name": self.snp_name,
            "p_value": self.p_value,
            "adjusted_p_value": self.adjusted_p_value,
            "effect_size": self.effect_size,
            "maf": self.maf,
            "breed": self.breed,
            "population_size": self.population_size,
            "pubmed_id": self.pubmed_id,
            "publication": self.publication,
            "study_type": self.study_type,
            "gene_id": self.gene_id,
            "candidate_gene": self.candidate_gene,
            "assembly": self.assembly,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted genomic location string."""
        if self.chromosome and self.position_bp:
            return f"{self.chromosome}:{self.position_bp}"
        return None


@dataclass
class TraitInfo:
    """Trait information from AnimalQTLdb."""

    trait_id: str
    name: str
    species: Optional[str] = None
    category: Optional[str] = None
    subcategory: Optional[str] = None
    ontology_id: Optional[str] = None  # VT, LPT, or CMO ID
    ontology_name: Optional[str] = None
    description: Optional[str] = None
    qtl_count: Optional[int] = None
    association_count: Optional[int] = None
    synonyms: List[str] = field(default_factory=list)
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "trait_id": self.trait_id,
            "name": self.name,
            "species": self.species,
            "category": self.category,
            "subcategory": self.subcategory,
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
            "description": self.description,
            "qtl_count": self.qtl_count,
            "association_count": self.association_count,
            "synonyms": self.synonyms,
        }


@dataclass
class BreedInfo:
    """Breed information from AnimalQTLdb."""

    breed_id: str
    name: str
    species: Optional[str] = None
    breed_type: Optional[str] = None  # e.g., dairy, beef, layer, broiler
    country_of_origin: Optional[str] = None
    description: Optional[str] = None
    qtl_count: Optional[int] = None
    association_count: Optional[int] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "breed_id": self.breed_id,
            "name": self.name,
            "species": self.species,
            "breed_type": self.breed_type,
            "country_of_origin": self.country_of_origin,
            "description": self.description,
            "qtl_count": self.qtl_count,
            "association_count": self.association_count,
        }


@dataclass
class ChromosomeInfo:
    """Chromosome information for a species."""

    chromosome: str
    species: str
    length_bp: Optional[int] = None
    length_cm: Optional[float] = None
    qtl_count: Optional[int] = None
    gene_count: Optional[int] = None
    marker_count: Optional[int] = None
    assembly: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "chromosome": self.chromosome,
            "species": self.species,
            "length_bp": self.length_bp,
            "length_cm": self.length_cm,
            "qtl_count": self.qtl_count,
            "gene_count": self.gene_count,
            "marker_count": self.marker_count,
            "assembly": self.assembly,
        }


@dataclass
class MarkerInfo:
    """Genetic marker information from AnimalQTLdb."""

    marker_id: str
    name: str
    species: Optional[str] = None
    marker_type: Optional[str] = None  # SNP, microsatellite, etc.
    chromosome: Optional[str] = None
    position_bp: Optional[int] = None
    position_cm: Optional[float] = None
    alleles: Optional[str] = None
    flanking_sequence: Optional[str] = None
    qtl_count: Optional[int] = None
    assembly: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "marker_id": self.marker_id,
            "name": self.name,
            "species": self.species,
            "marker_type": self.marker_type,
            "chromosome": self.chromosome,
            "position_bp": self.position_bp,
            "position_cm": self.position_cm,
            "alleles": self.alleles,
            "qtl_count": self.qtl_count,
            "assembly": self.assembly,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.position_bp:
            return f"{self.chromosome}:{self.position_bp}"
        return None


@dataclass
class GeneInfo:
    """Gene information associated with QTLs."""

    gene_id: str
    symbol: str
    species: Optional[str] = None
    name: Optional[str] = None
    chromosome: Optional[str] = None
    start_bp: Optional[int] = None
    end_bp: Optional[int] = None
    strand: Optional[str] = None
    description: Optional[str] = None
    qtl_count: Optional[int] = None
    association_count: Optional[int] = None
    entrez_id: Optional[str] = None
    ensembl_id: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "species": self.species,
            "name": self.name,
            "chromosome": self.chromosome,
            "start_bp": self.start_bp,
            "end_bp": self.end_bp,
            "strand": self.strand,
            "description": self.description,
            "qtl_count": self.qtl_count,
            "association_count": self.association_count,
            "entrez_id": self.entrez_id,
            "ensembl_id": self.ensembl_id,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted genomic location string."""
        if self.chromosome and self.start_bp and self.end_bp:
            return f"{self.chromosome}:{self.start_bp}-{self.end_bp}"
        return None


@dataclass
class PublicationInfo:
    """Publication information from AnimalQTLdb."""

    pubmed_id: str
    title: Optional[str] = None
    authors: Optional[str] = None
    journal: Optional[str] = None
    year: Optional[int] = None
    species: Optional[str] = None
    qtl_count: Optional[int] = None
    association_count: Optional[int] = None
    doi: Optional[str] = None
    abstract: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "pubmed_id": self.pubmed_id,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "species": self.species,
            "qtl_count": self.qtl_count,
            "association_count": self.association_count,
            "doi": self.doi,
        }


@dataclass
class OntologyTerm:
    """Ontology term (VT, CMO, LPT) from AnimalQTLdb."""

    term_id: str
    name: str
    ontology: (
        str  # VT (Vertebrate Trait), CMO (Clinical Measurement), LPT (Livestock Product Trait)
    )
    definition: Optional[str] = None
    parent_id: Optional[str] = None
    parent_name: Optional[str] = None
    children: List[str] = field(default_factory=list)
    synonyms: List[str] = field(default_factory=list)
    qtl_count: Optional[int] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "term_id": self.term_id,
            "name": self.name,
            "ontology": self.ontology,
            "definition": self.definition,
            "parent_id": self.parent_id,
            "parent_name": self.parent_name,
            "children": self.children,
            "synonyms": self.synonyms,
            "qtl_count": self.qtl_count,
        }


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


class AnimalQTLdbError(Exception):
    """Base exception for AnimalQTLdb client errors."""

    pass


class AnimalQTLdbConnectionError(AnimalQTLdbError):
    """Connection error to AnimalQTLdb server."""

    pass


class AnimalQTLdbAPIError(AnimalQTLdbError):
    """API error from AnimalQTLdb server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class AnimalQTLdbNotFoundError(AnimalQTLdbError):
    """Resource not found error."""

    pass


class AnimalQTLdbRateLimitError(AnimalQTLdbError):
    """Rate limit exceeded error."""

    pass


class AnimalQTLdbClient:
    """
    AnimalQTLdb REST API client.

    Provides access to animal QTL and association data through the AnimalQTLdb API.

    Features:
    - QTL search by species, trait, chromosome, position
    - Association/GWAS data retrieval
    - Trait browsing and search
    - Rate limiting (5 req/sec default)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = AnimalQTLdbClient()

        # Search QTLs
        qtls = client.search_qtls(
            species="cattle",
            trait="milk yield",
            chromosome="6"
        )

        # Get specific QTL
        qtl = client.get_qtl(species="cattle", qtl_id="12345")

        # Search traits
        traits = client.search_traits(species="pig", query="growth")
    """

    def __init__(
        self,
        config: Optional[AnimalQTLdbConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize AnimalQTLdb client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or AnimalQTLdbConfig()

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
                "Accept": "application/xml, text/xml, text/html, */*",
                "User-Agent": "AgBioData-MCP-AnimalQTLdbClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized AnimalQTLdb client at {self.config.base_url}")

    def _normalize_species(self, species: Union[str, AnimalSpecies]) -> AnimalSpecies:
        """
        Normalize species input to AnimalSpecies enum.

        Args:
            species: Species name, code, or enum value

        Returns:
            AnimalSpecies enum value

        Raises:
            ValueError: If species is not recognized
        """
        if isinstance(species, AnimalSpecies):
            return species

        species_lower = species.lower().strip()

        # Check direct enum value match
        for sp in AnimalSpecies:
            if sp.value == species_lower:
                return sp

        # Check aliases
        if species_lower in SPECIES_ALIASES:
            return SPECIES_ALIASES[species_lower]

        # Check species codes
        species_upper = species.upper().strip()
        if species_upper in CODE_TO_SPECIES:
            return CODE_TO_SPECIES[species_upper]

        raise ValueError(
            f"Unknown species: {species}. "
            f"Supported species: {[sp.value for sp in AnimalSpecies]}"
        )

    def _get_species_code(self, species: Union[str, AnimalSpecies]) -> str:
        """Get the two-letter species code for API calls."""
        species_enum = self._normalize_species(species)
        return SPECIES_CODES[species_enum]

    def _build_url(self, species_code: str, endpoint: str) -> str:
        """Build full API URL for a given endpoint."""
        return f"{self.config.base_url}{self.config.api_path}/{species_code}/{endpoint}"

    def _make_request(
        self,
        url: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        parse_xml: bool = False,
        parse_tsv: bool = False,
    ) -> Any:
        """
        Make an HTTP request to the AnimalQTLdb API.

        Args:
            url: Full URL to request
            params: Query parameters
            method: HTTP method (GET or POST)
            parse_xml: Whether to parse response as XML
            parse_tsv: Whether to parse response as TSV

        Returns:
            Parsed response (XML Element, list of dicts for TSV, or raw text)

        Raises:
            AnimalQTLdbConnectionError: On connection failure
            AnimalQTLdbAPIError: On API error
            AnimalQTLdbNotFoundError: When resource not found
            AnimalQTLdbRateLimitError: When rate limited
        """
        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params, parse_xml, parse_tsv)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {url}")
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
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise AnimalQTLdbNotFoundError(f"Resource not found: {url}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise AnimalQTLdbRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                raise AnimalQTLdbAPIError(f"Bad request: {response.text[:500]}", status_code=400)

            response.raise_for_status()

            # Parse response based on expected format
            if parse_xml:
                # S314: expat>=2.4.1 blocks entity expansion; no external entities.
                result = ET.fromstring(response.content)  # noqa: S314
            elif parse_tsv:
                result = self._parse_tsv(response.text)
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise AnimalQTLdbConnectionError(f"Failed to connect to AnimalQTLdb: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise AnimalQTLdbConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise AnimalQTLdbAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except ET.ParseError as e:
            logger.error(f"XML parse error for {url}: {e}")
            raise AnimalQTLdbAPIError(f"Invalid XML response: {e}")

    def _parse_tsv(self, text: str) -> List[Dict[str, str]]:
        """Parse tab-separated values into list of dictionaries."""
        lines = text.strip().split("\n")
        if not lines:
            return []

        # First line is header
        headers = lines[0].split("\t")
        results = []

        for line in lines[1:]:
            if not line.strip():
                continue
            values = line.split("\t")
            row = {}
            for i, header in enumerate(headers):
                row[header.strip()] = values[i].strip() if i < len(values) else ""
            results.append(row)

        return results

    def _parse_qtl_from_xml(self, element: ET.Element, species: str) -> QTLInfo:
        """Parse a QTL element from XML response."""

        def get_text(tag: str, default: Optional[str] = None) -> Optional[str]:
            el = element.find(tag)
            return el.text if el is not None and el.text else default

        def get_float(tag: str) -> Optional[float]:
            text = get_text(tag)
            if text:
                try:
                    return float(text)
                except ValueError:
                    return None
            return None

        def get_int(tag: str) -> Optional[int]:
            text = get_text(tag)
            if text:
                try:
                    return int(text)
                except ValueError:
                    return None
            return None

        return QTLInfo(
            qtl_id=get_text("id") or get_text("QTL_ID") or "",
            species=species,
            symbol=get_text("symbol") or get_text("QTL_symbol"),
            trait=get_text("trait") or get_text("Trait"),
            trait_id=get_text("trait_id") or get_text("Trait_ID"),
            chromosome=get_text("chromosome") or get_text("Chr"),
            start_bp=get_int("start_bp") or get_int("Start_bp"),
            end_bp=get_int("end_bp") or get_int("End_bp"),
            start_cm=get_float("start_cM") or get_float("Start_cM"),
            end_cm=get_float("end_cM") or get_float("End_cM"),
            peak_cm=get_float("peak_cM") or get_float("Peak_cM"),
            peak_bp=get_int("peak_bp") or get_int("Peak_bp"),
            lod_score=get_float("LOD") or get_float("lod_score"),
            p_value=get_float("p_value") or get_float("P_value"),
            variance_explained=get_float("variance") or get_float("Variance"),
            additive_effect=get_float("additive") or get_float("Additive"),
            dominance_effect=get_float("dominance") or get_float("Dominance"),
            breed=get_text("breed") or get_text("Breed"),
            pubmed_id=get_text("PubMed_ID") or get_text("pubmed_id"),
            publication=get_text("publication") or get_text("Reference"),
            model=get_text("model") or get_text("Model"),
            test_statistic=get_text("test_statistic"),
            significance_level=get_text("significance"),
            flank_marker_1=get_text("flank_marker_1") or get_text("Flank_marker_1"),
            flank_marker_2=get_text("flank_marker_2") or get_text("Flank_marker_2"),
            peak_marker=get_text("peak_marker") or get_text("Peak_marker"),
            candidate_gene=get_text("candidate_gene") or get_text("Gene"),
            gene_id=get_text("gene_id") or get_text("Gene_ID"),
            assembly=get_text("assembly") or get_text("Map_build"),
            notes=get_text("notes") or get_text("Notes"),
            raw_data={child.tag: child.text for child in element},
        )

    def _parse_qtl_from_dict(self, data: Dict[str, str], species: str) -> QTLInfo:
        """Parse a QTL from a dictionary (TSV row)."""

        def get_float(key: str) -> Optional[float]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return float(val)
                except ValueError:
                    return None
            return None

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        # Handle various column naming conventions
        qtl_id = data.get("QTL_ID") or data.get("qtl_id") or data.get("ID") or data.get("id") or ""

        return QTLInfo(
            qtl_id=qtl_id,
            species=species,
            symbol=data.get("QTL_symbol") or data.get("Symbol"),
            trait=data.get("Trait") or data.get("trait_name"),
            trait_id=data.get("Trait_ID") or data.get("trait_id"),
            chromosome=data.get("Chr") or data.get("Chromosome"),
            start_bp=get_int("Start_bp") or get_int("start"),
            end_bp=get_int("End_bp") or get_int("end"),
            start_cm=get_float("Start_cM"),
            end_cm=get_float("End_cM"),
            peak_cm=get_float("Peak_cM"),
            peak_bp=get_int("Peak_bp"),
            lod_score=get_float("LOD"),
            p_value=get_float("P_value") or get_float("p_value"),
            variance_explained=get_float("Variance") or get_float("R2"),
            additive_effect=get_float("Additive"),
            dominance_effect=get_float("Dominance"),
            breed=data.get("Breed") or data.get("breed"),
            pubmed_id=data.get("PubMed_ID") or data.get("PMID"),
            publication=data.get("Reference") or data.get("Publication"),
            model=data.get("Model"),
            flank_marker_1=data.get("Flank_marker_1"),
            flank_marker_2=data.get("Flank_marker_2"),
            peak_marker=data.get("Peak_marker"),
            candidate_gene=data.get("Gene") or data.get("Candidate_gene"),
            gene_id=data.get("Gene_ID"),
            assembly=data.get("Map_build") or data.get("Assembly"),
            raw_data=data,
        )

    def _parse_association_from_dict(self, data: Dict[str, str], species: str) -> AssociationInfo:
        """Parse an association record from a dictionary."""

        def get_float(key: str) -> Optional[float]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return float(val)
                except ValueError:
                    return None
            return None

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        association_id = data.get("Association_ID") or data.get("assoc_id") or data.get("ID") or ""

        return AssociationInfo(
            association_id=association_id,
            species=species,
            trait=data.get("Trait") or data.get("trait_name"),
            trait_id=data.get("Trait_ID"),
            chromosome=data.get("Chr") or data.get("Chromosome"),
            position_bp=get_int("Position") or get_int("pos_bp"),
            snp_id=data.get("SNP_ID") or data.get("rs_id"),
            snp_name=data.get("SNP_name") or data.get("Marker"),
            p_value=get_float("P_value") or get_float("pvalue"),
            adjusted_p_value=get_float("Adj_P_value"),
            effect_size=get_float("Effect") or get_float("Beta"),
            maf=get_float("MAF"),
            breed=data.get("Breed") or data.get("Population"),
            population_size=get_int("Sample_size") or get_int("N"),
            pubmed_id=data.get("PubMed_ID") or data.get("PMID"),
            publication=data.get("Reference"),
            study_type=data.get("Study_type") or data.get("Type"),
            gene_id=data.get("Gene_ID"),
            candidate_gene=data.get("Gene") or data.get("Candidate_gene"),
            assembly=data.get("Assembly") or data.get("Map_build"),
            raw_data=data,
        )

    def _parse_breed_from_dict(self, data: Dict[str, str], species: str) -> BreedInfo:
        """Parse a breed record from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        breed_id = data.get("Breed_ID") or data.get("breed_id") or data.get("ID") or ""
        name = data.get("Breed") or data.get("breed_name") or data.get("Name") or ""

        return BreedInfo(
            breed_id=breed_id,
            name=name,
            species=species,
            breed_type=data.get("Type") or data.get("breed_type"),
            country_of_origin=data.get("Country") or data.get("Origin"),
            description=data.get("Description"),
            qtl_count=get_int("QTL_count") or get_int("n_QTL"),
            association_count=get_int("Assoc_count"),
            raw_data=data,
        )

    def _parse_chromosome_from_dict(self, data: Dict[str, str], species: str) -> ChromosomeInfo:
        """Parse a chromosome record from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        def get_float(key: str) -> Optional[float]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return float(val)
                except ValueError:
                    return None
            return None

        chromosome = data.get("Chr") or data.get("Chromosome") or data.get("chr") or ""

        return ChromosomeInfo(
            chromosome=chromosome,
            species=species,
            length_bp=get_int("Length_bp") or get_int("length"),
            length_cm=get_float("Length_cM"),
            qtl_count=get_int("QTL_count") or get_int("n_QTL"),
            gene_count=get_int("Gene_count"),
            marker_count=get_int("Marker_count"),
            assembly=data.get("Assembly") or data.get("Map_build"),
            raw_data=data,
        )

    def _parse_marker_from_dict(self, data: Dict[str, str], species: str) -> MarkerInfo:
        """Parse a marker record from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        def get_float(key: str) -> Optional[float]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return float(val)
                except ValueError:
                    return None
            return None

        marker_id = data.get("Marker_ID") or data.get("marker_id") or data.get("ID") or ""
        name = data.get("Marker") or data.get("marker_name") or data.get("Name") or ""

        return MarkerInfo(
            marker_id=marker_id,
            name=name,
            species=species,
            marker_type=data.get("Type") or data.get("marker_type"),
            chromosome=data.get("Chr") or data.get("Chromosome"),
            position_bp=get_int("Position_bp") or get_int("pos"),
            position_cm=get_float("Position_cM") or get_float("cM"),
            alleles=data.get("Alleles"),
            flanking_sequence=data.get("Flanking_seq"),
            qtl_count=get_int("QTL_count"),
            assembly=data.get("Assembly") or data.get("Map_build"),
            raw_data=data,
        )

    def _parse_gene_from_dict(self, data: Dict[str, str], species: str) -> GeneInfo:
        """Parse a gene record from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        gene_id = data.get("Gene_ID") or data.get("gene_id") or data.get("ID") or ""
        symbol = data.get("Symbol") or data.get("Gene") or data.get("gene_symbol") or ""

        return GeneInfo(
            gene_id=gene_id,
            symbol=symbol,
            species=species,
            name=data.get("Name") or data.get("gene_name"),
            chromosome=data.get("Chr") or data.get("Chromosome"),
            start_bp=get_int("Start_bp") or get_int("start"),
            end_bp=get_int("End_bp") or get_int("end"),
            strand=data.get("Strand"),
            description=data.get("Description"),
            qtl_count=get_int("QTL_count") or get_int("n_QTL"),
            association_count=get_int("Assoc_count"),
            entrez_id=data.get("Entrez_ID") or data.get("NCBI_ID"),
            ensembl_id=data.get("Ensembl_ID"),
            raw_data=data,
        )

    def _parse_publication_from_dict(self, data: Dict[str, str], species: str) -> PublicationInfo:
        """Parse a publication record from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        pubmed_id = data.get("PubMed_ID") or data.get("PMID") or data.get("pubmed_id") or ""

        return PublicationInfo(
            pubmed_id=pubmed_id,
            title=data.get("Title"),
            authors=data.get("Authors") or data.get("Author"),
            journal=data.get("Journal"),
            year=get_int("Year"),
            species=species,
            qtl_count=get_int("QTL_count") or get_int("n_QTL"),
            association_count=get_int("Assoc_count"),
            doi=data.get("DOI"),
            abstract=data.get("Abstract"),
            raw_data=data,
        )

    def _parse_ontology_from_dict(self, data: Dict[str, str]) -> OntologyTerm:
        """Parse an ontology term from a dictionary."""

        def get_int(key: str) -> Optional[int]:
            val = data.get(key, "").strip()
            if val:
                try:
                    return int(val)
                except ValueError:
                    return None
            return None

        term_id = data.get("Term_ID") or data.get("Ontology_ID") or data.get("ID") or ""
        name = data.get("Term") or data.get("Name") or data.get("term_name") or ""

        # Determine ontology type from ID prefix
        ontology = "unknown"
        if term_id.startswith("VT:"):
            ontology = "VT"
        elif term_id.startswith("CMO:"):
            ontology = "CMO"
        elif term_id.startswith("LPT:"):
            ontology = "LPT"
        elif data.get("Ontology"):
            ontology = data.get("Ontology", "")

        # Parse synonyms if present
        synonyms_str = data.get("Synonyms") or data.get("synonyms") or ""
        synonyms = [s.strip() for s in synonyms_str.split(";") if s.strip()]

        return OntologyTerm(
            term_id=term_id,
            name=name,
            ontology=ontology,
            definition=data.get("Definition") or data.get("Def"),
            parent_id=data.get("Parent_ID"),
            parent_name=data.get("Parent"),
            synonyms=synonyms,
            qtl_count=get_int("QTL_count"),
            raw_data=data,
        )

    # =========================================================================
    # Information Endpoints
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the AnimalQTLdb server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            response = self.session.get(f"{self.config.base_url}/QTLdb/", timeout=10)
            return response.status_code == 200
        except Exception:
            return False

    def get_species_list(self) -> List[Dict[str, str]]:
        """
        Get list of supported species.

        Returns:
            List of species information dictionaries
        """
        species_info = []
        for species in AnimalSpecies:
            species_info.append(
                {
                    "species": species.value,
                    "code": SPECIES_CODES[species],
                    "url": f"{self.config.base_url}/QTLdb/{species.value}",
                }
            )
        return species_info

    def get_database_stats(self, species: Union[str, AnimalSpecies]) -> Dict[str, Any]:
        """
        Get database statistics for a species.

        Args:
            species: Species name or enum

        Returns:
            Dictionary with QTL counts, trait counts, etc.
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        url = self._build_url(species_code, "summary")
        try:
            text = self._make_request(url)

            # Parse statistics from HTML response
            # This is a best-effort extraction from the summary page
            stats = {
                "species": species_enum.value,
                "species_code": species_code,
            }

            # Try to extract QTL counts using regex patterns
            qtl_match = re.search(r"(\d+(?:,\d+)*)\s*QTL", text)
            if qtl_match:
                stats["qtl_count"] = int(qtl_match.group(1).replace(",", ""))

            trait_match = re.search(r"(\d+(?:,\d+)*)\s*trait", text, re.IGNORECASE)
            if trait_match:
                stats["trait_count"] = int(trait_match.group(1).replace(",", ""))

            pub_match = re.search(r"(\d+(?:,\d+)*)\s*publication", text, re.IGNORECASE)
            if pub_match:
                stats["publication_count"] = int(pub_match.group(1).replace(",", ""))

            return stats
        except AnimalQTLdbError:
            return {
                "species": species_enum.value,
                "species_code": species_code,
                "error": "Could not retrieve statistics",
            }

    # =========================================================================
    # QTL Search and Retrieval
    # =========================================================================

    def search_qtls(
        self,
        species: Union[str, AnimalSpecies],
        trait: Optional[str] = None,
        trait_id: Optional[str] = None,
        chromosome: Optional[str] = None,
        start_bp: Optional[int] = None,
        end_bp: Optional[int] = None,
        breed: Optional[str] = None,
        gene: Optional[str] = None,
        pubmed_id: Optional[str] = None,
        limit: int = 1000,
    ) -> List[QTLInfo]:
        """
        Search for QTLs by various criteria.

        Args:
            species: Species name or enum (required)
            trait: Trait name or partial name to search
            trait_id: Specific trait ID
            chromosome: Chromosome name (e.g., "1", "X")
            start_bp: Start position in base pairs
            end_bp: End position in base pairs
            breed: Breed name to filter by
            gene: Gene symbol to search near
            pubmed_id: PubMed ID to filter by
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects

        Example:
            # Search for milk yield QTLs on chromosome 6 in cattle
            qtls = client.search_qtls(
                species="cattle",
                trait="milk yield",
                chromosome="6"
            )
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        # Build query parameters
        params: Dict[str, Any] = {}

        if trait:
            params["trait"] = trait
        if trait_id:
            params["trait_ID"] = trait_id
        if chromosome:
            params["chr"] = chromosome
        if start_bp is not None:
            params["start"] = start_bp
        if end_bp is not None:
            params["end"] = end_bp
        if breed:
            params["breed"] = breed
        if gene:
            params["gene"] = gene
        if pubmed_id:
            params["pubmed"] = pubmed_id

        params["format"] = "tsv"
        params["limit"] = limit

        # Try the search endpoint
        url = self._build_url(species_code, "search")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            qtls = []
            for row in data[:limit]:
                qtl = self._parse_qtl_from_dict(row, species_enum.value)
                if qtl.qtl_id:  # Only include valid QTLs
                    qtls.append(qtl)
            return qtls
        except AnimalQTLdbError as e:
            logger.warning(f"TSV search failed, trying XML format: {e}")

            # Try XML format as fallback
            params["format"] = "xml"
            try:
                root = self._make_request(url, params=params, parse_xml=True)
                qtls = []
                for qtl_elem in root.findall(".//QTL"):
                    qtl = self._parse_qtl_from_xml(qtl_elem, species_enum.value)
                    if qtl.qtl_id:
                        qtls.append(qtl)
                return qtls[:limit]
            except AnimalQTLdbError:
                logger.error(f"Failed to search QTLs for {species_enum.value}")
                return []

    def search_qtls_by_region(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: str,
        start_bp: int,
        end_bp: int,
        limit: int = 1000,
    ) -> List[QTLInfo]:
        """
        Search for QTLs in a genomic region.

        Args:
            species: Species name or enum
            chromosome: Chromosome name
            start_bp: Start position in base pairs
            end_bp: End position in base pairs
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects overlapping the region
        """
        return self.search_qtls(
            species=species,
            chromosome=chromosome,
            start_bp=start_bp,
            end_bp=end_bp,
            limit=limit,
        )

    def get_qtl(self, species: Union[str, AnimalSpecies], qtl_id: str) -> QTLInfo:
        """
        Get detailed information about a specific QTL.

        Args:
            species: Species name or enum
            qtl_id: QTL identifier

        Returns:
            QTLInfo object with full details

        Raises:
            AnimalQTLdbNotFoundError: If QTL not found
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        # Try to get QTL details
        url = self._build_url(species_code, "qdetails")
        params = {"QTL_ID": qtl_id, "format": "xml"}

        try:
            root = self._make_request(url, params=params, parse_xml=True)
            qtl_elem = root.find(".//QTL")
            if qtl_elem is not None:
                return self._parse_qtl_from_xml(qtl_elem, species_enum.value)
            raise AnimalQTLdbNotFoundError(f"QTL {qtl_id} not found")
        except ET.ParseError:
            # Try TSV format
            params["format"] = "tsv"
            data = self._make_request(url, params=params, parse_tsv=True)
            if data:
                return self._parse_qtl_from_dict(data[0], species_enum.value)
            raise AnimalQTLdbNotFoundError(f"QTL {qtl_id} not found")

    def get_qtls_by_chromosome(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: str,
        limit: int = 5000,
    ) -> List[QTLInfo]:
        """
        Get all QTLs on a specific chromosome.

        Args:
            species: Species name or enum
            chromosome: Chromosome name
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        return self.search_qtls(
            species=species,
            chromosome=chromosome,
            limit=limit,
        )

    def get_qtls_by_trait(
        self,
        species: Union[str, AnimalSpecies],
        trait: str,
        limit: int = 1000,
    ) -> List[QTLInfo]:
        """
        Get all QTLs for a specific trait.

        Args:
            species: Species name or enum
            trait: Trait name or partial name
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        return self.search_qtls(
            species=species,
            trait=trait,
            limit=limit,
        )

    # =========================================================================
    # Association/GWAS Data
    # =========================================================================

    def search_associations(
        self,
        species: Union[str, AnimalSpecies],
        trait: Optional[str] = None,
        trait_id: Optional[str] = None,
        chromosome: Optional[str] = None,
        position_bp: Optional[int] = None,
        range_bp: int = 50000,
        snp_id: Optional[str] = None,
        gene: Optional[str] = None,
        p_value_threshold: Optional[float] = None,
        limit: int = 1000,
    ) -> List[AssociationInfo]:
        """
        Search for association/GWAS data.

        Args:
            species: Species name or enum
            trait: Trait name to search
            trait_id: Specific trait ID
            chromosome: Chromosome name
            position_bp: Position in base pairs (searches +/- range_bp)
            range_bp: Range around position to search (default 50kb)
            snp_id: SNP rs ID to search
            gene: Gene symbol to search near
            p_value_threshold: Maximum p-value to include
            limit: Maximum number of results

        Returns:
            List of AssociationInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"type": "association"}

        if trait:
            params["trait"] = trait
        if trait_id:
            params["trait_ID"] = trait_id
        if chromosome:
            params["chr"] = chromosome
        if position_bp is not None:
            params["start"] = position_bp - range_bp
            params["end"] = position_bp + range_bp
        if snp_id:
            params["snp"] = snp_id
        if gene:
            params["gene"] = gene

        params["format"] = "tsv"
        params["limit"] = limit

        url = self._build_url(species_code, "search")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            associations = []
            for row in data[:limit]:
                assoc = self._parse_association_from_dict(row, species_enum.value)
                # Apply p-value filter if specified
                if p_value_threshold and assoc.p_value:
                    if assoc.p_value > p_value_threshold:
                        continue
                if assoc.association_id:
                    associations.append(assoc)
            return associations
        except AnimalQTLdbError as e:
            logger.warning(f"Association search failed: {e}")
            return []

    def get_associations_by_snp(
        self,
        species: Union[str, AnimalSpecies],
        snp_id: str,
        limit: int = 100,
    ) -> List[AssociationInfo]:
        """
        Get association data for a specific SNP.

        Args:
            species: Species name or enum
            snp_id: SNP identifier (e.g., rs ID)
            limit: Maximum number of results

        Returns:
            List of AssociationInfo objects
        """
        return self.search_associations(
            species=species,
            snp_id=snp_id,
            limit=limit,
        )

    def get_associations_by_gene(
        self,
        species: Union[str, AnimalSpecies],
        gene: str,
        limit: int = 500,
    ) -> List[AssociationInfo]:
        """
        Get association data near a gene.

        Args:
            species: Species name or enum
            gene: Gene symbol
            limit: Maximum number of results

        Returns:
            List of AssociationInfo objects
        """
        return self.search_associations(
            species=species,
            gene=gene,
            limit=limit,
        )

    # =========================================================================
    # Trait Search and Browsing
    # =========================================================================

    def search_traits(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        category: Optional[str] = None,
        limit: int = 500,
    ) -> List[TraitInfo]:
        """
        Search for traits in the database.

        Args:
            species: Species name or enum
            query: Search query for trait name
            category: Trait category to filter by
            limit: Maximum number of results

        Returns:
            List of TraitInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {}
        if query:
            params["search"] = query
        if category:
            params["category"] = category
        params["format"] = "tsv"

        url = self._build_url(species_code, "traits")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            traits = []
            for row in data[:limit]:
                trait_id = row.get("Trait_ID") or row.get("trait_id") or ""
                name = row.get("Trait") or row.get("trait_name") or ""

                if not trait_id and not name:
                    continue

                def get_int(key: str, row: Dict[str, Any] = row) -> Optional[int]:
                    val = row.get(key, "").strip()
                    if val:
                        try:
                            return int(val)
                        except ValueError:
                            return None
                    return None

                traits.append(
                    TraitInfo(
                        trait_id=trait_id,
                        name=name,
                        species=species_enum.value,
                        category=row.get("Category") or row.get("class"),
                        subcategory=row.get("Subcategory"),
                        ontology_id=row.get("Ontology_ID") or row.get("VT_ID"),
                        ontology_name=row.get("Ontology") or row.get("VT_name"),
                        description=row.get("Description"),
                        qtl_count=get_int("QTL_count") or get_int("n_QTL"),
                        association_count=get_int("Assoc_count"),
                        raw_data=row,
                    )
                )
            return traits
        except AnimalQTLdbError as e:
            logger.warning(f"Trait search failed: {e}")
            return []

    def get_trait(
        self,
        species: Union[str, AnimalSpecies],
        trait_id: str,
    ) -> TraitInfo:
        """
        Get detailed information about a specific trait.

        Args:
            species: Species name or enum
            trait_id: Trait identifier

        Returns:
            TraitInfo object with details

        Raises:
            AnimalQTLdbNotFoundError: If trait not found
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        url = self._build_url(species_code, "trait")
        params = {"trait_ID": trait_id, "format": "tsv"}

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            if data:
                row = data[0]

                def get_int(key: str, row: Dict[str, Any] = row) -> Optional[int]:
                    val = row.get(key, "").strip()
                    if val:
                        try:
                            return int(val)
                        except ValueError:
                            return None
                    return None

                return TraitInfo(
                    trait_id=trait_id,
                    name=row.get("Trait") or row.get("trait_name") or "",
                    species=species_enum.value,
                    category=row.get("Category"),
                    subcategory=row.get("Subcategory"),
                    ontology_id=row.get("Ontology_ID") or row.get("VT_ID"),
                    ontology_name=row.get("Ontology"),
                    description=row.get("Description"),
                    qtl_count=get_int("QTL_count"),
                    association_count=get_int("Assoc_count"),
                    raw_data=row,
                )
            raise AnimalQTLdbNotFoundError(f"Trait {trait_id} not found")
        except AnimalQTLdbError:
            raise AnimalQTLdbNotFoundError(f"Trait {trait_id} not found")

    def get_trait_categories(
        self,
        species: Union[str, AnimalSpecies],
    ) -> List[Dict[str, Any]]:
        """
        Get list of trait categories for a species.

        Args:
            species: Species name or enum

        Returns:
            List of category dictionaries with name and count
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        url = self._build_url(species_code, "traitclass")

        try:
            data = self._make_request(url, parse_tsv=True)
            categories = []
            for row in data:
                cat_name = row.get("Category") or row.get("class") or ""
                if cat_name:
                    count_str = row.get("Count") or row.get("n_traits") or "0"
                    try:
                        count = int(count_str)
                    except ValueError:
                        count = 0
                    categories.append(
                        {
                            "name": cat_name,
                            "trait_count": count,
                        }
                    )
            return categories
        except AnimalQTLdbError:
            return []

    # =========================================================================
    # Breed Methods
    # =========================================================================

    def search_breeds(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        breed_type: Optional[str] = None,
        limit: int = 500,
    ) -> List[BreedInfo]:
        """
        Search for breeds in the database.

        Args:
            species: Species name or enum
            query: Search query for breed name
            breed_type: Type of breed (e.g., dairy, beef, layer, broiler)
            limit: Maximum number of results

        Returns:
            List of BreedInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": "tsv"}
        if query:
            params["search"] = query
        if breed_type:
            params["type"] = breed_type

        url = self._build_url(species_code, "breeds")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            breeds = []
            for row in data[:limit]:
                breed = self._parse_breed_from_dict(row, species_enum.value)
                if breed.name or breed.breed_id:
                    breeds.append(breed)
            return breeds
        except AnimalQTLdbError as e:
            logger.warning(f"Breed search failed: {e}")
            return []

    def get_breed(
        self,
        species: Union[str, AnimalSpecies],
        breed_name: str,
    ) -> Optional[BreedInfo]:
        """
        Get information about a specific breed.

        Args:
            species: Species name or enum
            breed_name: Name of the breed

        Returns:
            BreedInfo object or None if not found
        """
        breeds = self.search_breeds(species=species, query=breed_name, limit=10)
        # Return exact match or closest match
        for breed in breeds:
            if breed.name.lower() == breed_name.lower():
                return breed
        return breeds[0] if breeds else None

    def get_qtls_by_breed(
        self,
        species: Union[str, AnimalSpecies],
        breed: str,
        trait: Optional[str] = None,
        limit: int = 1000,
    ) -> List[QTLInfo]:
        """
        Get QTLs identified in a specific breed.

        Args:
            species: Species name or enum
            breed: Breed name
            trait: Optional trait to filter by
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        return self.search_qtls(
            species=species,
            breed=breed,
            trait=trait,
            limit=limit,
        )

    def compare_breeds(
        self,
        species: Union[str, AnimalSpecies],
        breed1: str,
        breed2: str,
        trait: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare QTL data between two breeds.

        Args:
            species: Species name or enum
            breed1: First breed name
            breed2: Second breed name
            trait: Optional trait to focus comparison on

        Returns:
            Dictionary with comparison results
        """
        qtls1 = self.get_qtls_by_breed(species, breed1, trait=trait, limit=5000)
        qtls2 = self.get_qtls_by_breed(species, breed2, trait=trait, limit=5000)

        # Get traits from each breed
        traits1 = set(q.trait for q in qtls1 if q.trait)
        traits2 = set(q.trait for q in qtls2 if q.trait)

        # Get chromosomes with QTLs
        chrs1 = set(q.chromosome for q in qtls1 if q.chromosome)
        chrs2 = set(q.chromosome for q in qtls2 if q.chromosome)

        return {
            "breed1": {
                "name": breed1,
                "qtl_count": len(qtls1),
                "trait_count": len(traits1),
                "chromosomes": sorted(chrs1),
            },
            "breed2": {
                "name": breed2,
                "qtl_count": len(qtls2),
                "trait_count": len(traits2),
                "chromosomes": sorted(chrs2),
            },
            "shared_traits": sorted(traits1 & traits2),
            "unique_to_breed1": sorted(traits1 - traits2),
            "unique_to_breed2": sorted(traits2 - traits1),
            "shared_chromosomes": sorted(chrs1 & chrs2),
        }

    # =========================================================================
    # Chromosome and Genomic Region Methods
    # =========================================================================

    def get_chromosomes(
        self,
        species: Union[str, AnimalSpecies],
    ) -> List[ChromosomeInfo]:
        """
        Get list of chromosomes for a species.

        Args:
            species: Species name or enum

        Returns:
            List of ChromosomeInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        url = self._build_url(species_code, "chromosomes")

        try:
            data = self._make_request(url, params={"format": "tsv"}, parse_tsv=True)
            chromosomes = []
            for row in data:
                chrom = self._parse_chromosome_from_dict(row, species_enum.value)
                if chrom.chromosome:
                    chromosomes.append(chrom)
            return chromosomes
        except AnimalQTLdbError:
            # Return basic chromosome list if endpoint not available
            standard_chroms = []
            # Most livestock have ~30 autosomes + sex chromosomes
            for i in range(1, 30):
                standard_chroms.append(
                    ChromosomeInfo(
                        chromosome=str(i),
                        species=species_enum.value,
                    )
                )
            standard_chroms.extend(
                [
                    ChromosomeInfo(chromosome="X", species=species_enum.value),
                    ChromosomeInfo(chromosome="Y", species=species_enum.value),
                ]
            )
            return standard_chroms

    def get_chromosome_qtl_density(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: str,
        bin_size: int = 1000000,
    ) -> List[Dict[str, Any]]:
        """
        Calculate QTL density along a chromosome.

        Args:
            species: Species name or enum
            chromosome: Chromosome name
            bin_size: Size of bins in base pairs (default 1 Mb)

        Returns:
            List of bins with QTL counts
        """
        qtls = self.get_qtls_by_chromosome(species, chromosome, limit=10000)

        if not qtls:
            return []

        # Find chromosome extent
        positions = []
        for qtl in qtls:
            if qtl.start_bp:
                positions.append(qtl.start_bp)
            if qtl.end_bp:
                positions.append(qtl.end_bp)
            if qtl.peak_bp:
                positions.append(qtl.peak_bp)

        if not positions:
            return []

        min_pos = min(positions)
        max_pos = max(positions)

        # Create bins
        bins = []
        current_pos = (min_pos // bin_size) * bin_size
        while current_pos <= max_pos:
            bin_start = current_pos
            bin_end = current_pos + bin_size
            # Count QTLs overlapping this bin
            count = 0
            for qtl in qtls:
                qtl_start = qtl.start_bp or qtl.peak_bp or 0
                qtl_end = qtl.end_bp or qtl.peak_bp or qtl_start
                if qtl_start <= bin_end and qtl_end >= bin_start:
                    count += 1
            bins.append(
                {
                    "chromosome": chromosome,
                    "start": bin_start,
                    "end": bin_end,
                    "qtl_count": count,
                }
            )
            current_pos += bin_size

        return bins

    def get_qtl_hotspots(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: Optional[str] = None,
        min_qtls: int = 5,
        window_size: int = 5000000,
    ) -> List[Dict[str, Any]]:
        """
        Identify QTL hotspots (regions with many QTLs).

        Args:
            species: Species name or enum
            chromosome: Optional chromosome to search (all if None)
            min_qtls: Minimum QTLs to be considered a hotspot
            window_size: Size of sliding window in bp

        Returns:
            List of hotspot regions
        """
        if chromosome:
            chromosomes = [chromosome]
        else:
            chrom_info = self.get_chromosomes(species)
            chromosomes = [c.chromosome for c in chrom_info if c.chromosome]

        hotspots = []
        for chrom in chromosomes:
            bins = self.get_chromosome_qtl_density(species, chrom, bin_size=window_size)
            for bin_data in bins:
                if bin_data["qtl_count"] >= min_qtls:
                    hotspots.append(bin_data)

        # Sort by QTL count descending
        hotspots.sort(key=lambda x: x["qtl_count"], reverse=True)
        return hotspots

    # =========================================================================
    # Marker Methods
    # =========================================================================

    def search_markers(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        chromosome: Optional[str] = None,
        marker_type: Optional[str] = None,
        limit: int = 500,
    ) -> List[MarkerInfo]:
        """
        Search for genetic markers.

        Args:
            species: Species name or enum
            query: Search query for marker name
            chromosome: Filter by chromosome
            marker_type: Filter by marker type (SNP, microsatellite, etc.)
            limit: Maximum number of results

        Returns:
            List of MarkerInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": "tsv"}
        if query:
            params["search"] = query
        if chromosome:
            params["chr"] = chromosome
        if marker_type:
            params["type"] = marker_type

        url = self._build_url(species_code, "markers")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            markers = []
            for row in data[:limit]:
                marker = self._parse_marker_from_dict(row, species_enum.value)
                if marker.name or marker.marker_id:
                    markers.append(marker)
            return markers
        except AnimalQTLdbError as e:
            logger.warning(f"Marker search failed: {e}")
            return []

    def get_flanking_markers(
        self,
        species: Union[str, AnimalSpecies],
        qtl_id: str,
    ) -> Dict[str, Optional[MarkerInfo]]:
        """
        Get flanking markers for a QTL.

        Args:
            species: Species name or enum
            qtl_id: QTL identifier

        Returns:
            Dictionary with 'left', 'right', and 'peak' marker info
        """
        qtl = self.get_qtl(species, qtl_id)

        result: Dict[str, Optional[MarkerInfo]] = {
            "left": None,
            "right": None,
            "peak": None,
        }

        if qtl.flank_marker_1:
            markers = self.search_markers(species, query=qtl.flank_marker_1, limit=1)
            if markers:
                result["left"] = markers[0]

        if qtl.flank_marker_2:
            markers = self.search_markers(species, query=qtl.flank_marker_2, limit=1)
            if markers:
                result["right"] = markers[0]

        if qtl.peak_marker:
            markers = self.search_markers(species, query=qtl.peak_marker, limit=1)
            if markers:
                result["peak"] = markers[0]

        return result

    def get_markers_in_region(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: str,
        start_bp: int,
        end_bp: int,
        limit: int = 500,
    ) -> List[MarkerInfo]:
        """
        Get markers within a genomic region.

        Args:
            species: Species name or enum
            chromosome: Chromosome name
            start_bp: Start position
            end_bp: End position
            limit: Maximum number of results

        Returns:
            List of MarkerInfo objects
        """
        markers = self.search_markers(
            species=species,
            chromosome=chromosome,
            limit=limit * 2,  # Get extra to filter
        )

        # Filter by position
        filtered = []
        for marker in markers:
            if marker.position_bp:
                if start_bp <= marker.position_bp <= end_bp:
                    filtered.append(marker)

        return filtered[:limit]

    # =========================================================================
    # Gene Methods
    # =========================================================================

    def search_genes(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        chromosome: Optional[str] = None,
        with_qtls: bool = False,
        limit: int = 500,
    ) -> List[GeneInfo]:
        """
        Search for genes.

        Args:
            species: Species name or enum
            query: Search query for gene symbol or name
            chromosome: Filter by chromosome
            with_qtls: Only return genes associated with QTLs
            limit: Maximum number of results

        Returns:
            List of GeneInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": "tsv"}
        if query:
            params["search"] = query
        if chromosome:
            params["chr"] = chromosome
        if with_qtls:
            params["qtl"] = "yes"

        url = self._build_url(species_code, "genes")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            genes = []
            for row in data[:limit]:
                gene = self._parse_gene_from_dict(row, species_enum.value)
                if gene.symbol or gene.gene_id:
                    genes.append(gene)
            return genes
        except AnimalQTLdbError as e:
            logger.warning(f"Gene search failed: {e}")
            return []

    def get_gene(
        self,
        species: Union[str, AnimalSpecies],
        gene_symbol: str,
    ) -> Optional[GeneInfo]:
        """
        Get information about a specific gene.

        Args:
            species: Species name or enum
            gene_symbol: Gene symbol

        Returns:
            GeneInfo object or None if not found
        """
        genes = self.search_genes(species=species, query=gene_symbol, limit=10)
        for gene in genes:
            if gene.symbol.lower() == gene_symbol.lower():
                return gene
        return genes[0] if genes else None

    def get_qtls_by_gene(
        self,
        species: Union[str, AnimalSpecies],
        gene_symbol: str,
        include_nearby: bool = True,
        nearby_range: int = 100000,
        limit: int = 500,
    ) -> List[QTLInfo]:
        """
        Get QTLs associated with or near a gene.

        Args:
            species: Species name or enum
            gene_symbol: Gene symbol
            include_nearby: Include QTLs near the gene (not just overlapping)
            nearby_range: Range in bp to search for nearby QTLs
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        # First try direct gene search
        qtls = self.search_qtls(species=species, gene=gene_symbol, limit=limit)

        if include_nearby:
            # Get gene location
            gene = self.get_gene(species, gene_symbol)
            if gene and gene.chromosome and gene.start_bp and gene.end_bp:
                # Search for QTLs in region
                nearby_qtls = self.search_qtls_by_region(
                    species=species,
                    chromosome=gene.chromosome,
                    start_bp=gene.start_bp - nearby_range,
                    end_bp=gene.end_bp + nearby_range,
                    limit=limit,
                )
                # Merge results (avoid duplicates)
                qtl_ids = {q.qtl_id for q in qtls}
                for qtl in nearby_qtls:
                    if qtl.qtl_id not in qtl_ids:
                        qtls.append(qtl)
                        qtl_ids.add(qtl.qtl_id)

        return qtls[:limit]

    def get_candidate_genes(
        self,
        species: Union[str, AnimalSpecies],
        qtl_id: str,
    ) -> List[GeneInfo]:
        """
        Get candidate genes for a QTL.

        Args:
            species: Species name or enum
            qtl_id: QTL identifier

        Returns:
            List of GeneInfo objects
        """
        qtl = self.get_qtl(species, qtl_id)

        genes = []
        # If QTL has a candidate gene listed
        if qtl.candidate_gene:
            gene = self.get_gene(species, qtl.candidate_gene)
            if gene:
                genes.append(gene)

        # Search for genes in QTL region
        if qtl.chromosome and qtl.start_bp and qtl.end_bp:
            region_genes = self.search_genes(
                species=species,
                chromosome=qtl.chromosome,
                limit=100,
            )
            for gene in region_genes:
                if gene.start_bp and gene.end_bp:
                    # Check overlap
                    if gene.start_bp <= qtl.end_bp and gene.end_bp >= qtl.start_bp:
                        if gene.gene_id not in [g.gene_id for g in genes]:
                            genes.append(gene)

        return genes

    # =========================================================================
    # Publication Methods
    # =========================================================================

    def search_publications(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        author: Optional[str] = None,
        year: Optional[int] = None,
        pubmed_id: Optional[str] = None,
        limit: int = 100,
    ) -> List[PublicationInfo]:
        """
        Search for publications.

        Args:
            species: Species name or enum
            query: Search query for title or keywords
            author: Author name to search
            year: Publication year
            pubmed_id: PubMed ID
            limit: Maximum number of results

        Returns:
            List of PublicationInfo objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": "tsv"}
        if query:
            params["search"] = query
        if author:
            params["author"] = author
        if year:
            params["year"] = year
        if pubmed_id:
            params["pubmed"] = pubmed_id

        url = self._build_url(species_code, "publications")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            publications = []
            for row in data[:limit]:
                pub = self._parse_publication_from_dict(row, species_enum.value)
                if pub.pubmed_id or pub.title:
                    publications.append(pub)
            return publications
        except AnimalQTLdbError as e:
            logger.warning(f"Publication search failed: {e}")
            return []

    def get_publication(
        self,
        species: Union[str, AnimalSpecies],
        pubmed_id: str,
    ) -> Optional[PublicationInfo]:
        """
        Get publication by PubMed ID.

        Args:
            species: Species name or enum
            pubmed_id: PubMed identifier

        Returns:
            PublicationInfo object or None if not found
        """
        pubs = self.search_publications(species=species, pubmed_id=pubmed_id, limit=1)
        return pubs[0] if pubs else None

    def get_qtls_by_publication(
        self,
        species: Union[str, AnimalSpecies],
        pubmed_id: str,
        limit: int = 500,
    ) -> List[QTLInfo]:
        """
        Get QTLs from a specific publication.

        Args:
            species: Species name or enum
            pubmed_id: PubMed identifier
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        return self.search_qtls(
            species=species,
            pubmed_id=pubmed_id,
            limit=limit,
        )

    # =========================================================================
    # Ontology Methods
    # =========================================================================

    def search_ontology_terms(
        self,
        species: Union[str, AnimalSpecies],
        query: Optional[str] = None,
        ontology: Optional[str] = None,
        limit: int = 100,
    ) -> List[OntologyTerm]:
        """
        Search for ontology terms (VT, CMO, LPT).

        Args:
            species: Species name or enum
            query: Search query for term name
            ontology: Ontology type (VT, CMO, LPT)
            limit: Maximum number of results

        Returns:
            List of OntologyTerm objects
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": "tsv"}
        if query:
            params["search"] = query
        if ontology:
            params["ontology"] = ontology

        url = self._build_url(species_code, "ontology")

        try:
            data = self._make_request(url, params=params, parse_tsv=True)
            terms = []
            for row in data[:limit]:
                term = self._parse_ontology_from_dict(row)
                if term.term_id or term.name:
                    terms.append(term)
            return terms
        except AnimalQTLdbError as e:
            logger.warning(f"Ontology search failed: {e}")
            return []

    def get_ontology_term(
        self,
        species: Union[str, AnimalSpecies],
        term_id: str,
    ) -> Optional[OntologyTerm]:
        """
        Get an ontology term by ID.

        Args:
            species: Species name or enum
            term_id: Ontology term ID (e.g., VT:0001259)

        Returns:
            OntologyTerm object or None if not found
        """
        terms = self.search_ontology_terms(species=species, query=term_id, limit=10)
        for term in terms:
            if term.term_id == term_id:
                return term
        return terms[0] if terms else None

    def get_qtls_by_ontology_term(
        self,
        species: Union[str, AnimalSpecies],
        term_id: str,
        limit: int = 1000,
    ) -> List[QTLInfo]:
        """
        Get QTLs associated with an ontology term.

        Args:
            species: Species name or enum
            term_id: Ontology term ID
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        # Get traits associated with ontology term
        traits = self.search_traits(species=species, limit=1000)
        matching_traits = [t for t in traits if t.ontology_id == term_id]

        qtls = []
        for trait in matching_traits:
            trait_qtls = self.get_qtls_by_trait(species, trait.name, limit=limit)
            for qtl in trait_qtls:
                if qtl.qtl_id not in [q.qtl_id for q in qtls]:
                    qtls.append(qtl)
                    if len(qtls) >= limit:
                        return qtls

        return qtls

    # =========================================================================
    # Cross-Species Comparative Methods
    # =========================================================================

    def compare_species(
        self,
        species1: Union[str, AnimalSpecies],
        species2: Union[str, AnimalSpecies],
        trait: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare QTL data between two species.

        Args:
            species1: First species
            species2: Second species
            trait: Optional trait to focus comparison on

        Returns:
            Dictionary with comparison results
        """
        qtls1 = self.search_qtls(species=species1, trait=trait, limit=5000)
        qtls2 = self.search_qtls(species=species2, trait=trait, limit=5000)

        traits1 = set(q.trait for q in qtls1 if q.trait)
        traits2 = set(q.trait for q in qtls2 if q.trait)

        sp1_name = self._normalize_species(species1).value
        sp2_name = self._normalize_species(species2).value

        return {
            "species1": {
                "name": sp1_name,
                "qtl_count": len(qtls1),
                "trait_count": len(traits1),
                "traits": sorted(traits1),
            },
            "species2": {
                "name": sp2_name,
                "qtl_count": len(qtls2),
                "trait_count": len(traits2),
                "traits": sorted(traits2),
            },
            "shared_traits": sorted(traits1 & traits2),
            "unique_to_species1": sorted(traits1 - traits2),
            "unique_to_species2": sorted(traits2 - traits1),
            "trait_coverage_overlap": (
                len(traits1 & traits2) / max(len(traits1 | traits2), 1) * 100
            ),
        }

    def find_conserved_qtls(
        self,
        species1: Union[str, AnimalSpecies],
        species2: Union[str, AnimalSpecies],
        trait: str,
        position_tolerance_mb: float = 5.0,
    ) -> List[Dict[str, Any]]:
        """
        Find potentially conserved QTLs between species.

        Args:
            species1: First species
            species2: Second species
            trait: Trait to search for
            position_tolerance_mb: Position tolerance in megabases

        Returns:
            List of potentially conserved QTL pairs
        """
        qtls1 = self.search_qtls(species=species1, trait=trait, limit=1000)
        qtls2 = self.search_qtls(species=species2, trait=trait, limit=1000)

        conserved = []
        tolerance_bp = int(position_tolerance_mb * 1_000_000)

        for q1 in qtls1:
            if not q1.chromosome or not q1.start_bp:
                continue
            for q2 in qtls2:
                if not q2.chromosome or not q2.start_bp:
                    continue
                # Check chromosome (syntenic regions would need proper mapping)
                if q1.chromosome == q2.chromosome:
                    # Check position proximity
                    if abs(q1.start_bp - q2.start_bp) <= tolerance_bp:
                        conserved.append(
                            {
                                "qtl1": q1.to_dict(),
                                "qtl2": q2.to_dict(),
                                "chromosome": q1.chromosome,
                                "position_difference_bp": abs(q1.start_bp - q2.start_bp),
                            }
                        )

        return conserved

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_qtls(
        self,
        species: Union[str, AnimalSpecies],
        qtl_ids: List[str],
    ) -> Dict[str, Optional[QTLInfo]]:
        """
        Get multiple QTLs by ID.

        Args:
            species: Species name or enum
            qtl_ids: List of QTL identifiers

        Returns:
            Dictionary mapping QTL IDs to QTLInfo objects (None if not found)
        """
        results: Dict[str, Optional[QTLInfo]] = {}

        for qtl_id in qtl_ids:
            try:
                qtl = self.get_qtl(species, qtl_id)
                results[qtl_id] = qtl
            except AnimalQTLdbNotFoundError:
                results[qtl_id] = None
            except AnimalQTLdbError as e:
                logger.warning(f"Error fetching QTL {qtl_id}: {e}")
                results[qtl_id] = None

        return results

    def batch_search_traits(
        self,
        species: Union[str, AnimalSpecies],
        trait_names: List[str],
    ) -> Dict[str, List[TraitInfo]]:
        """
        Search for multiple traits.

        Args:
            species: Species name or enum
            trait_names: List of trait names to search

        Returns:
            Dictionary mapping trait names to lists of TraitInfo objects
        """
        results: Dict[str, List[TraitInfo]] = {}

        for trait_name in trait_names:
            traits = self.search_traits(species=species, query=trait_name, limit=20)
            results[trait_name] = traits

        return results

    def batch_get_qtls_by_traits(
        self,
        species: Union[str, AnimalSpecies],
        traits: List[str],
        limit_per_trait: int = 100,
    ) -> Dict[str, List[QTLInfo]]:
        """
        Get QTLs for multiple traits.

        Args:
            species: Species name or enum
            traits: List of trait names
            limit_per_trait: Maximum QTLs to return per trait

        Returns:
            Dictionary mapping trait names to lists of QTLInfo objects
        """
        results: Dict[str, List[QTLInfo]] = {}

        for trait in traits:
            qtls = self.get_qtls_by_trait(species, trait, limit=limit_per_trait)
            results[trait] = qtls

        return results

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_qtl_summary(
        self,
        species: Union[str, AnimalSpecies],
        qtl_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a QTL.

        Args:
            species: Species name or enum
            qtl_id: QTL identifier

        Returns:
            Dictionary with comprehensive QTL information
        """
        qtl = self.get_qtl(species, qtl_id)

        summary = {
            "qtl_info": qtl.to_dict(),
            "location": qtl.location,
            "location_cm": qtl.location_cm,
        }

        # Get flanking markers
        markers = self.get_flanking_markers(species, qtl_id)
        summary["markers"] = {
            "left": markers["left"].to_dict() if markers["left"] else None,
            "right": markers["right"].to_dict() if markers["right"] else None,
            "peak": markers["peak"].to_dict() if markers["peak"] else None,
        }

        # Get candidate genes
        genes = self.get_candidate_genes(species, qtl_id)
        summary["candidate_genes"] = [g.to_dict() for g in genes[:10]]

        # Get publication info
        if qtl.pubmed_id:
            pub = self.get_publication(species, qtl.pubmed_id)
            summary["publication"] = pub.to_dict() if pub else None

        return summary

    def get_trait_summary(
        self,
        species: Union[str, AnimalSpecies],
        trait: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a trait.

        Args:
            species: Species name or enum
            trait: Trait name

        Returns:
            Dictionary with comprehensive trait information
        """
        traits = self.search_traits(species=species, query=trait, limit=1)
        trait_info = traits[0] if traits else None

        qtls = self.get_qtls_by_trait(species, trait, limit=5000)

        # Calculate statistics
        chromosomes: Dict[str, int] = {}
        breeds: Dict[str, int] = {}
        lod_scores = []
        p_values = []

        for qtl in qtls:
            if qtl.chromosome:
                chromosomes[qtl.chromosome] = chromosomes.get(qtl.chromosome, 0) + 1
            if qtl.breed:
                breeds[qtl.breed] = breeds.get(qtl.breed, 0) + 1
            if qtl.lod_score:
                lod_scores.append(qtl.lod_score)
            if qtl.p_value:
                p_values.append(qtl.p_value)

        summary = {
            "trait_info": trait_info.to_dict() if trait_info else {"name": trait},
            "qtl_count": len(qtls),
            "chromosome_distribution": dict(sorted(chromosomes.items())),
            "breed_distribution": dict(sorted(breeds.items(), key=lambda x: -x[1])[:10]),
            "statistics": {},
        }

        if lod_scores:
            summary["statistics"]["lod_score"] = {
                "min": min(lod_scores),
                "max": max(lod_scores),
                "mean": sum(lod_scores) / len(lod_scores),
            }

        if p_values:
            summary["statistics"]["p_value"] = {
                "min": min(p_values),
                "max": max(p_values),
                "mean": sum(p_values) / len(p_values),
            }

        return summary

    def get_species_summary(
        self,
        species: Union[str, AnimalSpecies],
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a species.

        Args:
            species: Species name or enum

        Returns:
            Dictionary with comprehensive species information
        """
        species_enum = self._normalize_species(species)

        summary = {
            "species": species_enum.value,
            "species_code": SPECIES_CODES[species_enum],
        }

        # Get database stats
        stats = self.get_database_stats(species)
        summary.update(stats)

        # Get trait categories
        categories = self.get_trait_categories(species)
        summary["trait_categories"] = categories

        # Get chromosome info
        chromosomes = self.get_chromosomes(species)
        summary["chromosome_count"] = len(chromosomes)

        # Sample QTLs for trait distribution
        qtls = self.search_qtls(species, limit=1000)
        traits = {}
        for qtl in qtls:
            if qtl.trait:
                traits[qtl.trait] = traits.get(qtl.trait, 0) + 1

        top_traits = sorted(traits.items(), key=lambda x: -x[1])[:20]
        summary["top_traits"] = [{"trait": t[0], "count": t[1]} for t in top_traits]

        return summary

    # =========================================================================
    # Download Methods
    # =========================================================================

    def download_qtls(
        self,
        species: Union[str, AnimalSpecies],
        chromosome: Optional[str] = None,
        format: str = "tsv",
    ) -> str:
        """
        Download QTL data in bulk.

        Args:
            species: Species name or enum
            chromosome: Optional chromosome to filter by
            format: Output format (tsv, gff, bed)

        Returns:
            Raw data as string in requested format
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params: Dict[str, Any] = {"format": format}
        if chromosome:
            params["chr"] = chromosome

        endpoint = "download"
        url = self._build_url(species_code, endpoint)

        return self._make_request(url, params=params)

    def get_download_url(
        self,
        species: Union[str, AnimalSpecies],
        format: str = "tsv",
        chromosome: Optional[str] = None,
    ) -> str:
        """
        Get the URL for downloading QTL data.

        Args:
            species: Species name or enum
            format: Download format (tsv, gff, bed)
            chromosome: Optional chromosome filter

        Returns:
            Download URL string
        """
        species_enum = self._normalize_species(species)
        species_code = SPECIES_CODES[species_enum]

        params = [f"format={format}"]
        if chromosome:
            params.append(f"chr={chromosome}")

        param_str = "&".join(params)
        return f"{self._build_url(species_code, 'download')}?{param_str}"

    # =========================================================================
    # Export and Format Methods
    # =========================================================================

    def export_qtls_to_gff(
        self,
        qtls: List[QTLInfo],
        source: str = "AnimalQTLdb",
    ) -> str:
        """
        Export QTLs to GFF3 format.

        Args:
            qtls: List of QTLInfo objects to export
            source: Source field for GFF

        Returns:
            GFF3 formatted string
        """
        lines = ["##gff-version 3"]
        lines.append(f"##source {source}")

        for qtl in qtls:
            if not qtl.chromosome or not qtl.start_bp or not qtl.end_bp:
                continue

            # GFF fields: seqid, source, type, start, end, score, strand, phase, attributes
            seqid = qtl.chromosome
            feature_type = "QTL"
            start = qtl.start_bp
            end = qtl.end_bp
            score = str(qtl.lod_score) if qtl.lod_score else "."
            strand = "."
            phase = "."

            # Build attributes
            attrs = [f"ID={qtl.qtl_id}"]
            if qtl.trait:
                attrs.append(f"Name={qtl.trait.replace(';', ',').replace('=', ':')}")
            if qtl.symbol:
                attrs.append(f"symbol={qtl.symbol}")
            if qtl.breed:
                attrs.append(f"breed={qtl.breed.replace(';', ',')}")
            if qtl.pubmed_id:
                attrs.append(f"pubmed_id={qtl.pubmed_id}")

            attr_str = ";".join(attrs)
            lines.append(
                f"{seqid}\t{source}\t{feature_type}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attr_str}"
            )

        return "\n".join(lines)

    def export_qtls_to_bed(
        self,
        qtls: List[QTLInfo],
    ) -> str:
        """
        Export QTLs to BED format.

        Args:
            qtls: List of QTLInfo objects to export

        Returns:
            BED formatted string
        """
        lines = []

        for qtl in qtls:
            if not qtl.chromosome or not qtl.start_bp or not qtl.end_bp:
                continue

            # BED fields: chrom, chromStart, chromEnd, name, score, strand
            chrom = (
                f"chr{qtl.chromosome}" if not qtl.chromosome.startswith("chr") else qtl.chromosome
            )
            start = qtl.start_bp - 1  # BED is 0-based
            end = qtl.end_bp
            name = qtl.qtl_id
            score = int(min(qtl.lod_score * 100, 1000)) if qtl.lod_score else 0
            strand = "."

            lines.append(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}")

        return "\n".join(lines)

    def export_qtls_to_tsv(
        self,
        qtls: List[QTLInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export QTLs to TSV format.

        Args:
            qtls: List of QTLInfo objects to export
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "QTL_ID",
            "Species",
            "Symbol",
            "Trait",
            "Chromosome",
            "Start_bp",
            "End_bp",
            "Peak_bp",
            "LOD",
            "P_value",
            "Breed",
            "PubMed_ID",
            "Candidate_Gene",
            "Assembly",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for qtl in qtls:
            row = [
                qtl.qtl_id or "",
                qtl.species or "",
                qtl.symbol or "",
                qtl.trait or "",
                qtl.chromosome or "",
                str(qtl.start_bp) if qtl.start_bp else "",
                str(qtl.end_bp) if qtl.end_bp else "",
                str(qtl.peak_bp) if qtl.peak_bp else "",
                str(qtl.lod_score) if qtl.lod_score else "",
                str(qtl.p_value) if qtl.p_value else "",
                qtl.breed or "",
                qtl.pubmed_id or "",
                qtl.candidate_gene or "",
                qtl.assembly or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_associations_to_tsv(
        self,
        associations: List[AssociationInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export associations to TSV format.

        Args:
            associations: List of AssociationInfo objects to export
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Association_ID",
            "Species",
            "Trait",
            "Chromosome",
            "Position_bp",
            "SNP_ID",
            "P_value",
            "Effect_size",
            "MAF",
            "Breed",
            "Population_size",
            "PubMed_ID",
            "Study_type",
            "Gene",
            "Assembly",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for assoc in associations:
            row = [
                assoc.association_id or "",
                assoc.species or "",
                assoc.trait or "",
                assoc.chromosome or "",
                str(assoc.position_bp) if assoc.position_bp else "",
                assoc.snp_id or "",
                str(assoc.p_value) if assoc.p_value else "",
                str(assoc.effect_size) if assoc.effect_size else "",
                str(assoc.maf) if assoc.maf else "",
                assoc.breed or "",
                str(assoc.population_size) if assoc.population_size else "",
                assoc.pubmed_id or "",
                assoc.study_type or "",
                assoc.candidate_gene or "",
                assoc.assembly or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    # =========================================================================
    # Advanced Query Methods
    # =========================================================================

    def find_pleiotropic_qtls(
        self,
        species: Union[str, AnimalSpecies],
        traits: List[str],
        overlap_threshold: float = 0.5,
    ) -> List[Dict[str, Any]]:
        """
        Find QTL regions affecting multiple traits (pleiotropy).

        Args:
            species: Species name or enum
            traits: List of traits to check for overlap
            overlap_threshold: Minimum overlap fraction to consider pleiotropic

        Returns:
            List of pleiotropic QTL regions
        """
        # Get QTLs for each trait
        trait_qtls: Dict[str, List[QTLInfo]] = {}
        for trait in traits:
            qtls = self.search_qtls(species=species, trait=trait, limit=1000)
            trait_qtls[trait] = qtls

        pleiotropic = []

        # Find overlapping QTLs
        processed = set()
        for trait1 in traits:
            for q1 in trait_qtls[trait1]:
                if not q1.chromosome or not q1.start_bp or not q1.end_bp:
                    continue

                key = (q1.chromosome, q1.start_bp, q1.end_bp)
                if key in processed:
                    continue
                processed.add(key)

                overlapping_traits = [trait1]
                overlapping_qtls = [q1]

                for trait2 in traits:
                    if trait2 == trait1:
                        continue
                    for q2 in trait_qtls[trait2]:
                        if not q2.chromosome or not q2.start_bp or not q2.end_bp:
                            continue
                        if q2.chromosome != q1.chromosome:
                            continue

                        # Calculate overlap
                        overlap_start = max(q1.start_bp, q2.start_bp)
                        overlap_end = min(q1.end_bp, q2.end_bp)
                        if overlap_start >= overlap_end:
                            continue

                        overlap_size = overlap_end - overlap_start
                        q1_size = q1.end_bp - q1.start_bp
                        q2_size = q2.end_bp - q2.start_bp
                        min_size = min(q1_size, q2_size)

                        if overlap_size / min_size >= overlap_threshold:
                            if trait2 not in overlapping_traits:
                                overlapping_traits.append(trait2)
                                overlapping_qtls.append(q2)

                if len(overlapping_traits) > 1:
                    pleiotropic.append(
                        {
                            "chromosome": q1.chromosome,
                            "start": min(q.start_bp for q in overlapping_qtls if q.start_bp),
                            "end": max(q.end_bp for q in overlapping_qtls if q.end_bp),
                            "traits": overlapping_traits,
                            "qtl_count": len(overlapping_qtls),
                            "qtls": [q.to_dict() for q in overlapping_qtls],
                        }
                    )

        # Sort by number of traits
        pleiotropic.sort(key=lambda x: -len(x["traits"]))
        return pleiotropic

    def get_high_confidence_qtls(
        self,
        species: Union[str, AnimalSpecies],
        trait: Optional[str] = None,
        min_lod: Optional[float] = None,
        max_p_value: Optional[float] = None,
        min_studies: int = 1,
        limit: int = 500,
    ) -> List[QTLInfo]:
        """
        Get high-confidence QTLs based on statistical thresholds.

        Args:
            species: Species name or enum
            trait: Optional trait to filter
            min_lod: Minimum LOD score
            max_p_value: Maximum p-value
            min_studies: Minimum number of supporting studies
            limit: Maximum number of results

        Returns:
            List of high-confidence QTLInfo objects
        """
        qtls = self.search_qtls(species=species, trait=trait, limit=limit * 5)

        filtered = []
        for qtl in qtls:
            # Apply LOD filter
            if min_lod and qtl.lod_score:
                if qtl.lod_score < min_lod:
                    continue

            # Apply p-value filter
            if max_p_value and qtl.p_value:
                if qtl.p_value > max_p_value:
                    continue

            filtered.append(qtl)

        return filtered[:limit]

    def search_qtls_full_text(
        self,
        species: Union[str, AnimalSpecies],
        query: str,
        limit: int = 500,
    ) -> List[QTLInfo]:
        """
        Full-text search across QTL attributes.

        Args:
            species: Species name or enum
            query: Search query
            limit: Maximum number of results

        Returns:
            List of matching QTLInfo objects
        """
        # Search in multiple fields
        all_qtls = []

        # Search by trait
        trait_qtls = self.search_qtls(species=species, trait=query, limit=limit)
        all_qtls.extend(trait_qtls)

        # Search by gene
        gene_qtls = self.search_qtls(species=species, gene=query, limit=limit)
        for qtl in gene_qtls:
            if qtl.qtl_id not in [q.qtl_id for q in all_qtls]:
                all_qtls.append(qtl)

        # Search by breed
        breed_qtls = self.search_qtls(species=species, breed=query, limit=limit)
        for qtl in breed_qtls:
            if qtl.qtl_id not in [q.qtl_id for q in all_qtls]:
                all_qtls.append(qtl)

        return all_qtls[:limit]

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
        logger.info("Closed AnimalQTLdb client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# ============================================================================
# Convenience Functions
# ============================================================================


def get_animalqtldb_client(**kwargs) -> AnimalQTLdbClient:
    """Get a pre-configured AnimalQTLdb client."""
    return AnimalQTLdbClient(**kwargs)


def normalize_species_name(name: str) -> str:
    """
    Normalize a species name to AnimalQTLdb format.

    Args:
        name: Species name (common or scientific)

    Returns:
        Normalized species name string
    """
    name_lower = name.lower().strip()

    # Check aliases
    if name_lower in SPECIES_ALIASES:
        return SPECIES_ALIASES[name_lower].value

    # Check direct enum match
    for sp in AnimalSpecies:
        if sp.value == name_lower:
            return sp.value

    return name_lower


def get_species_code(species: Union[str, AnimalSpecies]) -> str:
    """
    Get the two-letter species code for a species.

    Args:
        species: Species name or enum

    Returns:
        Two-letter species code (e.g., "BT" for cattle)
    """
    if isinstance(species, AnimalSpecies):
        return SPECIES_CODES[species]

    species_lower = species.lower().strip()

    for sp in AnimalSpecies:
        if sp.value == species_lower:
            return SPECIES_CODES[sp]

    if species_lower in SPECIES_ALIASES:
        return SPECIES_CODES[SPECIES_ALIASES[species_lower]]

    raise ValueError(f"Unknown species: {species}")


# ============================================================================
# Example Usage
# ============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("AnimalQTLdb Client - Comprehensive Test")
    print("=" * 70)

    with get_animalqtldb_client() as client:
        # Test ping
        print("\n1. Testing server connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available")

        # Test species list
        print("\n2. Getting supported species...")
        species = client.get_species_list()
        for sp in species:
            print(f"   - {sp['species']} ({sp['code']})")

        # Test database stats
        print("\n3. Getting database stats for cattle...")
        stats = client.get_database_stats("cattle")
        print(f"   Stats: {stats}")

        # Test QTL search
        print("\n4. Searching for milk yield QTLs in cattle...")
        try:
            qtls = client.search_qtls(species="cattle", trait="milk", limit=5)
            print(f"   Found {len(qtls)} QTLs")
            for qtl in qtls[:3]:
                print(f"   - QTL {qtl.qtl_id}: {qtl.trait} on chr {qtl.chromosome}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test trait search
        print("\n5. Searching for growth traits in pig...")
        try:
            traits = client.search_traits(species="pig", query="growth", limit=5)
            print(f"   Found {len(traits)} traits")
            for trait in traits[:3]:
                print(f"   - {trait.name} ({trait.trait_id})")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test chromosome methods
        print("\n6. Getting chromosomes for cattle...")
        try:
            chromosomes = client.get_chromosomes("cattle")
            print(f"   Found {len(chromosomes)} chromosomes")
            for chrom in chromosomes[:5]:
                print(f"   - Chr {chrom.chromosome}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test breed search
        print("\n7. Searching for breeds in cattle...")
        try:
            breeds = client.search_breeds("cattle", limit=5)
            print(f"   Found {len(breeds)} breeds")
            for breed in breeds[:3]:
                print(f"   - {breed.name}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test gene search
        print("\n8. Searching for genes in cattle...")
        try:
            genes = client.search_genes("cattle", query="DGAT", limit=5)
            print(f"   Found {len(genes)} genes")
            for gene in genes[:3]:
                print(f"   - {gene.symbol}: {gene.name}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test species comparison
        print("\n9. Comparing cattle and pig...")
        try:
            comparison = client.compare_species("cattle", "pig", trait="growth")
            print(f"   Cattle: {comparison['species1']['qtl_count']} QTLs")
            print(f"   Pig: {comparison['species2']['qtl_count']} QTLs")
            print(f"   Shared traits: {len(comparison['shared_traits'])}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test QTL hotspots
        print("\n10. Finding QTL hotspots on cattle chromosome 6...")
        try:
            hotspots = client.get_qtl_hotspots(
                "cattle", chromosome="6", min_qtls=3, window_size=5000000
            )
            print(f"   Found {len(hotspots)} hotspots")
            for hs in hotspots[:3]:
                print(
                    f"   - Chr {hs['chromosome']}:{hs['start']}-{hs['end']}: {hs['qtl_count']} QTLs"
                )
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test species summary
        print("\n11. Getting cattle species summary...")
        try:
            summary = client.get_species_summary("cattle")
            print(f"   Species: {summary['species']}")
            if "qtl_count" in summary:
                print(f"   Total QTLs: {summary['qtl_count']}")
            if "top_traits" in summary:
                print(f"   Top traits: {len(summary['top_traits'])}")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test export to GFF
        print("\n12. Testing GFF export...")
        try:
            qtls = client.search_qtls("cattle", trait="milk", limit=3)
            if qtls:
                gff = client.export_qtls_to_gff(qtls)
                lines = gff.split("\n")
                print(f"   Generated {len(lines)} GFF lines")
                for line in lines[:3]:
                    print(f"   {line[:70]}...")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test association search
        print("\n13. Searching for GWAS associations in cattle...")
        try:
            assocs = client.search_associations(species="cattle", trait="milk", limit=5)
            print(f"   Found {len(assocs)} associations")
            for assoc in assocs[:3]:
                print(f"   - {assoc.association_id}: {assoc.trait} (p={assoc.p_value})")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

        # Test batch operations
        print("\n14. Testing batch trait search...")
        try:
            traits_to_search = ["milk", "growth", "fertility"]
            batch_results = client.batch_search_traits("cattle", traits_to_search)
            for trait_name, found_traits in batch_results.items():
                print(f"   {trait_name}: {len(found_traits)} traits found")
        except AnimalQTLdbError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Comprehensive test complete!")
    print("=" * 70)
