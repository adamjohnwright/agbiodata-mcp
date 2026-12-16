"""
Crop Ontology REST API Client for standardized crop trait ontology queries.

This module provides a client for querying the Crop Ontology database through
its BrAPI (Breeding API) and RDF endpoints.

Supported features:
- Search and browse crop-specific trait ontologies
- Get trait definitions with methods and scales
- Access observation variables for phenotyping
- Retrieve ontology metadata and statistics
- Cross-reference to other ontologies (Plant Ontology, etc.)

The Crop Ontology follows the BrAPI v1 specification for its REST endpoints,
providing standardized access to trait, variable, method, and scale data
across 46+ crop ontologies.

API Documentation:
- Crop Ontology: https://cropontology.org
- BrAPI Specification: https://brapi.org/specification
- API Help: https://cropontology.org/api_help

Available Ontologies Include:
- CO_321: Wheat Trait Ontology
- CO_322: Rice Trait Ontology
- CO_334: Cassava Trait Ontology
- CO_335: Maize Trait Ontology
- CO_336: Sorghum Trait Ontology
- CO_337: Soybean Trait Ontology
- CO_338: Cowpea Trait Ontology
- CO_340: Banana Trait Ontology
- CO_343: Potato Trait Ontology
- CO_345: Sweet Potato Trait Ontology
- And many more...

Features:
- Rate limiting (default 5 requests/second)
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Support for both BrAPI JSON and RDF/OWL endpoints

Example usage:
    # Create client
    client = CropOntologyClient()

    # Search for traits in wheat ontology
    traits = client.get_traits_by_ontology("CO_321")

    # Get a specific trait
    trait = client.get_trait("CO_321:0000017")

    # Get all variables for an ontology
    variables = client.get_variables_by_ontology("CO_321")

    # Get variable details
    variable = client.get_variable("CO_321:0001199")

    # List all available ontologies
    ontologies = client.get_ontology_list()
"""

import hashlib
import json
import logging
import time
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class CropOntologyConfig:
    """Configuration for Crop Ontology client."""

    base_url: str = "https://cropontology.org"
    brapi_path: str = "/brapi/v1"
    rate_limit: float = 5.0  # requests per second (conservative for public API)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes - data is relatively static)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


# Well-known Crop Ontology IDs with their names
CROP_ONTOLOGIES = {
    "CO_320": "Banana Trait Ontology",
    "CO_321": "Wheat Trait Ontology",
    "CO_322": "Rice Trait Ontology",
    "CO_323": "Oat Trait Ontology",
    "CO_324": "Pearl Millet Trait Ontology",
    "CO_325": "Chickpea Trait Ontology",
    "CO_326": "Groundnut Trait Ontology",
    "CO_327": "Pigeon Pea Trait Ontology",
    "CO_328": "Lentil Trait Ontology",
    "CO_329": "Barley Trait Ontology",
    "CO_330": "Sunflower Trait Ontology",
    "CO_331": "Beet Trait Ontology",
    "CO_332": "Canola Trait Ontology",
    "CO_333": "Bean Trait Ontology",
    "CO_334": "Cassava Trait Ontology",
    "CO_335": "Maize Trait Ontology",
    "CO_336": "Sorghum Trait Ontology",
    "CO_337": "Soybean Trait Ontology",
    "CO_338": "Cowpea Trait Ontology",
    "CO_339": "Yam Trait Ontology",
    "CO_340": "Musa Trait Ontology",
    "CO_341": "Castor Bean Trait Ontology",
    "CO_342": "Cotton Trait Ontology",
    "CO_343": "Potato Trait Ontology",
    "CO_344": "Vitis Trait Ontology",
    "CO_345": "Sweet Potato Trait Ontology",
    "CO_346": "Coconut Trait Ontology",
    "CO_347": "Brachiaria Trait Ontology",
    "CO_348": "Olive Trait Ontology",
    "CO_349": "Apple Trait Ontology",
    "CO_350": "Tomato Trait Ontology",
    "CO_351": "Capsicum Trait Ontology",
    "CO_357": "Eucalyptus Trait Ontology",
    "CO_358": "Blueberry Trait Ontology",
    "CO_359": "Strawberry Trait Ontology",
    "CO_360": "Citrus Trait Ontology",
}


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class Scale:
    """Scale definition for measuring a trait variable."""

    scale_id: Optional[str] = None
    name: Optional[str] = None
    data_type: Optional[str] = None  # e.g., "Numerical", "Nominal", "Ordinal", "Date", "Text"
    decimal_places: Optional[int] = None
    valid_values_min: Optional[float] = None
    valid_values_max: Optional[float] = None
    categories: List[Dict[str, str]] = field(default_factory=list)  # For nominal/ordinal scales
    xref: Optional[str] = None  # Cross-reference to external databases

    def to_dict(self) -> Dict[str, Any]:
        return {
            "scale_id": self.scale_id,
            "name": self.name,
            "data_type": self.data_type,
            "decimal_places": self.decimal_places,
            "valid_values_min": self.valid_values_min,
            "valid_values_max": self.valid_values_max,
            "categories": self.categories,
            "xref": self.xref,
        }


@dataclass
class Method:
    """Method definition for measuring a trait."""

    method_id: Optional[str] = None
    name: Optional[str] = None
    class_name: Optional[str] = None  # e.g., "Measurement", "Counting", "Estimation", "Computation"
    description: Optional[str] = None
    formula: Optional[str] = None  # For computed methods
    reference: Optional[str] = None  # Literature reference

    def to_dict(self) -> Dict[str, Any]:
        return {
            "method_id": self.method_id,
            "name": self.name,
            "class_name": self.class_name,
            "description": self.description,
            "formula": self.formula,
            "reference": self.reference,
        }


@dataclass
class Trait:
    """Trait definition from Crop Ontology."""

    trait_id: str  # e.g., "CO_321:0000017"
    name: str  # Human-readable name
    description: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    main_abbreviation: Optional[str] = None
    alternate_abbreviations: List[str] = field(default_factory=list)
    entity: Optional[str] = None  # The entity being observed (e.g., "Plant", "Grain")
    attribute: Optional[str] = None  # The attribute being measured (e.g., "Height", "Color")
    class_name: Optional[str] = (
        None  # Trait class (e.g., "Agronomic", "Morphological", "Physiological")
    )
    status: Optional[str] = None  # e.g., "recommended", "deprecated"
    xref: List[str] = field(default_factory=list)  # Cross-references to other ontologies
    ontology_id: Optional[str] = None  # Parent ontology ID (e.g., "CO_321")
    ontology_name: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "name": self.name,
            "description": self.description,
            "synonyms": self.synonyms,
            "main_abbreviation": self.main_abbreviation,
            "alternate_abbreviations": self.alternate_abbreviations,
            "entity": self.entity,
            "attribute": self.attribute,
            "class_name": self.class_name,
            "status": self.status,
            "xref": self.xref,
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
        }


@dataclass
class Variable:
    """Observation variable combining trait, method, and scale."""

    variable_id: str  # e.g., "CO_321:0001199"
    name: str  # Human-readable name
    description: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    # Linked trait
    trait_id: Optional[str] = None
    trait_name: Optional[str] = None
    trait: Optional[Trait] = None
    # Linked method
    method_id: Optional[str] = None
    method_name: Optional[str] = None
    method: Optional[Method] = None
    # Linked scale
    scale_id: Optional[str] = None
    scale_name: Optional[str] = None
    scale: Optional[Scale] = None
    # Additional metadata
    ontology_id: Optional[str] = None
    ontology_name: Optional[str] = None
    institution: Optional[str] = None
    scientist: Optional[str] = None
    date: Optional[str] = None  # Date the variable was added
    language: Optional[str] = None
    crop: Optional[str] = None
    growth_stage: Optional[str] = None
    status: Optional[str] = None
    xref: List[str] = field(default_factory=list)
    context_of_use: List[str] = field(default_factory=list)
    default_value: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variable_id": self.variable_id,
            "name": self.name,
            "description": self.description,
            "synonyms": self.synonyms,
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "trait": self.trait.to_dict() if self.trait else None,
            "method_id": self.method_id,
            "method_name": self.method_name,
            "method": self.method.to_dict() if self.method else None,
            "scale_id": self.scale_id,
            "scale_name": self.scale_name,
            "scale": self.scale.to_dict() if self.scale else None,
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
            "institution": self.institution,
            "scientist": self.scientist,
            "date": self.date,
            "language": self.language,
            "crop": self.crop,
            "growth_stage": self.growth_stage,
            "status": self.status,
            "xref": self.xref,
            "context_of_use": self.context_of_use,
            "default_value": self.default_value,
        }


@dataclass
class OntologyInfo:
    """Information about a crop ontology."""

    ontology_id: str  # e.g., "CO_321"
    name: str  # e.g., "Wheat Trait Ontology"
    description: Optional[str] = None
    version: Optional[str] = None
    copyright: Optional[str] = None
    license: Optional[str] = None
    authors: List[str] = field(default_factory=list)
    trait_count: int = 0
    variable_count: int = 0
    crops: List[str] = field(default_factory=list)
    url: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "ontology_id": self.ontology_id,
            "name": self.name,
            "description": self.description,
            "version": self.version,
            "copyright": self.copyright,
            "license": self.license,
            "authors": self.authors,
            "trait_count": self.trait_count,
            "variable_count": self.variable_count,
            "crops": self.crops,
            "url": self.url,
        }


@dataclass
class SearchResult:
    """Generic search result with pagination info."""

    items: List[Any]
    total_count: int
    page: int = 0
    page_size: int = 0
    metadata: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "items": [item.to_dict() if hasattr(item, "to_dict") else item for item in self.items],
            "total_count": self.total_count,
            "page": self.page,
            "page_size": self.page_size,
            "metadata": self.metadata,
        }


@dataclass
class TraitClass:
    """Classification category for traits."""

    class_name: str  # e.g., "Agronomic", "Morphological", "Physiological", "Phenological"
    description: Optional[str] = None
    trait_count: int = 0
    parent_class: Optional[str] = None
    child_classes: List[str] = field(default_factory=list)
    traits: List[str] = field(default_factory=list)  # List of trait IDs in this class

    def to_dict(self) -> Dict[str, Any]:
        return {
            "class_name": self.class_name,
            "description": self.description,
            "trait_count": self.trait_count,
            "parent_class": self.parent_class,
            "child_classes": self.child_classes,
            "traits": self.traits,
        }


@dataclass
class MethodClass:
    """Classification category for measurement methods."""

    class_name: str  # e.g., "Measurement", "Counting", "Estimation", "Computation"
    description: Optional[str] = None
    method_count: int = 0
    methods: List[str] = field(default_factory=list)  # List of method IDs in this class

    def to_dict(self) -> Dict[str, Any]:
        return {
            "class_name": self.class_name,
            "description": self.description,
            "method_count": self.method_count,
            "methods": self.methods,
        }


@dataclass
class CrossReference:
    """Cross-reference to external ontology or database."""

    source_id: str  # Crop Ontology term ID
    target_id: str  # External ID (e.g., "TO:0000207", "PO:0009001")
    target_ontology: str  # Target ontology name/prefix
    relationship: str = "related"  # e.g., "exact", "broad", "narrow", "related"
    confidence: Optional[float] = None  # Mapping confidence score

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_id": self.source_id,
            "target_id": self.target_id,
            "target_ontology": self.target_ontology,
            "relationship": self.relationship,
            "confidence": self.confidence,
        }


@dataclass
class TraitComparison:
    """Comparison between traits from different ontologies."""

    trait1_id: str
    trait1_name: str
    trait1_ontology: str
    trait2_id: str
    trait2_name: str
    trait2_ontology: str
    similarity_score: float
    match_type: str  # "exact", "high", "medium", "low", "no_match"
    common_attributes: List[str] = field(default_factory=list)
    matching_synonyms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait1_id": self.trait1_id,
            "trait1_name": self.trait1_name,
            "trait1_ontology": self.trait1_ontology,
            "trait2_id": self.trait2_id,
            "trait2_name": self.trait2_name,
            "trait2_ontology": self.trait2_ontology,
            "similarity_score": self.similarity_score,
            "match_type": self.match_type,
            "common_attributes": self.common_attributes,
            "matching_synonyms": self.matching_synonyms,
        }


@dataclass
class OntologyMapping:
    """Mapping between two crop ontologies."""

    source_ontology: str
    target_ontology: str
    mapping_count: int = 0
    exact_matches: int = 0
    partial_matches: int = 0
    mappings: List[TraitComparison] = field(default_factory=list)
    coverage_source: float = 0.0  # Percentage of source traits mapped
    coverage_target: float = 0.0  # Percentage of target traits mapped

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_ontology": self.source_ontology,
            "target_ontology": self.target_ontology,
            "mapping_count": self.mapping_count,
            "exact_matches": self.exact_matches,
            "partial_matches": self.partial_matches,
            "mappings": [m.to_dict() for m in self.mappings],
            "coverage_source": self.coverage_source,
            "coverage_target": self.coverage_target,
        }


@dataclass
class TraitHierarchy:
    """Hierarchical structure of traits within an ontology."""

    trait_id: str
    trait_name: str
    level: int = 0
    parent_id: Optional[str] = None
    parent_name: Optional[str] = None
    children: List["TraitHierarchy"] = field(default_factory=list)
    descendant_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "level": self.level,
            "parent_id": self.parent_id,
            "parent_name": self.parent_name,
            "children": [c.to_dict() for c in self.children],
            "descendant_count": self.descendant_count,
        }


@dataclass
class OntologySummary:
    """Comprehensive summary of an ontology."""

    ontology_id: str
    ontology_name: str
    trait_count: int = 0
    variable_count: int = 0
    method_count: int = 0
    scale_count: int = 0
    trait_classes: Dict[str, int] = field(default_factory=dict)  # Class name -> count
    method_classes: Dict[str, int] = field(default_factory=dict)  # Class name -> count
    scale_types: Dict[str, int] = field(default_factory=dict)  # Data type -> count
    cross_references: Dict[str, int] = field(default_factory=dict)  # Target ontology -> count
    completeness_score: float = 0.0  # 0-1 score based on data completeness
    last_updated: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
            "trait_count": self.trait_count,
            "variable_count": self.variable_count,
            "method_count": self.method_count,
            "scale_count": self.scale_count,
            "trait_classes": self.trait_classes,
            "method_classes": self.method_classes,
            "scale_types": self.scale_types,
            "cross_references": self.cross_references,
            "completeness_score": self.completeness_score,
            "last_updated": self.last_updated,
        }


@dataclass
class VariableCoverage:
    """Coverage analysis of observation variables for a trait."""

    trait_id: str
    trait_name: str
    variable_count: int = 0
    method_types: List[str] = field(default_factory=list)
    scale_types: List[str] = field(default_factory=list)
    has_measurement: bool = False
    has_computation: bool = False
    has_estimation: bool = False
    completeness: float = 0.0  # 0-1 score

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "variable_count": self.variable_count,
            "method_types": self.method_types,
            "scale_types": self.scale_types,
            "has_measurement": self.has_measurement,
            "has_computation": self.has_computation,
            "has_estimation": self.has_estimation,
            "completeness": self.completeness,
        }


@dataclass
class ValidationResult:
    """Result of validating an ontology term or ID."""

    term_id: str
    is_valid: bool
    term_type: Optional[str] = None  # "trait", "variable", "method", "scale"
    ontology_id: Optional[str] = None
    error_message: Optional[str] = None
    suggestions: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term_id": self.term_id,
            "is_valid": self.is_valid,
            "term_type": self.term_type,
            "ontology_id": self.ontology_id,
            "error_message": self.error_message,
            "suggestions": self.suggestions,
        }


@dataclass
class CropInfo:
    """Information about a crop and its ontology."""

    crop_name: str
    common_names: List[str] = field(default_factory=list)
    scientific_name: Optional[str] = None
    ontology_id: str = ""
    ontology_name: Optional[str] = None
    trait_count: int = 0
    variable_count: int = 0
    family: Optional[str] = None
    category: Optional[str] = None  # e.g., "Cereal", "Legume", "Root crop", "Fruit"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "crop_name": self.crop_name,
            "common_names": self.common_names,
            "scientific_name": self.scientific_name,
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
            "trait_count": self.trait_count,
            "variable_count": self.variable_count,
            "family": self.family,
            "category": self.category,
        }


# =============================================================================
# Exceptions
# =============================================================================


class CropOntologyError(Exception):
    """Base exception for Crop Ontology client errors."""

    pass


class CropOntologyConnectionError(CropOntologyError):
    """Connection error to Crop Ontology servers."""

    pass


class CropOntologyAPIError(CropOntologyError):
    """API error from Crop Ontology server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class CropOntologyNotFoundError(CropOntologyError):
    """Resource not found error."""

    pass


class CropOntologyRateLimitError(CropOntologyError):
    """Rate limit exceeded error."""

    pass


class CropOntologyValidationError(CropOntologyError):
    """Validation error for input parameters."""

    pass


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

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


# =============================================================================
# Crop Ontology Client
# =============================================================================


class CropOntologyClient:
    """
    Crop Ontology REST API client.

    Provides access to crop trait ontology data including:
    - Trait definitions for various crops
    - Observation variables (trait + method + scale)
    - Method and scale definitions
    - Ontology metadata and statistics

    The Crop Ontology uses the BrAPI (Breeding API) v1 specification
    for its REST endpoints.

    Features:
    - Trait and variable search/lookup
    - Ontology browsing
    - Rate limiting (5 req/sec)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = CropOntologyClient()

        # Get all traits for wheat
        traits = client.get_traits_by_ontology("CO_321")
        for trait in traits:
            print(f"{trait.trait_id}: {trait.name}")

        # Get a specific variable
        variable = client.get_variable("CO_321:0001199")
        print(f"Trait: {variable.trait_name}")
        print(f"Method: {variable.method_name}")
        print(f"Scale: {variable.scale_name}")

        # Search for traits by keyword
        results = client.search_terms("grain yield")
        for term in results.items:
            print(f"{term.trait_id}: {term.name}")
    """

    def __init__(
        self,
        config: Optional[CropOntologyConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize Crop Ontology client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or CropOntologyConfig()

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[500, 502, 503, 504],
            allowed_methods=["GET"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-CropOntologyClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized Crop Ontology client for {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        accept: str = "application/json",
    ) -> Any:
        """
        Make a request to the Crop Ontology API.

        Args:
            endpoint: API endpoint (e.g., "/brapi/v1/traits")
            params: Optional query parameters
            accept: Accept header value

        Returns:
            Parsed JSON response or raw text for RDF

        Raises:
            CropOntologyConnectionError: On connection failure
            CropOntologyAPIError: On API error
        """
        url = f"{self.config.base_url}{endpoint}"

        # Check cache
        cache_key = None
        if self.cache:
            cache_key = self.cache.make_key(url, params, accept)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for: {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            headers = {"Accept": accept}
            response = self.session.get(
                url,
                params=params,
                headers=headers,
                timeout=self.config.timeout,
            )

            # Handle specific status codes
            if response.status_code == 404:
                raise CropOntologyNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                raise CropOntologyRateLimitError("Rate limit exceeded")
            elif response.status_code == 400:
                raise CropOntologyValidationError(f"Bad request: {response.text}")

            response.raise_for_status()

            # Parse response based on content type
            if "application/json" in accept:
                result = response.json()
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise CropOntologyConnectionError(f"Failed to connect to Crop Ontology: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise CropOntologyConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise CropOntologyAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise CropOntologyAPIError(f"Invalid JSON response: {e}")

    def _brapi_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """
        Make a BrAPI request and return the result data.

        Args:
            endpoint: BrAPI endpoint path (without /brapi/v1 prefix)
            params: Optional query parameters

        Returns:
            The 'result' portion of the BrAPI response
        """
        full_endpoint = f"{self.config.brapi_path}/{endpoint}"
        response = self._make_request(full_endpoint, params)

        # BrAPI responses have a standard structure
        if isinstance(response, dict):
            # Handle BrAPI response format
            if "result" in response:
                return response["result"]
            elif "data" in response:
                return {"data": response["data"]}
            else:
                return response

        return response

    # =========================================================================
    # Ontology Information Methods
    # =========================================================================

    def get_ontology_list(self) -> List[OntologyInfo]:
        """
        Get a list of all available crop ontologies.

        Returns:
            List of OntologyInfo objects

        Example:
            ontologies = client.get_ontology_list()
            for ont in ontologies:
                print(f"{ont.ontology_id}: {ont.name}")
        """
        logger.debug("Fetching ontology list")

        try:
            # Try to get statistics which includes ontology info
            result = self._make_request("/ontos_stats")

            ontologies = []
            if isinstance(result, list):
                for item in result:
                    ontology_id = item.get("ontologyId") or item.get("id", "")
                    ontologies.append(
                        OntologyInfo(
                            ontology_id=ontology_id,
                            name=item.get("ontologyName")
                            or item.get("name")
                            or CROP_ONTOLOGIES.get(ontology_id, ""),
                            trait_count=item.get("traitCount", 0),
                            variable_count=item.get("variableCount", 0),
                            crops=item.get("crops", []),
                            url=f"{self.config.base_url}/ontology/{ontology_id}",
                        )
                    )
            else:
                # Fall back to static list if API doesn't return expected format
                for ont_id, ont_name in CROP_ONTOLOGIES.items():
                    ontologies.append(
                        OntologyInfo(
                            ontology_id=ont_id,
                            name=ont_name,
                            url=f"{self.config.base_url}/ontology/{ont_id}",
                        )
                    )

            return ontologies

        except CropOntologyError:
            # Return static list on error
            ontologies = []
            for ont_id, ont_name in CROP_ONTOLOGIES.items():
                ontologies.append(
                    OntologyInfo(
                        ontology_id=ont_id,
                        name=ont_name,
                        url=f"{self.config.base_url}/ontology/{ont_id}",
                    )
                )
            return ontologies

    def get_ontology_metadata(self, ontology_id: str) -> Optional[OntologyInfo]:
        """
        Get detailed metadata for a specific ontology.

        Args:
            ontology_id: Ontology ID (e.g., "CO_321")

        Returns:
            OntologyInfo object or None if not found

        Example:
            info = client.get_ontology_metadata("CO_321")
            print(f"Name: {info.name}")
            print(f"Variables: {info.variable_count}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Fetching metadata for ontology: {ontology_id}")

        try:
            result = self._make_request("/metadata")

            if isinstance(result, dict):
                ont_data = result.get(ontology_id, {})
                if ont_data:
                    return OntologyInfo(
                        ontology_id=ontology_id,
                        name=ont_data.get("name") or CROP_ONTOLOGIES.get(ontology_id, ""),
                        description=ont_data.get("description"),
                        version=ont_data.get("version"),
                        copyright=ont_data.get("copyright"),
                        license=ont_data.get("license"),
                        authors=ont_data.get("authors", []),
                        crops=ont_data.get("crops", []),
                        url=f"{self.config.base_url}/ontology/{ontology_id}",
                    )

            # Fall back to basic info
            if ontology_id in CROP_ONTOLOGIES:
                return OntologyInfo(
                    ontology_id=ontology_id,
                    name=CROP_ONTOLOGIES[ontology_id],
                    url=f"{self.config.base_url}/ontology/{ontology_id}",
                )

            return None

        except CropOntologyError:
            if ontology_id in CROP_ONTOLOGIES:
                return OntologyInfo(
                    ontology_id=ontology_id,
                    name=CROP_ONTOLOGIES[ontology_id],
                    url=f"{self.config.base_url}/ontology/{ontology_id}",
                )
            return None

    def get_ontology_statistics(self) -> Dict[str, Any]:
        """
        Get overall statistics about all crop ontologies.

        Returns:
            Dict with statistics including total ontologies, traits, and variables

        Example:
            stats = client.get_ontology_statistics()
            print(f"Total ontologies: {stats['total_ontologies']}")
            print(f"Total traits: {stats['total_traits']}")
        """
        logger.debug("Fetching ontology statistics")

        try:
            result = self._make_request("/ontos_stats")

            stats = {
                "total_ontologies": 0,
                "total_traits": 0,
                "total_variables": 0,
                "ontologies": [],
            }

            if isinstance(result, list):
                stats["total_ontologies"] = len(result)
                for item in result:
                    stats["total_traits"] += item.get("traitCount", 0)
                    stats["total_variables"] += item.get("variableCount", 0)
                    stats["ontologies"].append(
                        {
                            "id": item.get("ontologyId") or item.get("id"),
                            "name": item.get("ontologyName") or item.get("name"),
                            "traits": item.get("traitCount", 0),
                            "variables": item.get("variableCount", 0),
                        }
                    )

            return stats

        except CropOntologyError as e:
            logger.warning(f"Could not fetch statistics: {e}")
            return {
                "total_ontologies": len(CROP_ONTOLOGIES),
                "total_traits": 0,
                "total_variables": 0,
                "ontologies": [],
            }

    # =========================================================================
    # Trait Methods
    # =========================================================================

    def get_all_traits(
        self,
        page: int = 0,
        page_size: int = 1000,
    ) -> SearchResult:
        """
        Get all traits from all ontologies.

        Args:
            page: Page number (0-indexed)
            page_size: Number of results per page

        Returns:
            SearchResult containing Trait objects

        Example:
            result = client.get_all_traits()
            print(f"Total traits: {result.total_count}")
        """
        logger.debug("Fetching all traits")

        params = {
            "page": page,
            "pageSize": page_size,
        }

        result = self._brapi_request("traits", params)

        traits = []
        data = result.get("data", []) if isinstance(result, dict) else result

        if isinstance(data, list):
            for item in data:
                trait = self._parse_trait(item)
                traits.append(trait)

        return SearchResult(
            items=traits,
            total_count=len(traits),
            page=page,
            page_size=page_size,
        )

    def get_traits_by_ontology(
        self,
        ontology_id: str,
        page: int = 0,
        page_size: int = 1000,
    ) -> List[Trait]:
        """
        Get all traits for a specific crop ontology.

        Args:
            ontology_id: Ontology ID (e.g., "CO_321" for wheat)
            page: Page number (0-indexed)
            page_size: Number of results per page

        Returns:
            List of Trait objects

        Example:
            traits = client.get_traits_by_ontology("CO_321")
            for trait in traits:
                print(f"{trait.trait_id}: {trait.name}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Fetching traits for ontology: {ontology_id}")

        params = {
            "page": page,
            "pageSize": page_size,
        }

        result = self._brapi_request(f"traits/{ontology_id}", params)

        traits = []
        data = result.get("data", []) if isinstance(result, dict) else result

        if isinstance(data, list):
            for item in data:
                trait = self._parse_trait(item)
                trait.ontology_id = ontology_id
                trait.ontology_name = CROP_ONTOLOGIES.get(ontology_id)
                traits.append(trait)

        return traits

    def get_trait(self, trait_id: str) -> Optional[Trait]:
        """
        Get details for a specific trait.

        Args:
            trait_id: Trait ID (e.g., "CO_321:0000017")

        Returns:
            Trait object or None if not found

        Example:
            trait = client.get_trait("CO_321:0000017")
            print(f"Name: {trait.name}")
            print(f"Description: {trait.description}")
        """
        trait_id = self._normalize_term_id(trait_id)
        logger.debug(f"Fetching trait: {trait_id}")

        try:
            result = self._brapi_request(f"traits/{trait_id}")

            # The result might be directly the trait data or in a 'data' field
            data = result.get("data", result) if isinstance(result, dict) else result

            if isinstance(data, list) and len(data) > 0:
                data = data[0]

            if data:
                trait = self._parse_trait(data)
                return trait

            return None

        except CropOntologyNotFoundError:
            return None
        except CropOntologyError as e:
            logger.warning(f"Error fetching trait {trait_id}: {e}")
            return None

    def _parse_trait(self, data: Dict[str, Any]) -> Trait:
        """Parse API response into a Trait object."""
        # Handle various field name conventions
        trait_id = (
            data.get("traitDbId")
            or data.get("traitId")
            or data.get("id")
            or data.get("observationVariableDbId")
            or ""
        )

        name = data.get("traitName") or data.get("name") or data.get("label") or ""

        return Trait(
            trait_id=trait_id,
            name=name,
            description=data.get("traitDescription") or data.get("description"),
            synonyms=self._ensure_list(data.get("synonyms")),
            main_abbreviation=data.get("mainAbbreviation"),
            alternate_abbreviations=self._ensure_list(data.get("alternativeAbbreviations")),
            entity=data.get("entity"),
            attribute=data.get("attribute"),
            class_name=data.get("traitClass") or data.get("class"),
            status=data.get("status"),
            xref=self._ensure_list(data.get("xref")),
            ontology_id=data.get("ontologyDbId") or data.get("ontologyId"),
            ontology_name=data.get("ontologyName"),
        )

    # =========================================================================
    # Variable Methods
    # =========================================================================

    def get_all_variables(
        self,
        page: int = 0,
        page_size: int = 1000,
    ) -> SearchResult:
        """
        Get all observation variables from all ontologies.

        Args:
            page: Page number (0-indexed)
            page_size: Number of results per page

        Returns:
            SearchResult containing Variable objects

        Example:
            result = client.get_all_variables()
            print(f"Total variables: {result.total_count}")
        """
        logger.debug("Fetching all variables")

        params = {
            "page": page,
            "pageSize": page_size,
        }

        result = self._brapi_request("variables", params)

        variables = []
        data = result.get("data", []) if isinstance(result, dict) else result

        if isinstance(data, list):
            for item in data:
                variable = self._parse_variable(item)
                variables.append(variable)

        return SearchResult(
            items=variables,
            total_count=len(variables),
            page=page,
            page_size=page_size,
        )

    def get_variables_by_ontology(
        self,
        ontology_id: str,
        page: int = 0,
        page_size: int = 1000,
    ) -> List[Variable]:
        """
        Get all observation variables for a specific crop ontology.

        Args:
            ontology_id: Ontology ID (e.g., "CO_321" for wheat)
            page: Page number (0-indexed)
            page_size: Number of results per page

        Returns:
            List of Variable objects

        Example:
            variables = client.get_variables_by_ontology("CO_321")
            for var in variables:
                print(f"{var.variable_id}: {var.name}")
                print(f"  Trait: {var.trait_name}")
                print(f"  Method: {var.method_name}")
                print(f"  Scale: {var.scale_name}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Fetching variables for ontology: {ontology_id}")

        params = {
            "page": page,
            "pageSize": page_size,
        }

        result = self._brapi_request(f"variables/{ontology_id}", params)

        variables = []
        data = result.get("data", []) if isinstance(result, dict) else result

        if isinstance(data, list):
            for item in data:
                variable = self._parse_variable(item)
                variable.ontology_id = ontology_id
                variable.ontology_name = CROP_ONTOLOGIES.get(ontology_id)
                variables.append(variable)

        return variables

    def get_variable(self, variable_id: str) -> Optional[Variable]:
        """
        Get details for a specific observation variable.

        Args:
            variable_id: Variable ID (e.g., "CO_321:0001199")

        Returns:
            Variable object or None if not found

        Example:
            variable = client.get_variable("CO_321:0001199")
            print(f"Name: {variable.name}")
            print(f"Trait: {variable.trait_name}")
            print(f"Method: {variable.method_name}")
            print(f"Scale: {variable.scale_name}")
        """
        variable_id = self._normalize_term_id(variable_id)
        logger.debug(f"Fetching variable: {variable_id}")

        try:
            result = self._brapi_request(f"variables/{variable_id}")

            # The result might be directly the variable data or in a 'data' field
            data = result.get("data", result) if isinstance(result, dict) else result

            if isinstance(data, list) and len(data) > 0:
                data = data[0]

            if data:
                variable = self._parse_variable(data)
                return variable

            return None

        except CropOntologyNotFoundError:
            return None
        except CropOntologyError as e:
            logger.warning(f"Error fetching variable {variable_id}: {e}")
            return None

    def _parse_variable(self, data: Dict[str, Any]) -> Variable:
        """Parse API response into a Variable object."""
        # Handle various field name conventions
        variable_id = (
            data.get("observationVariableDbId") or data.get("variableId") or data.get("id") or ""
        )

        name = data.get("observationVariableName") or data.get("name") or data.get("label") or ""

        # Parse trait info
        trait_data = data.get("trait", {})
        trait = None
        trait_id = None
        trait_name = None

        if trait_data:
            trait = self._parse_trait(trait_data)
            trait_id = trait.trait_id
            trait_name = trait.name
        else:
            trait_id = data.get("traitDbId") or data.get("traitId")
            trait_name = data.get("traitName")

        # Parse method info
        method_data = data.get("method", {})
        method = None
        method_id = None
        method_name = None

        if method_data:
            method = self._parse_method(method_data)
            method_id = method.method_id
            method_name = method.name
        else:
            method_id = data.get("methodDbId") or data.get("methodId")
            method_name = data.get("methodName")

        # Parse scale info
        scale_data = data.get("scale", {})
        scale = None
        scale_id = None
        scale_name = None

        if scale_data:
            scale = self._parse_scale(scale_data)
            scale_id = scale.scale_id
            scale_name = scale.name
        else:
            scale_id = data.get("scaleDbId") or data.get("scaleId")
            scale_name = data.get("scaleName")

        return Variable(
            variable_id=variable_id,
            name=name,
            description=data.get("description"),
            synonyms=self._ensure_list(data.get("synonyms")),
            trait_id=trait_id,
            trait_name=trait_name,
            trait=trait,
            method_id=method_id,
            method_name=method_name,
            method=method,
            scale_id=scale_id,
            scale_name=scale_name,
            scale=scale,
            ontology_id=data.get("ontologyDbId") or data.get("ontologyId"),
            ontology_name=data.get("ontologyName"),
            institution=data.get("institution"),
            scientist=data.get("scientist"),
            date=data.get("submissionTimestamp") or data.get("date"),
            language=data.get("language"),
            crop=data.get("crop"),
            growth_stage=data.get("growthStage"),
            status=data.get("status"),
            xref=self._ensure_list(data.get("xref")),
            context_of_use=self._ensure_list(data.get("contextOfUse")),
            default_value=data.get("defaultValue"),
        )

    def _parse_method(self, data: Dict[str, Any]) -> Method:
        """Parse API response into a Method object."""
        method_id = data.get("methodDbId") or data.get("methodId") or data.get("id") or ""

        name = data.get("methodName") or data.get("name") or ""

        return Method(
            method_id=method_id,
            name=name,
            class_name=data.get("methodClass") or data.get("class"),
            description=data.get("description"),
            formula=data.get("formula"),
            reference=data.get("reference"),
        )

    def _parse_scale(self, data: Dict[str, Any]) -> Scale:
        """Parse API response into a Scale object."""
        scale_id = data.get("scaleDbId") or data.get("scaleId") or data.get("id") or ""

        name = data.get("scaleName") or data.get("name") or ""

        # Parse valid values
        valid_values = data.get("validValues", {})
        valid_min = None
        valid_max = None
        categories = []

        if isinstance(valid_values, dict):
            valid_min = valid_values.get("min")
            valid_max = valid_values.get("max")
            cats = valid_values.get("categories", [])
            if isinstance(cats, list):
                categories = cats

        return Scale(
            scale_id=scale_id,
            name=name,
            data_type=data.get("dataType"),
            decimal_places=data.get("decimalPlaces"),
            valid_values_min=valid_min,
            valid_values_max=valid_max,
            categories=categories,
            xref=data.get("xref"),
        )

    # =========================================================================
    # Search Methods
    # =========================================================================

    def search_terms(
        self,
        query: str,
        ontology_id: Optional[str] = None,
        search_traits: bool = True,
        search_variables: bool = True,
    ) -> SearchResult:
        """
        Search for traits and/or variables by keyword.

        Args:
            query: Search query (searches in name, description, synonyms)
            ontology_id: Optional ontology ID to filter results
            search_traits: Include traits in search
            search_variables: Include variables in search

        Returns:
            SearchResult containing matching Trait and/or Variable objects

        Example:
            results = client.search_terms("grain yield", ontology_id="CO_321")
            for item in results.items:
                print(f"{item.trait_id if hasattr(item, 'trait_id') else item.variable_id}: {item.name}")
        """
        query_lower = query.lower()
        results = []

        if ontology_id:
            ontology_id = self._normalize_ontology_id(ontology_id)
            ontologies = [ontology_id]
        else:
            ontologies = list(CROP_ONTOLOGIES.keys())

        for ont_id in ontologies:
            try:
                if search_traits:
                    traits = self.get_traits_by_ontology(ont_id)
                    for trait in traits:
                        if self._matches_query(trait, query_lower):
                            results.append(trait)

                if search_variables:
                    variables = self.get_variables_by_ontology(ont_id)
                    for var in variables:
                        if self._matches_query(var, query_lower):
                            results.append(var)

            except CropOntologyError as e:
                logger.warning(f"Error searching ontology {ont_id}: {e}")
                continue

        return SearchResult(
            items=results,
            total_count=len(results),
            metadata={"query": query, "ontology_id": ontology_id},
        )

    def _matches_query(self, item: Any, query_lower: str) -> bool:
        """Check if an item matches the search query."""
        # Check name
        if hasattr(item, "name") and item.name:
            if query_lower in item.name.lower():
                return True

        # Check description
        if hasattr(item, "description") and item.description:
            if query_lower in item.description.lower():
                return True

        # Check synonyms
        if hasattr(item, "synonyms") and item.synonyms:
            for syn in item.synonyms:
                if syn and query_lower in syn.lower():
                    return True

        return False

    def find_variables_for_trait(
        self,
        trait_id: str,
    ) -> List[Variable]:
        """
        Find all variables that measure a specific trait.

        Args:
            trait_id: Trait ID (e.g., "CO_321:0000017")

        Returns:
            List of Variable objects measuring this trait

        Example:
            variables = client.find_variables_for_trait("CO_321:0000017")
            for var in variables:
                print(f"{var.variable_id}: {var.name}")
                print(f"  Method: {var.method_name}")
        """
        trait_id = self._normalize_term_id(trait_id)

        # Extract ontology ID from trait ID
        ontology_id = trait_id.split(":")[0] if ":" in trait_id else None

        if not ontology_id:
            logger.warning(f"Cannot determine ontology from trait ID: {trait_id}")
            return []

        # Get all variables for this ontology
        all_variables = self.get_variables_by_ontology(ontology_id)

        # Filter by trait ID
        matching = []
        for var in all_variables:
            if var.trait_id == trait_id:
                matching.append(var)

        return matching

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def get_traits_batch(
        self,
        trait_ids: List[str],
    ) -> Dict[str, Optional[Trait]]:
        """
        Get multiple traits by their IDs in batch.

        Args:
            trait_ids: List of trait IDs

        Returns:
            Dict mapping trait ID to Trait object (or None if not found)

        Example:
            traits = client.get_traits_batch([
                "CO_321:0000017",
                "CO_321:0000023",
                "CO_335:0000001"
            ])
            for trait_id, trait in traits.items():
                if trait:
                    print(f"{trait_id}: {trait.name}")
        """
        results: Dict[str, Optional[Trait]] = {}

        # Group by ontology for efficiency
        by_ontology: Dict[str, List[str]] = {}
        for trait_id in trait_ids:
            normalized = self._normalize_term_id(trait_id)
            ontology_id = normalized.split(":")[0] if ":" in normalized else None
            if ontology_id:
                if ontology_id not in by_ontology:
                    by_ontology[ontology_id] = []
                by_ontology[ontology_id].append(normalized)
            else:
                results[trait_id] = None

        # Fetch traits by ontology (more efficient than individual lookups)
        for ontology_id, ont_trait_ids in by_ontology.items():
            try:
                all_traits = self.get_traits_by_ontology(ontology_id)
                trait_map = {t.trait_id: t for t in all_traits}

                for trait_id in ont_trait_ids:
                    results[trait_id] = trait_map.get(trait_id)

            except CropOntologyError as e:
                logger.warning(f"Error fetching traits for {ontology_id}: {e}")
                for trait_id in ont_trait_ids:
                    results[trait_id] = None

        return results

    def get_variables_batch(
        self,
        variable_ids: List[str],
    ) -> Dict[str, Optional[Variable]]:
        """
        Get multiple variables by their IDs in batch.

        Args:
            variable_ids: List of variable IDs

        Returns:
            Dict mapping variable ID to Variable object (or None if not found)

        Example:
            variables = client.get_variables_batch([
                "CO_321:0001199",
                "CO_321:0001200"
            ])
        """
        results: Dict[str, Optional[Variable]] = {}

        # Group by ontology for efficiency
        by_ontology: Dict[str, List[str]] = {}
        for var_id in variable_ids:
            normalized = self._normalize_term_id(var_id)
            ontology_id = normalized.split(":")[0] if ":" in normalized else None
            if ontology_id:
                if ontology_id not in by_ontology:
                    by_ontology[ontology_id] = []
                by_ontology[ontology_id].append(normalized)
            else:
                results[var_id] = None

        # Fetch variables by ontology
        for ontology_id, ont_var_ids in by_ontology.items():
            try:
                all_vars = self.get_variables_by_ontology(ontology_id)
                var_map = {v.variable_id: v for v in all_vars}

                for var_id in ont_var_ids:
                    results[var_id] = var_map.get(var_id)

            except CropOntologyError as e:
                logger.warning(f"Error fetching variables for {ontology_id}: {e}")
                for var_id in ont_var_ids:
                    results[var_id] = None

        return results

    def get_ontologies_batch(
        self,
        ontology_ids: List[str],
    ) -> Dict[str, Optional[OntologyInfo]]:
        """
        Get metadata for multiple ontologies in batch.

        Args:
            ontology_ids: List of ontology IDs

        Returns:
            Dict mapping ontology ID to OntologyInfo object

        Example:
            ontologies = client.get_ontologies_batch([
                "CO_321",  # Wheat
                "CO_335",  # Maize
                "CO_322"   # Rice
            ])
        """
        results: Dict[str, Optional[OntologyInfo]] = {}

        for ont_id in ontology_ids:
            normalized = self._normalize_ontology_id(ont_id)
            try:
                results[normalized] = self.get_ontology_metadata(normalized)
            except CropOntologyError as e:
                logger.warning(f"Error fetching ontology {normalized}: {e}")
                results[normalized] = None

        return results

    def search_terms_batch(
        self,
        queries: List[str],
        ontology_id: Optional[str] = None,
    ) -> Dict[str, SearchResult]:
        """
        Search for multiple terms in batch.

        Args:
            queries: List of search queries
            ontology_id: Optional ontology to search in

        Returns:
            Dict mapping query to SearchResult

        Example:
            results = client.search_terms_batch([
                "grain yield",
                "plant height",
                "flowering time"
            ], ontology_id="CO_321")
        """
        results: Dict[str, SearchResult] = {}

        for query in queries:
            try:
                results[query] = self.search_terms(query, ontology_id=ontology_id)
            except CropOntologyError as e:
                logger.warning(f"Error searching for '{query}': {e}")
                results[query] = SearchResult(
                    items=[], total_count=0, metadata={"query": query, "error": str(e)}
                )

        return results

    # =========================================================================
    # Trait Classification Methods
    # =========================================================================

    def get_trait_classes(
        self,
        ontology_id: str,
    ) -> List[TraitClass]:
        """
        Get all trait classes (categories) for an ontology.

        Args:
            ontology_id: Ontology ID (e.g., "CO_321")

        Returns:
            List of TraitClass objects

        Example:
            classes = client.get_trait_classes("CO_321")
            for cls in classes:
                print(f"{cls.class_name}: {cls.trait_count} traits")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Getting trait classes for ontology: {ontology_id}")

        # Get all traits and extract classes
        traits = self.get_traits_by_ontology(ontology_id)

        class_map: Dict[str, TraitClass] = {}

        for trait in traits:
            class_name = trait.class_name or "Unclassified"

            if class_name not in class_map:
                class_map[class_name] = TraitClass(
                    class_name=class_name,
                    trait_count=0,
                    traits=[],
                )

            class_map[class_name].trait_count += 1
            class_map[class_name].traits.append(trait.trait_id)

        return list(class_map.values())

    def get_traits_by_class(
        self,
        ontology_id: str,
        class_name: str,
    ) -> List[Trait]:
        """
        Get all traits in a specific class.

        Args:
            ontology_id: Ontology ID
            class_name: Trait class name (e.g., "Agronomic", "Morphological")

        Returns:
            List of Trait objects in the class

        Example:
            agronomic_traits = client.get_traits_by_class("CO_321", "Agronomic")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        class_lower = class_name.lower()

        traits = self.get_traits_by_ontology(ontology_id)

        matching = []
        for trait in traits:
            if trait.class_name and trait.class_name.lower() == class_lower:
                matching.append(trait)

        return matching

    def get_method_classes(
        self,
        ontology_id: str,
    ) -> List[MethodClass]:
        """
        Get all method classes (categories) for an ontology.

        Args:
            ontology_id: Ontology ID

        Returns:
            List of MethodClass objects

        Example:
            method_classes = client.get_method_classes("CO_321")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Getting method classes for ontology: {ontology_id}")

        # Get all variables to extract method info
        variables = self.get_variables_by_ontology(ontology_id)

        class_map: Dict[str, MethodClass] = {}
        seen_methods: Dict[str, str] = {}  # method_id -> class_name

        for var in variables:
            if var.method:
                method_class = var.method.class_name or "Unclassified"
                method_id = var.method.method_id or var.method_id

                if method_id and method_id not in seen_methods:
                    seen_methods[method_id] = method_class

                    if method_class not in class_map:
                        class_map[method_class] = MethodClass(
                            class_name=method_class,
                            method_count=0,
                            methods=[],
                        )

                    class_map[method_class].method_count += 1
                    class_map[method_class].methods.append(method_id)

        return list(class_map.values())

    # =========================================================================
    # Cross-Ontology Comparison Methods
    # =========================================================================

    def compare_traits(
        self,
        trait1_id: str,
        trait2_id: str,
    ) -> TraitComparison:
        """
        Compare two traits and calculate similarity.

        Args:
            trait1_id: First trait ID
            trait2_id: Second trait ID

        Returns:
            TraitComparison object with similarity analysis

        Example:
            comparison = client.compare_traits(
                "CO_321:0000017",  # Wheat grain yield
                "CO_335:0000001"   # Maize grain yield
            )
            print(f"Similarity: {comparison.similarity_score:.2f}")
        """
        trait1 = self.get_trait(trait1_id)
        trait2 = self.get_trait(trait2_id)

        if not trait1 or not trait2:
            return TraitComparison(
                trait1_id=trait1_id,
                trait1_name="",
                trait1_ontology="",
                trait2_id=trait2_id,
                trait2_name="",
                trait2_ontology="",
                similarity_score=0.0,
                match_type="no_match",
            )

        # Calculate similarity based on name, synonyms, entity, attribute
        similarity = self._calculate_trait_similarity(trait1, trait2)

        # Determine match type
        if similarity >= 0.9:
            match_type = "exact"
        elif similarity >= 0.7:
            match_type = "high"
        elif similarity >= 0.5:
            match_type = "medium"
        elif similarity >= 0.3:
            match_type = "low"
        else:
            match_type = "no_match"

        # Find common attributes
        common_attrs = []
        if trait1.entity and trait2.entity and trait1.entity.lower() == trait2.entity.lower():
            common_attrs.append(f"entity:{trait1.entity}")
        if (
            trait1.attribute
            and trait2.attribute
            and trait1.attribute.lower() == trait2.attribute.lower()
        ):
            common_attrs.append(f"attribute:{trait1.attribute}")
        if (
            trait1.class_name
            and trait2.class_name
            and trait1.class_name.lower() == trait2.class_name.lower()
        ):
            common_attrs.append(f"class:{trait1.class_name}")

        # Find matching synonyms
        matching_syns = []
        t1_syns = set(s.lower() for s in trait1.synonyms if s)
        t2_syns = set(s.lower() for s in trait2.synonyms if s)
        common_syns = t1_syns & t2_syns
        matching_syns = list(common_syns)

        return TraitComparison(
            trait1_id=trait1.trait_id,
            trait1_name=trait1.name,
            trait1_ontology=trait1.ontology_id or "",
            trait2_id=trait2.trait_id,
            trait2_name=trait2.name,
            trait2_ontology=trait2.ontology_id or "",
            similarity_score=similarity,
            match_type=match_type,
            common_attributes=common_attrs,
            matching_synonyms=matching_syns,
        )

    def _calculate_trait_similarity(
        self,
        trait1: Trait,
        trait2: Trait,
    ) -> float:
        """Calculate similarity score between two traits."""
        scores = []

        # Name similarity (Jaccard on words)
        if trait1.name and trait2.name:
            name_sim = self._jaccard_similarity(
                trait1.name.lower().split(), trait2.name.lower().split()
            )
            scores.append(name_sim * 2)  # Weight name heavily

        # Synonym overlap
        if trait1.synonyms and trait2.synonyms:
            t1_syns = set(s.lower() for s in trait1.synonyms if s)
            t2_syns = set(s.lower() for s in trait2.synonyms if s)
            if t1_syns and t2_syns:
                syn_sim = len(t1_syns & t2_syns) / len(t1_syns | t2_syns)
                scores.append(syn_sim)

        # Entity/attribute match
        if trait1.entity and trait2.entity:
            if trait1.entity.lower() == trait2.entity.lower():
                scores.append(1.0)
            else:
                scores.append(0.0)

        if trait1.attribute and trait2.attribute:
            if trait1.attribute.lower() == trait2.attribute.lower():
                scores.append(1.0)
            else:
                scores.append(0.0)

        if not scores:
            return 0.0

        return sum(scores) / len(scores)

    def _jaccard_similarity(self, set1: List[str], set2: List[str]) -> float:
        """Calculate Jaccard similarity between two sets."""
        s1 = set(set1)
        s2 = set(set2)
        if not s1 and not s2:
            return 0.0
        intersection = len(s1 & s2)
        union = len(s1 | s2)
        return intersection / union if union > 0 else 0.0

    def find_similar_traits(
        self,
        trait_id: str,
        target_ontology_ids: Optional[List[str]] = None,
        min_similarity: float = 0.5,
        max_results: int = 10,
    ) -> List[TraitComparison]:
        """
        Find traits similar to a given trait across ontologies.

        Args:
            trait_id: Source trait ID
            target_ontology_ids: Ontologies to search (defaults to all)
            min_similarity: Minimum similarity threshold
            max_results: Maximum number of results

        Returns:
            List of TraitComparison objects sorted by similarity

        Example:
            similar = client.find_similar_traits(
                "CO_321:0000017",  # Wheat grain yield
                target_ontology_ids=["CO_335", "CO_322"],  # Maize, Rice
                min_similarity=0.6
            )
        """
        source_trait = self.get_trait(trait_id)
        if not source_trait:
            return []

        target_onts = target_ontology_ids or list(CROP_ONTOLOGIES.keys())
        source_ont = source_trait.ontology_id

        comparisons = []

        for target_ont in target_onts:
            target_ont = self._normalize_ontology_id(target_ont)

            # Skip source ontology
            if target_ont == source_ont:
                continue

            try:
                target_traits = self.get_traits_by_ontology(target_ont)

                for target_trait in target_traits:
                    similarity = self._calculate_trait_similarity(source_trait, target_trait)

                    if similarity >= min_similarity:
                        comparisons.append(
                            TraitComparison(
                                trait1_id=source_trait.trait_id,
                                trait1_name=source_trait.name,
                                trait1_ontology=source_ont or "",
                                trait2_id=target_trait.trait_id,
                                trait2_name=target_trait.name,
                                trait2_ontology=target_ont,
                                similarity_score=similarity,
                                match_type=self._similarity_to_match_type(similarity),
                            )
                        )

            except CropOntologyError as e:
                logger.warning(f"Error searching ontology {target_ont}: {e}")
                continue

        # Sort by similarity descending
        comparisons.sort(key=lambda c: c.similarity_score, reverse=True)

        return comparisons[:max_results]

    def _similarity_to_match_type(self, similarity: float) -> str:
        """Convert similarity score to match type string."""
        if similarity >= 0.9:
            return "exact"
        elif similarity >= 0.7:
            return "high"
        elif similarity >= 0.5:
            return "medium"
        elif similarity >= 0.3:
            return "low"
        else:
            return "no_match"

    def map_ontologies(
        self,
        source_ontology_id: str,
        target_ontology_id: str,
        min_similarity: float = 0.5,
    ) -> OntologyMapping:
        """
        Create a mapping between two ontologies.

        Args:
            source_ontology_id: Source ontology ID
            target_ontology_id: Target ontology ID
            min_similarity: Minimum similarity for inclusion

        Returns:
            OntologyMapping object with all mappings

        Example:
            mapping = client.map_ontologies("CO_321", "CO_335", min_similarity=0.6)
            print(f"Found {mapping.mapping_count} mappings")
            print(f"Exact matches: {mapping.exact_matches}")
        """
        source_ont = self._normalize_ontology_id(source_ontology_id)
        target_ont = self._normalize_ontology_id(target_ontology_id)

        logger.info(f"Mapping {source_ont} to {target_ont}")

        source_traits = self.get_traits_by_ontology(source_ont)
        target_traits = self.get_traits_by_ontology(target_ont)

        mappings = []
        exact_count = 0
        partial_count = 0

        for source_trait in source_traits:
            best_match = None
            best_similarity = 0.0

            for target_trait in target_traits:
                similarity = self._calculate_trait_similarity(source_trait, target_trait)

                if similarity >= min_similarity and similarity > best_similarity:
                    best_similarity = similarity
                    best_match = target_trait

            if best_match:
                match_type = self._similarity_to_match_type(best_similarity)
                if match_type == "exact":
                    exact_count += 1
                else:
                    partial_count += 1

                mappings.append(
                    TraitComparison(
                        trait1_id=source_trait.trait_id,
                        trait1_name=source_trait.name,
                        trait1_ontology=source_ont,
                        trait2_id=best_match.trait_id,
                        trait2_name=best_match.name,
                        trait2_ontology=target_ont,
                        similarity_score=best_similarity,
                        match_type=match_type,
                    )
                )

        # Calculate coverage
        coverage_source = len(mappings) / len(source_traits) if source_traits else 0.0
        coverage_target = (
            len(set(m.trait2_id for m in mappings)) / len(target_traits) if target_traits else 0.0
        )

        return OntologyMapping(
            source_ontology=source_ont,
            target_ontology=target_ont,
            mapping_count=len(mappings),
            exact_matches=exact_count,
            partial_matches=partial_count,
            mappings=mappings,
            coverage_source=coverage_source,
            coverage_target=coverage_target,
        )

    def get_cross_references(
        self,
        ontology_id: str,
    ) -> List[CrossReference]:
        """
        Get all cross-references from an ontology to external ontologies.

        Args:
            ontology_id: Ontology ID

        Returns:
            List of CrossReference objects

        Example:
            xrefs = client.get_cross_references("CO_321")
            for xref in xrefs:
                print(f"{xref.source_id} -> {xref.target_id}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Getting cross-references for: {ontology_id}")

        traits = self.get_traits_by_ontology(ontology_id)
        variables = self.get_variables_by_ontology(ontology_id)

        xrefs = []

        for trait in traits:
            for xref_str in trait.xref:
                if xref_str:
                    target_ont = xref_str.split(":")[0] if ":" in xref_str else "unknown"
                    xrefs.append(
                        CrossReference(
                            source_id=trait.trait_id,
                            target_id=xref_str,
                            target_ontology=target_ont,
                            relationship="related",
                        )
                    )

        for var in variables:
            for xref_str in var.xref:
                if xref_str:
                    target_ont = xref_str.split(":")[0] if ":" in xref_str else "unknown"
                    xrefs.append(
                        CrossReference(
                            source_id=var.variable_id,
                            target_id=xref_str,
                            target_ontology=target_ont,
                            relationship="related",
                        )
                    )

        return xrefs

    # =========================================================================
    # Hierarchy and Relationship Methods
    # =========================================================================

    def get_trait_hierarchy(
        self,
        ontology_id: str,
        root_class: Optional[str] = None,
    ) -> List[TraitHierarchy]:
        """
        Get the hierarchical structure of traits in an ontology.

        Note: This constructs a hierarchy based on trait classes since
        Crop Ontology doesn't expose explicit parent-child relationships
        through the BrAPI endpoints.

        Args:
            ontology_id: Ontology ID
            root_class: Optional root class to start from

        Returns:
            List of TraitHierarchy objects representing the top-level nodes

        Example:
            hierarchy = client.get_trait_hierarchy("CO_321")
            for node in hierarchy:
                print(f"{node.trait_name} ({node.descendant_count} descendants)")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Building trait hierarchy for: {ontology_id}")

        traits = self.get_traits_by_ontology(ontology_id)

        # Group by class
        by_class: Dict[str, List[Trait]] = {}
        for trait in traits:
            class_name = trait.class_name or "Unclassified"
            if class_name not in by_class:
                by_class[class_name] = []
            by_class[class_name].append(trait)

        # Build hierarchy nodes
        hierarchy = []

        for class_name, class_traits in by_class.items():
            if root_class and class_name.lower() != root_class.lower():
                continue

            # Create class node as parent
            class_node = TraitHierarchy(
                trait_id=f"{ontology_id}:{class_name}",
                trait_name=class_name,
                level=0,
                descendant_count=len(class_traits),
                children=[
                    TraitHierarchy(
                        trait_id=t.trait_id,
                        trait_name=t.name,
                        level=1,
                        parent_id=f"{ontology_id}:{class_name}",
                        parent_name=class_name,
                    )
                    for t in class_traits
                ],
            )

            hierarchy.append(class_node)

        return hierarchy

    def get_related_traits(
        self,
        trait_id: str,
    ) -> List[Trait]:
        """
        Get traits related to a given trait within the same ontology.

        Traits are considered related if they share:
        - The same class
        - The same entity or attribute
        - Similar names/synonyms

        Args:
            trait_id: Trait ID

        Returns:
            List of related Trait objects

        Example:
            related = client.get_related_traits("CO_321:0000017")
        """
        source_trait = self.get_trait(trait_id)
        if not source_trait:
            return []

        ontology_id = source_trait.ontology_id
        if not ontology_id:
            ontology_id = trait_id.split(":")[0] if ":" in trait_id else None

        if not ontology_id:
            return []

        all_traits = self.get_traits_by_ontology(ontology_id)

        related = []
        for trait in all_traits:
            if trait.trait_id == source_trait.trait_id:
                continue

            # Check for relationships
            is_related = False

            # Same class
            if source_trait.class_name and trait.class_name:
                if source_trait.class_name.lower() == trait.class_name.lower():
                    is_related = True

            # Same entity
            if source_trait.entity and trait.entity:
                if source_trait.entity.lower() == trait.entity.lower():
                    is_related = True

            # Same attribute
            if source_trait.attribute and trait.attribute:
                if source_trait.attribute.lower() == trait.attribute.lower():
                    is_related = True

            if is_related:
                related.append(trait)

        return related

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_ontology_summary(
        self,
        ontology_id: str,
    ) -> OntologySummary:
        """
        Get a comprehensive summary of an ontology.

        Args:
            ontology_id: Ontology ID

        Returns:
            OntologySummary object with complete statistics

        Example:
            summary = client.get_ontology_summary("CO_321")
            print(f"Traits: {summary.trait_count}")
            print(f"Variables: {summary.variable_count}")
            print(f"Completeness: {summary.completeness_score:.1%}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.info(f"Generating summary for ontology: {ontology_id}")

        traits = self.get_traits_by_ontology(ontology_id)
        variables = self.get_variables_by_ontology(ontology_id)

        # Count trait classes
        trait_classes: Dict[str, int] = {}
        for trait in traits:
            class_name = trait.class_name or "Unclassified"
            trait_classes[class_name] = trait_classes.get(class_name, 0) + 1

        # Count method classes and scales
        method_classes: Dict[str, int] = {}
        scale_types: Dict[str, int] = {}
        methods_seen: set = set()
        scales_seen: set = set()

        for var in variables:
            if var.method:
                method_class = var.method.class_name or "Unclassified"
                method_id = var.method.method_id or var.method_id
                if method_id and method_id not in methods_seen:
                    methods_seen.add(method_id)
                    method_classes[method_class] = method_classes.get(method_class, 0) + 1

            if var.scale:
                scale_type = var.scale.data_type or "Unknown"
                scale_id = var.scale.scale_id or var.scale_id
                if scale_id and scale_id not in scales_seen:
                    scales_seen.add(scale_id)
                    scale_types[scale_type] = scale_types.get(scale_type, 0) + 1

        # Count cross-references
        xref_counts: Dict[str, int] = {}
        for trait in traits:
            for xref in trait.xref:
                if xref:
                    target_ont = xref.split(":")[0] if ":" in xref else "unknown"
                    xref_counts[target_ont] = xref_counts.get(target_ont, 0) + 1

        # Calculate completeness score
        completeness = self._calculate_completeness(traits, variables)

        return OntologySummary(
            ontology_id=ontology_id,
            ontology_name=CROP_ONTOLOGIES.get(ontology_id, ""),
            trait_count=len(traits),
            variable_count=len(variables),
            method_count=len(methods_seen),
            scale_count=len(scales_seen),
            trait_classes=trait_classes,
            method_classes=method_classes,
            scale_types=scale_types,
            cross_references=xref_counts,
            completeness_score=completeness,
        )

    def _calculate_completeness(
        self,
        traits: List[Trait],
        variables: List[Variable],
    ) -> float:
        """Calculate a completeness score for an ontology."""
        if not traits:
            return 0.0

        scores = []

        # Trait completeness
        for trait in traits:
            trait_score = 0.0
            if trait.name:
                trait_score += 0.2
            if trait.description:
                trait_score += 0.3
            if trait.class_name:
                trait_score += 0.2
            if trait.entity or trait.attribute:
                trait_score += 0.2
            if trait.synonyms:
                trait_score += 0.1
            scores.append(trait_score)

        # Variable completeness
        for var in variables:
            var_score = 0.0
            if var.name:
                var_score += 0.1
            if var.trait:
                var_score += 0.3
            if var.method:
                var_score += 0.3
            if var.scale:
                var_score += 0.3
            scores.append(var_score)

        return sum(scores) / len(scores) if scores else 0.0

    def get_variable_coverage(
        self,
        ontology_id: str,
    ) -> List[VariableCoverage]:
        """
        Analyze variable coverage for each trait in an ontology.

        Args:
            ontology_id: Ontology ID

        Returns:
            List of VariableCoverage objects

        Example:
            coverage = client.get_variable_coverage("CO_321")
            for cov in coverage:
                print(f"{cov.trait_name}: {cov.variable_count} variables")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)

        traits = self.get_traits_by_ontology(ontology_id)
        variables = self.get_variables_by_ontology(ontology_id)

        # Group variables by trait
        by_trait: Dict[str, List[Variable]] = {}
        for var in variables:
            if var.trait_id:
                if var.trait_id not in by_trait:
                    by_trait[var.trait_id] = []
                by_trait[var.trait_id].append(var)

        coverage_list = []

        for trait in traits:
            trait_vars = by_trait.get(trait.trait_id, [])

            method_types = list(
                set(v.method.class_name for v in trait_vars if v.method and v.method.class_name)
            )

            scale_types = list(
                set(v.scale.data_type for v in trait_vars if v.scale and v.scale.data_type)
            )

            has_measurement = "Measurement" in method_types
            has_computation = "Computation" in method_types
            has_estimation = "Estimation" in method_types

            # Calculate completeness
            completeness = 0.0
            if trait_vars:
                completeness += 0.3  # Has at least one variable
            if has_measurement:
                completeness += 0.3
            if len(method_types) > 1:
                completeness += 0.2
            if len(scale_types) > 1:
                completeness += 0.2

            coverage_list.append(
                VariableCoverage(
                    trait_id=trait.trait_id,
                    trait_name=trait.name,
                    variable_count=len(trait_vars),
                    method_types=method_types,
                    scale_types=scale_types,
                    has_measurement=has_measurement,
                    has_computation=has_computation,
                    has_estimation=has_estimation,
                    completeness=completeness,
                )
            )

        return coverage_list

    def get_scale_type_distribution(
        self,
        ontology_id: str,
    ) -> Dict[str, int]:
        """
        Get the distribution of scale data types in an ontology.

        Args:
            ontology_id: Ontology ID

        Returns:
            Dict mapping scale type to count

        Example:
            dist = client.get_scale_type_distribution("CO_321")
            for scale_type, count in dist.items():
                print(f"{scale_type}: {count}")
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        variables = self.get_variables_by_ontology(ontology_id)

        distribution: Dict[str, int] = {}
        seen_scales: set = set()

        for var in variables:
            if var.scale and var.scale.scale_id:
                if var.scale.scale_id not in seen_scales:
                    seen_scales.add(var.scale.scale_id)
                    scale_type = var.scale.data_type or "Unknown"
                    distribution[scale_type] = distribution.get(scale_type, 0) + 1

        return distribution

    # =========================================================================
    # Validation Methods
    # =========================================================================

    def validate_term_id(
        self,
        term_id: str,
    ) -> ValidationResult:
        """
        Validate a Crop Ontology term ID.

        Args:
            term_id: Term ID to validate

        Returns:
            ValidationResult object

        Example:
            result = client.validate_term_id("CO_321:0000017")
            if result.is_valid:
                print(f"Valid {result.term_type}")
        """
        normalized = self._normalize_term_id(term_id)

        # Check format
        if ":" not in normalized:
            return ValidationResult(
                term_id=term_id,
                is_valid=False,
                error_message="Invalid format: missing colon separator",
            )

        parts = normalized.split(":")
        if len(parts) != 2:
            return ValidationResult(
                term_id=term_id,
                is_valid=False,
                error_message="Invalid format: expected 'CO_XXX:YYYYYYY'",
            )

        ontology_id = parts[0]

        # Check if ontology exists
        if ontology_id not in CROP_ONTOLOGIES:
            suggestions = [ont for ont in CROP_ONTOLOGIES.keys() if ont.startswith(ontology_id[:4])]
            return ValidationResult(
                term_id=term_id,
                is_valid=False,
                ontology_id=ontology_id,
                error_message=f"Unknown ontology: {ontology_id}",
                suggestions=suggestions[:5],
            )

        # Try to fetch the term
        trait = self.get_trait(normalized)
        if trait:
            return ValidationResult(
                term_id=normalized,
                is_valid=True,
                term_type="trait",
                ontology_id=ontology_id,
            )

        variable = self.get_variable(normalized)
        if variable:
            return ValidationResult(
                term_id=normalized,
                is_valid=True,
                term_type="variable",
                ontology_id=ontology_id,
            )

        return ValidationResult(
            term_id=term_id,
            is_valid=False,
            ontology_id=ontology_id,
            error_message="Term not found in ontology",
        )

    def validate_ontology_id(
        self,
        ontology_id: str,
    ) -> ValidationResult:
        """
        Validate an ontology ID.

        Args:
            ontology_id: Ontology ID to validate

        Returns:
            ValidationResult object
        """
        normalized = self._normalize_ontology_id(ontology_id)

        if normalized in CROP_ONTOLOGIES:
            return ValidationResult(
                term_id=normalized,
                is_valid=True,
                term_type="ontology",
                ontology_id=normalized,
            )

        # Suggest similar ontology IDs
        suggestions = [
            ont
            for ont in CROP_ONTOLOGIES.keys()
            if ont.startswith(normalized[:4]) or normalized in ont
        ]

        return ValidationResult(
            term_id=ontology_id,
            is_valid=False,
            error_message=f"Unknown ontology ID: {normalized}",
            suggestions=suggestions[:5],
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_ontology_obo(
        self,
        ontology_id: str,
    ) -> str:
        """
        Export an ontology in OBO format.

        Args:
            ontology_id: Ontology ID

        Returns:
            OBO format string

        Example:
            obo = client.export_ontology_obo("CO_321")
            with open("wheat_traits.obo", "w") as f:
                f.write(obo)
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.info(f"Exporting ontology {ontology_id} to OBO format")

        traits = self.get_traits_by_ontology(ontology_id)
        ontology_name = CROP_ONTOLOGIES.get(ontology_id, ontology_id)

        lines = [
            "format-version: 1.2",
            f"ontology: {ontology_id.lower()}",
            f"default-namespace: {ontology_id}",
            "",
            "[Typedef]",
            "id: is_a",
            "name: is_a",
            "",
        ]

        for trait in traits:
            lines.append("[Term]")
            lines.append(f"id: {trait.trait_id}")
            lines.append(f"name: {trait.name}")

            if trait.description:
                # Escape special characters in description
                desc = trait.description.replace('"', '\\"')
                lines.append(f'def: "{desc}" []')

            for syn in trait.synonyms:
                if syn:
                    lines.append(f'synonym: "{syn}" EXACT []')

            if trait.class_name:
                lines.append(f"is_a: {ontology_id}:{trait.class_name} ! {trait.class_name}")

            for xref in trait.xref:
                if xref:
                    lines.append(f"xref: {xref}")

            lines.append("")

        return "\n".join(lines)

    def export_ontology_tsv(
        self,
        ontology_id: str,
        include_variables: bool = True,
    ) -> str:
        """
        Export an ontology in TSV format.

        Args:
            ontology_id: Ontology ID
            include_variables: Whether to include variable details

        Returns:
            TSV format string

        Example:
            tsv = client.export_ontology_tsv("CO_321")
            with open("wheat_traits.tsv", "w") as f:
                f.write(tsv)
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.info(f"Exporting ontology {ontology_id} to TSV format")

        traits = self.get_traits_by_ontology(ontology_id)

        lines = ["trait_id\ttrait_name\tdescription\tclass\tentity\tattribute\tsynonyms\txrefs"]

        for trait in traits:
            synonyms = "|".join(trait.synonyms) if trait.synonyms else ""
            xrefs = "|".join(trait.xref) if trait.xref else ""

            line = "\t".join(
                [
                    trait.trait_id,
                    trait.name,
                    trait.description or "",
                    trait.class_name or "",
                    trait.entity or "",
                    trait.attribute or "",
                    synonyms,
                    xrefs,
                ]
            )
            lines.append(line)

        if include_variables:
            variables = self.get_variables_by_ontology(ontology_id)

            lines.append("")
            lines.append("# Variables")
            lines.append(
                "variable_id\tvariable_name\ttrait_id\ttrait_name\tmethod_name\tmethod_class\tscale_name\tscale_type"
            )

            for var in variables:
                method_name = var.method.name if var.method else (var.method_name or "")
                method_class = var.method.class_name if var.method else ""
                scale_name = var.scale.name if var.scale else (var.scale_name or "")
                scale_type = var.scale.data_type if var.scale else ""

                line = "\t".join(
                    [
                        var.variable_id,
                        var.name,
                        var.trait_id or "",
                        var.trait_name or "",
                        method_name,
                        method_class,
                        scale_name,
                        scale_type,
                    ]
                )
                lines.append(line)

        return "\n".join(lines)

    def export_ontology_json(
        self,
        ontology_id: str,
        include_variables: bool = True,
    ) -> str:
        """
        Export an ontology in JSON format.

        Args:
            ontology_id: Ontology ID
            include_variables: Whether to include variable details

        Returns:
            JSON format string

        Example:
            json_str = client.export_ontology_json("CO_321")
            with open("wheat_traits.json", "w") as f:
                f.write(json_str)
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.info(f"Exporting ontology {ontology_id} to JSON format")

        traits = self.get_traits_by_ontology(ontology_id)

        data = {
            "ontology_id": ontology_id,
            "ontology_name": CROP_ONTOLOGIES.get(ontology_id, ""),
            "traits": [trait.to_dict() for trait in traits],
        }

        if include_variables:
            variables = self.get_variables_by_ontology(ontology_id)
            data["variables"] = [var.to_dict() for var in variables]

        return json.dumps(data, indent=2)

    def export_variables_csv(
        self,
        ontology_id: str,
    ) -> str:
        """
        Export variables in CSV format suitable for data collection templates.

        Args:
            ontology_id: Ontology ID

        Returns:
            CSV format string

        Example:
            csv = client.export_variables_csv("CO_321")
            with open("wheat_variables.csv", "w") as f:
                f.write(csv)
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.info(f"Exporting variables for {ontology_id} to CSV format")

        variables = self.get_variables_by_ontology(ontology_id)

        lines = [
            "Variable_ID,Variable_Name,Trait_ID,Trait_Name,Method_Name,Method_Class,Scale_Name,Scale_Type,Valid_Min,Valid_Max,Categories"
        ]

        for var in variables:
            method_name = var.method.name if var.method else (var.method_name or "")
            method_class = var.method.class_name if var.method else ""
            scale_name = var.scale.name if var.scale else (var.scale_name or "")
            scale_type = var.scale.data_type if var.scale else ""
            valid_min = (
                str(var.scale.valid_values_min)
                if var.scale and var.scale.valid_values_min is not None
                else ""
            )
            valid_max = (
                str(var.scale.valid_values_max)
                if var.scale and var.scale.valid_values_max is not None
                else ""
            )

            categories = ""
            if var.scale and var.scale.categories:
                cat_strs = []
                for cat in var.scale.categories:
                    if isinstance(cat, dict):
                        cat_strs.append(f"{cat.get('value', '')}={cat.get('label', '')}")
                    else:
                        cat_strs.append(str(cat))
                categories = "|".join(cat_strs)

            # Escape commas in fields
            def escape_csv(s: str) -> str:
                if "," in s or '"' in s:
                    return '"' + s.replace('"', '""') + '"'
                return s

            line = ",".join(
                [
                    escape_csv(var.variable_id),
                    escape_csv(var.name),
                    escape_csv(var.trait_id or ""),
                    escape_csv(var.trait_name or ""),
                    escape_csv(method_name),
                    escape_csv(method_class),
                    escape_csv(scale_name),
                    escape_csv(scale_type),
                    valid_min,
                    valid_max,
                    escape_csv(categories),
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    # =========================================================================
    # Crop Information Methods
    # =========================================================================

    def get_crop_info(
        self,
        crop_name: str,
    ) -> Optional[CropInfo]:
        """
        Get information about a crop and its ontology.

        Args:
            crop_name: Common crop name

        Returns:
            CropInfo object or None if not found

        Example:
            info = client.get_crop_info("wheat")
            print(f"Ontology: {info.ontology_id}")
            print(f"Traits: {info.trait_count}")
        """
        ontology_id = get_ontology_id_for_crop(crop_name)

        if not ontology_id:
            return None

        try:
            traits = self.get_traits_by_ontology(ontology_id)
            variables = self.get_variables_by_ontology(ontology_id)

            return CropInfo(
                crop_name=crop_name.title(),
                ontology_id=ontology_id,
                ontology_name=CROP_ONTOLOGIES.get(ontology_id, ""),
                trait_count=len(traits),
                variable_count=len(variables),
            )

        except CropOntologyError:
            return CropInfo(
                crop_name=crop_name.title(),
                ontology_id=ontology_id,
                ontology_name=CROP_ONTOLOGIES.get(ontology_id, ""),
            )

    def list_crops_by_category(
        self,
        category: Optional[str] = None,
    ) -> Dict[str, List[CropInfo]]:
        """
        List all crops grouped by category.

        Args:
            category: Optional category filter

        Returns:
            Dict mapping category to list of CropInfo objects

        Example:
            by_category = client.list_crops_by_category()
            for cat, crops in by_category.items():
                print(f"{cat}:")
                for crop in crops:
                    print(f"  - {crop.crop_name}")
        """
        # Define crop categories
        crop_categories = {
            "Cereals": ["wheat", "rice", "maize", "barley", "oat", "sorghum", "pearl millet"],
            "Legumes": [
                "soybean",
                "chickpea",
                "cowpea",
                "pigeon pea",
                "lentil",
                "groundnut",
                "common bean",
            ],
            "Root/Tuber": ["cassava", "potato", "sweet potato", "yam"],
            "Fruits": [
                "banana",
                "apple",
                "grape",
                "citrus",
                "blueberry",
                "strawberry",
                "tomato",
                "olive",
            ],
            "Vegetables": ["pepper"],
            "Oil Crops": ["sunflower", "canola", "castor"],
            "Other": ["cotton", "coconut", "eucalyptus", "beet", "brachiaria"],
        }

        result: Dict[str, List[CropInfo]] = {}

        for cat, crop_names in crop_categories.items():
            if category and cat.lower() != category.lower():
                continue

            crop_list = []
            for crop_name in crop_names:
                info = self.get_crop_info(crop_name)
                if info:
                    info.category = cat
                    crop_list.append(info)

            if crop_list:
                result[cat] = crop_list

        return result

    # =========================================================================
    # RDF/OWL Methods
    # =========================================================================

    def get_ontology_rdf(self, ontology_id: str) -> str:
        """
        Get the full ontology in OWL/RDF format.

        Args:
            ontology_id: Ontology ID (e.g., "CO_321")

        Returns:
            OWL/RDF XML string

        Example:
            rdf = client.get_ontology_rdf("CO_321")
            # Save to file
            with open("wheat_traits.owl", "w") as f:
                f.write(rdf)
        """
        ontology_id = self._normalize_ontology_id(ontology_id)
        logger.debug(f"Fetching RDF for ontology: {ontology_id}")

        return self._make_request(f"/ontology/{ontology_id}/rdf", accept="application/rdf+xml")

    def get_term_rdf(self, term_id: str) -> str:
        """
        Get a specific term in OWL/RDF format.

        Args:
            term_id: Term ID (e.g., "CO_321:0000017")

        Returns:
            OWL/RDF XML string

        Example:
            rdf = client.get_term_rdf("CO_321:0000017")
        """
        term_id = self._normalize_term_id(term_id)
        logger.debug(f"Fetching RDF for term: {term_id}")

        return self._make_request(f"/rdf/{term_id}", accept="application/rdf+xml")

    # =========================================================================
    # BrAPI Calls Information
    # =========================================================================

    def get_brapi_calls(self) -> List[Dict[str, Any]]:
        """
        Get list of available BrAPI calls/endpoints.

        Returns:
            List of dicts describing available API calls

        Example:
            calls = client.get_brapi_calls()
            for call in calls:
                print(f"{call.get('call')}: {call.get('datatypes')}")
        """
        logger.debug("Fetching BrAPI calls")

        result = self._brapi_request("calls")

        data = result.get("data", []) if isinstance(result, dict) else result
        return data if isinstance(data, list) else []

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def _normalize_ontology_id(self, ontology_id: str) -> str:
        """Normalize an ontology ID to standard format (e.g., CO_321)."""
        # Remove any URL prefix
        if "/" in ontology_id:
            ontology_id = ontology_id.split("/")[-1]

        # Ensure uppercase
        ontology_id = ontology_id.upper()

        # Ensure CO_ prefix
        if not ontology_id.startswith("CO_"):
            if ontology_id.startswith("CO"):
                ontology_id = "CO_" + ontology_id[2:]
            elif ontology_id.isdigit():
                ontology_id = f"CO_{ontology_id}"

        return ontology_id

    def _normalize_term_id(self, term_id: str) -> str:
        """Normalize a term ID to standard format (e.g., CO_321:0000017)."""
        # Replace underscore with colon for local ID part
        if "_" in term_id and ":" not in term_id:
            # e.g., "CO_321_0000017" -> "CO_321:0000017"
            parts = term_id.split("_")
            if len(parts) >= 3:
                ontology_part = f"{parts[0]}_{parts[1]}"
                local_part = "_".join(parts[2:])
                term_id = f"{ontology_part}:{local_part}"

        return term_id

    def _ensure_list(self, val: Any) -> List:
        """Ensure a value is a list."""
        if val is None:
            return []
        if isinstance(val, list):
            return val
        return [val]

    def ping(self) -> bool:
        """
        Check if the Crop Ontology API is available.

        Returns:
            True if API is available, False otherwise
        """
        try:
            self._brapi_request("calls")
            return True
        except CropOntologyError:
            return False

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("Closed Crop Ontology client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_crop_ontology_client(**kwargs) -> CropOntologyClient:
    """
    Get a pre-configured Crop Ontology client.

    Returns:
        CropOntologyClient instance
    """
    return CropOntologyClient(**kwargs)


def get_ontology_id_for_crop(crop_name: str) -> Optional[str]:
    """
    Get the Crop Ontology ID for a common crop name.

    Args:
        crop_name: Common crop name (e.g., "wheat", "rice", "maize")

    Returns:
        Ontology ID (e.g., "CO_321") or None if not found

    Example:
        ont_id = get_ontology_id_for_crop("wheat")
        # Returns "CO_321"
    """
    crop_lower = crop_name.lower()

    # Map common names to ontology IDs
    crop_mapping = {
        "wheat": "CO_321",
        "rice": "CO_322",
        "oat": "CO_323",
        "pearl millet": "CO_324",
        "millet": "CO_324",
        "chickpea": "CO_325",
        "groundnut": "CO_326",
        "peanut": "CO_326",
        "pigeon pea": "CO_327",
        "pigeonpea": "CO_327",
        "lentil": "CO_328",
        "barley": "CO_329",
        "sunflower": "CO_330",
        "beet": "CO_331",
        "sugarbeet": "CO_331",
        "canola": "CO_332",
        "rapeseed": "CO_332",
        "bean": "CO_333",
        "common bean": "CO_333",
        "cassava": "CO_334",
        "maize": "CO_335",
        "corn": "CO_335",
        "sorghum": "CO_336",
        "soybean": "CO_337",
        "soy": "CO_337",
        "cowpea": "CO_338",
        "yam": "CO_339",
        "banana": "CO_340",
        "musa": "CO_340",
        "castor": "CO_341",
        "castor bean": "CO_341",
        "cotton": "CO_342",
        "potato": "CO_343",
        "grape": "CO_344",
        "vitis": "CO_344",
        "sweet potato": "CO_345",
        "sweetpotato": "CO_345",
        "coconut": "CO_346",
        "brachiaria": "CO_347",
        "olive": "CO_348",
        "apple": "CO_349",
        "tomato": "CO_350",
        "pepper": "CO_351",
        "capsicum": "CO_351",
        "eucalyptus": "CO_357",
        "blueberry": "CO_358",
        "strawberry": "CO_359",
        "citrus": "CO_360",
        "orange": "CO_360",
        "lemon": "CO_360",
    }

    return crop_mapping.get(crop_lower)


def normalize_crop_ontology_id(term_id: str) -> str:
    """
    Normalize a Crop Ontology term ID to standard format.

    Args:
        term_id: Term ID (e.g., "CO_321_0000017", "CO321:0000017")

    Returns:
        Normalized ID (e.g., "CO_321:0000017")
    """
    # Handle various formats
    term_id = term_id.strip()

    # If no colon or underscore in local part, try to parse
    if ":" not in term_id:
        # Could be CO_321_0000017 format
        parts = term_id.split("_")
        if len(parts) >= 3 and parts[0].upper() == "CO":
            ontology_num = parts[1]
            local_id = "_".join(parts[2:])
            return f"CO_{ontology_num}:{local_id}"
        elif len(parts) == 2 and parts[0].upper().startswith("CO"):
            # CO321_0000017 format
            if len(parts[0]) > 2:
                ontology_num = parts[0][2:]
                return f"CO_{ontology_num}:{parts[1]}"

    return term_id


def get_crop_category(crop_name: str) -> Optional[str]:
    """
    Get the category for a crop.

    Args:
        crop_name: Common crop name

    Returns:
        Category name or None

    Example:
        category = get_crop_category("wheat")
        # Returns "Cereals"
    """
    crop_lower = crop_name.lower()

    categories = {
        "cereals": [
            "wheat",
            "rice",
            "maize",
            "corn",
            "barley",
            "oat",
            "sorghum",
            "pearl millet",
            "millet",
        ],
        "legumes": [
            "soybean",
            "soy",
            "chickpea",
            "cowpea",
            "pigeon pea",
            "pigeonpea",
            "lentil",
            "groundnut",
            "peanut",
            "common bean",
            "bean",
        ],
        "root_tuber": ["cassava", "potato", "sweet potato", "sweetpotato", "yam"],
        "fruits": [
            "banana",
            "musa",
            "apple",
            "grape",
            "vitis",
            "citrus",
            "orange",
            "lemon",
            "blueberry",
            "strawberry",
            "tomato",
            "olive",
        ],
        "vegetables": ["pepper", "capsicum"],
        "oil_crops": ["sunflower", "canola", "rapeseed", "castor", "castor bean"],
        "industrial": ["cotton", "eucalyptus", "sugarbeet", "beet"],
        "other": ["coconut", "brachiaria"],
    }

    for category, crops in categories.items():
        if crop_lower in crops:
            return category.replace("_", " ").title()

    return None


def get_related_crops(crop_name: str) -> List[str]:
    """
    Get crops related to a given crop (same category).

    Args:
        crop_name: Common crop name

    Returns:
        List of related crop names

    Example:
        related = get_related_crops("wheat")
        # Returns ["rice", "maize", "barley", "oat", "sorghum", ...]
    """
    category = get_crop_category(crop_name)
    if not category:
        return []

    crop_lower = crop_name.lower()

    categories = {
        "Cereals": ["wheat", "rice", "maize", "barley", "oat", "sorghum", "pearl millet"],
        "Legumes": [
            "soybean",
            "chickpea",
            "cowpea",
            "pigeon pea",
            "lentil",
            "groundnut",
            "common bean",
        ],
        "Root Tuber": ["cassava", "potato", "sweet potato", "yam"],
        "Fruits": [
            "banana",
            "apple",
            "grape",
            "citrus",
            "blueberry",
            "strawberry",
            "tomato",
            "olive",
        ],
        "Vegetables": ["pepper"],
        "Oil Crops": ["sunflower", "canola", "castor"],
        "Industrial": ["cotton", "eucalyptus", "beet"],
        "Other": ["coconut", "brachiaria"],
    }

    related = categories.get(category, [])
    return [c for c in related if c.lower() != crop_lower]


def search_crop_ontologies(
    query: str,
    crop_names: Optional[List[str]] = None,
) -> List[Tuple[str, str, str]]:
    """
    Search for a term across multiple crop ontologies without making API calls.

    This searches only the known ontology names and IDs.

    Args:
        query: Search query
        crop_names: Optional list of crop names to search

    Returns:
        List of tuples (ontology_id, ontology_name, match_reason)

    Example:
        matches = search_crop_ontologies("yield")
        for ont_id, ont_name, reason in matches:
            print(f"{ont_id}: {ont_name} ({reason})")
    """
    query_lower = query.lower()
    results = []

    search_space = CROP_ONTOLOGIES.items()
    if crop_names:
        target_ids = [get_ontology_id_for_crop(c) for c in crop_names]
        target_ids = [i for i in target_ids if i]
        search_space = [(k, v) for k, v in CROP_ONTOLOGIES.items() if k in target_ids]

    for ont_id, ont_name in search_space:
        if query_lower in ont_name.lower():
            results.append((ont_id, ont_name, "name_match"))
        elif query_lower in ont_id.lower():
            results.append((ont_id, ont_name, "id_match"))

    return results


def compare_crop_ontology_sizes() -> List[Dict[str, Any]]:
    """
    Compare the sizes of all known crop ontologies.

    Note: This requires API calls and may be slow.

    Returns:
        List of dicts with ontology info sorted by size
    """
    client = CropOntologyClient()

    sizes = []
    for ont_id, ont_name in CROP_ONTOLOGIES.items():
        try:
            traits = client.get_traits_by_ontology(ont_id)
            variables = client.get_variables_by_ontology(ont_id)

            sizes.append(
                {
                    "ontology_id": ont_id,
                    "ontology_name": ont_name,
                    "trait_count": len(traits),
                    "variable_count": len(variables),
                    "total_terms": len(traits) + len(variables),
                }
            )

        except CropOntologyError:
            sizes.append(
                {
                    "ontology_id": ont_id,
                    "ontology_name": ont_name,
                    "trait_count": 0,
                    "variable_count": 0,
                    "total_terms": 0,
                    "error": True,
                }
            )

    # Sort by total terms descending
    sizes.sort(key=lambda x: x["total_terms"], reverse=True)
    return sizes


def find_common_traits_across_crops(
    crop_names: List[str],
    min_similarity: float = 0.7,
) -> List[Dict[str, Any]]:
    """
    Find traits that are common across multiple crops.

    Args:
        crop_names: List of crop names to compare
        min_similarity: Minimum similarity threshold

    Returns:
        List of dicts describing common traits

    Example:
        common = find_common_traits_across_crops(["wheat", "rice", "maize"])
        for trait_group in common:
            print(f"Common trait: {trait_group['representative_name']}")
            for crop_trait in trait_group['traits']:
                print(f"  - {crop_trait['crop']}: {crop_trait['trait_name']}")
    """
    client = CropOntologyClient()

    # Get ontology IDs
    ontology_ids = []
    for crop in crop_names:
        ont_id = get_ontology_id_for_crop(crop)
        if ont_id:
            ontology_ids.append((crop, ont_id))

    if len(ontology_ids) < 2:
        return []

    # Get traits for each ontology
    all_traits: Dict[str, List[Trait]] = {}
    for crop, ont_id in ontology_ids:
        try:
            traits = client.get_traits_by_ontology(ont_id)
            all_traits[crop] = traits
        except CropOntologyError:
            all_traits[crop] = []

    # Find similar traits across ontologies
    common_groups = []

    # Use first crop as reference
    ref_crop, ref_ont_id = ontology_ids[0]
    ref_traits = all_traits.get(ref_crop, [])

    for ref_trait in ref_traits:
        group = {
            "representative_name": ref_trait.name,
            "representative_class": ref_trait.class_name,
            "traits": [
                {
                    "crop": ref_crop,
                    "ontology_id": ref_ont_id,
                    "trait_id": ref_trait.trait_id,
                    "trait_name": ref_trait.name,
                }
            ],
        }

        has_matches = True

        for other_crop, other_ont_id in ontology_ids[1:]:
            other_traits = all_traits.get(other_crop, [])
            best_match = None
            best_similarity = 0.0

            for other_trait in other_traits:
                similarity = client._calculate_trait_similarity(ref_trait, other_trait)
                if similarity >= min_similarity and similarity > best_similarity:
                    best_similarity = similarity
                    best_match = other_trait

            if best_match:
                group["traits"].append(
                    {
                        "crop": other_crop,
                        "ontology_id": other_ont_id,
                        "trait_id": best_match.trait_id,
                        "trait_name": best_match.name,
                        "similarity": best_similarity,
                    }
                )
            else:
                has_matches = False
                break

        if has_matches and len(group["traits"]) == len(ontology_ids):
            common_groups.append(group)

    return common_groups


# Extended crop information with scientific names
CROP_SCIENTIFIC_NAMES = {
    "CO_320": ("Banana", "Musa spp.", "Musaceae"),
    "CO_321": ("Wheat", "Triticum aestivum", "Poaceae"),
    "CO_322": ("Rice", "Oryza sativa", "Poaceae"),
    "CO_323": ("Oat", "Avena sativa", "Poaceae"),
    "CO_324": ("Pearl Millet", "Pennisetum glaucum", "Poaceae"),
    "CO_325": ("Chickpea", "Cicer arietinum", "Fabaceae"),
    "CO_326": ("Groundnut", "Arachis hypogaea", "Fabaceae"),
    "CO_327": ("Pigeon Pea", "Cajanus cajan", "Fabaceae"),
    "CO_328": ("Lentil", "Lens culinaris", "Fabaceae"),
    "CO_329": ("Barley", "Hordeum vulgare", "Poaceae"),
    "CO_330": ("Sunflower", "Helianthus annuus", "Asteraceae"),
    "CO_331": ("Beet", "Beta vulgaris", "Amaranthaceae"),
    "CO_332": ("Canola", "Brassica napus", "Brassicaceae"),
    "CO_333": ("Common Bean", "Phaseolus vulgaris", "Fabaceae"),
    "CO_334": ("Cassava", "Manihot esculenta", "Euphorbiaceae"),
    "CO_335": ("Maize", "Zea mays", "Poaceae"),
    "CO_336": ("Sorghum", "Sorghum bicolor", "Poaceae"),
    "CO_337": ("Soybean", "Glycine max", "Fabaceae"),
    "CO_338": ("Cowpea", "Vigna unguiculata", "Fabaceae"),
    "CO_339": ("Yam", "Dioscorea spp.", "Dioscoreaceae"),
    "CO_340": ("Musa", "Musa spp.", "Musaceae"),
    "CO_341": ("Castor Bean", "Ricinus communis", "Euphorbiaceae"),
    "CO_342": ("Cotton", "Gossypium spp.", "Malvaceae"),
    "CO_343": ("Potato", "Solanum tuberosum", "Solanaceae"),
    "CO_344": ("Grape", "Vitis vinifera", "Vitaceae"),
    "CO_345": ("Sweet Potato", "Ipomoea batatas", "Convolvulaceae"),
    "CO_346": ("Coconut", "Cocos nucifera", "Arecaceae"),
    "CO_347": ("Brachiaria", "Brachiaria spp.", "Poaceae"),
    "CO_348": ("Olive", "Olea europaea", "Oleaceae"),
    "CO_349": ("Apple", "Malus domestica", "Rosaceae"),
    "CO_350": ("Tomato", "Solanum lycopersicum", "Solanaceae"),
    "CO_351": ("Pepper", "Capsicum annuum", "Solanaceae"),
    "CO_357": ("Eucalyptus", "Eucalyptus spp.", "Myrtaceae"),
    "CO_358": ("Blueberry", "Vaccinium spp.", "Ericaceae"),
    "CO_359": ("Strawberry", "Fragaria × ananassa", "Rosaceae"),
    "CO_360": ("Citrus", "Citrus spp.", "Rutaceae"),
}


def get_crop_scientific_name(crop_or_ontology_id: str) -> Optional[Tuple[str, str, str]]:
    """
    Get the scientific name and family for a crop.

    Args:
        crop_or_ontology_id: Crop name or ontology ID

    Returns:
        Tuple of (common_name, scientific_name, family) or None

    Example:
        info = get_crop_scientific_name("wheat")
        # Returns ("Wheat", "Triticum aestivum", "Poaceae")
    """
    # Try as ontology ID
    if crop_or_ontology_id.upper().startswith("CO"):
        normalized = crop_or_ontology_id.upper()
        if "_" not in normalized:
            normalized = f"CO_{normalized[2:]}"
        return CROP_SCIENTIFIC_NAMES.get(normalized)

    # Try as crop name
    ont_id = get_ontology_id_for_crop(crop_or_ontology_id)
    if ont_id:
        return CROP_SCIENTIFIC_NAMES.get(ont_id)

    return None


def get_crops_by_family(family: str) -> List[Dict[str, str]]:
    """
    Get all crops belonging to a plant family.

    Args:
        family: Plant family name (e.g., "Poaceae", "Fabaceae")

    Returns:
        List of dicts with crop info

    Example:
        grasses = get_crops_by_family("Poaceae")
        for crop in grasses:
            print(f"{crop['common_name']}: {crop['scientific_name']}")
    """
    family_lower = family.lower()

    results = []
    for ont_id, (common_name, scientific_name, crop_family) in CROP_SCIENTIFIC_NAMES.items():
        if crop_family.lower() == family_lower:
            results.append(
                {
                    "ontology_id": ont_id,
                    "common_name": common_name,
                    "scientific_name": scientific_name,
                    "family": crop_family,
                }
            )

    return results


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Crop Ontology Client - Comprehensive Test")
    print("=" * 70)

    with get_crop_ontology_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available")
            exit(1)

        # Test BrAPI calls
        print("\n2. Getting available BrAPI calls...")
        calls = client.get_brapi_calls()
        print(f"   Found {len(calls)} available calls")
        for call in calls[:5]:
            print(f"   - {call.get('call', call)}")

        # Test ontology list
        print("\n3. Getting ontology list...")
        ontologies = client.get_ontology_list()
        print(f"   Found {len(ontologies)} ontologies:")
        for ont in ontologies[:5]:
            print(f"   - {ont.ontology_id}: {ont.name}")

        # Test getting traits for wheat
        print("\n4. Getting traits for Wheat (CO_321)...")
        try:
            traits = client.get_traits_by_ontology("CO_321")
            print(f"   Found {len(traits)} traits:")
            for trait in traits[:5]:
                print(f"   - {trait.trait_id}: {trait.name}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test getting a specific trait
        print("\n5. Getting specific trait CO_321:0000017...")
        try:
            trait = client.get_trait("CO_321:0000017")
            if trait:
                print(f"   ID: {trait.trait_id}")
                print(f"   Name: {trait.name}")
                print(
                    f"   Description: {trait.description[:100] if trait.description else 'N/A'}..."
                )
            else:
                print("   Trait not found")
        except Exception as e:
            print(f"   Error: {e}")

        # Test getting variables
        print("\n6. Getting variables for Wheat (CO_321)...")
        try:
            variables = client.get_variables_by_ontology("CO_321")
            print(f"   Found {len(variables)} variables:")
            for var in variables[:5]:
                print(f"   - {var.variable_id}: {var.name}")
                if var.trait_name:
                    print(f"     Trait: {var.trait_name}")
                if var.method_name:
                    print(f"     Method: {var.method_name}")
                if var.scale_name:
                    print(f"     Scale: {var.scale_name}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test statistics
        print("\n7. Getting ontology statistics...")
        try:
            stats = client.get_ontology_statistics()
            print(f"   Total ontologies: {stats.get('total_ontologies', 'N/A')}")
            print(f"   Total traits: {stats.get('total_traits', 'N/A')}")
            print(f"   Total variables: {stats.get('total_variables', 'N/A')}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test search
        print("\n8. Searching for 'grain yield' in wheat ontology...")
        try:
            results = client.search_terms("grain yield", ontology_id="CO_321")
            print(f"   Found {results.total_count} matches:")
            for item in results.items[:5]:
                item_id = getattr(item, "trait_id", None) or getattr(item, "variable_id", "unknown")
                print(f"   - {item_id}: {item.name}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test trait classes
        print("\n9. Getting trait classes for Wheat...")
        try:
            classes = client.get_trait_classes("CO_321")
            print(f"   Found {len(classes)} trait classes:")
            for cls in classes[:5]:
                print(f"   - {cls.class_name}: {cls.trait_count} traits")
        except Exception as e:
            print(f"   Error: {e}")

        # Test ontology summary
        print("\n10. Getting ontology summary for Wheat...")
        try:
            summary = client.get_ontology_summary("CO_321")
            print(f"   Ontology: {summary.ontology_name}")
            print(f"   Traits: {summary.trait_count}")
            print(f"   Variables: {summary.variable_count}")
            print(f"   Methods: {summary.method_count}")
            print(f"   Scales: {summary.scale_count}")
            print(f"   Completeness: {summary.completeness_score:.1%}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test validation
        print("\n11. Validating term IDs...")
        try:
            valid_result = client.validate_term_id("CO_321:0000017")
            print(
                f"   CO_321:0000017: valid={valid_result.is_valid}, type={valid_result.term_type}"
            )

            invalid_result = client.validate_term_id("CO_999:0000001")
            print(
                f"   CO_999:0000001: valid={invalid_result.is_valid}, error={invalid_result.error_message}"
            )
        except Exception as e:
            print(f"   Error: {e}")

        # Test batch operations
        print("\n12. Testing batch trait retrieval...")
        try:
            trait_ids = ["CO_321:0000017", "CO_321:0000023"]
            batch_traits = client.get_traits_batch(trait_ids)
            for trait_id, trait in batch_traits.items():
                if trait:
                    print(f"   {trait_id}: {trait.name}")
                else:
                    print(f"   {trait_id}: Not found")
        except Exception as e:
            print(f"   Error: {e}")

        # Test export
        print("\n13. Testing TSV export (first 500 chars)...")
        try:
            tsv = client.export_ontology_tsv("CO_321", include_variables=False)
            print(f"   {tsv[:500]}...")
        except Exception as e:
            print(f"   Error: {e}")

        # Test crop info
        print("\n14. Getting crop information...")
        try:
            crop_info = client.get_crop_info("wheat")
            if crop_info:
                print(f"   Crop: {crop_info.crop_name}")
                print(f"   Ontology: {crop_info.ontology_id}")
                print(f"   Traits: {crop_info.trait_count}")
                print(f"   Variables: {crop_info.variable_count}")
        except Exception as e:
            print(f"   Error: {e}")

        # Test convenience functions
        print("\n15. Testing convenience functions...")
        try:
            # Get ontology ID for crop
            ont_id = get_ontology_id_for_crop("maize")
            print(f"   Maize ontology: {ont_id}")

            # Get scientific name
            sci_name = get_crop_scientific_name("wheat")
            if sci_name:
                print(f"   Wheat: {sci_name[1]} ({sci_name[2]})")

            # Get crops by family
            grasses = get_crops_by_family("Poaceae")
            print(f"   Grasses (Poaceae): {len(grasses)} crops")
            for crop in grasses[:3]:
                print(f"     - {crop['common_name']}: {crop['scientific_name']}")

            # Get related crops
            related = get_related_crops("wheat")
            print(f"   Related to wheat: {', '.join(related[:5])}")

        except Exception as e:
            print(f"   Error: {e}")

        # Test cross-ontology comparison
        print("\n16. Testing cross-ontology trait comparison...")
        try:
            # Find similar traits in maize
            similar = client.find_similar_traits(
                "CO_321:0000017",  # Assuming this is a wheat trait
                target_ontology_ids=["CO_335"],  # Maize
                min_similarity=0.3,
                max_results=3,
            )
            print(f"   Found {len(similar)} similar traits in maize:")
            for comp in similar:
                print(f"   - {comp.trait2_name} (similarity: {comp.similarity_score:.2f})")
        except Exception as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
