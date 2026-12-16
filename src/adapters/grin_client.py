"""
GRIN-Global (Germplasm Resources Information Network) API Client.

This module provides a client for querying the USDA GRIN-Global database
for plant germplasm data, including accessions, taxonomy, and characterization
data.

GRIN-Global Resources:
- Main portal: https://npgsweb.ars-grin.gov/gringlobal/search
- GRIN-Global project: https://www.grin-global.org
- GitLab source: https://gitlab.com/GRIN-Global

Features:
- Search accessions by various criteria (taxon, country, genebank)
- Get accession passport data and details
- Query taxonomy (genus, species, family)
- Retrieve characterization/evaluation data
- Get crop descriptors
- Rate limiting (respectful to USDA servers)
- Response caching with TTL
- Automatic retries with exponential backoff

Note: This client uses web scraping and URL-based queries as GRIN-Global
does not currently provide a documented public REST API. The implementation
is designed to be updated when official API endpoints become available.

Example usage:
    # Create client
    client = GRINClient()

    # Search for accessions
    results = client.search_accessions(genus="Zea", species="mays")

    # Get accession details
    accession = client.get_accession("PI 587140")

    # Search taxonomy
    taxa = client.search_taxonomy(genus="Glycine")

    # Get characterization data
    data = client.get_characterization_data("PI 587140")
"""

import hashlib
import json
import logging
import re
import time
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
# Configuration and Constants
# =============================================================================


class GRINServer(Enum):
    """Supported GRIN server instances."""

    NPGS = "npgs"  # US National Plant Germplasm System (main)
    GRIN_GLOBAL = "grin_global"  # GRIN-Global network


@dataclass
class GRINConfig:
    """Configuration for GRIN client."""

    server: GRINServer
    base_url: str
    rate_limit: float = 2.0  # Requests per second (be respectful to USDA servers)
    cache_ttl: int = 600  # Cache TTL in seconds (10 minutes)
    timeout: int = 60  # Request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 1.0


# Pre-configured server instances
SERVER_CONFIGS = {
    GRINServer.NPGS: GRINConfig(
        server=GRINServer.NPGS,
        base_url="https://npgsweb.ars-grin.gov/gringlobal",
        rate_limit=2.0,
    ),
    GRINServer.GRIN_GLOBAL: GRINConfig(
        server=GRINServer.GRIN_GLOBAL,
        base_url="https://www.grin-global.org",
        rate_limit=2.0,
    ),
}


# Common crop descriptors in GRIN
GRIN_CROPS = {
    "maize": {"genus": "Zea", "species": "mays"},
    "soybean": {"genus": "Glycine", "species": "max"},
    "wheat": {"genus": "Triticum", "species": "aestivum"},
    "rice": {"genus": "Oryza", "species": "sativa"},
    "barley": {"genus": "Hordeum", "species": "vulgare"},
    "sorghum": {"genus": "Sorghum", "species": "bicolor"},
    "cotton": {"genus": "Gossypium", "species": "hirsutum"},
    "tomato": {"genus": "Solanum", "species": "lycopersicum"},
    "potato": {"genus": "Solanum", "species": "tuberosum"},
    "sunflower": {"genus": "Helianthus", "species": "annuus"},
    "peanut": {"genus": "Arachis", "species": "hypogaea"},
    "bean": {"genus": "Phaseolus", "species": "vulgaris"},
    "pea": {"genus": "Pisum", "species": "sativum"},
    "grape": {"genus": "Vitis", "species": "vinifera"},
    "apple": {"genus": "Malus", "species": "domestica"},
}


# USDA Genebank Sites
GENEBANK_SITES = {
    "NCRPIS": "North Central Regional Plant Introduction Station, Ames, IA",
    "NSGC": "National Small Grains Collection, Aberdeen, ID",
    "NCGRP": "National Center for Genetic Resources Preservation, Ft. Collins, CO",
    "PGRU": "Plant Genetic Resources Unit, Geneva, NY",
    "S9": "Plant Genetic Resources Conservation Unit, Griffin, GA",
    "WRPIS": "Western Regional Plant Introduction Station, Pullman, WA",
    "TGRC": "C.M. Rick Tomato Genetics Resource Center, Davis, CA",
    "GSOR": "Genetic Stocks Oryza Collection",
    "NALPGRU": "National Arid Land Plant Genetic Resource Unit, Parlier, CA",
    "NICRU": "National Ice Core Laboratory",
}


# =============================================================================
# Extended Domain Dictionaries
# =============================================================================

# Biological status codes (MCPD standard)
BIOLOGICAL_STATUS_CODES = {
    "100": "Wild",
    "110": "Natural",
    "120": "Semi-natural/wild",
    "130": "Semi-natural/sown",
    "200": "Weedy",
    "300": "Traditional cultivar/landrace",
    "400": "Breeding/research material",
    "410": "Breeder's line",
    "411": "Synthetic population",
    "412": "Hybrid",
    "413": "Founder stock/base population",
    "414": "Inbred line",
    "415": "Segregating population",
    "416": "Clonal selection",
    "420": "Genetic stock",
    "421": "Mutant",
    "422": "Cytogenetic stock",
    "423": "Other genetic stock",
    "500": "Advanced/improved cultivar",
    "600": "GMO",
    "999": "Other",
}

# Improvement status codes
IMPROVEMENT_STATUS = {
    "WILD": "Wild, not improved",
    "WEEDY": "Weedy form",
    "LANDRACE": "Traditional landrace",
    "IMPROVED": "Improved, modern cultivar",
    "BREEDING": "Breeding material",
    "GENETIC": "Genetic stock",
}

# Acquisition types
ACQUISITION_TYPES = {
    "COLLECTION": "Collected from nature",
    "DONATION": "Donated from another genebank",
    "EXCHANGE": "Obtained through exchange",
    "PURCHASE": "Purchased",
    "DEVELOPMENT": "Developed at institution",
}

# Storage types
STORAGE_TYPES = {
    "SEED_LONG": "Seed, long-term storage (-18°C)",
    "SEED_MEDIUM": "Seed, medium-term storage (0-10°C)",
    "SEED_SHORT": "Seed, short-term storage (active collection)",
    "FIELD": "Field collection",
    "IN_VITRO": "In vitro collection",
    "CRYO": "Cryopreserved",
    "DNA": "DNA storage",
}

# Descriptor categories
DESCRIPTOR_CATEGORIES = {
    "MORPHOLOGICAL": "Morphological traits",
    "AGRONOMIC": "Agronomic traits",
    "PHENOLOGICAL": "Phenological traits",
    "BIOCHEMICAL": "Biochemical/quality traits",
    "CYTOLOGICAL": "Cytological traits",
    "DISEASE": "Disease resistance",
    "PEST": "Pest resistance",
    "STRESS": "Abiotic stress tolerance",
    "MOLECULAR": "Molecular markers",
}

# Common trait categories by crop
CROP_TRAIT_CATEGORIES = {
    "maize": [
        "kernel_color",
        "kernel_type",
        "ear_height",
        "plant_height",
        "maturity",
        "disease_resistance",
    ],
    "soybean": [
        "seed_coat_color",
        "hilum_color",
        "flower_color",
        "maturity_group",
        "oil_content",
        "protein_content",
    ],
    "wheat": [
        "kernel_color",
        "plant_height",
        "heading_date",
        "winter_hardiness",
        "disease_resistance",
        "grain_quality",
    ],
    "rice": ["grain_type", "grain_length", "amylose_content", "aroma", "plant_height", "maturity"],
    "tomato": ["fruit_color", "fruit_shape", "fruit_size", "growth_habit", "disease_resistance"],
    "cotton": ["fiber_length", "fiber_strength", "fiber_fineness", "lint_percent", "boll_size"],
}

# Geographic regions for germplasm origin
GEOGRAPHIC_REGIONS = {
    "NORTH_AMERICA": ["United States", "Canada", "Mexico"],
    "CENTRAL_AMERICA": [
        "Guatemala",
        "Honduras",
        "El Salvador",
        "Nicaragua",
        "Costa Rica",
        "Panama",
        "Belize",
    ],
    "SOUTH_AMERICA": [
        "Brazil",
        "Argentina",
        "Peru",
        "Colombia",
        "Chile",
        "Ecuador",
        "Bolivia",
        "Venezuela",
    ],
    "EUROPE": [
        "Germany",
        "France",
        "United Kingdom",
        "Italy",
        "Spain",
        "Poland",
        "Ukraine",
        "Russia",
    ],
    "ASIA": [
        "China",
        "India",
        "Japan",
        "South Korea",
        "Thailand",
        "Vietnam",
        "Indonesia",
        "Philippines",
    ],
    "AFRICA": ["Ethiopia", "Kenya", "Nigeria", "South Africa", "Egypt", "Morocco", "Tanzania"],
    "OCEANIA": ["Australia", "New Zealand", "Papua New Guinea"],
}

# Centers of origin/diversity for major crops
CROP_CENTERS_OF_DIVERSITY = {
    "maize": ["Mexico", "Central America"],
    "soybean": ["China", "Japan", "Korea"],
    "wheat": ["Middle East", "Central Asia"],
    "rice": ["China", "India", "Southeast Asia"],
    "potato": ["Peru", "Bolivia"],
    "tomato": ["Peru", "Ecuador"],
    "cotton": ["Central America", "Africa", "India"],
    "sunflower": ["North America"],
    "peanut": ["South America"],
    "common_bean": ["Central America", "South America"],
}


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class Accession:
    """Plant germplasm accession from GRIN."""

    accession_id: str  # Primary identifier (e.g., "PI 587140")
    accession_number: Optional[str] = None
    # Taxonomy
    genus: Optional[str] = None
    species: Optional[str] = None
    subspecies: Optional[str] = None
    variety: Optional[str] = None
    taxon: Optional[str] = None  # Full taxonomic name
    common_name: Optional[str] = None
    # Passport data
    origin_country: Optional[str] = None
    origin_state: Optional[str] = None
    collection_site: Optional[str] = None
    latitude: Optional[float] = None
    longitude: Optional[float] = None
    elevation: Optional[float] = None
    collection_date: Optional[str] = None
    collector: Optional[str] = None
    # Genebank info
    genebank_site: Optional[str] = None
    genebank_name: Optional[str] = None
    # Status
    availability: Optional[str] = None
    improvement_status: Optional[str] = None
    biological_status: Optional[str] = None
    # Additional info
    pedigree: Optional[str] = None
    received_from: Optional[str] = None
    donor_number: Optional[str] = None
    other_identifiers: List[str] = field(default_factory=list)
    # Raw data
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "accession_id": self.accession_id,
            "accession_number": self.accession_number,
            "genus": self.genus,
            "species": self.species,
            "subspecies": self.subspecies,
            "variety": self.variety,
            "taxon": self.taxon,
            "common_name": self.common_name,
            "origin_country": self.origin_country,
            "origin_state": self.origin_state,
            "collection_site": self.collection_site,
            "latitude": self.latitude,
            "longitude": self.longitude,
            "elevation": self.elevation,
            "collection_date": self.collection_date,
            "collector": self.collector,
            "genebank_site": self.genebank_site,
            "genebank_name": self.genebank_name,
            "availability": self.availability,
            "improvement_status": self.improvement_status,
            "biological_status": self.biological_status,
            "pedigree": self.pedigree,
            "other_identifiers": self.other_identifiers,
        }

    @property
    def full_taxon(self) -> str:
        """Return the full taxonomic name."""
        if self.taxon:
            return self.taxon
        parts = [p for p in [self.genus, self.species, self.subspecies, self.variety] if p]
        return " ".join(parts) if parts else "Unknown"

    @property
    def location_string(self) -> Optional[str]:
        """Return formatted location string."""
        parts = []
        if self.collection_site:
            parts.append(self.collection_site)
        if self.origin_state:
            parts.append(self.origin_state)
        if self.origin_country:
            parts.append(self.origin_country)
        return ", ".join(parts) if parts else None


@dataclass
class Taxon:
    """Taxonomic information from GRIN."""

    taxon_id: str
    genus: str
    species: Optional[str] = None
    subspecies: Optional[str] = None
    variety: Optional[str] = None
    forma: Optional[str] = None
    authority: Optional[str] = None
    full_name: Optional[str] = None
    common_names: List[str] = field(default_factory=list)
    family: Optional[str] = None
    subfamily: Optional[str] = None
    tribe: Optional[str] = None
    # Status
    taxonomic_status: Optional[str] = None  # accepted, synonym, etc.
    accepted_name: Optional[str] = None  # If this is a synonym
    # Distribution
    native_distribution: List[str] = field(default_factory=list)
    introduced_distribution: List[str] = field(default_factory=list)
    # Statistics
    accession_count: Optional[int] = None
    # Raw data
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "taxon_id": self.taxon_id,
            "genus": self.genus,
            "species": self.species,
            "subspecies": self.subspecies,
            "variety": self.variety,
            "forma": self.forma,
            "authority": self.authority,
            "full_name": self.full_name,
            "common_names": self.common_names,
            "family": self.family,
            "subfamily": self.subfamily,
            "tribe": self.tribe,
            "taxonomic_status": self.taxonomic_status,
            "accepted_name": self.accepted_name,
            "native_distribution": self.native_distribution,
            "introduced_distribution": self.introduced_distribution,
            "accession_count": self.accession_count,
        }

    @property
    def scientific_name(self) -> str:
        """Return the scientific name."""
        if self.full_name:
            return self.full_name
        parts = [self.genus]
        if self.species:
            parts.append(self.species)
        if self.subspecies:
            parts.append(f"subsp. {self.subspecies}")
        if self.variety:
            parts.append(f"var. {self.variety}")
        if self.authority:
            parts.append(self.authority)
        return " ".join(parts)


@dataclass
class CharacterizationData:
    """Characterization/evaluation data for an accession."""

    accession_id: str
    descriptor_name: str
    descriptor_code: Optional[str] = None
    value: Optional[str] = None
    numeric_value: Optional[float] = None
    unit: Optional[str] = None
    observation_date: Optional[str] = None
    method: Optional[str] = None
    environment: Optional[str] = None
    notes: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "accession_id": self.accession_id,
            "descriptor_name": self.descriptor_name,
            "descriptor_code": self.descriptor_code,
            "value": self.value,
            "numeric_value": self.numeric_value,
            "unit": self.unit,
            "observation_date": self.observation_date,
            "method": self.method,
            "environment": self.environment,
            "notes": self.notes,
        }


@dataclass
class CropDescriptor:
    """Crop descriptor definition from GRIN."""

    descriptor_id: str
    name: str
    code: Optional[str] = None
    description: Optional[str] = None
    crop: Optional[str] = None
    category: Optional[str] = None  # e.g., morphological, agronomic, biochemical
    data_type: Optional[str] = None  # numeric, categorical, text
    unit: Optional[str] = None
    min_value: Optional[float] = None
    max_value: Optional[float] = None
    allowed_values: List[str] = field(default_factory=list)
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "descriptor_id": self.descriptor_id,
            "name": self.name,
            "code": self.code,
            "description": self.description,
            "crop": self.crop,
            "category": self.category,
            "data_type": self.data_type,
            "unit": self.unit,
            "min_value": self.min_value,
            "max_value": self.max_value,
            "allowed_values": self.allowed_values,
        }


@dataclass
class SearchResults:
    """Container for search results with pagination info."""

    results: List[Any]
    total_count: int
    offset: int = 0
    limit: int = 100
    query: Optional[str] = None

    @property
    def has_more(self) -> bool:
        """Check if there are more results available."""
        return (self.offset + len(self.results)) < self.total_count

    @property
    def next_offset(self) -> int:
        """Get the offset for the next page of results."""
        return self.offset + len(self.results)


@dataclass
class ImageInfo:
    """Image information for an accession."""

    image_id: str
    accession_id: str
    url: Optional[str] = None
    thumbnail_url: Optional[str] = None
    caption: Optional[str] = None
    image_type: Optional[str] = None  # plant, seed, field, etc.
    date_taken: Optional[str] = None
    photographer: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "image_id": self.image_id,
            "accession_id": self.accession_id,
            "url": self.url,
            "thumbnail_url": self.thumbnail_url,
            "caption": self.caption,
            "image_type": self.image_type,
            "date_taken": self.date_taken,
            "photographer": self.photographer,
        }


@dataclass
class InventoryInfo:
    """Inventory/availability information for an accession."""

    accession_id: str
    inventory_id: Optional[str] = None
    form: Optional[str] = None  # seed, cutting, etc.
    quantity_available: Optional[int] = None
    quantity_unit: Optional[str] = None
    availability_status: Optional[str] = None  # available, limited, unavailable
    distribution_form: Optional[str] = None
    last_updated: Optional[str] = None
    genebank_site: Optional[str] = None
    notes: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "accession_id": self.accession_id,
            "inventory_id": self.inventory_id,
            "form": self.form,
            "quantity_available": self.quantity_available,
            "quantity_unit": self.quantity_unit,
            "availability_status": self.availability_status,
            "distribution_form": self.distribution_form,
            "last_updated": self.last_updated,
            "genebank_site": self.genebank_site,
            "notes": self.notes,
        }


@dataclass
class CollectionExpedition:
    """Collection expedition/trip information."""

    expedition_id: str
    name: Optional[str] = None
    collectors: List[str] = field(default_factory=list)
    start_date: Optional[str] = None
    end_date: Optional[str] = None
    countries: List[str] = field(default_factory=list)
    accession_count: Optional[int] = None
    target_taxa: List[str] = field(default_factory=list)
    funding_source: Optional[str] = None
    notes: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "expedition_id": self.expedition_id,
            "name": self.name,
            "collectors": self.collectors,
            "start_date": self.start_date,
            "end_date": self.end_date,
            "countries": self.countries,
            "accession_count": self.accession_count,
            "target_taxa": self.target_taxa,
            "funding_source": self.funding_source,
            "notes": self.notes,
        }


@dataclass
class GeographicRegion:
    """Geographic region information."""

    region_id: str
    name: str
    region_type: str  # country, state, province, district
    parent_region: Optional[str] = None
    iso_code: Optional[str] = None
    accession_count: Optional[int] = None
    latitude_range: Optional[Tuple[float, float]] = None
    longitude_range: Optional[Tuple[float, float]] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "region_id": self.region_id,
            "name": self.name,
            "region_type": self.region_type,
            "parent_region": self.parent_region,
            "iso_code": self.iso_code,
            "accession_count": self.accession_count,
            "latitude_range": self.latitude_range,
            "longitude_range": self.longitude_range,
        }


@dataclass
class TraitObservation:
    """Trait observation/phenotype data."""

    observation_id: str
    accession_id: str
    trait_name: str
    trait_code: Optional[str] = None
    value: Optional[str] = None
    numeric_value: Optional[float] = None
    unit: Optional[str] = None
    observation_date: Optional[str] = None
    environment: Optional[str] = None
    location: Optional[str] = None
    method: Optional[str] = None
    replicate: Optional[int] = None
    notes: Optional[str] = None
    raw_data: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "observation_id": self.observation_id,
            "accession_id": self.accession_id,
            "trait_name": self.trait_name,
            "trait_code": self.trait_code,
            "value": self.value,
            "numeric_value": self.numeric_value,
            "unit": self.unit,
            "observation_date": self.observation_date,
            "environment": self.environment,
            "location": self.location,
            "method": self.method,
            "replicate": self.replicate,
            "notes": self.notes,
        }


# =============================================================================
# Enhanced Data Classes for Batch Operations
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
class AccessionProfile:
    """Comprehensive accession profile with characterization data."""

    accession_id: str
    taxon: Optional[str] = None
    origin_country: Optional[str] = None
    genebank_site: Optional[str] = None
    biological_status: Optional[str] = None
    availability: Optional[str] = None
    trait_count: int = 0
    image_count: int = 0
    traits: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession_id": self.accession_id,
            "taxon": self.taxon,
            "origin_country": self.origin_country,
            "genebank_site": self.genebank_site,
            "biological_status": self.biological_status,
            "availability": self.availability,
            "trait_count": self.trait_count,
            "image_count": self.image_count,
            "traits": self.traits,
        }


@dataclass
class TaxonSummary:
    """Summary statistics for a taxon."""

    taxon_id: str
    genus: str
    species: Optional[str] = None
    accession_count: int = 0
    country_count: int = 0
    genebank_count: int = 0
    available_count: int = 0
    countries: List[str] = field(default_factory=list)
    genebanks: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "taxon_id": self.taxon_id,
            "genus": self.genus,
            "species": self.species,
            "accession_count": self.accession_count,
            "country_count": self.country_count,
            "genebank_count": self.genebank_count,
            "available_count": self.available_count,
            "countries": self.countries,
            "genebanks": self.genebanks,
        }


@dataclass
class CollectionAnalysis:
    """Analysis of a germplasm collection."""

    genus: str
    species: Optional[str] = None
    total_accessions: int = 0
    wild_accessions: int = 0
    cultivated_accessions: int = 0
    available_accessions: int = 0
    georeferenced_accessions: int = 0
    countries_represented: int = 0
    genebanks_holding: int = 0
    top_countries: Dict[str, int] = field(default_factory=dict)
    biological_status_distribution: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "genus": self.genus,
            "species": self.species,
            "total_accessions": self.total_accessions,
            "wild_accessions": self.wild_accessions,
            "cultivated_accessions": self.cultivated_accessions,
            "available_accessions": self.available_accessions,
            "georeferenced_accessions": self.georeferenced_accessions,
            "countries_represented": self.countries_represented,
            "genebanks_holding": self.genebanks_holding,
            "top_countries": self.top_countries,
            "biological_status_distribution": self.biological_status_distribution,
        }


# =============================================================================
# Rate Limiter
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


# =============================================================================
# Response Cache
# =============================================================================


class ResponseCache:
    """Simple in-memory cache for API responses with TTL."""

    def __init__(self, ttl: int = 600):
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


# =============================================================================
# Exceptions
# =============================================================================


class GRINError(Exception):
    """Base exception for GRIN client errors."""

    pass


class GRINConnectionError(GRINError):
    """Connection error to GRIN server."""

    pass


class GRINAPIError(GRINError):
    """API error from GRIN server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class GRINNotFoundError(GRINError):
    """Resource not found error."""

    pass


class GRINRateLimitError(GRINError):
    """Rate limit exceeded error."""

    pass


class GRINParseError(GRINError):
    """Error parsing GRIN response."""

    pass


# =============================================================================
# GRIN Client
# =============================================================================


class GRINClient:
    """
    GRIN-Global (Germplasm Resources Information Network) client.

    Provides access to plant germplasm data from the USDA National Plant
    Germplasm System and GRIN-Global network.

    Features:
    - Search accessions by taxonomy, geography, genebank
    - Get detailed accession passport data
    - Query taxonomy database
    - Retrieve characterization/evaluation data
    - Rate limiting
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = GRINClient()

        # Search for maize accessions
        results = client.search_accessions(
            genus="Zea",
            species="mays",
            country="Mexico"
        )

        # Get accession details
        accession = client.get_accession("PI 587140")
        print(f"Taxon: {accession.full_taxon}")
        print(f"Origin: {accession.location_string}")

        # Search taxonomy
        taxa = client.search_taxonomy(genus="Glycine")

        # Get characterization data
        data = client.get_characterization_data("PI 587140")
    """

    def __init__(
        self,
        server: GRINServer = GRINServer.NPGS,
        config: Optional[GRINConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize GRIN client.

        Args:
            server: The GRIN server to connect to
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.server = server
        self.config = config or SERVER_CONFIGS[server]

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
                "User-Agent": "AgBioData-MCP-GRINClient/1.0 (Research use; https://agbiodata.org)",
                "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8",
                "Accept-Language": "en-US,en;q=0.5",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized GRIN client for {server.value} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
        accept_json: bool = False,
    ) -> Union[str, Dict[str, Any]]:
        """
        Make an HTTP request to the GRIN server.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests
            accept_json: Whether to expect JSON response

        Returns:
            Response content (HTML string or parsed JSON)

        Raises:
            GRINConnectionError: On connection failure
            GRINAPIError: On API error
            GRINNotFoundError: When resource not found
            GRINRateLimitError: When rate limited
        """
        url = f"{self.config.base_url}/{endpoint}"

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
            headers = {}
            if accept_json:
                headers["Accept"] = "application/json"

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
                    data=data,
                    headers=headers,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise GRINNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise GRINRateLimitError(f"Rate limit exceeded. Retry after {retry_after} seconds.")
            elif response.status_code == 400:
                raise GRINAPIError(f"Bad request: {response.text[:500]}", status_code=400)

            response.raise_for_status()

            # Parse response
            if accept_json:
                try:
                    result = response.json()
                except json.JSONDecodeError:
                    result = response.text
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise GRINConnectionError(f"Failed to connect to {self.server.value}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise GRINConnectionError(f"Request timeout for {self.server.value}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response is not None else None
            raise GRINAPIError(f"HTTP error: {e}", status_code=status_code)

    # =========================================================================
    # Connection Test
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the GRIN server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            self._make_request("search")
            return True
        except GRINError:
            return False

    # =========================================================================
    # Accession Search and Retrieval
    # =========================================================================

    def search_accessions(
        self,
        query: Optional[str] = None,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        taxon: Optional[str] = None,
        country: Optional[str] = None,
        state: Optional[str] = None,
        genebank: Optional[str] = None,
        availability: Optional[str] = None,
        has_images: Optional[bool] = None,
        has_genomic_data: Optional[bool] = None,
        crop: Optional[str] = None,
        limit: int = 100,
        offset: int = 0,
    ) -> SearchResults:
        """
        Search for germplasm accessions.

        Args:
            query: Free-text search query
            genus: Filter by genus name
            species: Filter by species epithet
            taxon: Filter by full taxon name
            country: Filter by country of origin
            state: Filter by state/province of origin
            genebank: Filter by genebank site code (e.g., "NCRPIS")
            availability: Filter by availability status
            has_images: Filter for accessions with images
            has_genomic_data: Filter for accessions with genomic data
            crop: Common crop name (will be converted to genus/species)
            limit: Maximum results to return
            offset: Starting offset for pagination

        Returns:
            SearchResults containing list of Accession objects
        """
        params = {}

        # Handle crop name conversion
        if crop and crop.lower() in GRIN_CROPS:
            crop_info = GRIN_CROPS[crop.lower()]
            if not genus:
                genus = crop_info["genus"]
            if not species:
                species = crop_info["species"]

        # Build search parameters
        if query:
            params["q"] = query
        if genus:
            params["genus"] = genus
        if species:
            params["species"] = species
        if taxon:
            params["taxon"] = taxon
        if country:
            params["country"] = country
        if state:
            params["state"] = state
        if genebank:
            params["site"] = genebank
        if availability:
            params["avail"] = availability
        if has_images is not None:
            params["hasImages"] = "true" if has_images else "false"
        if has_genomic_data is not None:
            params["hasGenomicData"] = "true" if has_genomic_data else "false"

        params["limit"] = limit
        params["offset"] = offset

        logger.info(f"Searching accessions with params: {params}")

        try:
            # Make request to search endpoint
            response = self._make_request("search", params=params)

            # Parse the response
            accessions = self._parse_accession_search_results(response)

            # Extract total count from response if available
            total_count = self._extract_total_count(response)
            if total_count is None:
                total_count = len(accessions) + offset

            return SearchResults(
                results=accessions,
                total_count=total_count,
                offset=offset,
                limit=limit,
                query=str(params),
            )

        except GRINNotFoundError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=offset,
                limit=limit,
                query=str(params),
            )

    def search_accessions_by_list(
        self,
        accession_ids: List[str],
    ) -> List[Accession]:
        """
        Search for multiple accessions by their IDs.

        Args:
            accession_ids: List of accession identifiers (e.g., ["PI 587140", "PI 123456"])

        Returns:
            List of Accession objects found
        """
        if not accession_ids:
            return []

        # Join accession IDs for list search
        id_list = "\n".join(accession_ids)

        params = {
            "q": id_list,
            "searchType": "list",
        }

        logger.info(f"Searching for {len(accession_ids)} accessions by list")

        try:
            response = self._make_request("search", params=params, method="POST", data=params)
            return self._parse_accession_search_results(response)
        except GRINError as e:
            logger.error(f"Error searching accessions by list: {e}")
            return []

    def get_accession(
        self,
        accession_id: str,
    ) -> Accession:
        """
        Get detailed information for a single accession.

        Args:
            accession_id: Accession identifier (e.g., "PI 587140", "Ames 1234")

        Returns:
            Accession object with full details

        Raises:
            GRINNotFoundError: If accession not found
        """
        # Normalize the accession ID
        normalized_id = self._normalize_accession_id(accession_id)

        logger.info(f"Getting accession details for: {normalized_id}")

        # Try to get accession detail page
        params = {"id": normalized_id}

        try:
            response = self._make_request("accessiondetail", params=params)
            return self._parse_accession_detail(response, normalized_id)
        except GRINNotFoundError:
            raise GRINNotFoundError(f"Accession not found: {accession_id}")

    def get_accession_passport(
        self,
        accession_id: str,
    ) -> Dict[str, Any]:
        """
        Get passport data for an accession.

        Passport data includes origin information, collection details,
        and donor information.

        Args:
            accession_id: Accession identifier

        Returns:
            Dictionary containing passport data fields
        """
        accession = self.get_accession(accession_id)

        return {
            "accession_id": accession.accession_id,
            "taxon": accession.full_taxon,
            "origin_country": accession.origin_country,
            "origin_state": accession.origin_state,
            "collection_site": accession.collection_site,
            "latitude": accession.latitude,
            "longitude": accession.longitude,
            "elevation": accession.elevation,
            "collection_date": accession.collection_date,
            "collector": accession.collector,
            "donor_number": accession.donor_number,
            "received_from": accession.received_from,
            "improvement_status": accession.improvement_status,
            "biological_status": accession.biological_status,
        }

    def get_accession_availability(
        self,
        accession_id: str,
    ) -> Dict[str, Any]:
        """
        Get availability information for an accession.

        Args:
            accession_id: Accession identifier

        Returns:
            Dictionary containing availability status and distribution info
        """
        accession = self.get_accession(accession_id)

        return {
            "accession_id": accession.accession_id,
            "availability": accession.availability,
            "genebank_site": accession.genebank_site,
            "genebank_name": accession.genebank_name,
        }

    # =========================================================================
    # Taxonomy Search
    # =========================================================================

    def search_taxonomy(
        self,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        family: Optional[str] = None,
        common_name: Optional[str] = None,
        include_synonyms: bool = False,
        limit: int = 100,
        offset: int = 0,
    ) -> SearchResults:
        """
        Search the GRIN taxonomy database.

        Args:
            genus: Filter by genus name
            species: Filter by species epithet
            family: Filter by family name
            common_name: Search by common name
            include_synonyms: Include taxonomic synonyms in results
            limit: Maximum results to return
            offset: Starting offset for pagination

        Returns:
            SearchResults containing list of Taxon objects
        """
        params = {}

        if genus:
            params["genus"] = genus
        if species:
            params["species"] = species
        if family:
            params["family"] = family
        if common_name:
            params["commonName"] = common_name
        if include_synonyms:
            params["includeSynonyms"] = "true"

        params["limit"] = limit
        params["offset"] = offset

        logger.info(f"Searching taxonomy with params: {params}")

        try:
            response = self._make_request("taxon/taxonomyquery", params=params)
            taxa = self._parse_taxonomy_search_results(response)

            total_count = self._extract_total_count(response)
            if total_count is None:
                total_count = len(taxa) + offset

            return SearchResults(
                results=taxa,
                total_count=total_count,
                offset=offset,
                limit=limit,
                query=str(params),
            )

        except GRINNotFoundError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=offset,
                limit=limit,
                query=str(params),
            )

    def get_taxon(
        self,
        taxon_id: str,
    ) -> Taxon:
        """
        Get detailed taxonomy information.

        Args:
            taxon_id: Taxonomy identifier

        Returns:
            Taxon object with full details

        Raises:
            GRINNotFoundError: If taxon not found
        """
        logger.info(f"Getting taxon details for: {taxon_id}")

        params = {"id": taxon_id}

        try:
            response = self._make_request("taxon/taxonomydetail", params=params)
            return self._parse_taxon_detail(response, taxon_id)
        except GRINNotFoundError:
            raise GRINNotFoundError(f"Taxon not found: {taxon_id}")

    def search_genus(
        self,
        query: str,
        family: Optional[str] = None,
        limit: int = 100,
    ) -> List[str]:
        """
        Search for genus names.

        Args:
            query: Genus name or prefix to search
            family: Optional family filter
            limit: Maximum results

        Returns:
            List of matching genus names
        """
        params = {"genus": query}
        if family:
            params["family"] = family
        params["limit"] = limit

        try:
            response = self._make_request("taxon/taxonomyquery", params=params)
            taxa = self._parse_taxonomy_search_results(response)
            # Extract unique genus names
            genera = list(set(t.genus for t in taxa if t.genus))
            return sorted(genera)
        except GRINError:
            return []

    def search_species(
        self,
        genus: str,
        query: Optional[str] = None,
        limit: int = 100,
    ) -> List[Taxon]:
        """
        Search for species within a genus.

        Args:
            genus: Genus name
            query: Optional species name filter
            limit: Maximum results

        Returns:
            List of Taxon objects
        """
        params = {"genus": genus}
        if query:
            params["species"] = query
        params["limit"] = limit

        try:
            response = self._make_request("taxon/taxonomyquery", params=params)
            return self._parse_taxonomy_search_results(response)
        except GRINError:
            return []

    # =========================================================================
    # Characterization Data
    # =========================================================================

    def get_characterization_data(
        self,
        accession_id: str,
        descriptor: Optional[str] = None,
    ) -> List[CharacterizationData]:
        """
        Get characterization/evaluation data for an accession.

        Args:
            accession_id: Accession identifier
            descriptor: Optional filter for specific descriptor

        Returns:
            List of CharacterizationData objects
        """
        normalized_id = self._normalize_accession_id(accession_id)
        logger.info(f"Getting characterization data for: {normalized_id}")

        params = {"id": normalized_id}
        if descriptor:
            params["descriptor"] = descriptor

        try:
            response = self._make_request("accessiondetail", params=params)
            return self._parse_characterization_data(response, normalized_id)
        except GRINError as e:
            logger.error(f"Error getting characterization data: {e}")
            return []

    def get_crop_descriptors(
        self,
        crop: str,
    ) -> List[CropDescriptor]:
        """
        Get list of descriptors available for a crop.

        Args:
            crop: Crop name (common name or genus)

        Returns:
            List of CropDescriptor objects
        """
        # Convert common name to genus if needed
        if crop.lower() in GRIN_CROPS:
            genus = GRIN_CROPS[crop.lower()]["genus"]
        else:
            genus = crop

        logger.info(f"Getting descriptors for crop: {genus}")

        params = {"crop": genus}

        try:
            response = self._make_request("descriptors", params=params)
            return self._parse_crop_descriptors(response)
        except GRINError as e:
            logger.error(f"Error getting crop descriptors: {e}")
            return []

    # =========================================================================
    # Crop Wild Relatives
    # =========================================================================

    def search_crop_wild_relatives(
        self,
        crop: str,
        gene_pool: Optional[str] = None,
        country: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for crop wild relatives.

        Args:
            crop: Crop name (e.g., "maize", "soybean")
            gene_pool: Filter by gene pool (primary, secondary, tertiary)
            country: Filter by country of origin
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        # Get crop genus
        if crop.lower() in GRIN_CROPS:
            genus = GRIN_CROPS[crop.lower()]["genus"]
        else:
            genus = crop

        params = {
            "genus": genus,
            "wildRelatives": "true",
        }

        if gene_pool:
            params["genePool"] = gene_pool
        if country:
            params["country"] = country
        params["limit"] = limit

        logger.info(f"Searching crop wild relatives for: {genus}")

        try:
            response = self._make_request("search", params=params)
            accessions = self._parse_accession_search_results(response)

            return SearchResults(
                results=accessions,
                total_count=len(accessions),
                offset=0,
                limit=limit,
                query=str(params),
            )
        except GRINError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=0,
                limit=limit,
                query=str(params),
            )

    # =========================================================================
    # Geographic Search Methods
    # =========================================================================

    def search_by_coordinates(
        self,
        latitude: float,
        longitude: float,
        radius_km: float = 50.0,
        genus: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for accessions collected near a geographic point.

        Args:
            latitude: Center latitude in decimal degrees
            longitude: Center longitude in decimal degrees
            radius_km: Search radius in kilometers
            genus: Optional genus filter
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        params = {
            "lat": latitude,
            "lon": longitude,
            "radius": radius_km,
        }

        if genus:
            params["genus"] = genus
        params["limit"] = limit

        logger.info(f"Searching accessions near ({latitude}, {longitude})")

        try:
            response = self._make_request("search", params=params)
            accessions = self._parse_accession_search_results(response)

            return SearchResults(
                results=accessions,
                total_count=len(accessions),
                offset=0,
                limit=limit,
                query=str(params),
            )
        except GRINError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=0,
                limit=limit,
                query=str(params),
            )

    def search_by_bounding_box(
        self,
        min_lat: float,
        max_lat: float,
        min_lon: float,
        max_lon: float,
        genus: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for accessions within a geographic bounding box.

        Args:
            min_lat: Minimum latitude
            max_lat: Maximum latitude
            min_lon: Minimum longitude
            max_lon: Maximum longitude
            genus: Optional genus filter
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        params = {
            "minLat": min_lat,
            "maxLat": max_lat,
            "minLon": min_lon,
            "maxLon": max_lon,
        }

        if genus:
            params["genus"] = genus
        params["limit"] = limit

        logger.info("Searching accessions in bounding box")

        try:
            response = self._make_request("search", params=params)
            accessions = self._parse_accession_search_results(response)

            return SearchResults(
                results=accessions,
                total_count=len(accessions),
                offset=0,
                limit=limit,
                query=str(params),
            )
        except GRINError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=0,
                limit=limit,
                query=str(params),
            )

    def get_countries(
        self,
        genus: Optional[str] = None,
    ) -> List[GeographicRegion]:
        """
        Get list of countries with germplasm collections.

        Args:
            genus: Optional genus to filter by

        Returns:
            List of GeographicRegion objects
        """
        params = {}
        if genus:
            params["genus"] = genus

        try:
            response = self._make_request("geography/countries", params=params)
            return self._parse_geographic_regions(response, "country")
        except GRINError:
            return []

    def get_accessions_by_country(
        self,
        country: str,
        genus: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Get accessions from a specific country.

        Args:
            country: Country name or ISO code
            genus: Optional genus filter
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        return self.search_accessions(
            country=country,
            genus=genus,
            limit=limit,
        )

    def get_geographic_distribution(
        self,
        genus: str,
        species: Optional[str] = None,
    ) -> Dict[str, int]:
        """
        Get geographic distribution of accessions.

        Args:
            genus: Genus name
            species: Optional species filter

        Returns:
            Dictionary mapping country to accession count
        """
        results = self.search_accessions(
            genus=genus,
            species=species,
            limit=10000,
        )

        distribution: Dict[str, int] = {}
        for acc in results.results:
            if acc.origin_country:
                distribution[acc.origin_country] = distribution.get(acc.origin_country, 0) + 1

        return dict(sorted(distribution.items(), key=lambda x: -x[1]))

    # =========================================================================
    # Image Methods
    # =========================================================================

    def get_accession_images(
        self,
        accession_id: str,
    ) -> List[ImageInfo]:
        """
        Get images for an accession.

        Args:
            accession_id: Accession identifier

        Returns:
            List of ImageInfo objects
        """
        normalized_id = self._normalize_accession_id(accession_id)
        logger.info(f"Getting images for: {normalized_id}")

        params = {"id": normalized_id, "images": "true"}

        try:
            response = self._make_request("accessiondetail", params=params)
            return self._parse_accession_images(response, normalized_id)
        except GRINError:
            return []

    def search_accessions_with_images(
        self,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        country: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for accessions that have images available.

        Args:
            genus: Optional genus filter
            species: Optional species filter
            country: Optional country filter
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        return self.search_accessions(
            genus=genus,
            species=species,
            country=country,
            has_images=True,
            limit=limit,
        )

    # =========================================================================
    # Inventory and Availability Methods
    # =========================================================================

    def get_inventory(
        self,
        accession_id: str,
    ) -> Optional[InventoryInfo]:
        """
        Get inventory/availability information for an accession.

        Args:
            accession_id: Accession identifier

        Returns:
            InventoryInfo object or None
        """
        normalized_id = self._normalize_accession_id(accession_id)
        logger.info(f"Getting inventory for: {normalized_id}")

        params = {"id": normalized_id}

        try:
            response = self._make_request("accessiondetail", params=params)
            return self._parse_inventory_info(response, normalized_id)
        except GRINError:
            return None

    def search_available_accessions(
        self,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        country: Optional[str] = None,
        genebank: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for accessions that are available for distribution.

        Args:
            genus: Optional genus filter
            species: Optional species filter
            country: Optional country filter
            genebank: Optional genebank site filter
            limit: Maximum results

        Returns:
            SearchResults containing available Accession objects
        """
        return self.search_accessions(
            genus=genus,
            species=species,
            country=country,
            genebank=genebank,
            availability="available",
            limit=limit,
        )

    def check_availability(
        self,
        accession_ids: List[str],
    ) -> Dict[str, str]:
        """
        Check availability status for multiple accessions.

        Args:
            accession_ids: List of accession identifiers

        Returns:
            Dictionary mapping accession ID to availability status
        """
        results: Dict[str, str] = {}

        for acc_id in accession_ids:
            try:
                accession = self.get_accession(acc_id)
                results[acc_id] = accession.availability or "unknown"
            except GRINError:
                results[acc_id] = "not_found"

        return results

    # =========================================================================
    # Trait and Phenotype Methods
    # =========================================================================

    def search_by_trait(
        self,
        trait_name: str,
        value: Optional[str] = None,
        min_value: Optional[float] = None,
        max_value: Optional[float] = None,
        genus: Optional[str] = None,
        limit: int = 100,
    ) -> SearchResults:
        """
        Search for accessions by trait/phenotype values.

        Args:
            trait_name: Name or code of the trait
            value: Exact value to match (for categorical traits)
            min_value: Minimum value (for numeric traits)
            max_value: Maximum value (for numeric traits)
            genus: Optional genus filter
            limit: Maximum results

        Returns:
            SearchResults containing Accession objects
        """
        params = {
            "trait": trait_name,
        }

        if value:
            params["traitValue"] = value
        if min_value is not None:
            params["traitMin"] = min_value
        if max_value is not None:
            params["traitMax"] = max_value
        if genus:
            params["genus"] = genus
        params["limit"] = limit

        logger.info(f"Searching accessions by trait: {trait_name}")

        try:
            response = self._make_request("search", params=params)
            accessions = self._parse_accession_search_results(response)

            return SearchResults(
                results=accessions,
                total_count=len(accessions),
                offset=0,
                limit=limit,
                query=str(params),
            )
        except GRINError:
            return SearchResults(
                results=[],
                total_count=0,
                offset=0,
                limit=limit,
                query=str(params),
            )

    def get_trait_observations(
        self,
        accession_id: str,
        trait: Optional[str] = None,
    ) -> List[TraitObservation]:
        """
        Get trait observations for an accession.

        Args:
            accession_id: Accession identifier
            trait: Optional trait name filter

        Returns:
            List of TraitObservation objects
        """
        char_data = self.get_characterization_data(accession_id, descriptor=trait)

        observations = []
        for data in char_data:
            obs = TraitObservation(
                observation_id=f"{accession_id}_{data.descriptor_code or data.descriptor_name}",
                accession_id=accession_id,
                trait_name=data.descriptor_name,
                trait_code=data.descriptor_code,
                value=data.value,
                numeric_value=data.numeric_value,
                unit=data.unit,
                observation_date=data.observation_date,
                environment=data.environment,
                method=data.method,
                notes=data.notes,
            )
            observations.append(obs)

        return observations

    def get_trait_statistics(
        self,
        genus: str,
        species: Optional[str] = None,
        trait: str = None,
    ) -> Dict[str, Any]:
        """
        Get statistics for a trait across accessions.

        Args:
            genus: Genus name
            species: Optional species filter
            trait: Trait name

        Returns:
            Dictionary with trait statistics
        """
        # Search for accessions with this trait
        results = self.search_by_trait(
            trait_name=trait,
            genus=genus,
            limit=1000,
        )

        if not results.results:
            return {"trait": trait, "accession_count": 0}

        # Collect values
        values = []
        for acc in results.results:
            char_data = self.get_characterization_data(acc.accession_id, descriptor=trait)
            for data in char_data:
                if data.numeric_value is not None:
                    values.append(data.numeric_value)

        stats = {
            "trait": trait,
            "genus": genus,
            "species": species,
            "accession_count": results.total_count,
            "observations_count": len(values),
        }

        if values:
            stats["min"] = min(values)
            stats["max"] = max(values)
            stats["mean"] = sum(values) / len(values)
            sorted_values = sorted(values)
            mid = len(sorted_values) // 2
            stats["median"] = (
                sorted_values[mid]
                if len(sorted_values) % 2
                else (sorted_values[mid - 1] + sorted_values[mid]) / 2
            )

        return stats

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_accessions(
        self,
        accession_ids: List[str],
    ) -> Dict[str, Optional[Accession]]:
        """
        Get multiple accessions by ID.

        Args:
            accession_ids: List of accession identifiers

        Returns:
            Dictionary mapping accession ID to Accession (None if not found)
        """
        results: Dict[str, Optional[Accession]] = {}

        for acc_id in accession_ids:
            try:
                accession = self.get_accession(acc_id)
                results[acc_id] = accession
            except GRINNotFoundError:
                results[acc_id] = None
            except GRINError as e:
                logger.warning(f"Error fetching accession {acc_id}: {e}")
                results[acc_id] = None

        return results

    def batch_get_characterization(
        self,
        accession_ids: List[str],
        descriptor: Optional[str] = None,
    ) -> Dict[str, List[CharacterizationData]]:
        """
        Get characterization data for multiple accessions.

        Args:
            accession_ids: List of accession identifiers
            descriptor: Optional descriptor filter

        Returns:
            Dictionary mapping accession ID to characterization data
        """
        results: Dict[str, List[CharacterizationData]] = {}

        for acc_id in accession_ids:
            data = self.get_characterization_data(acc_id, descriptor=descriptor)
            results[acc_id] = data

        return results

    def batch_get_images(
        self,
        accession_ids: List[str],
    ) -> Dict[str, List[ImageInfo]]:
        """
        Get images for multiple accessions.

        Args:
            accession_ids: List of accession identifiers

        Returns:
            Dictionary mapping accession ID to list of images
        """
        results: Dict[str, List[ImageInfo]] = {}

        for acc_id in accession_ids:
            images = self.get_accession_images(acc_id)
            results[acc_id] = images

        return results

    # =========================================================================
    # Comparison and Analysis Methods
    # =========================================================================

    def compare_accessions(
        self,
        accession_id1: str,
        accession_id2: str,
    ) -> Dict[str, Any]:
        """
        Compare two accessions.

        Args:
            accession_id1: First accession identifier
            accession_id2: Second accession identifier

        Returns:
            Dictionary with comparison results
        """
        acc1 = self.get_accession(accession_id1)
        acc2 = self.get_accession(accession_id2)

        char1 = self.get_characterization_data(accession_id1)
        char2 = self.get_characterization_data(accession_id2)

        # Find common descriptors
        desc1 = {d.descriptor_name: d for d in char1}
        desc2 = {d.descriptor_name: d for d in char2}

        common_descriptors = set(desc1.keys()) & set(desc2.keys())
        differences = []
        matches = []

        for desc in common_descriptors:
            v1 = desc1[desc].value
            v2 = desc2[desc].value
            if v1 == v2:
                matches.append({"descriptor": desc, "value": v1})
            else:
                differences.append(
                    {
                        "descriptor": desc,
                        "accession1_value": v1,
                        "accession2_value": v2,
                    }
                )

        return {
            "accession1": acc1.to_dict(),
            "accession2": acc2.to_dict(),
            "same_species": acc1.species == acc2.species,
            "same_country": acc1.origin_country == acc2.origin_country,
            "common_descriptors": len(common_descriptors),
            "matching_values": len(matches),
            "different_values": len(differences),
            "matches": matches,
            "differences": differences,
        }

    def find_similar_accessions(
        self,
        accession_id: str,
        max_results: int = 10,
    ) -> List[Dict[str, Any]]:
        """
        Find accessions similar to a given accession.

        Args:
            accession_id: Reference accession identifier
            max_results: Maximum number of similar accessions to return

        Returns:
            List of similar accessions with similarity scores
        """
        reference = self.get_accession(accession_id)

        # Search for same species accessions
        similar = self.search_accessions(
            genus=reference.genus,
            species=reference.species,
            limit=max_results * 5,
        )

        results = []
        for acc in similar.results:
            if acc.accession_id == accession_id:
                continue

            # Calculate similarity score
            score = 0
            if acc.origin_country == reference.origin_country:
                score += 30
            if acc.origin_state == reference.origin_state:
                score += 20
            if acc.genebank_site == reference.genebank_site:
                score += 10

            # Check geographic proximity
            if acc.latitude and acc.longitude and reference.latitude and reference.longitude:
                lat_diff = abs(acc.latitude - reference.latitude)
                lon_diff = abs(acc.longitude - reference.longitude)
                if lat_diff < 1 and lon_diff < 1:
                    score += 20
                elif lat_diff < 5 and lon_diff < 5:
                    score += 10

            results.append(
                {
                    "accession": acc.to_dict(),
                    "similarity_score": score,
                }
            )

        # Sort by similarity score
        results.sort(key=lambda x: -x["similarity_score"])
        return results[:max_results]

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_accession_summary(
        self,
        accession_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for an accession.

        Args:
            accession_id: Accession identifier

        Returns:
            Dictionary with complete accession information
        """
        accession = self.get_accession(accession_id)
        char_data = self.get_characterization_data(accession_id)
        images = self.get_accession_images(accession_id)
        inventory = self.get_inventory(accession_id)

        return {
            "accession": accession.to_dict(),
            "full_taxon": accession.full_taxon,
            "location": accession.location_string,
            "characterization_count": len(char_data),
            "characterization_data": [d.to_dict() for d in char_data[:20]],
            "image_count": len(images),
            "images": [img.to_dict() for img in images[:5]],
            "inventory": inventory.to_dict() if inventory else None,
        }

    def get_taxon_summary(
        self,
        genus: str,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get summary statistics for a taxon.

        Args:
            genus: Genus name
            species: Optional species name

        Returns:
            Dictionary with taxon statistics
        """
        results = self.search_accessions(
            genus=genus,
            species=species,
            limit=10000,
        )

        # Collect statistics
        countries: Dict[str, int] = {}
        genebanks: Dict[str, int] = {}
        has_coords = 0

        for acc in results.results:
            if acc.origin_country:
                countries[acc.origin_country] = countries.get(acc.origin_country, 0) + 1
            if acc.genebank_site:
                genebanks[acc.genebank_site] = genebanks.get(acc.genebank_site, 0) + 1
            if acc.latitude and acc.longitude:
                has_coords += 1

        return {
            "genus": genus,
            "species": species,
            "accession_count": results.total_count,
            "country_count": len(countries),
            "countries": dict(sorted(countries.items(), key=lambda x: -x[1])[:20]),
            "genebank_distribution": dict(sorted(genebanks.items(), key=lambda x: -x[1])),
            "georeferenced_count": has_coords,
            "georeferenced_percentage": (
                (has_coords / results.total_count * 100) if results.total_count > 0 else 0
            ),
        }

    def get_collection_statistics(
        self,
        genus: Optional[str] = None,
        country: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get collection statistics.

        Args:
            genus: Optional genus filter
            country: Optional country filter

        Returns:
            Dictionary with collection statistics
        """
        params = {}
        if genus:
            params["genus"] = genus
        if country:
            params["country"] = country

        results = self.search_accessions(
            genus=genus,
            country=country,
            limit=10000,
        )

        # Calculate statistics
        genera: Dict[str, int] = {}
        species: Dict[str, int] = {}
        availability_status: Dict[str, int] = {}

        for acc in results.results:
            if acc.genus:
                genera[acc.genus] = genera.get(acc.genus, 0) + 1
            if acc.species:
                species_key = f"{acc.genus} {acc.species}"
                species[species_key] = species.get(species_key, 0) + 1
            if acc.availability:
                availability_status[acc.availability] = (
                    availability_status.get(acc.availability, 0) + 1
                )

        return {
            "filters": params,
            "total_accessions": results.total_count,
            "genus_count": len(genera),
            "top_genera": dict(sorted(genera.items(), key=lambda x: -x[1])[:10]),
            "species_count": len(species),
            "top_species": dict(sorted(species.items(), key=lambda x: -x[1])[:10]),
            "availability_distribution": availability_status,
        }

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_accessions_to_tsv(
        self,
        accessions: List[Accession],
        include_header: bool = True,
    ) -> str:
        """
        Export accessions to TSV format.

        Args:
            accessions: List of Accession objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Accession_ID",
            "Genus",
            "Species",
            "Taxon",
            "Common_Name",
            "Country",
            "State",
            "Collection_Site",
            "Latitude",
            "Longitude",
            "Elevation",
            "Collection_Date",
            "Collector",
            "Genebank_Site",
            "Availability",
            "Improvement_Status",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for acc in accessions:
            row = [
                acc.accession_id or "",
                acc.genus or "",
                acc.species or "",
                acc.taxon or "",
                acc.common_name or "",
                acc.origin_country or "",
                acc.origin_state or "",
                acc.collection_site or "",
                str(acc.latitude) if acc.latitude else "",
                str(acc.longitude) if acc.longitude else "",
                str(acc.elevation) if acc.elevation else "",
                acc.collection_date or "",
                acc.collector or "",
                acc.genebank_site or "",
                acc.availability or "",
                acc.improvement_status or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_accessions_to_json(
        self,
        accessions: List[Accession],
    ) -> str:
        """
        Export accessions to JSON format.

        Args:
            accessions: List of Accession objects

        Returns:
            JSON formatted string
        """
        data = [acc.to_dict() for acc in accessions]
        return json.dumps(data, indent=2)

    def export_for_mapping(
        self,
        accessions: List[Accession],
    ) -> List[Dict[str, Any]]:
        """
        Export accessions in a format suitable for mapping.

        Args:
            accessions: List of Accession objects

        Returns:
            List of dictionaries with mapping data
        """
        mapping_data = []
        for acc in accessions:
            if acc.latitude and acc.longitude:
                mapping_data.append(
                    {
                        "accession_id": acc.accession_id,
                        "latitude": acc.latitude,
                        "longitude": acc.longitude,
                        "taxon": acc.full_taxon,
                        "country": acc.origin_country,
                        "site": acc.collection_site,
                    }
                )
        return mapping_data

    # =========================================================================
    # Collection/Expedition Methods
    # =========================================================================

    def search_expeditions(
        self,
        country: Optional[str] = None,
        collector: Optional[str] = None,
        year: Optional[int] = None,
        genus: Optional[str] = None,
        limit: int = 100,
    ) -> List[CollectionExpedition]:
        """
        Search for collection expeditions.

        Args:
            country: Filter by country visited
            collector: Filter by collector name
            year: Filter by year
            genus: Filter by target genus
            limit: Maximum results

        Returns:
            List of CollectionExpedition objects
        """
        params = {}
        if country:
            params["country"] = country
        if collector:
            params["collector"] = collector
        if year:
            params["year"] = year
        if genus:
            params["genus"] = genus
        params["limit"] = limit

        try:
            response = self._make_request("expeditions", params=params)
            return self._parse_expeditions(response)
        except GRINError:
            return []

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_accessions_with_tracking(
        self,
        accession_ids: List[str],
        include_characterization: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple accessions with detailed error tracking.

        Args:
            accession_ids: List of accession IDs to retrieve
            include_characterization: Whether to include characterization data

        Returns:
            BatchResult with successful accessions and error tracking
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(accession_ids))

        for acc_id in accession_ids:
            try:
                accession = self.get_accession(acc_id)
                if include_characterization:
                    char_data = self.get_characterization_data(acc_id)
                    accession.raw_data["characterization"] = [c.to_dict() for c in char_data]
                result.add_success(accession)
            except GRINNotFoundError:
                result.add_failure(acc_id, "Accession not found")
            except GRINError as e:
                result.add_failure(acc_id, str(e))
            except Exception as e:
                result.add_failure(acc_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_get_taxa(
        self,
        taxa_queries: List[Dict[str, str]],
    ) -> BatchResult:
        """
        Retrieve multiple taxa with error tracking.

        Args:
            taxa_queries: List of dicts with genus/species to search

        Returns:
            BatchResult with taxa results
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(taxa_queries))

        for i, query in enumerate(taxa_queries):
            try:
                genus = query.get("genus", "")
                species = query.get("species")
                taxa = self.search_taxonomy(genus=genus, species=species, limit=10)
                result.add_success(
                    {
                        "query": query,
                        "results": taxa.results,
                        "count": taxa.total_count,
                    }
                )
            except GRINError as e:
                result.add_failure(f"query_{i}", str(e), query)
            except Exception as e:
                result.add_failure(f"query_{i}", f"Unexpected error: {e}", query)

        result.processing_time = time_module.time() - start_time
        return result

    def batch_build_accession_profiles(
        self,
        accession_ids: List[str],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple accessions.

        Args:
            accession_ids: List of accession IDs

        Returns:
            BatchResult with AccessionProfile objects
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(accession_ids))

        for acc_id in accession_ids:
            try:
                accession = self.get_accession(acc_id)
                char_data = self.get_characterization_data(acc_id)
                images = self.get_accession_images(acc_id)

                traits = {}
                for char in char_data:
                    traits[char.descriptor_name] = char.value or char.numeric_value

                profile = AccessionProfile(
                    accession_id=acc_id,
                    taxon=accession.full_taxon,
                    origin_country=accession.origin_country,
                    genebank_site=accession.genebank_site,
                    biological_status=accession.biological_status,
                    availability=accession.availability,
                    trait_count=len(char_data),
                    image_count=len(images),
                    traits=traits,
                )
                result.add_success(profile)

            except GRINNotFoundError:
                result.add_failure(acc_id, "Accession not found")
            except GRINError as e:
                result.add_failure(acc_id, str(e))
            except Exception as e:
                result.add_failure(acc_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_collection(
        self,
        genus: str,
        species: Optional[str] = None,
    ) -> CollectionAnalysis:
        """
        Comprehensive analysis of a germplasm collection.

        Args:
            genus: Genus name
            species: Optional species name

        Returns:
            CollectionAnalysis with detailed statistics
        """
        from collections import defaultdict

        # Get collection statistics
        stats = self.get_collection_statistics(genus=genus, species=species)

        # Get geographic distribution
        distribution = self.get_geographic_distribution(genus=genus, species=species)

        # Get a sample of accessions for analysis
        results = self.search_accessions(genus=genus, species=species, limit=500)

        wild_count = 0
        cultivated_count = 0
        available_count = 0
        georef_count = 0
        bio_status_counts = defaultdict(int)
        genebanks = set()

        for acc in results.results:
            # Count by biological status
            status = acc.biological_status or acc.improvement_status or "unknown"
            bio_status_counts[status] += 1

            if status.lower() in ["wild", "natural", "weedy"]:
                wild_count += 1
            elif status.lower() in ["cultivar", "improved", "breeding"]:
                cultivated_count += 1

            if acc.availability and "available" in acc.availability.lower():
                available_count += 1

            if acc.latitude and acc.longitude:
                georef_count += 1

            if acc.genebank_site:
                genebanks.add(acc.genebank_site)

        # Get top countries
        top_countries = dict(sorted(distribution.items(), key=lambda x: -x[1])[:10])

        return CollectionAnalysis(
            genus=genus,
            species=species,
            total_accessions=stats.get("total_accessions", results.total_count),
            wild_accessions=wild_count,
            cultivated_accessions=cultivated_count,
            available_accessions=available_count,
            georeferenced_accessions=georef_count,
            countries_represented=len(distribution),
            genebanks_holding=len(genebanks),
            top_countries=top_countries,
            biological_status_distribution=dict(bio_status_counts),
        )

    def analyze_diversity_gaps(
        self,
        genus: str,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Analyze potential gaps in collection diversity.

        Args:
            genus: Genus name
            species: Optional species name

        Returns:
            Dictionary with gap analysis
        """
        # Get geographic distribution
        distribution = self.get_geographic_distribution(genus=genus, species=species)

        # Check known centers of diversity
        crop_key = None
        for crop, info in GRIN_CROPS.items():
            if info["genus"].lower() == genus.lower():
                if species is None or info.get("species", "").lower() == species.lower():
                    crop_key = crop
                    break

        centers = CROP_CENTERS_OF_DIVERSITY.get(crop_key, [])

        gaps = []
        underrepresented = []

        for center in centers:
            if center not in distribution:
                gaps.append(center)
            elif distribution[center] < 10:
                underrepresented.append(
                    {
                        "region": center,
                        "count": distribution[center],
                        "note": "Low representation from center of diversity",
                    }
                )

        return {
            "genus": genus,
            "species": species,
            "known_centers_of_diversity": centers,
            "missing_from_centers": gaps,
            "underrepresented_centers": underrepresented,
            "total_countries": len(distribution),
            "geographic_distribution": distribution,
        }

    def compare_taxa(
        self,
        taxa: List[Dict[str, str]],
    ) -> Dict[str, Any]:
        """
        Compare multiple taxa collections.

        Args:
            taxa: List of dicts with genus/species keys

        Returns:
            Comparison statistics
        """
        comparisons = []

        for taxon in taxa:
            genus = taxon.get("genus", "")
            species = taxon.get("species")

            try:
                stats = self.get_collection_statistics(genus=genus, species=species)
                summary = self.get_taxon_summary(genus=genus, species=species)

                comparisons.append(
                    {
                        "taxon": f"{genus} {species}" if species else genus,
                        "accession_count": stats.get("total_accessions", 0),
                        "country_count": summary.get("country_count", 0),
                        "georeferenced_pct": summary.get("georeferenced_percentage", 0),
                        "available_count": summary.get("available_count", 0),
                    }
                )
            except GRINError:
                comparisons.append(
                    {
                        "taxon": f"{genus} {species}" if species else genus,
                        "error": "Failed to retrieve data",
                    }
                )

        return {
            "taxa_compared": len(taxa),
            "comparisons": comparisons,
        }

    def get_biological_status_info(
        self,
        code: str,
    ) -> Optional[str]:
        """
        Get description for a biological status code.

        Args:
            code: Biological status code

        Returns:
            Description or None if not found
        """
        return BIOLOGICAL_STATUS_CODES.get(code)

    def get_crop_traits(
        self,
        crop: str,
    ) -> Optional[List[str]]:
        """
        Get common trait categories for a crop.

        Args:
            crop: Crop name

        Returns:
            List of trait categories or None if not found
        """
        return CROP_TRAIT_CATEGORIES.get(crop.lower())

    def get_center_of_diversity(
        self,
        crop: str,
    ) -> Optional[List[str]]:
        """
        Get centers of diversity for a crop.

        Args:
            crop: Crop name

        Returns:
            List of regions or None if not found
        """
        return CROP_CENTERS_OF_DIVERSITY.get(crop.lower())

    # =========================================================================
    # Additional Export Methods
    # =========================================================================

    def export_characterization_to_tsv(
        self,
        data: List[CharacterizationData],
        include_header: bool = True,
    ) -> str:
        """
        Export characterization data to TSV format.

        Args:
            data: List of CharacterizationData objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Accession_ID",
            "Descriptor_Name",
            "Descriptor_Code",
            "Value",
            "Numeric_Value",
            "Unit",
            "Observation_Date",
            "Method",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for char in data:
            row = [
                char.accession_id,
                char.descriptor_name or "",
                char.descriptor_code or "",
                char.value or "",
                str(char.numeric_value) if char.numeric_value is not None else "",
                char.unit or "",
                char.observation_date or "",
                char.method or "",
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

    def export_collection_analysis_to_json(
        self,
        analysis: CollectionAnalysis,
    ) -> str:
        """
        Export collection analysis to JSON format.

        Args:
            analysis: CollectionAnalysis object

        Returns:
            JSON formatted string
        """
        return json.dumps(analysis.to_dict(), indent=2)

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_genebank_sites(self) -> Dict[str, str]:
        """
        Get list of USDA genebank sites.

        Returns:
            Dictionary mapping site code to site name
        """
        return GENEBANK_SITES.copy()

    def get_supported_crops(self) -> Dict[str, Dict[str, str]]:
        """
        Get list of supported crops with their taxonomy.

        Returns:
            Dictionary mapping crop name to genus/species info
        """
        return GRIN_CROPS.copy()

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed GRIN client for {self.server.value}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    # =========================================================================
    # Internal Parsing Methods
    # =========================================================================

    def _normalize_accession_id(self, accession_id: str) -> str:
        """
        Normalize an accession ID to standard format.

        Args:
            accession_id: Raw accession ID

        Returns:
            Normalized accession ID (e.g., "PI 587140")
        """
        # Remove extra whitespace
        normalized = " ".join(accession_id.split())

        # Ensure space between prefix and number
        # Handle formats like "PI587140" -> "PI 587140"
        match = re.match(r"^([A-Za-z]+)(\d+)$", normalized.replace(" ", ""))
        if match:
            prefix, number = match.groups()
            normalized = f"{prefix.upper()} {number}"

        return normalized

    def _parse_accession_search_results(self, html_content: str) -> List[Accession]:
        """
        Parse accession search results from HTML.

        Args:
            html_content: HTML response content

        Returns:
            List of Accession objects
        """
        accessions = []

        # Simple regex-based parsing for common patterns
        # This is a fallback - ideally would use structured data
        accession_pattern = re.compile(r"(?:PI|Ames|NSL|G|Grif|W\d)\s*\d+", re.IGNORECASE)

        # Find all accession IDs in the content
        found_ids = set(accession_pattern.findall(html_content))

        for acc_id in found_ids:
            normalized_id = self._normalize_accession_id(acc_id)
            accession = Accession(
                accession_id=normalized_id,
                raw_data={"source": "search_results"},
            )
            accessions.append(accession)

        return accessions

    def _parse_accession_detail(self, html_content: str, accession_id: str) -> Accession:
        """
        Parse accession detail page.

        Args:
            html_content: HTML response content
            accession_id: The accession ID

        Returns:
            Accession object with parsed details
        """
        accession = Accession(
            accession_id=accession_id,
            raw_data={"html_length": len(html_content)},
        )

        # Parse common fields using regex patterns
        patterns = {
            "genus": r"Genus:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "species": r"Species:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "taxon": r"Taxon:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "common_name": r"Common Name:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "origin_country": r"Country:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "origin_state": r"State:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "collection_site": r"Collection Site:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "latitude": r"Latitude:\s*</td>\s*<td[^>]*>\s*([-\d.]+)",
            "longitude": r"Longitude:\s*</td>\s*<td[^>]*>\s*([-\d.]+)",
            "elevation": r"Elevation:\s*</td>\s*<td[^>]*>\s*([\d.]+)",
            "collector": r"Collector:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "collection_date": r"Collection Date:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "availability": r"Availability:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "improvement_status": r"Improvement Status:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "genebank_site": r"Site:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "pedigree": r"Pedigree:\s*</td>\s*<td[^>]*>\s*([^<]+)",
        }

        for field_name, pattern in patterns.items():
            match = re.search(pattern, html_content, re.IGNORECASE)
            if match:
                value = match.group(1).strip()
                if value and value.lower() not in ["unknown", "n/a", ""]:
                    if field_name in ["latitude", "longitude", "elevation"]:
                        try:
                            setattr(accession, field_name, float(value))
                        except ValueError:
                            pass
                    else:
                        setattr(accession, field_name, value)

        return accession

    def _parse_taxonomy_search_results(self, html_content: str) -> List[Taxon]:
        """
        Parse taxonomy search results from HTML.

        Args:
            html_content: HTML response content

        Returns:
            List of Taxon objects
        """
        taxa = []

        # Parse taxonomy entries
        # Look for patterns like: Genus species Authority
        taxon_pattern = re.compile(
            r"<a[^>]*>([A-Z][a-z]+)\s+([a-z]+)(?:\s+([^<]+))?</a>", re.IGNORECASE
        )

        for match in taxon_pattern.finditer(html_content):
            genus = match.group(1)
            species = match.group(2) if match.group(2) else None
            authority = match.group(3).strip() if match.group(3) else None

            taxon = Taxon(
                taxon_id=f"{genus}_{species}" if species else genus,
                genus=genus,
                species=species,
                authority=authority,
                raw_data={"source": "search_results"},
            )
            taxa.append(taxon)

        return taxa

    def _parse_taxon_detail(self, html_content: str, taxon_id: str) -> Taxon:
        """
        Parse taxon detail page.

        Args:
            html_content: HTML response content
            taxon_id: The taxon ID

        Returns:
            Taxon object with parsed details
        """
        taxon = Taxon(
            taxon_id=taxon_id,
            genus="Unknown",
            raw_data={"html_length": len(html_content)},
        )

        # Parse common fields
        patterns = {
            "genus": r"Genus:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "species": r"Species:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "authority": r"Authority:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "family": r"Family:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "taxonomic_status": r"Status:\s*</td>\s*<td[^>]*>\s*([^<]+)",
        }

        for field_name, pattern in patterns.items():
            match = re.search(pattern, html_content, re.IGNORECASE)
            if match:
                value = match.group(1).strip()
                if value:
                    setattr(taxon, field_name, value)

        # Parse common names
        common_name_pattern = re.compile(
            r"Common Name[^:]*:\s*</td>\s*<td[^>]*>\s*([^<]+)", re.IGNORECASE
        )
        common_names = []
        for match in common_name_pattern.finditer(html_content):
            name = match.group(1).strip()
            if name and name not in common_names:
                common_names.append(name)
        taxon.common_names = common_names

        return taxon

    def _parse_characterization_data(
        self, html_content: str, accession_id: str
    ) -> List[CharacterizationData]:
        """
        Parse characterization data from accession detail page.

        Args:
            html_content: HTML response content
            accession_id: The accession ID

        Returns:
            List of CharacterizationData objects
        """
        data_list = []

        # Look for evaluation/characterization data patterns
        # Format varies by descriptor type
        data_pattern = re.compile(
            r"<tr[^>]*>\s*<td[^>]*>([^<]+)</td>\s*<td[^>]*>([^<]+)</td>", re.IGNORECASE
        )

        for match in data_pattern.finditer(html_content):
            descriptor = match.group(1).strip()
            value = match.group(2).strip()

            if descriptor and value and not descriptor.startswith("<"):
                char_data = CharacterizationData(
                    accession_id=accession_id,
                    descriptor_name=descriptor,
                    value=value,
                )

                # Try to parse numeric values
                try:
                    char_data.numeric_value = float(value.replace(",", ""))
                except ValueError:
                    pass

                data_list.append(char_data)

        return data_list

    def _parse_crop_descriptors(self, html_content: str) -> List[CropDescriptor]:
        """
        Parse crop descriptor definitions.

        Args:
            html_content: HTML response content

        Returns:
            List of CropDescriptor objects
        """
        descriptors = []

        # Parse descriptor entries
        descriptor_pattern = re.compile(
            r"<tr[^>]*>\s*<td[^>]*>([^<]+)</td>\s*<td[^>]*>([^<]+)</td>\s*<td[^>]*>([^<]+)</td>",
            re.IGNORECASE,
        )

        for match in descriptor_pattern.finditer(html_content):
            name = match.group(1).strip()
            code = match.group(2).strip()
            description = match.group(3).strip()

            if name and not name.startswith("<"):
                descriptor = CropDescriptor(
                    descriptor_id=code or name,
                    name=name,
                    code=code if code else None,
                    description=description if description else None,
                )
                descriptors.append(descriptor)

        return descriptors

    def _extract_total_count(self, html_content: str) -> Optional[int]:
        """
        Extract total result count from HTML response.

        Args:
            html_content: HTML response content

        Returns:
            Total count if found, None otherwise
        """
        # Look for patterns like "1-100 of 5,432 results"
        count_pattern = re.compile(
            r"of\s+([\d,]+)\s+(?:results?|accessions?|records?)", re.IGNORECASE
        )

        match = count_pattern.search(html_content)
        if match:
            try:
                return int(match.group(1).replace(",", ""))
            except ValueError:
                pass

        return None

    def _parse_accession_images(self, html_content: str, accession_id: str) -> List[ImageInfo]:
        """
        Parse image information from accession detail page.

        Args:
            html_content: HTML response content
            accession_id: The accession ID

        Returns:
            List of ImageInfo objects
        """
        images = []

        # Look for image patterns
        image_pattern = re.compile(r'<img[^>]*src=["\']([^"\']+)["\'][^>]*>', re.IGNORECASE)

        for idx, match in enumerate(image_pattern.finditer(html_content)):
            url = match.group(1)
            # Filter out icons and UI images
            if "icon" in url.lower() or "button" in url.lower():
                continue

            image = ImageInfo(
                image_id=f"{accession_id}_img_{idx}",
                accession_id=accession_id,
                url=url if url.startswith("http") else f"{self.config.base_url}/{url}",
            )

            # Try to extract caption from nearby text
            context_start = max(0, match.start() - 200)
            context_end = min(len(html_content), match.end() + 200)
            context = html_content[context_start:context_end]

            caption_match = re.search(r'alt=["\']([^"\']+)["\']', context)
            if caption_match:
                image.caption = caption_match.group(1)

            images.append(image)

        return images

    def _parse_inventory_info(
        self, html_content: str, accession_id: str
    ) -> Optional[InventoryInfo]:
        """
        Parse inventory information from accession detail page.

        Args:
            html_content: HTML response content
            accession_id: The accession ID

        Returns:
            InventoryInfo object or None
        """
        inventory = InventoryInfo(accession_id=accession_id)

        patterns = {
            "availability_status": r"Availability[^:]*:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "form": r"Form[^:]*:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "distribution_form": r"Distribution Form[^:]*:\s*</td>\s*<td[^>]*>\s*([^<]+)",
            "genebank_site": r"Site[^:]*:\s*</td>\s*<td[^>]*>\s*([^<]+)",
        }

        found_any = False
        for field_name, pattern in patterns.items():
            match = re.search(pattern, html_content, re.IGNORECASE)
            if match:
                value = match.group(1).strip()
                if value and value.lower() not in ["unknown", "n/a", ""]:
                    setattr(inventory, field_name, value)
                    found_any = True

        return inventory if found_any else None

    def _parse_geographic_regions(
        self, html_content: str, region_type: str
    ) -> List[GeographicRegion]:
        """
        Parse geographic region list from HTML.

        Args:
            html_content: HTML response content
            region_type: Type of region (country, state, etc.)

        Returns:
            List of GeographicRegion objects
        """
        regions = []

        # Look for region entries with counts
        region_pattern = re.compile(r"<a[^>]*>([^<]+)</a>\s*\((\d+)\)", re.IGNORECASE)

        for idx, match in enumerate(region_pattern.finditer(html_content)):
            name = match.group(1).strip()
            count = int(match.group(2))

            region = GeographicRegion(
                region_id=f"{region_type}_{idx}",
                name=name,
                region_type=region_type,
                accession_count=count,
            )
            regions.append(region)

        return regions

    def _parse_expeditions(self, html_content: str) -> List[CollectionExpedition]:
        """
        Parse collection expedition information.

        Args:
            html_content: HTML response content

        Returns:
            List of CollectionExpedition objects
        """
        expeditions = []

        # Look for expedition entries
        expedition_pattern = re.compile(
            r"<tr[^>]*>\s*<td[^>]*>([^<]+)</td>\s*<td[^>]*>([^<]+)</td>\s*<td[^>]*>([^<]+)</td>",
            re.IGNORECASE,
        )

        for idx, match in enumerate(expedition_pattern.finditer(html_content)):
            name = match.group(1).strip()
            collectors = match.group(2).strip()
            dates = match.group(3).strip()

            if name and not name.startswith("<"):
                expedition = CollectionExpedition(
                    expedition_id=f"exp_{idx}",
                    name=name,
                    collectors=[c.strip() for c in collectors.split(",") if c.strip()],
                )

                # Parse date range
                date_match = re.search(r"(\d{4})", dates)
                if date_match:
                    expedition.start_date = date_match.group(1)

                expeditions.append(expedition)

        return expeditions


# =============================================================================
# Convenience Functions
# =============================================================================


def get_grin_client(**kwargs) -> GRINClient:
    """Get a pre-configured GRIN client for NPGS."""
    return GRINClient(GRINServer.NPGS, **kwargs)


def get_npgs_client(**kwargs) -> GRINClient:
    """Get a pre-configured client for USDA NPGS."""
    return GRINClient(GRINServer.NPGS, **kwargs)


def normalize_accession_id(accession_id: str) -> str:
    """
    Normalize an accession ID to standard format.

    Args:
        accession_id: Raw accession ID

    Returns:
        Normalized accession ID
    """
    client = GRINClient()
    return client._normalize_accession_id(accession_id)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("GRIN-Global Client - Comprehensive Test")
    print("=" * 70)

    with get_grin_client() as client:
        # Test ping
        print("\n1. Testing server connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available")
            exit(1)

        # Test accession search
        print("\n2. Searching for maize accessions...")
        try:
            results = client.search_accessions(genus="Zea", species="mays", limit=5)
            print(f"   Found {results.total_count} total results")
            for acc in results.results[:5]:
                print(f"   - {acc.accession_id}")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test supported crops
        print("\n3. Supported crops:")
        crops = client.get_supported_crops()
        for crop, info in list(crops.items())[:5]:
            print(f"   - {crop}: {info['genus']} {info['species']}")

        # Test genebank sites
        print("\n4. USDA Genebank sites:")
        sites = client.get_genebank_sites()
        for code, name in list(sites.items())[:5]:
            print(f"   - {code}: {name}")

        # Test taxonomy search
        print("\n5. Searching taxonomy for Glycine...")
        try:
            tax_results = client.search_taxonomy(genus="Glycine", limit=5)
            print(f"   Found {tax_results.total_count} taxa")
            for taxon in tax_results.results[:3]:
                print(f"   - {taxon.scientific_name}")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test geographic search
        print("\n6. Searching by coordinates (near Ames, IA)...")
        try:
            geo_results = client.search_by_coordinates(
                latitude=42.0, longitude=-93.6, radius_km=100, genus="Zea", limit=5
            )
            print(f"   Found {geo_results.total_count} accessions nearby")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test geographic distribution
        print("\n7. Getting geographic distribution for Zea...")
        try:
            distribution = client.get_geographic_distribution(genus="Zea", species="mays")
            top_countries = list(distribution.items())[:5]
            for country, count in top_countries:
                print(f"   - {country}: {count} accessions")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test taxon summary
        print("\n8. Getting taxon summary for Glycine max...")
        try:
            summary = client.get_taxon_summary(genus="Glycine", species="max")
            print(f"   Total accessions: {summary['accession_count']}")
            print(f"   Countries: {summary['country_count']}")
            print(f"   Georeferenced: {summary['georeferenced_percentage']:.1f}%")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test available accessions search
        print("\n9. Searching for available maize accessions...")
        try:
            available = client.search_available_accessions(genus="Zea", species="mays", limit=5)
            print(f"   Found {available.total_count} available accessions")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test crop wild relatives
        print("\n10. Searching for maize wild relatives...")
        try:
            wild = client.search_crop_wild_relatives(crop="maize", limit=5)
            print(f"   Found {wild.total_count} wild relative accessions")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test collection statistics
        print("\n11. Getting collection statistics...")
        try:
            stats = client.get_collection_statistics(genus="Zea")
            print(f"   Total accessions: {stats['total_accessions']}")
            print(f"   Species count: {stats['species_count']}")
        except GRINError as e:
            print(f"   Error: {e}")

        # Test export
        print("\n12. Testing TSV export...")
        try:
            results = client.search_accessions(genus="Zea", limit=3)
            tsv = client.export_accessions_to_tsv(results.results)
            lines = tsv.split("\n")
            print(f"   Generated {len(lines)} TSV lines")
            if lines:
                print(f"   Header: {lines[0][:60]}...")
        except GRINError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Comprehensive test complete!")
    print("=" * 70)
