"""
BrAPI (Breeding API) v2.0 Client.

This module provides a production-ready client for querying BrAPI-compliant
agricultural databases including CassavaBase, MusaBase, SweetPotatoBase,
YamBase, and other breeding databases.

BrAPI (Breeding API) is a standardized RESTful web service specification
for plant breeding data management systems.

Supported databases:
- CassavaBase: https://cassavabase.org
- MusaBase: https://musabase.org
- SweetPotatoBase: https://sweetpotatobase.org
- YamBase: https://yambase.org
- And other BrAPI v2.0 compliant servers

Features:
- BrAPI v2.0 endpoint support
- Germplasm search and retrieval
- Marker/variant data access
- Phenotype observations
- Study/trial information
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff
- Support for multiple BrAPI server instances

API Documentation: https://brapi.org/specification

Example usage:
    # Create client for CassavaBase
    client = BrAPIClient(BrAPIServer.CASSAVABASE)

    # Search for germplasm
    results = client.search_germplasm(germplasmName="IITA-TMS")

    # Get germplasm details
    germplasm = client.get_germplasm("12345")

    # Get phenotype observations
    observations = client.get_observations(studyDbId="study123")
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


class BrAPIServer(Enum):
    """Supported BrAPI server instances."""

    CASSAVABASE = "cassavabase"
    MUSABASE = "musabase"
    SWEETPOTATOBASE = "sweetpotatobase"
    YAMBASE = "yambase"
    CUSTOM = "custom"


@dataclass
class BrAPIConfig:
    """Configuration for BrAPI client."""

    server: BrAPIServer
    base_url: str
    name: str
    rate_limit: float = 5.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    auth_token: Optional[str] = None
    api_version: str = "v2"


# Pre-configured server instances
SERVER_CONFIGS = {
    BrAPIServer.CASSAVABASE: BrAPIConfig(
        server=BrAPIServer.CASSAVABASE,
        base_url="https://cassavabase.org/brapi/v2",
        name="CassavaBase",
        rate_limit=5.0,
    ),
    BrAPIServer.MUSABASE: BrAPIConfig(
        server=BrAPIServer.MUSABASE,
        base_url="https://musabase.org/brapi/v2",
        name="MusaBase",
        rate_limit=5.0,
    ),
    BrAPIServer.SWEETPOTATOBASE: BrAPIConfig(
        server=BrAPIServer.SWEETPOTATOBASE,
        base_url="https://sweetpotatobase.org/brapi/v2",
        name="SweetPotatoBase",
        rate_limit=5.0,
    ),
    BrAPIServer.YAMBASE: BrAPIConfig(
        server=BrAPIServer.YAMBASE,
        base_url="https://yambase.org/brapi/v2",
        name="YamBase",
        rate_limit=5.0,
    ),
}


# =============================================================================
# Root and Tuber Crop Domain-Specific Data
# =============================================================================

# Cassava (Manihot esculenta) important traits
CASSAVA_TRAITS = {
    # Yield and quality
    "fresh_root_yield": {
        "category": "yield",
        "unit": "t/ha",
        "description": "Fresh storage root yield per hectare",
    },
    "dry_matter_content": {
        "category": "quality",
        "unit": "%",
        "description": "Dry matter percentage in roots",
    },
    "harvest_index": {
        "category": "yield",
        "unit": "ratio",
        "description": "Root to total biomass ratio",
    },
    "root_number": {
        "category": "yield",
        "unit": "count",
        "description": "Number of storage roots per plant",
    },
    "root_weight": {
        "category": "yield",
        "unit": "kg",
        "description": "Average weight per storage root",
    },
    "starch_content": {
        "category": "quality",
        "unit": "%",
        "description": "Starch percentage in dry matter",
    },
    # Biotic stress resistance
    "cmd_resistance": {
        "category": "disease",
        "unit": "score",
        "description": "Cassava mosaic disease resistance (1-5)",
    },
    "cbsd_resistance": {
        "category": "disease",
        "unit": "score",
        "description": "Cassava brown streak disease resistance (1-5)",
    },
    "cgm_resistance": {
        "category": "pest",
        "unit": "score",
        "description": "Cassava green mite resistance (1-5)",
    },
    "cmd_severity": {
        "category": "disease",
        "unit": "score",
        "description": "CMD severity score (1-5)",
    },
    "cbsd_root_severity": {
        "category": "disease",
        "unit": "score",
        "description": "CBSD root necrosis severity (1-5)",
    },
    "cbsd_foliar_severity": {
        "category": "disease",
        "unit": "score",
        "description": "CBSD foliar severity (1-5)",
    },
    # Morphology
    "plant_height": {
        "category": "morphology",
        "unit": "cm",
        "description": "Plant height at harvest",
    },
    "branching_level": {
        "category": "morphology",
        "unit": "count",
        "description": "Number of branching levels",
    },
    "root_cortex_color": {
        "category": "morphology",
        "unit": "category",
        "description": "Color of root cortex (cream/yellow/pink)",
    },
    "root_pulp_color": {
        "category": "morphology",
        "unit": "category",
        "description": "Color of root pulp (white/cream/yellow)",
    },
    # Carotenoids
    "total_carotenoid": {
        "category": "nutrition",
        "unit": "µg/g",
        "description": "Total carotenoid content",
    },
    "beta_carotene": {
        "category": "nutrition",
        "unit": "µg/g",
        "description": "Beta-carotene content",
    },
}

# Sweet potato (Ipomoea batatas) important traits
SWEETPOTATO_TRAITS = {
    # Yield
    "storage_root_yield": {
        "category": "yield",
        "unit": "t/ha",
        "description": "Storage root yield per hectare",
    },
    "marketable_root_yield": {
        "category": "yield",
        "unit": "t/ha",
        "description": "Marketable storage root yield",
    },
    "vine_yield": {"category": "yield", "unit": "t/ha", "description": "Vine biomass yield"},
    "root_number": {
        "category": "yield",
        "unit": "count",
        "description": "Number of storage roots per plant",
    },
    # Quality
    "dry_matter_content": {
        "category": "quality",
        "unit": "%",
        "description": "Dry matter percentage",
    },
    "starch_content": {"category": "quality", "unit": "%", "description": "Starch percentage"},
    "sugar_content": {"category": "quality", "unit": "%", "description": "Total sugar content"},
    "protein_content": {"category": "quality", "unit": "%", "description": "Protein content"},
    # Nutrition (biofortification)
    "beta_carotene": {
        "category": "nutrition",
        "unit": "µg/g",
        "description": "Beta-carotene content (orange-fleshed)",
    },
    "iron_content": {"category": "nutrition", "unit": "mg/kg", "description": "Iron content"},
    "zinc_content": {"category": "nutrition", "unit": "mg/kg", "description": "Zinc content"},
    # Disease resistance
    "spvd_resistance": {
        "category": "disease",
        "unit": "score",
        "description": "Sweet potato virus disease resistance",
    },
    "alternaria_resistance": {
        "category": "disease",
        "unit": "score",
        "description": "Alternaria blight resistance",
    },
    "weevil_resistance": {
        "category": "pest",
        "unit": "score",
        "description": "Sweet potato weevil resistance",
    },
    # Root characteristics
    "root_flesh_color": {
        "category": "morphology",
        "unit": "category",
        "description": "Flesh color (white/cream/yellow/orange/purple)",
    },
    "root_skin_color": {"category": "morphology", "unit": "category", "description": "Skin color"},
    "root_shape": {
        "category": "morphology",
        "unit": "category",
        "description": "Storage root shape",
    },
}

# Yam (Dioscorea spp.) important traits
YAM_TRAITS = {
    # Yield
    "tuber_yield": {
        "category": "yield",
        "unit": "t/ha",
        "description": "Fresh tuber yield per hectare",
    },
    "tuber_number": {
        "category": "yield",
        "unit": "count",
        "description": "Number of tubers per plant",
    },
    "tuber_weight": {"category": "yield", "unit": "kg", "description": "Average tuber weight"},
    # Quality
    "dry_matter_content": {
        "category": "quality",
        "unit": "%",
        "description": "Dry matter percentage",
    },
    "starch_content": {"category": "quality", "unit": "%", "description": "Starch percentage"},
    "oxidation_score": {
        "category": "quality",
        "unit": "score",
        "description": "Tuber flesh oxidation (browning)",
    },
    "pounding_quality": {
        "category": "quality",
        "unit": "score",
        "description": "Quality for pounded yam",
    },
    # Disease resistance
    "yam_mosaic_virus": {
        "category": "disease",
        "unit": "score",
        "description": "Yam mosaic virus resistance",
    },
    "anthracnose_resistance": {
        "category": "disease",
        "unit": "score",
        "description": "Anthracnose resistance",
    },
    "nematode_resistance": {
        "category": "pest",
        "unit": "score",
        "description": "Root-knot nematode resistance",
    },
    # Morphology
    "tuber_flesh_color": {
        "category": "morphology",
        "unit": "category",
        "description": "Flesh color",
    },
    "tuber_shape": {"category": "morphology", "unit": "category", "description": "Tuber shape"},
    "vine_type": {"category": "morphology", "unit": "category", "description": "Vine growth habit"},
}

# Banana/Plantain (Musa spp.) important traits
BANANA_TRAITS = {
    # Yield
    "bunch_weight": {"category": "yield", "unit": "kg", "description": "Bunch weight at harvest"},
    "hands_per_bunch": {
        "category": "yield",
        "unit": "count",
        "description": "Number of hands per bunch",
    },
    "fingers_per_hand": {
        "category": "yield",
        "unit": "count",
        "description": "Number of fingers per hand",
    },
    "finger_length": {"category": "yield", "unit": "cm", "description": "Average finger length"},
    "finger_circumference": {
        "category": "yield",
        "unit": "cm",
        "description": "Average finger circumference",
    },
    # Quality
    "pulp_dry_matter": {
        "category": "quality",
        "unit": "%",
        "description": "Pulp dry matter content",
    },
    "total_sugar": {"category": "quality", "unit": "%", "description": "Total sugar content"},
    "starch_content": {"category": "quality", "unit": "%", "description": "Starch content"},
    # Nutrition
    "provitamin_a": {
        "category": "nutrition",
        "unit": "µg/g",
        "description": "Provitamin A carotenoids",
    },
    "iron_content": {"category": "nutrition", "unit": "mg/kg", "description": "Iron content"},
    # Disease resistance
    "black_sigatoka": {
        "category": "disease",
        "unit": "score",
        "description": "Black Sigatoka resistance",
    },
    "fusarium_wilt_tr4": {
        "category": "disease",
        "unit": "score",
        "description": "Fusarium wilt TR4 resistance",
    },
    "banana_bunchy_top": {
        "category": "disease",
        "unit": "score",
        "description": "Banana bunchy top virus resistance",
    },
    "banana_streak_virus": {
        "category": "disease",
        "unit": "score",
        "description": "Banana streak virus resistance",
    },
    # Morphology
    "plant_height": {"category": "morphology", "unit": "cm", "description": "Pseudostem height"},
    "days_to_flowering": {
        "category": "phenology",
        "unit": "days",
        "description": "Days from planting to flowering",
    },
    "days_to_harvest": {
        "category": "phenology",
        "unit": "days",
        "description": "Days from planting to harvest",
    },
}

# Important breeding programs using BrAPI
BRAPI_BREEDING_PROGRAMS = {
    "IITA_cassava": {
        "organization": "IITA",
        "crop": "cassava",
        "focus": "CMD/CBSD resistance, yield",
    },
    "IITA_yam": {"organization": "IITA", "crop": "yam", "focus": "Yield, quality"},
    "CIP_sweetpotato": {
        "organization": "CIP",
        "crop": "sweetpotato",
        "focus": "OFSP, virus resistance",
    },
    "CIAT_cassava": {"organization": "CIAT", "crop": "cassava", "focus": "Latin America, quality"},
    "NRCRI_cassava": {
        "organization": "NRCRI Nigeria",
        "crop": "cassava",
        "focus": "National program",
    },
    "IITA_banana": {
        "organization": "IITA",
        "crop": "banana",
        "focus": "East Africa Highland banana",
    },
    "Bioversity_banana": {
        "organization": "Bioversity",
        "crop": "banana",
        "focus": "Germplasm conservation",
    },
}

# BrAPI standard trait ontologies
TRAIT_ONTOLOGIES = {
    "CO_334": {
        "name": "Cassava Ontology",
        "crop": "cassava",
        "url": "https://cropontology.org/ontology/CO_334",
    },
    "CO_331": {
        "name": "Sweet Potato Ontology",
        "crop": "sweetpotato",
        "url": "https://cropontology.org/ontology/CO_331",
    },
    "CO_343": {
        "name": "Yam Ontology",
        "crop": "yam",
        "url": "https://cropontology.org/ontology/CO_343",
    },
    "CO_325": {
        "name": "Musa Ontology",
        "crop": "banana",
        "url": "https://cropontology.org/ontology/CO_325",
    },
    "CO_320": {
        "name": "Potato Ontology",
        "crop": "potato",
        "url": "https://cropontology.org/ontology/CO_320",
    },
}

# Biological status codes (MCPD standard)
BIOLOGICAL_STATUS_CODES = {
    "100": "Wild",
    "110": "Natural",
    "120": "Semi-natural/wild",
    "200": "Weedy",
    "300": "Traditional cultivar/landrace",
    "400": "Breeding/research material",
    "410": "Breeders line",
    "411": "Synthetic population",
    "412": "Hybrid",
    "413": "Founder stock/base population",
    "414": "Inbred line",
    "415": "Segregating population",
    "416": "Clonal selection",
    "420": "Genetic stock",
    "500": "Advanced/improved cultivar",
    "600": "GMO",
}


# =============================================================================
# Data Classes for BrAPI Responses
# =============================================================================


@dataclass
class Germplasm:
    """Germplasm/accession information from BrAPI."""

    germplasmDbId: str
    germplasmName: Optional[str] = None
    accessionNumber: Optional[str] = None
    germplasmPUI: Optional[str] = None
    pedigree: Optional[str] = None
    seedSource: Optional[str] = None
    seedSourceDescription: Optional[str] = None
    genus: Optional[str] = None
    species: Optional[str] = None
    subtaxa: Optional[str] = None
    commonCropName: Optional[str] = None
    instituteCode: Optional[str] = None
    instituteName: Optional[str] = None
    biologicalStatusOfAccessionCode: Optional[str] = None
    countryOfOriginCode: Optional[str] = None
    defaultDisplayName: Optional[str] = None
    documentationURL: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    taxonIds: List[Dict[str, str]] = field(default_factory=list)
    donors: List[Dict[str, Any]] = field(default_factory=list)
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "accessionNumber": self.accessionNumber,
            "germplasmPUI": self.germplasmPUI,
            "pedigree": self.pedigree,
            "seedSource": self.seedSource,
            "genus": self.genus,
            "species": self.species,
            "subtaxa": self.subtaxa,
            "commonCropName": self.commonCropName,
            "instituteCode": self.instituteCode,
            "instituteName": self.instituteName,
            "biologicalStatusOfAccessionCode": self.biologicalStatusOfAccessionCode,
            "countryOfOriginCode": self.countryOfOriginCode,
            "defaultDisplayName": self.defaultDisplayName,
            "synonyms": self.synonyms,
            "taxonIds": self.taxonIds,
            "donors": self.donors,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return (
            self.defaultDisplayName
            or self.germplasmName
            or self.accessionNumber
            or self.germplasmDbId
        )


@dataclass
class Study:
    """Study/trial information from BrAPI."""

    studyDbId: str
    studyName: Optional[str] = None
    studyCode: Optional[str] = None
    studyDescription: Optional[str] = None
    studyType: Optional[str] = None
    startDate: Optional[str] = None
    endDate: Optional[str] = None
    active: Optional[bool] = None
    trialDbId: Optional[str] = None
    trialName: Optional[str] = None
    programDbId: Optional[str] = None
    programName: Optional[str] = None
    locationDbId: Optional[str] = None
    locationName: Optional[str] = None
    commonCropName: Optional[str] = None
    seasons: List[str] = field(default_factory=list)
    contacts: List[Dict[str, Any]] = field(default_factory=list)
    dataLinks: List[Dict[str, Any]] = field(default_factory=list)
    environmentParameters: List[Dict[str, Any]] = field(default_factory=list)
    experimentalDesign: Optional[Dict[str, Any]] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "studyDbId": self.studyDbId,
            "studyName": self.studyName,
            "studyCode": self.studyCode,
            "studyDescription": self.studyDescription,
            "studyType": self.studyType,
            "startDate": self.startDate,
            "endDate": self.endDate,
            "active": self.active,
            "trialDbId": self.trialDbId,
            "trialName": self.trialName,
            "programDbId": self.programDbId,
            "programName": self.programName,
            "locationDbId": self.locationDbId,
            "locationName": self.locationName,
            "commonCropName": self.commonCropName,
            "seasons": self.seasons,
            "contacts": self.contacts,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Observation:
    """Phenotype observation from BrAPI."""

    observationDbId: str
    observationUnitDbId: Optional[str] = None
    observationUnitName: Optional[str] = None
    germplasmDbId: Optional[str] = None
    germplasmName: Optional[str] = None
    studyDbId: Optional[str] = None
    observationVariableDbId: Optional[str] = None
    observationVariableName: Optional[str] = None
    value: Optional[str] = None
    observationTimeStamp: Optional[str] = None
    collector: Optional[str] = None
    season: Optional[Dict[str, Any]] = None
    geoCoordinates: Optional[Dict[str, Any]] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "observationDbId": self.observationDbId,
            "observationUnitDbId": self.observationUnitDbId,
            "observationUnitName": self.observationUnitName,
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "studyDbId": self.studyDbId,
            "observationVariableDbId": self.observationVariableDbId,
            "observationVariableName": self.observationVariableName,
            "value": self.value,
            "observationTimeStamp": self.observationTimeStamp,
            "collector": self.collector,
            "season": self.season,
            "geoCoordinates": self.geoCoordinates,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class ObservationVariable:
    """Observation variable (trait) definition from BrAPI."""

    observationVariableDbId: str
    observationVariableName: Optional[str] = None
    observationVariablePUI: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    trait: Optional[Dict[str, Any]] = None
    method: Optional[Dict[str, Any]] = None
    scale: Optional[Dict[str, Any]] = None
    ontologyReference: Optional[Dict[str, Any]] = None
    commonCropName: Optional[str] = None
    language: Optional[str] = None
    defaultValue: Optional[str] = None
    documentationURL: Optional[str] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "observationVariableDbId": self.observationVariableDbId,
            "observationVariableName": self.observationVariableName,
            "observationVariablePUI": self.observationVariablePUI,
            "synonyms": self.synonyms,
            "trait": self.trait,
            "method": self.method,
            "scale": self.scale,
            "ontologyReference": self.ontologyReference,
            "commonCropName": self.commonCropName,
            "defaultValue": self.defaultValue,
            "documentationURL": self.documentationURL,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Variant:
    """Genetic variant from BrAPI."""

    variantDbId: str
    variantNames: List[str] = field(default_factory=list)
    variantType: Optional[str] = None
    variantSetDbId: List[str] = field(default_factory=list)
    referenceName: Optional[str] = None
    referenceDbId: Optional[str] = None
    referenceBases: Optional[str] = None
    alternateBases: List[str] = field(default_factory=list)
    start: Optional[int] = None
    end: Optional[int] = None
    cipos: List[int] = field(default_factory=list)
    ciend: List[int] = field(default_factory=list)
    svlen: Optional[int] = None
    created: Optional[str] = None
    updated: Optional[str] = None
    filtersApplied: Optional[bool] = None
    filtersFailed: List[str] = field(default_factory=list)
    filtersPassed: Optional[bool] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variantDbId": self.variantDbId,
            "variantNames": self.variantNames,
            "variantType": self.variantType,
            "variantSetDbId": self.variantSetDbId,
            "referenceName": self.referenceName,
            "referenceDbId": self.referenceDbId,
            "referenceBases": self.referenceBases,
            "alternateBases": self.alternateBases,
            "start": self.start,
            "end": self.end,
            "cipos": self.cipos,
            "ciend": self.ciend,
            "svlen": self.svlen,
            "created": self.created,
            "updated": self.updated,
            "filtersApplied": self.filtersApplied,
            "filtersFailed": self.filtersFailed,
            "filtersPassed": self.filtersPassed,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.referenceName and self.start:
            end_str = f"-{self.end}" if self.end else ""
            return f"{self.referenceName}:{self.start}{end_str}"
        return None


@dataclass
class Marker:
    """Genetic marker from BrAPI."""

    markerDbId: str
    markerName: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    type: Optional[str] = None
    referenceName: Optional[str] = None
    position: Optional[int] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "markerDbId": self.markerDbId,
            "markerName": self.markerName,
            "synonyms": self.synonyms,
            "type": self.type,
            "referenceName": self.referenceName,
            "position": self.position,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class MarkerPosition:
    """Marker position on a genomic map from BrAPI."""

    markerPositionDbId: str
    markerDbId: Optional[str] = None
    markerName: Optional[str] = None
    mapDbId: Optional[str] = None
    mapName: Optional[str] = None
    linkageGroupName: Optional[str] = None
    position: Optional[float] = None
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "markerPositionDbId": self.markerPositionDbId,
            "markerDbId": self.markerDbId,
            "markerName": self.markerName,
            "mapDbId": self.mapDbId,
            "mapName": self.mapName,
            "linkageGroupName": self.linkageGroupName,
            "position": self.position,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Call:
    """Genotype call from BrAPI."""

    callSetDbId: str
    callSetName: Optional[str] = None
    variantDbId: Optional[str] = None
    variantName: Optional[str] = None
    variantSetDbId: Optional[str] = None
    genotype: Optional[Dict[str, Any]] = None
    genotypeValue: Optional[str] = None
    genotypeMetadata: List[Dict[str, Any]] = field(default_factory=list)
    phaseSet: Optional[str] = None
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "callSetDbId": self.callSetDbId,
            "callSetName": self.callSetName,
            "variantDbId": self.variantDbId,
            "variantName": self.variantName,
            "variantSetDbId": self.variantSetDbId,
            "genotype": self.genotype,
            "genotypeValue": self.genotypeValue,
            "genotypeMetadata": self.genotypeMetadata,
            "phaseSet": self.phaseSet,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class ServerInfo:
    """BrAPI server information."""

    serverName: Optional[str] = None
    serverDescription: Optional[str] = None
    organizationName: Optional[str] = None
    organizationURL: Optional[str] = None
    contactEmail: Optional[str] = None
    documentationURL: Optional[str] = None
    location: Optional[str] = None
    calls: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "serverName": self.serverName,
            "serverDescription": self.serverDescription,
            "organizationName": self.organizationName,
            "organizationURL": self.organizationURL,
            "contactEmail": self.contactEmail,
            "documentationURL": self.documentationURL,
            "location": self.location,
            "calls": self.calls,
        }


@dataclass
class BatchResult:
    """Result from a batch query operation with detailed tracking."""

    successful: List[Any] = field(default_factory=list)
    failed: List[Dict[str, Any]] = field(default_factory=list)
    total_requested: int = 0
    processing_time_seconds: float = 0.0
    errors_by_type: Dict[str, int] = field(default_factory=dict)

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
        if self.total_requested == 0:
            return 0.0
        return (len(self.successful) / self.total_requested) * 100

    def to_dict(self) -> Dict[str, Any]:
        return {
            "successful_count": len(self.successful),
            "failed_count": len(self.failed),
            "total_requested": self.total_requested,
            "success_rate": self.success_rate,
            "processing_time_seconds": self.processing_time_seconds,
            "errors_by_type": self.errors_by_type,
            "failed_items": self.failed,
        }


@dataclass
class GermplasmProfile:
    """Comprehensive germplasm profile with all associated data."""

    germplasm: Germplasm
    pedigree: Optional[Dict[str, Any]] = None
    progeny: List[Dict[str, Any]] = field(default_factory=list)
    observations: List[Observation] = field(default_factory=list)
    studies: List[str] = field(default_factory=list)
    external_references: List[Dict[str, str]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm": self.germplasm.to_dict(),
            "pedigree": self.pedigree,
            "progeny": self.progeny,
            "observations": [o.to_dict() for o in self.observations],
            "studies": self.studies,
            "external_references": self.external_references,
        }


@dataclass
class StudyAnalysis:
    """Analysis results for a breeding study."""

    study: Study
    germplasm_count: int = 0
    observation_count: int = 0
    trait_count: int = 0
    traits_measured: List[str] = field(default_factory=list)
    locations: List[str] = field(default_factory=list)
    seasons: List[str] = field(default_factory=list)
    date_range: Optional[Dict[str, str]] = None
    summary_statistics: Dict[str, Dict[str, float]] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "study": self.study.to_dict(),
            "germplasm_count": self.germplasm_count,
            "observation_count": self.observation_count,
            "trait_count": self.trait_count,
            "traits_measured": self.traits_measured,
            "locations": self.locations,
            "seasons": self.seasons,
            "date_range": self.date_range,
            "summary_statistics": self.summary_statistics,
        }


@dataclass
class TraitCorrelation:
    """Correlation between two traits."""

    trait1_name: str
    trait1_id: str
    trait2_name: str
    trait2_id: str
    correlation_coefficient: float
    sample_size: int
    p_value: Optional[float] = None
    study_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait1_name": self.trait1_name,
            "trait1_id": self.trait1_id,
            "trait2_name": self.trait2_name,
            "trait2_id": self.trait2_id,
            "correlation_coefficient": self.correlation_coefficient,
            "sample_size": self.sample_size,
            "p_value": self.p_value,
            "study_id": self.study_id,
        }


@dataclass
class SelectionIndex:
    """Selection index for multi-trait selection."""

    name: str
    traits: List[Dict[str, Any]] = field(default_factory=list)  # trait_id, weight
    germplasm_scores: Dict[str, float] = field(default_factory=dict)  # germplasm_id: score
    selection_intensity: Optional[float] = None
    selected_germplasm: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "traits": self.traits,
            "germplasm_scores": self.germplasm_scores,
            "selection_intensity": self.selection_intensity,
            "selected_germplasm": self.selected_germplasm,
        }


@dataclass
class PedigreeTree:
    """Pedigree tree structure for a germplasm."""

    germplasm_id: str
    germplasm_name: str
    parents: List[Dict[str, Any]] = field(default_factory=list)
    grandparents: List[Dict[str, Any]] = field(default_factory=list)
    progeny: List[Dict[str, Any]] = field(default_factory=list)
    depth: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_id": self.germplasm_id,
            "germplasm_name": self.germplasm_name,
            "parents": self.parents,
            "grandparents": self.grandparents,
            "progeny": self.progeny,
            "depth": self.depth,
        }


@dataclass
class CrossReference:
    """Cross-reference to external database."""

    brapi_id: str
    brapi_server: str
    database: str
    external_id: str
    external_url: Optional[str] = None
    confidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "brapi_id": self.brapi_id,
            "brapi_server": self.brapi_server,
            "database": self.database,
            "external_id": self.external_id,
            "external_url": self.external_url,
            "confidence": self.confidence,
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
# Exception Classes
# =============================================================================


class BrAPIError(Exception):
    """Base exception for BrAPI client errors."""

    pass


class BrAPIConnectionError(BrAPIError):
    """Connection error to BrAPI server."""

    pass


class BrAPIAuthenticationError(BrAPIError):
    """Authentication error with BrAPI server."""

    pass


class BrAPINotFoundError(BrAPIError):
    """Resource not found error."""

    pass


class BrAPIValidationError(BrAPIError):
    """Request validation error."""

    pass


class BrAPIRateLimitError(BrAPIError):
    """Rate limit exceeded error."""

    pass


class BrAPIServerError(BrAPIError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# BrAPI Client
# =============================================================================


class BrAPIClient:
    """
    BrAPI v2.0 REST API client for breeding databases.

    Provides access to germplasm, studies, observations, markers, and variants
    through the standardized BrAPI interface.

    Features:
    - Germplasm search and retrieval
    - Study/trial information
    - Phenotype observations
    - Marker and variant data
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client for CassavaBase
        client = BrAPIClient(BrAPIServer.CASSAVABASE)

        # Check server info
        info = client.get_server_info()
        print(f"Connected to: {info.serverName}")

        # Search germplasm
        germplasm = client.search_germplasm(germplasmName="IITA-TMS")
        for g in germplasm:
            print(f"  {g.germplasmDbId}: {g.germplasmName}")

        # Get observations for a study
        observations = client.get_observations(studyDbId="study123")
    """

    def __init__(
        self,
        server: Union[BrAPIServer, str] = BrAPIServer.CASSAVABASE,
        config: Optional[BrAPIConfig] = None,
        base_url: Optional[str] = None,
        auth_token: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize BrAPI client.

        Args:
            server: The BrAPI server to connect to (enum or string name)
            config: Optional custom configuration (overrides server defaults)
            base_url: Optional base URL (for custom servers)
            auth_token: Optional authentication token
            enable_cache: Whether to enable response caching
        """
        # Handle string server names
        if isinstance(server, str):
            try:
                server = BrAPIServer(server.lower())
            except ValueError:
                server = BrAPIServer.CUSTOM

        self.server = server

        # Use provided config or get from defaults
        if config:
            self.config = config
        elif server == BrAPIServer.CUSTOM:
            if not base_url:
                raise ValueError("base_url is required for custom BrAPI servers")
            self.config = BrAPIConfig(
                server=server,
                base_url=base_url,
                name="Custom BrAPI Server",
            )
        else:
            self.config = SERVER_CONFIGS[server]

        # Override with provided values
        if base_url:
            self.config = BrAPIConfig(
                server=self.config.server,
                base_url=base_url,
                name=self.config.name,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
                auth_token=auth_token or self.config.auth_token,
            )
        elif auth_token:
            self.config.auth_token = auth_token

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[500, 502, 503, 504],
            allowed_methods=["GET", "POST", "PUT", "DELETE"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-BrAPIClient/1.0",
            }
        )

        # Add auth token if provided
        if self.config.auth_token:
            self.session.headers["Authorization"] = f"Bearer {self.config.auth_token}"

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized BrAPI client for {self.config.name} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
    ) -> Dict[str, Any]:
        """
        Make an HTTP request to the BrAPI server.

        Args:
            endpoint: API endpoint (relative to base URL)
            method: HTTP method (GET, POST, PUT, DELETE)
            params: Query parameters
            data: Request body for POST/PUT requests
            use_cache: Whether to use caching for this request

        Returns:
            Parsed JSON response

        Raises:
            BrAPIConnectionError: On connection failure
            BrAPIAuthenticationError: On authentication failure
            BrAPINotFoundError: When resource not found
            BrAPIRateLimitError: When rate limited
            BrAPIServerError: On server error
        """
        # Normalize endpoint
        endpoint = endpoint.lstrip("/")
        url = f"{self.config.base_url}/{endpoint}"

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
            logger.debug(f"BrAPI request: {method} {url}")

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
            elif method == "PUT":
                response = self.session.put(
                    url,
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )
            elif method == "DELETE":
                response = self.session.delete(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            else:
                raise ValueError(f"Unsupported HTTP method: {method}")

            # Handle specific status codes
            if response.status_code == 401:
                raise BrAPIAuthenticationError("Authentication failed. Check your auth token.")
            elif response.status_code == 403:
                raise BrAPIAuthenticationError("Access forbidden. Insufficient permissions.")
            elif response.status_code == 404:
                raise BrAPINotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise BrAPIRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    metadata = error_data.get("metadata", {})
                    status = metadata.get("status", [])
                    error_msg = "; ".join(
                        [s.get("message", "") for s in status if s.get("messageType") == "ERROR"]
                    )
                    if not error_msg:
                        error_msg = str(response.text)
                except Exception:
                    error_msg = response.text
                raise BrAPIValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise BrAPIConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise BrAPIConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise BrAPIServerError(f"HTTP error: {e}", status_code=status_code)
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise BrAPIServerError(f"Invalid JSON response: {e}")

    def _extract_data(self, response: Dict[str, Any]) -> List[Dict[str, Any]]:
        """
        Extract data array from BrAPI response.

        BrAPI responses have format:
        {
            "metadata": {...},
            "result": {
                "data": [...]
            }
        }

        Args:
            response: Raw BrAPI response

        Returns:
            List of data items
        """
        result = response.get("result", {})
        if isinstance(result, dict):
            return result.get("data", [])
        return []

    def _extract_single(self, response: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        """
        Extract single item from BrAPI response.

        For single-item endpoints, the response is:
        {
            "metadata": {...},
            "result": {...}
        }

        Args:
            response: Raw BrAPI response

        Returns:
            Single data item or None
        """
        return response.get("result")

    def _get_pagination(self, response: Dict[str, Any]) -> Dict[str, Any]:
        """
        Extract pagination info from BrAPI response.

        Args:
            response: Raw BrAPI response

        Returns:
            Pagination metadata
        """
        metadata = response.get("metadata", {})
        pagination = metadata.get("pagination", {})
        return {
            "currentPage": pagination.get("currentPage", 0),
            "pageSize": pagination.get("pageSize", 1000),
            "totalCount": pagination.get("totalCount", 0),
            "totalPages": pagination.get("totalPages", 1),
        }

    def _paginate_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        page_size: int = 1000,
        max_results: Optional[int] = None,
    ) -> List[Dict[str, Any]]:
        """
        Make paginated requests to retrieve all results.

        Args:
            endpoint: API endpoint
            params: Query parameters
            page_size: Number of results per page
            max_results: Maximum total results to retrieve

        Returns:
            Combined list of all results
        """
        all_results = []
        page = 0
        params = params or {}

        while True:
            params["page"] = page
            params["pageSize"] = page_size

            response = self._make_request(endpoint, params=params)
            data = self._extract_data(response)

            if not data:
                break

            all_results.extend(data)

            # Check if we've reached max results
            if max_results and len(all_results) >= max_results:
                all_results = all_results[:max_results]
                break

            # Check pagination
            pagination = self._get_pagination(response)
            if page >= pagination.get("totalPages", 1) - 1:
                break

            page += 1

        return all_results

    # =========================================================================
    # Server Information
    # =========================================================================

    def get_server_info(self) -> ServerInfo:
        """
        Get BrAPI server information.

        Returns:
            ServerInfo object with server details
        """
        response = self._make_request("serverinfo")
        result = self._extract_single(response) or {}

        return ServerInfo(
            serverName=result.get("serverName"),
            serverDescription=result.get("serverDescription"),
            organizationName=result.get("organizationName"),
            organizationURL=result.get("organizationURL"),
            contactEmail=result.get("contactEmail"),
            documentationURL=result.get("documentationURL"),
            location=result.get("location"),
            calls=result.get("calls", []),
        )

    def ping(self) -> bool:
        """
        Check if the BrAPI server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            self.get_server_info()
            return True
        except BrAPIError:
            return False

    # =========================================================================
    # Germplasm Endpoints
    # =========================================================================

    def get_germplasm(self, germplasmDbId: str) -> Germplasm:
        """
        Get germplasm details by ID.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            Germplasm object

        Raises:
            BrAPINotFoundError: If germplasm not found
        """
        response = self._make_request(f"germplasm/{germplasmDbId}")
        result = self._extract_single(response)

        if not result:
            raise BrAPINotFoundError(f"Germplasm not found: {germplasmDbId}")

        return self._parse_germplasm(result)

    def search_germplasm(
        self,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        germplasmPUIs: Optional[List[str]] = None,
        accessionNumbers: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        externalReferenceIds: Optional[List[str]] = None,
        externalReferenceSources: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Germplasm]:
        """
        Search for germplasm entries.

        Args:
            germplasmDbIds: List of germplasm database IDs
            germplasmNames: List of germplasm names to search
            germplasmPUIs: List of germplasm persistent unique identifiers
            accessionNumbers: List of accession numbers
            commonCropNames: List of common crop names
            programDbIds: List of breeding program IDs
            trialDbIds: List of trial IDs
            studyDbIds: List of study IDs
            externalReferenceIds: List of external reference IDs
            externalReferenceSources: List of external reference sources
            page: Page number (0-indexed)
            pageSize: Results per page

        Returns:
            List of Germplasm objects
        """
        # Build search request body
        search_body = {}
        if germplasmDbIds:
            search_body["germplasmDbIds"] = germplasmDbIds
        if germplasmNames:
            search_body["germplasmNames"] = germplasmNames
        if germplasmPUIs:
            search_body["germplasmPUIs"] = germplasmPUIs
        if accessionNumbers:
            search_body["accessionNumbers"] = accessionNumbers
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if externalReferenceIds:
            search_body["externalReferenceIds"] = externalReferenceIds
        if externalReferenceSources:
            search_body["externalReferenceSources"] = externalReferenceSources

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        # Use POST search endpoint
        response = self._make_request(
            "search/germplasm",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_germplasm(item) for item in data]

    def list_germplasm(
        self,
        commonCropName: Optional[str] = None,
        germplasmName: Optional[str] = None,
        studyDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Germplasm]:
        """
        List germplasm with optional filters (GET endpoint).

        Args:
            commonCropName: Filter by crop name
            germplasmName: Filter by germplasm name (partial match)
            studyDbId: Filter by study ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of Germplasm objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if commonCropName:
            params["commonCropName"] = commonCropName
        if germplasmName:
            params["germplasmName"] = germplasmName
        if studyDbId:
            params["studyDbId"] = studyDbId

        response = self._make_request("germplasm", params=params)
        data = self._extract_data(response)
        return [self._parse_germplasm(item) for item in data]

    def get_germplasm_pedigree(self, germplasmDbId: str) -> Dict[str, Any]:
        """
        Get pedigree information for a germplasm.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            Pedigree information dictionary
        """
        response = self._make_request(f"germplasm/{germplasmDbId}/pedigree")
        return self._extract_single(response) or {}

    def get_germplasm_progeny(self, germplasmDbId: str) -> List[Dict[str, Any]]:
        """
        Get progeny information for a germplasm.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            List of progeny information
        """
        response = self._make_request(f"germplasm/{germplasmDbId}/progeny")
        result = self._extract_single(response) or {}
        return result.get("progeny", [])

    def _parse_germplasm(self, data: Dict[str, Any]) -> Germplasm:
        """Parse germplasm data into Germplasm object."""
        return Germplasm(
            germplasmDbId=data.get("germplasmDbId", ""),
            germplasmName=data.get("germplasmName"),
            accessionNumber=data.get("accessionNumber"),
            germplasmPUI=data.get("germplasmPUI"),
            pedigree=data.get("pedigree"),
            seedSource=data.get("seedSource"),
            seedSourceDescription=data.get("seedSourceDescription"),
            genus=data.get("genus"),
            species=data.get("species"),
            subtaxa=data.get("subtaxa"),
            commonCropName=data.get("commonCropName"),
            instituteCode=data.get("instituteCode"),
            instituteName=data.get("instituteName"),
            biologicalStatusOfAccessionCode=data.get("biologicalStatusOfAccessionCode"),
            countryOfOriginCode=data.get("countryOfOriginCode"),
            defaultDisplayName=data.get("defaultDisplayName"),
            documentationURL=data.get("documentationURL"),
            synonyms=data.get("synonyms", []),
            taxonIds=data.get("taxonIds", []),
            donors=data.get("donors", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Study Endpoints
    # =========================================================================

    def get_study(self, studyDbId: str) -> Study:
        """
        Get study details by ID.

        Args:
            studyDbId: Study database ID

        Returns:
            Study object

        Raises:
            BrAPINotFoundError: If study not found
        """
        response = self._make_request(f"studies/{studyDbId}")
        result = self._extract_single(response)

        if not result:
            raise BrAPINotFoundError(f"Study not found: {studyDbId}")

        return self._parse_study(result)

    def search_studies(
        self,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        studyTypes: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        programNames: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        trialNames: Optional[List[str]] = None,
        locationDbIds: Optional[List[str]] = None,
        locationNames: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        active: Optional[bool] = None,
        sortBy: Optional[str] = None,
        sortOrder: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        Search for studies.

        Args:
            studyDbIds: List of study database IDs
            studyNames: List of study names
            studyTypes: List of study types
            commonCropNames: List of crop names
            programDbIds: List of program IDs
            programNames: List of program names
            trialDbIds: List of trial IDs
            trialNames: List of trial names
            locationDbIds: List of location IDs
            locationNames: List of location names
            seasonDbIds: List of season IDs
            active: Filter by active status
            sortBy: Field to sort by
            sortOrder: Sort order (asc/desc)
            page: Page number
            pageSize: Results per page

        Returns:
            List of Study objects
        """
        search_body = {}
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if studyNames:
            search_body["studyNames"] = studyNames
        if studyTypes:
            search_body["studyTypes"] = studyTypes
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if programNames:
            search_body["programNames"] = programNames
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if trialNames:
            search_body["trialNames"] = trialNames
        if locationDbIds:
            search_body["locationDbIds"] = locationDbIds
        if locationNames:
            search_body["locationNames"] = locationNames
        if seasonDbIds:
            search_body["seasonDbIds"] = seasonDbIds
        if active is not None:
            search_body["active"] = active
        if sortBy:
            search_body["sortBy"] = sortBy
        if sortOrder:
            search_body["sortOrder"] = sortOrder

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/studies",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_study(item) for item in data]

    def list_studies(
        self,
        commonCropName: Optional[str] = None,
        studyType: Optional[str] = None,
        programDbId: Optional[str] = None,
        locationDbId: Optional[str] = None,
        seasonDbId: Optional[str] = None,
        trialDbId: Optional[str] = None,
        active: Optional[bool] = None,
        sortBy: Optional[str] = None,
        sortOrder: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        List studies with optional filters (GET endpoint).

        Args:
            commonCropName: Filter by crop name
            studyType: Filter by study type
            programDbId: Filter by program ID
            locationDbId: Filter by location ID
            seasonDbId: Filter by season ID
            trialDbId: Filter by trial ID
            active: Filter by active status
            sortBy: Field to sort by
            sortOrder: Sort order
            page: Page number
            pageSize: Results per page

        Returns:
            List of Study objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if commonCropName:
            params["commonCropName"] = commonCropName
        if studyType:
            params["studyType"] = studyType
        if programDbId:
            params["programDbId"] = programDbId
        if locationDbId:
            params["locationDbId"] = locationDbId
        if seasonDbId:
            params["seasonDbId"] = seasonDbId
        if trialDbId:
            params["trialDbId"] = trialDbId
        if active is not None:
            params["active"] = str(active).lower()
        if sortBy:
            params["sortBy"] = sortBy
        if sortOrder:
            params["sortOrder"] = sortOrder

        response = self._make_request("studies", params=params)
        data = self._extract_data(response)
        return [self._parse_study(item) for item in data]

    def _parse_study(self, data: Dict[str, Any]) -> Study:
        """Parse study data into Study object."""
        return Study(
            studyDbId=data.get("studyDbId", ""),
            studyName=data.get("studyName"),
            studyCode=data.get("studyCode"),
            studyDescription=data.get("studyDescription"),
            studyType=data.get("studyType"),
            startDate=data.get("startDate"),
            endDate=data.get("endDate"),
            active=data.get("active"),
            trialDbId=data.get("trialDbId"),
            trialName=data.get("trialName"),
            programDbId=data.get("programDbId"),
            programName=data.get("programName"),
            locationDbId=data.get("locationDbId"),
            locationName=data.get("locationName"),
            commonCropName=data.get("commonCropName"),
            seasons=data.get("seasons", []),
            contacts=data.get("contacts", []),
            dataLinks=data.get("dataLinks", []),
            environmentParameters=data.get("environmentParameters", []),
            experimentalDesign=data.get("experimentalDesign"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Observation Endpoints
    # =========================================================================

    def get_observations(
        self,
        observationDbIds: Optional[List[str]] = None,
        observationUnitDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        observationVariableDbIds: Optional[List[str]] = None,
        observationTimeStampRangeStart: Optional[str] = None,
        observationTimeStampRangeEnd: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Observation]:
        """
        Get observations with optional filters.

        Args:
            observationDbIds: List of observation IDs
            observationUnitDbIds: List of observation unit IDs
            germplasmDbIds: List of germplasm IDs
            studyDbIds: List of study IDs
            observationVariableDbIds: List of observation variable IDs
            observationTimeStampRangeStart: Start of time range (ISO 8601)
            observationTimeStampRangeEnd: End of time range (ISO 8601)
            page: Page number
            pageSize: Results per page

        Returns:
            List of Observation objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if observationDbIds:
            params["observationDbId"] = observationDbIds
        if observationUnitDbIds:
            params["observationUnitDbId"] = observationUnitDbIds
        if germplasmDbIds:
            params["germplasmDbId"] = germplasmDbIds
        if studyDbIds:
            params["studyDbId"] = studyDbIds
        if observationVariableDbIds:
            params["observationVariableDbId"] = observationVariableDbIds
        if observationTimeStampRangeStart:
            params["observationTimeStampRangeStart"] = observationTimeStampRangeStart
        if observationTimeStampRangeEnd:
            params["observationTimeStampRangeEnd"] = observationTimeStampRangeEnd

        response = self._make_request("observations", params=params)
        data = self._extract_data(response)
        return [self._parse_observation(item) for item in data]

    def search_observations(
        self,
        observationDbIds: Optional[List[str]] = None,
        observationUnitDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        locationDbIds: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        observationVariableDbIds: Optional[List[str]] = None,
        observationVariableNames: Optional[List[str]] = None,
        observationLevelRelationships: Optional[List[Dict[str, str]]] = None,
        observationLevels: Optional[List[Dict[str, str]]] = None,
        observationTimeStampRangeStart: Optional[str] = None,
        observationTimeStampRangeEnd: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Observation]:
        """
        Search observations with comprehensive filters.

        Args:
            observationDbIds: List of observation IDs
            observationUnitDbIds: List of observation unit IDs
            germplasmDbIds: List of germplasm IDs
            germplasmNames: List of germplasm names
            studyDbIds: List of study IDs
            studyNames: List of study names
            locationDbIds: List of location IDs
            trialDbIds: List of trial IDs
            programDbIds: List of program IDs
            seasonDbIds: List of season IDs
            observationVariableDbIds: List of variable IDs
            observationVariableNames: List of variable names
            observationLevelRelationships: List of level relationships
            observationLevels: List of observation levels
            observationTimeStampRangeStart: Start of time range
            observationTimeStampRangeEnd: End of time range
            page: Page number
            pageSize: Results per page

        Returns:
            List of Observation objects
        """
        search_body = {}
        if observationDbIds:
            search_body["observationDbIds"] = observationDbIds
        if observationUnitDbIds:
            search_body["observationUnitDbIds"] = observationUnitDbIds
        if germplasmDbIds:
            search_body["germplasmDbIds"] = germplasmDbIds
        if germplasmNames:
            search_body["germplasmNames"] = germplasmNames
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if studyNames:
            search_body["studyNames"] = studyNames
        if locationDbIds:
            search_body["locationDbIds"] = locationDbIds
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if seasonDbIds:
            search_body["seasonDbIds"] = seasonDbIds
        if observationVariableDbIds:
            search_body["observationVariableDbIds"] = observationVariableDbIds
        if observationVariableNames:
            search_body["observationVariableNames"] = observationVariableNames
        if observationLevelRelationships:
            search_body["observationLevelRelationships"] = observationLevelRelationships
        if observationLevels:
            search_body["observationLevels"] = observationLevels
        if observationTimeStampRangeStart:
            search_body["observationTimeStampRangeStart"] = observationTimeStampRangeStart
        if observationTimeStampRangeEnd:
            search_body["observationTimeStampRangeEnd"] = observationTimeStampRangeEnd

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/observations",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_observation(item) for item in data]

    def _parse_observation(self, data: Dict[str, Any]) -> Observation:
        """Parse observation data into Observation object."""
        return Observation(
            observationDbId=data.get("observationDbId", ""),
            observationUnitDbId=data.get("observationUnitDbId"),
            observationUnitName=data.get("observationUnitName"),
            germplasmDbId=data.get("germplasmDbId"),
            germplasmName=data.get("germplasmName"),
            studyDbId=data.get("studyDbId"),
            observationVariableDbId=data.get("observationVariableDbId"),
            observationVariableName=data.get("observationVariableName"),
            value=data.get("value"),
            observationTimeStamp=data.get("observationTimeStamp"),
            collector=data.get("collector"),
            season=data.get("season"),
            geoCoordinates=data.get("geoCoordinates"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Observation Variable (Trait) Endpoints
    # =========================================================================

    def get_observation_variable(self, observationVariableDbId: str) -> ObservationVariable:
        """
        Get observation variable (trait) details by ID.

        Args:
            observationVariableDbId: Observation variable database ID

        Returns:
            ObservationVariable object

        Raises:
            BrAPINotFoundError: If variable not found
        """
        response = self._make_request(f"variables/{observationVariableDbId}")
        result = self._extract_single(response)

        if not result:
            raise BrAPINotFoundError(f"Observation variable not found: {observationVariableDbId}")

        return self._parse_observation_variable(result)

    def list_observation_variables(
        self,
        observationVariableDbId: Optional[str] = None,
        observationVariableName: Optional[str] = None,
        traitClass: Optional[str] = None,
        studyDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[ObservationVariable]:
        """
        List observation variables (traits) with optional filters.

        Args:
            observationVariableDbId: Filter by variable ID
            observationVariableName: Filter by variable name
            traitClass: Filter by trait class
            studyDbId: Filter by study ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of ObservationVariable objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if observationVariableDbId:
            params["observationVariableDbId"] = observationVariableDbId
        if observationVariableName:
            params["observationVariableName"] = observationVariableName
        if traitClass:
            params["traitClass"] = traitClass
        if studyDbId:
            params["studyDbId"] = studyDbId

        response = self._make_request("variables", params=params)
        data = self._extract_data(response)
        return [self._parse_observation_variable(item) for item in data]

    def search_observation_variables(
        self,
        observationVariableDbIds: Optional[List[str]] = None,
        observationVariableNames: Optional[List[str]] = None,
        traitClasses: Optional[List[str]] = None,
        methodDbIds: Optional[List[str]] = None,
        scaleDbIds: Optional[List[str]] = None,
        ontologyDbIds: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[ObservationVariable]:
        """
        Search observation variables with comprehensive filters.

        Args:
            observationVariableDbIds: List of variable IDs
            observationVariableNames: List of variable names
            traitClasses: List of trait classes
            methodDbIds: List of method IDs
            scaleDbIds: List of scale IDs
            ontologyDbIds: List of ontology IDs
            commonCropNames: List of crop names
            studyDbIds: List of study IDs
            page: Page number
            pageSize: Results per page

        Returns:
            List of ObservationVariable objects
        """
        search_body = {}
        if observationVariableDbIds:
            search_body["observationVariableDbIds"] = observationVariableDbIds
        if observationVariableNames:
            search_body["observationVariableNames"] = observationVariableNames
        if traitClasses:
            search_body["traitClasses"] = traitClasses
        if methodDbIds:
            search_body["methodDbIds"] = methodDbIds
        if scaleDbIds:
            search_body["scaleDbIds"] = scaleDbIds
        if ontologyDbIds:
            search_body["ontologyDbIds"] = ontologyDbIds
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/variables",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_observation_variable(item) for item in data]

    def _parse_observation_variable(self, data: Dict[str, Any]) -> ObservationVariable:
        """Parse observation variable data into ObservationVariable object."""
        return ObservationVariable(
            observationVariableDbId=data.get("observationVariableDbId", ""),
            observationVariableName=data.get("observationVariableName"),
            observationVariablePUI=data.get("observationVariablePUI"),
            synonyms=data.get("synonyms", []),
            trait=data.get("trait"),
            method=data.get("method"),
            scale=data.get("scale"),
            ontologyReference=data.get("ontologyReference"),
            commonCropName=data.get("commonCropName"),
            language=data.get("language"),
            defaultValue=data.get("defaultValue"),
            documentationURL=data.get("documentationURL"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Variant Endpoints
    # =========================================================================

    def get_variant(self, variantDbId: str) -> Variant:
        """
        Get variant details by ID.

        Args:
            variantDbId: Variant database ID

        Returns:
            Variant object

        Raises:
            BrAPINotFoundError: If variant not found
        """
        response = self._make_request(f"variants/{variantDbId}")
        result = self._extract_single(response)

        if not result:
            raise BrAPINotFoundError(f"Variant not found: {variantDbId}")

        return self._parse_variant(result)

    def search_variants(
        self,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        referenceDbIds: Optional[List[str]] = None,
        referenceNames: Optional[List[str]] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Variant]:
        """
        Search for variants.

        Args:
            variantDbIds: List of variant IDs
            variantSetDbIds: List of variant set IDs
            referenceDbIds: List of reference IDs
            referenceNames: List of reference names (chromosomes)
            start: Start position
            end: End position
            page: Page number
            pageSize: Results per page

        Returns:
            List of Variant objects
        """
        search_body = {}
        if variantDbIds:
            search_body["variantDbIds"] = variantDbIds
        if variantSetDbIds:
            search_body["variantSetDbIds"] = variantSetDbIds
        if referenceDbIds:
            search_body["referenceDbIds"] = referenceDbIds
        if referenceNames:
            search_body["referenceNames"] = referenceNames
        if start is not None:
            search_body["start"] = start
        if end is not None:
            search_body["end"] = end

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/variants",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_variant(item) for item in data]

    def list_variants(
        self,
        variantSetDbId: Optional[str] = None,
        referenceDbId: Optional[str] = None,
        referenceName: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Variant]:
        """
        List variants with optional filters (GET endpoint).

        Args:
            variantSetDbId: Filter by variant set ID
            referenceDbId: Filter by reference ID
            referenceName: Filter by reference name (chromosome)
            start: Start position
            end: End position
            page: Page number
            pageSize: Results per page

        Returns:
            List of Variant objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId
        if referenceDbId:
            params["referenceDbId"] = referenceDbId
        if referenceName:
            params["referenceName"] = referenceName
        if start is not None:
            params["start"] = start
        if end is not None:
            params["end"] = end

        response = self._make_request("variants", params=params)
        data = self._extract_data(response)
        return [self._parse_variant(item) for item in data]

    def _parse_variant(self, data: Dict[str, Any]) -> Variant:
        """Parse variant data into Variant object."""
        return Variant(
            variantDbId=data.get("variantDbId", ""),
            variantNames=data.get("variantNames", []),
            variantType=data.get("variantType"),
            variantSetDbId=data.get("variantSetDbId", []),
            referenceName=data.get("referenceName"),
            referenceDbId=data.get("referenceDbId"),
            referenceBases=data.get("referenceBases"),
            alternateBases=data.get("alternateBases", []),
            start=data.get("start"),
            end=data.get("end"),
            cipos=data.get("cipos", []),
            ciend=data.get("ciend", []),
            svlen=data.get("svlen"),
            created=data.get("created"),
            updated=data.get("updated"),
            filtersApplied=data.get("filtersApplied"),
            filtersFailed=data.get("filtersFailed", []),
            filtersPassed=data.get("filtersPassed"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Marker Endpoints
    # =========================================================================

    def search_markers(
        self,
        markerDbIds: Optional[List[str]] = None,
        markerNames: Optional[List[str]] = None,
        types: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Marker]:
        """
        Search for markers.

        Note: This endpoint may not be available on all BrAPI servers.
        Some servers use variants instead of markers.

        Args:
            markerDbIds: List of marker IDs
            markerNames: List of marker names
            types: List of marker types
            page: Page number
            pageSize: Results per page

        Returns:
            List of Marker objects
        """
        search_body = {}
        if markerDbIds:
            search_body["markerDbIds"] = markerDbIds
        if markerNames:
            search_body["markerNames"] = markerNames
        if types:
            search_body["types"] = types

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/markers",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_marker(item) for item in data]
        except BrAPINotFoundError:
            logger.warning("Markers endpoint not available on this server")
            return []

    def list_markers(
        self,
        markerDbId: Optional[str] = None,
        markerName: Optional[str] = None,
        type: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Marker]:
        """
        List markers with optional filters (GET endpoint).

        Args:
            markerDbId: Filter by marker ID
            markerName: Filter by marker name
            type: Filter by marker type
            page: Page number
            pageSize: Results per page

        Returns:
            List of Marker objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if markerDbId:
            params["markerDbId"] = markerDbId
        if markerName:
            params["markerName"] = markerName
        if type:
            params["type"] = type

        try:
            response = self._make_request("markers", params=params)
            data = self._extract_data(response)
            return [self._parse_marker(item) for item in data]
        except BrAPINotFoundError:
            logger.warning("Markers endpoint not available on this server")
            return []

    def get_marker_positions(
        self,
        mapDbId: Optional[str] = None,
        linkageGroupName: Optional[str] = None,
        markerDbId: Optional[str] = None,
        minPosition: Optional[float] = None,
        maxPosition: Optional[float] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[MarkerPosition]:
        """
        Get marker positions on genomic maps.

        Args:
            mapDbId: Filter by map ID
            linkageGroupName: Filter by linkage group
            markerDbId: Filter by marker ID
            minPosition: Minimum position
            maxPosition: Maximum position
            page: Page number
            pageSize: Results per page

        Returns:
            List of MarkerPosition objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if mapDbId:
            params["mapDbId"] = mapDbId
        if linkageGroupName:
            params["linkageGroupName"] = linkageGroupName
        if markerDbId:
            params["markerDbId"] = markerDbId
        if minPosition is not None:
            params["minPosition"] = minPosition
        if maxPosition is not None:
            params["maxPosition"] = maxPosition

        try:
            response = self._make_request("markerpositions", params=params)
            data = self._extract_data(response)
            return [self._parse_marker_position(item) for item in data]
        except BrAPINotFoundError:
            logger.warning("Marker positions endpoint not available on this server")
            return []

    def _parse_marker(self, data: Dict[str, Any]) -> Marker:
        """Parse marker data into Marker object."""
        return Marker(
            markerDbId=data.get("markerDbId", ""),
            markerName=data.get("markerName"),
            synonyms=data.get("synonyms", []),
            type=data.get("type"),
            referenceName=data.get("referenceName"),
            position=data.get("position"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    def _parse_marker_position(self, data: Dict[str, Any]) -> MarkerPosition:
        """Parse marker position data into MarkerPosition object."""
        return MarkerPosition(
            markerPositionDbId=data.get("markerPositionDbId", ""),
            markerDbId=data.get("markerDbId"),
            markerName=data.get("markerName"),
            mapDbId=data.get("mapDbId"),
            mapName=data.get("mapName"),
            linkageGroupName=data.get("linkageGroupName"),
            position=data.get("position"),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Genotype Calls Endpoints
    # =========================================================================

    def get_calls(
        self,
        callSetDbId: Optional[str] = None,
        variantDbId: Optional[str] = None,
        variantSetDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Call]:
        """
        Get genotype calls.

        Args:
            callSetDbId: Filter by call set ID
            variantDbId: Filter by variant ID
            variantSetDbId: Filter by variant set ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of Call objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if callSetDbId:
            params["callSetDbId"] = callSetDbId
        if variantDbId:
            params["variantDbId"] = variantDbId
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId

        try:
            response = self._make_request("calls", params=params)
            data = self._extract_data(response)
            return [self._parse_call(item) for item in data]
        except BrAPINotFoundError:
            logger.warning("Calls endpoint not available on this server")
            return []

    def search_calls(
        self,
        callSetDbIds: Optional[List[str]] = None,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        expandHomozygotes: Optional[bool] = None,
        sepPhased: Optional[str] = None,
        sepUnphased: Optional[str] = None,
        unknownString: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Call]:
        """
        Search genotype calls.

        Args:
            callSetDbIds: List of call set IDs
            variantDbIds: List of variant IDs
            variantSetDbIds: List of variant set IDs
            expandHomozygotes: Expand homozygotes
            sepPhased: Separator for phased genotypes
            sepUnphased: Separator for unphased genotypes
            unknownString: String for unknown calls
            page: Page number
            pageSize: Results per page

        Returns:
            List of Call objects
        """
        search_body = {}
        if callSetDbIds:
            search_body["callSetDbIds"] = callSetDbIds
        if variantDbIds:
            search_body["variantDbIds"] = variantDbIds
        if variantSetDbIds:
            search_body["variantSetDbIds"] = variantSetDbIds
        if expandHomozygotes is not None:
            search_body["expandHomozygotes"] = expandHomozygotes
        if sepPhased:
            search_body["sepPhased"] = sepPhased
        if sepUnphased:
            search_body["sepUnphased"] = sepUnphased
        if unknownString:
            search_body["unknownString"] = unknownString

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/calls",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_call(item) for item in data]
        except BrAPINotFoundError:
            logger.warning("Calls search endpoint not available on this server")
            return []

    def _parse_call(self, data: Dict[str, Any]) -> Call:
        """Parse call data into Call object."""
        return Call(
            callSetDbId=data.get("callSetDbId", ""),
            callSetName=data.get("callSetName"),
            variantDbId=data.get("variantDbId"),
            variantName=data.get("variantName"),
            variantSetDbId=data.get("variantSetDbId"),
            genotype=data.get("genotype"),
            genotypeValue=data.get("genotypeValue"),
            genotypeMetadata=data.get("genotypeMetadata", []),
            phaseSet=data.get("phaseSet"),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_germplasm(
        self,
        germplasm_ids: List[str],
        include_pedigree: bool = False,
        include_progeny: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple germplasm entries by their IDs with error tracking.

        Args:
            germplasm_ids: List of germplasm database IDs
            include_pedigree: Whether to include pedigree information
            include_progeny: Whether to include progeny information

        Returns:
            BatchResult with successful germplasm and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(germplasm_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for germ_id in germplasm_ids:
            try:
                germplasm = self.get_germplasm(germ_id)
                germ_data = germplasm.to_dict()

                if include_pedigree:
                    try:
                        pedigree = self.get_germplasm_pedigree(germ_id)
                        germ_data["pedigree_info"] = pedigree
                    except BrAPIError:
                        germ_data["pedigree_info"] = None

                if include_progeny:
                    try:
                        progeny = self.get_germplasm_progeny(germ_id)
                        germ_data["progeny_info"] = progeny
                    except BrAPIError:
                        germ_data["progeny_info"] = []

                result.successful.append(germ_data)
            except BrAPINotFoundError:
                result.failed.append(
                    {
                        "germplasm_id": germ_id,
                        "error": "Germplasm not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except BrAPIError as e:
                result.failed.append(
                    {"germplasm_id": germ_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1
            except Exception as e:
                result.failed.append(
                    {"germplasm_id": germ_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_get_studies(
        self,
        study_ids: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple studies by their IDs with error tracking.

        Args:
            study_ids: List of study database IDs

        Returns:
            BatchResult with successful studies and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(study_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for study_id in study_ids:
            try:
                study = self.get_study(study_id)
                result.successful.append(study.to_dict())
            except BrAPINotFoundError:
                result.failed.append(
                    {
                        "study_id": study_id,
                        "error": "Study not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except BrAPIError as e:
                result.failed.append(
                    {"study_id": study_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1
            except Exception as e:
                result.failed.append(
                    {"study_id": study_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_get_observation_variables(
        self,
        variable_ids: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple observation variables by their IDs.

        Args:
            variable_ids: List of observation variable database IDs

        Returns:
            BatchResult with successful variables and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(variable_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for var_id in variable_ids:
            try:
                variable = self.get_observation_variable(var_id)
                result.successful.append(variable.to_dict())
            except BrAPINotFoundError:
                result.failed.append(
                    {
                        "variable_id": var_id,
                        "error": "Variable not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except BrAPIError as e:
                result.failed.append(
                    {"variable_id": var_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1
            except Exception as e:
                result.failed.append(
                    {"variable_id": var_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_germplasm_to_tsv(
        self,
        germplasm_list: List[Germplasm],
        include_header: bool = True,
    ) -> str:
        """
        Export germplasm to TSV format.

        Args:
            germplasm_list: List of Germplasm objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "germplasmDbId",
                "germplasmName",
                "accessionNumber",
                "germplasmPUI",
                "genus",
                "species",
                "subtaxa",
                "commonCropName",
                "instituteCode",
                "instituteName",
                "biologicalStatus",
                "countryOfOrigin",
                "pedigree",
                "seedSource",
                "synonyms",
            ]
            lines.append("\t".join(headers))

        for germ in germplasm_list:
            row = [
                germ.germplasmDbId,
                germ.germplasmName or "",
                germ.accessionNumber or "",
                germ.germplasmPUI or "",
                germ.genus or "",
                germ.species or "",
                germ.subtaxa or "",
                germ.commonCropName or "",
                germ.instituteCode or "",
                germ.instituteName or "",
                germ.biologicalStatusOfAccessionCode or "",
                germ.countryOfOriginCode or "",
                germ.pedigree or "",
                germ.seedSource or "",
                "|".join(germ.synonyms) if germ.synonyms else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_germplasm_to_json(
        self,
        germplasm_list: List[Germplasm],
        include_metadata: bool = True,
    ) -> str:
        """
        Export germplasm to JSON format.

        Args:
            germplasm_list: List of Germplasm objects
            include_metadata: Whether to include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "germplasm": [g.to_dict() for g in germplasm_list],
        }

        if include_metadata:
            data["metadata"] = {
                "source": f"BrAPI - {self.config.name}",
                "export_date": datetime.now().isoformat(),
                "total_germplasm": len(germplasm_list),
                "client_version": "AgBioData-MCP-BrAPIClient/1.0",
            }

        return json.dumps(data, indent=2)

    def export_observations_to_tsv(
        self,
        observations: List[Observation],
        include_header: bool = True,
    ) -> str:
        """
        Export observations to TSV format.

        Args:
            observations: List of Observation objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "observationDbId",
                "observationUnitDbId",
                "observationUnitName",
                "germplasmDbId",
                "germplasmName",
                "studyDbId",
                "observationVariableDbId",
                "observationVariableName",
                "value",
                "observationTimeStamp",
                "collector",
            ]
            lines.append("\t".join(headers))

        for obs in observations:
            row = [
                obs.observationDbId,
                obs.observationUnitDbId or "",
                obs.observationUnitName or "",
                obs.germplasmDbId or "",
                obs.germplasmName or "",
                obs.studyDbId or "",
                obs.observationVariableDbId or "",
                obs.observationVariableName or "",
                obs.value or "",
                obs.observationTimeStamp or "",
                obs.collector or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_observations_to_phenotype_matrix(
        self,
        observations: List[Observation],
    ) -> str:
        """
        Export observations to a phenotype matrix format (germplasm x trait).

        Args:
            observations: List of Observation objects

        Returns:
            TSV formatted phenotype matrix
        """
        # Organize data by germplasm and trait
        data: Dict[str, Dict[str, str]] = defaultdict(dict)
        traits: Set[str] = set()
        germplasm_names: Dict[str, str] = {}

        for obs in observations:
            if obs.germplasmDbId and obs.observationVariableDbId:
                germ_id = obs.germplasmDbId
                trait_id = obs.observationVariableDbId
                data[germ_id][trait_id] = obs.value or ""
                traits.add(trait_id)
                if obs.germplasmName:
                    germplasm_names[germ_id] = obs.germplasmName

        # Sort traits
        sorted_traits = sorted(traits)

        # Build matrix
        lines = []

        # Header
        header = ["germplasmDbId", "germplasmName"] + sorted_traits
        lines.append("\t".join(header))

        # Data rows
        for germ_id in sorted(data.keys()):
            row = [
                germ_id,
                germplasm_names.get(germ_id, ""),
            ]
            for trait_id in sorted_traits:
                row.append(data[germ_id].get(trait_id, ""))
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_studies_to_tsv(
        self,
        studies: List[Study],
        include_header: bool = True,
    ) -> str:
        """
        Export studies to TSV format.

        Args:
            studies: List of Study objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "studyDbId",
                "studyName",
                "studyCode",
                "studyType",
                "startDate",
                "endDate",
                "active",
                "trialDbId",
                "trialName",
                "programDbId",
                "programName",
                "locationDbId",
                "locationName",
                "commonCropName",
                "seasons",
            ]
            lines.append("\t".join(headers))

        for study in studies:
            row = [
                study.studyDbId,
                study.studyName or "",
                study.studyCode or "",
                study.studyType or "",
                study.startDate or "",
                study.endDate or "",
                str(study.active) if study.active is not None else "",
                study.trialDbId or "",
                study.trialName or "",
                study.programDbId or "",
                study.programName or "",
                study.locationDbId or "",
                study.locationName or "",
                study.commonCropName or "",
                "|".join(study.seasons) if study.seasons else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_variants_to_vcf(
        self,
        variants: List[Variant],
        include_header: bool = True,
    ) -> str:
        """
        Export variants to VCF-like format.

        Args:
            variants: List of Variant objects
            include_header: Whether to include VCF header

        Returns:
            VCF formatted string
        """
        lines = []

        if include_header:
            lines.append("##fileformat=VCFv4.2")
            lines.append(f"##source=BrAPI-{self.config.name}")
            lines.append(f"##fileDate={datetime.now().strftime('%Y%m%d')}")
            lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

        for variant in variants:
            chrom = variant.referenceName or "."
            pos = str(variant.start) if variant.start else "."
            var_id = variant.variantNames[0] if variant.variantNames else variant.variantDbId
            ref = variant.referenceBases or "."
            alt = ",".join(variant.alternateBases) if variant.alternateBases else "."
            qual = "."
            filt = (
                "PASS"
                if variant.filtersPassed
                else ("." if variant.filtersFailed is None else ";".join(variant.filtersFailed))
            )
            info = f"TYPE={variant.variantType}" if variant.variantType else "."

            lines.append(f"{chrom}\t{pos}\t{var_id}\t{ref}\t{alt}\t{qual}\t{filt}\t{info}")

        return "\n".join(lines)

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def get_germplasm_profile(
        self,
        germplasm_id: str,
        include_observations: bool = True,
        max_observations: int = 1000,
    ) -> GermplasmProfile:
        """
        Build a comprehensive profile for a germplasm entry.

        Args:
            germplasm_id: Germplasm database ID
            include_observations: Whether to include phenotype observations
            max_observations: Maximum observations to retrieve

        Returns:
            GermplasmProfile with comprehensive data
        """
        germplasm = self.get_germplasm(germplasm_id)

        profile = GermplasmProfile(
            germplasm=germplasm,
            external_references=germplasm.externalReferences,
        )

        # Get pedigree
        try:
            profile.pedigree = self.get_germplasm_pedigree(germplasm_id)
        except BrAPIError:
            pass

        # Get progeny
        try:
            profile.progeny = self.get_germplasm_progeny(germplasm_id)
        except BrAPIError:
            pass

        # Get observations
        if include_observations:
            try:
                observations = self.get_observations(
                    germplasmDbIds=[germplasm_id],
                    pageSize=max_observations,
                )
                profile.observations = observations

                # Extract unique study IDs
                profile.studies = list(set(obs.studyDbId for obs in observations if obs.studyDbId))
            except BrAPIError:
                pass

        return profile

    def analyze_study(
        self,
        study_id: str,
        calculate_statistics: bool = True,
    ) -> StudyAnalysis:
        """
        Analyze a breeding study with summary statistics.

        Args:
            study_id: Study database ID
            calculate_statistics: Whether to calculate summary statistics

        Returns:
            StudyAnalysis with study insights
        """
        study = self.get_study(study_id)

        analysis = StudyAnalysis(
            study=study,
            locations=[study.locationName] if study.locationName else [],
            seasons=study.seasons,
        )

        if study.startDate or study.endDate:
            analysis.date_range = {
                "start": study.startDate,
                "end": study.endDate,
            }

        # Get observations for this study
        try:
            observations = self.get_observations(
                studyDbIds=[study_id],
                pageSize=10000,
            )

            analysis.observation_count = len(observations)

            # Count unique germplasm and traits
            germplasm_ids = set()
            trait_ids = set()
            trait_names = set()

            for obs in observations:
                if obs.germplasmDbId:
                    germplasm_ids.add(obs.germplasmDbId)
                if obs.observationVariableDbId:
                    trait_ids.add(obs.observationVariableDbId)
                if obs.observationVariableName:
                    trait_names.add(obs.observationVariableName)

            analysis.germplasm_count = len(germplasm_ids)
            analysis.trait_count = len(trait_ids)
            analysis.traits_measured = sorted(trait_names)

            # Calculate basic statistics per trait
            if calculate_statistics and observations:
                trait_values: Dict[str, List[float]] = defaultdict(list)

                for obs in observations:
                    if obs.observationVariableName and obs.value:
                        try:
                            val = float(obs.value)
                            trait_values[obs.observationVariableName].append(val)
                        except (ValueError, TypeError):
                            pass

                for trait_name, values in trait_values.items():
                    if values:
                        analysis.summary_statistics[trait_name] = {
                            "n": len(values),
                            "mean": sum(values) / len(values),
                            "min": min(values),
                            "max": max(values),
                        }
                        if len(values) > 1:
                            mean = sum(values) / len(values)
                            variance = sum((x - mean) ** 2 for x in values) / (len(values) - 1)
                            analysis.summary_statistics[trait_name]["std"] = variance**0.5

        except BrAPIError as e:
            logger.warning(f"Error getting observations for study {study_id}: {e}")

        return analysis

    def build_pedigree_tree(
        self,
        germplasm_id: str,
        depth: int = 2,
    ) -> PedigreeTree:
        """
        Build a pedigree tree for a germplasm entry.

        Args:
            germplasm_id: Germplasm database ID
            depth: How many generations back to trace (1=parents, 2=grandparents)

        Returns:
            PedigreeTree with ancestry information
        """
        germplasm = self.get_germplasm(germplasm_id)

        tree = PedigreeTree(
            germplasm_id=germplasm_id,
            germplasm_name=germplasm.display_name,
            depth=depth,
        )

        # Get immediate pedigree
        try:
            pedigree = self.get_germplasm_pedigree(germplasm_id)
            if pedigree:
                # Extract parents
                parent1 = pedigree.get("parent1", {})
                parent2 = pedigree.get("parent2", {})

                if parent1.get("germplasmDbId"):
                    tree.parents.append(parent1)
                if parent2.get("germplasmDbId"):
                    tree.parents.append(parent2)

                # Get grandparents if requested
                if depth >= 2:
                    for parent in tree.parents:
                        parent_id = parent.get("germplasmDbId")
                        if parent_id:
                            try:
                                parent_pedigree = self.get_germplasm_pedigree(parent_id)
                                if parent_pedigree:
                                    gp1 = parent_pedigree.get("parent1", {})
                                    gp2 = parent_pedigree.get("parent2", {})
                                    if gp1.get("germplasmDbId"):
                                        tree.grandparents.append(
                                            {**gp1, "via_parent": parent.get("germplasmName")}
                                        )
                                    if gp2.get("germplasmDbId"):
                                        tree.grandparents.append(
                                            {**gp2, "via_parent": parent.get("germplasmName")}
                                        )
                            except BrAPIError:
                                pass
        except BrAPIError:
            pass

        # Get progeny
        try:
            progeny = self.get_germplasm_progeny(germplasm_id)
            tree.progeny = progeny
        except BrAPIError:
            pass

        return tree

    def search_by_trait_value(
        self,
        trait_name: str,
        min_value: Optional[float] = None,
        max_value: Optional[float] = None,
        study_ids: Optional[List[str]] = None,
        limit: int = 1000,
    ) -> List[Dict[str, Any]]:
        """
        Search for germplasm by trait value range.

        Args:
            trait_name: Name of the trait to filter by
            min_value: Minimum trait value
            max_value: Maximum trait value
            study_ids: Optional list of study IDs to search within
            limit: Maximum results

        Returns:
            List of matching germplasm with their trait values
        """
        # First find the observation variable
        variables = self.list_observation_variables(
            observationVariableName=trait_name,
            pageSize=10,
        )

        if not variables:
            logger.warning(f"Trait not found: {trait_name}")
            return []

        variable_ids = [v.observationVariableDbId for v in variables]

        # Get observations
        observations = self.search_observations(
            observationVariableDbIds=variable_ids,
            studyDbIds=study_ids,
            pageSize=limit * 10,  # Get more to filter
        )

        # Filter by value range and collect results
        results = []
        seen_germplasm = set()

        for obs in observations:
            if obs.germplasmDbId and obs.germplasmDbId not in seen_germplasm:
                try:
                    value = float(obs.value) if obs.value else None
                    if value is not None:
                        if min_value is not None and value < min_value:
                            continue
                        if max_value is not None and value > max_value:
                            continue

                        results.append(
                            {
                                "germplasmDbId": obs.germplasmDbId,
                                "germplasmName": obs.germplasmName,
                                "trait_name": obs.observationVariableName,
                                "value": value,
                                "studyDbId": obs.studyDbId,
                            }
                        )
                        seen_germplasm.add(obs.germplasmDbId)

                        if len(results) >= limit:
                            break
                except (ValueError, TypeError):
                    pass

        return results

    def get_trait_distribution(
        self,
        trait_name: str,
        study_id: Optional[str] = None,
        bins: int = 10,
    ) -> Dict[str, Any]:
        """
        Get distribution statistics for a trait.

        Args:
            trait_name: Name of the trait
            study_id: Optional study ID to filter by
            bins: Number of histogram bins

        Returns:
            Dictionary with distribution statistics
        """
        # Find the observation variable
        variables = self.list_observation_variables(
            observationVariableName=trait_name,
            pageSize=10,
        )

        if not variables:
            return {"error": f"Trait not found: {trait_name}"}

        variable_ids = [v.observationVariableDbId for v in variables]

        # Get observations
        study_ids = [study_id] if study_id else None
        observations = self.search_observations(
            observationVariableDbIds=variable_ids,
            studyDbIds=study_ids,
            pageSize=10000,
        )

        # Extract numeric values
        values = []
        for obs in observations:
            try:
                if obs.value:
                    values.append(float(obs.value))
            except (ValueError, TypeError):
                pass

        if not values:
            return {"error": "No numeric values found"}

        # Calculate statistics
        n = len(values)
        mean = sum(values) / n
        sorted_values = sorted(values)
        median = (
            sorted_values[n // 2]
            if n % 2 == 1
            else (sorted_values[n // 2 - 1] + sorted_values[n // 2]) / 2
        )

        if n > 1:
            variance = sum((x - mean) ** 2 for x in values) / (n - 1)
            std = variance**0.5
        else:
            std = 0

        # Create histogram
        min_val = min(values)
        max_val = max(values)
        bin_width = (max_val - min_val) / bins if max_val > min_val else 1

        histogram = [0] * bins
        for val in values:
            bin_idx = min(int((val - min_val) / bin_width), bins - 1)
            histogram[bin_idx] += 1

        return {
            "trait_name": trait_name,
            "study_id": study_id,
            "n": n,
            "mean": mean,
            "median": median,
            "std": std,
            "min": min_val,
            "max": max_val,
            "histogram": {
                "bins": bins,
                "bin_width": bin_width,
                "counts": histogram,
                "bin_edges": [min_val + i * bin_width for i in range(bins + 1)],
            },
        }

    def compare_germplasm_performance(
        self,
        germplasm_ids: List[str],
        trait_names: List[str],
        study_id: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare performance of multiple germplasm across traits.

        Args:
            germplasm_ids: List of germplasm IDs to compare
            trait_names: List of trait names to compare
            study_id: Optional study ID to filter by

        Returns:
            Dictionary with comparison data
        """
        comparison = {
            "germplasm_ids": germplasm_ids,
            "trait_names": trait_names,
            "study_id": study_id,
            "data": defaultdict(dict),
            "rankings": {},
        }

        study_ids = [study_id] if study_id else None

        # Get observations for each germplasm
        for germ_id in germplasm_ids:
            observations = self.get_observations(
                germplasmDbIds=[germ_id],
                studyDbIds=study_ids,
                pageSize=1000,
            )

            for obs in observations:
                if obs.observationVariableName in trait_names:
                    try:
                        value = float(obs.value) if obs.value else None
                        if value is not None:
                            comparison["data"][germ_id][obs.observationVariableName] = value
                    except (ValueError, TypeError):
                        pass

        # Calculate rankings per trait
        for trait in trait_names:
            trait_values = []
            for germ_id in germplasm_ids:
                val = comparison["data"].get(germ_id, {}).get(trait)
                if val is not None:
                    trait_values.append((germ_id, val))

            # Sort by value (descending for most traits)
            trait_values.sort(key=lambda x: x[1], reverse=True)
            comparison["rankings"][trait] = [
                {"germplasmDbId": germ_id, "value": val, "rank": i + 1}
                for i, (germ_id, val) in enumerate(trait_values)
            ]

        comparison["data"] = dict(comparison["data"])
        return comparison

    def get_crop_traits(self, crop: str) -> Dict[str, Dict[str, Any]]:
        """
        Get standard traits for a specific crop.

        Args:
            crop: Crop name (cassava, sweetpotato, yam, banana)

        Returns:
            Dictionary of trait definitions
        """
        crop_lower = crop.lower()
        if crop_lower == "cassava":
            return CASSAVA_TRAITS
        elif crop_lower in ["sweetpotato", "sweet_potato"]:
            return SWEETPOTATO_TRAITS
        elif crop_lower == "yam":
            return YAM_TRAITS
        elif crop_lower in ["banana", "musa", "plantain"]:
            return BANANA_TRAITS
        else:
            return {}

    def get_ontology_info(self, crop: str) -> Optional[Dict[str, str]]:
        """
        Get trait ontology information for a crop.

        Args:
            crop: Crop name

        Returns:
            Ontology information or None
        """
        crop_lower = crop.lower()
        for onto_id, info in TRAIT_ONTOLOGIES.items():
            if info["crop"] == crop_lower:
                return {"id": onto_id, **info}
        return None

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_server_summary(self) -> Dict[str, Any]:
        """
        Get a comprehensive summary of the BrAPI server.

        Returns:
            Dictionary with server statistics
        """
        summary = {
            "server_name": self.config.name,
            "base_url": self.config.base_url,
            "api_version": self.config.api_version,
        }

        try:
            info = self.get_server_info()
            summary["server_info"] = info.to_dict()
        except BrAPIError:
            summary["server_info"] = None

        # Try to get counts
        try:
            self.list_germplasm(pageSize=1)
            # The pagination info might give us total count
        except BrAPIError:
            pass

        return summary

    def get_database_statistics(self) -> Dict[str, Any]:
        """
        Get statistics about available data.

        Returns:
            Dictionary with data statistics
        """
        stats = {
            "server": self.config.name,
            "timestamp": datetime.now().isoformat(),
        }

        # Count germplasm
        try:
            response = self._make_request("germplasm", params={"pageSize": 1})
            pagination = self._get_pagination(response)
            stats["germplasm_count"] = pagination.get("totalCount", "unknown")
        except BrAPIError:
            stats["germplasm_count"] = "unavailable"

        # Count studies
        try:
            response = self._make_request("studies", params={"pageSize": 1})
            pagination = self._get_pagination(response)
            stats["study_count"] = pagination.get("totalCount", "unknown")
        except BrAPIError:
            stats["study_count"] = "unavailable"

        # Count observation variables
        try:
            response = self._make_request("variables", params={"pageSize": 1})
            pagination = self._get_pagination(response)
            stats["trait_count"] = pagination.get("totalCount", "unknown")
        except BrAPIError:
            stats["trait_count"] = "unavailable"

        return stats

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
        logger.info(f"Closed BrAPI client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_cassavabase_client(**kwargs) -> BrAPIClient:
    """Get a pre-configured CassavaBase client."""
    return BrAPIClient(BrAPIServer.CASSAVABASE, **kwargs)


def get_musabase_client(**kwargs) -> BrAPIClient:
    """Get a pre-configured MusaBase client."""
    return BrAPIClient(BrAPIServer.MUSABASE, **kwargs)


def get_sweetpotatobase_client(**kwargs) -> BrAPIClient:
    """Get a pre-configured SweetPotatoBase client."""
    return BrAPIClient(BrAPIServer.SWEETPOTATOBASE, **kwargs)


def get_yambase_client(**kwargs) -> BrAPIClient:
    """Get a pre-configured YamBase client."""
    return BrAPIClient(BrAPIServer.YAMBASE, **kwargs)


def create_custom_client(base_url: str, name: str = "Custom", **kwargs) -> BrAPIClient:
    """
    Create a client for a custom BrAPI server.

    Args:
        base_url: Base URL of the BrAPI server (e.g., "https://example.org/brapi/v2")
        name: Name for the server
        **kwargs: Additional arguments passed to BrAPIClient

    Returns:
        Configured BrAPIClient instance
    """
    config = BrAPIConfig(
        server=BrAPIServer.CUSTOM,
        base_url=base_url,
        name=name,
    )
    return BrAPIClient(BrAPIServer.CUSTOM, config=config, **kwargs)


# =============================================================================
# Additional Convenience Functions
# =============================================================================


def search_cassava_germplasm(query: str, limit: int = 100) -> List[Germplasm]:
    """
    Search for cassava germplasm in CassavaBase.

    Args:
        query: Search query (germplasm name)
        limit: Maximum results

    Returns:
        List of Germplasm objects
    """
    with get_cassavabase_client() as client:
        return client.list_germplasm(germplasmName=query, pageSize=limit)


def search_sweetpotato_germplasm(query: str, limit: int = 100) -> List[Germplasm]:
    """
    Search for sweet potato germplasm in SweetPotatoBase.

    Args:
        query: Search query (germplasm name)
        limit: Maximum results

    Returns:
        List of Germplasm objects
    """
    with get_sweetpotatobase_client() as client:
        return client.list_germplasm(germplasmName=query, pageSize=limit)


def search_yam_germplasm(query: str, limit: int = 100) -> List[Germplasm]:
    """
    Search for yam germplasm in YamBase.

    Args:
        query: Search query (germplasm name)
        limit: Maximum results

    Returns:
        List of Germplasm objects
    """
    with get_yambase_client() as client:
        return client.list_germplasm(germplasmName=query, pageSize=limit)


def search_banana_germplasm(query: str, limit: int = 100) -> List[Germplasm]:
    """
    Search for banana/plantain germplasm in MusaBase.

    Args:
        query: Search query (germplasm name)
        limit: Maximum results

    Returns:
        List of Germplasm objects
    """
    with get_musabase_client() as client:
        return client.list_germplasm(germplasmName=query, pageSize=limit)


def get_cassava_traits() -> Dict[str, Dict[str, Any]]:
    """
    Get standard cassava trait definitions.

    Returns:
        Dictionary of trait definitions
    """
    return CASSAVA_TRAITS


def get_sweetpotato_traits() -> Dict[str, Dict[str, Any]]:
    """
    Get standard sweet potato trait definitions.

    Returns:
        Dictionary of trait definitions
    """
    return SWEETPOTATO_TRAITS


def get_yam_traits() -> Dict[str, Dict[str, Any]]:
    """
    Get standard yam trait definitions.

    Returns:
        Dictionary of trait definitions
    """
    return YAM_TRAITS


def get_banana_traits() -> Dict[str, Dict[str, Any]]:
    """
    Get standard banana/plantain trait definitions.

    Returns:
        Dictionary of trait definitions
    """
    return BANANA_TRAITS


def get_biological_status_code(code: str) -> Optional[str]:
    """
    Get description for a biological status code (MCPD standard).

    Args:
        code: MCPD biological status code

    Returns:
        Description or None
    """
    return BIOLOGICAL_STATUS_CODES.get(code)


def get_breeding_program_info(program_name: str) -> Optional[Dict[str, str]]:
    """
    Get information about a breeding program.

    Args:
        program_name: Name of the breeding program

    Returns:
        Program information or None
    """
    return BRAPI_BREEDING_PROGRAMS.get(program_name)


def get_available_servers() -> Dict[str, str]:
    """
    Get list of available pre-configured BrAPI servers.

    Returns:
        Dictionary mapping server names to URLs
    """
    return {config.name: config.base_url for config in SERVER_CONFIGS.values()}


def batch_search_germplasm(
    queries: List[str],
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
) -> BatchResult:
    """
    Perform batch germplasm searches.

    Args:
        queries: List of germplasm name queries
        server: BrAPI server to search

    Returns:
        BatchResult with search results
    """
    start_time = time.time()
    result = BatchResult(total_requested=len(queries))
    errors_by_type: Dict[str, int] = defaultdict(int)

    with BrAPIClient(server) as client:
        for query in queries:
            try:
                germplasm = client.list_germplasm(germplasmName=query, pageSize=20)
                result.successful.append(
                    {
                        "query": query,
                        "results": [g.to_dict() for g in germplasm],
                        "count": len(germplasm),
                    }
                )
            except BrAPIError as e:
                result.failed.append(
                    {
                        "query": query,
                        "error": str(e),
                        "error_type": type(e).__name__,
                    }
                )
                errors_by_type[type(e).__name__] += 1

    result.errors_by_type = dict(errors_by_type)
    result.processing_time_seconds = time.time() - start_time
    return result


def compare_germplasm_across_servers(
    germplasm_name: str,
) -> Dict[str, List[Germplasm]]:
    """
    Search for germplasm across all available BrAPI servers.

    Args:
        germplasm_name: Germplasm name to search

    Returns:
        Dictionary mapping server names to found germplasm
    """
    results = {}

    for server, config in SERVER_CONFIGS.items():
        try:
            with BrAPIClient(server) as client:
                germplasm = client.list_germplasm(
                    germplasmName=germplasm_name,
                    pageSize=20,
                )
                if germplasm:
                    results[config.name] = germplasm
        except BrAPIError:
            pass

    return results


def export_phenotype_matrix(
    study_id: str,
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
) -> str:
    """
    Export phenotype data from a study as a matrix.

    Args:
        study_id: Study database ID
        server: BrAPI server

    Returns:
        TSV formatted phenotype matrix
    """
    with BrAPIClient(server) as client:
        observations = client.get_observations(
            studyDbIds=[study_id],
            pageSize=10000,
        )
        return client.export_observations_to_phenotype_matrix(observations)


def get_germplasm_pedigree_tree(
    germplasm_id: str,
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
    depth: int = 2,
) -> PedigreeTree:
    """
    Build a pedigree tree for a germplasm.

    Args:
        germplasm_id: Germplasm database ID
        server: BrAPI server
        depth: Number of generations to trace

    Returns:
        PedigreeTree with ancestry information
    """
    with BrAPIClient(server) as client:
        return client.build_pedigree_tree(germplasm_id, depth=depth)


def analyze_breeding_study(
    study_id: str,
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
) -> StudyAnalysis:
    """
    Analyze a breeding study with summary statistics.

    Args:
        study_id: Study database ID
        server: BrAPI server

    Returns:
        StudyAnalysis with study insights
    """
    with BrAPIClient(server) as client:
        return client.analyze_study(study_id)


def get_trait_statistics(
    trait_name: str,
    study_id: Optional[str] = None,
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
) -> Dict[str, Any]:
    """
    Get distribution statistics for a trait.

    Args:
        trait_name: Name of the trait
        study_id: Optional study ID filter
        server: BrAPI server

    Returns:
        Dictionary with distribution statistics
    """
    with BrAPIClient(server) as client:
        return client.get_trait_distribution(trait_name, study_id=study_id)


def find_high_performing_germplasm(
    trait_name: str,
    min_value: float,
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
    limit: int = 100,
) -> List[Dict[str, Any]]:
    """
    Find germplasm with trait values above a threshold.

    Args:
        trait_name: Name of the trait
        min_value: Minimum trait value
        server: BrAPI server
        limit: Maximum results

    Returns:
        List of germplasm with their trait values
    """
    with BrAPIClient(server) as client:
        return client.search_by_trait_value(
            trait_name,
            min_value=min_value,
            limit=limit,
        )


def get_brapi_server_statistics(
    server: BrAPIServer = BrAPIServer.CASSAVABASE,
) -> Dict[str, Any]:
    """
    Get statistics from a BrAPI server.

    Args:
        server: BrAPI server

    Returns:
        Dictionary with data statistics
    """
    with BrAPIClient(server) as client:
        return client.get_database_statistics()


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("BrAPI Client - Quick Test")
    print("=" * 70)

    # Test with CassavaBase
    print("\nTesting CassavaBase...")
    with get_cassavabase_client() as client:
        # Test server info
        print("\n1. Getting server info...")
        try:
            info = client.get_server_info()
            print(f"   Server: {info.serverName}")
            print(f"   Organization: {info.organizationName}")
            print(f"   Available calls: {len(info.calls)}")
        except BrAPIError as e:
            print(f"   Error: {e}")

        # Test germplasm listing
        print("\n2. Listing germplasm (first 5)...")
        try:
            germplasm = client.list_germplasm(pageSize=5)
            print(f"   Found {len(germplasm)} germplasm entries:")
            for g in germplasm[:5]:
                print(f"   - {g.germplasmDbId}: {g.display_name}")
        except BrAPIError as e:
            print(f"   Error: {e}")

        # Test studies listing
        print("\n3. Listing studies (first 5)...")
        try:
            studies = client.list_studies(pageSize=5)
            print(f"   Found {len(studies)} studies:")
            for s in studies[:5]:
                print(f"   - {s.studyDbId}: {s.studyName}")
        except BrAPIError as e:
            print(f"   Error: {e}")

        # Test observation variables
        print("\n4. Listing observation variables (traits, first 5)...")
        try:
            variables = client.list_observation_variables(pageSize=5)
            print(f"   Found {len(variables)} variables:")
            for v in variables[:5]:
                print(f"   - {v.observationVariableDbId}: {v.observationVariableName}")
        except BrAPIError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
