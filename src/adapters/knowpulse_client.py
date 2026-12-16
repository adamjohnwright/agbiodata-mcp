"""
KnowPulse Database REST API Client.

This module provides a production-ready client for querying KnowPulse,
a Tripal-based database for pulse crop breeding data at the University
of Saskatchewan.

KnowPulse Website: https://knowpulse.usask.ca

KnowPulse provides:
- Germplasm data (33K+ accessions)
- Genotype data (105M+ genotype calls)
- Phenotype data (400K+ observations)
- QTL/marker data for pulse crops
- Genetic maps and marker information

Species covered:
- Lentil (Lens culinaris)
- Chickpea (Cicer arietinum)
- Field Pea (Pisum sativum)
- Common Bean (Phaseolus vulgaris)
- Faba Bean (Vicia faba)

Features:
- BrAPI v2.0 endpoint support where available
- Tripal web services API support
- Germplasm search and retrieval
- Genotype data access
- Phenotype observations
- QTL/marker data access
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation:
- BrAPI endpoints: https://knowpulse.usask.ca/brapi/v2
- Tripal web services: https://knowpulse.usask.ca/web-services

Example usage:
    # Create client for KnowPulse
    client = KnowPulseClient()

    # Search for germplasm
    germplasm = client.search_germplasm(germplasmName="CDC")

    # Get phenotype observations
    observations = client.search_phenotypes(studyDbId="study123")

    # Search for markers
    markers = client.search_markers(chromosome="Lcu.2RBY.Chr1")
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


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class KnowPulseConfig:
    """Configuration for KnowPulse client."""

    base_url: str = "https://knowpulse.usask.ca"
    brapi_path: str = "/brapi/v2"
    web_services_path: str = "/web-services"
    name: str = "KnowPulse"
    rate_limit: float = 3.0  # requests per second (conservative)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes)
    timeout: int = 60  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 1.0
    api_version: str = "v2"


# Pulse crop species supported by KnowPulse
KNOWPULSE_SPECIES = {
    "lentil": "Lens culinaris",
    "chickpea": "Cicer arietinum",
    "field_pea": "Pisum sativum",
    "pea": "Pisum sativum",
    "common_bean": "Phaseolus vulgaris",
    "bean": "Phaseolus vulgaris",
    "faba_bean": "Vicia faba",
    "faba": "Vicia faba",
}

# Common crop names used in KnowPulse
KNOWPULSE_CROP_NAMES = ["lentil", "chickpea", "pea", "bean", "fababean"]

# Lentil-specific traits and categories
LENTIL_TRAITS = {
    # Yield traits
    "seed_yield": "Seed yield (kg/ha)",
    "100_seed_weight": "100 seed weight (g)",
    "harvest_index": "Harvest index",
    "biomass": "Above-ground biomass",
    # Morphological traits
    "plant_height": "Plant height (cm)",
    "pod_number": "Pods per plant",
    "seeds_per_pod": "Seeds per pod",
    "days_to_flower": "Days to 50% flowering",
    "days_to_maturity": "Days to maturity",
    "canopy_height": "Canopy height",
    # Seed quality
    "seed_size": "Seed size class",
    "seed_color": "Seed coat color",
    "cotyledon_color": "Cotyledon color",
    "seed_shape": "Seed shape",
    "iron_content": "Seed iron content",
    "zinc_content": "Seed zinc content",
    "protein_content": "Seed protein content",
    "cooking_time": "Cooking time (min)",
    # Disease resistance
    "ascochyta_resistance": "Ascochyta blight resistance",
    "anthracnose_resistance": "Anthracnose resistance",
    "fusarium_wilt_resistance": "Fusarium wilt resistance",
    "rust_resistance": "Rust resistance",
    "botrytis_resistance": "Botrytis grey mould resistance",
    "stemphylium_resistance": "Stemphylium blight resistance",
    # Stress tolerance
    "drought_tolerance": "Drought tolerance",
    "heat_tolerance": "Heat tolerance",
    "cold_tolerance": "Winter hardiness",
    "lodging_resistance": "Lodging resistance",
    # Root traits
    "root_depth": "Root depth",
    "root_biomass": "Root biomass",
    "nodule_number": "Number of nodules",
    "nitrogen_fixation": "Nitrogen fixation efficiency",
}

# Chickpea-specific traits
CHICKPEA_TRAITS = {
    # Yield traits
    "seed_yield": "Seed yield (kg/ha)",
    "100_seed_weight": "100 seed weight (g)",
    "pods_per_plant": "Number of pods per plant",
    "seeds_per_pod": "Number of seeds per pod",
    # Morphological traits
    "plant_height": "Plant height (cm)",
    "days_to_flower": "Days to 50% flowering",
    "days_to_maturity": "Days to maturity",
    "plant_type": "Plant type (desi/kabuli)",
    "growth_habit": "Growth habit (erect/semi-erect/spreading)",
    # Seed quality
    "seed_size": "Seed size (small/medium/large)",
    "seed_color": "Seed color",
    "seed_shape": "Seed shape",
    "seed_surface": "Seed surface texture",
    "protein_content": "Protein content (%)",
    "cooking_quality": "Cooking quality",
    # Disease resistance
    "ascochyta_resistance": "Ascochyta blight resistance",
    "fusarium_wilt_resistance": "Fusarium wilt resistance",
    "botrytis_resistance": "Botrytis grey mould resistance",
    "dry_root_rot_resistance": "Dry root rot resistance",
    "collar_rot_resistance": "Collar rot resistance",
    # Stress tolerance
    "drought_tolerance": "Drought tolerance",
    "heat_tolerance": "Heat tolerance",
    "cold_tolerance": "Cold tolerance",
    "salinity_tolerance": "Salinity tolerance",
    # Insect resistance
    "pod_borer_resistance": "Pod borer resistance",
    "leaf_miner_resistance": "Leaf miner resistance",
}

# Field pea-specific traits
PEA_TRAITS = {
    # Yield traits
    "seed_yield": "Seed yield (kg/ha)",
    "1000_seed_weight": "1000 seed weight (g)",
    "pods_per_plant": "Pods per plant",
    "seeds_per_pod": "Seeds per pod",
    "harvest_index": "Harvest index",
    # Morphological traits
    "plant_height": "Plant height (cm)",
    "first_pod_height": "First pod height (cm)",
    "days_to_flower": "Days to 50% flowering",
    "days_to_maturity": "Days to maturity",
    "tendril_type": "Tendril type (normal/leafless/semi-leafless)",
    "flower_color": "Flower color",
    "vine_length": "Vine length",
    # Seed quality
    "seed_color": "Seed color",
    "seed_shape": "Seed shape (round/wrinkled)",
    "seed_dimpling": "Seed dimpling",
    "protein_content": "Protein content (%)",
    "starch_content": "Starch content (%)",
    # Disease resistance
    "powdery_mildew_resistance": "Powdery mildew resistance",
    "ascochyta_resistance": "Ascochyta complex resistance",
    "fusarium_root_rot_resistance": "Fusarium root rot resistance",
    "aphanomyces_resistance": "Aphanomyces root rot resistance",
    "bacterial_blight_resistance": "Bacterial blight resistance",
    "pea_enation_mosaic_resistance": "Pea enation mosaic virus resistance",
    "pea_seed_borne_mosaic_resistance": "Pea seed-borne mosaic virus resistance",
    # Stress tolerance
    "lodging_resistance": "Lodging resistance",
    "drought_tolerance": "Drought tolerance",
    "frost_tolerance": "Frost tolerance",
}

# Common bean-specific traits
COMMON_BEAN_TRAITS = {
    # Yield traits
    "seed_yield": "Seed yield (kg/ha)",
    "100_seed_weight": "100 seed weight (g)",
    "pods_per_plant": "Pods per plant",
    "seeds_per_pod": "Seeds per pod",
    # Morphological traits
    "plant_height": "Plant height (cm)",
    "growth_habit": "Growth habit (I-IV)",
    "days_to_flower": "Days to flowering",
    "days_to_maturity": "Days to maturity",
    "pod_length": "Pod length (cm)",
    "pod_color": "Pod color",
    # Seed quality
    "seed_color": "Seed color",
    "seed_pattern": "Seed color pattern",
    "seed_shape": "Seed shape",
    "protein_content": "Protein content (%)",
    "iron_content": "Iron content (ppm)",
    "zinc_content": "Zinc content (ppm)",
    "cooking_time": "Cooking time (min)",
    "canning_quality": "Canning quality",
    # Disease resistance
    "anthracnose_resistance": "Anthracnose resistance",
    "angular_leaf_spot_resistance": "Angular leaf spot resistance",
    "common_bacterial_blight_resistance": "Common bacterial blight resistance",
    "halo_blight_resistance": "Halo blight resistance",
    "bean_common_mosaic_resistance": "Bean common mosaic virus resistance",
    "rust_resistance": "Rust resistance",
    "fusarium_root_rot_resistance": "Fusarium root rot resistance",
    # Stress tolerance
    "drought_tolerance": "Drought tolerance",
    "heat_tolerance": "Heat tolerance",
    "low_phosphorus_tolerance": "Low phosphorus tolerance",
    "aluminum_toxicity_tolerance": "Aluminum toxicity tolerance",
}

# Faba bean-specific traits
FABA_BEAN_TRAITS = {
    # Yield traits
    "seed_yield": "Seed yield (kg/ha)",
    "1000_seed_weight": "1000 seed weight (g)",
    "pods_per_plant": "Pods per plant",
    "seeds_per_pod": "Seeds per pod",
    "harvest_index": "Harvest index",
    # Morphological traits
    "plant_height": "Plant height (cm)",
    "days_to_flower": "Days to 50% flowering",
    "days_to_maturity": "Days to maturity",
    "flower_color": "Flower color",
    "determinate": "Determinate growth",
    "branching": "Branching pattern",
    # Seed quality
    "seed_size": "Seed size class",
    "seed_color": "Seed color",
    "hilum_color": "Hilum color",
    "protein_content": "Protein content (%)",
    "tannin_content": "Tannin content",
    "vicine_convicine": "Vicine-convicine content",
    # Disease resistance
    "chocolate_spot_resistance": "Chocolate spot resistance",
    "ascochyta_resistance": "Ascochyta blight resistance",
    "rust_resistance": "Rust resistance",
    "faba_bean_necrotic_yellows_resistance": "FBNYV resistance",
    "root_rot_resistance": "Root rot complex resistance",
    # Stress tolerance
    "frost_tolerance": "Frost tolerance",
    "drought_tolerance": "Drought tolerance",
    "waterlogging_tolerance": "Waterlogging tolerance",
    "heat_tolerance": "Heat tolerance",
    # Other
    "autofertility": "Autofertility level",
    "shattering_resistance": "Pod shattering resistance",
}

# Lentil chromosomes and linkage groups
LENTIL_CHROMOSOMES = {
    "chr1": "Lcu.2RBY.Chr1",
    "chr2": "Lcu.2RBY.Chr2",
    "chr3": "Lcu.2RBY.Chr3",
    "chr4": "Lcu.2RBY.Chr4",
    "chr5": "Lcu.2RBY.Chr5",
    "chr6": "Lcu.2RBY.Chr6",
    "chr7": "Lcu.2RBY.Chr7",
    "LG1": "Linkage Group 1",
    "LG2": "Linkage Group 2",
    "LG3": "Linkage Group 3",
    "LG4": "Linkage Group 4",
    "LG5": "Linkage Group 5",
    "LG6": "Linkage Group 6",
    "LG7": "Linkage Group 7",
}

# Pulse crop market classes
PULSE_MARKET_CLASSES = {
    "lentil": {
        "red": "Red lentils (split/whole)",
        "green": "Green lentils (Laird, Eston, etc.)",
        "french_green": "French green (Le Puy type)",
        "black": "Black lentils (Beluga)",
        "yellow": "Yellow lentils",
        "brown": "Brown lentils",
    },
    "chickpea": {
        "desi": "Small-seeded, angular, dark colored",
        "kabuli": "Large-seeded, round, cream colored",
    },
    "pea": {
        "yellow": "Yellow field peas",
        "green": "Green field peas",
        "marrowfat": "Large-seeded marrowfat peas",
        "maple": "Maple type peas",
    },
    "common_bean": {
        "navy": "Navy/white beans",
        "pinto": "Pinto beans",
        "black": "Black beans",
        "kidney": "Kidney beans (red/white)",
        "great_northern": "Great Northern beans",
        "cranberry": "Cranberry beans",
    },
}

# Breeding institutions associated with KnowPulse
PULSE_BREEDING_INSTITUTIONS = {
    "CDC": "Crop Development Centre, University of Saskatchewan",
    "AAFC": "Agriculture and Agri-Food Canada",
    "ICRISAT": "International Crops Research Institute for the Semi-Arid Tropics",
    "ICARDA": "International Center for Agricultural Research in the Dry Areas",
    "CIAT": "International Center for Tropical Agriculture",
    "WSU": "Washington State University",
    "NDSU": "North Dakota State University",
    "UMN": "University of Minnesota",
}


# =============================================================================
# Data Classes for KnowPulse Responses
# =============================================================================


@dataclass
class Germplasm:
    """
    Germplasm/accession information from KnowPulse.

    Represents cultivars, breeding lines, landraces, and other genetic stocks.
    """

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
    # Pulse-specific fields
    market_class: Optional[str] = None
    seed_color: Optional[str] = None
    growth_habit: Optional[str] = None
    maturity_group: Optional[str] = None
    # Collections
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
            "market_class": self.market_class,
            "seed_color": self.seed_color,
            "growth_habit": self.growth_habit,
            "maturity_group": self.maturity_group,
            "synonyms": self.synonyms,
            "taxonIds": self.taxonIds,
            "donors": self.donors,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def scientific_name(self) -> Optional[str]:
        """Return full scientific name."""
        if self.genus and self.species:
            name = f"{self.genus} {self.species}"
            if self.subtaxa:
                name += f" {self.subtaxa}"
            return name
        return None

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
class GenotypeCall:
    """
    Genotype call from KnowPulse.

    Represents a single genotype observation for a marker/variant.
    """

    callSetDbId: str
    callSetName: Optional[str] = None
    variantDbId: Optional[str] = None
    variantName: Optional[str] = None
    variantSetDbId: Optional[str] = None
    genotype: Optional[Dict[str, Any]] = None
    genotypeValue: Optional[str] = None
    genotypeMetadata: List[Dict[str, Any]] = field(default_factory=list)
    phaseSet: Optional[str] = None
    # Linked germplasm
    germplasmDbId: Optional[str] = None
    germplasmName: Optional[str] = None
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
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Variant:
    """
    Genetic variant from KnowPulse.

    Represents SNP, indel, or other variant types.
    """

    variantDbId: str
    variantNames: List[str] = field(default_factory=list)
    variantType: Optional[str] = None  # SNP, MNP, INDEL, etc.
    variantSetDbId: List[str] = field(default_factory=list)
    referenceName: Optional[str] = None  # chromosome
    referenceDbId: Optional[str] = None
    referenceBases: Optional[str] = None
    alternateBases: List[str] = field(default_factory=list)
    start: Optional[int] = None
    end: Optional[int] = None
    # Quality metrics
    filtersApplied: Optional[bool] = None
    filtersFailed: List[str] = field(default_factory=list)
    filtersPassed: Optional[bool] = None
    # Timestamps
    created: Optional[str] = None
    updated: Optional[str] = None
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
            "filtersApplied": self.filtersApplied,
            "filtersFailed": self.filtersFailed,
            "filtersPassed": self.filtersPassed,
            "created": self.created,
            "updated": self.updated,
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

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        if self.variantNames:
            return self.variantNames[0]
        return self.variantDbId


@dataclass
class Phenotype:
    """
    Phenotype observation from KnowPulse.

    Represents a single phenotypic measurement.
    """

    observationDbId: str
    observationUnitDbId: Optional[str] = None
    observationUnitName: Optional[str] = None
    germplasmDbId: Optional[str] = None
    germplasmName: Optional[str] = None
    studyDbId: Optional[str] = None
    studyName: Optional[str] = None
    observationVariableDbId: Optional[str] = None
    observationVariableName: Optional[str] = None
    value: Optional[str] = None
    observationTimeStamp: Optional[str] = None
    collector: Optional[str] = None
    season: Optional[Dict[str, Any]] = None
    geoCoordinates: Optional[Dict[str, Any]] = None
    # Pulse-specific fields
    trait_category: Optional[str] = None
    environment: Optional[str] = None
    replicate: Optional[str] = None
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
            "studyName": self.studyName,
            "observationVariableDbId": self.observationVariableDbId,
            "observationVariableName": self.observationVariableName,
            "value": self.value,
            "observationTimeStamp": self.observationTimeStamp,
            "collector": self.collector,
            "season": self.season,
            "geoCoordinates": self.geoCoordinates,
            "trait_category": self.trait_category,
            "environment": self.environment,
            "replicate": self.replicate,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Trait:
    """
    Trait definition from KnowPulse.

    Represents an observation variable (trait) with measurement method and scale.
    """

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
class QTL:
    """
    Quantitative Trait Locus from KnowPulse.

    Represents QTL records associated with pulse crop traits.
    """

    qtl_id: str
    name: str
    trait: Optional[str] = None
    trait_category: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    # Map position
    map_name: Optional[str] = None
    position_start: Optional[float] = None  # cM
    position_end: Optional[float] = None  # cM
    position_peak: Optional[float] = None  # cM
    # Statistics
    lod_score: Optional[float] = None
    r_squared: Optional[float] = None
    additive_effect: Optional[float] = None
    # Flanking markers
    marker_left: Optional[str] = None
    marker_right: Optional[str] = None
    marker_peak: Optional[str] = None
    # Population
    mapping_population: Optional[str] = None
    population_type: Optional[str] = None  # RIL, F2, etc.
    population_size: Optional[int] = None
    # Associated data
    associated_genes: List[str] = field(default_factory=list)
    references: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "trait": self.trait,
            "trait_category": self.trait_category,
            "species": self.species,
            "chromosome": self.chromosome,
            "map_name": self.map_name,
            "position_start": self.position_start,
            "position_end": self.position_end,
            "position_peak": self.position_peak,
            "lod_score": self.lod_score,
            "r_squared": self.r_squared,
            "additive_effect": self.additive_effect,
            "marker_left": self.marker_left,
            "marker_right": self.marker_right,
            "marker_peak": self.marker_peak,
            "mapping_population": self.mapping_population,
            "population_type": self.population_type,
            "population_size": self.population_size,
            "associated_genes": self.associated_genes,
            "references": self.references,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def interval(self) -> Optional[str]:
        """Return formatted map interval."""
        if self.position_start is not None and self.position_end is not None:
            return f"{self.position_start:.2f}-{self.position_end:.2f} cM"
        elif self.position_peak is not None:
            return f"{self.position_peak:.2f} cM"
        return None


@dataclass
class Marker:
    """
    Genetic marker from KnowPulse.

    Represents SSR, SNP, and other marker types used in pulse breeding.
    """

    markerDbId: str
    markerName: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    markerType: Optional[str] = None  # SNP, SSR, etc.
    species: Optional[str] = None
    # Position information
    referenceName: Optional[str] = None  # chromosome
    position: Optional[int] = None  # physical position
    linkageGroupName: Optional[str] = None
    geneticPosition: Optional[float] = None  # cM
    # Map associations
    mapDbId: Optional[str] = None
    mapName: Optional[str] = None
    # Primer information (for SSR)
    primer_forward: Optional[str] = None
    primer_reverse: Optional[str] = None
    product_size: Optional[str] = None
    # Associated data
    associated_qtls: List[str] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "markerDbId": self.markerDbId,
            "markerName": self.markerName,
            "synonyms": self.synonyms,
            "markerType": self.markerType,
            "species": self.species,
            "referenceName": self.referenceName,
            "position": self.position,
            "linkageGroupName": self.linkageGroupName,
            "geneticPosition": self.geneticPosition,
            "mapDbId": self.mapDbId,
            "mapName": self.mapName,
            "primer_forward": self.primer_forward,
            "primer_reverse": self.primer_reverse,
            "product_size": self.product_size,
            "associated_qtls": self.associated_qtls,
            "associated_genes": self.associated_genes,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.markerName or self.markerDbId


@dataclass
class Study:
    """
    Study/trial information from KnowPulse.

    Represents a phenotyping experiment or breeding trial.
    """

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
class GeneticMap:
    """
    Genetic map information from KnowPulse.

    Represents published genetic linkage maps for pulse crops.
    """

    mapDbId: str
    mapName: Optional[str] = None
    species: Optional[str] = None
    mapType: Optional[str] = None  # genetic, physical, consensus
    mapPUI: Optional[str] = None
    population: Optional[str] = None
    populationType: Optional[str] = None
    populationSize: Optional[int] = None
    markerCount: Optional[int] = None
    linkageGroupCount: Optional[int] = None
    totalLength: Optional[float] = None  # cM
    publishedDate: Optional[str] = None
    references: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "mapDbId": self.mapDbId,
            "mapName": self.mapName,
            "species": self.species,
            "mapType": self.mapType,
            "mapPUI": self.mapPUI,
            "population": self.population,
            "populationType": self.populationType,
            "populationSize": self.populationSize,
            "markerCount": self.markerCount,
            "linkageGroupCount": self.linkageGroupCount,
            "totalLength": self.totalLength,
            "publishedDate": self.publishedDate,
            "references": self.references,
            "additionalInfo": self.additionalInfo,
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
class GermplasmProfile:
    """Comprehensive profile of a germplasm accession."""

    germplasm: Germplasm
    phenotypes: List[Phenotype]
    genotype_summary: Dict[str, Any]
    qtl_associations: List[QTL]
    marker_associations: List[Marker]
    trait_summary: Dict[str, Any]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm": self.germplasm.to_dict(),
            "phenotypes": [p.to_dict() for p in self.phenotypes],
            "genotype_summary": self.genotype_summary,
            "qtl_associations": [q.to_dict() for q in self.qtl_associations],
            "marker_associations": [m.to_dict() for m in self.marker_associations],
            "trait_summary": self.trait_summary,
        }


@dataclass
class StudyAnalysis:
    """Analysis results for a study."""

    study: Study
    germplasm_count: int
    trait_count: int
    observation_count: int
    traits_measured: List[str]
    germplasm_list: List[str]
    phenotype_summary: Dict[str, Dict[str, Any]]
    location_info: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "study": self.study.to_dict(),
            "germplasm_count": self.germplasm_count,
            "trait_count": self.trait_count,
            "observation_count": self.observation_count,
            "traits_measured": self.traits_measured,
            "germplasm_list": self.germplasm_list,
            "phenotype_summary": self.phenotype_summary,
            "location_info": self.location_info,
        }


@dataclass
class TraitCorrelation:
    """Correlation between two traits."""

    trait1_id: str
    trait1_name: str
    trait2_id: str
    trait2_name: str
    correlation_coefficient: float
    p_value: Optional[float] = None
    sample_size: int = 0
    germplasm_ids: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait1_id": self.trait1_id,
            "trait1_name": self.trait1_name,
            "trait2_id": self.trait2_id,
            "trait2_name": self.trait2_name,
            "correlation_coefficient": self.correlation_coefficient,
            "p_value": self.p_value,
            "sample_size": self.sample_size,
            "germplasm_ids": self.germplasm_ids,
        }


@dataclass
class QTLCluster:
    """Cluster of related QTLs."""

    cluster_id: str
    chromosome: str
    position_start: float
    position_end: float
    qtls: List[QTL]
    traits: List[str]
    overlapping_markers: List[str]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "cluster_id": self.cluster_id,
            "chromosome": self.chromosome,
            "position_start": self.position_start,
            "position_end": self.position_end,
            "qtls": [q.to_dict() for q in self.qtls],
            "traits": self.traits,
            "overlapping_markers": self.overlapping_markers,
        }


@dataclass
class MarkerDensityReport:
    """Marker density analysis for a genetic map."""

    map_id: str
    map_name: str
    total_markers: int
    total_length_cm: float
    average_density: float
    by_chromosome: Dict[str, Dict[str, Any]]
    gaps: List[Dict[str, Any]]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "map_id": self.map_id,
            "map_name": self.map_name,
            "total_markers": self.total_markers,
            "total_length_cm": self.total_length_cm,
            "average_density": self.average_density,
            "by_chromosome": self.by_chromosome,
            "gaps": self.gaps,
        }


@dataclass
class CrossReference:
    """Cross-reference to external database."""

    source_id: str
    source_db: str
    target_id: str
    target_db: str
    relationship: str
    confidence: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_id": self.source_id,
            "source_db": self.source_db,
            "target_id": self.target_id,
            "target_db": self.target_db,
            "relationship": self.relationship,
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

    def __init__(self, ttl: int = 600):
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


class KnowPulseError(Exception):
    """Base exception for KnowPulse client errors."""

    pass


class KnowPulseConnectionError(KnowPulseError):
    """Connection error to KnowPulse server."""

    pass


class KnowPulseAuthenticationError(KnowPulseError):
    """Authentication error with KnowPulse server."""

    pass


class KnowPulseNotFoundError(KnowPulseError):
    """Resource not found error."""

    pass


class KnowPulseValidationError(KnowPulseError):
    """Request validation error."""

    pass


class KnowPulseRateLimitError(KnowPulseError):
    """Rate limit exceeded error."""

    pass


class KnowPulseServerError(KnowPulseError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class KnowPulseUnavailableError(KnowPulseError):
    """KnowPulse service is currently unavailable."""

    pass


# =============================================================================
# KnowPulse Client
# =============================================================================


class KnowPulseClient:
    """
    KnowPulse Database REST API client.

    Provides access to pulse crop breeding data through BrAPI and
    Tripal web services endpoints.

    Features:
    - Germplasm search and retrieval
    - Genotype data access
    - Phenotype observations
    - QTL/marker data
    - Rate limiting (configurable)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client
        client = KnowPulseClient()

        # Search for germplasm
        germplasm = client.search_germplasm(germplasmName="CDC Redberry")

        # Get genotype calls
        genotypes = client.get_genotype_calls(germplasmDbId="12345")

        # Search phenotypes
        phenotypes = client.search_phenotypes(trait="seed_weight")

        # Search markers
        markers = client.search_markers(chromosome="Lcu.2RBY.Chr1")
    """

    def __init__(
        self,
        config: Optional[KnowPulseConfig] = None,
        base_url: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize KnowPulse client.

        Args:
            config: Optional custom configuration
            base_url: Optional base URL override
            enable_cache: Whether to enable response caching
        """
        self.config = config or KnowPulseConfig()

        # Override base_url if provided
        if base_url:
            self.config = KnowPulseConfig(
                base_url=base_url,
                brapi_path=self.config.brapi_path,
                web_services_path=self.config.web_services_path,
                name=self.config.name,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
            )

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
                "User-Agent": "AgBioData-MCP-KnowPulseClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(
            f"Initialized KnowPulse client for {self.config.name} at {self.config.base_url}"
        )

    def _build_brapi_url(self, endpoint: str) -> str:
        """Build full URL for BrAPI endpoint."""
        base = self.config.base_url.rstrip("/")
        brapi_path = self.config.brapi_path.strip("/")
        endpoint = endpoint.lstrip("/")
        return f"{base}/{brapi_path}/{endpoint}"

    def _build_ws_url(self, endpoint: str) -> str:
        """Build full URL for Tripal web services endpoint."""
        base = self.config.base_url.rstrip("/")
        ws_path = self.config.web_services_path.strip("/")
        endpoint = endpoint.lstrip("/")
        return f"{base}/{ws_path}/{endpoint}"

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
        use_brapi: bool = True,
    ) -> Dict[str, Any]:
        """
        Make an HTTP request to the KnowPulse server.

        Args:
            endpoint: API endpoint
            method: HTTP method (GET, POST, PUT, DELETE)
            params: Query parameters
            data: Request body for POST/PUT requests
            use_cache: Whether to use caching for this request
            use_brapi: Whether to use BrAPI path (True) or web services path (False)

        Returns:
            Parsed JSON response

        Raises:
            KnowPulseConnectionError: On connection failure
            KnowPulseAuthenticationError: On authentication failure
            KnowPulseNotFoundError: When resource not found
            KnowPulseRateLimitError: When rate limited
            KnowPulseServerError: On server error
        """
        # Build URL
        if use_brapi:
            url = self._build_brapi_url(endpoint)
        else:
            url = self._build_ws_url(endpoint)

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
            logger.debug(f"KnowPulse request: {method} {url}")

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
                raise KnowPulseAuthenticationError("Authentication failed. Check your credentials.")
            elif response.status_code == 403:
                raise KnowPulseAuthenticationError("Access forbidden. Insufficient permissions.")
            elif response.status_code == 404:
                raise KnowPulseNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise KnowPulseRateLimitError(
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
                raise KnowPulseValidationError(f"Validation error: {error_msg}")
            elif response.status_code == 503:
                raise KnowPulseUnavailableError(
                    "KnowPulse is currently unavailable. The service may be undergoing maintenance."
                )

            response.raise_for_status()

            # Parse JSON response
            try:
                result = response.json()
            except json.JSONDecodeError:
                result = {"raw_response": response.text}

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise KnowPulseConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise KnowPulseConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise KnowPulseServerError(f"HTTP error: {e}", status_code=status_code)

    def _extract_data(self, response: Dict[str, Any]) -> List[Dict[str, Any]]:
        """Extract data array from BrAPI response."""
        result = response.get("result", {})
        if isinstance(result, dict):
            return result.get("data", [])
        return []

    def _extract_single(self, response: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        """Extract single item from BrAPI response."""
        return response.get("result")

    def _get_pagination(self, response: Dict[str, Any]) -> Dict[str, Any]:
        """Extract pagination info from BrAPI response."""
        metadata = response.get("metadata", {})
        pagination = metadata.get("pagination", {})
        return {
            "currentPage": pagination.get("currentPage", 0),
            "pageSize": pagination.get("pageSize", 1000),
            "totalCount": pagination.get("totalCount", 0),
            "totalPages": pagination.get("totalPages", 1),
        }

    # =========================================================================
    # Server Information
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the KnowPulse server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            self._make_request("serverinfo", use_cache=False)
            return True
        except KnowPulseError:
            # Try web services endpoint as fallback
            try:
                self._make_request("content", use_brapi=False, use_cache=False)
                return True
            except KnowPulseError:
                return False

    def get_server_info(self) -> Dict[str, Any]:
        """
        Get BrAPI server information.

        Returns:
            Server info dictionary
        """
        response = self._make_request("serverinfo")
        return self._extract_single(response) or {}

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
            KnowPulseNotFoundError: If germplasm not found
        """
        response = self._make_request(f"germplasm/{germplasmDbId}")
        result = self._extract_single(response)

        if not result:
            raise KnowPulseNotFoundError(f"Germplasm not found: {germplasmDbId}")

        return self._parse_germplasm(result)

    def search_germplasm(
        self,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        germplasmPUIs: Optional[List[str]] = None,
        accessionNumbers: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        genus: Optional[str] = None,
        species: Optional[str] = None,
        programDbIds: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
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
            commonCropNames: List of common crop names (lentil, chickpea, etc.)
            genus: Genus name
            species: Species name
            programDbIds: List of breeding program IDs
            studyDbIds: List of study IDs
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
        if genus:
            search_body["genus"] = [genus]
        if species:
            search_body["species"] = [species]
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            # Use POST search endpoint
            response = self._make_request(
                "search/germplasm",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_germplasm(item) for item in data]
        except KnowPulseNotFoundError:
            # Fall back to GET endpoint
            return self.list_germplasm(
                commonCropName=commonCropNames[0] if commonCropNames else None,
                germplasmName=germplasmNames[0] if germplasmNames else None,
                page=page,
                pageSize=pageSize,
            )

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
            commonCropName: Filter by crop name (lentil, chickpea, etc.)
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

        try:
            response = self._make_request("germplasm", params=params)
            data = self._extract_data(response)
            return [self._parse_germplasm(item) for item in data]
        except KnowPulseNotFoundError:
            return []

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

    def _parse_germplasm(self, data: Dict[str, Any]) -> Germplasm:
        """Parse germplasm data into Germplasm object."""
        additional_info = data.get("additionalInfo", {})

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
            market_class=additional_info.get("market_class"),
            seed_color=additional_info.get("seed_color"),
            growth_habit=additional_info.get("growth_habit"),
            maturity_group=additional_info.get("maturity_group"),
            synonyms=data.get("synonyms", []),
            taxonIds=data.get("taxonIds", []),
            donors=data.get("donors", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=additional_info,
        )

    # =========================================================================
    # Genotype Endpoints
    # =========================================================================

    def get_genotype_calls(
        self,
        callSetDbId: Optional[str] = None,
        variantDbId: Optional[str] = None,
        variantSetDbId: Optional[str] = None,
        germplasmDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[GenotypeCall]:
        """
        Get genotype calls.

        Args:
            callSetDbId: Filter by call set ID
            variantDbId: Filter by variant ID
            variantSetDbId: Filter by variant set ID
            germplasmDbId: Filter by germplasm ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of GenotypeCall objects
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

            calls = [self._parse_genotype_call(item) for item in data]

            # Filter by germplasm if specified
            if germplasmDbId:
                calls = [c for c in calls if c.germplasmDbId == germplasmDbId]

            return calls
        except KnowPulseNotFoundError:
            return []

    def search_genotype_calls(
        self,
        callSetDbIds: Optional[List[str]] = None,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        expandHomozygotes: Optional[bool] = None,
        sepPhased: Optional[str] = None,
        sepUnphased: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[GenotypeCall]:
        """
        Search genotype calls.

        Args:
            callSetDbIds: List of call set IDs
            variantDbIds: List of variant IDs
            variantSetDbIds: List of variant set IDs
            germplasmDbIds: List of germplasm IDs
            expandHomozygotes: Whether to expand homozygotes
            sepPhased: Separator for phased genotypes
            sepUnphased: Separator for unphased genotypes
            page: Page number
            pageSize: Results per page

        Returns:
            List of GenotypeCall objects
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
            calls = [self._parse_genotype_call(item) for item in data]

            # Filter by germplasm if specified
            if germplasmDbIds:
                calls = [c for c in calls if c.germplasmDbId in germplasmDbIds]

            return calls
        except KnowPulseNotFoundError:
            return []

    def get_variant(self, variantDbId: str) -> Variant:
        """
        Get variant details by ID.

        Args:
            variantDbId: Variant database ID

        Returns:
            Variant object

        Raises:
            KnowPulseNotFoundError: If variant not found
        """
        response = self._make_request(f"variants/{variantDbId}")
        result = self._extract_single(response)

        if not result:
            raise KnowPulseNotFoundError(f"Variant not found: {variantDbId}")

        return self._parse_variant(result)

    def search_variants(
        self,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        referenceDbIds: Optional[List[str]] = None,
        referenceNames: Optional[List[str]] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        variantType: Optional[str] = None,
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
            variantType: Variant type (SNP, INDEL, etc.)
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
        if variantType:
            search_body["variantType"] = variantType

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/variants",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_variant(item) for item in data]
        except KnowPulseNotFoundError:
            return []

    def _parse_genotype_call(self, data: Dict[str, Any]) -> GenotypeCall:
        """Parse genotype call data into GenotypeCall object."""
        return GenotypeCall(
            callSetDbId=data.get("callSetDbId", ""),
            callSetName=data.get("callSetName"),
            variantDbId=data.get("variantDbId"),
            variantName=data.get("variantName"),
            variantSetDbId=data.get("variantSetDbId"),
            genotype=data.get("genotype"),
            genotypeValue=data.get("genotypeValue"),
            genotypeMetadata=data.get("genotypeMetadata", []),
            phaseSet=data.get("phaseSet"),
            germplasmDbId=data.get("germplasmDbId"),
            germplasmName=data.get("germplasmName"),
            additionalInfo=data.get("additionalInfo", {}),
        )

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
            filtersApplied=data.get("filtersApplied"),
            filtersFailed=data.get("filtersFailed", []),
            filtersPassed=data.get("filtersPassed"),
            created=data.get("created"),
            updated=data.get("updated"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Phenotype Endpoints
    # =========================================================================

    def search_phenotypes(
        self,
        observationDbIds: Optional[List[str]] = None,
        observationUnitDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        observationVariableDbIds: Optional[List[str]] = None,
        observationVariableNames: Optional[List[str]] = None,
        trait: Optional[str] = None,
        observationTimeStampRangeStart: Optional[str] = None,
        observationTimeStampRangeEnd: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Phenotype]:
        """
        Search phenotype observations.

        Args:
            observationDbIds: List of observation IDs
            observationUnitDbIds: List of observation unit IDs
            germplasmDbIds: List of germplasm IDs
            germplasmNames: List of germplasm names
            studyDbIds: List of study IDs
            studyNames: List of study names
            trialDbIds: List of trial IDs
            programDbIds: List of program IDs
            seasonDbIds: List of season IDs
            observationVariableDbIds: List of variable IDs
            observationVariableNames: List of variable names
            trait: Trait name (convenience parameter)
            observationTimeStampRangeStart: Start of time range
            observationTimeStampRangeEnd: End of time range
            page: Page number
            pageSize: Results per page

        Returns:
            List of Phenotype objects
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
        if trait:
            # Add trait as variable name if not already specified
            if not observationVariableNames:
                search_body["observationVariableNames"] = [trait]
        if observationTimeStampRangeStart:
            search_body["observationTimeStampRangeStart"] = observationTimeStampRangeStart
        if observationTimeStampRangeEnd:
            search_body["observationTimeStampRangeEnd"] = observationTimeStampRangeEnd

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/observations",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_phenotype(item) for item in data]
        except KnowPulseNotFoundError:
            # Fall back to GET endpoint
            return self.list_phenotypes(
                germplasmDbId=germplasmDbIds[0] if germplasmDbIds else None,
                studyDbId=studyDbIds[0] if studyDbIds else None,
                page=page,
                pageSize=pageSize,
            )

    def list_phenotypes(
        self,
        observationUnitDbId: Optional[str] = None,
        germplasmDbId: Optional[str] = None,
        studyDbId: Optional[str] = None,
        observationVariableDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Phenotype]:
        """
        List phenotype observations with optional filters.

        Args:
            observationUnitDbId: Filter by observation unit ID
            germplasmDbId: Filter by germplasm ID
            studyDbId: Filter by study ID
            observationVariableDbId: Filter by observation variable ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of Phenotype objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if observationUnitDbId:
            params["observationUnitDbId"] = observationUnitDbId
        if germplasmDbId:
            params["germplasmDbId"] = germplasmDbId
        if studyDbId:
            params["studyDbId"] = studyDbId
        if observationVariableDbId:
            params["observationVariableDbId"] = observationVariableDbId

        try:
            response = self._make_request("observations", params=params)
            data = self._extract_data(response)
            return [self._parse_phenotype(item) for item in data]
        except KnowPulseNotFoundError:
            return []

    def get_phenotype(self, observationDbId: str) -> Phenotype:
        """
        Get phenotype observation by ID.

        Args:
            observationDbId: Observation database ID

        Returns:
            Phenotype object

        Raises:
            KnowPulseNotFoundError: If observation not found
        """
        response = self._make_request(f"observations/{observationDbId}")
        result = self._extract_single(response)

        if not result:
            raise KnowPulseNotFoundError(f"Observation not found: {observationDbId}")

        return self._parse_phenotype(result)

    def get_traits(
        self,
        observationVariableDbId: Optional[str] = None,
        observationVariableName: Optional[str] = None,
        traitClass: Optional[str] = None,
        studyDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Trait]:
        """
        Get observation variables (traits).

        Args:
            observationVariableDbId: Filter by variable ID
            observationVariableName: Filter by variable name
            traitClass: Filter by trait class
            studyDbId: Filter by study ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of Trait objects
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

        try:
            response = self._make_request("variables", params=params)
            data = self._extract_data(response)
            return [self._parse_trait(item) for item in data]
        except KnowPulseNotFoundError:
            return []

    def _parse_phenotype(self, data: Dict[str, Any]) -> Phenotype:
        """Parse phenotype data into Phenotype object."""
        additional_info = data.get("additionalInfo", {})

        return Phenotype(
            observationDbId=data.get("observationDbId", ""),
            observationUnitDbId=data.get("observationUnitDbId"),
            observationUnitName=data.get("observationUnitName"),
            germplasmDbId=data.get("germplasmDbId"),
            germplasmName=data.get("germplasmName"),
            studyDbId=data.get("studyDbId"),
            studyName=data.get("studyName"),
            observationVariableDbId=data.get("observationVariableDbId"),
            observationVariableName=data.get("observationVariableName"),
            value=data.get("value"),
            observationTimeStamp=data.get("observationTimeStamp"),
            collector=data.get("collector"),
            season=data.get("season"),
            geoCoordinates=data.get("geoCoordinates"),
            trait_category=additional_info.get("trait_category"),
            environment=additional_info.get("environment"),
            replicate=additional_info.get("replicate"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=additional_info,
        )

    def _parse_trait(self, data: Dict[str, Any]) -> Trait:
        """Parse trait data into Trait object."""
        return Trait(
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
    # Marker/QTL Endpoints
    # =========================================================================

    def search_markers(
        self,
        markerDbIds: Optional[List[str]] = None,
        markerNames: Optional[List[str]] = None,
        markerType: Optional[str] = None,
        chromosome: Optional[str] = None,
        linkageGroupName: Optional[str] = None,
        mapDbId: Optional[str] = None,
        minPosition: Optional[float] = None,
        maxPosition: Optional[float] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Marker]:
        """
        Search for genetic markers.

        Args:
            markerDbIds: List of marker IDs
            markerNames: List of marker names
            markerType: Marker type (SNP, SSR, etc.)
            chromosome: Chromosome name
            linkageGroupName: Linkage group name
            mapDbId: Genetic map ID
            minPosition: Minimum position
            maxPosition: Maximum position
            page: Page number
            pageSize: Results per page

        Returns:
            List of Marker objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if mapDbId:
            params["mapDbId"] = mapDbId
        if linkageGroupName:
            params["linkageGroupName"] = linkageGroupName
        if minPosition is not None:
            params["minPosition"] = minPosition
        if maxPosition is not None:
            params["maxPosition"] = maxPosition

        # Try BrAPI markerpositions endpoint
        try:
            response = self._make_request("markerpositions", params=params)
            data = self._extract_data(response)
            markers = [self._parse_marker_position(item) for item in data]

            # Apply additional filters
            if markerDbIds:
                markers = [m for m in markers if m.markerDbId in markerDbIds]
            if markerNames:
                markers = [m for m in markers if m.markerName in markerNames]
            if markerType:
                markers = [m for m in markers if m.markerType == markerType]
            if chromosome:
                markers = [m for m in markers if m.referenceName == chromosome]

            return markers
        except KnowPulseNotFoundError:
            pass

        # Try Tripal web services as fallback
        try:
            ws_params = {
                "page": page,
                "limit": pageSize,
            }
            if markerNames:
                ws_params["name"] = markerNames[0]
            if chromosome:
                ws_params["chromosome"] = chromosome
            if markerType:
                ws_params["type"] = markerType

            response = self._make_request("content/marker", params=ws_params, use_brapi=False)
            return self._parse_marker_list_ws(response)
        except KnowPulseNotFoundError:
            return []

    def get_marker(self, markerDbId: str) -> Marker:
        """
        Get marker details by ID.

        Args:
            markerDbId: Marker database ID

        Returns:
            Marker object

        Raises:
            KnowPulseNotFoundError: If marker not found
        """
        # Try BrAPI endpoint
        try:
            response = self._make_request(f"markers/{markerDbId}")
            result = self._extract_single(response)
            if result:
                return self._parse_marker_position(result)
        except KnowPulseNotFoundError:
            pass

        # Try Tripal web services
        try:
            response = self._make_request(f"content/marker/{markerDbId}", use_brapi=False)
            markers = self._parse_marker_list_ws(response)
            if markers:
                return markers[0]
        except KnowPulseNotFoundError:
            pass

        raise KnowPulseNotFoundError(f"Marker not found: {markerDbId}")

    def search_qtls(
        self,
        qtl_name: Optional[str] = None,
        trait: Optional[str] = None,
        trait_category: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
        mapping_population: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[QTL]:
        """
        Search for QTLs.

        Note: QTL data may be accessed through Tripal web services
        rather than BrAPI endpoints.

        Args:
            qtl_name: QTL name pattern
            trait: Trait name
            trait_category: Trait category
            chromosome: Chromosome location
            species: Species name
            mapping_population: Mapping population name
            page: Page number
            pageSize: Results per page

        Returns:
            List of QTL objects
        """
        params = {
            "page": page,
            "limit": pageSize,
        }
        if qtl_name:
            params["name"] = qtl_name
        if trait:
            params["trait"] = trait
        if trait_category:
            params["trait_category"] = trait_category
        if chromosome:
            params["chromosome"] = chromosome
        if species:
            species_normalized = KNOWPULSE_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if mapping_population:
            params["mapping_population"] = mapping_population

        try:
            response = self._make_request("content/qtl", params=params, use_brapi=False)
            return self._parse_qtl_list(response)
        except KnowPulseNotFoundError:
            return []

    def get_qtl(self, qtl_id: str) -> QTL:
        """
        Get QTL details by ID.

        Args:
            qtl_id: QTL ID

        Returns:
            QTL object

        Raises:
            KnowPulseNotFoundError: If QTL not found
        """
        try:
            response = self._make_request(f"content/qtl/{qtl_id}", use_brapi=False)
            qtls = self._parse_qtl_list(response)
            if qtls:
                return qtls[0]
        except KnowPulseNotFoundError:
            pass

        # Try search as fallback
        qtls = self.search_qtls(qtl_name=qtl_id, pageSize=1)
        if qtls:
            return qtls[0]

        raise KnowPulseNotFoundError(f"QTL not found: {qtl_id}")

    def get_genetic_maps(
        self,
        species: Optional[str] = None,
        mapType: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[GeneticMap]:
        """
        Get genetic maps.

        Args:
            species: Filter by species
            mapType: Filter by map type (genetic, physical, consensus)
            page: Page number
            pageSize: Results per page

        Returns:
            List of GeneticMap objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if species:
            species_normalized = KNOWPULSE_SPECIES.get(species.lower(), species)
            params["species"] = species_normalized
        if mapType:
            params["mapType"] = mapType

        try:
            response = self._make_request("maps", params=params)
            data = self._extract_data(response)
            return [self._parse_genetic_map(item) for item in data]
        except KnowPulseNotFoundError:
            return []

    def _parse_marker_position(self, data: Dict[str, Any]) -> Marker:
        """Parse marker position data into Marker object."""
        return Marker(
            markerDbId=data.get("markerDbId", data.get("markerPositionDbId", "")),
            markerName=data.get("markerName"),
            synonyms=data.get("synonyms", []),
            markerType=data.get("markerType", data.get("type")),
            species=data.get("species"),
            referenceName=data.get("referenceName", data.get("chromosome")),
            position=data.get("position"),
            linkageGroupName=data.get("linkageGroupName"),
            geneticPosition=data.get("geneticPosition", data.get("position")),
            mapDbId=data.get("mapDbId"),
            mapName=data.get("mapName"),
            primer_forward=data.get("primer_forward"),
            primer_reverse=data.get("primer_reverse"),
            product_size=data.get("product_size"),
            associated_qtls=data.get("associated_qtls", []),
            associated_genes=data.get("associated_genes", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    def _parse_marker_list_ws(self, response: Any) -> List[Marker]:
        """Parse marker list from Tripal web services response."""
        markers = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    markers.append(self._parse_marker_ws(item))
            elif members:
                markers.append(self._parse_marker_ws(members))
        elif isinstance(response, list):
            for item in response:
                markers.append(self._parse_marker_ws(item))

        return markers

    def _parse_marker_ws(self, data: Any) -> Marker:
        """Parse marker data from Tripal web services."""
        if not isinstance(data, dict):
            return Marker(
                markerDbId=str(data),
                markerName=str(data),
            )

        return Marker(
            markerDbId=str(data.get("marker_id", data.get("@id", data.get("id", "")))),
            markerName=data.get("name", data.get("marker_name")),
            synonyms=data.get("synonyms", data.get("aliases", [])),
            markerType=data.get("marker_type", data.get("type")),
            species=data.get("species", data.get("organism")),
            referenceName=data.get("chromosome", data.get("reference")),
            position=data.get("position", data.get("physical_position")),
            linkageGroupName=data.get("linkage_group"),
            geneticPosition=data.get("genetic_position", data.get("cm_position")),
            mapDbId=data.get("map_id"),
            mapName=data.get("map_name"),
            primer_forward=data.get("primer_forward", data.get("forward_primer")),
            primer_reverse=data.get("primer_reverse", data.get("reverse_primer")),
            product_size=data.get("product_size"),
            associated_qtls=data.get("associated_qtls", data.get("qtls", [])),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            externalReferences=data.get("cross_references", data.get("dbxrefs", [])),
            additionalInfo=data.get("properties", {}),
        )

    def _parse_qtl_list(self, response: Any) -> List[QTL]:
        """Parse QTL list response."""
        qtls = []

        if isinstance(response, dict):
            members = response.get("member", response.get("data", response.get("results", [])))
            if isinstance(members, list):
                for item in members:
                    qtls.append(self._parse_qtl(item))
            elif members:
                qtls.append(self._parse_qtl(members))
        elif isinstance(response, list):
            for item in response:
                qtls.append(self._parse_qtl(item))

        return qtls

    def _parse_qtl(self, data: Any) -> QTL:
        """Parse QTL data into QTL object."""
        if not isinstance(data, dict):
            return QTL(
                qtl_id=str(data),
                name=str(data),
            )

        # Parse position values
        pos_start = data.get("position_start", data.get("start_position"))
        pos_end = data.get("position_end", data.get("end_position"))
        pos_peak = data.get("position_peak", data.get("peak_position"))

        # Try to convert to float
        for pos_val in [pos_start, pos_end, pos_peak]:
            if pos_val is not None:
                try:
                    pos_val = float(pos_val)
                except (ValueError, TypeError):
                    pos_val = None

        return QTL(
            qtl_id=str(data.get("qtl_id", data.get("@id", data.get("id", "")))),
            name=data.get("name", data.get("qtl_name", "")),
            trait=data.get("trait", data.get("trait_name")),
            trait_category=data.get("trait_category", data.get("category")),
            species=data.get("species", data.get("organism")),
            chromosome=data.get("chromosome", data.get("chr")),
            map_name=data.get("map_name", data.get("map")),
            position_start=pos_start,
            position_end=pos_end,
            position_peak=pos_peak,
            lod_score=data.get("lod_score", data.get("lod")),
            r_squared=data.get("r_squared", data.get("r2")),
            additive_effect=data.get("additive_effect"),
            marker_left=data.get("marker_left", data.get("left_marker")),
            marker_right=data.get("marker_right", data.get("right_marker")),
            marker_peak=data.get("marker_peak", data.get("peak_marker")),
            mapping_population=data.get("mapping_population", data.get("population")),
            population_type=data.get("population_type"),
            population_size=data.get("population_size"),
            associated_genes=data.get("associated_genes", data.get("genes", [])),
            references=data.get("references", data.get("publications", [])),
            additionalInfo=data.get("properties", data.get("additionalInfo", {})),
        )

    def _parse_genetic_map(self, data: Dict[str, Any]) -> GeneticMap:
        """Parse genetic map data into GeneticMap object."""
        return GeneticMap(
            mapDbId=data.get("mapDbId", ""),
            mapName=data.get("mapName"),
            species=data.get("species", data.get("commonCropName")),
            mapType=data.get("type"),
            mapPUI=data.get("mapPUI"),
            population=data.get("population"),
            populationType=data.get("populationType"),
            populationSize=data.get("populationSize"),
            markerCount=data.get("markerCount"),
            linkageGroupCount=data.get("linkageGroupCount"),
            totalLength=data.get("totalLength"),
            publishedDate=data.get("publishedDate"),
            references=data.get("references", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Study Endpoints
    # =========================================================================

    def search_studies(
        self,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        locationDbIds: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        active: Optional[bool] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        Search for studies/trials.

        Args:
            studyDbIds: List of study IDs
            studyNames: List of study names
            commonCropNames: List of crop names
            programDbIds: List of program IDs
            trialDbIds: List of trial IDs
            locationDbIds: List of location IDs
            seasonDbIds: List of season IDs
            active: Filter by active status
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
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if locationDbIds:
            search_body["locationDbIds"] = locationDbIds
        if seasonDbIds:
            search_body["seasonDbIds"] = seasonDbIds
        if active is not None:
            search_body["active"] = active

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/studies",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_study(item) for item in data]
        except KnowPulseNotFoundError:
            return self.list_studies(
                commonCropName=commonCropNames[0] if commonCropNames else None,
                page=page,
                pageSize=pageSize,
            )

    def list_studies(
        self,
        commonCropName: Optional[str] = None,
        studyType: Optional[str] = None,
        programDbId: Optional[str] = None,
        trialDbId: Optional[str] = None,
        active: Optional[bool] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        List studies with optional filters.

        Args:
            commonCropName: Filter by crop name
            studyType: Filter by study type
            programDbId: Filter by program ID
            trialDbId: Filter by trial ID
            active: Filter by active status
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
        if trialDbId:
            params["trialDbId"] = trialDbId
        if active is not None:
            params["active"] = str(active).lower()

        try:
            response = self._make_request("studies", params=params)
            data = self._extract_data(response)
            return [self._parse_study(item) for item in data]
        except KnowPulseNotFoundError:
            return []

    def get_study(self, studyDbId: str) -> Study:
        """
        Get study details by ID.

        Args:
            studyDbId: Study database ID

        Returns:
            Study object

        Raises:
            KnowPulseNotFoundError: If study not found
        """
        response = self._make_request(f"studies/{studyDbId}")
        result = self._extract_single(response)

        if not result:
            raise KnowPulseNotFoundError(f"Study not found: {studyDbId}")

        return self._parse_study(result)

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
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_germplasm(
        self,
        germplasm_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple germplasm records with detailed error tracking.

        Args:
            germplasm_ids: List of germplasm database IDs

        Returns:
            BatchResult with successful germplasm and error details
        """
        successful = []
        failed = []
        errors = {}

        for germ_id in germplasm_ids:
            try:
                germplasm = self.get_germplasm(germ_id)
                successful.append(germplasm)
            except KnowPulseNotFoundError:
                failed.append({"id": germ_id, "reason": "Not found"})
                errors[germ_id] = "Germplasm not found"
            except KnowPulseError as e:
                failed.append({"id": germ_id, "reason": str(e)})
                errors[germ_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(germplasm_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_studies(
        self,
        study_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple studies with detailed error tracking.

        Args:
            study_ids: List of study database IDs

        Returns:
            BatchResult with successful studies and error details
        """
        successful = []
        failed = []
        errors = {}

        for study_id in study_ids:
            try:
                study = self.get_study(study_id)
                successful.append(study)
            except KnowPulseNotFoundError:
                failed.append({"id": study_id, "reason": "Not found"})
                errors[study_id] = "Study not found"
            except KnowPulseError as e:
                failed.append({"id": study_id, "reason": str(e)})
                errors[study_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(study_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_search_germplasm(
        self,
        queries: List[Dict[str, Any]],
        max_per_query: int = 100,
    ) -> BatchResult:
        """
        Execute multiple germplasm searches with tracking.

        Args:
            queries: List of query parameter dictionaries
            max_per_query: Maximum results per query

        Returns:
            BatchResult with search results
        """
        successful = []
        failed = []
        errors = {}

        for i, query_params in enumerate(queries):
            query_id = f"query_{i}"
            try:
                results = self.search_germplasm(
                    **query_params,
                    pageSize=max_per_query,
                )
                successful.append(
                    {
                        "query": query_params,
                        "count": len(results),
                        "results": results,
                    }
                )
            except KnowPulseError as e:
                failed.append({"query": query_params, "reason": str(e)})
                errors[query_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(queries),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_phenotypes_for_germplasm(
        self,
        germplasm_ids: List[str],
        max_per_germplasm: int = 500,
    ) -> BatchResult:
        """
        Get phenotypes for multiple germplasm accessions.

        Args:
            germplasm_ids: List of germplasm IDs
            max_per_germplasm: Maximum phenotypes per germplasm

        Returns:
            BatchResult with phenotype data
        """
        successful = []
        failed = []
        errors = {}

        for germ_id in germplasm_ids:
            try:
                phenotypes = self.search_phenotypes(
                    germplasmDbId=germ_id,
                    pageSize=max_per_germplasm,
                )
                successful.append(
                    {
                        "germplasmDbId": germ_id,
                        "phenotype_count": len(phenotypes),
                        "phenotypes": phenotypes,
                    }
                )
            except KnowPulseError as e:
                failed.append({"id": germ_id, "reason": str(e)})
                errors[germ_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(germplasm_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_germplasm_to_tsv(
        self,
        germplasm_list: List[Germplasm],
        include_header: bool = True,
    ) -> str:
        """
        Export germplasm records to TSV format.

        Args:
            germplasm_list: List of Germplasm objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "GermplasmDbId",
            "GermplasmName",
            "AccessionNumber",
            "Pedigree",
            "Genus",
            "Species",
            "CommonCropName",
            "InstituteCode",
            "CountryOfOrigin",
            "MarketClass",
            "SeedColor",
            "GrowthHabit",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for g in germplasm_list:
            row = [
                g.germplasmDbId or "",
                g.germplasmName or "",
                g.accessionNumber or "",
                g.pedigree or "",
                g.genus or "",
                g.species or "",
                g.commonCropName or "",
                g.instituteCode or "",
                g.countryOfOriginCode or "",
                g.market_class or "",
                g.seed_color or "",
                g.growth_habit or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_germplasm_to_json(
        self,
        germplasm_list: List[Germplasm],
        include_metadata: bool = True,
    ) -> str:
        """
        Export germplasm records to JSON format.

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
                "export_date": datetime.now().isoformat(),
                "total_count": len(germplasm_list),
                "source": "KnowPulse",
            }

        return json.dumps(data, indent=2)

    def export_phenotypes_to_tsv(
        self,
        phenotypes: List[Phenotype],
        include_header: bool = True,
    ) -> str:
        """
        Export phenotype observations to TSV format.

        Args:
            phenotypes: List of Phenotype objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "ObservationDbId",
            "GermplasmDbId",
            "GermplasmName",
            "StudyDbId",
            "StudyName",
            "TraitDbId",
            "TraitName",
            "Value",
            "Timestamp",
            "Season",
            "Replicate",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for p in phenotypes:
            season = p.season.get("season", "") if p.season else ""
            row = [
                p.observationDbId or "",
                p.germplasmDbId or "",
                p.germplasmName or "",
                p.studyDbId or "",
                p.studyName or "",
                p.observationVariableDbId or "",
                p.observationVariableName or "",
                p.value or "",
                p.observationTimeStamp or "",
                season,
                p.replicate or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_phenotypes_to_matrix(
        self,
        phenotypes: List[Phenotype],
    ) -> str:
        """
        Export phenotypes as a trait x germplasm matrix.

        Args:
            phenotypes: List of Phenotype objects

        Returns:
            TSV formatted matrix
        """
        # Group by germplasm and trait
        matrix: Dict[str, Dict[str, str]] = defaultdict(dict)
        traits: Set[str] = set()
        germplasm_names: Dict[str, str] = {}

        for p in phenotypes:
            if p.germplasmDbId and p.observationVariableDbId and p.value:
                matrix[p.germplasmDbId][p.observationVariableDbId] = p.value
                traits.add(p.observationVariableDbId)
                if p.germplasmName:
                    germplasm_names[p.germplasmDbId] = p.germplasmName

        # Build matrix
        sorted_traits = sorted(traits)
        sorted_germplasm = sorted(matrix.keys())

        lines = []
        # Header
        lines.append("GermplasmDbId\tGermplasmName\t" + "\t".join(sorted_traits))

        # Data rows
        for germ_id in sorted_germplasm:
            name = germplasm_names.get(germ_id, "")
            values = [matrix[germ_id].get(trait, "") for trait in sorted_traits]
            lines.append(f"{germ_id}\t{name}\t" + "\t".join(values))

        return "\n".join(lines)

    def export_markers_to_tsv(
        self,
        markers: List[Marker],
        include_header: bool = True,
    ) -> str:
        """
        Export markers to TSV format.

        Args:
            markers: List of Marker objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "MarkerDbId",
            "MarkerName",
            "MarkerType",
            "Species",
            "Chromosome",
            "Position",
            "LinkageGroup",
            "GeneticPosition",
            "MapName",
            "PrimerForward",
            "PrimerReverse",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for m in markers:
            row = [
                m.markerDbId or "",
                m.markerName or "",
                m.markerType or "",
                m.species or "",
                m.referenceName or "",
                str(m.position) if m.position else "",
                m.linkageGroupName or "",
                f"{m.geneticPosition:.2f}" if m.geneticPosition else "",
                m.mapName or "",
                m.primer_forward or "",
                m.primer_reverse or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_qtls_to_tsv(
        self,
        qtls: List[QTL],
        include_header: bool = True,
    ) -> str:
        """
        Export QTLs to TSV format.

        Args:
            qtls: List of QTL objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "QTL_ID",
            "Name",
            "Trait",
            "TraitCategory",
            "Species",
            "Chromosome",
            "MapName",
            "PositionStart",
            "PositionEnd",
            "PositionPeak",
            "LOD",
            "R_Squared",
            "MarkerLeft",
            "MarkerRight",
            "Population",
            "PopulationType",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for q in qtls:
            row = [
                q.qtl_id or "",
                q.name or "",
                q.trait or "",
                q.trait_category or "",
                q.species or "",
                q.chromosome or "",
                q.map_name or "",
                f"{q.position_start:.2f}" if q.position_start else "",
                f"{q.position_end:.2f}" if q.position_end else "",
                f"{q.position_peak:.2f}" if q.position_peak else "",
                f"{q.lod_score:.2f}" if q.lod_score else "",
                f"{q.r_squared:.3f}" if q.r_squared else "",
                q.marker_left or "",
                q.marker_right or "",
                q.mapping_population or "",
                q.population_type or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_variants_to_vcf(
        self,
        variants: List[Variant],
        sample_ids: Optional[List[str]] = None,
    ) -> str:
        """
        Export variants to VCF format.

        Args:
            variants: List of Variant objects
            sample_ids: Optional list of sample IDs for genotype columns

        Returns:
            VCF formatted string
        """
        lines = [
            "##fileformat=VCFv4.2",
            f"##fileDate={datetime.now().strftime('%Y%m%d')}",
            "##source=KnowPulseClient",
            '##INFO=<ID=VT,Number=1,Type=String,Description="Variant type">',
        ]

        # Header line
        header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        if sample_ids:
            header += "\tFORMAT\t" + "\t".join(sample_ids)
        lines.append(header)

        # Data lines
        for v in variants:
            chrom = v.referenceName or "."
            pos = str(v.start) if v.start else "."
            vid = v.variantNames[0] if v.variantNames else v.variantDbId
            ref = v.referenceBases or "."
            alt = ",".join(v.alternateBases) if v.alternateBases else "."
            qual = "."
            filt = "PASS" if v.filtersPassed else ("." if v.filtersApplied is None else "FAIL")
            info = f"VT={v.variantType}" if v.variantType else "."

            line = f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{qual}\t{filt}\t{info}"
            lines.append(line)

        return "\n".join(lines)

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def get_germplasm_profile(
        self,
        germplasm_id: str,
    ) -> GermplasmProfile:
        """
        Get comprehensive profile for a germplasm accession.

        Args:
            germplasm_id: Germplasm database ID

        Returns:
            GermplasmProfile with all associated data
        """
        # Get basic germplasm info
        germplasm = self.get_germplasm(germplasm_id)

        # Get phenotypes
        try:
            phenotypes = self.search_phenotypes(
                germplasmDbId=germplasm_id,
                pageSize=500,
            )
        except KnowPulseError:
            phenotypes = []

        # Build trait summary
        trait_summary: Dict[str, Dict[str, Any]] = defaultdict(
            lambda: {
                "values": [],
                "count": 0,
            }
        )

        for p in phenotypes:
            if p.observationVariableName and p.value:
                trait_summary[p.observationVariableName]["values"].append(p.value)
                trait_summary[p.observationVariableName]["count"] += 1

        # Calculate statistics for numeric traits
        for trait_name, data in trait_summary.items():
            try:
                numeric_values = [float(v) for v in data["values"] if v]
                if numeric_values:
                    data["min"] = min(numeric_values)
                    data["max"] = max(numeric_values)
                    data["mean"] = sum(numeric_values) / len(numeric_values)
            except (ValueError, TypeError):
                pass

        # Get genotype summary (placeholder - would need actual genotype data)
        genotype_summary = {
            "available": False,
            "variant_count": 0,
        }

        return GermplasmProfile(
            germplasm=germplasm,
            phenotypes=phenotypes,
            genotype_summary=genotype_summary,
            qtl_associations=[],
            marker_associations=[],
            trait_summary=dict(trait_summary),
        )

    def analyze_study(
        self,
        study_id: str,
    ) -> StudyAnalysis:
        """
        Analyze a study with trait and germplasm summaries.

        Args:
            study_id: Study database ID

        Returns:
            StudyAnalysis with comprehensive analysis
        """
        # Get study details
        study = self.get_study(study_id)

        # Get phenotypes for this study
        try:
            phenotypes = self.search_phenotypes(
                studyDbId=study_id,
                pageSize=5000,
            )
        except KnowPulseError:
            phenotypes = []

        # Analyze phenotypes
        germplasm_set: Set[str] = set()
        trait_set: Set[str] = set()
        phenotype_summary: Dict[str, Dict[str, Any]] = defaultdict(
            lambda: {
                "values": [],
                "germplasm_count": 0,
            }
        )

        for p in phenotypes:
            if p.germplasmDbId:
                germplasm_set.add(p.germplasmDbId)
            if p.observationVariableName:
                trait_set.add(p.observationVariableName)
                phenotype_summary[p.observationVariableName]["values"].append(p.value)

        # Calculate trait statistics
        for trait_name, data in phenotype_summary.items():
            data["observation_count"] = len(data["values"])
            try:
                numeric_values = [float(v) for v in data["values"] if v]
                if numeric_values:
                    data["min"] = min(numeric_values)
                    data["max"] = max(numeric_values)
                    data["mean"] = sum(numeric_values) / len(numeric_values)
            except (ValueError, TypeError):
                pass

        return StudyAnalysis(
            study=study,
            germplasm_count=len(germplasm_set),
            trait_count=len(trait_set),
            observation_count=len(phenotypes),
            traits_measured=list(trait_set),
            germplasm_list=list(germplasm_set),
            phenotype_summary=dict(phenotype_summary),
        )

    def find_qtl_clusters(
        self,
        qtls: List[QTL],
        max_gap_cm: float = 5.0,
    ) -> List[QTLCluster]:
        """
        Find clusters of overlapping or nearby QTLs.

        Args:
            qtls: List of QTL objects
            max_gap_cm: Maximum gap between QTLs to be in same cluster

        Returns:
            List of QTLCluster objects
        """
        # Group QTLs by chromosome
        by_chromosome: Dict[str, List[QTL]] = defaultdict(list)
        for qtl in qtls:
            if qtl.chromosome:
                by_chromosome[qtl.chromosome].append(qtl)

        clusters = []
        cluster_id = 0

        for chromosome, chr_qtls in by_chromosome.items():
            # Sort by position
            sorted_qtls = sorted(chr_qtls, key=lambda q: q.position_start or q.position_peak or 0)

            current_cluster = []
            current_end = 0.0

            for qtl in sorted_qtls:
                qtl_start = qtl.position_start or qtl.position_peak or 0
                qtl_end = qtl.position_end or qtl.position_peak or qtl_start

                if qtl_start <= current_end + max_gap_cm:
                    # Add to current cluster
                    current_cluster.append(qtl)
                    current_end = max(current_end, qtl_end)
                else:
                    # Save current cluster if it has QTLs
                    if current_cluster:
                        cluster_id += 1
                        cluster_start = min(
                            q.position_start or q.position_peak or 0 for q in current_cluster
                        )
                        cluster_traits = list(set(q.trait for q in current_cluster if q.trait))
                        cluster_markers = []
                        for q in current_cluster:
                            if q.marker_left:
                                cluster_markers.append(q.marker_left)
                            if q.marker_right:
                                cluster_markers.append(q.marker_right)

                        clusters.append(
                            QTLCluster(
                                cluster_id=f"cluster_{cluster_id}",
                                chromosome=chromosome,
                                position_start=cluster_start,
                                position_end=current_end,
                                qtls=current_cluster,
                                traits=cluster_traits,
                                overlapping_markers=list(set(cluster_markers)),
                            )
                        )

                    # Start new cluster
                    current_cluster = [qtl]
                    current_end = qtl_end

            # Don't forget the last cluster
            if current_cluster:
                cluster_id += 1
                cluster_start = min(
                    q.position_start or q.position_peak or 0 for q in current_cluster
                )
                cluster_traits = list(set(q.trait for q in current_cluster if q.trait))
                cluster_markers = []
                for q in current_cluster:
                    if q.marker_left:
                        cluster_markers.append(q.marker_left)
                    if q.marker_right:
                        cluster_markers.append(q.marker_right)

                clusters.append(
                    QTLCluster(
                        cluster_id=f"cluster_{cluster_id}",
                        chromosome=chromosome,
                        position_start=cluster_start,
                        position_end=current_end,
                        qtls=current_cluster,
                        traits=cluster_traits,
                        overlapping_markers=list(set(cluster_markers)),
                    )
                )

        return clusters

    def compare_germplasm_phenotypes(
        self,
        germplasm_id1: str,
        germplasm_id2: str,
    ) -> Dict[str, Any]:
        """
        Compare phenotype data between two germplasm accessions.

        Args:
            germplasm_id1: First germplasm ID
            germplasm_id2: Second germplasm ID

        Returns:
            Comparison dictionary with shared and unique traits
        """
        # Get phenotypes for both
        try:
            pheno1 = self.search_phenotypes(germplasmDbId=germplasm_id1, pageSize=500)
        except KnowPulseError:
            pheno1 = []

        try:
            pheno2 = self.search_phenotypes(germplasmDbId=germplasm_id2, pageSize=500)
        except KnowPulseError:
            pheno2 = []

        # Build trait dictionaries
        traits1: Dict[str, List[str]] = defaultdict(list)
        traits2: Dict[str, List[str]] = defaultdict(list)

        for p in pheno1:
            if p.observationVariableName and p.value:
                traits1[p.observationVariableName].append(p.value)

        for p in pheno2:
            if p.observationVariableName and p.value:
                traits2[p.observationVariableName].append(p.value)

        shared_traits = set(traits1.keys()) & set(traits2.keys())
        unique_to_1 = set(traits1.keys()) - set(traits2.keys())
        unique_to_2 = set(traits2.keys()) - set(traits1.keys())

        # Compare values for shared traits
        trait_comparison = {}
        for trait in shared_traits:
            try:
                values1 = [float(v) for v in traits1[trait] if v]
                values2 = [float(v) for v in traits2[trait] if v]
                if values1 and values2:
                    mean1 = sum(values1) / len(values1)
                    mean2 = sum(values2) / len(values2)
                    trait_comparison[trait] = {
                        "germplasm1_mean": mean1,
                        "germplasm2_mean": mean2,
                        "difference": mean2 - mean1,
                        "percent_difference": (
                            ((mean2 - mean1) / mean1 * 100) if mean1 != 0 else None
                        ),
                    }
            except (ValueError, TypeError):
                trait_comparison[trait] = {
                    "germplasm1_values": traits1[trait],
                    "germplasm2_values": traits2[trait],
                }

        return {
            "germplasm1_id": germplasm_id1,
            "germplasm2_id": germplasm_id2,
            "germplasm1_trait_count": len(traits1),
            "germplasm2_trait_count": len(traits2),
            "shared_traits": list(shared_traits),
            "unique_to_germplasm1": list(unique_to_1),
            "unique_to_germplasm2": list(unique_to_2),
            "trait_comparison": trait_comparison,
        }

    def search_by_trait_value(
        self,
        trait_name: str,
        min_value: Optional[float] = None,
        max_value: Optional[float] = None,
        crop: Optional[str] = None,
    ) -> List[Germplasm]:
        """
        Find germplasm with trait values in a specified range.

        Args:
            trait_name: Name of the trait to filter on
            min_value: Minimum trait value
            max_value: Maximum trait value
            crop: Optional crop name filter

        Returns:
            List of Germplasm objects meeting criteria
        """
        # Search for trait
        try:
            traits = self.get_traits(pageSize=1000)
            trait_id = None
            for t in traits:
                if (
                    t.observationVariableName
                    and trait_name.lower() in t.observationVariableName.lower()
                ):
                    trait_id = t.observationVariableDbId
                    break
        except KnowPulseError:
            return []

        if not trait_id:
            return []

        # Get phenotypes for this trait
        try:
            phenotypes = self.search_phenotypes(
                observationVariableDbIds=[trait_id],
                pageSize=5000,
            )
        except KnowPulseError:
            return []

        # Filter by value range
        matching_germplasm: Dict[str, Germplasm] = {}

        for p in phenotypes:
            if not p.germplasmDbId or not p.value:
                continue

            try:
                value = float(p.value)
                if min_value is not None and value < min_value:
                    continue
                if max_value is not None and value > max_value:
                    continue

                if p.germplasmDbId not in matching_germplasm:
                    # Get full germplasm record
                    try:
                        germplasm = self.get_germplasm(p.germplasmDbId)
                        if crop and germplasm.commonCropName:
                            if crop.lower() not in germplasm.commonCropName.lower():
                                continue
                        matching_germplasm[p.germplasmDbId] = germplasm
                    except KnowPulseError:
                        pass
            except (ValueError, TypeError):
                continue

        return list(matching_germplasm.values())

    def get_crop_statistics(
        self,
        crop_name: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive statistics for a crop.

        Args:
            crop_name: Common crop name (lentil, chickpea, etc.)

        Returns:
            Statistics dictionary
        """
        stats = {
            "crop": crop_name,
            "germplasm_count": 0,
            "study_count": 0,
            "marker_count": 0,
            "qtl_count": 0,
            "trait_count": 0,
        }

        # Count germplasm
        try:
            germplasm = self.list_germplasm(commonCropName=crop_name, pageSize=1)
            # Note: Would need total count from API pagination info
            stats["germplasm_count"] = len(germplasm)
        except KnowPulseError:
            pass

        # Count studies
        try:
            studies = self.list_studies(commonCropName=crop_name, pageSize=100)
            stats["study_count"] = len(studies)
        except KnowPulseError:
            pass

        # Get trait categories for this crop
        if crop_name.lower() == "lentil":
            stats["trait_categories"] = list(LENTIL_TRAITS.keys())
        elif crop_name.lower() == "chickpea":
            stats["trait_categories"] = list(CHICKPEA_TRAITS.keys())
        elif crop_name.lower() in ["pea", "field_pea"]:
            stats["trait_categories"] = list(PEA_TRAITS.keys())
        elif crop_name.lower() in ["bean", "common_bean"]:
            stats["trait_categories"] = list(COMMON_BEAN_TRAITS.keys())
        elif crop_name.lower() in ["faba", "faba_bean"]:
            stats["trait_categories"] = list(FABA_BEAN_TRAITS.keys())

        return stats

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_supported_species(self) -> Dict[str, str]:
        """
        Get list of supported pulse crop species.

        Returns:
            Dictionary mapping common names to scientific names
        """
        return KNOWPULSE_SPECIES.copy()

    def get_crop_names(self) -> List[str]:
        """
        Get list of common crop names used in KnowPulse.

        Returns:
            List of crop names
        """
        return KNOWPULSE_CROP_NAMES.copy()

    def normalize_species_name(self, name: str) -> str:
        """
        Normalize a species name to scientific format.

        Args:
            name: Species name (common or scientific)

        Returns:
            Scientific species name
        """
        name_lower = name.lower().strip()
        return KNOWPULSE_SPECIES.get(name_lower, name)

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
        logger.info(f"Closed KnowPulse client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_knowpulse_client(**kwargs) -> KnowPulseClient:
    """
    Get a pre-configured KnowPulse client.

    Args:
        **kwargs: Additional arguments passed to KnowPulseClient

    Returns:
        Configured KnowPulseClient instance
    """
    return KnowPulseClient(**kwargs)


def create_custom_knowpulse_client(
    base_url: str, name: str = "Custom KnowPulse", **kwargs
) -> KnowPulseClient:
    """
    Create a client for a custom KnowPulse-like server.

    Args:
        base_url: Base URL of the server
        name: Name for the server
        **kwargs: Additional arguments passed to KnowPulseClient

    Returns:
        Configured KnowPulseClient instance
    """
    config = KnowPulseConfig(
        base_url=base_url,
        name=name,
    )
    return KnowPulseClient(config=config, **kwargs)


def search_lentil_germplasm(query: str, **kwargs) -> List[Germplasm]:
    """
    Search for lentil germplasm.

    Args:
        query: Search query (name, accession, etc.)
        **kwargs: Additional search parameters

    Returns:
        List of Germplasm objects
    """
    with get_knowpulse_client() as client:
        return client.search_germplasm(germplasmName=query, commonCropName="lentil", **kwargs)


def search_chickpea_germplasm(query: str, **kwargs) -> List[Germplasm]:
    """
    Search for chickpea germplasm.

    Args:
        query: Search query
        **kwargs: Additional search parameters

    Returns:
        List of Germplasm objects
    """
    with get_knowpulse_client() as client:
        return client.search_germplasm(germplasmName=query, commonCropName="chickpea", **kwargs)


def search_pea_germplasm(query: str, **kwargs) -> List[Germplasm]:
    """
    Search for field pea germplasm.

    Args:
        query: Search query
        **kwargs: Additional search parameters

    Returns:
        List of Germplasm objects
    """
    with get_knowpulse_client() as client:
        return client.search_germplasm(germplasmName=query, commonCropName="pea", **kwargs)


def get_germplasm_details(germplasm_id: str) -> Germplasm:
    """
    Get detailed germplasm information.

    Args:
        germplasm_id: Germplasm database ID

    Returns:
        Germplasm object
    """
    with get_knowpulse_client() as client:
        return client.get_germplasm(germplasm_id)


def get_germplasm_phenotypes(germplasm_id: str) -> List[Phenotype]:
    """
    Get all phenotypes for a germplasm accession.

    Args:
        germplasm_id: Germplasm database ID

    Returns:
        List of Phenotype objects
    """
    with get_knowpulse_client() as client:
        return client.search_phenotypes(germplasmDbId=germplasm_id, pageSize=1000)


def list_available_traits(crop: Optional[str] = None) -> List[Trait]:
    """
    List available traits in KnowPulse.

    Args:
        crop: Optional crop name filter

    Returns:
        List of Trait objects
    """
    with get_knowpulse_client() as client:
        return client.get_traits(commonCropName=crop, pageSize=1000)


def list_genetic_maps(species: Optional[str] = None) -> List[GeneticMap]:
    """
    List available genetic maps.

    Args:
        species: Optional species filter

    Returns:
        List of GeneticMap objects
    """
    with get_knowpulse_client() as client:
        return client.get_genetic_maps(species=species, pageSize=100)


def get_crop_germplasm_profile(germplasm_id: str) -> GermplasmProfile:
    """
    Get comprehensive profile for a germplasm accession.

    Args:
        germplasm_id: Germplasm database ID

    Returns:
        GermplasmProfile object
    """
    with get_knowpulse_client() as client:
        return client.get_germplasm_profile(germplasm_id)


def compare_germplasm(germplasm_id1: str, germplasm_id2: str) -> Dict[str, Any]:
    """
    Compare phenotypes between two germplasm accessions.

    Args:
        germplasm_id1: First germplasm ID
        germplasm_id2: Second germplasm ID

    Returns:
        Comparison dictionary
    """
    with get_knowpulse_client() as client:
        return client.compare_germplasm_phenotypes(germplasm_id1, germplasm_id2)


def export_germplasm_tsv(
    germplasm_list: List[Germplasm],
    output_file: Optional[str] = None,
) -> str:
    """
    Export germplasm to TSV format.

    Args:
        germplasm_list: List of Germplasm objects
        output_file: Optional file path to save

    Returns:
        TSV formatted string
    """
    with get_knowpulse_client() as client:
        tsv = client.export_germplasm_to_tsv(germplasm_list)

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv)

        return tsv


def list_lentil_traits() -> Dict[str, str]:
    """
    List predefined lentil trait categories.

    Returns:
        Dictionary mapping trait key to description
    """
    return LENTIL_TRAITS.copy()


def list_chickpea_traits() -> Dict[str, str]:
    """
    List predefined chickpea trait categories.

    Returns:
        Dictionary mapping trait key to description
    """
    return CHICKPEA_TRAITS.copy()


def list_pea_traits() -> Dict[str, str]:
    """
    List predefined field pea trait categories.

    Returns:
        Dictionary mapping trait key to description
    """
    return PEA_TRAITS.copy()


def list_common_bean_traits() -> Dict[str, str]:
    """
    List predefined common bean trait categories.

    Returns:
        Dictionary mapping trait key to description
    """
    return COMMON_BEAN_TRAITS.copy()


def list_faba_bean_traits() -> Dict[str, str]:
    """
    List predefined faba bean trait categories.

    Returns:
        Dictionary mapping trait key to description
    """
    return FABA_BEAN_TRAITS.copy()


def list_pulse_species() -> Dict[str, str]:
    """
    List supported pulse crop species.

    Returns:
        Dictionary mapping common name to scientific name
    """
    return KNOWPULSE_SPECIES.copy()


def list_market_classes(crop: str) -> Dict[str, str]:
    """
    List market classes for a pulse crop.

    Args:
        crop: Crop name (lentil, chickpea, pea, common_bean)

    Returns:
        Dictionary mapping market class to description
    """
    return PULSE_MARKET_CLASSES.get(crop.lower(), {}).copy()


def list_lentil_chromosomes() -> Dict[str, str]:
    """
    List lentil chromosomes and linkage groups.

    Returns:
        Dictionary mapping short name to full name
    """
    return LENTIL_CHROMOSOMES.copy()


def list_breeding_institutions() -> Dict[str, str]:
    """
    List pulse crop breeding institutions.

    Returns:
        Dictionary mapping code to institution name
    """
    return PULSE_BREEDING_INSTITUTIONS.copy()


def batch_get_germplasm_details(germplasm_ids: List[str]) -> BatchResult:
    """
    Get details for multiple germplasm accessions.

    Args:
        germplasm_ids: List of germplasm database IDs

    Returns:
        BatchResult with germplasm and errors
    """
    with get_knowpulse_client() as client:
        return client.batch_get_germplasm(germplasm_ids)


def analyze_study_data(study_id: str) -> StudyAnalysis:
    """
    Analyze a study with trait and germplasm summaries.

    Args:
        study_id: Study database ID

    Returns:
        StudyAnalysis object
    """
    with get_knowpulse_client() as client:
        return client.analyze_study(study_id)


def find_high_yielding_germplasm(
    crop: str,
    min_yield: Optional[float] = None,
) -> List[Germplasm]:
    """
    Find germplasm with high yield values.

    Args:
        crop: Crop name
        min_yield: Minimum yield threshold

    Returns:
        List of matching Germplasm objects
    """
    with get_knowpulse_client() as client:
        return client.search_by_trait_value(
            trait_name="seed_yield",
            min_value=min_yield,
            crop=crop,
        )


def get_crop_overview(crop_name: str) -> Dict[str, Any]:
    """
    Get overview statistics for a crop.

    Args:
        crop_name: Common crop name

    Returns:
        Statistics dictionary
    """
    with get_knowpulse_client() as client:
        return client.get_crop_statistics(crop_name)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("KnowPulse Client - Quick Test")
    print("=" * 70)

    with get_knowpulse_client() as client:
        # Test connectivity
        print("\n1. Testing connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available (may be under maintenance)")

        # Show supported species
        print("\n2. Supported species:")
        for common, scientific in client.get_supported_species().items():
            print(f"   - {common}: {scientific}")

        # Test germplasm search
        print("\n3. Searching for germplasm...")
        try:
            germplasm = client.list_germplasm(commonCropName="lentil", pageSize=5)
            print(f"   Found {len(germplasm)} germplasm entries:")
            for g in germplasm[:5]:
                print(f"   - {g.germplasmDbId}: {g.display_name}")
        except KnowPulseError as e:
            print(f"   Error: {e}")

        # Test study search
        print("\n4. Searching for studies...")
        try:
            studies = client.list_studies(pageSize=5)
            print(f"   Found {len(studies)} studies:")
            for s in studies[:5]:
                print(f"   - {s.studyDbId}: {s.studyName}")
        except KnowPulseError as e:
            print(f"   Error: {e}")

        # Test trait search
        print("\n5. Searching for traits...")
        try:
            traits = client.get_traits(pageSize=5)
            print(f"   Found {len(traits)} traits:")
            for t in traits[:5]:
                print(f"   - {t.observationVariableDbId}: {t.observationVariableName}")
        except KnowPulseError as e:
            print(f"   Error: {e}")

        # Test genetic maps
        print("\n6. Getting genetic maps...")
        try:
            maps = client.get_genetic_maps(pageSize=5)
            print(f"   Found {len(maps)} genetic maps:")
            for m in maps[:5]:
                print(f"   - {m.mapDbId}: {m.mapName}")
        except KnowPulseError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
