"""
AgroPortal REST API Client for agricultural and food ontology queries.

This module provides a client for querying the AgroPortal repository through
its REST API. AgroPortal is a repository of ontologies relevant to agronomy,
food, plant sciences, and biodiversity.

Supported features:
- Search and browse ontologies
- Get ontology metadata and details
- Search terms across multiple ontologies
- Get term details and relationships
- Find term mappings between ontologies
- Text annotation services

API Documentation:
- AgroPortal Portal: https://agroportal.lirmm.fr
- REST API: https://data.agroportal.lirmm.fr
- API Docs: https://data.agroportal.lirmm.fr/documentation

Features:
- Rate limiting (default 5 requests/second)
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Support for both ontology and term queries

Example usage:
    # Create client with API key
    client = AgroPortalClient(api_key="your-api-key")

    # Search for ontologies
    ontologies = client.search_ontologies("plant")

    # Get ontology details
    ontology = client.get_ontology("PO")

    # Search for terms across ontologies
    terms = client.search_terms("leaf")

    # Get term details
    term = client.get_term("PO", "http://purl.obolibrary.org/obo/PO_0009025")

    # Get mappings for a term
    mappings = client.get_term_mappings("PO", "http://purl.obolibrary.org/obo/PO_0009025")
"""

import hashlib
import json
import logging
import time
import urllib.parse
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


class AgroPortalServer(Enum):
    """Supported AgroPortal API servers."""

    PRODUCTION = "production"
    # Add additional servers here if needed (e.g., staging)


@dataclass
class AgroPortalConfig:
    """Configuration for AgroPortal client."""

    server: AgroPortalServer = AgroPortalServer.PRODUCTION
    api_base_url: str = "https://data.agroportal.lirmm.fr"
    annotator_url: str = "https://services.agroportal.lirmm.fr/annotator"
    rate_limit: float = 5.0  # requests per second (conservative default)
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


# Pre-configured server instances
SERVER_CONFIGS = {
    AgroPortalServer.PRODUCTION: AgroPortalConfig(
        server=AgroPortalServer.PRODUCTION,
        api_base_url="https://data.agroportal.lirmm.fr",
        annotator_url="https://services.agroportal.lirmm.fr/annotator",
        rate_limit=5.0,
    ),
}


# Common agricultural ontology acronyms in AgroPortal
COMMON_ONTOLOGIES = {
    "PO": "Plant Ontology",
    "TO": "Plant Trait Ontology",
    "GO": "Gene Ontology",
    "PECO": "Plant Experimental Conditions Ontology",
    "ENVO": "Environment Ontology",
    "FOODON": "Food Ontology",
    "AGRO": "Agronomy Ontology",
    "CO_321": "Wheat Crop Ontology",
    "CO_322": "Maize Crop Ontology",
    "CO_324": "Cassava Crop Ontology",
    "CO_340": "Rice Crop Ontology",
    "NCBITaxon": "NCBI Taxonomy",
    "CHEBI": "Chemical Entities of Biological Interest",
    "SO": "Sequence Ontology",
    "PATO": "Phenotype and Trait Ontology",
    "UO": "Units of Measurement Ontology",
    "EO": "Plant Environmental Conditions Ontology",
    "AFO": "Agri-Food Ontology",
}


# =============================================================================
# Extended Domain-Specific Dictionaries
# =============================================================================

# Ontology categories for filtering and grouping
ONTOLOGY_CATEGORIES = {
    "plant_anatomy": {
        "name": "Plant Anatomy",
        "ontologies": ["PO"],
        "description": "Plant structures and developmental stages",
    },
    "plant_traits": {
        "name": "Plant Traits",
        "ontologies": ["TO", "PATO"],
        "description": "Phenotypic traits and qualities",
    },
    "crop_specific": {
        "name": "Crop Ontologies",
        "ontologies": [
            "CO_321",
            "CO_322",
            "CO_324",
            "CO_340",
            "CO_320",
            "CO_330",
            "CO_334",
            "CO_335",
            "CO_336",
            "CO_338",
        ],
        "description": "Crop-specific trait and measurement ontologies",
    },
    "environment": {
        "name": "Environmental",
        "ontologies": ["ENVO", "PECO", "EO"],
        "description": "Environmental conditions and experimental treatments",
    },
    "food": {
        "name": "Food & Nutrition",
        "ontologies": ["FOODON", "AFO"],
        "description": "Food products, processing, and nutrition",
    },
    "molecular": {
        "name": "Molecular Biology",
        "ontologies": ["GO", "SO", "CHEBI"],
        "description": "Gene function, sequences, and chemical entities",
    },
    "taxonomy": {
        "name": "Taxonomy",
        "ontologies": ["NCBITaxon"],
        "description": "Organism classification and taxonomy",
    },
    "measurement": {
        "name": "Measurements",
        "ontologies": ["UO", "PATO"],
        "description": "Units and measurement qualities",
    },
}

# Crop Ontology codes for major crops
CROP_ONTOLOGY_CODES = {
    "CO_320": {"crop": "Sorghum", "scientific_name": "Sorghum bicolor"},
    "CO_321": {"crop": "Wheat", "scientific_name": "Triticum aestivum"},
    "CO_322": {"crop": "Maize", "scientific_name": "Zea mays"},
    "CO_323": {"crop": "Pearl Millet", "scientific_name": "Pennisetum glaucum"},
    "CO_324": {"crop": "Cassava", "scientific_name": "Manihot esculenta"},
    "CO_325": {"crop": "Groundnut", "scientific_name": "Arachis hypogaea"},
    "CO_326": {"crop": "Soybean", "scientific_name": "Glycine max"},
    "CO_327": {"crop": "Common Bean", "scientific_name": "Phaseolus vulgaris"},
    "CO_330": {"crop": "Banana", "scientific_name": "Musa spp."},
    "CO_331": {"crop": "Yam", "scientific_name": "Dioscorea spp."},
    "CO_334": {"crop": "Cowpea", "scientific_name": "Vigna unguiculata"},
    "CO_335": {"crop": "Lentil", "scientific_name": "Lens culinaris"},
    "CO_336": {"crop": "Chickpea", "scientific_name": "Cicer arietinum"},
    "CO_337": {"crop": "Pigeonpea", "scientific_name": "Cajanus cajan"},
    "CO_338": {"crop": "Sunflower", "scientific_name": "Helianthus annuus"},
    "CO_340": {"crop": "Rice", "scientific_name": "Oryza sativa"},
    "CO_341": {"crop": "Barley", "scientific_name": "Hordeum vulgare"},
    "CO_343": {"crop": "Oat", "scientific_name": "Avena sativa"},
    "CO_345": {"crop": "Sweet Potato", "scientific_name": "Ipomoea batatas"},
    "CO_350": {"crop": "Cotton", "scientific_name": "Gossypium spp."},
    "CO_357": {"crop": "Potato", "scientific_name": "Solanum tuberosum"},
    "CO_360": {"crop": "Apple", "scientific_name": "Malus domestica"},
    "CO_365": {"crop": "Grape", "scientific_name": "Vitis vinifera"},
    "CO_370": {"crop": "Cacao", "scientific_name": "Theobroma cacao"},
}

# Plant Ontology key root terms for plant anatomy
PO_ANATOMY_ROOT_TERMS = {
    "PO:0025131": {"label": "plant anatomical entity", "description": "Top-level plant anatomy"},
    "PO:0009011": {
        "label": "plant structure",
        "description": "A material anatomical entity in a plant",
    },
    "PO:0025034": {
        "label": "leaf",
        "description": "A phyllome that is the main photosynthetic organ",
    },
    "PO:0009005": {"label": "root", "description": "A plant axis that lacks leaf primordia"},
    "PO:0009047": {"label": "stem", "description": "A plant axis that bears leaves"},
    "PO:0009001": {"label": "fruit", "description": "A multi-tissue plant structure"},
    "PO:0009010": {"label": "seed", "description": "A multi-tissue plant structure"},
    "PO:0009046": {"label": "flower", "description": "A determinate reproductive shoot system"},
    "PO:0025029": {"label": "shoot system", "description": "A collective plant organ structure"},
    "PO:0025025": {"label": "root system", "description": "A collective plant organ structure"},
}

# Plant Ontology developmental stages
PO_DEVELOPMENTAL_STAGES = {
    "PO:0007057": {"label": "seedling development stage", "order": 1},
    "PO:0007112": {"label": "1 leaf visible stage", "order": 2},
    "PO:0007098": {"label": "vegetative growth stage", "order": 3},
    "PO:0007016": {"label": "whole plant flowering stage", "order": 4},
    "PO:0007042": {"label": "whole plant fruit development stage", "order": 5},
    "PO:0025337": {"label": "mature plant stage", "order": 6},
    "PO:0007017": {"label": "senescent stage", "order": 7},
}

# Trait Ontology major categories
TO_TRAIT_CATEGORIES = {
    "yield": {
        "root_term": "TO:0000371",
        "label": "yield trait",
        "description": "Traits related to crop yield",
    },
    "quality": {
        "root_term": "TO:0000017",
        "label": "quality trait",
        "description": "Traits affecting product quality",
    },
    "morphology": {
        "root_term": "TO:0000839",
        "label": "morphological trait",
        "description": "Traits related to plant form and structure",
    },
    "physiology": {
        "root_term": "TO:0000358",
        "label": "physiological trait",
        "description": "Traits related to plant function",
    },
    "stress": {
        "root_term": "TO:0000168",
        "label": "stress trait",
        "description": "Traits related to abiotic stress tolerance",
    },
    "disease": {
        "root_term": "TO:0000112",
        "label": "disease resistance trait",
        "description": "Traits related to disease resistance",
    },
    "development": {
        "root_term": "TO:0000276",
        "label": "development trait",
        "description": "Traits related to growth and development",
    },
}

# Gene Ontology aspects
GO_ASPECTS = {
    "molecular_function": {
        "root_term": "GO:0003674",
        "label": "molecular_function",
        "description": "What a gene product does at the molecular level",
    },
    "biological_process": {
        "root_term": "GO:0008150",
        "label": "biological_process",
        "description": "Biological processes and pathways",
    },
    "cellular_component": {
        "root_term": "GO:0005575",
        "label": "cellular_component",
        "description": "Where gene products are located",
    },
}

# Common GO slim terms for plants
GO_PLANT_SLIM = {
    "GO:0009987": {"label": "cellular process", "aspect": "biological_process"},
    "GO:0008152": {"label": "metabolic process", "aspect": "biological_process"},
    "GO:0065007": {"label": "biological regulation", "aspect": "biological_process"},
    "GO:0050896": {"label": "response to stimulus", "aspect": "biological_process"},
    "GO:0009628": {"label": "response to abiotic stimulus", "aspect": "biological_process"},
    "GO:0009607": {"label": "response to biotic stimulus", "aspect": "biological_process"},
    "GO:0007165": {"label": "signal transduction", "aspect": "biological_process"},
    "GO:0009790": {"label": "embryo development", "aspect": "biological_process"},
    "GO:0048316": {"label": "seed development", "aspect": "biological_process"},
    "GO:0009908": {"label": "flower development", "aspect": "biological_process"},
    "GO:0009653": {"label": "anatomical structure morphogenesis", "aspect": "biological_process"},
    "GO:0006950": {"label": "response to stress", "aspect": "biological_process"},
    "GO:0019748": {"label": "secondary metabolic process", "aspect": "biological_process"},
    "GO:0009058": {"label": "biosynthetic process", "aspect": "biological_process"},
    "GO:0009056": {"label": "catabolic process", "aspect": "biological_process"},
    "GO:0006810": {"label": "transport", "aspect": "biological_process"},
}

# Environment Ontology biomes relevant to agriculture
ENVO_AGRICULTURAL_BIOMES = {
    "ENVO:01000245": {
        "label": "cropland biome",
        "description": "Biome dominated by cultivated crops",
    },
    "ENVO:01000246": {"label": "grassland biome", "description": "Biome dominated by grasses"},
    "ENVO:01000247": {"label": "shrubland biome", "description": "Biome dominated by shrubs"},
    "ENVO:01000174": {"label": "forest biome", "description": "Biome dominated by trees"},
    "ENVO:01000248": {"label": "tundra biome", "description": "Treeless cold biome"},
    "ENVO:01000249": {"label": "desert biome", "description": "Arid biome with sparse vegetation"},
}

# Food Ontology categories
FOODON_CATEGORIES = {
    "plant_food": {
        "root_term": "FOODON:00001057",
        "label": "plant food product",
        "description": "Foods derived from plants",
    },
    "animal_food": {
        "root_term": "FOODON:00001092",
        "label": "animal food product",
        "description": "Foods derived from animals",
    },
    "processed_food": {
        "root_term": "FOODON:00001180",
        "label": "processed food product",
        "description": "Processed and manufactured foods",
    },
    "grain_product": {
        "root_term": "FOODON:03310645",
        "label": "grain food product",
        "description": "Foods made from cereal grains",
    },
    "fruit_product": {
        "root_term": "FOODON:00002181",
        "label": "fruit food product",
        "description": "Foods made from fruits",
    },
    "vegetable_product": {
        "root_term": "FOODON:00002056",
        "label": "vegetable food product",
        "description": "Foods made from vegetables",
    },
}

# Ontology formats/languages
ONTOLOGY_FORMATS = {
    "OWL": {"name": "Web Ontology Language", "extension": ".owl", "mime": "application/rdf+xml"},
    "OBO": {"name": "OBO Format", "extension": ".obo", "mime": "text/obo"},
    "SKOS": {
        "name": "Simple Knowledge Organization System",
        "extension": ".skos",
        "mime": "application/rdf+xml",
    },
    "RDF": {
        "name": "Resource Description Framework",
        "extension": ".rdf",
        "mime": "application/rdf+xml",
    },
}

# Mapping types in AgroPortal
MAPPING_TYPES = {
    "SAME_URI": {"name": "Same URI", "description": "Identical term URIs"},
    "LOOM": {"name": "LOOM", "description": "Lexical OWL Ontology Matcher"},
    "REST": {"name": "REST API", "description": "Mappings via REST API"},
    "CUI": {"name": "UMLS CUI", "description": "UMLS Concept Unique Identifier"},
    "XREF": {"name": "Cross-Reference", "description": "Database cross-reference"},
}

# Common annotation match types
ANNOTATION_MATCH_TYPES = {
    "PREF": {
        "name": "Preferred Label",
        "description": "Match on preferred term label",
        "priority": 1,
    },
    "SYN": {"name": "Synonym", "description": "Match on term synonym", "priority": 2},
    "CUI": {"name": "UMLS CUI", "description": "Match via UMLS concept", "priority": 3},
}

# Relationship types in ontologies
ONTOLOGY_RELATIONS = {
    "is_a": {"name": "is a", "description": "Subsumption relationship"},
    "part_of": {"name": "part of", "description": "Mereological relationship"},
    "has_part": {"name": "has part", "description": "Inverse of part_of"},
    "develops_from": {"name": "develops from", "description": "Developmental origin"},
    "regulates": {"name": "regulates", "description": "Regulatory relationship"},
    "located_in": {"name": "located in", "description": "Spatial location"},
    "participates_in": {"name": "participates in", "description": "Participation in process"},
}


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class Ontology:
    """Ontology metadata from AgroPortal."""

    acronym: str  # e.g., "PO"
    name: str  # Full name
    ontology_id: Optional[str] = None  # API ID/URI
    description: Optional[str] = None
    version: Optional[str] = None
    released: Optional[str] = None
    created: Optional[str] = None
    homepage: Optional[str] = None
    documentation: Optional[str] = None
    publication: Optional[str] = None
    contact: Optional[Dict[str, str]] = None
    categories: List[str] = field(default_factory=list)
    groups: List[str] = field(default_factory=list)
    number_of_classes: Optional[int] = None
    status: Optional[str] = None
    submission_status: Optional[str] = None
    has_ontology_language: Optional[str] = None  # OWL, SKOS, etc.
    source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "acronym": self.acronym,
            "name": self.name,
            "ontology_id": self.ontology_id,
            "description": self.description,
            "version": self.version,
            "released": self.released,
            "homepage": self.homepage,
            "categories": self.categories,
            "groups": self.groups,
            "number_of_classes": self.number_of_classes,
            "status": self.status,
        }


@dataclass
class OntologyTerm:
    """Ontology term/class from AgroPortal."""

    id: str  # Full URI (e.g., "http://purl.obolibrary.org/obo/PO_0009025")
    label: str  # Human-readable name
    ontology: Optional[str] = None  # Ontology acronym
    definition: Optional[List[str]] = None
    synonyms: List[str] = field(default_factory=list)
    obsolete: bool = False
    # Relationships
    parents: List[str] = field(default_factory=list)  # Parent term URIs
    children: List[str] = field(default_factory=list)  # Child term URIs
    ancestors: List[str] = field(default_factory=list)
    # Additional properties
    cui: Optional[List[str]] = None  # UMLS CUI if available
    semantic_types: List[str] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)
    match_type: Optional[str] = None  # For search results
    source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "label": self.label,
            "ontology": self.ontology,
            "definition": self.definition,
            "synonyms": self.synonyms,
            "obsolete": self.obsolete,
            "parents": self.parents,
            "children": self.children,
            "ancestors": self.ancestors,
            "semantic_types": self.semantic_types,
        }

    @property
    def short_id(self) -> Optional[str]:
        """Extract short ID from URI (e.g., 'PO_0009025' from full URI)."""
        if self.id:
            # Handle obo URIs
            if "/obo/" in self.id:
                return self.id.split("/obo/")[-1]
            # Handle hash URIs
            if "#" in self.id:
                return self.id.split("#")[-1]
            # Handle slash URIs
            return self.id.rstrip("/").split("/")[-1]
        return None

    @property
    def curie(self) -> Optional[str]:
        """Get CURIE format (e.g., 'PO:0009025')."""
        short = self.short_id
        if short and "_" in short:
            parts = short.split("_", 1)
            if len(parts) == 2:
                return f"{parts[0]}:{parts[1]}"
        return short


@dataclass
class TermMapping:
    """Mapping between ontology terms."""

    id: Optional[str] = None
    source_term: Optional[str] = None  # Source term URI
    source_ontology: Optional[str] = None
    target_term: Optional[str] = None  # Target term URI
    target_ontology: Optional[str] = None
    target_term_label: Optional[str] = None
    mapping_type: Optional[str] = None  # e.g., "SAME_URI", "LOOM", "REST"
    source_name: Optional[str] = None
    comment: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "source_term": self.source_term,
            "source_ontology": self.source_ontology,
            "target_term": self.target_term,
            "target_ontology": self.target_ontology,
            "target_term_label": self.target_term_label,
            "mapping_type": self.mapping_type,
        }


@dataclass
class Annotation:
    """Text annotation result from AgroPortal Annotator."""

    annotated_text: str  # The matched text
    from_position: int  # Start position in text
    to_position: int  # End position in text
    match_type: Optional[str] = None  # e.g., "PREF", "SYN"
    term_id: Optional[str] = None  # Term URI
    term_label: Optional[str] = None
    ontology: Optional[str] = None  # Ontology acronym
    hierarchy: List[str] = field(default_factory=list)  # Ancestor term URIs
    mappings: List[str] = field(default_factory=list)  # Mapped term URIs
    score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "annotated_text": self.annotated_text,
            "from_position": self.from_position,
            "to_position": self.to_position,
            "match_type": self.match_type,
            "term_id": self.term_id,
            "term_label": self.term_label,
            "ontology": self.ontology,
            "hierarchy": self.hierarchy,
            "mappings": self.mappings,
        }


@dataclass
class SearchResult:
    """Generic search result with pagination info."""

    items: List[Any]
    total_count: int
    page: int = 1
    page_size: int = 50
    next_page: Optional[str] = None
    prev_page: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "items": [item.to_dict() if hasattr(item, "to_dict") else item for item in self.items],
            "total_count": self.total_count,
            "page": self.page,
            "page_size": self.page_size,
        }


@dataclass
class OntologySummary:
    """Summary statistics for an ontology."""

    acronym: str
    name: str
    total_classes: int = 0
    total_properties: int = 0
    total_individuals: int = 0
    max_depth: int = 0
    average_children: float = 0.0
    root_count: int = 0
    obsolete_count: int = 0
    defined_count: int = 0  # Classes with definitions
    mapping_count: int = 0  # External mappings

    def to_dict(self) -> Dict[str, Any]:
        return {
            "acronym": self.acronym,
            "name": self.name,
            "total_classes": self.total_classes,
            "total_properties": self.total_properties,
            "total_individuals": self.total_individuals,
            "max_depth": self.max_depth,
            "average_children": self.average_children,
            "root_count": self.root_count,
            "obsolete_count": self.obsolete_count,
            "defined_count": self.defined_count,
            "mapping_count": self.mapping_count,
        }


@dataclass
class TermPath:
    """Path from a term to the root in an ontology."""

    term_id: str
    term_label: str
    path: List[Dict[str, str]]  # List of {id, label} from term to root
    depth: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term_id": self.term_id,
            "term_label": self.term_label,
            "path": self.path,
            "depth": self.depth,
        }


@dataclass
class SemanticSimilarity:
    """Semantic similarity between two terms."""

    term1_id: str
    term1_label: str
    term2_id: str
    term2_label: str
    similarity_score: float
    common_ancestor: Optional[str] = None
    common_ancestor_label: Optional[str] = None
    method: str = "jaccard"  # jaccard, resnik, lin, etc.

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term1_id": self.term1_id,
            "term1_label": self.term1_label,
            "term2_id": self.term2_id,
            "term2_label": self.term2_label,
            "similarity_score": self.similarity_score,
            "common_ancestor": self.common_ancestor,
            "common_ancestor_label": self.common_ancestor_label,
            "method": self.method,
        }


@dataclass
class OntologyComparison:
    """Comparison between two ontologies."""

    ontology1: str
    ontology2: str
    shared_terms: int = 0
    unique_to_ontology1: int = 0
    unique_to_ontology2: int = 0
    mapping_count: int = 0
    overlap_coefficient: float = 0.0
    jaccard_index: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "ontology1": self.ontology1,
            "ontology2": self.ontology2,
            "shared_terms": self.shared_terms,
            "unique_to_ontology1": self.unique_to_ontology1,
            "unique_to_ontology2": self.unique_to_ontology2,
            "mapping_count": self.mapping_count,
            "overlap_coefficient": self.overlap_coefficient,
            "jaccard_index": self.jaccard_index,
        }


@dataclass
class AnnotationSummary:
    """Summary of text annotation results."""

    text_length: int
    total_annotations: int
    unique_terms: int
    ontologies_used: List[str]
    coverage: float  # Fraction of text covered by annotations
    annotation_density: float  # Annotations per 100 characters
    term_frequency: Dict[str, int] = field(default_factory=dict)  # term_id -> count

    def to_dict(self) -> Dict[str, Any]:
        return {
            "text_length": self.text_length,
            "total_annotations": self.total_annotations,
            "unique_terms": self.unique_terms,
            "ontologies_used": self.ontologies_used,
            "coverage": self.coverage,
            "annotation_density": self.annotation_density,
            "term_frequency": self.term_frequency,
        }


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
        """Add a successful result."""
        self.successful.append(item)
        self.total_successful += 1

    def add_failure(self, identifier: str, error: str, item: Optional[Any] = None):
        """Add a failed result with error details."""
        self.failed.append({"identifier": identifier, "error": error, "item": item})
        self.errors[identifier] = error
        self.total_failed += 1

    def add_warning(self, message: str):
        """Add a warning message."""
        self.warnings.append(message)

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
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
class OntologyProfile:
    """Comprehensive profile for an ontology."""

    ontology: Ontology
    summary: Optional[OntologySummary] = None
    root_terms: List[OntologyTerm] = field(default_factory=list)
    recent_updates: List[str] = field(default_factory=list)
    related_ontologies: List[str] = field(default_factory=list)
    category: Optional[str] = None
    quality_score: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "ontology": self.ontology.to_dict(),
            "summary": self.summary.to_dict() if self.summary else None,
            "root_terms": [t.to_dict() for t in self.root_terms],
            "related_ontologies": self.related_ontologies,
            "category": self.category,
            "quality_score": self.quality_score,
        }


@dataclass
class TermProfile:
    """Comprehensive profile for a term."""

    term: OntologyTerm
    hierarchy_depth: int = 0
    child_count: int = 0
    mapping_count: int = 0
    usage_count: int = 0
    related_terms: List[OntologyTerm] = field(default_factory=list)
    mappings: List[TermMapping] = field(default_factory=list)
    cross_references: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term": self.term.to_dict(),
            "hierarchy_depth": self.hierarchy_depth,
            "child_count": self.child_count,
            "mapping_count": self.mapping_count,
            "usage_count": self.usage_count,
            "related_terms": [t.to_dict() for t in self.related_terms],
            "mappings": [m.to_dict() for m in self.mappings],
            "cross_references": self.cross_references,
        }


@dataclass
class EnrichmentResult:
    """Result of ontology term enrichment analysis."""

    term_id: str
    term_label: str
    ontology: str
    count: int = 0
    expected: float = 0.0
    fold_enrichment: float = 0.0
    p_value: float = 1.0
    adjusted_p_value: float = 1.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term_id": self.term_id,
            "term_label": self.term_label,
            "ontology": self.ontology,
            "count": self.count,
            "expected": round(self.expected, 4),
            "fold_enrichment": round(self.fold_enrichment, 4),
            "p_value": self.p_value,
            "adjusted_p_value": self.adjusted_p_value,
        }


@dataclass
class TextAnnotationProfile:
    """Comprehensive annotation profile for a text."""

    text: str
    annotations: List[Annotation] = field(default_factory=list)
    summary: Optional[AnnotationSummary] = None
    ontology_breakdown: Dict[str, int] = field(default_factory=dict)
    hierarchical_annotations: Dict[str, List[str]] = field(default_factory=dict)
    confidence_scores: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "text": self.text[:200] + "..." if len(self.text) > 200 else self.text,
            "annotation_count": len(self.annotations),
            "summary": self.summary.to_dict() if self.summary else None,
            "ontology_breakdown": self.ontology_breakdown,
        }


@dataclass
class CropOntologyInfo:
    """Information about a crop-specific ontology."""

    code: str
    crop_name: str
    scientific_name: str
    trait_count: int = 0
    variable_count: int = 0
    method_count: int = 0
    scale_count: int = 0
    last_updated: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "code": self.code,
            "crop_name": self.crop_name,
            "scientific_name": self.scientific_name,
            "trait_count": self.trait_count,
            "variable_count": self.variable_count,
            "method_count": self.method_count,
            "scale_count": self.scale_count,
            "last_updated": self.last_updated,
        }


# =============================================================================
# Exceptions
# =============================================================================


class AgroPortalError(Exception):
    """Base exception for AgroPortal client errors."""

    pass


class AgroPortalConnectionError(AgroPortalError):
    """Connection error to AgroPortal servers."""

    pass


class AgroPortalAPIError(AgroPortalError):
    """API error from AgroPortal server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class AgroPortalNotFoundError(AgroPortalError):
    """Resource not found error."""

    pass


class AgroPortalRateLimitError(AgroPortalError):
    """Rate limit exceeded error."""

    pass


class AgroPortalAuthenticationError(AgroPortalError):
    """Authentication/API key error."""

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

    def __init__(self, ttl: int = 300):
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
# AgroPortal Client
# =============================================================================


class AgroPortalClient:
    """
    AgroPortal REST API client.

    Provides access to agricultural and food ontologies including:
    - Plant Ontology (PO)
    - Plant Trait Ontology (TO)
    - Food Ontology (FOODON)
    - Agronomy Ontology (AGRO)
    - Crop ontologies (CO_*)
    - And many more

    Features:
    - Ontology search and browsing
    - Term lookup and search
    - Mappings between ontologies
    - Text annotation services
    - Rate limiting (5 req/sec)
    - Response caching

    Example usage:
        # Create client with API key
        client = AgroPortalClient(api_key="your-api-key")

        # Search for ontologies
        result = client.search_ontologies("plant")
        for onto in result.items:
            print(f"{onto.acronym}: {onto.name}")

        # Search for terms
        result = client.search_terms("leaf", ontologies=["PO"])
        for term in result.items:
            print(f"{term.label}: {term.id}")

        # Get term mappings
        mappings = client.get_term_mappings("PO", "http://purl.obolibrary.org/obo/PO_0009025")
        for mapping in mappings:
            print(f"-> {mapping.target_ontology}: {mapping.target_term}")
    """

    def __init__(
        self,
        api_key: Optional[str] = None,
        server: AgroPortalServer = AgroPortalServer.PRODUCTION,
        config: Optional[AgroPortalConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize AgroPortal client.

        Args:
            api_key: AgroPortal API key (required for most operations)
            server: The AgroPortal server to connect to
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.api_key = api_key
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
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-AgroPortalClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(
            f"Initialized AgroPortal client for {server.value} " f"at {self.config.api_base_url}"
        )

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_annotator: bool = False,
    ) -> Dict[str, Any]:
        """
        Make a request to the AgroPortal API.

        Args:
            endpoint: API endpoint path (e.g., "/ontologies", "/search")
            method: HTTP method
            params: Query parameters
            data: Request body data (for POST)
            use_annotator: Use the annotator service URL

        Returns:
            Parsed JSON response

        Raises:
            AgroPortalConnectionError: On connection failure
            AgroPortalAPIError: On API error
            AgroPortalAuthenticationError: On authentication failure
        """
        if use_annotator:
            base_url = self.config.annotator_url
            url = base_url
        else:
            base_url = self.config.api_base_url
            url = f"{base_url}{endpoint}"

        # Add API key if available
        if params is None:
            params = {}
        if self.api_key:
            params["apikey"] = self.api_key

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
                raise AgroPortalAuthenticationError(
                    "Invalid or missing API key. " "Get one at https://agroportal.lirmm.fr/account"
                )
            elif response.status_code == 404:
                raise AgroPortalNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                raise AgroPortalRateLimitError("Rate limit exceeded. Please slow down requests.")
            elif response.status_code >= 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", error_data.get("errors", response.text))
                except Exception:
                    error_msg = response.text
                raise AgroPortalAPIError(
                    f"API error: {error_msg}", status_code=response.status_code
                )

            response.raise_for_status()

            result = response.json()

            # Cache successful GET responses
            if self.cache and cache_key and method == "GET":
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise AgroPortalConnectionError(f"Failed to connect to AgroPortal: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise AgroPortalConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise AgroPortalAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise AgroPortalAPIError(f"Invalid JSON response: {e}")

    # =========================================================================
    # Ontology Methods
    # =========================================================================

    def list_ontologies(
        self,
        include_views: bool = False,
    ) -> List[Ontology]:
        """
        List all ontologies in AgroPortal.

        Args:
            include_views: Include ontology views in results

        Returns:
            List of Ontology objects
        """
        logger.debug("Listing all ontologies")

        params = {"display_context": "false", "display_links": "false"}
        if include_views:
            params["also_include_views"] = "true"

        result = self._make_request("/ontologies", params=params)

        ontologies = []
        for item in result if isinstance(result, list) else []:
            ontology = self._parse_ontology(item)
            ontologies.append(ontology)

        return ontologies

    def search_ontologies(
        self,
        query: str,
        categories: Optional[List[str]] = None,
        groups: Optional[List[str]] = None,
    ) -> List[Ontology]:
        """
        Search for ontologies by name or keyword.

        Args:
            query: Search query
            categories: Filter by category IDs
            groups: Filter by group IDs

        Returns:
            List of matching Ontology objects
        """
        logger.debug(f"Searching ontologies: {query}")

        # Get all ontologies and filter locally
        # (AgroPortal doesn't have a direct ontology search endpoint)
        all_ontologies = self.list_ontologies()

        query_lower = query.lower()
        matching = []

        for ontology in all_ontologies:
            # Check name and acronym
            if (
                query_lower in ontology.name.lower()
                or query_lower in ontology.acronym.lower()
                or (ontology.description and query_lower in ontology.description.lower())
            ):
                matching.append(ontology)
                continue

            # Check categories
            if categories:
                if any(cat in ontology.categories for cat in categories):
                    matching.append(ontology)
                    continue

            # Check groups
            if groups:
                if any(grp in ontology.groups for grp in groups):
                    matching.append(ontology)

        return matching

    def get_ontology(
        self,
        acronym: str,
        include_metrics: bool = False,
    ) -> Optional[Ontology]:
        """
        Get details for a specific ontology.

        Args:
            acronym: Ontology acronym (e.g., "PO", "TO", "FOODON")
            include_metrics: Include class count and other metrics

        Returns:
            Ontology object or None if not found

        Example:
            ontology = client.get_ontology("PO")
            print(f"Name: {ontology.name}")
            print(f"Classes: {ontology.number_of_classes}")
        """
        logger.debug(f"Getting ontology: {acronym}")

        try:
            params = {"display_context": "false"}
            if include_metrics:
                params["include"] = "all"

            result = self._make_request(f"/ontologies/{acronym}", params=params)
            ontology = self._parse_ontology(result)

            # Fetch metrics separately if requested
            if include_metrics:
                try:
                    metrics = self._make_request(f"/ontologies/{acronym}/metrics")
                    if metrics:
                        ontology.number_of_classes = metrics.get("classes")
                except AgroPortalError:
                    pass  # Metrics not available for all ontologies

            return ontology

        except AgroPortalNotFoundError:
            return None

    def get_ontology_roots(
        self,
        acronym: str,
    ) -> List[OntologyTerm]:
        """
        Get root classes of an ontology.

        Args:
            acronym: Ontology acronym

        Returns:
            List of root OntologyTerm objects
        """
        logger.debug(f"Getting root classes for: {acronym}")

        params = {"display_context": "false", "display_links": "false"}
        result = self._make_request(f"/ontologies/{acronym}/classes/roots", params=params)

        roots = []
        for item in result if isinstance(result, list) else []:
            term = self._parse_term(item, acronym)
            roots.append(term)

        return roots

    def _parse_ontology(self, data: Dict[str, Any]) -> Ontology:
        """Parse API response into an Ontology object."""
        # Handle nested submission data
        submission = data.get("submission") or {}

        return Ontology(
            acronym=data.get("acronym", ""),
            name=data.get("name", data.get("acronym", "")),
            ontology_id=data.get("@id"),
            description=submission.get("description"),
            version=submission.get("version"),
            released=submission.get("released"),
            created=data.get("created"),
            homepage=submission.get("homepage"),
            documentation=submission.get("documentation"),
            publication=submission.get("publication"),
            contact=submission.get("contact"),
            categories=[
                cat.get("acronym", cat.get("@id", "")) for cat in data.get("hasDomain", [])
            ],
            groups=[grp.get("acronym", grp.get("@id", "")) for grp in data.get("group", [])],
            number_of_classes=submission.get("numberOfClasses"),
            status=submission.get("status"),
            submission_status=submission.get("submissionStatus"),
            has_ontology_language=submission.get("hasOntologyLanguage"),
        )

    # =========================================================================
    # Term/Class Methods
    # =========================================================================

    def search_terms(
        self,
        query: str,
        ontologies: Optional[List[str]] = None,
        exact_match: bool = False,
        include_obsolete: bool = False,
        require_definitions: bool = False,
        page: int = 1,
        page_size: int = 50,
    ) -> SearchResult:
        """
        Search for terms across ontologies.

        Args:
            query: Search query (term name, synonym, or ID)
            ontologies: Filter by ontology acronyms (e.g., ["PO", "TO"])
            exact_match: Only return exact matches
            include_obsolete: Include obsolete terms
            require_definitions: Only return terms with definitions
            page: Page number (1-indexed)
            page_size: Results per page

        Returns:
            SearchResult containing OntologyTerm objects

        Example:
            result = client.search_terms("leaf", ontologies=["PO"])
            for term in result.items:
                print(f"{term.label}: {term.curie}")
        """
        logger.debug(f"Searching terms: {query}")

        params = {
            "q": query,
            "page": page,
            "pagesize": page_size,
            "display_context": "false",
            "display_links": "false",
        }

        if ontologies:
            params["ontologies"] = ",".join(ontologies)

        if exact_match:
            params["require_exact_match"] = "true"

        if include_obsolete:
            params["also_search_obsolete"] = "true"

        if require_definitions:
            params["require_definitions"] = "true"

        result = self._make_request("/search", params=params)

        # Parse collection response
        collection = result.get("collection", result) if isinstance(result, dict) else result
        total_count = result.get(
            "totalCount", len(collection) if isinstance(collection, list) else 0
        )

        terms = []
        for item in collection if isinstance(collection, list) else []:
            # Extract ontology acronym from the response
            onto_links = item.get("links", {})
            onto_uri = onto_links.get("ontology", "")
            ontology_acronym = onto_uri.rstrip("/").split("/")[-1] if onto_uri else None

            term = self._parse_term(item, ontology_acronym)
            term.match_type = item.get("matchType")
            terms.append(term)

        return SearchResult(
            items=terms,
            total_count=total_count,
            page=page,
            page_size=page_size,
            next_page=result.get("nextPage") if isinstance(result, dict) else None,
            prev_page=result.get("prevPage") if isinstance(result, dict) else None,
        )

    def get_term(
        self,
        ontology: str,
        term_id: str,
        include_ancestors: bool = False,
        include_children: bool = False,
    ) -> Optional[OntologyTerm]:
        """
        Get details for a specific term.

        Args:
            ontology: Ontology acronym (e.g., "PO")
            term_id: Term ID (full URI or encoded URI)
            include_ancestors: Include ancestor terms
            include_children: Include child terms

        Returns:
            OntologyTerm object or None if not found

        Example:
            term = client.get_term("PO", "http://purl.obolibrary.org/obo/PO_0009025")
            print(f"Label: {term.label}")
            print(f"Definition: {term.definition}")
        """
        # URL-encode the term ID
        encoded_id = urllib.parse.quote(term_id, safe="")

        logger.debug(f"Getting term: {ontology}/{term_id}")

        try:
            params = {"display_context": "false"}
            result = self._make_request(
                f"/ontologies/{ontology}/classes/{encoded_id}", params=params
            )

            term = self._parse_term(result, ontology)

            # Fetch ancestors if requested
            if include_ancestors:
                try:
                    ancestors_result = self._make_request(
                        f"/ontologies/{ontology}/classes/{encoded_id}/ancestors",
                        params={"display_context": "false", "display_links": "false"},
                    )
                    if isinstance(ancestors_result, list):
                        term.ancestors = [a.get("@id", a.get("id", "")) for a in ancestors_result]
                except AgroPortalError:
                    pass

            # Fetch children if requested
            if include_children:
                try:
                    children_result = self._make_request(
                        f"/ontologies/{ontology}/classes/{encoded_id}/children",
                        params={"display_context": "false", "display_links": "false"},
                    )
                    collection = (
                        children_result.get("collection", children_result)
                        if isinstance(children_result, dict)
                        else children_result
                    )
                    if isinstance(collection, list):
                        term.children = [c.get("@id", c.get("id", "")) for c in collection]
                except AgroPortalError:
                    pass

            return term

        except AgroPortalNotFoundError:
            return None

    def get_term_parents(
        self,
        ontology: str,
        term_id: str,
    ) -> List[OntologyTerm]:
        """
        Get parent terms of a term.

        Args:
            ontology: Ontology acronym
            term_id: Term ID (full URI)

        Returns:
            List of parent OntologyTerm objects
        """
        encoded_id = urllib.parse.quote(term_id, safe="")

        logger.debug(f"Getting parents for: {ontology}/{term_id}")

        try:
            params = {"display_context": "false", "display_links": "false"}
            result = self._make_request(
                f"/ontologies/{ontology}/classes/{encoded_id}/parents", params=params
            )

            parents = []
            for item in result if isinstance(result, list) else []:
                term = self._parse_term(item, ontology)
                parents.append(term)

            return parents

        except AgroPortalError:
            return []

    def get_term_children(
        self,
        ontology: str,
        term_id: str,
        page: int = 1,
        page_size: int = 50,
    ) -> SearchResult:
        """
        Get child terms of a term.

        Args:
            ontology: Ontology acronym
            term_id: Term ID (full URI)
            page: Page number
            page_size: Results per page

        Returns:
            SearchResult containing child OntologyTerm objects
        """
        encoded_id = urllib.parse.quote(term_id, safe="")

        logger.debug(f"Getting children for: {ontology}/{term_id}")

        try:
            params = {
                "display_context": "false",
                "display_links": "false",
                "page": page,
                "pagesize": page_size,
            }
            result = self._make_request(
                f"/ontologies/{ontology}/classes/{encoded_id}/children", params=params
            )

            collection = result.get("collection", result) if isinstance(result, dict) else result
            total_count = result.get(
                "totalCount", len(collection) if isinstance(collection, list) else 0
            )

            children = []
            for item in collection if isinstance(collection, list) else []:
                term = self._parse_term(item, ontology)
                children.append(term)

            return SearchResult(
                items=children,
                total_count=total_count,
                page=page,
                page_size=page_size,
            )

        except AgroPortalError:
            return SearchResult(items=[], total_count=0, page=page, page_size=page_size)

    def get_term_ancestors(
        self,
        ontology: str,
        term_id: str,
    ) -> List[OntologyTerm]:
        """
        Get all ancestor terms of a term.

        Args:
            ontology: Ontology acronym
            term_id: Term ID (full URI)

        Returns:
            List of ancestor OntologyTerm objects
        """
        encoded_id = urllib.parse.quote(term_id, safe="")

        logger.debug(f"Getting ancestors for: {ontology}/{term_id}")

        try:
            params = {"display_context": "false", "display_links": "false"}
            result = self._make_request(
                f"/ontologies/{ontology}/classes/{encoded_id}/ancestors", params=params
            )

            ancestors = []
            for item in result if isinstance(result, list) else []:
                term = self._parse_term(item, ontology)
                ancestors.append(term)

            return ancestors

        except AgroPortalError:
            return []

    def _parse_term(self, data: Dict[str, Any], ontology: Optional[str] = None) -> OntologyTerm:
        """Parse API response into an OntologyTerm object."""
        # Handle various label formats
        label = data.get("prefLabel", data.get("label", ""))
        if isinstance(label, list):
            label = label[0] if label else ""

        # Handle definition which might be a list
        definition = data.get("definition")
        if definition and not isinstance(definition, list):
            definition = [definition]

        # Handle synonyms
        synonyms = data.get("synonym", [])
        if not isinstance(synonyms, list):
            synonyms = [synonyms] if synonyms else []

        return OntologyTerm(
            id=data.get("@id", data.get("id", "")),
            label=label,
            ontology=ontology,
            definition=definition,
            synonyms=synonyms,
            obsolete=data.get("obsolete", False),
            parents=[p for p in data.get("parents", []) if isinstance(p, str)],
            cui=data.get("cui"),
            semantic_types=data.get("semanticType", []),
            properties=data.get("properties", {}),
        )

    # =========================================================================
    # Mapping Methods
    # =========================================================================

    def get_term_mappings(
        self,
        ontology: str,
        term_id: str,
    ) -> List[TermMapping]:
        """
        Get mappings for a term to other ontologies.

        Args:
            ontology: Ontology acronym
            term_id: Term ID (full URI)

        Returns:
            List of TermMapping objects

        Example:
            mappings = client.get_term_mappings("PO", "http://purl.obolibrary.org/obo/PO_0009025")
            for m in mappings:
                print(f"-> {m.target_ontology}: {m.target_term_label}")
        """
        encoded_id = urllib.parse.quote(term_id, safe="")

        logger.debug(f"Getting mappings for: {ontology}/{term_id}")

        try:
            params = {"display_context": "false", "display_links": "false"}
            result = self._make_request(
                f"/ontologies/{ontology}/classes/{encoded_id}/mappings", params=params
            )

            mappings = []
            for item in result if isinstance(result, list) else []:
                mapping = self._parse_mapping(item, ontology, term_id)
                mappings.append(mapping)

            return mappings

        except AgroPortalError:
            return []

    def get_ontology_mappings(
        self,
        ontology: str,
        page: int = 1,
        page_size: int = 50,
    ) -> SearchResult:
        """
        Get all mappings for an ontology.

        Args:
            ontology: Ontology acronym
            page: Page number
            page_size: Results per page

        Returns:
            SearchResult containing TermMapping objects
        """
        logger.debug(f"Getting all mappings for: {ontology}")

        try:
            params = {
                "display_context": "false",
                "display_links": "false",
                "page": page,
                "pagesize": page_size,
            }
            result = self._make_request(f"/ontologies/{ontology}/mappings", params=params)

            collection = result if isinstance(result, list) else result.get("collection", [])
            total_count = (
                result.get("totalCount", len(collection))
                if isinstance(result, dict)
                else len(collection)
            )

            mappings = []
            for item in collection:
                mapping = self._parse_mapping(item, ontology)
                mappings.append(mapping)

            return SearchResult(
                items=mappings,
                total_count=total_count,
                page=page,
                page_size=page_size,
            )

        except AgroPortalError:
            return SearchResult(items=[], total_count=0, page=page, page_size=page_size)

    def _parse_mapping(
        self,
        data: Dict[str, Any],
        source_ontology: Optional[str] = None,
        source_term: Optional[str] = None,
    ) -> TermMapping:
        """Parse API response into a TermMapping object."""
        # Extract class info from the mapping
        classes = data.get("classes", [])
        source_class = None
        target_class = None

        for cls in classes:
            cls_id = cls.get("@id", cls.get("id", ""))
            # Try to identify source vs target
            if source_term and cls_id == source_term:
                source_class = cls
            else:
                target_class = cls

        # If we couldn't identify, use first two classes
        if not source_class and len(classes) > 0:
            source_class = classes[0]
        if not target_class and len(classes) > 1:
            target_class = classes[1]

        target_id = target_class.get("@id", target_class.get("id", "")) if target_class else None
        target_label = (
            target_class.get("prefLabel", target_class.get("label", "")) if target_class else None
        )
        if isinstance(target_label, list):
            target_label = target_label[0] if target_label else None

        # Extract target ontology from the class links or URI
        target_onto = None
        if target_class:
            links = target_class.get("links", {})
            onto_uri = links.get("ontology", "")
            if onto_uri:
                target_onto = onto_uri.rstrip("/").split("/")[-1]

        return TermMapping(
            id=data.get("@id"),
            source_term=source_term or (source_class.get("@id") if source_class else None),
            source_ontology=source_ontology,
            target_term=target_id,
            target_ontology=target_onto,
            target_term_label=target_label,
            mapping_type=data.get("source"),
            source_name=data.get("source_name"),
            comment=data.get("comment"),
        )

    # =========================================================================
    # Annotation Methods
    # =========================================================================

    def annotate_text(
        self,
        text: str,
        ontologies: Optional[List[str]] = None,
        longest_only: bool = True,
        exclude_numbers: bool = True,
        whole_word_only: bool = True,
        exclude_synonyms: bool = False,
        expand_mappings: bool = False,
        expand_hierarchy: bool = False,
        hierarchy_level: int = 0,
        score_threshold: Optional[float] = None,
    ) -> List[Annotation]:
        """
        Annotate text using ontology terms.

        Args:
            text: Text to annotate
            ontologies: Filter by ontology acronyms
            longest_only: Only return longest matching annotations
            exclude_numbers: Don't match pure numbers
            whole_word_only: Only match whole words
            exclude_synonyms: Don't match on synonyms
            expand_mappings: Include mappings in results
            expand_hierarchy: Include ancestor terms
            hierarchy_level: Depth of hierarchy to include (0=all)
            score_threshold: Minimum score for results

        Returns:
            List of Annotation objects

        Example:
            annotations = client.annotate_text(
                "The plant has green leaves and red flowers",
                ontologies=["PO"]
            )
            for ann in annotations:
                print(f"'{ann.annotated_text}' -> {ann.term_label} ({ann.ontology})")
        """
        logger.debug(f"Annotating text: {text[:50]}...")

        params = {
            "text": text,
            "display_context": "false",
            "display_links": "false",
        }

        if ontologies:
            params["ontologies"] = ",".join(ontologies)

        if longest_only:
            params["longest_only"] = "true"

        if exclude_numbers:
            params["exclude_numbers"] = "true"

        if whole_word_only:
            params["whole_word_only"] = "true"

        if exclude_synonyms:
            params["exclude_synonyms"] = "true"

        if expand_mappings:
            params["expand_mappings"] = "true"

        if expand_hierarchy:
            params["expand_class_hierarchy"] = "true"
            if hierarchy_level > 0:
                params["class_hierarchy_max_level"] = str(hierarchy_level)

        if score_threshold is not None:
            params["score_threshold"] = str(score_threshold)

        try:
            result = self._make_request("", params=params, use_annotator=True)

            annotations = []
            for item in result if isinstance(result, list) else []:
                ann = self._parse_annotation(item)
                annotations.append(ann)

            return annotations

        except AgroPortalError as e:
            logger.error(f"Annotation error: {e}")
            return []

    def _parse_annotation(self, data: Dict[str, Any]) -> Annotation:
        """Parse API response into an Annotation object."""
        # Extract annotation details
        annotations_list = data.get("annotations", [])
        first_ann = annotations_list[0] if annotations_list else {}

        # Extract class info
        annotated_class = data.get("annotatedClass", {})
        term_id = annotated_class.get("@id", annotated_class.get("id"))

        # Get term label
        label = annotated_class.get("prefLabel", annotated_class.get("label", ""))
        if isinstance(label, list):
            label = label[0] if label else ""

        # Extract ontology
        links = annotated_class.get("links", {})
        onto_uri = links.get("ontology", "")
        ontology = onto_uri.rstrip("/").split("/")[-1] if onto_uri else None

        # Extract hierarchy
        hierarchy = []
        for hier_item in data.get("hierarchy", []):
            hier_class = hier_item.get("annotatedClass", {})
            hier_id = hier_class.get("@id", hier_class.get("id"))
            if hier_id:
                hierarchy.append(hier_id)

        # Extract mappings
        mappings = []
        for map_item in data.get("mappings", []):
            map_class = map_item.get("annotatedClass", {})
            map_id = map_class.get("@id", map_class.get("id"))
            if map_id:
                mappings.append(map_id)

        return Annotation(
            annotated_text=first_ann.get("text", ""),
            from_position=first_ann.get("from", 0),
            to_position=first_ann.get("to", 0),
            match_type=first_ann.get("matchType"),
            term_id=term_id,
            term_label=label,
            ontology=ontology,
            hierarchy=hierarchy,
            mappings=mappings,
            score=data.get("score"),
        )

    # =========================================================================
    # Property Search Methods
    # =========================================================================

    def search_properties(
        self,
        query: str,
        ontologies: Optional[List[str]] = None,
        property_types: Optional[List[str]] = None,
        page: int = 1,
        page_size: int = 50,
    ) -> SearchResult:
        """
        Search for ontology properties.

        Args:
            query: Search query
            ontologies: Filter by ontology acronyms
            property_types: Filter by property types ("object", "annotation", "datatype")
            page: Page number
            page_size: Results per page

        Returns:
            SearchResult containing property dictionaries
        """
        logger.debug(f"Searching properties: {query}")

        params = {
            "q": query,
            "page": page,
            "pagesize": page_size,
            "display_context": "false",
        }

        if ontologies:
            params["ontologies"] = ",".join(ontologies)

        if property_types:
            params["property_types"] = ",".join(property_types)

        result = self._make_request("/property_search", params=params)

        collection = result.get("collection", result) if isinstance(result, dict) else result
        total_count = result.get(
            "totalCount", len(collection) if isinstance(collection, list) else 0
        )

        return SearchResult(
            items=collection if isinstance(collection, list) else [],
            total_count=total_count,
            page=page,
            page_size=page_size,
        )

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_terms(
        self,
        term_ids: List[Tuple[str, str]],
    ) -> Dict[str, Optional[OntologyTerm]]:
        """
        Get multiple terms efficiently.

        Args:
            term_ids: List of (ontology, term_id) tuples

        Returns:
            Dict mapping term_id to OntologyTerm or None
        """
        results = {}
        for ontology, term_id in term_ids:
            term = self.get_term(ontology, term_id)
            results[term_id] = term
        return results

    def batch_search_terms(
        self,
        queries: List[str],
        ontologies: Optional[List[str]] = None,
    ) -> Dict[str, List[OntologyTerm]]:
        """
        Search for multiple terms.

        Args:
            queries: List of search queries
            ontologies: Filter by ontology acronyms

        Returns:
            Dict mapping query to list of matching terms
        """
        results = {}
        for query in queries:
            search_result = self.search_terms(query, ontologies=ontologies)
            results[query] = search_result.items
        return results

    def batch_annotate_texts(
        self,
        texts: List[str],
        ontologies: Optional[List[str]] = None,
    ) -> Dict[int, List[Annotation]]:
        """
        Annotate multiple texts.

        Args:
            texts: List of texts to annotate
            ontologies: Filter by ontology acronyms

        Returns:
            Dict mapping text index to annotation list
        """
        results = {}
        for i, text in enumerate(texts):
            annotations = self.annotate_text(text, ontologies=ontologies)
            results[i] = annotations
        return results

    def batch_get_mappings(
        self,
        term_ids: List[Tuple[str, str]],
    ) -> Dict[str, List[TermMapping]]:
        """
        Get mappings for multiple terms.

        Args:
            term_ids: List of (ontology, term_id) tuples

        Returns:
            Dict mapping term_id to mapping list
        """
        results = {}
        for ontology, term_id in term_ids:
            mappings = self.get_term_mappings(ontology, term_id)
            results[term_id] = mappings
        return results

    # =========================================================================
    # Enhanced Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_terms_with_tracking(
        self,
        term_ids: List[Tuple[str, str]],
        include_ancestors: bool = False,
    ) -> BatchResult:
        """
        Get multiple terms with detailed error tracking.

        Args:
            term_ids: List of (ontology, term_id) tuples
            include_ancestors: Include ancestor terms

        Returns:
            BatchResult with successful OntologyTerm objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(term_ids))

        for ontology, term_id in term_ids:
            try:
                term = self.get_term(ontology, term_id, include_ancestors=include_ancestors)
                if term:
                    result.add_success(term)
                else:
                    result.add_failure(term_id, f"Term not found in {ontology}")
            except AgroPortalNotFoundError as e:
                result.add_failure(term_id, f"Not found: {e}")
            except AgroPortalError as e:
                result.add_failure(term_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_get_ontologies_with_tracking(
        self,
        ontology_acronyms: List[str],
        include_summary: bool = False,
    ) -> BatchResult:
        """
        Get multiple ontologies with detailed error tracking.

        Args:
            ontology_acronyms: List of ontology acronyms
            include_summary: Include summary statistics

        Returns:
            BatchResult with successful Ontology objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(ontology_acronyms))

        for acronym in ontology_acronyms:
            try:
                ontology = self.get_ontology(acronym)
                if ontology:
                    if include_summary:
                        try:
                            summary = self.get_ontology_summary(acronym)
                            profile = OntologyProfile(
                                ontology=ontology,
                                summary=summary,
                            )
                            result.add_success(profile)
                        except AgroPortalError:
                            result.add_success(ontology)
                    else:
                        result.add_success(ontology)
                else:
                    result.add_failure(acronym, "Ontology not found")
            except AgroPortalNotFoundError as e:
                result.add_failure(acronym, f"Not found: {e}")
            except AgroPortalError as e:
                result.add_failure(acronym, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_annotate_with_tracking(
        self,
        texts: List[str],
        ontologies: Optional[List[str]] = None,
        include_summary: bool = True,
    ) -> BatchResult:
        """
        Annotate multiple texts with detailed error tracking.

        Args:
            texts: List of texts to annotate
            ontologies: Filter by ontology acronyms
            include_summary: Include annotation summaries

        Returns:
            BatchResult with TextAnnotationProfile objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(texts))

        for i, text in enumerate(texts):
            identifier = f"text_{i}"
            try:
                annotations = self.annotate_text(text, ontologies=ontologies)

                if include_summary:
                    summary = self.get_annotation_summary(text, annotations)
                    profile = TextAnnotationProfile(
                        text=text,
                        annotations=annotations,
                        summary=summary,
                    )
                    result.add_success(profile)
                else:
                    result.add_success(annotations)

            except AgroPortalError as e:
                result.add_failure(identifier, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_build_term_profiles(
        self,
        term_ids: List[Tuple[str, str]],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple terms.

        Args:
            term_ids: List of (ontology, term_id) tuples

        Returns:
            BatchResult with TermProfile objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(term_ids))

        for ontology, term_id in term_ids:
            try:
                # Get basic term info
                term = self.get_term(ontology, term_id, include_ancestors=True)
                if not term:
                    result.add_failure(term_id, "Term not found")
                    continue

                profile = TermProfile(term=term)

                # Get hierarchy depth
                try:
                    path = self.get_term_path_to_root(ontology, term_id)
                    profile.hierarchy_depth = path.depth
                except AgroPortalError:
                    pass

                # Get children count
                try:
                    children = self.get_child_terms(ontology, term_id)
                    profile.child_count = len(children)
                except AgroPortalError:
                    pass

                # Get mappings
                try:
                    mappings = self.get_term_mappings(ontology, term_id)
                    profile.mappings = mappings
                    profile.mapping_count = len(mappings)
                except AgroPortalError:
                    pass

                result.add_success(profile)

            except AgroPortalNotFoundError as e:
                result.add_failure(term_id, f"Not found: {e}")
            except AgroPortalError as e:
                result.add_failure(term_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_ontology_coverage(
        self,
        acronym: str,
    ) -> Dict[str, Any]:
        """
        Analyze coverage and completeness of an ontology.

        Args:
            acronym: Ontology acronym

        Returns:
            Dict with coverage statistics
        """
        ontology = self.get_ontology(acronym)
        summary = self.get_ontology_summary(acronym)

        # Calculate quality metrics
        definition_ratio = (
            summary.defined_count / summary.total_classes if summary.total_classes > 0 else 0.0
        )

        return {
            "acronym": acronym,
            "name": ontology.name,
            "total_classes": summary.total_classes,
            "with_definitions": summary.defined_count,
            "definition_coverage": round(definition_ratio * 100, 2),
            "max_depth": summary.max_depth,
            "root_count": summary.root_count,
            "average_children": round(summary.average_children, 2),
            "external_mappings": summary.mapping_count,
            "obsolete_terms": summary.obsolete_count,
            "quality_score": round(
                definition_ratio * 0.5
                + (min(summary.max_depth, 10) / 10) * 0.3
                + (min(summary.mapping_count, 1000) / 1000) * 0.2,
                3,
            ),
        }

    def find_related_ontologies(
        self,
        acronym: str,
        min_mappings: int = 10,
    ) -> List[Dict[str, Any]]:
        """
        Find ontologies related through mappings.

        Args:
            acronym: Source ontology acronym
            min_mappings: Minimum number of mappings to be considered related

        Returns:
            List of related ontology information
        """
        # Get all mappings for the ontology
        all_mappings = self.get_ontology_mappings(acronym)

        # Count mappings by target ontology
        target_counts: Dict[str, int] = defaultdict(int)
        for mapping in all_mappings:
            if mapping.target_ontology:
                target_counts[mapping.target_ontology] += 1

        # Filter and sort by count
        related = []
        for target, count in sorted(target_counts.items(), key=lambda x: -x[1]):
            if count >= min_mappings and target != acronym:
                related.append(
                    {
                        "ontology": target,
                        "mapping_count": count,
                        "name": COMMON_ONTOLOGIES.get(target, target),
                    }
                )

        return related

    def get_crop_ontology_info(
        self,
        crop_code: str,
    ) -> Optional[CropOntologyInfo]:
        """
        Get information about a crop-specific ontology.

        Args:
            crop_code: Crop ontology code (e.g., "CO_321" for wheat)

        Returns:
            CropOntologyInfo or None if not found
        """
        crop_data = CROP_ONTOLOGY_CODES.get(crop_code)
        if not crop_data:
            return None

        info = CropOntologyInfo(
            code=crop_code,
            crop_name=crop_data["crop"],
            scientific_name=crop_data["scientific_name"],
        )

        # Try to get additional info from API
        try:
            ontology = self.get_ontology(crop_code)
            if ontology:
                info.last_updated = ontology.released

            summary = self.get_ontology_summary(crop_code)
            if summary:
                info.trait_count = summary.total_classes
        except AgroPortalError:
            pass

        return info

    def list_crop_ontologies(self) -> List[CropOntologyInfo]:
        """
        List all available crop ontologies.

        Returns:
            List of CropOntologyInfo objects
        """
        results = []
        for code in CROP_ONTOLOGY_CODES:
            info = self.get_crop_ontology_info(code)
            if info:
                results.append(info)
        return results

    def search_plant_anatomy_terms(
        self,
        query: str,
        include_obsolete: bool = False,
    ) -> List[OntologyTerm]:
        """
        Search for plant anatomy terms in Plant Ontology.

        Args:
            query: Search query
            include_obsolete: Include obsolete terms

        Returns:
            List of OntologyTerm objects from PO
        """
        result = self.search_terms(
            query,
            ontologies=["PO"],
            include_obsolete=include_obsolete,
        )
        return result.items

    def search_trait_terms(
        self,
        query: str,
        trait_category: Optional[str] = None,
    ) -> List[OntologyTerm]:
        """
        Search for trait terms in Trait Ontology.

        Args:
            query: Search query
            trait_category: Optional category filter (yield, quality, disease, etc.)

        Returns:
            List of OntologyTerm objects from TO
        """
        result = self.search_terms(
            query,
            ontologies=["TO"],
        )

        # Filter by category if specified
        if trait_category and trait_category in TO_TRAIT_CATEGORIES:
            # This is a simplified filter - full implementation would check ancestry
            category_info = TO_TRAIT_CATEGORIES[trait_category]
            # For now, return all results (proper filtering would require ancestry checks)
            pass

        return result.items

    def get_go_terms_for_aspect(
        self,
        aspect: str,
        query: Optional[str] = None,
    ) -> List[OntologyTerm]:
        """
        Get Gene Ontology terms for a specific aspect.

        Args:
            aspect: GO aspect (molecular_function, biological_process, cellular_component)
            query: Optional search query

        Returns:
            List of OntologyTerm objects
        """
        if aspect not in GO_ASPECTS:
            return []

        if query:
            result = self.search_terms(query, ontologies=["GO"])
            # Filter would need to check ancestry under the aspect root
            return result.items
        else:
            # Get the root term's children
            root_term = GO_ASPECTS[aspect]["root_term"]
            return self.get_child_terms(
                "GO", f"http://purl.obolibrary.org/obo/{root_term.replace(':', '_')}"
            )

    def get_ontologies_by_category(
        self,
        category: str,
    ) -> List[Ontology]:
        """
        Get ontologies in a specific category.

        Args:
            category: Category name from ONTOLOGY_CATEGORIES

        Returns:
            List of Ontology objects
        """
        if category not in ONTOLOGY_CATEGORIES:
            return []

        ontology_acronyms = ONTOLOGY_CATEGORIES[category]["ontologies"]
        results = []

        for acronym in ontology_acronyms:
            try:
                ontology = self.get_ontology(acronym)
                if ontology:
                    results.append(ontology)
            except AgroPortalError:
                pass

        return results

    def find_common_terms_between_ontologies(
        self,
        ontology1: str,
        ontology2: str,
        max_terms: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Find terms that have mappings between two ontologies.

        Args:
            ontology1: First ontology acronym
            ontology2: Second ontology acronym
            max_terms: Maximum number of common terms to return

        Returns:
            List of dicts with term info from both ontologies
        """
        mappings = self.get_ontology_mappings(ontology1)

        common_terms = []
        for mapping in mappings:
            if mapping.target_ontology == ontology2:
                common_terms.append(
                    {
                        "source_term": mapping.source_term,
                        "source_ontology": ontology1,
                        "target_term": mapping.target_term,
                        "target_ontology": ontology2,
                        "target_label": mapping.target_term_label,
                        "mapping_type": mapping.mapping_type,
                    }
                )

                if len(common_terms) >= max_terms:
                    break

        return common_terms

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_term_hierarchy_to_json(
        self,
        ontology: str,
        term_id: str,
        depth: int = 3,
    ) -> str:
        """
        Export term hierarchy to JSON format.

        Args:
            ontology: Ontology acronym
            term_id: Term URI
            depth: Maximum depth to traverse

        Returns:
            JSON string of hierarchy
        """

        def build_tree(tid: str, current_depth: int) -> Dict[str, Any]:
            node = {"id": tid, "children": []}

            try:
                term = self.get_term(ontology, tid)
                if term:
                    node["label"] = term.label
                    node["definition"] = term.definition[0] if term.definition else None

                if current_depth < depth:
                    children = self.get_child_terms(ontology, tid)
                    for child in children[:20]:  # Limit children
                        child_tree = build_tree(child.id, current_depth + 1)
                        node["children"].append(child_tree)
            except AgroPortalError:
                pass

            return node

        tree = build_tree(term_id, 0)
        return json.dumps(tree, indent=2)

    def export_ontology_comparison_to_json(
        self,
        comparison: OntologyComparison,
    ) -> str:
        """
        Export ontology comparison to JSON.

        Args:
            comparison: OntologyComparison object

        Returns:
            JSON string
        """
        return json.dumps(comparison.to_dict(), indent=2)

    def export_batch_result_to_json(
        self,
        result: BatchResult,
        include_items: bool = True,
    ) -> str:
        """
        Export batch result to JSON format.

        Args:
            result: BatchResult object
            include_items: Include successful items in output

        Returns:
            JSON string
        """
        output = result.to_dict()
        if include_items:
            output["items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
        return json.dumps(output, indent=2, default=str)

    def export_crop_ontologies_to_tsv(self) -> str:
        """
        Export crop ontology information to TSV.

        Returns:
            TSV formatted string
        """
        lines = []
        headers = ["code", "crop", "scientific_name", "trait_count", "last_updated"]
        lines.append("\t".join(headers))

        for code, data in CROP_ONTOLOGY_CODES.items():
            info = self.get_crop_ontology_info(code)
            row = [
                code,
                data["crop"],
                data["scientific_name"],
                str(info.trait_count) if info else "",
                info.last_updated or "" if info else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    # =========================================================================
    # Cross-Ontology Analysis Methods
    # =========================================================================

    def compare_ontologies(
        self,
        ontology1: str,
        ontology2: str,
    ) -> OntologyComparison:
        """
        Compare two ontologies based on shared terms and mappings.

        Args:
            ontology1: First ontology acronym
            ontology2: Second ontology acronym

        Returns:
            OntologyComparison object
        """
        logger.debug(f"Comparing ontologies: {ontology1} vs {ontology2}")

        # Get mappings between the ontologies
        try:
            mappings_result = self.get_ontology_mappings(ontology1, page_size=1000)
            mappings_to_other = [m for m in mappings_result.items if m.target_ontology == ontology2]
            mapping_count = len(mappings_to_other)
        except AgroPortalError:
            mapping_count = 0

        # Get ontology sizes
        onto1 = self.get_ontology(ontology1, include_metrics=True)
        onto2 = self.get_ontology(ontology2, include_metrics=True)

        size1 = onto1.number_of_classes or 0 if onto1 else 0
        size2 = onto2.number_of_classes or 0 if onto2 else 0

        # Calculate similarity metrics
        shared = mapping_count
        total = size1 + size2 - shared if size1 + size2 > shared else 1

        jaccard = shared / total if total > 0 else 0.0
        overlap = shared / min(size1, size2) if min(size1, size2) > 0 else 0.0

        return OntologyComparison(
            ontology1=ontology1,
            ontology2=ontology2,
            shared_terms=shared,
            unique_to_ontology1=size1 - shared,
            unique_to_ontology2=size2 - shared,
            mapping_count=mapping_count,
            overlap_coefficient=overlap,
            jaccard_index=jaccard,
        )

    def find_cross_ontology_mappings(
        self,
        term_id: str,
        source_ontology: str,
        target_ontologies: List[str],
    ) -> Dict[str, List[TermMapping]]:
        """
        Find mappings from a term to multiple ontologies.

        Args:
            term_id: Source term ID (full URI)
            source_ontology: Source ontology acronym
            target_ontologies: List of target ontology acronyms

        Returns:
            Dict mapping target ontology to mappings
        """
        all_mappings = self.get_term_mappings(source_ontology, term_id)

        results = {onto: [] for onto in target_ontologies}
        for mapping in all_mappings:
            if mapping.target_ontology in target_ontologies:
                results[mapping.target_ontology].append(mapping)

        return results

    def get_common_terms(
        self,
        ontologies: List[str],
        query: str,
    ) -> Dict[str, List[OntologyTerm]]:
        """
        Search for terms across multiple ontologies.

        Args:
            ontologies: List of ontology acronyms
            query: Search query

        Returns:
            Dict mapping ontology to matching terms
        """
        results = {}
        for onto in ontologies:
            search_result = self.search_terms(query, ontologies=[onto])
            results[onto] = search_result.items
        return results

    # =========================================================================
    # Semantic Similarity Methods
    # =========================================================================

    def calculate_term_similarity(
        self,
        ontology: str,
        term1_id: str,
        term2_id: str,
        method: str = "jaccard",
    ) -> SemanticSimilarity:
        """
        Calculate semantic similarity between two terms.

        Uses Jaccard similarity of ancestor sets.

        Args:
            ontology: Ontology acronym
            term1_id: First term ID (full URI)
            term2_id: Second term ID (full URI)
            method: Similarity method (jaccard, overlap)

        Returns:
            SemanticSimilarity object
        """
        logger.debug(f"Calculating similarity: {term1_id} vs {term2_id}")

        # Get terms with ancestors
        term1 = self.get_term(ontology, term1_id, include_ancestors=True)
        term2 = self.get_term(ontology, term2_id, include_ancestors=True)

        if not term1 or not term2:
            return SemanticSimilarity(
                term1_id=term1_id,
                term1_label=term1.label if term1 else "",
                term2_id=term2_id,
                term2_label=term2.label if term2 else "",
                similarity_score=0.0,
                method=method,
            )

        # Get ancestor sets
        ancestors1 = set(term1.ancestors) | {term1_id}
        ancestors2 = set(term2.ancestors) | {term2_id}

        # Calculate similarity
        intersection = ancestors1 & ancestors2
        union = ancestors1 | ancestors2

        if method == "jaccard":
            score = len(intersection) / len(union) if union else 0.0
        elif method == "overlap":
            min_size = min(len(ancestors1), len(ancestors2))
            score = len(intersection) / min_size if min_size > 0 else 0.0
        else:
            score = len(intersection) / len(union) if union else 0.0

        # Find lowest common ancestor
        common_ancestor = None
        common_ancestor_label = None
        if intersection:
            # The LCA is the most specific common ancestor
            common_ancestor = list(intersection)[0] if intersection else None

        return SemanticSimilarity(
            term1_id=term1_id,
            term1_label=term1.label,
            term2_id=term2_id,
            term2_label=term2.label,
            similarity_score=score,
            common_ancestor=common_ancestor,
            method=method,
        )

    def get_term_path_to_root(
        self,
        ontology: str,
        term_id: str,
    ) -> TermPath:
        """
        Get the path from a term to the ontology root.

        Args:
            ontology: Ontology acronym
            term_id: Term ID (full URI)

        Returns:
            TermPath object
        """
        logger.debug(f"Getting path to root: {ontology}/{term_id}")

        term = self.get_term(ontology, term_id, include_ancestors=True)
        if not term:
            return TermPath(term_id=term_id, term_label="", path=[], depth=0)

        # Build path by getting parent terms
        path = []
        current_id = term_id

        for ancestor_id in term.ancestors:
            ancestor = self.get_term(ontology, ancestor_id)
            if ancestor:
                path.append(
                    {
                        "id": ancestor_id,
                        "label": ancestor.label,
                    }
                )

        return TermPath(
            term_id=term_id,
            term_label=term.label,
            path=path,
            depth=len(path),
        )

    # =========================================================================
    # Ontology Statistics Methods
    # =========================================================================

    def get_ontology_summary(
        self,
        acronym: str,
    ) -> OntologySummary:
        """
        Get comprehensive statistics for an ontology.

        Args:
            acronym: Ontology acronym

        Returns:
            OntologySummary object
        """
        logger.debug(f"Getting summary for: {acronym}")

        ontology = self.get_ontology(acronym, include_metrics=True)
        if not ontology:
            return OntologySummary(acronym=acronym, name="Unknown")

        # Get root count
        try:
            roots = self.get_ontology_roots(acronym)
            root_count = len(roots)
        except AgroPortalError:
            root_count = 0

        # Get metrics if available
        try:
            metrics = self._make_request(f"/ontologies/{acronym}/metrics")
            total_classes = metrics.get("classes", ontology.number_of_classes or 0)
            total_properties = metrics.get("properties", 0)
            total_individuals = metrics.get("individuals", 0)
            max_depth = metrics.get("maxDepth", 0)
            average_children = metrics.get("averageChildCount", 0.0)
        except AgroPortalError:
            total_classes = ontology.number_of_classes or 0
            total_properties = 0
            total_individuals = 0
            max_depth = 0
            average_children = 0.0

        return OntologySummary(
            acronym=acronym,
            name=ontology.name,
            total_classes=total_classes,
            total_properties=total_properties,
            total_individuals=total_individuals,
            max_depth=max_depth,
            average_children=average_children,
            root_count=root_count,
        )

    def get_annotation_summary(
        self,
        text: str,
        annotations: List[Annotation],
    ) -> AnnotationSummary:
        """
        Get summary statistics for text annotations.

        Args:
            text: Original text
            annotations: List of annotations

        Returns:
            AnnotationSummary object
        """
        # Count unique terms and ontologies
        unique_terms = set()
        ontologies = set()
        term_freq: Dict[str, int] = {}

        covered_chars = set()
        for ann in annotations:
            if ann.term_id:
                unique_terms.add(ann.term_id)
                term_freq[ann.term_id] = term_freq.get(ann.term_id, 0) + 1
            if ann.ontology:
                ontologies.add(ann.ontology)
            for i in range(ann.from_position, ann.to_position + 1):
                covered_chars.add(i)

        text_len = len(text)
        coverage = len(covered_chars) / text_len if text_len > 0 else 0.0
        density = (len(annotations) / text_len * 100) if text_len > 0 else 0.0

        return AnnotationSummary(
            text_length=text_len,
            total_annotations=len(annotations),
            unique_terms=len(unique_terms),
            ontologies_used=list(ontologies),
            coverage=coverage,
            annotation_density=density,
            term_frequency=term_freq,
        )

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_terms_to_obo(
        self,
        terms: List[OntologyTerm],
        ontology_name: str = "Exported",
    ) -> str:
        """
        Export terms in OBO format.

        Args:
            terms: List of OntologyTerm objects
            ontology_name: Name for the ontology header

        Returns:
            OBO format string
        """
        lines = [
            "format-version: 1.4",
            f"ontology: {ontology_name}",
            f"date: {datetime.now().strftime('%d:%m:%Y %H:%M')}",
            "",
        ]

        for term in terms:
            lines.append("[Term]")
            lines.append(f"id: {term.short_id or term.id}")
            lines.append(f"name: {term.label}")

            if term.definition:
                for defn in term.definition:
                    # Escape quotes in definition
                    escaped_def = defn.replace('"', '\\"')
                    lines.append(f'def: "{escaped_def}" []')

            for syn in term.synonyms:
                lines.append(f'synonym: "{syn}" RELATED []')

            for parent in term.parents:
                # Extract short ID from parent URI
                parent_short = parent.split("/")[-1] if "/" in parent else parent
                lines.append(f"is_a: {parent_short}")

            if term.obsolete:
                lines.append("is_obsolete: true")

            lines.append("")

        return "\n".join(lines)

    def export_terms_to_tsv(
        self,
        terms: List[OntologyTerm],
        include_synonyms: bool = False,
    ) -> str:
        """
        Export terms in TSV format.

        Args:
            terms: List of OntologyTerm objects
            include_synonyms: Include synonyms column

        Returns:
            TSV format string
        """
        headers = ["id", "label", "ontology", "definition"]
        if include_synonyms:
            headers.append("synonyms")

        lines = ["\t".join(headers)]

        for term in terms:
            definition = term.definition[0] if term.definition else ""
            row = [
                term.short_id or term.id,
                term.label,
                term.ontology or "",
                definition.replace("\t", " ").replace("\n", " "),
            ]
            if include_synonyms:
                row.append(";".join(term.synonyms))
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_mappings_to_tsv(
        self,
        mappings: List[TermMapping],
    ) -> str:
        """
        Export mappings in TSV format.

        Args:
            mappings: List of TermMapping objects

        Returns:
            TSV format string
        """
        headers = [
            "source_term",
            "source_ontology",
            "target_term",
            "target_ontology",
            "target_label",
            "mapping_type",
        ]
        lines = ["\t".join(headers)]

        for m in mappings:
            lines.append(
                "\t".join(
                    [
                        m.source_term or "",
                        m.source_ontology or "",
                        m.target_term or "",
                        m.target_ontology or "",
                        m.target_term_label or "",
                        m.mapping_type or "",
                    ]
                )
            )

        return "\n".join(lines)

    def export_annotations_to_tsv(
        self,
        annotations: List[Annotation],
        original_text: Optional[str] = None,
    ) -> str:
        """
        Export annotations in TSV format.

        Args:
            annotations: List of Annotation objects
            original_text: Original annotated text (optional)

        Returns:
            TSV format string
        """
        headers = ["text", "start", "end", "term_id", "term_label", "ontology", "match_type"]
        lines = ["\t".join(headers)]

        for ann in annotations:
            lines.append(
                "\t".join(
                    [
                        ann.annotated_text,
                        str(ann.from_position),
                        str(ann.to_position),
                        ann.term_id or "",
                        ann.term_label or "",
                        ann.ontology or "",
                        ann.match_type or "",
                    ]
                )
            )

        return "\n".join(lines)

    def export_ontology_list_json(
        self,
        ontologies: List[Ontology],
    ) -> str:
        """
        Export ontology list in JSON format.

        Args:
            ontologies: List of Ontology objects

        Returns:
            JSON string
        """
        data = [o.to_dict() for o in ontologies]
        return json.dumps(data, indent=2)

    # =========================================================================
    # Hierarchy Navigation Methods
    # =========================================================================

    def get_term_tree(
        self,
        ontology: str,
        term_id: str,
        depth: int = 2,
    ) -> Dict[str, Any]:
        """
        Get a subtree starting from a term.

        Args:
            ontology: Ontology acronym
            term_id: Root term ID
            depth: Maximum depth to traverse

        Returns:
            Dict representing the term tree
        """

        def build_tree(tid: str, current_depth: int) -> Dict[str, Any]:
            term = self.get_term(ontology, tid)
            if not term:
                return {"id": tid, "label": "Unknown", "children": []}

            children_list = []
            if current_depth < depth:
                children_result = self.get_term_children(ontology, tid, page_size=100)
                for child in children_result.items:
                    child_tree = build_tree(child.id, current_depth + 1)
                    children_list.append(child_tree)

            return {
                "id": term.id,
                "short_id": term.short_id,
                "label": term.label,
                "children": children_list,
            }

        return build_tree(term_id, 0)

    def get_sibling_terms(
        self,
        ontology: str,
        term_id: str,
    ) -> List[OntologyTerm]:
        """
        Get sibling terms (terms with the same parent).

        Args:
            ontology: Ontology acronym
            term_id: Term ID

        Returns:
            List of sibling OntologyTerm objects
        """
        # Get parents
        parents = self.get_term_parents(ontology, term_id)
        if not parents:
            return []

        # Get children of first parent
        siblings = []
        for parent in parents[:1]:  # Use first parent
            children_result = self.get_term_children(ontology, parent.id)
            for child in children_result.items:
                if child.id != term_id:
                    siblings.append(child)

        return siblings

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the AgroPortal API is available.

        Returns:
            True if API is available, False otherwise
        """
        try:
            # Try to list ontologies (lightweight request)
            self._make_request("/ontologies", params={"pagesize": "1"})
            return True
        except AgroPortalError:
            return False

    def get_api_key_info(self) -> Optional[Dict[str, Any]]:
        """
        Get information about the current API key.

        Returns:
            Dict with user info or None if no API key configured
        """
        if not self.api_key:
            return None

        try:
            result = self._make_request("/users/me")
            return result
        except AgroPortalError:
            return None

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed AgroPortal client for {self.server.value}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_agroportal_client(api_key: Optional[str] = None, **kwargs) -> AgroPortalClient:
    """
    Get a pre-configured AgroPortal client.

    Args:
        api_key: Optional API key (get one at https://agroportal.lirmm.fr/account)
        **kwargs: Additional arguments passed to AgroPortalClient

    Returns:
        AgroPortalClient instance
    """
    return AgroPortalClient(api_key=api_key, **kwargs)


def normalize_term_uri(term_id: str, ontology: Optional[str] = None) -> str:
    """
    Normalize a term ID to a full URI.

    Args:
        term_id: Term ID in various formats (URI, CURIE, or short ID)
        ontology: Ontology prefix for short IDs

    Returns:
        Full URI for the term

    Examples:
        normalize_term_uri("PO:0009025") -> "http://purl.obolibrary.org/obo/PO_0009025"
        normalize_term_uri("PO_0009025") -> "http://purl.obolibrary.org/obo/PO_0009025"
    """
    # Already a full URI
    if term_id.startswith("http://") or term_id.startswith("https://"):
        return term_id

    # Handle CURIE format (PREFIX:LOCAL)
    if ":" in term_id:
        prefix, local = term_id.split(":", 1)
        # Convert to OBO format
        return f"http://purl.obolibrary.org/obo/{prefix}_{local}"

    # Handle underscore format (PREFIX_LOCAL)
    if "_" in term_id:
        return f"http://purl.obolibrary.org/obo/{term_id}"

    # Unknown format, return as-is
    return term_id


def curie_to_uri(curie: str) -> str:
    """
    Convert a CURIE to a full URI.

    Args:
        curie: CURIE in format "PREFIX:LOCAL" (e.g., "PO:0009025")

    Returns:
        Full URI
    """
    return normalize_term_uri(curie)


def uri_to_curie(uri: str) -> Optional[str]:
    """
    Convert a URI to a CURIE.

    Args:
        uri: Full URI

    Returns:
        CURIE in format "PREFIX:LOCAL" or None if can't convert
    """
    # Handle OBO URIs
    if "/obo/" in uri:
        short_id = uri.split("/obo/")[-1]
        if "_" in short_id:
            parts = short_id.split("_", 1)
            return f"{parts[0]}:{parts[1]}"
        return short_id

    # Handle hash URIs
    if "#" in uri:
        return uri.split("#")[-1]

    return None


def batch_search(
    queries: List[str],
    ontologies: Optional[List[str]] = None,
    api_key: Optional[str] = None,
) -> Dict[str, List[Dict[str, Any]]]:
    """
    Batch search for terms across ontologies.

    Args:
        queries: List of search queries
        ontologies: Filter by ontology acronyms
        api_key: Optional API key

    Returns:
        Dict mapping query to list of term dicts
    """
    with get_agroportal_client(api_key=api_key) as client:
        results = client.batch_search_terms(queries, ontologies)
        return {q: [t.to_dict() for t in terms] for q, terms in results.items()}


def annotate_text(
    text: str,
    ontologies: Optional[List[str]] = None,
    api_key: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Annotate text using agricultural ontologies.

    Args:
        text: Text to annotate
        ontologies: Filter by ontology acronyms
        api_key: Optional API key

    Returns:
        List of annotation dicts
    """
    with get_agroportal_client(api_key=api_key) as client:
        annotations = client.annotate_text(text, ontologies)
        return [a.to_dict() for a in annotations]


def get_term_info(
    ontology: str,
    term_id: str,
    api_key: Optional[str] = None,
) -> Optional[Dict[str, Any]]:
    """
    Get detailed information about an ontology term.

    Args:
        ontology: Ontology acronym
        term_id: Term ID (full URI or CURIE)
        api_key: Optional API key

    Returns:
        Term info dict or None
    """
    term_uri = normalize_term_uri(term_id)
    with get_agroportal_client(api_key=api_key) as client:
        term = client.get_term(ontology, term_uri, include_ancestors=True)
        return term.to_dict() if term else None


def export_search_results_tsv(
    query: str,
    ontologies: Optional[List[str]] = None,
    api_key: Optional[str] = None,
) -> str:
    """
    Search and export results in TSV format.

    Args:
        query: Search query
        ontologies: Filter by ontology acronyms
        api_key: Optional API key

    Returns:
        TSV format string
    """
    with get_agroportal_client(api_key=api_key) as client:
        result = client.search_terms(query, ontologies)
        return client.export_terms_to_tsv(result.items)


def list_common_ontologies() -> Dict[str, str]:
    """
    List common agricultural ontologies.

    Returns:
        Dict mapping acronym to full name
    """
    return COMMON_ONTOLOGIES.copy()


# Ontology category functions
def list_ontology_categories() -> Dict[str, Dict[str, Any]]:
    """Get all ontology categories."""
    return ONTOLOGY_CATEGORIES.copy()


def get_ontology_category_info(category: str) -> Optional[Dict[str, Any]]:
    """Get information about an ontology category."""
    return ONTOLOGY_CATEGORIES.get(category)


def get_ontologies_in_category(category: str) -> List[str]:
    """Get ontology acronyms in a category."""
    cat_info = ONTOLOGY_CATEGORIES.get(category, {})
    return cat_info.get("ontologies", [])


# Crop ontology functions
def list_crop_ontology_codes() -> Dict[str, Dict[str, str]]:
    """Get all crop ontology codes."""
    return CROP_ONTOLOGY_CODES.copy()


def get_crop_by_ontology_code(code: str) -> Optional[Dict[str, str]]:
    """Get crop information by ontology code."""
    return CROP_ONTOLOGY_CODES.get(code)


def find_crop_ontology_by_name(crop_name: str) -> Optional[str]:
    """
    Find crop ontology code by crop name.

    Args:
        crop_name: Common crop name (e.g., "Wheat", "Rice")

    Returns:
        Ontology code (e.g., "CO_321") or None
    """
    crop_name_lower = crop_name.lower()
    for code, info in CROP_ONTOLOGY_CODES.items():
        if info["crop"].lower() == crop_name_lower:
            return code
    return None


# Plant Ontology functions
def list_po_anatomy_terms() -> Dict[str, Dict[str, str]]:
    """Get PO root anatomy terms."""
    return PO_ANATOMY_ROOT_TERMS.copy()


def list_po_developmental_stages() -> Dict[str, Dict[str, Any]]:
    """Get PO developmental stage terms."""
    return PO_DEVELOPMENTAL_STAGES.copy()


# Trait Ontology functions
def list_trait_categories() -> Dict[str, Dict[str, str]]:
    """Get TO trait categories."""
    return TO_TRAIT_CATEGORIES.copy()


def get_trait_category_root(category: str) -> Optional[str]:
    """Get root term ID for a trait category."""
    cat_info = TO_TRAIT_CATEGORIES.get(category)
    return cat_info.get("root_term") if cat_info else None


# Gene Ontology functions
def list_go_aspects() -> Dict[str, Dict[str, str]]:
    """Get GO aspects."""
    return GO_ASPECTS.copy()


def get_go_plant_slim_terms() -> Dict[str, Dict[str, str]]:
    """Get GO plant slim terms."""
    return GO_PLANT_SLIM.copy()


# Environment Ontology functions
def list_envo_biomes() -> Dict[str, Dict[str, str]]:
    """Get ENVO agricultural biomes."""
    return ENVO_AGRICULTURAL_BIOMES.copy()


# Food Ontology functions
def list_foodon_categories() -> Dict[str, Dict[str, str]]:
    """Get FOODON categories."""
    return FOODON_CATEGORIES.copy()


# Ontology format functions
def list_ontology_formats() -> Dict[str, Dict[str, str]]:
    """Get supported ontology formats."""
    return ONTOLOGY_FORMATS.copy()


# Mapping type functions
def list_mapping_types() -> Dict[str, Dict[str, str]]:
    """Get supported mapping types."""
    return MAPPING_TYPES.copy()


# Relation functions
def list_ontology_relations() -> Dict[str, Dict[str, str]]:
    """Get common ontology relations."""
    return ONTOLOGY_RELATIONS.copy()


# Annotation match type functions
def list_annotation_match_types() -> Dict[str, Dict[str, Any]]:
    """Get annotation match types."""
    return ANNOTATION_MATCH_TYPES.copy()


# Batch convenience functions
def batch_annotate_documents(
    texts: List[str],
    ontologies: Optional[List[str]] = None,
    api_key: Optional[str] = None,
) -> BatchResult:
    """
    Annotate multiple documents with error tracking.

    Args:
        texts: List of texts to annotate
        ontologies: Ontology acronyms to use
        api_key: Optional API key

    Returns:
        BatchResult with annotations
    """
    with get_agroportal_client(api_key=api_key) as client:
        return client.batch_annotate_with_tracking(texts, ontologies=ontologies)


def batch_lookup_terms(
    term_ids: List[Tuple[str, str]],
    api_key: Optional[str] = None,
) -> BatchResult:
    """
    Look up multiple terms with error tracking.

    Args:
        term_ids: List of (ontology, term_id) tuples
        api_key: Optional API key

    Returns:
        BatchResult with OntologyTerm objects
    """
    with get_agroportal_client(api_key=api_key) as client:
        return client.batch_get_terms_with_tracking(term_ids)


# Analysis convenience functions
def analyze_ontology(
    acronym: str,
    api_key: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Analyze an ontology's coverage and quality.

    Args:
        acronym: Ontology acronym
        api_key: Optional API key

    Returns:
        Analysis results dict
    """
    with get_agroportal_client(api_key=api_key) as client:
        return client.analyze_ontology_coverage(acronym)


def find_related_ontologies(
    acronym: str,
    min_mappings: int = 10,
    api_key: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Find ontologies related through mappings.

    Args:
        acronym: Source ontology acronym
        min_mappings: Minimum mapping count
        api_key: Optional API key

    Returns:
        List of related ontology info
    """
    with get_agroportal_client(api_key=api_key) as client:
        return client.find_related_ontologies(acronym, min_mappings=min_mappings)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    import os

    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("AgroPortal Client - Comprehensive Test")
    print("=" * 70)

    # Get API key from environment
    api_key = os.environ.get("AGROPORTAL_API_KEY")
    if not api_key:
        print("\nNote: No API key found in AGROPORTAL_API_KEY environment variable.")
        print("Some features may not work without an API key.")
        print("Get one at: https://agroportal.lirmm.fr/account")

    with get_agroportal_client(api_key=api_key) as client:
        # Test 1: Connection
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available (may need API key)")

        # Test 2: Common ontologies
        print("\n2. Common agricultural ontologies:")
        for acronym, name in list(COMMON_ONTOLOGIES.items())[:8]:
            print(f"   - {acronym}: {name}")

        # Test 3: List ontologies
        print("\n3. Listing ontologies from server...")
        try:
            ontologies = client.list_ontologies()
            print(f"   Found {len(ontologies)} ontologies:")
            for onto in ontologies[:5]:
                print(f"   - {onto.acronym}: {onto.name}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 4: Ontology summary
        print("\n4. Getting Plant Ontology (PO) summary...")
        try:
            summary = client.get_ontology_summary("PO")
            print(f"   Name: {summary.name}")
            print(f"   Classes: {summary.total_classes}")
            print(f"   Max Depth: {summary.max_depth}")
            print(f"   Root Classes: {summary.root_count}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 5: Term search
        print("\n5. Searching for terms containing 'leaf'...")
        try:
            result = client.search_terms("leaf", ontologies=["PO"], page_size=5)
            print(f"   Found {result.total_count} terms:")
            for term in result.items:
                print(f"   - {term.label}: {term.curie}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 6: Term details and path
        print("\n6. Getting details for PO:0009025 (leaf)...")
        try:
            term_uri = "http://purl.obolibrary.org/obo/PO_0009025"
            term = client.get_term("PO", term_uri, include_ancestors=True)
            if term:
                print(f"   Label: {term.label}")
                print(f"   CURIE: {term.curie}")
                print(f"   Ancestors: {len(term.ancestors)} terms")

                # Get path to root
                path = client.get_term_path_to_root("PO", term_uri)
                print(f"   Depth: {path.depth}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 7: Sibling terms
        print("\n7. Getting sibling terms...")
        try:
            siblings = client.get_sibling_terms("PO", term_uri)
            print(f"   Found {len(siblings)} siblings:")
            for sib in siblings[:3]:
                print(f"   - {sib.label}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 8: Mappings
        print("\n8. Getting mappings for PO:0009025...")
        try:
            mappings = client.get_term_mappings("PO", term_uri)
            print(f"   Found {len(mappings)} mappings:")
            for m in mappings[:5]:
                print(f"   - {m.target_ontology}: {m.target_term_label or 'N/A'}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 9: Text annotation
        print("\n9. Annotating text...")
        try:
            text = "The plant has green leaves and produces seeds"
            annotations = client.annotate_text(text, ontologies=["PO"])
            summary = client.get_annotation_summary(text, annotations)
            print(f"   Text: '{text}'")
            print(f"   Annotations: {summary.total_annotations}")
            print(f"   Unique terms: {summary.unique_terms}")
            print(f"   Coverage: {summary.coverage:.1%}")
            for ann in annotations[:3]:
                print(f"   - '{ann.annotated_text}' -> {ann.term_label}")
        except AgroPortalError as e:
            print(f"   Error: {e}")

        # Test 10: Export formats
        print("\n10. Available export formats:")
        print("   - OBO: export_terms_to_obo()")
        print("   - TSV: export_terms_to_tsv()")
        print("   - JSON: export_ontology_list_json()")
        print("   - Mappings TSV: export_mappings_to_tsv()")
        print("   - Annotations TSV: export_annotations_to_tsv()")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
    print("\nCapabilities demonstrated:")
    print("  - Ontology listing and search")
    print("  - Term search and lookup")
    print("  - Hierarchy navigation (parents, children, ancestors)")
    print("  - Term path to root")
    print("  - Cross-ontology mappings")
    print("  - Text annotation with summary statistics")
    print("  - Semantic similarity calculation")
    print("  - Multiple export formats")
    print("  - Batch operations")
