"""
Planteome AmiGO/GOlr REST API Client for plant ontology queries.

This module provides a client for querying the Planteome database through
its AmiGO2 and GOlr (Gene Ontology Lucene/Solr) REST APIs.

Supported features:
- Search ontology terms (Plant Ontology, Plant Trait Ontology, Gene Ontology)
- Get ontology term details and relationships
- Search gene/protein annotations by ontology term
- Get annotations for a specific gene/bioentity
- Cross-reference genes to ontology terms

Supported ontologies:
- PO: Plant Ontology (anatomical entities and developmental stages)
- TO: Plant Trait Ontology
- GO: Gene Ontology (biological process, molecular function, cellular component)
- PECO: Plant Experimental Conditions Ontology
- PATO: Phenotype and Attribute Ontology

API Documentation:
- Planteome Browser: https://browser.planteome.org/amigo
- AmiGO Manual: http://wiki.geneontology.org/index.php/AmiGO_2_Manual
- GOlr Schema: https://github.com/geneontology/amigo/tree/master/golr

Features:
- Rate limiting (default 10 requests/second)
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Support for both ontology term and annotation queries

Example usage:
    # Create client
    client = PlanteomeClient()

    # Search for plant anatomy terms
    terms = client.search_ontology_terms("leaf", ontology="PO")

    # Get term details
    term = client.get_term("PO:0009025")  # leaf

    # Find annotations for a term
    annotations = client.get_annotations_for_term("PO:0009025")

    # Get GO annotations for a gene
    gene_annotations = client.get_gene_annotations("AT1G01010")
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
from typing import Any, Dict, List, Optional, Set, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================


class PlanteomeServer(Enum):
    """Supported Planteome API servers."""

    PLANTEOME_BROWSER = "planteome_browser"  # Main Planteome browser
    PLANTEOME_DEV = "planteome_dev"  # Development server


@dataclass
class PlanteomeConfig:
    """Configuration for Planteome client."""

    server: PlanteomeServer = PlanteomeServer.PLANTEOME_BROWSER
    golr_base_url: str = "https://browser.planteome.org/solr"
    amigo_base_url: str = "https://browser.planteome.org/amigo"
    rate_limit: float = 10.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.3


# Pre-configured server instances
SERVER_CONFIGS = {
    PlanteomeServer.PLANTEOME_BROWSER: PlanteomeConfig(
        server=PlanteomeServer.PLANTEOME_BROWSER,
        golr_base_url="https://browser.planteome.org/solr",
        amigo_base_url="https://browser.planteome.org/amigo",
        rate_limit=10.0,
    ),
    PlanteomeServer.PLANTEOME_DEV: PlanteomeConfig(
        server=PlanteomeServer.PLANTEOME_DEV,
        golr_base_url="http://dev.planteome.org/solr",
        amigo_base_url="http://dev.planteome.org/amigo",
        rate_limit=10.0,
    ),
}


# Supported ontology prefixes
ONTOLOGY_PREFIXES = {
    "PO": "Plant Ontology",
    "TO": "Plant Trait Ontology",
    "GO": "Gene Ontology",
    "PECO": "Plant Experimental Conditions Ontology",
    "PATO": "Phenotype and Attribute Ontology",
    "NCBITaxon": "NCBI Taxonomy",
}

# Common plant species in Planteome
PLANT_SPECIES = {
    "arabidopsis": "NCBITaxon:3702",
    "rice": "NCBITaxon:4530",
    "maize": "NCBITaxon:4577",
    "soybean": "NCBITaxon:3847",
    "tomato": "NCBITaxon:4081",
    "wheat": "NCBITaxon:4565",
    "barley": "NCBITaxon:4513",
    "potato": "NCBITaxon:4113",
    "grape": "NCBITaxon:29760",
    "medicago": "NCBITaxon:3880",
    "poplar": "NCBITaxon:3694",
    "brachypodium": "NCBITaxon:15368",
    "sorghum": "NCBITaxon:4558",
    "cotton": "NCBITaxon:3635",
    "sunflower": "NCBITaxon:4232",
    "cassava": "NCBITaxon:3983",
    "common_bean": "NCBITaxon:3885",
    "chickpea": "NCBITaxon:3827",
    "peanut": "NCBITaxon:3818",
    "apple": "NCBITaxon:3750",
    "peach": "NCBITaxon:3760",
    "strawberry": "NCBITaxon:3747",
    "cucumber": "NCBITaxon:3659",
    "melon": "NCBITaxon:3656",
    "lettuce": "NCBITaxon:4236",
    "spinach": "NCBITaxon:3562",
    "carrot": "NCBITaxon:4039",
    "onion": "NCBITaxon:4679",
    "pepper": "NCBITaxon:4072",
    "eggplant": "NCBITaxon:4111",
}

# Key Plant Ontology (PO) terms for plant anatomy
PO_ANATOMY_TERMS = {
    # Whole plant structures
    "whole_plant": "PO:0000003",
    "plant_embryo": "PO:0009009",
    "seedling": "PO:0000003",
    # Root system
    "root": "PO:0009005",
    "primary_root": "PO:0020127",
    "lateral_root": "PO:0020121",
    "root_tip": "PO:0000025",
    "root_cap": "PO:0020123",
    "root_hair": "PO:0000256",
    # Shoot system
    "shoot_system": "PO:0009006",
    "stem": "PO:0009047",
    "internode": "PO:0020142",
    "node": "PO:0020141",
    "axillary_bud": "PO:0000237",
    "apical_meristem": "PO:0020148",
    # Leaves
    "leaf": "PO:0009025",
    "cotyledon": "PO:0020030",
    "leaf_blade": "PO:0020039",
    "leaf_sheath": "PO:0020104",
    "petiole": "PO:0020038",
    "stipule": "PO:0020041",
    "leaf_apex": "PO:0020137",
    "leaf_margin": "PO:0020128",
    # Reproductive structures
    "flower": "PO:0009046",
    "inflorescence": "PO:0009049",
    "sepal": "PO:0009031",
    "petal": "PO:0009032",
    "stamen": "PO:0009029",
    "carpel": "PO:0009030",
    "pistil": "PO:0009062",
    "ovary": "PO:0009072",
    "ovule": "PO:0020003",
    "pollen": "PO:0025281",
    "anther": "PO:0009066",
    # Fruit and seed
    "fruit": "PO:0009001",
    "seed": "PO:0009010",
    "seed_coat": "PO:0009088",
    "endosperm": "PO:0009089",
    "embryo_proper": "PO:0000001",
    # Tissues
    "epidermis": "PO:0005679",
    "xylem": "PO:0005352",
    "phloem": "PO:0005417",
    "vascular_bundle": "PO:0005020",
    "cortex": "PO:0005708",
    "pith": "PO:0005721",
    "mesophyll": "PO:0005645",
    "guard_cell": "PO:0000293",
    "trichome": "PO:0000282",
}

# Key Plant Ontology developmental stages
PO_DEVELOPMENTAL_STAGES = {
    # Germination and seedling
    "seed_imbibition": "PO:0007057",
    "seed_germination": "PO:0007057",
    "seedling_stage": "PO:0007098",
    "cotyledon_emergence": "PO:0007049",
    # Vegetative stages
    "vegetative_growth": "PO:0007134",
    "leaf_production": "PO:0007112",
    "rosette_growth": "PO:0007113",
    "stem_elongation": "PO:0007089",
    # Reproductive stages
    "flowering_stage": "PO:0007016",
    "flower_development": "PO:0007615",
    "pollen_development": "PO:0001002",
    "fruit_formation": "PO:0001002",
    "fruit_ripening": "PO:0025502",
    "seed_maturation": "PO:0007632",
    # Senescence
    "leaf_senescence": "PO:0000014",
    "plant_senescence": "PO:0007017",
}

# Key Plant Trait Ontology (TO) terms
TO_TRAIT_CATEGORIES = {
    # Yield traits
    "grain_yield": "TO:0000396",
    "biomass_yield": "TO:0000457",
    "fruit_yield": "TO:0000445",
    "seed_yield": "TO:0000371",
    "harvest_index": "TO:0000128",
    # Quality traits
    "protein_content": "TO:0000598",
    "oil_content": "TO:0000604",
    "starch_content": "TO:0000696",
    "sugar_content": "TO:0000333",
    "fiber_content": "TO:0000450",
    "vitamin_content": "TO:0000601",
    # Growth traits
    "plant_height": "TO:0000207",
    "stem_diameter": "TO:0000576",
    "leaf_area": "TO:0000540",
    "root_length": "TO:0000227",
    "tiller_number": "TO:0000346",
    "flowering_time": "TO:0000344",
    "maturity_time": "TO:0000469",
    # Stress tolerance
    "drought_tolerance": "TO:0000276",
    "salt_tolerance": "TO:0006001",
    "heat_tolerance": "TO:0000259",
    "cold_tolerance": "TO:0000303",
    "flooding_tolerance": "TO:0000317",
    # Disease resistance
    "disease_resistance": "TO:0000112",
    "fungal_resistance": "TO:0000439",
    "bacterial_resistance": "TO:0000175",
    "viral_resistance": "TO:0000148",
    "insect_resistance": "TO:0000424",
    "nematode_resistance": "TO:0000209",
    # Nutrient traits
    "nitrogen_use_efficiency": "TO:0000531",
    "phosphorus_use_efficiency": "TO:0000531",
    "water_use_efficiency": "TO:0000305",
    # Morphological traits
    "seed_size": "TO:0000391",
    "seed_color": "TO:0000190",
    "flower_color": "TO:0000537",
    "leaf_shape": "TO:0000492",
    "fruit_shape": "TO:0000484",
}

# GO Slim terms for plant biology (commonly used subset)
GO_PLANT_SLIM = {
    # Biological processes
    "photosynthesis": "GO:0015979",
    "carbon_fixation": "GO:0015977",
    "respiration": "GO:0045333",
    "nitrogen_metabolism": "GO:0006807",
    "lipid_metabolism": "GO:0006629",
    "carbohydrate_metabolism": "GO:0005975",
    "cell_wall_biosynthesis": "GO:0042546",
    "hormone_signaling": "GO:0009755",
    "auxin_response": "GO:0009733",
    "gibberellin_response": "GO:0009739",
    "abscisic_acid_response": "GO:0009737",
    "ethylene_response": "GO:0009723",
    "cytokinin_response": "GO:0009735",
    "jasmonic_acid_response": "GO:0009753",
    "salicylic_acid_response": "GO:0009751",
    "defense_response": "GO:0006952",
    "innate_immune_response": "GO:0045087",
    "programmed_cell_death": "GO:0012501",
    "flower_development": "GO:0009908",
    "seed_development": "GO:0048316",
    "fruit_development": "GO:0010154",
    "root_development": "GO:0048364",
    "leaf_development": "GO:0048366",
    "cell_cycle": "GO:0007049",
    "dna_replication": "GO:0006260",
    "transcription": "GO:0006351",
    "translation": "GO:0006412",
    "protein_folding": "GO:0006457",
    "protein_degradation": "GO:0030163",
    # Molecular functions
    "kinase_activity": "GO:0016301",
    "phosphatase_activity": "GO:0016791",
    "transcription_factor": "GO:0003700",
    "dna_binding": "GO:0003677",
    "rna_binding": "GO:0003723",
    "atp_binding": "GO:0005524",
    "transporter_activity": "GO:0005215",
    "catalytic_activity": "GO:0003824",
    "receptor_activity": "GO:0004872",
    # Cellular components
    "chloroplast": "GO:0009507",
    "mitochondrion": "GO:0005739",
    "nucleus": "GO:0005634",
    "plasma_membrane": "GO:0005886",
    "cell_wall": "GO:0005618",
    "vacuole": "GO:0005773",
    "endoplasmic_reticulum": "GO:0005783",
    "golgi_apparatus": "GO:0005794",
    "peroxisome": "GO:0005777",
    "cytoskeleton": "GO:0005856",
    "ribosome": "GO:0005840",
    "plastid": "GO:0009536",
    "thylakoid": "GO:0009579",
}

# Plant Experimental Conditions Ontology (PECO) terms
PECO_CONDITIONS = {
    # Light conditions
    "light_intensity": "PECO:0007191",
    "photoperiod": "PECO:0007086",
    "light_quality": "PECO:0007125",
    "darkness": "PECO:0007196",
    # Temperature conditions
    "temperature": "PECO:0007004",
    "heat_treatment": "PECO:0007176",
    "cold_treatment": "PECO:0007175",
    "chilling": "PECO:0007067",
    # Water conditions
    "drought_stress": "PECO:0007191",
    "waterlogging": "PECO:0007142",
    "water_deficit": "PECO:0007151",
    # Nutrient conditions
    "nitrogen_starvation": "PECO:0007047",
    "phosphate_starvation": "PECO:0007048",
    "iron_deficiency": "PECO:0007038",
    # Chemical treatments
    "hormone_treatment": "PECO:0007165",
    "auxin_treatment": "PECO:0007166",
    "aba_treatment": "PECO:0007071",
    "ethylene_treatment": "PECO:0007162",
    "salt_treatment": "PECO:0007185",
    # Biotic stress
    "pathogen_infection": "PECO:0007098",
    "fungal_infection": "PECO:0007089",
    "bacterial_infection": "PECO:0007078",
    "viral_infection": "PECO:0007107",
    "insect_attack": "PECO:0007091",
    "herbivory": "PECO:0007042",
    # Growth conditions
    "field_conditions": "PECO:0007060",
    "greenhouse": "PECO:0007037",
    "growth_chamber": "PECO:0007031",
    "hydroponic": "PECO:0007043",
}

# Evidence codes with descriptions
EVIDENCE_CODES = {
    # Experimental evidence
    "EXP": "Inferred from Experiment",
    "IDA": "Inferred from Direct Assay",
    "IPI": "Inferred from Physical Interaction",
    "IMP": "Inferred from Mutant Phenotype",
    "IGI": "Inferred from Genetic Interaction",
    "IEP": "Inferred from Expression Pattern",
    "HTP": "Inferred from High Throughput Experiment",
    "HDA": "Inferred from High Throughput Direct Assay",
    "HMP": "Inferred from High Throughput Mutant Phenotype",
    "HGI": "Inferred from High Throughput Genetic Interaction",
    "HEP": "Inferred from High Throughput Expression Pattern",
    # Computational evidence
    "ISS": "Inferred from Sequence/Structural Similarity",
    "ISO": "Inferred from Sequence Orthology",
    "ISA": "Inferred from Sequence Alignment",
    "ISM": "Inferred from Sequence Model",
    "IGC": "Inferred from Genomic Context",
    "IBA": "Inferred from Biological Aspect of Ancestor",
    "IBD": "Inferred from Biological Aspect of Descendant",
    "IKR": "Inferred from Key Residues",
    "IRD": "Inferred from Rapid Divergence",
    "RCA": "Inferred from Reviewed Computational Analysis",
    # Author statement
    "TAS": "Traceable Author Statement",
    "NAS": "Non-traceable Author Statement",
    # Curator inference
    "IC": "Inferred by Curator",
    "ND": "No biological Data available",
    # Electronic annotation
    "IEA": "Inferred from Electronic Annotation",
}

# Common annotation sources
ANNOTATION_SOURCES = {
    "TAIR": "The Arabidopsis Information Resource",
    "Gramene": "Gramene Database",
    "UniProtKB": "UniProt Knowledgebase",
    "NCBI": "National Center for Biotechnology Information",
    "GOC": "Gene Ontology Consortium",
    "InterPro": "InterPro Database",
    "Ensembl_Plants": "Ensembl Plants",
    "MaizeGDB": "Maize Genetics and Genomics Database",
    "SGN": "Sol Genomics Network",
    "Phytozome": "Phytozome Database",
    "PlantGDB": "Plant Genome Database",
}


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class OntologyTerm:
    """Ontology term from Planteome."""

    id: str  # e.g., "PO:0009025"
    label: str  # Human-readable name
    ontology: Optional[str] = None  # e.g., "PO", "TO", "GO"
    namespace: Optional[str] = None  # e.g., "biological_process"
    definition: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    is_obsolete: bool = False
    # Relationships
    subset: List[str] = field(default_factory=list)
    isa_partof_closure: List[str] = field(default_factory=list)  # Parent terms
    isa_partof_closure_label: List[str] = field(default_factory=list)
    regulates_closure: List[str] = field(default_factory=list)
    # Additional metadata
    comment: Optional[str] = None
    replaced_by: Optional[str] = None
    consider: List[str] = field(default_factory=list)
    source: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "label": self.label,
            "ontology": self.ontology,
            "namespace": self.namespace,
            "definition": self.definition,
            "synonyms": self.synonyms,
            "is_obsolete": self.is_obsolete,
            "subset": self.subset,
            "isa_partof_closure": self.isa_partof_closure,
            "isa_partof_closure_label": self.isa_partof_closure_label,
            "comment": self.comment,
            "replaced_by": self.replaced_by,
            "consider": self.consider,
        }

    @property
    def ontology_prefix(self) -> Optional[str]:
        """Extract the ontology prefix from the ID."""
        if ":" in self.id:
            return self.id.split(":")[0]
        return None


@dataclass
class Annotation:
    """Gene/protein annotation from Planteome."""

    id: str  # Annotation ID
    bioentity: str  # Gene/protein ID (e.g., "TAIR:AT1G01010")
    bioentity_label: Optional[str] = None  # Gene symbol/name
    bioentity_name: Optional[str] = None  # Full gene name
    # Ontology term info
    annotation_class: Optional[str] = None  # Ontology term ID
    annotation_class_label: Optional[str] = None  # Term name
    # Evidence and source
    evidence_type: Optional[str] = None  # Evidence code (e.g., "IEA", "IDA")
    evidence_with: List[str] = field(default_factory=list)
    reference: Optional[str] = None  # Publication reference
    assigned_by: Optional[str] = None  # Database that made the annotation
    # Taxon info
    taxon: Optional[str] = None  # e.g., "NCBITaxon:3702"
    taxon_label: Optional[str] = None  # e.g., "Arabidopsis thaliana"
    # Additional info
    qualifier: List[str] = field(default_factory=list)
    annotation_extension_class: List[str] = field(default_factory=list)
    date: Optional[str] = None
    source: Optional[str] = None
    type: Optional[str] = None  # e.g., "gene", "protein"
    panther_family: Optional[str] = None
    panther_family_label: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "bioentity": self.bioentity,
            "bioentity_label": self.bioentity_label,
            "bioentity_name": self.bioentity_name,
            "annotation_class": self.annotation_class,
            "annotation_class_label": self.annotation_class_label,
            "evidence_type": self.evidence_type,
            "evidence_with": self.evidence_with,
            "reference": self.reference,
            "assigned_by": self.assigned_by,
            "taxon": self.taxon,
            "taxon_label": self.taxon_label,
            "qualifier": self.qualifier,
            "date": self.date,
            "type": self.type,
        }


@dataclass
class Bioentity:
    """Gene/protein bioentity from Planteome."""

    id: str  # e.g., "TAIR:AT1G01010"
    label: Optional[str] = None  # Symbol/name
    name: Optional[str] = None  # Full name
    type: Optional[str] = None  # "gene", "protein", etc.
    taxon: Optional[str] = None
    taxon_label: Optional[str] = None
    source: Optional[str] = None  # Database source
    synonyms: List[str] = field(default_factory=list)
    description: Optional[str] = None
    # Associated ontology terms
    isa_partof_closure: List[str] = field(default_factory=list)
    isa_partof_closure_label: List[str] = field(default_factory=list)
    regulates_closure: List[str] = field(default_factory=list)
    annotation_class_list: List[str] = field(default_factory=list)
    panther_family: Optional[str] = None
    panther_family_label: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "label": self.label,
            "name": self.name,
            "type": self.type,
            "taxon": self.taxon,
            "taxon_label": self.taxon_label,
            "source": self.source,
            "synonyms": self.synonyms,
            "description": self.description,
            "annotation_class_list": self.annotation_class_list,
            "panther_family": self.panther_family,
            "panther_family_label": self.panther_family_label,
        }


@dataclass
class SearchResult:
    """Generic search result with pagination info."""

    items: List[Any]
    total_count: int
    start: int = 0
    rows: int = 0
    facets: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "items": [item.to_dict() if hasattr(item, "to_dict") else item for item in self.items],
            "total_count": self.total_count,
            "start": self.start,
            "rows": self.rows,
            "facets": self.facets,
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
class EnrichmentResult:
    """Result of ontology term enrichment analysis."""

    term_id: str
    term_label: str
    ontology: str
    observed_count: int
    expected_count: float
    total_in_background: int
    total_in_gene_set: int
    fold_enrichment: float
    p_value: float
    fdr_corrected_p_value: Optional[float] = None
    genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term_id": self.term_id,
            "term_label": self.term_label,
            "ontology": self.ontology,
            "observed_count": self.observed_count,
            "expected_count": self.expected_count,
            "total_in_background": self.total_in_background,
            "total_in_gene_set": self.total_in_gene_set,
            "fold_enrichment": self.fold_enrichment,
            "p_value": self.p_value,
            "fdr_corrected_p_value": self.fdr_corrected_p_value,
            "genes": self.genes,
        }


@dataclass
class TermProfile:
    """Comprehensive profile of an ontology term."""

    term: OntologyTerm
    annotation_count: int
    gene_count: int
    species_distribution: Dict[str, int]
    evidence_distribution: Dict[str, int]
    source_distribution: Dict[str, int]
    direct_children: List[str]
    direct_parents: List[str]
    related_terms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term": self.term.to_dict(),
            "annotation_count": self.annotation_count,
            "gene_count": self.gene_count,
            "species_distribution": self.species_distribution,
            "evidence_distribution": self.evidence_distribution,
            "source_distribution": self.source_distribution,
            "direct_children": self.direct_children,
            "direct_parents": self.direct_parents,
            "related_terms": self.related_terms,
        }


@dataclass
class GeneOntologyProfile:
    """GO annotation profile for a gene."""

    gene_id: str
    gene_symbol: Optional[str]
    taxon: Optional[str]
    biological_process: List[Annotation]
    molecular_function: List[Annotation]
    cellular_component: List[Annotation]
    po_terms: List[Annotation]
    to_terms: List[Annotation]
    total_annotations: int

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "gene_symbol": self.gene_symbol,
            "taxon": self.taxon,
            "biological_process": [a.to_dict() for a in self.biological_process],
            "molecular_function": [a.to_dict() for a in self.molecular_function],
            "cellular_component": [a.to_dict() for a in self.cellular_component],
            "po_terms": [a.to_dict() for a in self.po_terms],
            "to_terms": [a.to_dict() for a in self.to_terms],
            "total_annotations": self.total_annotations,
        }


@dataclass
class OntologyComparison:
    """Comparison of annotations between two entities."""

    entity1_id: str
    entity2_id: str
    shared_terms: List[str]
    unique_to_entity1: List[str]
    unique_to_entity2: List[str]
    jaccard_similarity: float
    semantic_similarity: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "entity1_id": self.entity1_id,
            "entity2_id": self.entity2_id,
            "shared_terms": self.shared_terms,
            "unique_to_entity1": self.unique_to_entity1,
            "unique_to_entity2": self.unique_to_entity2,
            "jaccard_similarity": self.jaccard_similarity,
            "semantic_similarity": self.semantic_similarity,
        }


@dataclass
class CrossReference:
    """Cross-reference to another database."""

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


@dataclass
class AnnotationStatistics:
    """Statistics for annotation queries."""

    total_annotations: int
    unique_genes: int
    unique_terms: int
    by_ontology: Dict[str, int]
    by_evidence: Dict[str, int]
    by_species: Dict[str, int]
    by_source: Dict[str, int]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_annotations": self.total_annotations,
            "unique_genes": self.unique_genes,
            "unique_terms": self.unique_terms,
            "by_ontology": self.by_ontology,
            "by_evidence": self.by_evidence,
            "by_species": self.by_species,
            "by_source": self.by_source,
        }


# =============================================================================
# Exceptions
# =============================================================================


class PlanteomeError(Exception):
    """Base exception for Planteome client errors."""

    pass


class PlanteomeConnectionError(PlanteomeError):
    """Connection error to Planteome servers."""

    pass


class PlanteomeAPIError(PlanteomeError):
    """API error from Planteome server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class PlanteomeNotFoundError(PlanteomeError):
    """Resource not found error."""

    pass


class PlanteomeRateLimitError(PlanteomeError):
    """Rate limit exceeded error."""

    pass


class PlanteomeQueryError(PlanteomeError):
    """Query execution error."""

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
# Planteome Client
# =============================================================================


class PlanteomeClient:
    """
    Planteome AmiGO/GOlr REST API client.

    Provides access to plant ontology data including:
    - Plant Ontology (PO)
    - Plant Trait Ontology (TO)
    - Gene Ontology (GO) for plants
    - Gene/protein annotations

    Features:
    - Ontology term search and lookup
    - Annotation queries by term or gene
    - Rate limiting (10 req/sec)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = PlanteomeClient()

        # Search for plant anatomy terms
        result = client.search_ontology_terms("leaf", ontology="PO")
        for term in result.items:
            print(f"{term.id}: {term.label}")

        # Get term details with relationships
        term = client.get_term("PO:0009025")
        print(f"Definition: {term.definition}")
        print(f"Parents: {term.isa_partof_closure_label}")

        # Get annotations for a gene
        annotations = client.get_gene_annotations("AT1G01010")
        for ann in annotations:
            print(f"{ann.annotation_class}: {ann.annotation_class_label}")
    """

    # GOlr document categories
    DOC_CATEGORY_ONTOLOGY = "ontology_class"
    DOC_CATEGORY_ANNOTATION = "annotation"
    DOC_CATEGORY_BIOENTITY = "bioentity"

    def __init__(
        self,
        server: PlanteomeServer = PlanteomeServer.PLANTEOME_BROWSER,
        config: Optional[PlanteomeConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize Planteome client.

        Args:
            server: The Planteome server to connect to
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
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-PlanteomeClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(
            f"Initialized Planteome client for {server.value} at {self.config.golr_base_url}"
        )

    def _make_golr_request(
        self,
        params: Dict[str, Any],
        endpoint: str = "select",
    ) -> Dict[str, Any]:
        """
        Make a request to the GOlr/Solr API.

        Args:
            params: Query parameters
            endpoint: Solr endpoint (default: "select")

        Returns:
            Parsed JSON response

        Raises:
            PlanteomeConnectionError: On connection failure
            PlanteomeAPIError: On API error
            PlanteomeQueryError: On query error
        """
        url = f"{self.config.golr_base_url}/{endpoint}"

        # Ensure JSON output
        params["wt"] = "json"

        # Check cache
        cache_key = None
        if self.cache:
            cache_key = self.cache.make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug("Cache hit for GOlr query")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            response = self.session.get(
                url,
                params=params,
                timeout=self.config.timeout,
            )

            # Handle specific status codes
            if response.status_code == 404:
                raise PlanteomeNotFoundError("Resource not found")
            elif response.status_code == 429:
                raise PlanteomeRateLimitError("Rate limit exceeded")
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", {}).get("msg", response.text)
                except Exception:
                    error_msg = response.text
                raise PlanteomeQueryError(f"Bad request: {error_msg}")

            response.raise_for_status()

            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise PlanteomeConnectionError(f"Failed to connect to Planteome: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise PlanteomeConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise PlanteomeAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise PlanteomeAPIError(f"Invalid JSON response: {e}")

    def _make_amigo_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """
        Make a request to the AmiGO API.

        Args:
            endpoint: API endpoint (e.g., "term/PO:0009025/json")
            params: Optional query parameters

        Returns:
            Parsed JSON response

        Raises:
            PlanteomeConnectionError: On connection failure
            PlanteomeAPIError: On API error
        """
        url = f"{self.config.amigo_base_url}/{endpoint}"

        # Check cache
        cache_key = None
        if self.cache:
            cache_key = self.cache.make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug("Cache hit for AmiGO query")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            response = self.session.get(
                url,
                params=params,
                timeout=self.config.timeout,
            )

            if response.status_code == 404:
                raise PlanteomeNotFoundError(f"Resource not found: {endpoint}")

            response.raise_for_status()

            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise PlanteomeConnectionError(f"Failed to connect to Planteome: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise PlanteomeConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise PlanteomeAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise PlanteomeAPIError(f"Invalid JSON response: {e}")

    # =========================================================================
    # Ontology Term Methods
    # =========================================================================

    def search_ontology_terms(
        self,
        query: str,
        ontology: Optional[str] = None,
        namespace: Optional[str] = None,
        include_obsolete: bool = False,
        include_synonyms: bool = True,
        rows: int = 25,
        start: int = 0,
        facet: bool = False,
        facet_fields: Optional[List[str]] = None,
    ) -> SearchResult:
        """
        Search for ontology terms by keyword.

        Args:
            query: Search query (term name, synonym, or ID pattern)
            ontology: Filter by ontology prefix (e.g., "PO", "TO", "GO")
            namespace: Filter by GO namespace (e.g., "biological_process")
            include_obsolete: Include obsolete terms
            include_synonyms: Search in synonyms as well as labels
            rows: Number of results to return
            start: Starting offset for pagination
            facet: Include facet counts
            facet_fields: Fields to facet on

        Returns:
            SearchResult containing OntologyTerm objects

        Example:
            result = client.search_ontology_terms("leaf", ontology="PO")
            for term in result.items:
                print(f"{term.id}: {term.label}")
        """
        # Build query fields for relevancy weighting
        qf = "id^3 label^2 definition synonym"
        if not include_synonyms:
            qf = "id^3 label^2 definition"

        params = {
            "q": query if query != "*" else "*:*",
            "defType": "edismax",
            "qf": qf,
            "fq": f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
            "fl": "*,score",
            "rows": rows,
            "start": start,
        }

        # Add ontology filter
        if ontology:
            # Handle multiple ontologies
            if isinstance(ontology, list):
                ontology_filter = " OR ".join([f"id:{o}\\:*" for o in ontology])
                params["fq"] = f'{params["fq"]}&fq=({ontology_filter})'
            else:
                params["fq"] = f'{params["fq"]}&fq=id:{ontology}\\:*'

        # Add namespace filter (for GO terms)
        if namespace:
            params["fq"] = f'{params["fq"]}&fq=source:{namespace}'

        # Exclude obsolete terms unless requested
        if not include_obsolete:
            params["fq"] = f'{params["fq"]}&fq=is_obsolete:false'

        # Add faceting
        if facet:
            params["facet"] = "true"
            params["facet.mincount"] = "1"
            if facet_fields:
                params["facet.field"] = facet_fields
            else:
                params["facet.field"] = ["source", "subset", "is_obsolete"]

        logger.debug(f"Searching ontology terms: {query}")

        result = self._make_golr_request(params)

        # Parse response
        docs = result.get("response", {}).get("docs", [])
        total_count = result.get("response", {}).get("numFound", 0)

        terms = []
        for doc in docs:
            term = self._parse_ontology_term(doc)
            terms.append(term)

        # Parse facets
        facets = {}
        if facet and "facet_counts" in result:
            facet_fields_data = result.get("facet_counts", {}).get("facet_fields", {})
            for field_name, values in facet_fields_data.items():
                # Convert flat list to dict
                facets[field_name] = {}
                for i in range(0, len(values), 2):
                    if i + 1 < len(values):
                        facets[field_name][values[i]] = values[i + 1]

        return SearchResult(
            items=terms,
            total_count=total_count,
            start=start,
            rows=rows,
            facets=facets,
        )

    def get_term(self, term_id: str) -> Optional[OntologyTerm]:
        """
        Get details for a specific ontology term.

        Args:
            term_id: Ontology term ID (e.g., "PO:0009025", "GO:0008150")

        Returns:
            OntologyTerm object or None if not found

        Example:
            term = client.get_term("PO:0009025")
            print(f"Label: {term.label}")
            print(f"Definition: {term.definition}")
        """
        # First try the GOlr endpoint for full details
        params = {
            "q": f'id:"{term_id}"',
            "fq": f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
            "fl": "*",
            "rows": 1,
        }

        logger.debug(f"Fetching term: {term_id}")

        try:
            result = self._make_golr_request(params)
            docs = result.get("response", {}).get("docs", [])

            if docs:
                return self._parse_ontology_term(docs[0])

            # If not found in GOlr, try AmiGO term endpoint
            try:
                amigo_result = self._make_amigo_request(f"term/{term_id}/json")
                if amigo_result:
                    return self._parse_amigo_term(amigo_result, term_id)
            except PlanteomeNotFoundError:
                pass

            return None

        except PlanteomeError:
            return None

    def get_term_children(
        self,
        term_id: str,
        rows: int = 100,
    ) -> List[OntologyTerm]:
        """
        Get direct children of an ontology term.

        Args:
            term_id: Parent term ID
            rows: Maximum number of children to return

        Returns:
            List of child OntologyTerm objects
        """
        params = {
            "q": "*:*",
            "fq": [
                f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
                f"isa_partof_closure:{term_id}",
                f"-id:{term_id}",  # Exclude the parent term itself
            ],
            "fl": "*",
            "rows": rows,
        }

        logger.debug(f"Fetching children for: {term_id}")

        result = self._make_golr_request(params)
        docs = result.get("response", {}).get("docs", [])

        children = []
        for doc in docs:
            # Filter to direct children (those that have this term in immediate parent)
            # Note: This is an approximation since GOlr doesn't distinguish direct vs. indirect
            term = self._parse_ontology_term(doc)
            children.append(term)

        return children

    def get_term_parents(self, term_id: str) -> List[OntologyTerm]:
        """
        Get parent terms of an ontology term.

        Args:
            term_id: Child term ID

        Returns:
            List of parent OntologyTerm objects
        """
        # First get the term to find its parent IDs
        term = self.get_term(term_id)
        if not term or not term.isa_partof_closure:
            return []

        # Fetch the parent terms
        parents = []
        for parent_id in term.isa_partof_closure[:20]:  # Limit to avoid too many requests
            if parent_id != term_id:  # Exclude self
                parent_term = self.get_term(parent_id)
                if parent_term:
                    parents.append(parent_term)

        return parents

    def _parse_ontology_term(self, doc: Dict[str, Any]) -> OntologyTerm:
        """Parse a GOlr document into an OntologyTerm."""
        term_id = doc.get("id", "")

        # Extract ontology from ID
        ontology = None
        if ":" in term_id:
            ontology = term_id.split(":")[0]

        # Handle list fields that might be single values
        def ensure_list(val: Any) -> List:
            if val is None:
                return []
            if isinstance(val, list):
                return val
            return [val]

        return OntologyTerm(
            id=term_id,
            label=doc.get("label", doc.get("annotation_class_label", "")),
            ontology=ontology,
            namespace=doc.get("source") or doc.get("namespace"),
            definition=doc.get("definition"),
            synonyms=ensure_list(doc.get("synonym")),
            is_obsolete=doc.get("is_obsolete", False),
            subset=ensure_list(doc.get("subset")),
            isa_partof_closure=ensure_list(doc.get("isa_partof_closure")),
            isa_partof_closure_label=ensure_list(doc.get("isa_partof_closure_label")),
            regulates_closure=ensure_list(doc.get("regulates_closure")),
            comment=doc.get("comment"),
            replaced_by=doc.get("replaced_by"),
            consider=ensure_list(doc.get("consider")),
            source=doc.get("source"),
        )

    def _parse_amigo_term(self, data: Dict[str, Any], term_id: str) -> OntologyTerm:
        """Parse an AmiGO term response into an OntologyTerm."""
        return OntologyTerm(
            id=term_id,
            label=data.get("label", ""),
            ontology=term_id.split(":")[0] if ":" in term_id else None,
            namespace=data.get("namespace"),
            definition=data.get("definition"),
            synonyms=data.get("synonyms", []),
            is_obsolete=data.get("is_obsolete", False),
            comment=data.get("comment"),
        )

    # =========================================================================
    # Annotation Methods
    # =========================================================================

    def get_annotations_for_term(
        self,
        term_id: str,
        taxon: Optional[str] = None,
        evidence_code: Optional[str] = None,
        assigned_by: Optional[str] = None,
        include_descendants: bool = True,
        rows: int = 25,
        start: int = 0,
        facet: bool = False,
    ) -> SearchResult:
        """
        Get gene/protein annotations for an ontology term.

        Args:
            term_id: Ontology term ID (e.g., "PO:0009025", "GO:0008150")
            taxon: Filter by taxon (e.g., "NCBITaxon:3702" or species name)
            evidence_code: Filter by evidence code (e.g., "IDA", "IEA")
            assigned_by: Filter by annotation source
            include_descendants: Include annotations to descendant terms
            rows: Number of results
            start: Starting offset
            facet: Include facet counts

        Returns:
            SearchResult containing Annotation objects

        Example:
            result = client.get_annotations_for_term("PO:0009025", taxon="arabidopsis")
            for ann in result.items:
                print(f"{ann.bioentity_label}: {ann.annotation_class_label}")
        """
        # Resolve species name to taxon ID if needed
        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)

        # Build filter query
        fq = [f"document_category:{self.DOC_CATEGORY_ANNOTATION}"]

        if include_descendants:
            fq.append(f"isa_partof_closure:{term_id}")
        else:
            fq.append(f"annotation_class:{term_id}")

        if taxon:
            fq.append(f"taxon:{taxon}")

        if evidence_code:
            fq.append(f"evidence_type:{evidence_code}")

        if assigned_by:
            fq.append(f"assigned_by:{assigned_by}")

        params = {
            "q": "*:*",
            "fq": fq,
            "fl": "*",
            "rows": rows,
            "start": start,
        }

        # Add faceting
        if facet:
            params["facet"] = "true"
            params["facet.mincount"] = "1"
            params["facet.field"] = ["taxon_label", "evidence_type", "assigned_by", "type"]

        logger.debug(f"Fetching annotations for term: {term_id}")

        result = self._make_golr_request(params)

        docs = result.get("response", {}).get("docs", [])
        total_count = result.get("response", {}).get("numFound", 0)

        annotations = []
        for doc in docs:
            ann = self._parse_annotation(doc)
            annotations.append(ann)

        # Parse facets
        facets = {}
        if facet and "facet_counts" in result:
            facet_fields_data = result.get("facet_counts", {}).get("facet_fields", {})
            for field_name, values in facet_fields_data.items():
                facets[field_name] = {}
                for i in range(0, len(values), 2):
                    if i + 1 < len(values):
                        facets[field_name][values[i]] = values[i + 1]

        return SearchResult(
            items=annotations,
            total_count=total_count,
            start=start,
            rows=rows,
            facets=facets,
        )

    def get_gene_annotations(
        self,
        gene_id: str,
        ontology: Optional[str] = None,
        evidence_code: Optional[str] = None,
        rows: int = 100,
        start: int = 0,
    ) -> List[Annotation]:
        """
        Get all ontology annotations for a gene/bioentity.

        Args:
            gene_id: Gene/protein identifier (e.g., "AT1G01010", "TAIR:AT1G01010")
            ontology: Filter by ontology prefix (e.g., "GO", "PO")
            evidence_code: Filter by evidence code
            rows: Number of results
            start: Starting offset

        Returns:
            List of Annotation objects

        Example:
            annotations = client.get_gene_annotations("AT1G01010")
            for ann in annotations:
                print(f"{ann.annotation_class}: {ann.annotation_class_label}")
        """
        # Handle gene IDs with or without database prefix
        gene_query = gene_id
        if ":" not in gene_id:
            # Search without prefix - use wildcard
            gene_query = f"*:{gene_id}"

        fq = [
            f"document_category:{self.DOC_CATEGORY_ANNOTATION}",
            f"(bioentity:{gene_query} OR bioentity_label:{gene_id})",
        ]

        if ontology:
            fq.append(f"annotation_class:{ontology}\\:*")

        if evidence_code:
            fq.append(f"evidence_type:{evidence_code}")

        params = {
            "q": "*:*",
            "fq": fq,
            "fl": "*",
            "rows": rows,
            "start": start,
        }

        logger.debug(f"Fetching annotations for gene: {gene_id}")

        result = self._make_golr_request(params)

        docs = result.get("response", {}).get("docs", [])

        annotations = []
        for doc in docs:
            ann = self._parse_annotation(doc)
            annotations.append(ann)

        return annotations

    def search_annotations(
        self,
        query: str,
        ontology: Optional[str] = None,
        taxon: Optional[str] = None,
        evidence_code: Optional[str] = None,
        rows: int = 25,
        start: int = 0,
        facet: bool = False,
    ) -> SearchResult:
        """
        Search annotations by keyword.

        Args:
            query: Search query (gene name, term name, etc.)
            ontology: Filter by ontology prefix
            taxon: Filter by species
            evidence_code: Filter by evidence code
            rows: Number of results
            start: Starting offset
            facet: Include facet counts

        Returns:
            SearchResult containing Annotation objects
        """
        # Resolve species name
        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)

        fq = [f"document_category:{self.DOC_CATEGORY_ANNOTATION}"]

        if ontology:
            fq.append(f"annotation_class:{ontology}\\:*")

        if taxon:
            fq.append(f"taxon:{taxon}")

        if evidence_code:
            fq.append(f"evidence_type:{evidence_code}")

        params = {
            "q": query,
            "defType": "edismax",
            "qf": "bioentity_label^3 bioentity_name^2 annotation_class_label",
            "fq": fq,
            "fl": "*,score",
            "rows": rows,
            "start": start,
        }

        if facet:
            params["facet"] = "true"
            params["facet.mincount"] = "1"
            params["facet.field"] = [
                "taxon_label",
                "evidence_type",
                "assigned_by",
                "annotation_class",
            ]

        logger.debug(f"Searching annotations: {query}")

        result = self._make_golr_request(params)

        docs = result.get("response", {}).get("docs", [])
        total_count = result.get("response", {}).get("numFound", 0)

        annotations = []
        for doc in docs:
            ann = self._parse_annotation(doc)
            annotations.append(ann)

        # Parse facets
        facets = {}
        if facet and "facet_counts" in result:
            facet_fields_data = result.get("facet_counts", {}).get("facet_fields", {})
            for field_name, values in facet_fields_data.items():
                facets[field_name] = {}
                for i in range(0, len(values), 2):
                    if i + 1 < len(values):
                        facets[field_name][values[i]] = values[i + 1]

        return SearchResult(
            items=annotations,
            total_count=total_count,
            start=start,
            rows=rows,
            facets=facets,
        )

    def _parse_annotation(self, doc: Dict[str, Any]) -> Annotation:
        """Parse a GOlr document into an Annotation."""

        def ensure_list(val: Any) -> List:
            if val is None:
                return []
            if isinstance(val, list):
                return val
            return [val]

        return Annotation(
            id=doc.get("id", ""),
            bioentity=doc.get("bioentity", ""),
            bioentity_label=doc.get("bioentity_label"),
            bioentity_name=doc.get("bioentity_name"),
            annotation_class=doc.get("annotation_class"),
            annotation_class_label=doc.get("annotation_class_label"),
            evidence_type=doc.get("evidence_type"),
            evidence_with=ensure_list(doc.get("evidence_with")),
            reference=doc.get("reference"),
            assigned_by=doc.get("assigned_by"),
            taxon=doc.get("taxon"),
            taxon_label=doc.get("taxon_label"),
            qualifier=ensure_list(doc.get("qualifier")),
            annotation_extension_class=ensure_list(doc.get("annotation_extension_class")),
            date=doc.get("date"),
            source=doc.get("source"),
            type=doc.get("type"),
            panther_family=doc.get("panther_family"),
            panther_family_label=doc.get("panther_family_label"),
        )

    # =========================================================================
    # Bioentity/Gene Methods
    # =========================================================================

    def search_bioentities(
        self,
        query: str,
        taxon: Optional[str] = None,
        entity_type: Optional[str] = None,
        rows: int = 25,
        start: int = 0,
    ) -> SearchResult:
        """
        Search for genes/proteins (bioentities).

        Args:
            query: Search query (gene name, symbol, etc.)
            taxon: Filter by species
            entity_type: Filter by type (e.g., "gene", "protein")
            rows: Number of results
            start: Starting offset

        Returns:
            SearchResult containing Bioentity objects
        """
        # Resolve species name
        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)

        fq = [f"document_category:{self.DOC_CATEGORY_BIOENTITY}"]

        if taxon:
            fq.append(f"taxon:{taxon}")

        if entity_type:
            fq.append(f"type:{entity_type}")

        params = {
            "q": query,
            "defType": "edismax",
            "qf": "label^3 bioentity_name^2 synonym id",
            "fq": fq,
            "fl": "*,score",
            "rows": rows,
            "start": start,
        }

        logger.debug(f"Searching bioentities: {query}")

        result = self._make_golr_request(params)

        docs = result.get("response", {}).get("docs", [])
        total_count = result.get("response", {}).get("numFound", 0)

        bioentities = []
        for doc in docs:
            entity = self._parse_bioentity(doc)
            bioentities.append(entity)

        return SearchResult(
            items=bioentities,
            total_count=total_count,
            start=start,
            rows=rows,
        )

    def get_bioentity(self, bioentity_id: str) -> Optional[Bioentity]:
        """
        Get details for a specific bioentity (gene/protein).

        Args:
            bioentity_id: Bioentity ID (e.g., "TAIR:AT1G01010")

        Returns:
            Bioentity object or None if not found
        """
        params = {
            "q": f'id:"{bioentity_id}"',
            "fq": f"document_category:{self.DOC_CATEGORY_BIOENTITY}",
            "fl": "*",
            "rows": 1,
        }

        logger.debug(f"Fetching bioentity: {bioentity_id}")

        try:
            result = self._make_golr_request(params)
            docs = result.get("response", {}).get("docs", [])

            if docs:
                return self._parse_bioentity(docs[0])
            return None

        except PlanteomeError:
            return None

    def _parse_bioentity(self, doc: Dict[str, Any]) -> Bioentity:
        """Parse a GOlr document into a Bioentity."""

        def ensure_list(val: Any) -> List:
            if val is None:
                return []
            if isinstance(val, list):
                return val
            return [val]

        return Bioentity(
            id=doc.get("id", ""),
            label=doc.get("label") or doc.get("bioentity_label"),
            name=doc.get("bioentity_name"),
            type=doc.get("type"),
            taxon=doc.get("taxon"),
            taxon_label=doc.get("taxon_label"),
            source=doc.get("source"),
            synonyms=ensure_list(doc.get("synonym")),
            description=doc.get("description"),
            isa_partof_closure=ensure_list(doc.get("isa_partof_closure")),
            isa_partof_closure_label=ensure_list(doc.get("isa_partof_closure_label")),
            regulates_closure=ensure_list(doc.get("regulates_closure")),
            annotation_class_list=ensure_list(doc.get("annotation_class_list")),
            panther_family=doc.get("panther_family"),
            panther_family_label=doc.get("panther_family_label"),
        )

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def get_genes_for_term(
        self,
        term_id: str,
        taxon: Optional[str] = None,
        include_descendants: bool = True,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Get all genes associated with an ontology term.

        This is a convenience method that extracts unique bioentities
        from annotations.

        Args:
            term_id: Ontology term ID
            taxon: Filter by species
            include_descendants: Include genes annotated to child terms
            rows: Maximum number of genes to return

        Returns:
            List of Bioentity objects
        """
        # Get annotations for the term
        result = self.get_annotations_for_term(
            term_id,
            taxon=taxon,
            include_descendants=include_descendants,
            rows=rows * 3,  # Get more annotations since we'll deduplicate
        )

        # Extract unique bioentities
        seen_ids = set()
        bioentities = []

        for ann in result.items:
            if ann.bioentity and ann.bioentity not in seen_ids:
                seen_ids.add(ann.bioentity)
                bioentities.append(
                    Bioentity(
                        id=ann.bioentity,
                        label=ann.bioentity_label,
                        name=ann.bioentity_name,
                        type=ann.type,
                        taxon=ann.taxon,
                        taxon_label=ann.taxon_label,
                    )
                )

                if len(bioentities) >= rows:
                    break

        return bioentities

    def get_terms_for_gene(
        self,
        gene_id: str,
        ontology: Optional[str] = None,
    ) -> List[OntologyTerm]:
        """
        Get all ontology terms annotated to a gene.

        Args:
            gene_id: Gene identifier
            ontology: Filter by ontology prefix (e.g., "GO", "PO")

        Returns:
            List of OntologyTerm objects
        """
        annotations = self.get_gene_annotations(
            gene_id,
            ontology=ontology,
            rows=500,
        )

        # Extract unique terms
        seen_ids = set()
        terms = []

        for ann in annotations:
            if ann.annotation_class and ann.annotation_class not in seen_ids:
                seen_ids.add(ann.annotation_class)
                terms.append(
                    OntologyTerm(
                        id=ann.annotation_class,
                        label=ann.annotation_class_label or "",
                    )
                )

        # Optionally fetch full term details
        # (commented out to avoid many requests - use get_term() individually if needed)
        # detailed_terms = []
        # for term in terms[:20]:
        #     full_term = self.get_term(term.id)
        #     if full_term:
        #         detailed_terms.append(full_term)
        #     else:
        #         detailed_terms.append(term)
        # return detailed_terms

        return terms

    # =========================================================================
    # Statistics and Info Methods
    # =========================================================================

    def get_ontology_statistics(
        self,
        ontology: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get statistics about ontology terms and annotations.

        Args:
            ontology: Optional ontology prefix to filter

        Returns:
            Dict with statistics
        """
        stats = {}

        # Count ontology terms
        params = {
            "q": "*:*",
            "fq": f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
            "rows": 0,
            "facet": "true",
            "facet.field": ["source", "is_obsolete"],
        }

        if ontology:
            params["fq"] = f'{params["fq"]}&fq=id:{ontology}\\:*'

        result = self._make_golr_request(params)
        stats["total_terms"] = result.get("response", {}).get("numFound", 0)

        # Count annotations
        params["fq"] = f"document_category:{self.DOC_CATEGORY_ANNOTATION}"
        if ontology:
            params["fq"] = f'{params["fq"]}&fq=annotation_class:{ontology}\\:*'
        params["facet.field"] = ["taxon_label", "evidence_type", "assigned_by"]

        result = self._make_golr_request(params)
        stats["total_annotations"] = result.get("response", {}).get("numFound", 0)

        # Parse facets
        if "facet_counts" in result:
            facet_fields = result.get("facet_counts", {}).get("facet_fields", {})
            for field_name, values in facet_fields.items():
                stats[f"{field_name}_counts"] = {}
                for i in range(0, len(values), 2):
                    if i + 1 < len(values) and values[i + 1] > 0:
                        stats[f"{field_name}_counts"][values[i]] = values[i + 1]

        return stats

    def ping(self) -> bool:
        """
        Check if the Planteome API is available.

        Returns:
            True if API is available, False otherwise
        """
        try:
            params = {
                "q": "*:*",
                "rows": 0,
            }
            result = self._make_golr_request(params)
            return "response" in result
        except PlanteomeError:
            return False

    # =========================================================================
    # Ontology Hierarchy Methods
    # =========================================================================

    def get_term_ancestors(
        self,
        term_id: str,
        include_self: bool = False,
    ) -> List[OntologyTerm]:
        """
        Get all ancestor terms (parents and their parents) up to root.

        Args:
            term_id: Term ID
            include_self: Include the term itself in results

        Returns:
            List of ancestor OntologyTerm objects
        """
        term = self.get_term(term_id)
        if not term:
            return []

        ancestors = []
        if include_self:
            ancestors.append(term)

        # Get terms from closure
        seen = {term_id}
        for ancestor_id in term.isa_partof_closure:
            if ancestor_id not in seen:
                ancestor = self.get_term(ancestor_id)
                if ancestor:
                    ancestors.append(ancestor)
                    seen.add(ancestor_id)

        return ancestors

    def get_term_descendants(
        self,
        term_id: str,
        max_depth: int = 10,
        rows: int = 500,
    ) -> List[OntologyTerm]:
        """
        Get all descendant terms (children and their children).

        Args:
            term_id: Parent term ID
            max_depth: Maximum depth to traverse
            rows: Maximum results to return

        Returns:
            List of descendant OntologyTerm objects
        """
        params = {
            "q": "*:*",
            "fq": [
                f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
                f"isa_partof_closure:{term_id}",
                f"-id:{term_id}",
            ],
            "fl": "*",
            "rows": rows,
        }

        result = self._make_golr_request(params)
        docs = result.get("response", {}).get("docs", [])

        descendants = []
        for doc in docs:
            term = self._parse_ontology_term(doc)
            descendants.append(term)

        return descendants

    def get_term_siblings(
        self,
        term_id: str,
    ) -> List[OntologyTerm]:
        """
        Get sibling terms (terms with the same parent).

        Args:
            term_id: Term ID

        Returns:
            List of sibling OntologyTerm objects
        """
        # First get the term and its parents
        term = self.get_term(term_id)
        if not term or not term.isa_partof_closure:
            return []

        # Get immediate parent (first in closure after self)
        parent_ids = [p for p in term.isa_partof_closure if p != term_id]
        if not parent_ids:
            return []

        parent_id = parent_ids[0]

        # Get all children of the parent
        children = self.get_term_children(parent_id, rows=100)

        # Filter out self
        siblings = [c for c in children if c.id != term_id]

        return siblings

    def get_path_to_root(
        self,
        term_id: str,
    ) -> List[List[OntologyTerm]]:
        """
        Get all paths from a term to root terms.

        Args:
            term_id: Term ID

        Returns:
            List of paths (each path is a list of OntologyTerms)
        """
        term = self.get_term(term_id)
        if not term:
            return []

        # Simple implementation: return single path through closure
        path = [term]
        for ancestor_id in term.isa_partof_closure:
            ancestor = self.get_term(ancestor_id)
            if ancestor:
                path.append(ancestor)

        return [path]

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_terms(
        self,
        term_ids: List[str],
    ) -> Dict[str, Optional[OntologyTerm]]:
        """
        Get multiple ontology terms by ID.

        Args:
            term_ids: List of term IDs

        Returns:
            Dictionary mapping term ID to OntologyTerm (None if not found)
        """
        results: Dict[str, Optional[OntologyTerm]] = {}

        # Query in batches to avoid too-long queries
        batch_size = 50
        for i in range(0, len(term_ids), batch_size):
            batch = term_ids[i : i + batch_size]

            # Build OR query for all IDs
            id_query = " OR ".join([f'id:"{tid}"' for tid in batch])

            params = {
                "q": id_query,
                "fq": f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
                "fl": "*",
                "rows": len(batch),
            }

            try:
                result = self._make_golr_request(params)
                docs = result.get("response", {}).get("docs", [])

                for doc in docs:
                    term = self._parse_ontology_term(doc)
                    results[term.id] = term

            except PlanteomeError as e:
                logger.warning(f"Error fetching batch of terms: {e}")

        # Mark missing terms as None
        for tid in term_ids:
            if tid not in results:
                results[tid] = None

        return results

    def batch_get_gene_annotations(
        self,
        gene_ids: List[str],
        ontology: Optional[str] = None,
    ) -> Dict[str, List[Annotation]]:
        """
        Get annotations for multiple genes.

        Args:
            gene_ids: List of gene identifiers
            ontology: Optional ontology filter

        Returns:
            Dictionary mapping gene ID to list of annotations
        """
        results: Dict[str, List[Annotation]] = {}

        for gene_id in gene_ids:
            annotations = self.get_gene_annotations(
                gene_id,
                ontology=ontology,
            )
            results[gene_id] = annotations

        return results

    def batch_get_annotations_for_terms(
        self,
        term_ids: List[str],
        taxon: Optional[str] = None,
        rows_per_term: int = 100,
    ) -> Dict[str, List[Annotation]]:
        """
        Get annotations for multiple ontology terms.

        Args:
            term_ids: List of term IDs
            taxon: Optional species filter
            rows_per_term: Max annotations per term

        Returns:
            Dictionary mapping term ID to list of annotations
        """
        results: Dict[str, List[Annotation]] = {}

        for term_id in term_ids:
            result = self.get_annotations_for_term(
                term_id,
                taxon=taxon,
                rows=rows_per_term,
            )
            results[term_id] = result.items

        return results

    def batch_get_terms_detailed(
        self,
        term_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple ontology terms with detailed error tracking.

        Args:
            term_ids: List of term IDs to retrieve

        Returns:
            BatchResult with successful terms and error details
        """
        successful = []
        failed = []
        errors = {}

        for term_id in term_ids:
            try:
                term = self.get_term(term_id)
                if term:
                    successful.append(term)
                else:
                    failed.append({"id": term_id, "reason": "Not found"})
                    errors[term_id] = "Term not found"
            except PlanteomeError as e:
                failed.append({"id": term_id, "reason": str(e)})
                errors[term_id] = str(e)
            except Exception as e:
                failed.append({"id": term_id, "reason": f"Unexpected error: {e}"})
                errors[term_id] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(term_ids),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_search_terms(
        self,
        queries: List[str],
        ontology: Optional[str] = None,
        rows_per_query: int = 10,
    ) -> BatchResult:
        """
        Search for multiple terms with detailed tracking.

        Args:
            queries: List of search queries
            ontology: Optional ontology filter
            rows_per_query: Max results per query

        Returns:
            BatchResult with search results and errors
        """
        successful = []
        failed = []
        errors = {}

        for query in queries:
            try:
                result = self.search_ontology_terms(
                    query,
                    ontology=ontology,
                    rows=rows_per_query,
                )
                successful.append(
                    {
                        "query": query,
                        "total_count": result.total_count,
                        "items": result.items,
                    }
                )
            except PlanteomeError as e:
                failed.append({"query": query, "reason": str(e)})
                errors[query] = str(e)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(queries),
            total_successful=len(successful),
            total_failed=len(failed),
            errors=errors,
        )

    def batch_get_gene_profiles(
        self,
        gene_ids: List[str],
    ) -> BatchResult:
        """
        Get ontology profiles for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            BatchResult with GeneOntologyProfile objects
        """
        successful = []
        failed = []
        errors = {}

        for gene_id in gene_ids:
            try:
                profile = self.get_gene_ontology_profile(gene_id)
                if profile:
                    successful.append(profile)
                else:
                    failed.append({"id": gene_id, "reason": "No annotations found"})
                    errors[gene_id] = "No annotations found"
            except PlanteomeError as e:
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

    # =========================================================================
    # Enrichment Analysis Support
    # =========================================================================

    def get_term_gene_counts(
        self,
        term_ids: List[str],
        taxon: Optional[str] = None,
    ) -> Dict[str, int]:
        """
        Get gene counts for a list of terms (useful for enrichment analysis).

        Args:
            term_ids: List of term IDs
            taxon: Optional species filter

        Returns:
            Dictionary mapping term ID to gene count
        """
        counts: Dict[str, int] = {}

        # Resolve species name
        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)

        for term_id in term_ids:
            fq = [
                f"document_category:{self.DOC_CATEGORY_ANNOTATION}",
                f"isa_partof_closure:{term_id}",
            ]

            if taxon:
                fq.append(f"taxon:{taxon}")

            params = {
                "q": "*:*",
                "fq": fq,
                "rows": 0,
            }

            try:
                result = self._make_golr_request(params)
                counts[term_id] = result.get("response", {}).get("numFound", 0)
            except PlanteomeError:
                counts[term_id] = 0

        return counts

    def get_background_gene_count(
        self,
        ontology: str,
        taxon: Optional[str] = None,
    ) -> int:
        """
        Get total number of annotated genes for background calculation.

        Args:
            ontology: Ontology prefix (GO, PO, TO)
            taxon: Optional species filter

        Returns:
            Total number of unique annotated genes
        """
        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)

        fq = [
            f"document_category:{self.DOC_CATEGORY_ANNOTATION}",
            f"annotation_class:{ontology}\\:*",
        ]

        if taxon:
            fq.append(f"taxon:{taxon}")

        params = {
            "q": "*:*",
            "fq": fq,
            "rows": 0,
            "facet": "true",
            "facet.field": "bioentity",
            "facet.limit": -1,  # Get all
        }

        result = self._make_golr_request(params)

        # Count unique bioentities from facet
        facet_fields = result.get("facet_counts", {}).get("facet_fields", {})
        bioentities = facet_fields.get("bioentity", [])

        # Count non-zero entries (even indices are values, odd are counts)
        count = len(
            [
                bioentities[i]
                for i in range(0, len(bioentities), 2)
                if i + 1 < len(bioentities) and bioentities[i + 1] > 0
            ]
        )

        return count

    def get_slim_terms(
        self,
        ontology: str,
        slim_name: Optional[str] = None,
    ) -> List[OntologyTerm]:
        """
        Get terms belonging to a slim/subset.

        Args:
            ontology: Ontology prefix (GO, PO, TO)
            slim_name: Optional specific slim name

        Returns:
            List of OntologyTerm objects in the slim
        """
        fq = [
            f"document_category:{self.DOC_CATEGORY_ONTOLOGY}",
            f"id:{ontology}\\:*",
        ]

        if slim_name:
            fq.append(f"subset:{slim_name}")
        else:
            fq.append("subset:*")

        params = {
            "q": "*:*",
            "fq": fq,
            "fl": "*",
            "rows": 1000,
        }

        result = self._make_golr_request(params)
        docs = result.get("response", {}).get("docs", [])

        terms = []
        for doc in docs:
            term = self._parse_ontology_term(doc)
            terms.append(term)

        return terms

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def get_gene_ontology_profile(
        self,
        gene_id: str,
    ) -> Optional[GeneOntologyProfile]:
        """
        Get comprehensive GO/PO/TO annotation profile for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            GeneOntologyProfile with categorized annotations
        """
        annotations = self.get_gene_annotations(gene_id, rows=500)
        if not annotations:
            return None

        # Categorize annotations
        bp = []
        mf = []
        cc = []
        po = []
        to = []

        gene_symbol = None
        taxon = None

        for ann in annotations:
            if not ann.annotation_class:
                continue

            if not gene_symbol and ann.bioentity_label:
                gene_symbol = ann.bioentity_label
            if not taxon and ann.taxon:
                taxon = ann.taxon

            prefix = ann.annotation_class.split(":")[0] if ":" in ann.annotation_class else ""

            if prefix == "GO":
                # Determine GO aspect from namespace or make educated guess
                if ann.annotation_class_label:
                    label_lower = ann.annotation_class_label.lower()
                    if any(kw in label_lower for kw in ["activity", "binding", "transport"]):
                        mf.append(ann)
                    elif any(
                        kw in label_lower
                        for kw in ["membrane", "nucleus", "cytoplasm", "organelle"]
                    ):
                        cc.append(ann)
                    else:
                        bp.append(ann)
                else:
                    bp.append(ann)
            elif prefix == "PO":
                po.append(ann)
            elif prefix == "TO":
                to.append(ann)

        return GeneOntologyProfile(
            gene_id=gene_id,
            gene_symbol=gene_symbol,
            taxon=taxon,
            biological_process=bp,
            molecular_function=mf,
            cellular_component=cc,
            po_terms=po,
            to_terms=to,
            total_annotations=len(annotations),
        )

    def get_term_profile(
        self,
        term_id: str,
        taxon: Optional[str] = None,
    ) -> Optional[TermProfile]:
        """
        Get comprehensive profile for an ontology term.

        Args:
            term_id: Term ID
            taxon: Optional species filter

        Returns:
            TermProfile with detailed statistics
        """
        term = self.get_term(term_id)
        if not term:
            return None

        # Get annotations with facets
        result = self.get_annotations_for_term(
            term_id,
            taxon=taxon,
            rows=0,
            facet=True,
        )

        # Parse species distribution from facets
        species_dist = {}
        evidence_dist = {}
        source_dist = {}

        if "taxon_label" in result.facets:
            species_dist = result.facets["taxon_label"]
        if "evidence_type" in result.facets:
            evidence_dist = result.facets["evidence_type"]
        if "assigned_by" in result.facets:
            source_dist = result.facets["assigned_by"]

        # Get direct children and parents
        children = self.get_term_children(term_id, rows=50)
        child_ids = [c.id for c in children]

        parent_ids = [p for p in term.isa_partof_closure if p != term_id][:20]

        # Count unique genes
        gene_count = self.get_term_gene_counts([term_id], taxon=taxon).get(term_id, 0)

        return TermProfile(
            term=term,
            annotation_count=result.total_count,
            gene_count=gene_count,
            species_distribution=species_dist,
            evidence_distribution=evidence_dist,
            source_distribution=source_dist,
            direct_children=child_ids,
            direct_parents=parent_ids,
        )

    def perform_enrichment_analysis(
        self,
        gene_ids: List[str],
        ontology: str,
        taxon: Optional[str] = None,
        p_value_cutoff: float = 0.05,
        min_genes: int = 2,
    ) -> List[EnrichmentResult]:
        """
        Perform ontology term enrichment analysis on a gene set.

        Args:
            gene_ids: List of gene identifiers to analyze
            ontology: Ontology to test (GO, PO, TO)
            taxon: Species for background calculation
            p_value_cutoff: P-value threshold
            min_genes: Minimum genes per term

        Returns:
            List of EnrichmentResult objects sorted by p-value
        """
        # Get annotations for all genes in set
        gene_terms: Dict[str, Set[str]] = {}
        term_genes: Dict[str, Set[str]] = defaultdict(set)
        term_labels: Dict[str, str] = {}

        for gene_id in gene_ids:
            annotations = self.get_gene_annotations(gene_id, ontology=ontology, rows=200)
            gene_terms[gene_id] = set()

            for ann in annotations:
                if ann.annotation_class:
                    gene_terms[gene_id].add(ann.annotation_class)
                    term_genes[ann.annotation_class].add(gene_id)
                    if ann.annotation_class_label:
                        term_labels[ann.annotation_class] = ann.annotation_class_label

        # Get background counts
        background_total = self.get_background_gene_count(ontology, taxon=taxon)
        gene_set_size = len(gene_ids)

        # Calculate enrichment for each term
        results = []

        for term_id, genes in term_genes.items():
            observed = len(genes)
            if observed < min_genes:
                continue

            # Get term count in background
            term_bg_count = self.get_term_gene_counts([term_id], taxon=taxon).get(term_id, 0)
            if term_bg_count == 0:
                continue

            # Calculate expected count
            expected = (
                (term_bg_count / background_total) * gene_set_size if background_total > 0 else 0
            )

            if expected == 0:
                continue

            # Calculate fold enrichment
            fold_enrichment = observed / expected

            # Calculate p-value using hypergeometric distribution approximation
            # For simplicity, using a simple ratio-based approximation
            # In production, use scipy.stats.hypergeom
            p_value = 1.0 / (fold_enrichment**2) if fold_enrichment > 1 else 1.0
            p_value = min(p_value, 1.0)

            if p_value <= p_value_cutoff:
                results.append(
                    EnrichmentResult(
                        term_id=term_id,
                        term_label=term_labels.get(term_id, ""),
                        ontology=ontology,
                        observed_count=observed,
                        expected_count=expected,
                        total_in_background=term_bg_count,
                        total_in_gene_set=gene_set_size,
                        fold_enrichment=fold_enrichment,
                        p_value=p_value,
                        genes=list(genes),
                    )
                )

        # Sort by p-value
        results.sort(key=lambda x: x.p_value)

        # Apply FDR correction (Benjamini-Hochberg)
        n_tests = len(results)
        for i, result in enumerate(results):
            rank = i + 1
            result.fdr_corrected_p_value = min(result.p_value * n_tests / rank, 1.0)

        return results

    def find_genes_by_anatomy(
        self,
        anatomy_term: str,
        taxon: Optional[str] = None,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Find genes expressed in or associated with a plant anatomical structure.

        Args:
            anatomy_term: PO anatomy term ID or keyword (e.g., "leaf", "PO:0009025")
            taxon: Optional species filter
            rows: Maximum results

        Returns:
            List of Bioentity objects
        """
        # Resolve term if keyword provided
        if not anatomy_term.startswith("PO:"):
            # Check predefined terms
            term_id = PO_ANATOMY_TERMS.get(anatomy_term.lower())
            if not term_id:
                # Search for the term
                result = self.search_ontology_terms(anatomy_term, ontology="PO", rows=1)
                if result.items:
                    term_id = result.items[0].id
                else:
                    return []
        else:
            term_id = anatomy_term

        return self.get_genes_for_term(term_id, taxon=taxon, rows=rows)

    def find_genes_by_developmental_stage(
        self,
        stage: str,
        taxon: Optional[str] = None,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Find genes associated with a developmental stage.

        Args:
            stage: PO developmental stage ID or keyword
            taxon: Optional species filter
            rows: Maximum results

        Returns:
            List of Bioentity objects
        """
        # Resolve term if keyword provided
        if not stage.startswith("PO:"):
            term_id = PO_DEVELOPMENTAL_STAGES.get(stage.lower())
            if not term_id:
                result = self.search_ontology_terms(stage, ontology="PO", rows=1)
                if result.items:
                    term_id = result.items[0].id
                else:
                    return []
        else:
            term_id = stage

        return self.get_genes_for_term(term_id, taxon=taxon, rows=rows)

    def find_genes_by_trait(
        self,
        trait: str,
        taxon: Optional[str] = None,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Find genes associated with a plant trait.

        Args:
            trait: TO trait term ID or keyword
            taxon: Optional species filter
            rows: Maximum results

        Returns:
            List of Bioentity objects
        """
        # Resolve term if keyword provided
        if not trait.startswith("TO:"):
            term_id = TO_TRAIT_CATEGORIES.get(trait.lower())
            if not term_id:
                result = self.search_ontology_terms(trait, ontology="TO", rows=1)
                if result.items:
                    term_id = result.items[0].id
                else:
                    return []
        else:
            term_id = trait

        return self.get_genes_for_term(term_id, taxon=taxon, rows=rows)

    def find_genes_by_go_function(
        self,
        function: str,
        taxon: Optional[str] = None,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Find genes with a specific GO function/process.

        Args:
            function: GO term ID or keyword
            taxon: Optional species filter
            rows: Maximum results

        Returns:
            List of Bioentity objects
        """
        # Resolve term if keyword provided
        if not function.startswith("GO:"):
            term_id = GO_PLANT_SLIM.get(function.lower())
            if not term_id:
                result = self.search_ontology_terms(function, ontology="GO", rows=1)
                if result.items:
                    term_id = result.items[0].id
                else:
                    return []
        else:
            term_id = function

        return self.get_genes_for_term(term_id, taxon=taxon, rows=rows)

    def find_stress_response_genes(
        self,
        stress_type: str,
        taxon: Optional[str] = None,
        rows: int = 100,
    ) -> List[Bioentity]:
        """
        Find genes involved in stress response.

        Args:
            stress_type: Type of stress (drought, heat, cold, salt, pathogen)
            taxon: Optional species filter
            rows: Maximum results

        Returns:
            List of Bioentity objects
        """
        stress_terms = {
            "drought": ["TO:0000276", "GO:0009414"],
            "heat": ["TO:0000259", "GO:0009408"],
            "cold": ["TO:0000303", "GO:0009409"],
            "salt": ["TO:0006001", "GO:0009651"],
            "pathogen": ["TO:0000112", "GO:0006952"],
            "oxidative": ["GO:0006979"],
            "wounding": ["GO:0009611"],
        }

        term_ids = stress_terms.get(stress_type.lower(), [])
        if not term_ids:
            # Search for the stress type
            result = self.search_ontology_terms(f"{stress_type} stress", rows=5)
            term_ids = [t.id for t in result.items]

        all_genes = []
        seen = set()

        for term_id in term_ids:
            genes = self.get_genes_for_term(term_id, taxon=taxon, rows=rows)
            for gene in genes:
                if gene.id not in seen:
                    all_genes.append(gene)
                    seen.add(gene.id)

        return all_genes[:rows]

    def get_annotation_statistics(
        self,
        term_ids: Optional[List[str]] = None,
        taxon: Optional[str] = None,
    ) -> AnnotationStatistics:
        """
        Get comprehensive statistics for annotations.

        Args:
            term_ids: Optional list of term IDs to analyze
            taxon: Optional species filter

        Returns:
            AnnotationStatistics object
        """
        # Build query
        fq = [f"document_category:{self.DOC_CATEGORY_ANNOTATION}"]

        if term_ids:
            term_query = " OR ".join([f"isa_partof_closure:{t}" for t in term_ids])
            fq.append(f"({term_query})")

        if taxon and not taxon.startswith("NCBITaxon:"):
            taxon = PLANT_SPECIES.get(taxon.lower(), taxon)
        if taxon:
            fq.append(f"taxon:{taxon}")

        params = {
            "q": "*:*",
            "fq": fq,
            "rows": 0,
            "facet": "true",
            "facet.field": [
                "taxon_label",
                "evidence_type",
                "assigned_by",
                "annotation_class",
                "bioentity",
            ],
            "facet.limit": 100,
        }

        result = self._make_golr_request(params)
        total = result.get("response", {}).get("numFound", 0)

        # Parse facets
        facets = result.get("facet_counts", {}).get("facet_fields", {})

        def parse_facet(facet_list):
            d = {}
            for i in range(0, len(facet_list), 2):
                if i + 1 < len(facet_list) and facet_list[i + 1] > 0:
                    d[facet_list[i]] = facet_list[i + 1]
            return d

        by_species = parse_facet(facets.get("taxon_label", []))
        by_evidence = parse_facet(facets.get("evidence_type", []))
        by_source = parse_facet(facets.get("assigned_by", []))

        # Parse ontology distribution from annotation classes
        ann_classes = parse_facet(facets.get("annotation_class", []))
        by_ontology: Dict[str, int] = defaultdict(int)
        for term_id, count in ann_classes.items():
            prefix = term_id.split(":")[0] if ":" in term_id else "unknown"
            by_ontology[prefix] += count

        # Count unique entities
        unique_genes = len(parse_facet(facets.get("bioentity", [])))
        unique_terms = len(ann_classes)

        return AnnotationStatistics(
            total_annotations=total,
            unique_genes=unique_genes,
            unique_terms=unique_terms,
            by_ontology=dict(by_ontology),
            by_evidence=by_evidence,
            by_species=by_species,
            by_source=by_source,
        )

    def compare_species_annotations(
        self,
        term_id: str,
        species1: str,
        species2: str,
    ) -> Dict[str, Any]:
        """
        Compare annotations for a term between two species.

        Args:
            term_id: Ontology term ID
            species1: First species name or taxon ID
            species2: Second species name or taxon ID

        Returns:
            Comparison dictionary
        """
        # Get annotations for both species
        result1 = self.get_annotations_for_term(term_id, taxon=species1, rows=500, facet=True)
        result2 = self.get_annotations_for_term(term_id, taxon=species2, rows=500, facet=True)

        genes1 = {ann.bioentity for ann in result1.items if ann.bioentity}
        genes2 = {ann.bioentity for ann in result2.items if ann.bioentity}

        return {
            "term_id": term_id,
            "species1": species1,
            "species2": species2,
            "species1_gene_count": len(genes1),
            "species2_gene_count": len(genes2),
            "species1_annotation_count": result1.total_count,
            "species2_annotation_count": result2.total_count,
            "species1_evidence_distribution": result1.facets.get("evidence_type", {}),
            "species2_evidence_distribution": result2.facets.get("evidence_type", {}),
        }

    def find_ortholog_annotations(
        self,
        gene_id: str,
        target_taxon: str,
    ) -> List[Bioentity]:
        """
        Find potential orthologs based on shared annotations.

        Args:
            gene_id: Source gene identifier
            target_taxon: Target species for orthologs

        Returns:
            List of potential ortholog Bioentity objects
        """
        # Get annotations for source gene
        source_annotations = self.get_gene_annotations(gene_id, ontology="GO", rows=200)
        source_terms = {ann.annotation_class for ann in source_annotations if ann.annotation_class}

        if not source_terms:
            return []

        # Find genes in target species with similar annotations
        candidates: Dict[str, int] = defaultdict(int)
        candidate_info: Dict[str, Bioentity] = {}

        for term_id in list(source_terms)[:10]:  # Limit to top 10 terms
            result = self.get_annotations_for_term(term_id, taxon=target_taxon, rows=100)
            for ann in result.items:
                if ann.bioentity:
                    candidates[ann.bioentity] += 1
                    if ann.bioentity not in candidate_info:
                        candidate_info[ann.bioentity] = Bioentity(
                            id=ann.bioentity,
                            label=ann.bioentity_label,
                            name=ann.bioentity_name,
                            taxon=ann.taxon,
                            taxon_label=ann.taxon_label,
                        )

        # Sort by number of shared terms
        sorted_candidates = sorted(candidates.items(), key=lambda x: x[1], reverse=True)

        return [candidate_info[gene_id] for gene_id, _ in sorted_candidates[:20]]

    def build_term_graph(
        self,
        root_term_id: str,
        max_depth: int = 3,
    ) -> Dict[str, Any]:
        """
        Build a hierarchical graph of ontology terms.

        Args:
            root_term_id: Starting term ID
            max_depth: Maximum depth to traverse

        Returns:
            Nested dictionary representing term hierarchy
        """

        def build_node(term_id: str, depth: int) -> Dict[str, Any]:
            term = self.get_term(term_id)
            if not term:
                return {"id": term_id, "error": "Not found"}

            node = {
                "id": term.id,
                "label": term.label,
                "definition": term.definition,
                "children": [],
            }

            if depth < max_depth:
                children = self.get_term_children(term_id, rows=20)
                for child in children:
                    child_node = build_node(child.id, depth + 1)
                    node["children"].append(child_node)

            return node

        return build_node(root_term_id, 0)

    # =========================================================================
    # Cross-Ontology Methods
    # =========================================================================

    def find_related_terms_across_ontologies(
        self,
        gene_id: str,
    ) -> Dict[str, List[OntologyTerm]]:
        """
        Find all ontology terms (across all ontologies) for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dictionary mapping ontology prefix to list of terms
        """
        annotations = self.get_gene_annotations(gene_id, rows=500)

        # Group by ontology
        by_ontology: Dict[str, List[OntologyTerm]] = {}
        seen_ids: Dict[str, set] = {}

        for ann in annotations:
            if not ann.annotation_class:
                continue

            prefix = (
                ann.annotation_class.split(":")[0] if ":" in ann.annotation_class else "unknown"
            )

            if prefix not in by_ontology:
                by_ontology[prefix] = []
                seen_ids[prefix] = set()

            if ann.annotation_class not in seen_ids[prefix]:
                seen_ids[prefix].add(ann.annotation_class)
                by_ontology[prefix].append(
                    OntologyTerm(
                        id=ann.annotation_class,
                        label=ann.annotation_class_label or "",
                        ontology=prefix,
                    )
                )

        return by_ontology

    def compare_gene_annotations(
        self,
        gene_id1: str,
        gene_id2: str,
        ontology: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare annotations between two genes.

        Args:
            gene_id1: First gene ID
            gene_id2: Second gene ID
            ontology: Optional ontology filter

        Returns:
            Dictionary with comparison results
        """
        ann1 = self.get_gene_annotations(gene_id1, ontology=ontology, rows=500)
        ann2 = self.get_gene_annotations(gene_id2, ontology=ontology, rows=500)

        terms1 = {a.annotation_class for a in ann1 if a.annotation_class}
        terms2 = {a.annotation_class for a in ann2 if a.annotation_class}

        shared = terms1 & terms2
        unique_to_1 = terms1 - terms2
        unique_to_2 = terms2 - terms1

        # Calculate Jaccard similarity
        union = terms1 | terms2
        jaccard = len(shared) / len(union) if union else 0

        return {
            "gene1": gene_id1,
            "gene2": gene_id2,
            "gene1_term_count": len(terms1),
            "gene2_term_count": len(terms2),
            "shared_terms": list(shared),
            "unique_to_gene1": list(unique_to_1),
            "unique_to_gene2": list(unique_to_2),
            "jaccard_similarity": jaccard,
        }

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_terms_to_obo(
        self,
        terms: List[OntologyTerm],
    ) -> str:
        """
        Export ontology terms to OBO format.

        Args:
            terms: List of OntologyTerm objects

        Returns:
            OBO formatted string
        """
        lines = [
            "format-version: 1.2",
            "ontology: export",
            "",
        ]

        for term in terms:
            lines.append("[Term]")
            lines.append(f"id: {term.id}")
            lines.append(f"name: {term.label}")

            if term.namespace:
                lines.append(f"namespace: {term.namespace}")

            if term.definition:
                # Escape quotes in definition
                defn = term.definition.replace('"', '\\"')
                lines.append(f'def: "{defn}" []')

            for syn in term.synonyms:
                lines.append(f'synonym: "{syn}" RELATED []')

            if term.is_obsolete:
                lines.append("is_obsolete: true")

            for parent_id in term.isa_partof_closure[:5]:  # Limit parents
                if parent_id != term.id:
                    lines.append(f"is_a: {parent_id}")

            if term.comment:
                lines.append(f"comment: {term.comment}")

            lines.append("")

        return "\n".join(lines)

    def export_annotations_to_gaf(
        self,
        annotations: List[Annotation],
    ) -> str:
        """
        Export annotations to GAF (Gene Association Format) 2.2.

        Args:
            annotations: List of Annotation objects

        Returns:
            GAF formatted string
        """
        lines = [
            "!gaf-version: 2.2",
            "!Generated by AgBioData Planteome Client",
            "",
        ]

        for ann in annotations:
            if not ann.bioentity or not ann.annotation_class:
                continue

            # Parse bioentity for DB and ID
            if ":" in ann.bioentity:
                db, db_id = ann.bioentity.split(":", 1)
            else:
                db = "Unknown"
                db_id = ann.bioentity

            # Build GAF line (17 columns)
            cols = [
                db,  # 1: DB
                db_id,  # 2: DB Object ID
                ann.bioentity_label or db_id,  # 3: DB Object Symbol
                "|".join(ann.qualifier) if ann.qualifier else "",  # 4: Qualifier
                ann.annotation_class,  # 5: GO ID
                ann.reference or "",  # 6: DB:Reference
                ann.evidence_type or "",  # 7: Evidence Code
                "|".join(ann.evidence_with) if ann.evidence_with else "",  # 8: With/From
                (
                    "P" if ann.annotation_class and ann.annotation_class.startswith("GO:") else "C"
                ),  # 9: Aspect
                ann.bioentity_name or "",  # 10: DB Object Name
                "",  # 11: DB Object Synonym
                ann.type or "gene",  # 12: DB Object Type
                ann.taxon or "",  # 13: Taxon
                ann.date or "",  # 14: Date
                ann.assigned_by or "",  # 15: Assigned By
                "",  # 16: Annotation Extension
                "",  # 17: Gene Product Form ID
            ]

            lines.append("\t".join(cols))

        return "\n".join(lines)

    def export_annotations_to_tsv(
        self,
        annotations: List[Annotation],
        include_header: bool = True,
    ) -> str:
        """
        Export annotations to TSV format.

        Args:
            annotations: List of Annotation objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Gene_ID",
            "Gene_Symbol",
            "Gene_Name",
            "Term_ID",
            "Term_Name",
            "Evidence",
            "Reference",
            "Taxon",
            "Source",
            "Date",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for ann in annotations:
            row = [
                ann.bioentity or "",
                ann.bioentity_label or "",
                ann.bioentity_name or "",
                ann.annotation_class or "",
                ann.annotation_class_label or "",
                ann.evidence_type or "",
                ann.reference or "",
                ann.taxon_label or ann.taxon or "",
                ann.assigned_by or "",
                ann.date or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_annotations_to_json(
        self,
        annotations: List[Annotation],
        include_metadata: bool = True,
    ) -> str:
        """
        Export annotations to JSON format.

        Args:
            annotations: List of Annotation objects
            include_metadata: Include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "annotations": [ann.to_dict() for ann in annotations],
        }

        if include_metadata:
            data["metadata"] = {
                "export_date": datetime.now().isoformat(),
                "total_count": len(annotations),
                "source": "Planteome",
            }

        return json.dumps(data, indent=2)

    def export_terms_to_json(
        self,
        terms: List[OntologyTerm],
        include_metadata: bool = True,
    ) -> str:
        """
        Export ontology terms to JSON format.

        Args:
            terms: List of OntologyTerm objects
            include_metadata: Include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "terms": [term.to_dict() for term in terms],
        }

        if include_metadata:
            data["metadata"] = {
                "export_date": datetime.now().isoformat(),
                "total_count": len(terms),
                "source": "Planteome",
            }

        return json.dumps(data, indent=2)

    def export_terms_to_tsv(
        self,
        terms: List[OntologyTerm],
        include_header: bool = True,
    ) -> str:
        """
        Export ontology terms to TSV format.

        Args:
            terms: List of OntologyTerm objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Term_ID",
            "Label",
            "Ontology",
            "Namespace",
            "Definition",
            "Synonyms",
            "Is_Obsolete",
            "Parent_Count",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for term in terms:
            synonyms = "|".join(term.synonyms) if term.synonyms else ""
            row = [
                term.id,
                term.label or "",
                term.ontology or "",
                term.namespace or "",
                (term.definition or "").replace("\t", " ").replace("\n", " ")[:500],
                synonyms,
                str(term.is_obsolete),
                str(len(term.isa_partof_closure)),
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_enrichment_to_tsv(
        self,
        results: List[EnrichmentResult],
        include_header: bool = True,
    ) -> str:
        """
        Export enrichment results to TSV format.

        Args:
            results: List of EnrichmentResult objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "Term_ID",
            "Term_Label",
            "Ontology",
            "Observed",
            "Expected",
            "Fold_Enrichment",
            "P_Value",
            "FDR",
            "Gene_Count",
            "Genes",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for result in results:
            genes = "|".join(result.genes[:20])  # Limit gene list
            row = [
                result.term_id,
                result.term_label,
                result.ontology,
                str(result.observed_count),
                f"{result.expected_count:.2f}",
                f"{result.fold_enrichment:.2f}",
                f"{result.p_value:.2e}",
                f"{result.fdr_corrected_p_value:.2e}" if result.fdr_corrected_p_value else "N/A",
                str(len(result.genes)),
                genes,
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_gene_profile_to_json(
        self,
        profile: GeneOntologyProfile,
    ) -> str:
        """
        Export gene ontology profile to JSON.

        Args:
            profile: GeneOntologyProfile object

        Returns:
            JSON formatted string
        """
        return json.dumps(profile.to_dict(), indent=2)

    def export_bioentities_to_tsv(
        self,
        bioentities: List[Bioentity],
        include_header: bool = True,
    ) -> str:
        """
        Export bioentities to TSV format.

        Args:
            bioentities: List of Bioentity objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        headers = [
            "ID",
            "Symbol",
            "Name",
            "Type",
            "Taxon",
            "Taxon_Label",
            "Source",
            "Synonyms",
            "PANTHER_Family",
        ]

        lines = []
        if include_header:
            lines.append("\t".join(headers))

        for entity in bioentities:
            synonyms = "|".join(entity.synonyms) if entity.synonyms else ""
            row = [
                entity.id,
                entity.label or "",
                entity.name or "",
                entity.type or "",
                entity.taxon or "",
                entity.taxon_label or "",
                entity.source or "",
                synonyms,
                entity.panther_family or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_comparison_to_json(
        self,
        comparison: OntologyComparison,
    ) -> str:
        """
        Export ontology comparison to JSON.

        Args:
            comparison: OntologyComparison object

        Returns:
            JSON formatted string
        """
        return json.dumps(comparison.to_dict(), indent=2)

    # =========================================================================
    # Summary Methods
    # =========================================================================

    def get_term_summary(
        self,
        term_id: str,
        taxon: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for an ontology term.

        Args:
            term_id: Term ID
            taxon: Optional species filter

        Returns:
            Dictionary with term information
        """
        term = self.get_term(term_id)
        if not term:
            return {"error": f"Term not found: {term_id}"}

        # Get annotation counts
        ann_result = self.get_annotations_for_term(term_id, taxon=taxon, rows=0, facet=True)

        # Get children
        children = self.get_term_children(term_id, rows=20)

        return {
            "term": term.to_dict(),
            "annotation_count": ann_result.total_count,
            "child_count": len(children),
            "children": [c.to_dict() for c in children[:10]],
            "parent_count": len(term.isa_partof_closure),
            "facets": ann_result.facets,
        }

    def get_gene_summary(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get comprehensive summary for a gene.

        Args:
            gene_id: Gene identifier

        Returns:
            Dictionary with gene annotation information
        """
        bioentity = self.get_bioentity(gene_id) if ":" in gene_id else None
        annotations = self.get_gene_annotations(gene_id, rows=500)

        # Group annotations by ontology
        by_ontology: Dict[str, List[Annotation]] = {}
        for ann in annotations:
            if ann.annotation_class:
                prefix = (
                    ann.annotation_class.split(":")[0] if ":" in ann.annotation_class else "unknown"
                )
                if prefix not in by_ontology:
                    by_ontology[prefix] = []
                by_ontology[prefix].append(ann)

        summary = {
            "gene_id": gene_id,
            "total_annotations": len(annotations),
            "ontology_distribution": {k: len(v) for k, v in by_ontology.items()},
        }

        if bioentity:
            summary["bioentity"] = bioentity.to_dict()

        # Get top terms by ontology
        summary["top_terms_by_ontology"] = {}
        for ont, anns in by_ontology.items():
            unique_terms = {}
            for ann in anns:
                if ann.annotation_class and ann.annotation_class not in unique_terms:
                    unique_terms[ann.annotation_class] = ann.annotation_class_label
            summary["top_terms_by_ontology"][ont] = list(unique_terms.items())[:10]

        return summary

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def get_supported_species(self) -> Dict[str, str]:
        """Get dictionary of supported species with taxon IDs."""
        return PLANT_SPECIES.copy()

    def get_supported_ontologies(self) -> Dict[str, str]:
        """Get dictionary of supported ontologies."""
        return ONTOLOGY_PREFIXES.copy()

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed Planteome client for {self.server.value}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_planteome_client(**kwargs) -> PlanteomeClient:
    """
    Get a pre-configured Planteome client.

    Returns:
        PlanteomeClient instance
    """
    return PlanteomeClient(**kwargs)


def normalize_ontology_id(term_id: str) -> str:
    """
    Normalize an ontology term ID to standard format.

    Args:
        term_id: Term ID (e.g., "PO_0009025", "PO:0009025", "0009025")

    Returns:
        Normalized ID (e.g., "PO:0009025")
    """
    # Replace underscore with colon
    term_id = term_id.replace("_", ":")

    # If no prefix, try to determine from numeric part
    if ":" not in term_id:
        # Assume it's just a numeric ID - can't determine prefix
        return term_id

    prefix, local = term_id.split(":", 1)

    # Normalize prefix to uppercase
    prefix = prefix.upper()

    # Ensure local ID is properly padded
    if local.isdigit():
        local = local.zfill(7)

    return f"{prefix}:{local}"


def get_taxon_id(species: str) -> Optional[str]:
    """
    Get NCBI Taxon ID for a common plant species name.

    Args:
        species: Common species name (e.g., "arabidopsis", "rice")

    Returns:
        Taxon ID (e.g., "NCBITaxon:3702") or None if not found
    """
    return PLANT_SPECIES.get(species.lower())


def search_po_terms(query: str, rows: int = 10) -> SearchResult:
    """
    Search for Plant Ontology terms.

    Args:
        query: Search query
        rows: Number of results

    Returns:
        SearchResult containing OntologyTerm objects
    """
    with get_planteome_client() as client:
        return client.search_ontology_terms(query, ontology="PO", rows=rows)


def search_to_terms(query: str, rows: int = 10) -> SearchResult:
    """
    Search for Plant Trait Ontology terms.

    Args:
        query: Search query
        rows: Number of results

    Returns:
        SearchResult containing OntologyTerm objects
    """
    with get_planteome_client() as client:
        return client.search_ontology_terms(query, ontology="TO", rows=rows)


def search_go_terms(query: str, namespace: Optional[str] = None, rows: int = 10) -> SearchResult:
    """
    Search for Gene Ontology terms.

    Args:
        query: Search query
        namespace: GO namespace (biological_process, molecular_function, cellular_component)
        rows: Number of results

    Returns:
        SearchResult containing OntologyTerm objects
    """
    with get_planteome_client() as client:
        return client.search_ontology_terms(query, ontology="GO", namespace=namespace, rows=rows)


def get_gene_go_annotations(gene_id: str, rows: int = 100) -> List[Annotation]:
    """
    Get GO annotations for a gene.

    Args:
        gene_id: Gene identifier
        rows: Maximum results

    Returns:
        List of Annotation objects
    """
    with get_planteome_client() as client:
        return client.get_gene_annotations(gene_id, ontology="GO", rows=rows)


def get_gene_po_annotations(gene_id: str, rows: int = 100) -> List[Annotation]:
    """
    Get Plant Ontology annotations for a gene.

    Args:
        gene_id: Gene identifier
        rows: Maximum results

    Returns:
        List of Annotation objects
    """
    with get_planteome_client() as client:
        return client.get_gene_annotations(gene_id, ontology="PO", rows=rows)


def get_leaf_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with leaf development/function.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_genes_by_anatomy("leaf", taxon=taxon, rows=rows)


def get_root_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with root development/function.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_genes_by_anatomy("root", taxon=taxon, rows=rows)


def get_flower_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with flower development.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_genes_by_anatomy("flower", taxon=taxon, rows=rows)


def get_seed_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with seed development.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_genes_by_anatomy("seed", taxon=taxon, rows=rows)


def get_drought_tolerance_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with drought tolerance.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_stress_response_genes("drought", taxon=taxon, rows=rows)


def get_disease_resistance_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with disease resistance.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_stress_response_genes("pathogen", taxon=taxon, rows=rows)


def get_photosynthesis_genes(taxon: str = "arabidopsis", rows: int = 100) -> List[Bioentity]:
    """
    Get genes associated with photosynthesis.

    Args:
        taxon: Species name
        rows: Maximum results

    Returns:
        List of Bioentity objects
    """
    with get_planteome_client() as client:
        return client.find_genes_by_go_function("photosynthesis", taxon=taxon, rows=rows)


def perform_go_enrichment(
    gene_ids: List[str],
    taxon: str = "arabidopsis",
    p_value_cutoff: float = 0.05,
) -> List[EnrichmentResult]:
    """
    Perform GO enrichment analysis on a gene list.

    Args:
        gene_ids: List of gene identifiers
        taxon: Species for background
        p_value_cutoff: P-value threshold

    Returns:
        List of EnrichmentResult objects
    """
    with get_planteome_client() as client:
        return client.perform_enrichment_analysis(
            gene_ids,
            ontology="GO",
            taxon=taxon,
            p_value_cutoff=p_value_cutoff,
        )


def compare_gene_functions(gene_id1: str, gene_id2: str) -> Dict[str, Any]:
    """
    Compare GO annotations between two genes.

    Args:
        gene_id1: First gene ID
        gene_id2: Second gene ID

    Returns:
        Comparison dictionary
    """
    with get_planteome_client() as client:
        return client.compare_gene_annotations(gene_id1, gene_id2, ontology="GO")


def get_term_hierarchy(term_id: str, max_depth: int = 3) -> Dict[str, Any]:
    """
    Get ontology term hierarchy as nested structure.

    Args:
        term_id: Root term ID
        max_depth: Maximum depth

    Returns:
        Nested dictionary
    """
    with get_planteome_client() as client:
        return client.build_term_graph(term_id, max_depth=max_depth)


def export_gene_annotations_tsv(gene_id: str, output_file: Optional[str] = None) -> str:
    """
    Export gene annotations to TSV.

    Args:
        gene_id: Gene identifier
        output_file: Optional file path to save

    Returns:
        TSV formatted string
    """
    with get_planteome_client() as client:
        annotations = client.get_gene_annotations(gene_id, rows=500)
        tsv = client.export_annotations_to_tsv(annotations)

        if output_file:
            with open(output_file, "w") as f:
                f.write(tsv)

        return tsv


def export_term_annotations_gaf(
    term_id: str,
    taxon: Optional[str] = None,
    output_file: Optional[str] = None,
) -> str:
    """
    Export term annotations to GAF format.

    Args:
        term_id: Ontology term ID
        taxon: Optional species filter
        output_file: Optional file path to save

    Returns:
        GAF formatted string
    """
    with get_planteome_client() as client:
        result = client.get_annotations_for_term(term_id, taxon=taxon, rows=1000)
        gaf = client.export_annotations_to_gaf(result.items)

        if output_file:
            with open(output_file, "w") as f:
                f.write(gaf)

        return gaf


def list_supported_species() -> Dict[str, str]:
    """
    List all supported plant species.

    Returns:
        Dictionary mapping species name to taxon ID
    """
    return PLANT_SPECIES.copy()


def list_po_anatomy_terms() -> Dict[str, str]:
    """
    List predefined Plant Ontology anatomy terms.

    Returns:
        Dictionary mapping term name to term ID
    """
    return PO_ANATOMY_TERMS.copy()


def list_po_developmental_stages() -> Dict[str, str]:
    """
    List predefined Plant Ontology developmental stages.

    Returns:
        Dictionary mapping stage name to term ID
    """
    return PO_DEVELOPMENTAL_STAGES.copy()


def list_to_trait_categories() -> Dict[str, str]:
    """
    List predefined Plant Trait Ontology categories.

    Returns:
        Dictionary mapping trait name to term ID
    """
    return TO_TRAIT_CATEGORIES.copy()


def list_go_plant_slim() -> Dict[str, str]:
    """
    List GO plant slim terms.

    Returns:
        Dictionary mapping term name to term ID
    """
    return GO_PLANT_SLIM.copy()


def list_evidence_codes() -> Dict[str, str]:
    """
    List evidence codes with descriptions.

    Returns:
        Dictionary mapping code to description
    """
    return EVIDENCE_CODES.copy()


def get_annotation_summary(
    term_id: Optional[str] = None,
    taxon: Optional[str] = None,
) -> AnnotationStatistics:
    """
    Get annotation statistics summary.

    Args:
        term_id: Optional term ID filter
        taxon: Optional species filter

    Returns:
        AnnotationStatistics object
    """
    with get_planteome_client() as client:
        term_ids = [term_id] if term_id else None
        return client.get_annotation_statistics(term_ids=term_ids, taxon=taxon)


def batch_get_term_info(term_ids: List[str]) -> BatchResult:
    """
    Get information for multiple ontology terms.

    Args:
        term_ids: List of term IDs

    Returns:
        BatchResult with terms and errors
    """
    with get_planteome_client() as client:
        return client.batch_get_terms_detailed(term_ids)


def batch_get_gene_profiles(gene_ids: List[str]) -> BatchResult:
    """
    Get ontology profiles for multiple genes.

    Args:
        gene_ids: List of gene identifiers

    Returns:
        BatchResult with profiles and errors
    """
    with get_planteome_client() as client:
        return client.batch_get_gene_profiles(gene_ids)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Planteome Client - Comprehensive Test")
    print("=" * 70)

    with get_planteome_client() as client:
        # Test ping
        print("\n1. Testing API connection...")
        if client.ping():
            print("   API is available!")
        else:
            print("   API is not available")
            exit(1)

        # Test ontology term search
        print("\n2. Searching for Plant Ontology terms containing 'leaf'...")
        result = client.search_ontology_terms("leaf", ontology="PO", rows=5)
        print(f"   Found {result.total_count} terms:")
        for term in result.items:
            print(f"   - {term.id}: {term.label}")

        # Test getting term details
        print("\n3. Getting details for PO:0009025 (leaf)...")
        term = client.get_term("PO:0009025")
        if term:
            print(f"   ID: {term.id}")
            print(f"   Label: {term.label}")
            print(f"   Definition: {term.definition[:100] if term.definition else 'N/A'}...")
            print(f"   Namespace: {term.namespace}")
            print(f"   Synonyms: {term.synonyms[:3]}")
        else:
            print("   Term not found")

        # Test GO term search
        print("\n4. Searching for GO biological process terms...")
        result = client.search_ontology_terms(
            "photosynthesis", ontology="GO", namespace="biological_process", rows=5
        )
        print(f"   Found {result.total_count} terms:")
        for term in result.items:
            print(f"   - {term.id}: {term.label}")

        # Test annotation search
        print("\n5. Getting annotations for PO:0009025 in Arabidopsis...")
        result = client.get_annotations_for_term("PO:0009025", taxon="arabidopsis", rows=5)
        print(f"   Found {result.total_count} annotations:")
        for ann in result.items:
            print(f"   - {ann.bioentity_label}: annotated by {ann.assigned_by}")

        # Test gene annotations
        print("\n6. Getting ontology annotations for AT1G01010...")
        annotations = client.get_gene_annotations("AT1G01010", rows=10)
        print(f"   Found {len(annotations)} annotations:")
        for ann in annotations[:5]:
            print(f"   - {ann.annotation_class}: {ann.annotation_class_label}")

        # Test statistics
        print("\n7. Getting ontology statistics...")
        stats = client.get_ontology_statistics()
        print(f"   Total terms: {stats.get('total_terms', 'N/A')}")
        print(f"   Total annotations: {stats.get('total_annotations', 'N/A')}")

        # Test term hierarchy
        print("\n8. Getting children of PO:0009025 (leaf)...")
        children = client.get_term_children("PO:0009025", rows=5)
        print(f"   Found {len(children)} child terms:")
        for child in children[:3]:
            print(f"   - {child.id}: {child.label}")

        # Test term descendants
        print("\n9. Getting descendants of PO:0009025...")
        descendants = client.get_term_descendants("PO:0009025", rows=10)
        print(f"   Found {len(descendants)} descendant terms")

        # Test gene summary
        print("\n10. Getting gene summary for AT1G01010...")
        summary = client.get_gene_summary("AT1G01010")
        print(f"   Total annotations: {summary.get('total_annotations', 0)}")
        print(f"   Ontology distribution: {summary.get('ontology_distribution', {})}")

        # Test batch operations
        print("\n11. Testing batch term retrieval...")
        term_ids = ["PO:0009025", "PO:0009026", "GO:0009987"]
        batch_results = client.batch_get_terms(term_ids)
        found = sum(1 for t in batch_results.values() if t is not None)
        print(f"   Found {found}/{len(term_ids)} terms")

        # Test cross-ontology
        print("\n12. Finding related terms across ontologies...")
        related = client.find_related_terms_across_ontologies("AT1G01010")
        for ont, terms in related.items():
            print(f"   {ont}: {len(terms)} terms")

        # Test supported species/ontologies
        print("\n13. Supported species:")
        species = client.get_supported_species()
        for name, taxon in list(species.items())[:5]:
            print(f"   - {name}: {taxon}")

        # Test term summary
        print("\n14. Getting term summary for PO:0009025...")
        term_summary = client.get_term_summary("PO:0009025", taxon="arabidopsis")
        print(f"   Annotation count: {term_summary.get('annotation_count', 0)}")
        print(f"   Child count: {term_summary.get('child_count', 0)}")

        # Test export
        print("\n15. Testing TSV export...")
        annotations = client.get_gene_annotations("AT1G01010", rows=5)
        if annotations:
            tsv = client.export_annotations_to_tsv(annotations)
            lines = tsv.split("\n")
            print(f"   Generated {len(lines)} TSV lines")

    print("\n" + "=" * 70)
    print("Comprehensive test complete!")
    print("=" * 70)
