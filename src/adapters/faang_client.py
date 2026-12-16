"""
FAANG (Functional Annotation of Animal Genomes) Data Portal API Client.

This module provides a client for querying the FAANG Data Portal API for
animal genomic annotation data including samples, specimens, experiments,
analyses, and datasets.

FAANG provides:
- Sample/specimen metadata (organisms and specimens)
- Experiment data (experimental protocols and data)
- Analysis results (processed data and pipelines)
- Organism information (animals with standardized metadata)
- File/dataset access (raw and processed data files)

API Base URL: https://data.faang.org/api
API Documentation: https://dcc-documentation.readthedocs.io/en/latest/api/
GitHub: https://github.com/FAANG/dcc-portal-backend

The FAANG API is built on Elasticsearch, so queries follow Elasticsearch
query DSL patterns for advanced searching.

Features:
- Search specimens by species, breed, sex, etc.
- Get experiment metadata and protocols
- Access analysis results
- List organisms and their metadata
- Query files and datasets
- Rate limiting (max 10 requests/second)
- Response caching with TTL
- Automatic retries with exponential backoff

Example usage:
    # Create client
    client = FAANGClient()

    # Search for specimens
    specimens = client.search_specimens(species="Sus scrofa", limit=10)

    # Get organism details
    organism = client.get_organism("SAMEA104728877")

    # Search experiments
    experiments = client.search_experiments(assay_type="ATAC-seq")

    # Get analysis results
    analyses = client.search_analyses(species="Gallus gallus")
"""

import hashlib
import json
import logging
import time
from dataclasses import dataclass, field
from datetime import datetime, timedelta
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
class FAANGConfig:
    """Configuration for FAANG client."""

    base_url: str = "https://data.faang.org/api"
    rate_limit: float = 10.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.3
    default_size: int = 20  # default number of results per query


# Common species in FAANG
FAANG_SPECIES = {
    "pig": "Sus scrofa",
    "chicken": "Gallus gallus",
    "cattle": "Bos taurus",
    "cow": "Bos taurus",
    "sheep": "Ovis aries",
    "goat": "Capra hircus",
    "horse": "Equus caballus",
    "buffalo": "Bubalus bubalis",
    "duck": "Anas platyrhynchos",
    "salmon": "Salmo salar",
    "atlantic salmon": "Salmo salar",
    "rainbow trout": "Oncorhynchus mykiss",
}

# FAANG data types/indices
FAANG_DATA_TYPES = [
    "organism",  # Animals
    "specimen",  # Specimens from animals
    "dataset",  # Dataset collections
    "file",  # Individual files
    "experiment",  # Experiment metadata
    "analysis",  # Analysis results
    "protocol_samples",  # Sample protocols
    "protocol_analysis",  # Analysis protocols
    "protocol_files",  # File protocols
    "article",  # Related publications
]


# =============================================================================
# Domain-Specific Dictionaries
# =============================================================================

# Extended species information with genome details
SPECIES_INFO = {
    "Sus scrofa": {
        "common_name": "Pig",
        "genome_assembly": "Sscrofa11.1",
        "taxonomy_id": 9823,
        "breeds": [
            "Large White",
            "Duroc",
            "Landrace",
            "Hampshire",
            "Pietrain",
            "Yorkshire",
            "Berkshire",
        ],
    },
    "Gallus gallus": {
        "common_name": "Chicken",
        "genome_assembly": "GRCg6a",
        "taxonomy_id": 9031,
        "breeds": ["White Leghorn", "Broiler", "Rhode Island Red", "Fayoumi"],
    },
    "Bos taurus": {
        "common_name": "Cattle",
        "genome_assembly": "ARS-UCD1.2",
        "taxonomy_id": 9913,
        "breeds": ["Holstein", "Angus", "Hereford", "Jersey", "Limousin", "Charolais", "Simmental"],
    },
    "Ovis aries": {
        "common_name": "Sheep",
        "genome_assembly": "Oar_rambouillet_v1.0",
        "taxonomy_id": 9940,
        "breeds": ["Merino", "Suffolk", "Dorset", "Texel", "Romney"],
    },
    "Capra hircus": {
        "common_name": "Goat",
        "genome_assembly": "ARS1",
        "taxonomy_id": 9925,
        "breeds": ["Alpine", "Saanen", "Boer", "Nubian", "Angora"],
    },
    "Equus caballus": {
        "common_name": "Horse",
        "genome_assembly": "EquCab3.0",
        "taxonomy_id": 9796,
        "breeds": ["Thoroughbred", "Arabian", "Quarter Horse", "Morgan"],
    },
    "Bubalus bubalis": {
        "common_name": "Water Buffalo",
        "genome_assembly": "UOA_WB_1",
        "taxonomy_id": 89462,
        "breeds": ["Mediterranean", "Murrah", "Nili-Ravi"],
    },
    "Anas platyrhynchos": {
        "common_name": "Duck",
        "genome_assembly": "CAU_duck1.0",
        "taxonomy_id": 8839,
        "breeds": ["Pekin", "Mallard"],
    },
    "Salmo salar": {
        "common_name": "Atlantic Salmon",
        "genome_assembly": "ICSASG_v2",
        "taxonomy_id": 8030,
        "breeds": [],
    },
    "Oncorhynchus mykiss": {
        "common_name": "Rainbow Trout",
        "genome_assembly": "Omyk_1.0",
        "taxonomy_id": 8022,
        "breeds": [],
    },
}

# Common assay types in FAANG
ASSAY_TYPES = {
    "ATAC-seq": {
        "description": "Assay for Transposase-Accessible Chromatin",
        "data_type": "Chromatin accessibility",
    },
    "ChIP-seq": {
        "description": "Chromatin Immunoprecipitation sequencing",
        "data_type": "Histone modifications",
    },
    "RNA-seq": {"description": "RNA sequencing", "data_type": "Gene expression"},
    "WGBS": {"description": "Whole Genome Bisulfite Sequencing", "data_type": "DNA methylation"},
    "RRBS": {
        "description": "Reduced Representation Bisulfite Sequencing",
        "data_type": "DNA methylation",
    },
    "Hi-C": {"description": "Chromosome conformation capture", "data_type": "Chromatin structure"},
    "WGS": {"description": "Whole Genome Sequencing", "data_type": "Genomic variants"},
    "scRNA-seq": {
        "description": "Single-cell RNA sequencing",
        "data_type": "Single-cell expression",
    },
    "microRNA-seq": {"description": "MicroRNA sequencing", "data_type": "Small RNA"},
    "DNase-seq": {
        "description": "DNase I hypersensitive sites sequencing",
        "data_type": "Chromatin accessibility",
    },
}

# Common tissue/organ types in FAANG (UBERON ontology)
TISSUE_TYPES = {
    "liver": {"uberon_id": "UBERON:0002107", "description": "Liver tissue"},
    "muscle": {"uberon_id": "UBERON:0001134", "description": "Skeletal muscle tissue"},
    "adipose tissue": {"uberon_id": "UBERON:0001013", "description": "Fat tissue"},
    "lung": {"uberon_id": "UBERON:0002048", "description": "Lung tissue"},
    "heart": {"uberon_id": "UBERON:0000948", "description": "Heart tissue"},
    "spleen": {"uberon_id": "UBERON:0002106", "description": "Spleen tissue"},
    "kidney": {"uberon_id": "UBERON:0002113", "description": "Kidney tissue"},
    "brain": {"uberon_id": "UBERON:0000955", "description": "Brain tissue"},
    "cerebellum": {"uberon_id": "UBERON:0002037", "description": "Cerebellum"},
    "hypothalamus": {"uberon_id": "UBERON:0001898", "description": "Hypothalamus"},
    "small intestine": {"uberon_id": "UBERON:0002108", "description": "Small intestine"},
    "colon": {"uberon_id": "UBERON:0001155", "description": "Colon tissue"},
    "blood": {"uberon_id": "UBERON:0000178", "description": "Whole blood"},
    "skin": {"uberon_id": "UBERON:0002097", "description": "Skin tissue"},
    "testis": {"uberon_id": "UBERON:0000473", "description": "Testis tissue"},
    "ovary": {"uberon_id": "UBERON:0000992", "description": "Ovary tissue"},
    "mammary gland": {"uberon_id": "UBERON:0001911", "description": "Mammary gland tissue"},
}

# Developmental stages (UBERON)
DEVELOPMENTAL_STAGES = {
    "embryo": {"uberon_id": "UBERON:0000068", "description": "Embryonic stage"},
    "fetus": {"uberon_id": "UBERON:0000323", "description": "Fetal stage"},
    "neonate": {"uberon_id": "UBERON:0007221", "description": "Neonatal stage"},
    "juvenile": {"uberon_id": "UBERON:0034919", "description": "Juvenile stage"},
    "adult": {"uberon_id": "UBERON:0000113", "description": "Adult stage"},
}

# FAANG standard compliance levels
FAANG_STANDARDS = {
    "FAANG": "Meets current FAANG metadata standards",
    "FAANG Legacy": "Meets legacy FAANG standards",
    "Not FAANG": "Does not meet FAANG standards",
}

# Histone modifications tracked in FAANG
HISTONE_MODIFICATIONS = {
    "H3K4me1": "Enhancer mark",
    "H3K4me3": "Active promoter mark",
    "H3K27ac": "Active enhancer mark",
    "H3K27me3": "Repressive mark (Polycomb)",
    "H3K36me3": "Transcribed gene bodies",
    "H3K9me3": "Heterochromatin mark",
    "Input": "Control for ChIP-seq",
}

# File types in FAANG
FILE_TYPES = {
    "fastq": "Raw sequencing reads",
    "bam": "Aligned reads",
    "bigWig": "Signal tracks",
    "bed": "Genomic intervals",
    "vcf": "Variant calls",
    "peaks": "ChIP-seq/ATAC-seq peaks",
}


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class OrganismInfo:
    """Organism (animal) information from FAANG."""

    biosample_id: str
    id_number: Optional[int] = None
    name: Optional[str] = None
    # Taxonomy
    organism: Optional[str] = None  # Scientific name
    sex: Optional[str] = None
    breed: Optional[str] = None
    # Health and status
    health_status: Optional[str] = None
    health_status_ontology: Optional[str] = None
    # Birth/mapping
    birth_date: Optional[str] = None
    birth_location: Optional[str] = None
    birth_location_longitude: Optional[float] = None
    birth_location_latitude: Optional[float] = None
    # Material
    material: Optional[str] = None
    # Project and organization
    project: Optional[str] = None
    organization: Optional[str] = None
    # Related data
    specimens: List[str] = field(default_factory=list)
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "biosample_id": self.biosample_id,
            "id_number": self.id_number,
            "name": self.name,
            "organism": self.organism,
            "sex": self.sex,
            "breed": self.breed,
            "health_status": self.health_status,
            "birth_date": self.birth_date,
            "birth_location": self.birth_location,
            "material": self.material,
            "project": self.project,
            "organization": self.organization,
            "specimens": self.specimens,
        }


@dataclass
class SpecimenInfo:
    """Specimen information from FAANG."""

    biosample_id: str
    id_number: Optional[int] = None
    name: Optional[str] = None
    # Taxonomy and source
    organism: Optional[str] = None  # Scientific name (from derived_from)
    derived_from: Optional[str] = None  # Parent organism BioSample ID
    # Specimen details
    material: Optional[str] = None
    organism_part: Optional[str] = None
    organism_part_ontology: Optional[str] = None
    cell_type: Optional[str] = None
    cell_type_ontology: Optional[str] = None
    # Collection
    collection_date: Optional[str] = None
    collection_place: Optional[str] = None
    collection_protocol: Optional[str] = None
    # Specimen characteristics
    specimen_volume: Optional[str] = None
    specimen_size: Optional[str] = None
    specimen_weight: Optional[str] = None
    specimen_picture_url: Optional[str] = None
    # Health status
    health_status_at_collection: Optional[str] = None
    # Developmental stage
    developmental_stage: Optional[str] = None
    developmental_stage_ontology: Optional[str] = None
    # Physiological stage
    physiological_stage: Optional[str] = None
    physiological_stage_ontology: Optional[str] = None
    # Storage
    storage: Optional[str] = None
    storage_processing: Optional[str] = None
    # Project
    project: Optional[str] = None
    organization: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "biosample_id": self.biosample_id,
            "id_number": self.id_number,
            "name": self.name,
            "organism": self.organism,
            "derived_from": self.derived_from,
            "material": self.material,
            "organism_part": self.organism_part,
            "cell_type": self.cell_type,
            "collection_date": self.collection_date,
            "collection_place": self.collection_place,
            "developmental_stage": self.developmental_stage,
            "physiological_stage": self.physiological_stage,
            "project": self.project,
            "organization": self.organization,
        }


@dataclass
class ExperimentInfo:
    """Experiment information from FAANG."""

    accession: str
    # Basic info
    assay_type: Optional[str] = None
    experiment_target: Optional[str] = None
    # Sample
    sample_accession: Optional[str] = None
    sample_name: Optional[str] = None
    # Organism
    organism: Optional[str] = None
    breed: Optional[str] = None
    tissue: Optional[str] = None
    # Study
    study_accession: Optional[str] = None
    study_title: Optional[str] = None
    # Archive
    archive: Optional[str] = None  # ENA, SRA, etc.
    secondary_accession: Optional[str] = None
    # Sequencing
    library_strategy: Optional[str] = None
    library_source: Optional[str] = None
    library_selection: Optional[str] = None
    library_layout: Optional[str] = None
    library_name: Optional[str] = None
    instrument_platform: Optional[str] = None
    instrument_model: Optional[str] = None
    # Protocol
    extraction_protocol: Optional[str] = None
    library_construction_protocol: Optional[str] = None
    # Standard compliance
    standard_met: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "assay_type": self.assay_type,
            "experiment_target": self.experiment_target,
            "sample_accession": self.sample_accession,
            "organism": self.organism,
            "breed": self.breed,
            "tissue": self.tissue,
            "study_accession": self.study_accession,
            "study_title": self.study_title,
            "archive": self.archive,
            "library_strategy": self.library_strategy,
            "library_source": self.library_source,
            "instrument_platform": self.instrument_platform,
            "instrument_model": self.instrument_model,
            "standard_met": self.standard_met,
        }


@dataclass
class AnalysisInfo:
    """Analysis information from FAANG."""

    accession: str
    # Basic info
    analysis_type: Optional[str] = None
    title: Optional[str] = None
    description: Optional[str] = None
    # Sample/organism
    organism: Optional[str] = None
    sample_accession: Optional[str] = None
    # Dataset
    dataset_accession: Optional[str] = None
    # Experiment reference
    experiment_accessions: List[str] = field(default_factory=list)
    # Analysis details
    analysis_protocol: Optional[str] = None
    analysis_code_repository: Optional[str] = None
    reference_genome: Optional[str] = None
    # Files
    files: List[str] = field(default_factory=list)
    # Standard
    standard_met: Optional[str] = None
    # Project
    project: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "analysis_type": self.analysis_type,
            "title": self.title,
            "description": self.description,
            "organism": self.organism,
            "sample_accession": self.sample_accession,
            "dataset_accession": self.dataset_accession,
            "experiment_accessions": self.experiment_accessions,
            "analysis_protocol": self.analysis_protocol,
            "reference_genome": self.reference_genome,
            "files": self.files,
            "standard_met": self.standard_met,
            "project": self.project,
        }


@dataclass
class DatasetInfo:
    """Dataset information from FAANG."""

    accession: str
    # Basic info
    title: Optional[str] = None
    description: Optional[str] = None
    # Archive
    archive: Optional[str] = None
    secondary_accession: Optional[str] = None
    # Species/organism
    species: List[str] = field(default_factory=list)
    # Assay types
    assay_types: List[str] = field(default_factory=list)
    # Specimens
    specimen_count: Optional[int] = None
    # Standard
    standard_met: Optional[str] = None
    # URLs
    url: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "title": self.title,
            "description": self.description,
            "archive": self.archive,
            "species": self.species,
            "assay_types": self.assay_types,
            "specimen_count": self.specimen_count,
            "standard_met": self.standard_met,
            "url": self.url,
        }


@dataclass
class FileInfo:
    """File information from FAANG."""

    name: str
    # File details
    url: Optional[str] = None
    type: Optional[str] = None  # File type (e.g., fastq, bam)
    size: Optional[int] = None  # File size in bytes
    checksum: Optional[str] = None
    checksum_method: Optional[str] = None
    # Archive
    archive: Optional[str] = None
    # Related data
    experiment_accession: Optional[str] = None
    run_accession: Optional[str] = None
    study_accession: Optional[str] = None
    sample_accession: Optional[str] = None
    # Organism
    organism: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "url": self.url,
            "type": self.type,
            "size": self.size,
            "checksum": self.checksum,
            "archive": self.archive,
            "experiment_accession": self.experiment_accession,
            "run_accession": self.run_accession,
            "study_accession": self.study_accession,
            "sample_accession": self.sample_accession,
            "organism": self.organism,
        }


@dataclass
class ProtocolInfo:
    """Protocol information from FAANG."""

    name: str
    # Protocol details
    protocol_type: Optional[str] = None
    description: Optional[str] = None
    url: Optional[str] = None
    # Version
    version: Optional[str] = None
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "protocol_type": self.protocol_type,
            "description": self.description,
            "url": self.url,
            "version": self.version,
        }


@dataclass
class SearchResult:
    """Generic search result container."""

    total: int
    items: List[Any]
    aggregations: Optional[Dict[str, Any]] = None


@dataclass
class BreedInfo:
    """Breed distribution information."""

    breed_name: str
    species: Optional[str] = None
    organism_count: int = 0
    specimen_count: int = 0
    experiment_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "breed_name": self.breed_name,
            "species": self.species,
            "organism_count": self.organism_count,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
        }


@dataclass
class TissueInfo:
    """Tissue/organism part distribution information."""

    tissue_name: str
    ontology_term: Optional[str] = None
    specimen_count: int = 0
    species_list: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "tissue_name": self.tissue_name,
            "ontology_term": self.ontology_term,
            "specimen_count": self.specimen_count,
            "species_list": self.species_list,
        }


@dataclass
class ProjectInfo:
    """Project information from FAANG."""

    project_name: str
    description: Optional[str] = None
    organism_count: int = 0
    specimen_count: int = 0
    experiment_count: int = 0
    dataset_count: int = 0
    species: List[str] = field(default_factory=list)
    assay_types: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "project_name": self.project_name,
            "description": self.description,
            "organism_count": self.organism_count,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
            "dataset_count": self.dataset_count,
            "species": self.species,
            "assay_types": self.assay_types,
        }


@dataclass
class OrganizationInfo:
    """Organization information from FAANG."""

    name: str
    url: Optional[str] = None
    country: Optional[str] = None
    organism_count: int = 0
    specimen_count: int = 0
    experiment_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "url": self.url,
            "country": self.country,
            "organism_count": self.organism_count,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
        }


@dataclass
class StandardComplianceInfo:
    """FAANG standard compliance information."""

    standard_type: str  # e.g., "FAANG", "FAANG Legacy"
    description: Optional[str] = None
    organism_count: int = 0
    specimen_count: int = 0
    experiment_count: int = 0
    analysis_count: int = 0
    compliance_rate: float = 0.0  # Percentage

    def to_dict(self) -> Dict[str, Any]:
        return {
            "standard_type": self.standard_type,
            "description": self.description,
            "organism_count": self.organism_count,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
            "analysis_count": self.analysis_count,
            "compliance_rate": self.compliance_rate,
        }


@dataclass
class ArticleInfo:
    """Publication/article information from FAANG."""

    article_id: str
    title: Optional[str] = None
    authors: List[str] = field(default_factory=list)
    journal: Optional[str] = None
    year: Optional[int] = None
    doi: Optional[str] = None
    pmid: Optional[str] = None
    abstract: Optional[str] = None
    related_datasets: List[str] = field(default_factory=list)
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "article_id": self.article_id,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "doi": self.doi,
            "pmid": self.pmid,
            "abstract": self.abstract,
            "related_datasets": self.related_datasets,
        }


@dataclass
class SampleHierarchy:
    """Hierarchical view of organism -> specimens -> experiments."""

    organism: OrganismInfo
    specimens: List[SpecimenInfo] = field(default_factory=list)
    experiments: List[ExperimentInfo] = field(default_factory=list)
    files: List[FileInfo] = field(default_factory=list)
    specimen_count: int = 0
    experiment_count: int = 0
    file_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "organism": self.organism.to_dict(),
            "specimens": [s.to_dict() for s in self.specimens],
            "experiments": [e.to_dict() for e in self.experiments],
            "files": [f.to_dict() for f in self.files],
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
            "file_count": self.file_count,
        }


@dataclass
class DataSummary:
    """Comprehensive data summary across all FAANG data types."""

    total_organisms: int = 0
    total_specimens: int = 0
    total_experiments: int = 0
    total_analyses: int = 0
    total_datasets: int = 0
    total_files: int = 0
    species_counts: Dict[str, int] = field(default_factory=dict)
    breed_counts: Dict[str, int] = field(default_factory=dict)
    tissue_counts: Dict[str, int] = field(default_factory=dict)
    assay_type_counts: Dict[str, int] = field(default_factory=dict)
    project_counts: Dict[str, int] = field(default_factory=dict)
    standard_compliance_counts: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_organisms": self.total_organisms,
            "total_specimens": self.total_specimens,
            "total_experiments": self.total_experiments,
            "total_analyses": self.total_analyses,
            "total_datasets": self.total_datasets,
            "total_files": self.total_files,
            "species_counts": self.species_counts,
            "breed_counts": self.breed_counts,
            "tissue_counts": self.tissue_counts,
            "assay_type_counts": self.assay_type_counts,
            "project_counts": self.project_counts,
            "standard_compliance_counts": self.standard_compliance_counts,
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
class OrganismProfile:
    """Comprehensive organism profile with linked data."""

    biosample_id: str
    organism: Optional[str] = None
    breed: Optional[str] = None
    sex: Optional[str] = None
    specimen_count: int = 0
    experiment_count: int = 0
    tissue_types: List[str] = field(default_factory=list)
    assay_types: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "biosample_id": self.biosample_id,
            "organism": self.organism,
            "breed": self.breed,
            "sex": self.sex,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
            "tissue_types": self.tissue_types,
            "assay_types": self.assay_types,
        }


@dataclass
class SpeciesAnalysis:
    """Analysis of data available for a species."""

    species: str
    organism_count: int = 0
    specimen_count: int = 0
    experiment_count: int = 0
    analysis_count: int = 0
    breeds: List[str] = field(default_factory=list)
    tissues: List[str] = field(default_factory=list)
    assay_types: List[str] = field(default_factory=list)
    projects: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "species": self.species,
            "organism_count": self.organism_count,
            "specimen_count": self.specimen_count,
            "experiment_count": self.experiment_count,
            "analysis_count": self.analysis_count,
            "breeds": self.breeds,
            "tissues": self.tissues,
            "assay_types": self.assay_types,
            "projects": self.projects,
        }


# =============================================================================
# Rate Limiting and Caching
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


class FAANGError(Exception):
    """Base exception for FAANG client errors."""

    pass


class FAANGConnectionError(FAANGError):
    """Connection error to FAANG server."""

    pass


class FAANGAPIError(FAANGError):
    """API error from FAANG server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class FAANGNotFoundError(FAANGError):
    """Resource not found error."""

    pass


class FAANGRateLimitError(FAANGError):
    """Rate limit exceeded error."""

    pass


class FAANGValidationError(FAANGError):
    """Input validation error."""

    pass


# =============================================================================
# FAANG Client
# =============================================================================


def _field(value: Any, key: str) -> Any:
    """``value[key]`` for FAANG fields that may be an object, a bare string or null."""
    if isinstance(value, dict):
        return value.get(key)
    if isinstance(value, str) and key == "text":
        return value
    return None


def _record_source(result: Any) -> Dict[str, Any]:
    """The `_source` of a get-by-id response.

    The API wraps single records in a search envelope
    (``{"hits": {"hits": [{"_source": ...}]}}``); accept a bare document too.
    """
    if not isinstance(result, dict):
        return {}
    if "_source" in result:
        return result["_source"] or {}
    hits = _field(result.get("hits"), "hits") or []
    return (hits[0].get("_source") or {}) if hits else {}


class FAANGClient:
    """
    FAANG Data Portal API client.

    Provides access to animal genomic annotation data through the FAANG
    REST API, which is built on Elasticsearch.

    Features:
    - Search specimens/samples by species, tissue, etc.
    - Get organism and specimen details
    - Query experiments and analyses
    - Access files and datasets
    - List available protocols
    - Rate limiting (10 req/sec)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = FAANGClient()

        # Search for pig specimens
        specimens = client.search_specimens(species="Sus scrofa", limit=10)
        for sp in specimens:
            print(f"{sp.biosample_id}: {sp.organism_part}")

        # Get organism details
        organism = client.get_organism("SAMEA104728877")
        print(f"Species: {organism.organism}, Breed: {organism.breed}")

        # Search experiments by assay type
        experiments = client.search_experiments(assay_type="ATAC-seq")

        # Get analysis results
        analyses = client.search_analyses(species="Gallus gallus")
    """

    def __init__(
        self,
        config: Optional[FAANGConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize FAANG client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or FAANGConfig()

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
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-FAANGClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized FAANG client at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> Any:
        """
        Make an HTTP request to the FAANG API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests

        Returns:
            Parsed JSON response

        Raises:
            FAANGConnectionError: On connection failure
            FAANGAPIError: On API error
            FAANGNotFoundError: When resource not found
            FAANGRateLimitError: When rate limited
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

        # Check cache for POST requests with body
        if self.cache and method == "POST" and data:
            cache_key = self.cache._make_key(url, params, data)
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
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise FAANGNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise FAANGRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", str(response.text))
                except Exception:
                    error_msg = response.text
                raise FAANGAPIError(f"Bad request: {error_msg}", status_code=400)

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise FAANGConnectionError(f"Failed to connect to FAANG: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise FAANGConnectionError(f"Request timeout for FAANG: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise FAANGAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise FAANGAPIError(f"Invalid JSON response: {e}")

    def _search(
        self,
        data_type: str,
        query: Optional[Dict[str, Any]] = None,
        size: Optional[int] = None,
        from_: int = 0,
        sort: Optional[List[Dict[str, Any]]] = None,
        source: Optional[List[str]] = None,
        aggregations: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """
        Perform an Elasticsearch search on a FAANG data type.

        Args:
            data_type: The data type/index to search (organism, specimen, etc.)
            query: Elasticsearch query DSL
            size: Number of results to return
            from_: Offset for pagination
            sort: Sort criteria
            source: Fields to return (_source filtering)
            aggregations: Aggregation queries

        Returns:
            Raw Elasticsearch response
        """
        # The FAANG API is an Elasticsearch proxy: the path needs the trailing
        # slash (without it a POST gets an HTML "method not allowed" page), and
        # size/from are only honoured as URL parameters.
        endpoint = f"{data_type}/_search/"
        size = self.config.default_size if size is None else size
        params: Dict[str, Any] = {"size": size}
        if from_ > 0:
            params["from"] = from_

        # Build request body
        body: Dict[str, Any] = {}

        if query:
            body["query"] = query
        if size is not None:
            body["size"] = size
        else:
            body["size"] = self.config.default_size
        if from_ > 0:
            body["from"] = from_
        if sort:
            body["sort"] = sort
        if source:
            body["_source"] = source
        if aggregations:
            body["aggs"] = aggregations

        return self._make_request(endpoint, params=params, method="POST", data=body)

    def _build_query(
        self,
        filters: Optional[Dict[str, Any]] = None,
        search_text: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Build an Elasticsearch query from filters.

        Args:
            filters: Field-value pairs for filtering
            search_text: Free-text search string

        Returns:
            Elasticsearch query DSL
        """
        must_clauses = []

        # Add text search if provided
        if search_text:
            must_clauses.append(
                {
                    "query_string": {
                        "query": search_text,
                    }
                }
            )

        # Add filter clauses
        if filters:
            for field_name, value in filters.items():
                if value is not None:
                    if isinstance(value, list):
                        # Multiple values - use terms query
                        must_clauses.append({"terms": {field_name: value}})
                    else:
                        # Single value - use term query
                        must_clauses.append({"term": {field_name: value}})

        if not must_clauses:
            return {"match_all": {}}

        if len(must_clauses) == 1:
            return must_clauses[0]

        return {"bool": {"must": must_clauses}}

    # =========================================================================
    # Organism (Animal) Endpoints
    # =========================================================================

    def get_organism(self, biosample_id: str) -> Optional[OrganismInfo]:
        """
        Get organism (animal) details by BioSample ID.

        Args:
            biosample_id: BioSample accession (e.g., "SAMEA104728877")

        Returns:
            OrganismInfo object or None if not found
        """
        try:
            result = self._make_request(f"organism/{biosample_id}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_organism(source, biosample_id)
        except FAANGNotFoundError:
            return None

    def search_organisms(
        self,
        species: Optional[str] = None,
        sex: Optional[str] = None,
        breed: Optional[str] = None,
        project: Optional[str] = None,
        organization: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for organisms (animals).

        Args:
            species: Filter by species (e.g., "Sus scrofa")
            sex: Filter by sex (male, female)
            breed: Filter by breed
            project: Filter by project
            organization: Filter by organization
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of OrganismInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species
        if sex:
            filters["sex.text"] = sex
        if breed:
            filters["breed.text"] = breed
        if project:
            filters["project"] = project
        if organization:
            filters["organization.name"] = organization

        query = self._build_query(filters, search_text)
        result = self._search("organism", query=query, size=size, from_=from_)

        organisms = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            org = self._parse_organism(source, hit.get("_id"))
            organisms.append(org)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=organisms)

    def list_organisms(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all organisms with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of OrganismInfo objects
        """
        return self.search_organisms(size=size, from_=from_)

    def get_organism_specimens(self, biosample_id: str) -> List[SpecimenInfo]:
        """
        Get all specimens derived from an organism.

        Args:
            biosample_id: Organism BioSample accession

        Returns:
            List of SpecimenInfo objects
        """
        result = self.search_specimens(derived_from=biosample_id, size=1000)
        return result.items

    def _parse_organism(
        self,
        source: Dict[str, Any],
        biosample_id: Optional[str] = None,
    ) -> OrganismInfo:
        """Parse organism data from API response."""
        return OrganismInfo(
            biosample_id=source.get("biosampleId") or biosample_id or "",
            id_number=source.get("idNumber"),
            name=source.get("name"),
            organism=_field(source.get("organism"), "text"),
            sex=_field(source.get("sex"), "text"),
            breed=_field(source.get("breed"), "text"),
            health_status=(
                source.get("healthStatus", [{}])[0].get("text")
                if source.get("healthStatus")
                else None
            ),
            health_status_ontology=(
                source.get("healthStatus", [{}])[0].get("ontologyTerms")
                if source.get("healthStatus")
                else None
            ),
            birth_date=_field(source.get("birthDate"), "text"),
            birth_location=_field(source.get("birthLocation"), "text"),
            birth_location_longitude=_field(source.get("birthLocationLongitude"), "value"),
            birth_location_latitude=_field(source.get("birthLocationLatitude"), "value"),
            material=_field(source.get("material"), "text"),
            project=source.get("project"),
            organization=(
                source.get("organization", [{}])[0].get("name")
                if source.get("organization")
                else None
            ),
            specimens=[sp.get("biosampleId") for sp in (source.get("specimens") or [])],
            raw_data=source,
        )

    # =========================================================================
    # Specimen Endpoints
    # =========================================================================

    def get_specimen(self, biosample_id: str) -> Optional[SpecimenInfo]:
        """
        Get specimen details by BioSample ID.

        Args:
            biosample_id: BioSample accession (e.g., "SAMEA104728881")

        Returns:
            SpecimenInfo object or None if not found
        """
        try:
            result = self._make_request(f"specimen/{biosample_id}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_specimen(source, biosample_id)
        except FAANGNotFoundError:
            return None

    def search_specimens(
        self,
        species: Optional[str] = None,
        derived_from: Optional[str] = None,
        material: Optional[str] = None,
        organism_part: Optional[str] = None,
        cell_type: Optional[str] = None,
        developmental_stage: Optional[str] = None,
        physiological_stage: Optional[str] = None,
        project: Optional[str] = None,
        organization: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for specimens.

        Args:
            species: Filter by species (e.g., "Sus scrofa")
            derived_from: Filter by parent organism BioSample ID
            material: Filter by material type
            organism_part: Filter by organism part/tissue
            cell_type: Filter by cell type
            developmental_stage: Filter by developmental stage
            physiological_stage: Filter by physiological stage
            project: Filter by project
            organization: Filter by organization
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of SpecimenInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species
        if derived_from:
            filters["derivedFrom"] = derived_from
        if material:
            filters["material.text"] = material
        if organism_part:
            filters["organismPart.text"] = organism_part
        if cell_type:
            filters["cellType.text"] = cell_type
        if developmental_stage:
            filters["developmentalStage.text"] = developmental_stage
        if physiological_stage:
            filters["physiologicalStage.text"] = physiological_stage
        if project:
            filters["project"] = project
        if organization:
            filters["organization.name"] = organization

        query = self._build_query(filters, search_text)
        result = self._search("specimen", query=query, size=size, from_=from_)

        specimens = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            spec = self._parse_specimen(source, hit.get("_id"))
            specimens.append(spec)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=specimens)

    def list_specimens(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all specimens with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of SpecimenInfo objects
        """
        return self.search_specimens(size=size, from_=from_)

    def _parse_specimen(
        self,
        source: Dict[str, Any],
        biosample_id: Optional[str] = None,
    ) -> SpecimenInfo:
        """Parse specimen data from API response."""
        return SpecimenInfo(
            biosample_id=source.get("biosampleId") or biosample_id or "",
            id_number=source.get("idNumber"),
            name=source.get("name"),
            organism=_field(source.get("organism"), "text"),
            derived_from=source.get("derivedFrom"),
            material=_field(source.get("material"), "text"),
            organism_part=_field(source.get("organismPart"), "text"),
            organism_part_ontology=_field(source.get("organismPart"), "ontologyTerms"),
            cell_type=_field(source.get("cellType"), "text"),
            cell_type_ontology=_field(source.get("cellType"), "ontologyTerms"),
            collection_date=_field(source.get("collectionDate"), "text"),
            collection_place=_field(source.get("collectionPlace"), "text"),
            collection_protocol=_field(source.get("collectionProtocol"), "url"),
            specimen_volume=_field(source.get("specimenVolume"), "text"),
            specimen_size=_field(source.get("specimenSize"), "text"),
            specimen_weight=_field(source.get("specimenWeight"), "text"),
            specimen_picture_url=source.get("specimenPictureUrl"),
            health_status_at_collection=(
                source.get("healthStatusAtCollection", [{}])[0].get("text")
                if source.get("healthStatusAtCollection")
                else None
            ),
            developmental_stage=_field(source.get("developmentalStage"), "text"),
            developmental_stage_ontology=_field(source.get("developmentalStage"), "ontologyTerms"),
            physiological_stage=_field(source.get("physiologicalStage"), "text"),
            physiological_stage_ontology=_field(source.get("physiologicalStage"), "ontologyTerms"),
            storage=_field(source.get("storage"), "text"),
            storage_processing=_field(source.get("storageProcessing"), "text"),
            project=source.get("project"),
            organization=(
                source.get("organization", [{}])[0].get("name")
                if source.get("organization")
                else None
            ),
            raw_data=source,
        )

    # =========================================================================
    # Experiment Endpoints
    # =========================================================================

    def get_experiment(self, accession: str) -> Optional[ExperimentInfo]:
        """
        Get experiment details by accession.

        Args:
            accession: Experiment accession (e.g., "ERX3068161")

        Returns:
            ExperimentInfo object or None if not found
        """
        try:
            result = self._make_request(f"experiment/{accession}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_experiment(source, accession)
        except FAANGNotFoundError:
            return None

    def search_experiments(
        self,
        species: Optional[str] = None,
        assay_type: Optional[str] = None,
        experiment_target: Optional[str] = None,
        sample_accession: Optional[str] = None,
        study_accession: Optional[str] = None,
        archive: Optional[str] = None,
        library_strategy: Optional[str] = None,
        instrument_platform: Optional[str] = None,
        standard_met: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for experiments.

        Args:
            species: Filter by species
            assay_type: Filter by assay type (e.g., "ATAC-seq", "ChIP-seq")
            experiment_target: Filter by experiment target
            sample_accession: Filter by sample accession
            study_accession: Filter by study accession
            archive: Filter by archive (ENA, SRA)
            library_strategy: Filter by library strategy
            instrument_platform: Filter by instrument platform
            standard_met: Filter by FAANG standard compliance
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of ExperimentInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species
        if assay_type:
            filters["assayType"] = assay_type
        if experiment_target:
            filters["experimentTarget"] = experiment_target
        if sample_accession:
            filters["sampleAccession"] = sample_accession
        if study_accession:
            filters["studyAccession"] = study_accession
        if archive:
            filters["archive"] = archive
        if library_strategy:
            filters["libraryStrategy"] = library_strategy
        if instrument_platform:
            filters["instrumentPlatform"] = instrument_platform
        if standard_met:
            filters["standardMet"] = standard_met

        query = self._build_query(filters, search_text)
        result = self._search("experiment", query=query, size=size, from_=from_)

        experiments = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            exp = self._parse_experiment(source, hit.get("_id"))
            experiments.append(exp)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=experiments)

    def list_experiments(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all experiments with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of ExperimentInfo objects
        """
        return self.search_experiments(size=size, from_=from_)

    def _parse_experiment(
        self,
        source: Dict[str, Any],
        accession: Optional[str] = None,
    ) -> ExperimentInfo:
        """Parse experiment data from API response."""
        return ExperimentInfo(
            accession=source.get("accession") or accession or "",
            assay_type=source.get("assayType"),
            experiment_target=source.get("experimentTarget"),
            sample_accession=source.get("sampleAccession"),
            sample_name=source.get("sampleName"),
            organism=_field(source.get("organism"), "text"),
            breed=_field(source.get("breed"), "text"),
            tissue=_field(source.get("tissue"), "text"),
            study_accession=source.get("studyAccession"),
            study_title=source.get("studyTitle"),
            archive=source.get("archive"),
            secondary_accession=source.get("secondaryAccession"),
            library_strategy=source.get("libraryStrategy"),
            library_source=source.get("librarySource"),
            library_selection=source.get("librarySelection"),
            library_layout=source.get("libraryLayout"),
            library_name=source.get("libraryName"),
            instrument_platform=source.get("instrumentPlatform"),
            instrument_model=source.get("instrumentModel"),
            extraction_protocol=source.get("extractionProtocol"),
            library_construction_protocol=source.get("libraryConstructionProtocol"),
            standard_met=source.get("standardMet"),
            raw_data=source,
        )

    # =========================================================================
    # Analysis Endpoints
    # =========================================================================

    def get_analysis(self, accession: str) -> Optional[AnalysisInfo]:
        """
        Get analysis details by accession.

        Args:
            accession: Analysis accession

        Returns:
            AnalysisInfo object or None if not found
        """
        try:
            result = self._make_request(f"analysis/{accession}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_analysis(source, accession)
        except FAANGNotFoundError:
            return None

    def search_analyses(
        self,
        species: Optional[str] = None,
        analysis_type: Optional[str] = None,
        dataset_accession: Optional[str] = None,
        sample_accession: Optional[str] = None,
        standard_met: Optional[str] = None,
        project: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for analyses.

        Args:
            species: Filter by species
            analysis_type: Filter by analysis type
            dataset_accession: Filter by dataset accession
            sample_accession: Filter by sample accession
            standard_met: Filter by FAANG standard compliance
            project: Filter by project
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of AnalysisInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species
        if analysis_type:
            filters["analysisType"] = analysis_type
        if dataset_accession:
            filters["datasetAccession"] = dataset_accession
        if sample_accession:
            filters["sampleAccession"] = sample_accession
        if standard_met:
            filters["standardMet"] = standard_met
        if project:
            filters["project"] = project

        query = self._build_query(filters, search_text)
        result = self._search("analysis", query=query, size=size, from_=from_)

        analyses = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            analysis = self._parse_analysis(source, hit.get("_id"))
            analyses.append(analysis)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=analyses)

    def list_analyses(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all analyses with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of AnalysisInfo objects
        """
        return self.search_analyses(size=size, from_=from_)

    def _parse_analysis(
        self,
        source: Dict[str, Any],
        accession: Optional[str] = None,
    ) -> AnalysisInfo:
        """Parse analysis data from API response."""
        return AnalysisInfo(
            accession=source.get("accession") or accession or "",
            analysis_type=source.get("analysisType"),
            title=source.get("title"),
            description=source.get("description"),
            organism=_field(source.get("organism"), "text"),
            sample_accession=source.get("sampleAccession"),
            dataset_accession=source.get("datasetAccession"),
            experiment_accessions=(source.get("experimentAccessions") or []),
            analysis_protocol=source.get("analysisProtocol"),
            analysis_code_repository=source.get("analysisCodeRepository"),
            reference_genome=source.get("referenceGenome"),
            files=(source.get("files") or []),
            standard_met=source.get("standardMet"),
            project=source.get("project"),
            raw_data=source,
        )

    # =========================================================================
    # Dataset Endpoints
    # =========================================================================

    def get_dataset(self, accession: str) -> Optional[DatasetInfo]:
        """
        Get dataset details by accession.

        Args:
            accession: Dataset accession

        Returns:
            DatasetInfo object or None if not found
        """
        try:
            result = self._make_request(f"dataset/{accession}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_dataset(source, accession)
        except FAANGNotFoundError:
            return None

    def search_datasets(
        self,
        species: Optional[str] = None,
        assay_type: Optional[str] = None,
        archive: Optional[str] = None,
        standard_met: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for datasets.

        Args:
            species: Filter by species
            assay_type: Filter by assay type
            archive: Filter by archive
            standard_met: Filter by FAANG standard compliance
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of DatasetInfo objects
        """
        filters = {}
        if species:
            filters["species.text"] = species
        if assay_type:
            filters["assayType"] = assay_type
        if archive:
            filters["archive"] = archive
        if standard_met:
            filters["standardMet"] = standard_met

        query = self._build_query(filters, search_text)
        result = self._search("dataset", query=query, size=size, from_=from_)

        datasets = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            ds = self._parse_dataset(source, hit.get("_id"))
            datasets.append(ds)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=datasets)

    def list_datasets(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all datasets with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of DatasetInfo objects
        """
        return self.search_datasets(size=size, from_=from_)

    def _parse_dataset(
        self,
        source: Dict[str, Any],
        accession: Optional[str] = None,
    ) -> DatasetInfo:
        """Parse dataset data from API response."""
        # Extract species list
        species_data = source.get("species") or []
        species_list = []
        for sp in species_data:
            if isinstance(sp, dict):
                species_list.append(sp.get("text", ""))
            elif isinstance(sp, str):
                species_list.append(sp)

        # Extract assay types
        assay_types = source.get("assayType") or []
        if isinstance(assay_types, str):
            assay_types = [assay_types]

        return DatasetInfo(
            accession=source.get("accession") or accession or "",
            title=source.get("title"),
            description=source.get("description"),
            archive=source.get("archive"),
            secondary_accession=source.get("secondaryAccession"),
            species=species_list,
            assay_types=assay_types,
            specimen_count=source.get("specimenCount"),
            standard_met=source.get("standardMet"),
            url=source.get("url"),
            raw_data=source,
        )

    # =========================================================================
    # File Endpoints
    # =========================================================================

    def get_file(self, name: str) -> Optional[FileInfo]:
        """
        Get file details by name.

        Args:
            name: File name

        Returns:
            FileInfo object or None if not found
        """
        try:
            result = self._make_request(f"file/{name}")
            source = _record_source(result)
            if not source:
                return None
            return self._parse_file(source, name)
        except FAANGNotFoundError:
            return None

    def search_files(
        self,
        species: Optional[str] = None,
        file_type: Optional[str] = None,
        experiment_accession: Optional[str] = None,
        study_accession: Optional[str] = None,
        sample_accession: Optional[str] = None,
        archive: Optional[str] = None,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for files.

        Args:
            species: Filter by species
            file_type: Filter by file type (fastq, bam, etc.)
            experiment_accession: Filter by experiment accession
            study_accession: Filter by study accession
            sample_accession: Filter by sample accession
            archive: Filter by archive
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of FileInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species
        if file_type:
            filters["type"] = file_type
        if experiment_accession:
            filters["experimentAccession"] = experiment_accession
        if study_accession:
            filters["studyAccession"] = study_accession
        if sample_accession:
            filters["sampleAccession"] = sample_accession
        if archive:
            filters["archive"] = archive

        query = self._build_query(filters, search_text)
        result = self._search("file", query=query, size=size, from_=from_)

        files = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            f = self._parse_file(source, hit.get("_id"))
            files.append(f)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=files)

    def list_files(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        List all files with pagination.

        Args:
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of FileInfo objects
        """
        return self.search_files(size=size, from_=from_)

    def _parse_file(
        self,
        source: Dict[str, Any],
        name: Optional[str] = None,
    ) -> FileInfo:
        """Parse file data from API response."""
        return FileInfo(
            name=source.get("name") or name or "",
            url=source.get("url"),
            type=source.get("type"),
            size=source.get("size"),
            checksum=source.get("checksum"),
            checksum_method=source.get("checksumMethod"),
            archive=source.get("archive"),
            experiment_accession=source.get("experimentAccession"),
            run_accession=source.get("runAccession"),
            study_accession=source.get("studyAccession"),
            sample_accession=source.get("sampleAccession"),
            organism=_field(source.get("organism"), "text"),
            raw_data=source,
        )

    # =========================================================================
    # Protocol Endpoints
    # =========================================================================

    def search_protocols(
        self,
        protocol_type: str = "protocol_samples",
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for protocols.

        Args:
            protocol_type: Type of protocol (protocol_samples, protocol_analysis, protocol_files)
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of ProtocolInfo objects
        """
        query = self._build_query(search_text=search_text)
        result = self._search(protocol_type, query=query, size=size, from_=from_)

        protocols = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            proto = ProtocolInfo(
                name=source.get("name") or hit.get("_id") or "",
                protocol_type=protocol_type,
                description=source.get("description"),
                url=source.get("url"),
                version=source.get("version"),
                raw_data=source,
            )
            protocols.append(proto)

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=protocols)

    def list_sample_protocols(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """List sample/specimen protocols."""
        return self.search_protocols("protocol_samples", size=size, from_=from_)

    def list_analysis_protocols(
        self,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """List analysis protocols."""
        return self.search_protocols("protocol_analysis", size=size, from_=from_)

    # =========================================================================
    # Aggregation/Statistics Endpoints
    # =========================================================================

    def get_species_counts(self) -> Dict[str, int]:
        """
        Get counts of organisms by species.

        Returns:
            Dict mapping species name to count
        """
        aggregations = {
            "species": {
                "terms": {
                    "field": "organism.text",
                    "size": 100,
                }
            }
        }

        result = self._search("organism", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("species", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_specimen_counts_by_species(self) -> Dict[str, int]:
        """
        Get counts of specimens by species.

        Returns:
            Dict mapping species name to specimen count
        """
        aggregations = {
            "species": {
                "terms": {
                    "field": "organism.text",
                    "size": 100,
                }
            }
        }

        result = self._search("specimen", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("species", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_experiment_counts_by_assay(self) -> Dict[str, int]:
        """
        Get counts of experiments by assay type.

        Returns:
            Dict mapping assay type to experiment count
        """
        aggregations = {
            "assay_type": {
                "terms": {
                    "field": "assayType",
                    "size": 100,
                }
            }
        }

        result = self._search("experiment", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("assay_type", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_summary_statistics(self) -> Dict[str, Any]:
        """
        Get summary statistics for all FAANG data types.

        Returns:
            Dict with counts for each data type
        """
        stats = {}

        for data_type in ["organism", "specimen", "experiment", "analysis", "dataset", "file"]:
            try:
                result = self._search(data_type, size=0)
                total = _field(result.get("hits"), "total") or {}
                stats[data_type] = total.get("value", 0) if isinstance(total, dict) else total
            except FAANGError:
                stats[data_type] = 0

        return stats

    def get_comprehensive_summary(self) -> DataSummary:
        """
        Get a comprehensive summary of all FAANG data.

        Returns:
            DataSummary object with complete statistics
        """
        summary = DataSummary()

        # Get basic counts
        stats = self.get_summary_statistics()
        summary.total_organisms = stats.get("organism", 0)
        summary.total_specimens = stats.get("specimen", 0)
        summary.total_experiments = stats.get("experiment", 0)
        summary.total_analyses = stats.get("analysis", 0)
        summary.total_datasets = stats.get("dataset", 0)
        summary.total_files = stats.get("file", 0)

        # Get species counts
        summary.species_counts = self.get_species_counts()

        # Get breed counts
        summary.breed_counts = self.get_breed_counts()

        # Get tissue counts
        summary.tissue_counts = self.get_tissue_counts()

        # Get assay type counts
        summary.assay_type_counts = self.get_experiment_counts_by_assay()

        # Get project counts
        summary.project_counts = self.get_project_counts()

        # Get standard compliance counts
        summary.standard_compliance_counts = self.get_standard_compliance_counts()

        return summary

    def get_breed_counts(self) -> Dict[str, int]:
        """
        Get counts of organisms by breed.

        Returns:
            Dict mapping breed name to count
        """
        aggregations = {
            "breeds": {
                "terms": {
                    "field": "breed.text",
                    "size": 200,
                }
            }
        }

        result = self._search("organism", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("breeds", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_tissue_counts(self) -> Dict[str, int]:
        """
        Get counts of specimens by tissue/organism part.

        Returns:
            Dict mapping tissue name to count
        """
        aggregations = {
            "tissues": {
                "terms": {
                    "field": "organismPart.text",
                    "size": 200,
                }
            }
        }

        result = self._search("specimen", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("tissues", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_project_counts(self) -> Dict[str, int]:
        """
        Get counts of data by project.

        Returns:
            Dict mapping project name to count
        """
        aggregations = {
            "projects": {
                "terms": {
                    "field": "project",
                    "size": 100,
                }
            }
        }

        result = self._search("organism", size=0, aggregations=aggregations)

        counts = {}
        buckets = (result.get("aggregations") or {}).get(("projects", {}).get("buckets") or [])
        for bucket in buckets:
            counts[bucket.get("key", "")] = bucket.get("doc_count", 0)

        return counts

    def get_standard_compliance_counts(self) -> Dict[str, int]:
        """
        Get counts of data by FAANG standard compliance.

        Returns:
            Dict mapping standard type to count
        """
        counts = {}

        for data_type in ["organism", "specimen", "experiment", "analysis"]:
            try:
                aggregations = {
                    "standards": {
                        "terms": {
                            "field": "standardMet",
                            "size": 20,
                        }
                    }
                }

                result = self._search(data_type, size=0, aggregations=aggregations)

                buckets = (result.get("aggregations") or {}).get(
                    ("standards", {}).get("buckets") or []
                )
                for bucket in buckets:
                    key = bucket.get("key", "")
                    if key:
                        counts[key] = counts.get(key, 0) + bucket.get("doc_count", 0)

            except FAANGError:
                continue

        return counts

    def get_breed_distribution(
        self,
        species: Optional[str] = None,
    ) -> List[BreedInfo]:
        """
        Get breed distribution statistics.

        Args:
            species: Optional species filter

        Returns:
            List of BreedInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species

        aggregations = {
            "breeds": {
                "terms": {
                    "field": "breed.text",
                    "size": 200,
                }
            }
        }

        query = self._build_query(filters) if filters else None
        result = self._search("organism", query=query, size=0, aggregations=aggregations)

        breeds = []
        buckets = (result.get("aggregations") or {}).get(("breeds", {}).get("buckets") or [])
        for bucket in buckets:
            breeds.append(
                BreedInfo(
                    breed_name=bucket.get("key", ""),
                    species=species,
                    organism_count=bucket.get("doc_count", 0),
                )
            )

        return breeds

    def get_tissue_distribution(
        self,
        species: Optional[str] = None,
    ) -> List[TissueInfo]:
        """
        Get tissue/organism part distribution statistics.

        Args:
            species: Optional species filter

        Returns:
            List of TissueInfo objects
        """
        filters = {}
        if species:
            filters["organism.text"] = species

        aggregations = {
            "tissues": {
                "terms": {
                    "field": "organismPart.text",
                    "size": 200,
                }
            }
        }

        query = self._build_query(filters) if filters else None
        result = self._search("specimen", query=query, size=0, aggregations=aggregations)

        tissues = []
        buckets = (result.get("aggregations") or {}).get(("tissues", {}).get("buckets") or [])
        for bucket in buckets:
            tissues.append(
                TissueInfo(
                    tissue_name=bucket.get("key", ""),
                    specimen_count=bucket.get("doc_count", 0),
                )
            )

        return tissues

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def get_organisms_batch(
        self,
        biosample_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple organisms by their BioSample IDs.

        Args:
            biosample_ids: List of BioSample accessions

        Returns:
            BatchResult with successful and failed lookups
        """
        successful = {}
        failed = []

        for biosample_id in biosample_ids:
            try:
                organism = self.get_organism(biosample_id)
                if organism:
                    successful[biosample_id] = organism
                else:
                    failed.append(biosample_id)
            except FAANGError:
                failed.append(biosample_id)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(biosample_ids),
            total_successful=len(successful),
        )

    def get_specimens_batch(
        self,
        biosample_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple specimens by their BioSample IDs.

        Args:
            biosample_ids: List of BioSample accessions

        Returns:
            BatchResult with successful and failed lookups
        """
        successful = {}
        failed = []

        for biosample_id in biosample_ids:
            try:
                specimen = self.get_specimen(biosample_id)
                if specimen:
                    successful[biosample_id] = specimen
                else:
                    failed.append(biosample_id)
            except FAANGError:
                failed.append(biosample_id)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(biosample_ids),
            total_successful=len(successful),
        )

    def get_experiments_batch(
        self,
        accessions: List[str],
    ) -> BatchResult:
        """
        Get multiple experiments by their accessions.

        Args:
            accessions: List of experiment accessions

        Returns:
            BatchResult with successful and failed lookups
        """
        successful = {}
        failed = []

        for accession in accessions:
            try:
                experiment = self.get_experiment(accession)
                if experiment:
                    successful[accession] = experiment
                else:
                    failed.append(accession)
            except FAANGError:
                failed.append(accession)

        return BatchResult(
            successful=successful,
            failed=failed,
            total_requested=len(accessions),
            total_successful=len(successful),
        )

    def search_batch(
        self,
        queries: List[str],
        data_type: str = "specimen",
        size: int = 10,
    ) -> Dict[str, SearchResult]:
        """
        Perform multiple searches in batch.

        Args:
            queries: List of search queries
            data_type: Data type to search
            size: Results per query

        Returns:
            Dict mapping query to SearchResult
        """
        results = {}

        for query in queries:
            try:
                es_query = self._build_query(search_text=query)
                response = self._search(data_type, query=es_query, size=size)

                items = []
                hits = response.get("hits") or {}
                for hit in hits.get("hits") or []:
                    source = hit.get("_source") or {}
                    if data_type == "organism":
                        items.append(self._parse_organism(source, hit.get("_id")))
                    elif data_type == "specimen":
                        items.append(self._parse_specimen(source, hit.get("_id")))
                    elif data_type == "experiment":
                        items.append(self._parse_experiment(source, hit.get("_id")))

                total = hits.get("total") or {}
                total_count = total.get("value", 0) if isinstance(total, dict) else total

                results[query] = SearchResult(total=total_count, items=items)

            except FAANGError as e:
                logger.warning(f"Batch search failed for '{query}': {e}")
                results[query] = SearchResult(total=0, items=[])

        return results

    # =========================================================================
    # Cross-Reference/Lineage Methods
    # =========================================================================

    def get_sample_hierarchy(
        self,
        organism_biosample_id: str,
    ) -> Optional[SampleHierarchy]:
        """
        Get the complete sample hierarchy for an organism.

        Includes organism, all derived specimens, related experiments, and files.

        Args:
            organism_biosample_id: Organism BioSample ID

        Returns:
            SampleHierarchy object or None if organism not found
        """
        organism = self.get_organism(organism_biosample_id)
        if not organism:
            return None

        # Get specimens derived from this organism
        specimens_result = self.search_specimens(
            derived_from=organism_biosample_id,
            size=1000,
        )
        specimens = specimens_result.items

        # Get experiments for these specimens
        experiments = []
        files = []

        specimen_ids = [s.biosample_id for s in specimens]
        for specimen_id in specimen_ids[:50]:  # Limit to avoid too many queries
            try:
                exp_result = self.search_experiments(
                    sample_accession=specimen_id,
                    size=100,
                )
                experiments.extend(exp_result.items)

                # Get files for experiments
                for exp in exp_result.items[:10]:
                    try:
                        file_result = self.search_files(
                            experiment_accession=exp.accession,
                            size=50,
                        )
                        files.extend(file_result.items)
                    except FAANGError:
                        continue

            except FAANGError:
                continue

        return SampleHierarchy(
            organism=organism,
            specimens=specimens,
            experiments=experiments,
            files=files,
            specimen_count=len(specimens),
            experiment_count=len(experiments),
            file_count=len(files),
        )

    def find_experiments_for_specimen(
        self,
        specimen_biosample_id: str,
    ) -> List[ExperimentInfo]:
        """
        Find all experiments for a specimen.

        Args:
            specimen_biosample_id: Specimen BioSample ID

        Returns:
            List of ExperimentInfo objects
        """
        result = self.search_experiments(
            sample_accession=specimen_biosample_id,
            size=1000,
        )
        return result.items

    def find_files_for_experiment(
        self,
        experiment_accession: str,
    ) -> List[FileInfo]:
        """
        Find all files for an experiment.

        Args:
            experiment_accession: Experiment accession

        Returns:
            List of FileInfo objects
        """
        result = self.search_files(
            experiment_accession=experiment_accession,
            size=1000,
        )
        return result.items

    def find_analyses_for_experiment(
        self,
        experiment_accession: str,
    ) -> List[AnalysisInfo]:
        """
        Find all analyses that use an experiment.

        Args:
            experiment_accession: Experiment accession

        Returns:
            List of AnalysisInfo objects
        """
        # Search for analyses that reference this experiment
        query = {"term": {"experimentAccessions": experiment_accession}}

        result = self._search("analysis", query=query, size=1000)

        analyses = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            analyses.append(self._parse_analysis(source, hit.get("_id")))

        return analyses

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_specimens_tsv(
        self,
        species: Optional[str] = None,
        max_results: int = 1000,
    ) -> str:
        """
        Export specimens in TSV format.

        Args:
            species: Optional species filter
            max_results: Maximum results to export

        Returns:
            TSV formatted string
        """
        specimens = []
        from_ = 0
        page_size = min(100, max_results)

        while len(specimens) < max_results:
            result = self.search_specimens(
                species=species,
                size=page_size,
                from_=from_,
            )

            specimens.extend(result.items)

            if len(result.items) < page_size or len(specimens) >= result.total:
                break

            from_ += page_size

        specimens = specimens[:max_results]

        # Build TSV
        lines = [
            "biosample_id\tname\torganism\tderived_from\torganism_part\tcell_type\t"
            "developmental_stage\tphysiological_stage\tcollection_date\tproject"
        ]

        for sp in specimens:
            line = "\t".join(
                [
                    sp.biosample_id,
                    sp.name or "",
                    sp.organism or "",
                    sp.derived_from or "",
                    sp.organism_part or "",
                    sp.cell_type or "",
                    sp.developmental_stage or "",
                    sp.physiological_stage or "",
                    sp.collection_date or "",
                    sp.project or "",
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_experiments_tsv(
        self,
        species: Optional[str] = None,
        assay_type: Optional[str] = None,
        max_results: int = 1000,
    ) -> str:
        """
        Export experiments in TSV format.

        Args:
            species: Optional species filter
            assay_type: Optional assay type filter
            max_results: Maximum results to export

        Returns:
            TSV formatted string
        """
        experiments = []
        from_ = 0
        page_size = min(100, max_results)

        while len(experiments) < max_results:
            result = self.search_experiments(
                species=species,
                assay_type=assay_type,
                size=page_size,
                from_=from_,
            )

            experiments.extend(result.items)

            if len(result.items) < page_size or len(experiments) >= result.total:
                break

            from_ += page_size

        experiments = experiments[:max_results]

        # Build TSV
        lines = [
            "accession\tsample_accession\torganism\tbreed\ttissue\tassay_type\t"
            "experiment_target\tlibrary_strategy\tinstrument_platform\tstandard_met"
        ]

        for exp in experiments:
            line = "\t".join(
                [
                    exp.accession,
                    exp.sample_accession or "",
                    exp.organism or "",
                    exp.breed or "",
                    exp.tissue or "",
                    exp.assay_type or "",
                    exp.experiment_target or "",
                    exp.library_strategy or "",
                    exp.instrument_platform or "",
                    exp.standard_met or "",
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_organisms_json(
        self,
        species: Optional[str] = None,
        max_results: int = 1000,
    ) -> str:
        """
        Export organisms in JSON format.

        Args:
            species: Optional species filter
            max_results: Maximum results to export

        Returns:
            JSON formatted string
        """
        organisms = []
        from_ = 0
        page_size = min(100, max_results)

        while len(organisms) < max_results:
            result = self.search_organisms(
                species=species,
                size=page_size,
                from_=from_,
            )

            organisms.extend([org.to_dict() for org in result.items])

            if len(result.items) < page_size or len(organisms) >= result.total:
                break

            from_ += page_size

        organisms = organisms[:max_results]

        return json.dumps(
            {
                "total": len(organisms),
                "organisms": organisms,
            },
            indent=2,
        )

    def export_data_summary_json(self) -> str:
        """
        Export comprehensive data summary in JSON format.

        Returns:
            JSON formatted string with complete FAANG data summary
        """
        summary = self.get_comprehensive_summary()
        return json.dumps(summary.to_dict(), indent=2)

    # =========================================================================
    # Search by Ontology
    # =========================================================================

    def search_by_ontology_term(
        self,
        ontology_term: str,
        data_type: str = "specimen",
        size: Optional[int] = None,
    ) -> SearchResult:
        """
        Search for data by ontology term.

        Args:
            ontology_term: Ontology term ID (e.g., "UBERON:0002107")
            data_type: Data type to search
            size: Number of results

        Returns:
            SearchResult with matching items
        """
        query = {
            "query_string": {
                "query": ontology_term,
                "fields": [
                    "organismPart.ontologyTerms",
                    "cellType.ontologyTerms",
                    "developmentalStage.ontologyTerms",
                    "physiologicalStage.ontologyTerms",
                    "healthStatus.ontologyTerms",
                ],
            }
        }

        result = self._search(data_type, query=query, size=size)

        items = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            if data_type == "specimen":
                items.append(self._parse_specimen(source, hit.get("_id")))
            elif data_type == "organism":
                items.append(self._parse_organism(source, hit.get("_id")))

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=items)

    # =========================================================================
    # Articles/Publications
    # =========================================================================

    def search_articles(
        self,
        search_text: Optional[str] = None,
        size: Optional[int] = None,
        from_: int = 0,
    ) -> SearchResult:
        """
        Search for articles/publications.

        Args:
            search_text: Free-text search
            size: Number of results
            from_: Offset for pagination

        Returns:
            SearchResult with list of ArticleInfo objects
        """
        query = self._build_query(search_text=search_text)
        result = self._search("article", query=query, size=size, from_=from_)

        articles = []
        hits = result.get("hits") or {}
        for hit in hits.get("hits") or []:
            source = hit.get("_source") or {}
            articles.append(
                ArticleInfo(
                    article_id=source.get("articleId") or hit.get("_id") or "",
                    title=source.get("title"),
                    authors=(source.get("authors") or []),
                    journal=source.get("journal"),
                    year=source.get("year"),
                    doi=source.get("doi"),
                    pmid=source.get("pmid"),
                    abstract=source.get("abstract"),
                    related_datasets=(source.get("relatedDatasets") or []),
                    raw_data=source,
                )
            )

        total = hits.get("total") or {}
        total_count = total.get("value", 0) if isinstance(total, dict) else total

        return SearchResult(total=total_count, items=articles)

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_organisms_with_tracking(
        self,
        biosample_ids: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple organisms with detailed error tracking.

        Args:
            biosample_ids: List of BioSample IDs to retrieve

        Returns:
            BatchResult with successful organisms and error tracking
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(biosample_ids))

        for biosample_id in biosample_ids:
            try:
                organism = self.get_organism(biosample_id)
                result.add_success(organism)
            except FAANGNotFoundError:
                result.add_failure(biosample_id, "Organism not found")
            except FAANGError as e:
                result.add_failure(biosample_id, str(e))
            except Exception as e:
                result.add_failure(biosample_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_get_specimens_with_tracking(
        self,
        biosample_ids: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple specimens with detailed error tracking.

        Args:
            biosample_ids: List of BioSample IDs to retrieve

        Returns:
            BatchResult with successful specimens and error tracking
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(biosample_ids))

        for biosample_id in biosample_ids:
            try:
                specimen = self.get_specimen(biosample_id)
                result.add_success(specimen)
            except FAANGNotFoundError:
                result.add_failure(biosample_id, "Specimen not found")
            except FAANGError as e:
                result.add_failure(biosample_id, str(e))
            except Exception as e:
                result.add_failure(biosample_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_get_experiments_with_tracking(
        self,
        accessions: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple experiments with detailed error tracking.

        Args:
            accessions: List of experiment accessions to retrieve

        Returns:
            BatchResult with successful experiments and error tracking
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(accessions))

        for accession in accessions:
            try:
                experiment = self.get_experiment(accession)
                result.add_success(experiment)
            except FAANGNotFoundError:
                result.add_failure(accession, "Experiment not found")
            except FAANGError as e:
                result.add_failure(accession, str(e))
            except Exception as e:
                result.add_failure(accession, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    def batch_build_organism_profiles(
        self,
        biosample_ids: List[str],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple organisms.

        Args:
            biosample_ids: List of BioSample IDs

        Returns:
            BatchResult with OrganismProfile objects
        """
        import time as time_module

        start_time = time_module.time()
        result = BatchResult(total_requested=len(biosample_ids))

        for biosample_id in biosample_ids:
            try:
                organism = self.get_organism(biosample_id)

                # Get linked specimens
                specimens_result = self.search_specimens(
                    derived_from=biosample_id,
                    size=100,
                )

                # Get linked experiments
                experiments_result = self.search_experiments(
                    sample_accession=biosample_id,
                    size=100,
                )

                # Collect tissue and assay types
                tissue_types = set()
                for sp in specimens_result.items:
                    if sp.organism_part:
                        tissue_types.add(sp.organism_part)

                assay_types = set()
                for exp in experiments_result.items:
                    if exp.assay_type:
                        assay_types.add(exp.assay_type)

                profile = OrganismProfile(
                    biosample_id=biosample_id,
                    organism=organism.organism,
                    breed=organism.breed,
                    sex=organism.sex,
                    specimen_count=specimens_result.total,
                    experiment_count=experiments_result.total,
                    tissue_types=list(tissue_types),
                    assay_types=list(assay_types),
                )
                result.add_success(profile)

            except FAANGNotFoundError:
                result.add_failure(biosample_id, "Organism not found")
            except FAANGError as e:
                result.add_failure(biosample_id, str(e))
            except Exception as e:
                result.add_failure(biosample_id, f"Unexpected error: {e}")

        result.processing_time = time_module.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_species(
        self,
        species: str,
    ) -> SpeciesAnalysis:
        """
        Comprehensive analysis of data available for a species.

        Args:
            species: Species name (common or scientific)

        Returns:
            SpeciesAnalysis with comprehensive data summary
        """
        # Normalize species name
        species_name = normalize_species_name(species)

        # Get organism count
        organisms_result = self.search_organisms(species=species_name, size=1)
        organism_count = organisms_result.total

        # Get specimen count and tissues
        specimens_result = self.search_specimens(species=species_name, size=100)
        specimen_count = specimens_result.total
        tissues = set()
        for sp in specimens_result.items:
            if sp.organism_part:
                tissues.add(sp.organism_part)

        # Get experiment count and assay types
        experiments_result = self.search_experiments(species=species_name, size=100)
        experiment_count = experiments_result.total
        assay_types = set()
        for exp in experiments_result.items:
            if exp.assay_type:
                assay_types.add(exp.assay_type)

        # Get analysis count
        analyses_result = self.search_analyses(species=species_name, size=1)
        analysis_count = analyses_result.total

        # Get breeds (from organisms)
        breeds = set()
        all_organisms = self.search_organisms(species=species_name, size=100)
        for org in all_organisms.items:
            if org.breed:
                breeds.add(org.breed)

        # Get projects
        projects = set()
        for org in all_organisms.items:
            if org.project:
                projects.add(org.project)

        return SpeciesAnalysis(
            species=species_name,
            organism_count=organism_count,
            specimen_count=specimen_count,
            experiment_count=experiment_count,
            analysis_count=analysis_count,
            breeds=sorted(list(breeds)),
            tissues=sorted(list(tissues)),
            assay_types=sorted(list(assay_types)),
            projects=sorted(list(projects)),
        )

    def analyze_tissue_distribution(
        self,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Analyze tissue/organ part distribution across specimens.

        Args:
            species: Optional species filter

        Returns:
            Dictionary with tissue distribution statistics
        """
        from collections import defaultdict

        tissue_counts = defaultdict(int)
        tissue_by_species = defaultdict(lambda: defaultdict(int))

        # Get specimens
        specimens_result = self.search_specimens(
            species=normalize_species_name(species) if species else None,
            size=1000,
        )

        for specimen in specimens_result.items:
            tissue = specimen.organism_part or "Unknown"
            tissue_counts[tissue] += 1
            if specimen.organism:
                tissue_by_species[tissue][specimen.organism] += 1

        return {
            "total_specimens": specimens_result.total,
            "tissue_counts": dict(sorted(tissue_counts.items(), key=lambda x: -x[1])),
            "tissue_by_species": {k: dict(v) for k, v in tissue_by_species.items()},
            "unique_tissues": len(tissue_counts),
        }

    def analyze_assay_distribution(
        self,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Analyze assay type distribution across experiments.

        Args:
            species: Optional species filter

        Returns:
            Dictionary with assay distribution statistics
        """
        from collections import defaultdict

        assay_counts = defaultdict(int)
        assay_by_species = defaultdict(lambda: defaultdict(int))
        assay_by_tissue = defaultdict(lambda: defaultdict(int))

        # Get experiments
        experiments_result = self.search_experiments(
            species=normalize_species_name(species) if species else None,
            size=1000,
        )

        for exp in experiments_result.items:
            assay = exp.assay_type or "Unknown"
            assay_counts[assay] += 1
            if exp.organism:
                assay_by_species[assay][exp.organism] += 1
            if exp.tissue:
                assay_by_tissue[assay][exp.tissue] += 1

        return {
            "total_experiments": experiments_result.total,
            "assay_counts": dict(sorted(assay_counts.items(), key=lambda x: -x[1])),
            "assay_by_species": {k: dict(v) for k, v in assay_by_species.items()},
            "assay_by_tissue": {k: dict(v) for k, v in assay_by_tissue.items()},
            "unique_assays": len(assay_counts),
        }

    def analyze_breed_distribution(
        self,
        species: str,
    ) -> Dict[str, Any]:
        """
        Analyze breed distribution for a species.

        Args:
            species: Species name

        Returns:
            Dictionary with breed distribution statistics
        """
        from collections import defaultdict

        species_name = normalize_species_name(species)

        breed_counts = defaultdict(int)
        breed_by_sex = defaultdict(lambda: defaultdict(int))
        breed_by_project = defaultdict(lambda: defaultdict(int))

        # Get organisms
        organisms_result = self.search_organisms(species=species_name, size=1000)

        for org in organisms_result.items:
            breed = org.breed or "Unknown"
            breed_counts[breed] += 1
            if org.sex:
                breed_by_sex[breed][org.sex] += 1
            if org.project:
                breed_by_project[breed][org.project] += 1

        return {
            "species": species_name,
            "total_organisms": organisms_result.total,
            "breed_counts": dict(sorted(breed_counts.items(), key=lambda x: -x[1])),
            "breed_by_sex": {k: dict(v) for k, v in breed_by_sex.items()},
            "breed_by_project": {k: dict(v) for k, v in breed_by_project.items()},
            "unique_breeds": len(breed_counts),
        }

    def get_species_info(
        self,
        species: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get extended information about a species.

        Args:
            species: Species name (common or scientific)

        Returns:
            Species information dictionary or None if not found
        """
        species_name = normalize_species_name(species)
        if species_name in SPECIES_INFO:
            info = SPECIES_INFO[species_name].copy()
            info["scientific_name"] = species_name
            return info
        return None

    def get_assay_info(
        self,
        assay_type: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get information about an assay type.

        Args:
            assay_type: Assay type name

        Returns:
            Assay information dictionary or None if not found
        """
        if assay_type in ASSAY_TYPES:
            return ASSAY_TYPES[assay_type].copy()
        return None

    def get_tissue_info(
        self,
        tissue: str,
    ) -> Optional[Dict[str, Any]]:
        """
        Get information about a tissue type.

        Args:
            tissue: Tissue name

        Returns:
            Tissue information dictionary or None if not found
        """
        tissue_lower = tissue.lower()
        if tissue_lower in TISSUE_TYPES:
            return TISSUE_TYPES[tissue_lower].copy()
        return None

    # =========================================================================
    # Additional Export Methods
    # =========================================================================

    def export_organisms_to_tsv(
        self,
        organisms: List[OrganismInfo],
    ) -> str:
        """
        Export organisms to TSV format.

        Args:
            organisms: List of organisms to export

        Returns:
            TSV formatted string
        """
        headers = [
            "biosample_id",
            "organism",
            "breed",
            "sex",
            "health_status",
            "project",
            "organization",
        ]
        lines = ["\t".join(headers)]

        for org in organisms:
            row = [
                org.biosample_id,
                org.organism or "",
                org.breed or "",
                org.sex or "",
                org.health_status or "",
                org.project or "",
                org.organization or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_specimens_to_tsv(
        self,
        specimens: List[SpecimenInfo],
    ) -> str:
        """
        Export specimens to TSV format.

        Args:
            specimens: List of specimens to export

        Returns:
            TSV formatted string
        """
        headers = [
            "biosample_id",
            "organism",
            "derived_from",
            "organism_part",
            "cell_type",
            "developmental_stage",
            "collection_date",
            "project",
        ]
        lines = ["\t".join(headers)]

        for sp in specimens:
            row = [
                sp.biosample_id,
                sp.organism or "",
                sp.derived_from or "",
                sp.organism_part or "",
                sp.cell_type or "",
                sp.developmental_stage or "",
                sp.collection_date or "",
                sp.project or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_experiments_to_tsv(
        self,
        experiments: List[ExperimentInfo],
    ) -> str:
        """
        Export experiments to TSV format.

        Args:
            experiments: List of experiments to export

        Returns:
            TSV formatted string
        """
        headers = [
            "accession",
            "assay_type",
            "organism",
            "tissue",
            "library_strategy",
            "instrument_platform",
            "study_accession",
        ]
        lines = ["\t".join(headers)]

        for exp in experiments:
            row = [
                exp.accession,
                exp.assay_type or "",
                exp.organism or "",
                exp.tissue or "",
                exp.library_strategy or "",
                exp.instrument_platform or "",
                exp.study_accession or "",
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
        import json

        data = result.to_dict()
        if include_items:
            data["successful_items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
            data["failed_items"] = result.failed
        return json.dumps(data, indent=2, default=str)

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
        logger.info("Closed FAANG client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_faang_client(**kwargs) -> FAANGClient:
    """Get a pre-configured FAANG client."""
    return FAANGClient(**kwargs)


def normalize_species_name(species: str) -> str:
    """
    Normalize a species name to FAANG format.

    Args:
        species: Species name (common or scientific)

    Returns:
        Scientific species name
    """
    species_lower = species.lower().strip()
    if species_lower in FAANG_SPECIES:
        return FAANG_SPECIES[species_lower]
    return species


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("FAANG Client - Quick Test")
    print("=" * 70)

    with get_faang_client() as client:
        # Test summary statistics
        print("\n1. Getting summary statistics...")
        try:
            stats = client.get_summary_statistics()
            print("   FAANG Data Portal statistics:")
            for data_type, count in stats.items():
                print(f"   - {data_type}: {count:,}")
        except FAANGError as e:
            print(f"   Error: {e}")

        # Test species counts
        print("\n2. Getting species counts (organisms)...")
        try:
            species_counts = client.get_species_counts()
            print(f"   Found {len(species_counts)} species:")
            for species, count in sorted(species_counts.items(), key=lambda x: -x[1])[:5]:
                print(f"   - {species}: {count:,}")
        except FAANGError as e:
            print(f"   Error: {e}")

        # Test organism search
        print("\n3. Searching for pig organisms...")
        try:
            result = client.search_organisms(species="Sus scrofa", size=3)
            print(f"   Found {result.total:,} organisms, showing first 3:")
            for org in result.items:
                print(
                    f"   - {org.biosample_id}: {org.breed or 'Unknown breed'}, {org.sex or 'Unknown sex'}"
                )
        except FAANGError as e:
            print(f"   Error: {e}")

        # Test specimen search
        print("\n4. Searching for chicken specimens...")
        try:
            result = client.search_specimens(species="Gallus gallus", size=3)
            print(f"   Found {result.total:,} specimens, showing first 3:")
            for sp in result.items:
                print(f"   - {sp.biosample_id}: {sp.organism_part or 'Unknown tissue'}")
        except FAANGError as e:
            print(f"   Error: {e}")

        # Test experiment search
        print("\n5. Searching for ATAC-seq experiments...")
        try:
            result = client.search_experiments(assay_type="ATAC-seq", size=3)
            print(f"   Found {result.total:,} experiments, showing first 3:")
            for exp in result.items:
                print(
                    f"   - {exp.accession}: {exp.organism or 'Unknown species'}, {exp.tissue or 'Unknown tissue'}"
                )
        except FAANGError as e:
            print(f"   Error: {e}")

        # Test assay type counts
        print("\n6. Getting experiment counts by assay type...")
        try:
            assay_counts = client.get_experiment_counts_by_assay()
            print(f"   Found {len(assay_counts)} assay types, top 5:")
            for assay, count in sorted(assay_counts.items(), key=lambda x: -x[1])[:5]:
                print(f"   - {assay}: {count:,}")
        except FAANGError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
