"""
UniProt REST API Client for protein database queries.

This module provides a working client for querying the UniProt protein
database through the REST API.

Supported features:
- Search for proteins by gene name, organism, or keyword
- Get protein information (function, GO terms, pathways)
- Get protein sequences in FASTA format
- Search by taxonomy (plants, specific species)
- Filter by reviewed (Swiss-Prot) or unreviewed (TrEMBL) status

API Documentation: https://www.uniprot.org/help/api
REST Tutorial: https://www.uniprot.org/help/uniprot_rest_tutorial

Features:
- Rate limiting (configurable, default 10 req/sec)
- Response caching with configurable TTL
- Automatic retries with exponential backoff
- Proper JSON parsing of UniProt responses
- Focus on plant proteins (Viridiplantae taxonomy)

Common Plant Taxonomy IDs:
- Viridiplantae (all plants): 33090
- Glycine max (soybean): 3847
- Zea mays (maize): 4577
- Oryza sativa (rice): 4530
- Arabidopsis thaliana: 3702
- Triticum aestivum (wheat): 4565
- Solanum lycopersicum (tomato): 4081
- Solanum tuberosum (potato): 4113
"""

import hashlib
import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union
from urllib.parse import urlencode

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Constants
# =============================================================================

UNIPROT_BASE_URL = "https://rest.uniprot.org"

# Common plant taxonomy IDs
TAXONOMY_IDS = {
    "viridiplantae": 33090,  # All plants
    "plants": 33090,
    "soybean": 3847,
    "glycine_max": 3847,
    "maize": 4577,
    "corn": 4577,
    "zea_mays": 4577,
    "rice": 4530,
    "oryza_sativa": 4530,
    "arabidopsis": 3702,
    "arabidopsis_thaliana": 3702,
    "wheat": 4565,
    "triticum_aestivum": 4565,
    "tomato": 4081,
    "solanum_lycopersicum": 4081,
    "potato": 4113,
    "solanum_tuberosum": 4113,
    "barley": 4513,
    "hordeum_vulgare": 4513,
    "sorghum": 4558,
    "sorghum_bicolor": 4558,
    "medicago": 3879,
    "medicago_truncatula": 3879,
    "brachypodium": 15368,
    "brachypodium_distachyon": 15368,
}

# Default fields to return in search results
DEFAULT_FIELDS = [
    "accession",
    "id",
    "protein_name",
    "gene_names",
    "organism_name",
    "organism_id",
    "length",
    "reviewed",
]

# Extended fields for detailed queries
EXTENDED_FIELDS = DEFAULT_FIELDS + [
    "cc_function",
    "go_id",
    "go_p",
    "go_c",
    "go_f",
    "xref_reactome",
    "xref_kegg",
    "keyword",
    "feature_count",
    "cc_pathway",
    "cc_subcellular_location",
]


# =============================================================================
# Plant Protein Domain-Specific Data
# =============================================================================

# UniProt keywords relevant to plant biology
PLANT_UNIPROT_KEYWORDS = {
    # Stress response
    "Stress response": {"category": "biological_process", "description": "General stress response"},
    "Drought response": {
        "category": "biological_process",
        "description": "Response to water deficit",
    },
    "Heat shock": {
        "category": "biological_process",
        "description": "Response to elevated temperature",
    },
    "Cold shock": {"category": "biological_process", "description": "Response to low temperature"},
    "Salt stress": {"category": "biological_process", "description": "Response to high salinity"},
    "Oxidative stress": {"category": "biological_process", "description": "Response to ROS"},
    # Photosynthesis
    "Photosynthesis": {
        "category": "biological_process",
        "description": "Light-dependent reactions",
    },
    "Calvin cycle": {"category": "biological_process", "description": "Carbon fixation"},
    "Chlorophyll biosynthesis": {
        "category": "biological_process",
        "description": "Pigment synthesis",
    },
    "Carotenoid biosynthesis": {
        "category": "biological_process",
        "description": "Accessory pigment synthesis",
    },
    # Development
    "Seed germination": {"category": "biological_process", "description": "Germination process"},
    "Flowering": {"category": "biological_process", "description": "Floral transition"},
    "Fruit ripening": {"category": "biological_process", "description": "Ripening process"},
    "Senescence": {"category": "biological_process", "description": "Programmed cell death"},
    # Defense
    "Plant defense": {"category": "biological_process", "description": "Defense response"},
    "Disease resistance": {"category": "biological_process", "description": "Pathogen resistance"},
    "Hypersensitive response": {"category": "biological_process", "description": "HR cell death"},
    "Systemic acquired resistance": {"category": "biological_process", "description": "SAR"},
    # Hormones
    "Auxin biosynthesis": {"category": "biological_process", "description": "Auxin synthesis"},
    "Gibberellin biosynthesis": {"category": "biological_process", "description": "GA synthesis"},
    "Ethylene biosynthesis": {
        "category": "biological_process",
        "description": "Ethylene synthesis",
    },
    "Abscisic acid biosynthesis": {
        "category": "biological_process",
        "description": "ABA synthesis",
    },
    "Jasmonic acid biosynthesis": {"category": "biological_process", "description": "JA synthesis"},
    # Localization
    "Chloroplast": {"category": "cellular_component", "description": "Located in chloroplast"},
    "Mitochondrion": {"category": "cellular_component", "description": "Located in mitochondrion"},
    "Nucleus": {"category": "cellular_component", "description": "Located in nucleus"},
    "Cell wall": {"category": "cellular_component", "description": "Located in cell wall"},
    "Vacuole": {"category": "cellular_component", "description": "Located in vacuole"},
    "Plasma membrane": {
        "category": "cellular_component",
        "description": "Located in plasma membrane",
    },
}

# Important plant protein families
PLANT_PROTEIN_FAMILIES = {
    # Transcription factors
    "MYB": {
        "type": "transcription_factor",
        "description": "MYB transcription factor family",
        "domains": ["Myb_DNA-binding"],
    },
    "bHLH": {
        "type": "transcription_factor",
        "description": "Basic helix-loop-helix family",
        "domains": ["HLH"],
    },
    "WRKY": {
        "type": "transcription_factor",
        "description": "WRKY transcription factor family",
        "domains": ["WRKY"],
    },
    "NAC": {"type": "transcription_factor", "description": "NAC domain family", "domains": ["NAM"]},
    "AP2/ERF": {
        "type": "transcription_factor",
        "description": "AP2/ERF family",
        "domains": ["AP2"],
    },
    "bZIP": {
        "type": "transcription_factor",
        "description": "Basic leucine zipper family",
        "domains": ["bZIP_1", "bZIP_2"],
    },
    "MADS-box": {
        "type": "transcription_factor",
        "description": "MADS-box family",
        "domains": ["SRF-TF", "K-box"],
    },
    "HD-Zip": {
        "type": "transcription_factor",
        "description": "Homeodomain-leucine zipper",
        "domains": ["Homeobox", "Leucine zipper"],
    },
    "TCP": {"type": "transcription_factor", "description": "TCP family", "domains": ["TCP"]},
    "GRAS": {"type": "transcription_factor", "description": "GRAS family", "domains": ["GRAS"]},
    # Kinases
    "RLK": {"type": "kinase", "description": "Receptor-like kinase", "domains": ["Pkinase", "LRR"]},
    "MAPK": {
        "type": "kinase",
        "description": "Mitogen-activated protein kinase",
        "domains": ["Pkinase"],
    },
    "CDPK": {
        "type": "kinase",
        "description": "Calcium-dependent protein kinase",
        "domains": ["Pkinase", "EF-hand"],
    },
    "SnRK": {"type": "kinase", "description": "SNF1-related kinase", "domains": ["Pkinase", "KA1"]},
    # Resistance
    "NBS-LRR": {
        "type": "resistance",
        "description": "NBS-LRR resistance proteins",
        "domains": ["NB-ARC", "LRR"],
    },
    "TIR-NBS-LRR": {
        "type": "resistance",
        "description": "TIR-NBS-LRR proteins",
        "domains": ["TIR", "NB-ARC", "LRR"],
    },
    "CC-NBS-LRR": {
        "type": "resistance",
        "description": "CC-NBS-LRR proteins",
        "domains": ["Rx_N", "NB-ARC", "LRR"],
    },
    # Stress proteins
    "HSP70": {
        "type": "chaperone",
        "description": "Heat shock protein 70 family",
        "domains": ["HSP70"],
    },
    "HSP90": {
        "type": "chaperone",
        "description": "Heat shock protein 90 family",
        "domains": ["HATPase_c", "HSP90"],
    },
    "LEA": {
        "type": "stress",
        "description": "Late embryogenesis abundant proteins",
        "domains": ["LEA"],
    },
    "Dehydrin": {"type": "stress", "description": "Dehydrin family", "domains": ["Dehydrin"]},
    # Transporters
    "ABC": {
        "type": "transporter",
        "description": "ABC transporter family",
        "domains": ["ABC_tran", "ABC_membrane"],
    },
    "MFS": {
        "type": "transporter",
        "description": "Major facilitator superfamily",
        "domains": ["MFS_1"],
    },
    "MATE": {
        "type": "transporter",
        "description": "MATE family efflux transporter",
        "domains": ["MatE"],
    },
    "NRT": {
        "type": "transporter",
        "description": "Nitrate transporter",
        "domains": ["MFS_1", "NNP"],
    },
    # Enzymes
    "P450": {"type": "enzyme", "description": "Cytochrome P450 family", "domains": ["p450"]},
    "GT": {
        "type": "enzyme",
        "description": "Glycosyltransferase family",
        "domains": ["Glycos_transf"],
    },
    "GST": {
        "type": "enzyme",
        "description": "Glutathione S-transferase",
        "domains": ["GST_N", "GST_C"],
    },
    "POD": {"type": "enzyme", "description": "Peroxidase family", "domains": ["Peroxidase"]},
}

# Important GO terms for plant biology
PLANT_GO_TERMS = {
    # Biological processes
    "GO:0006950": {"name": "response to stress", "namespace": "biological_process"},
    "GO:0009628": {"name": "response to abiotic stimulus", "namespace": "biological_process"},
    "GO:0009607": {"name": "response to biotic stimulus", "namespace": "biological_process"},
    "GO:0015979": {"name": "photosynthesis", "namespace": "biological_process"},
    "GO:0009058": {"name": "biosynthetic process", "namespace": "biological_process"},
    "GO:0009791": {"name": "post-embryonic development", "namespace": "biological_process"},
    "GO:0009909": {"name": "regulation of flower development", "namespace": "biological_process"},
    "GO:0009733": {"name": "response to auxin", "namespace": "biological_process"},
    "GO:0009737": {"name": "response to abscisic acid", "namespace": "biological_process"},
    "GO:0009753": {"name": "response to jasmonic acid", "namespace": "biological_process"},
    "GO:0009723": {"name": "response to ethylene", "namespace": "biological_process"},
    "GO:0045087": {"name": "innate immune response", "namespace": "biological_process"},
    "GO:0006952": {"name": "defense response", "namespace": "biological_process"},
    # Molecular functions
    "GO:0003700": {
        "name": "DNA-binding transcription factor activity",
        "namespace": "molecular_function",
    },
    "GO:0004672": {"name": "protein kinase activity", "namespace": "molecular_function"},
    "GO:0016491": {"name": "oxidoreductase activity", "namespace": "molecular_function"},
    "GO:0016740": {"name": "transferase activity", "namespace": "molecular_function"},
    "GO:0005215": {"name": "transporter activity", "namespace": "molecular_function"},
    # Cellular components
    "GO:0009507": {"name": "chloroplast", "namespace": "cellular_component"},
    "GO:0005739": {"name": "mitochondrion", "namespace": "cellular_component"},
    "GO:0005634": {"name": "nucleus", "namespace": "cellular_component"},
    "GO:0005886": {"name": "plasma membrane", "namespace": "cellular_component"},
    "GO:0005773": {"name": "vacuole", "namespace": "cellular_component"},
    "GO:0005618": {"name": "cell wall", "namespace": "cellular_component"},
}

# Model plant species with proteome information
MODEL_PLANT_PROTEOMES = {
    "arabidopsis": {
        "taxon_id": 3702,
        "proteome_id": "UP000006548",
        "name": "Arabidopsis thaliana",
        "genome_annotation": "TAIR10",
    },
    "rice": {
        "taxon_id": 4530,
        "proteome_id": "UP000059680",
        "name": "Oryza sativa subsp. japonica",
        "genome_annotation": "IRGSP-1.0",
    },
    "maize": {
        "taxon_id": 4577,
        "proteome_id": "UP000007305",
        "name": "Zea mays",
        "genome_annotation": "B73 RefGen_v4",
    },
    "tomato": {
        "taxon_id": 4081,
        "proteome_id": "UP000004994",
        "name": "Solanum lycopersicum",
        "genome_annotation": "SL3.0",
    },
    "soybean": {
        "taxon_id": 3847,
        "proteome_id": "UP000008827",
        "name": "Glycine max",
        "genome_annotation": "Wm82.a2.v1",
    },
    "wheat": {
        "taxon_id": 4565,
        "proteome_id": "UP000019116",
        "name": "Triticum aestivum",
        "genome_annotation": "IWGSC RefSeq v1.0",
    },
    "brachypodium": {
        "taxon_id": 15368,
        "proteome_id": "UP000008810",
        "name": "Brachypodium distachyon",
        "genome_annotation": "Bd21 v3.0",
    },
    "medicago": {
        "taxon_id": 3879,
        "proteome_id": "UP000002051",
        "name": "Medicago truncatula",
        "genome_annotation": "Mt4.0",
    },
}

# Evidence codes for GO annotations
GO_EVIDENCE_CODES = {
    "EXP": {"name": "Inferred from Experiment", "category": "experimental"},
    "IDA": {"name": "Inferred from Direct Assay", "category": "experimental"},
    "IPI": {"name": "Inferred from Physical Interaction", "category": "experimental"},
    "IMP": {"name": "Inferred from Mutant Phenotype", "category": "experimental"},
    "IGI": {"name": "Inferred from Genetic Interaction", "category": "experimental"},
    "IEP": {"name": "Inferred from Expression Pattern", "category": "experimental"},
    "HTP": {"name": "Inferred from High Throughput Experiment", "category": "experimental"},
    "HDA": {"name": "Inferred from High Throughput Direct Assay", "category": "experimental"},
    "HMP": {"name": "Inferred from High Throughput Mutant Phenotype", "category": "experimental"},
    "HGI": {
        "name": "Inferred from High Throughput Genetic Interaction",
        "category": "experimental",
    },
    "HEP": {"name": "Inferred from High Throughput Expression Pattern", "category": "experimental"},
    "ISS": {"name": "Inferred from Sequence or structural Similarity", "category": "computational"},
    "ISO": {"name": "Inferred from Sequence Orthology", "category": "computational"},
    "ISA": {"name": "Inferred from Sequence Alignment", "category": "computational"},
    "ISM": {"name": "Inferred from Sequence Model", "category": "computational"},
    "IGC": {"name": "Inferred from Genomic Context", "category": "computational"},
    "IBA": {"name": "Inferred from Biological aspect of Ancestor", "category": "computational"},
    "IBD": {"name": "Inferred from Biological aspect of Descendant", "category": "computational"},
    "IKR": {"name": "Inferred from Key Residues", "category": "computational"},
    "IRD": {"name": "Inferred from Rapid Divergence", "category": "computational"},
    "RCA": {"name": "Inferred from Reviewed Computational Analysis", "category": "computational"},
    "TAS": {"name": "Traceable Author Statement", "category": "author"},
    "NAS": {"name": "Non-traceable Author Statement", "category": "author"},
    "IC": {"name": "Inferred by Curator", "category": "curator"},
    "ND": {"name": "No biological Data available", "category": "curator"},
    "IEA": {"name": "Inferred from Electronic Annotation", "category": "automatic"},
}


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class UniProtConfig:
    """Configuration for UniProt REST API client."""

    base_url: str = UNIPROT_BASE_URL
    rate_limit: float = 10.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    default_format: str = "json"
    default_size: int = 25  # default page size


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class GOTerm:
    """Gene Ontology term associated with a protein."""

    go_id: str
    term: str
    aspect: Optional[str] = None  # P=Process, F=Function, C=Component

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term": self.term,
            "aspect": self.aspect,
        }

    @property
    def namespace(self) -> Optional[str]:
        """Return the full namespace name."""
        if self.aspect == "P":
            return "biological_process"
        elif self.aspect == "F":
            return "molecular_function"
        elif self.aspect == "C":
            return "cellular_component"
        return None


@dataclass
class PathwayInfo:
    """Pathway information from cross-references."""

    database: str  # Reactome, KEGG, etc.
    pathway_id: str
    pathway_name: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "database": self.database,
            "pathway_id": self.pathway_id,
            "pathway_name": self.pathway_name,
        }


@dataclass
class ProteinInfo:
    """Protein information from UniProt."""

    accession: str
    entry_name: Optional[str] = None
    protein_name: Optional[str] = None
    gene_names: List[str] = field(default_factory=list)
    organism_name: Optional[str] = None
    organism_id: Optional[int] = None
    length: Optional[int] = None
    reviewed: bool = False  # Swiss-Prot (True) or TrEMBL (False)
    function: Optional[str] = None
    subcellular_location: Optional[str] = None
    go_terms: List[GOTerm] = field(default_factory=list)
    pathways: List[PathwayInfo] = field(default_factory=list)
    keywords: List[str] = field(default_factory=list)
    sequence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "entry_name": self.entry_name,
            "protein_name": self.protein_name,
            "gene_names": self.gene_names,
            "organism_name": self.organism_name,
            "organism_id": self.organism_id,
            "length": self.length,
            "reviewed": self.reviewed,
            "function": self.function,
            "subcellular_location": self.subcellular_location,
            "go_terms": [go.to_dict() for go in self.go_terms],
            "pathways": [p.to_dict() for p in self.pathways],
            "keywords": self.keywords,
            "sequence": self.sequence,
        }

    @property
    def primary_gene_name(self) -> Optional[str]:
        """Return the primary gene name if available."""
        return self.gene_names[0] if self.gene_names else None


@dataclass
class SearchResult:
    """Search result summary from UniProt."""

    accession: str
    entry_name: Optional[str] = None
    protein_name: Optional[str] = None
    gene_names: List[str] = field(default_factory=list)
    organism_name: Optional[str] = None
    organism_id: Optional[int] = None
    length: Optional[int] = None
    reviewed: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "entry_name": self.entry_name,
            "protein_name": self.protein_name,
            "gene_names": self.gene_names,
            "organism_name": self.organism_name,
            "organism_id": self.organism_id,
            "length": self.length,
            "reviewed": self.reviewed,
        }


@dataclass
class ProteinFeature:
    """Protein sequence feature annotation."""

    feature_type: str  # DOMAIN, BINDING, ACTIVE_SITE, PTM, etc.
    feature_id: Optional[str] = None
    description: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    original_sequence: Optional[str] = None
    variant_sequence: Optional[str] = None
    evidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_type": self.feature_type,
            "feature_id": self.feature_id,
            "description": self.description,
            "start": self.start,
            "end": self.end,
            "original_sequence": self.original_sequence,
            "variant_sequence": self.variant_sequence,
            "evidence": self.evidence,
        }


@dataclass
class CrossReference:
    """External database cross-reference."""

    database: str
    identifier: str
    properties: Dict[str, Any] = field(default_factory=dict)
    isoform_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "database": self.database,
            "identifier": self.identifier,
            "properties": self.properties,
            "isoform_id": self.isoform_id,
        }


@dataclass
class StructureInfo:
    """3D structure information."""

    database: str  # PDB, AlphaFoldDB, etc.
    structure_id: str
    method: Optional[str] = None  # X-ray, NMR, etc.
    resolution: Optional[float] = None
    chains: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "database": self.database,
            "structure_id": self.structure_id,
            "method": self.method,
            "resolution": self.resolution,
            "chains": self.chains,
            "start": self.start,
            "end": self.end,
        }


@dataclass
class DiseaseAssociation:
    """Disease association information."""

    disease_id: Optional[str] = None
    disease_name: Optional[str] = None
    description: Optional[str] = None
    evidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "disease_id": self.disease_id,
            "disease_name": self.disease_name,
            "description": self.description,
            "evidence": self.evidence,
        }


@dataclass
class ProteinVariant:
    """Protein sequence variant."""

    variant_id: Optional[str] = None
    position: Optional[int] = None
    original: Optional[str] = None
    variation: Optional[str] = None
    description: Optional[str] = None
    clinical_significance: Optional[str] = None
    dbsnp_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "position": self.position,
            "original": self.original,
            "variation": self.variation,
            "description": self.description,
            "clinical_significance": self.clinical_significance,
            "dbsnp_id": self.dbsnp_id,
        }


@dataclass
class PublicationRef:
    """Publication reference."""

    pubmed_id: Optional[str] = None
    doi: Optional[str] = None
    title: Optional[str] = None
    authors: List[str] = field(default_factory=list)
    journal: Optional[str] = None
    year: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pubmed_id": self.pubmed_id,
            "doi": self.doi,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
        }


@dataclass
class IsoformInfo:
    """Protein isoform information."""

    isoform_id: str
    name: Optional[str] = None
    sequence_status: Optional[str] = None
    is_canonical: bool = False
    note: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "isoform_id": self.isoform_id,
            "name": self.name,
            "sequence_status": self.sequence_status,
            "is_canonical": self.is_canonical,
            "note": self.note,
        }


@dataclass
class TaxonomyInfo:
    """Taxonomy information."""

    taxon_id: int
    scientific_name: str
    common_name: Optional[str] = None
    lineage: List[str] = field(default_factory=list)
    rank: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "taxon_id": self.taxon_id,
            "scientific_name": self.scientific_name,
            "common_name": self.common_name,
            "lineage": self.lineage,
            "rank": self.rank,
        }


@dataclass
class ProteomeInfo:
    """Proteome information."""

    proteome_id: str
    organism_name: str
    taxonomy_id: int
    protein_count: Optional[int] = None
    is_reference: bool = False
    description: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "proteome_id": self.proteome_id,
            "organism_name": self.organism_name,
            "taxonomy_id": self.taxonomy_id,
            "protein_count": self.protein_count,
            "is_reference": self.is_reference,
            "description": self.description,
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
class ProteinFamilyAnalysis:
    """Analysis of protein family membership."""

    accession: str
    protein_name: Optional[str] = None
    families: List[str] = field(default_factory=list)
    domains: List[Dict[str, Any]] = field(default_factory=list)
    family_type: Optional[str] = None  # transcription_factor, kinase, etc.
    interpro_matches: List[str] = field(default_factory=list)
    pfam_matches: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "protein_name": self.protein_name,
            "families": self.families,
            "domains": self.domains,
            "family_type": self.family_type,
            "interpro_matches": self.interpro_matches,
            "pfam_matches": self.pfam_matches,
        }


@dataclass
class FunctionalEnrichment:
    """Functional enrichment analysis results."""

    term_id: str
    term_name: str
    namespace: str  # GO, KEGG, Reactome
    count: int = 0
    percentage: float = 0.0
    proteins: List[str] = field(default_factory=list)
    p_value: Optional[float] = None
    fold_enrichment: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "term_id": self.term_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "count": self.count,
            "percentage": self.percentage,
            "proteins": self.proteins,
            "p_value": self.p_value,
            "fold_enrichment": self.fold_enrichment,
        }


@dataclass
class OrthologGroup:
    """Ortholog group across species."""

    reference_accession: str
    reference_organism: Optional[str] = None
    orthologs: List[Dict[str, Any]] = field(default_factory=list)
    species_count: int = 0
    conservation_score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "reference_accession": self.reference_accession,
            "reference_organism": self.reference_organism,
            "orthologs": self.orthologs,
            "species_count": self.species_count,
            "conservation_score": self.conservation_score,
        }


@dataclass
class ProteinComparison:
    """Comparison between two proteins."""

    protein1_accession: str
    protein2_accession: str
    protein1_name: Optional[str] = None
    protein2_name: Optional[str] = None
    same_organism: bool = False
    length_difference: int = 0
    shared_go_terms: List[str] = field(default_factory=list)
    shared_keywords: List[str] = field(default_factory=list)
    shared_pathways: List[str] = field(default_factory=list)
    shared_domains: List[str] = field(default_factory=list)
    sequence_identity: Optional[float] = None
    jaccard_similarity: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "protein1_accession": self.protein1_accession,
            "protein2_accession": self.protein2_accession,
            "protein1_name": self.protein1_name,
            "protein2_name": self.protein2_name,
            "same_organism": self.same_organism,
            "length_difference": self.length_difference,
            "shared_go_terms": self.shared_go_terms,
            "shared_keywords": self.shared_keywords,
            "shared_pathways": self.shared_pathways,
            "shared_domains": self.shared_domains,
            "sequence_identity": self.sequence_identity,
            "jaccard_similarity": self.jaccard_similarity,
        }


@dataclass
class SubcellularProfile:
    """Subcellular localization profile."""

    accession: str
    protein_name: Optional[str] = None
    primary_location: Optional[str] = None
    all_locations: List[str] = field(default_factory=list)
    go_cc_terms: List[Dict[str, Any]] = field(default_factory=list)
    signal_peptide: Optional[Dict[str, Any]] = None
    transit_peptide: Optional[Dict[str, Any]] = None
    transmembrane_regions: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "accession": self.accession,
            "protein_name": self.protein_name,
            "primary_location": self.primary_location,
            "all_locations": self.all_locations,
            "go_cc_terms": self.go_cc_terms,
            "signal_peptide": self.signal_peptide,
            "transit_peptide": self.transit_peptide,
            "transmembrane_regions": self.transmembrane_regions,
        }


# =============================================================================
# Exceptions
# =============================================================================


class UniProtError(Exception):
    """Base exception for UniProt client errors."""

    pass


class UniProtConnectionError(UniProtError):
    """Connection error to UniProt servers."""

    pass


class UniProtQueryError(UniProtError):
    """Query execution error."""

    pass


class UniProtRateLimitError(UniProtError):
    """Rate limit exceeded."""

    pass


class UniProtNotFoundError(UniProtError):
    """Resource not found."""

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

    def remove_expired(self):
        """Remove expired entries from cache."""
        with self.lock:
            now = datetime.now()
            expired_keys = [
                k for k, (_, ts) in self.cache.items() if now - ts >= timedelta(seconds=self.ttl)
            ]
            for k in expired_keys:
                del self.cache[k]

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


# =============================================================================
# UniProt REST API Client
# =============================================================================


class UniProtClient:
    """
    UniProt REST API client.

    Provides access to the UniProt protein database for searching proteins,
    retrieving protein information, GO terms, pathways, and sequences.

    Features:
    - Rate limiting (configurable)
    - Response caching with TTL
    - Automatic retries with exponential backoff
    - Focus on plant proteins with taxonomy filtering

    Example usage:
        # Basic usage
        client = UniProtClient()

        # Search for stress-response proteins in soybean
        results = client.search_proteins(
            query="stress response",
            organism="soybean",
            reviewed=True,
            limit=10
        )

        # Get detailed protein information
        protein = client.get_protein("P0DKK8")

        # Get protein sequence
        sequence = client.get_sequence("P0DKK8")

        # Get GO terms
        go_terms = client.get_go_terms("P0DKK8")
    """

    def __init__(
        self,
        config: Optional[UniProtConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize UniProt REST API client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or UniProtConfig()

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
                "User-Agent": "AgBioData-MCP-UniProtClient/1.0",
                "Accept": "application/json",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized UniProt client (rate limit: {self.config.rate_limit} req/sec)")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        accept: str = "application/json",
    ) -> Union[Dict[str, Any], str]:
        """
        Make an HTTP request to the UniProt REST API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method
            accept: Accept header value

        Returns:
            Parsed JSON response or raw text

        Raises:
            UniProtConnectionError: On connection failure
            UniProtQueryError: On query error
            UniProtNotFoundError: When resource not found
            UniProtRateLimitError: When rate limited
        """
        url = f"{self.config.base_url}/{endpoint}"

        # Check cache for GET requests with JSON response
        cache_key = None
        if self.cache and method == "GET" and accept == "application/json":
            cache_key = self.cache.make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            headers = {"Accept": accept}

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
                    data=params,
                    headers=headers,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise UniProtNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise UniProtRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                error_msg = response.text[:500] if response.text else "Bad request"
                raise UniProtQueryError(f"Bad request: {error_msg}")

            response.raise_for_status()

            # Parse response based on content type
            if accept == "application/json":
                result = response.json()
            else:
                result = response.text

            # Cache successful JSON responses
            if self.cache and cache_key and accept == "application/json":
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise UniProtConnectionError(f"Failed to connect to UniProt: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise UniProtConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise UniProtQueryError(f"HTTP error: {e}")
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise UniProtQueryError(f"Invalid JSON response: {e}")

    def _build_query(
        self,
        query: Optional[str] = None,
        gene_name: Optional[str] = None,
        organism: Optional[str] = None,
        taxonomy_id: Optional[int] = None,
        keyword: Optional[str] = None,
        go_term: Optional[str] = None,
        reviewed: Optional[bool] = None,
        plants_only: bool = False,
    ) -> str:
        """
        Build a UniProt query string.

        Args:
            query: Free text query
            gene_name: Gene name filter
            organism: Organism name (will be mapped to taxonomy ID)
            taxonomy_id: Specific taxonomy ID
            keyword: UniProt keyword filter
            go_term: GO term filter
            reviewed: Filter by Swiss-Prot (True) or TrEMBL (False)
            plants_only: Filter to Viridiplantae

        Returns:
            Query string for UniProt API
        """
        parts = []

        if query:
            parts.append(f"({query})")

        if gene_name:
            # Use wildcard for partial matching on gene names
            parts.append(f"(gene:{gene_name}*)")

        # Handle organism/taxonomy
        if taxonomy_id:
            parts.append(f"(taxonomy_id:{taxonomy_id})")
        elif organism:
            # Try to map organism name to taxonomy ID
            organism_lower = organism.lower().replace(" ", "_")
            if organism_lower in TAXONOMY_IDS:
                parts.append(f"(taxonomy_id:{TAXONOMY_IDS[organism_lower]})")
            else:
                # Use organism name directly
                parts.append(f"(organism_name:{organism})")
        elif plants_only:
            parts.append(f"(taxonomy_id:{TAXONOMY_IDS['viridiplantae']})")

        if keyword:
            parts.append(f"(keyword:{keyword})")

        if go_term:
            parts.append(f"(go:{go_term})")

        if reviewed is not None:
            parts.append(f"(reviewed:{str(reviewed).lower()})")

        return " AND ".join(parts) if parts else "*"

    def _parse_protein_result(self, data: Dict[str, Any]) -> ProteinInfo:
        """Parse a protein entry from UniProt JSON response."""
        # Extract primary accession
        accession = data.get("primaryAccession", "")

        # Extract entry name (UniProt ID)
        entry_name = data.get("uniProtkbId", "")

        # Extract protein name
        protein_name = None
        protein_desc = data.get("proteinDescription", {})
        rec_name = protein_desc.get("recommendedName", {})
        if rec_name:
            full_name = rec_name.get("fullName", {})
            protein_name = full_name.get("value") if isinstance(full_name, dict) else full_name
        if not protein_name:
            sub_names = protein_desc.get("submissionNames", [])
            if sub_names:
                full_name = sub_names[0].get("fullName", {})
                protein_name = full_name.get("value") if isinstance(full_name, dict) else full_name

        # Extract gene names
        gene_names = []
        genes = data.get("genes", [])
        for gene in genes:
            gene_name = gene.get("geneName", {})
            if gene_name:
                name = gene_name.get("value")
                if name:
                    gene_names.append(name)
            # Also get synonyms
            synonyms = gene.get("synonyms", [])
            for syn in synonyms:
                name = syn.get("value")
                if name:
                    gene_names.append(name)

        # Extract organism
        organism = data.get("organism", {})
        organism_name = organism.get("scientificName", "")
        organism_id = organism.get("taxonId")

        # Extract length
        sequence_data = data.get("sequence", {})
        length = sequence_data.get("length")

        # Extract reviewed status
        entry_type = data.get("entryType", "")
        reviewed = "Swiss-Prot" in entry_type

        # Extract function (from comments)
        function = None
        subcellular_location = None
        comments = data.get("comments", [])
        for comment in comments:
            comment_type = comment.get("commentType", "")
            if comment_type == "FUNCTION":
                texts = comment.get("texts", [])
                if texts:
                    function = texts[0].get("value", "")
            elif comment_type == "SUBCELLULAR LOCATION":
                locs = comment.get("subcellularLocations", [])
                if locs:
                    loc = locs[0].get("location", {})
                    subcellular_location = loc.get("value", "")

        # Extract GO terms
        go_terms = []
        xrefs = data.get("uniProtKBCrossReferences", [])
        for xref in xrefs:
            if xref.get("database") == "GO":
                go_id = xref.get("id", "")
                properties = xref.get("properties", [])
                term = ""
                aspect = None
                for prop in properties:
                    if prop.get("key") == "GoTerm":
                        value = prop.get("value", "")
                        if ":" in value:
                            aspect, term = value.split(":", 1)
                            aspect = aspect.strip()
                            term = term.strip()
                        else:
                            term = value
                    elif prop.get("key") == "GoEvidenceType":
                        pass  # Could extract evidence code

                if go_id:
                    go_terms.append(
                        GOTerm(
                            go_id=go_id,
                            term=term,
                            aspect=aspect,
                        )
                    )

        # Extract pathways (Reactome, KEGG)
        pathways = []
        for xref in xrefs:
            db = xref.get("database", "")
            if db in ["Reactome", "KEGG"]:
                pathway_id = xref.get("id", "")
                properties = xref.get("properties", [])
                pathway_name = None
                for prop in properties:
                    if prop.get("key") == "PathwayName":
                        pathway_name = prop.get("value")

                if pathway_id:
                    pathways.append(
                        PathwayInfo(
                            database=db,
                            pathway_id=pathway_id,
                            pathway_name=pathway_name,
                        )
                    )

        # Extract keywords
        keywords = []
        kw_list = data.get("keywords", [])
        for kw in kw_list:
            name = kw.get("name")
            if name:
                keywords.append(name)

        # Extract sequence
        sequence = sequence_data.get("value")

        return ProteinInfo(
            accession=accession,
            entry_name=entry_name,
            protein_name=protein_name,
            gene_names=gene_names,
            organism_name=organism_name,
            organism_id=organism_id,
            length=length,
            reviewed=reviewed,
            function=function,
            subcellular_location=subcellular_location,
            go_terms=go_terms,
            pathways=pathways,
            keywords=keywords,
            sequence=sequence,
        )

    def _parse_search_result(self, data: Dict[str, Any]) -> SearchResult:
        """Parse a search result entry from UniProt JSON response."""
        # Extract primary accession
        accession = data.get("primaryAccession", "")

        # Extract entry name
        entry_name = data.get("uniProtkbId", "")

        # Extract protein name
        protein_name = None
        protein_desc = data.get("proteinDescription", {})
        rec_name = protein_desc.get("recommendedName", {})
        if rec_name:
            full_name = rec_name.get("fullName", {})
            protein_name = full_name.get("value") if isinstance(full_name, dict) else full_name
        if not protein_name:
            sub_names = protein_desc.get("submissionNames", [])
            if sub_names:
                full_name = sub_names[0].get("fullName", {})
                protein_name = full_name.get("value") if isinstance(full_name, dict) else full_name

        # Extract gene names
        gene_names = []
        genes = data.get("genes", [])
        for gene in genes:
            gene_name = gene.get("geneName", {})
            if gene_name:
                name = gene_name.get("value")
                if name:
                    gene_names.append(name)

        # Extract organism
        organism = data.get("organism", {})
        organism_name = organism.get("scientificName", "")
        organism_id = organism.get("taxonId")

        # Extract length
        sequence_data = data.get("sequence", {})
        length = sequence_data.get("length")

        # Extract reviewed status
        entry_type = data.get("entryType", "")
        reviewed = "Swiss-Prot" in entry_type

        return SearchResult(
            accession=accession,
            entry_name=entry_name,
            protein_name=protein_name,
            gene_names=gene_names,
            organism_name=organism_name,
            organism_id=organism_id,
            length=length,
            reviewed=reviewed,
        )

    # =========================================================================
    # Search Methods
    # =========================================================================

    def search_proteins(
        self,
        query: Optional[str] = None,
        gene_name: Optional[str] = None,
        organism: Optional[str] = None,
        taxonomy_id: Optional[int] = None,
        keyword: Optional[str] = None,
        go_term: Optional[str] = None,
        reviewed: Optional[bool] = None,
        plants_only: bool = False,
        limit: int = 25,
        offset: int = 0,
        fields: Optional[List[str]] = None,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for proteins in UniProt.

        Args:
            query: Free text search query
            gene_name: Filter by gene name
            organism: Filter by organism name (e.g., "soybean", "Glycine max")
            taxonomy_id: Filter by taxonomy ID
            keyword: Filter by UniProt keyword
            go_term: Filter by GO term
            reviewed: Filter by Swiss-Prot (True) or TrEMBL (False)
            plants_only: Filter to plant proteins only (Viridiplantae)
            limit: Maximum number of results
            offset: Starting offset for pagination
            fields: Fields to return (uses defaults if not specified)

        Returns:
            Tuple of (list of SearchResult objects, total count)

        Example:
            # Search for stress-response proteins in soybean
            results, total = client.search_proteins(
                query="stress response",
                organism="soybean",
                reviewed=True,
                limit=10
            )
        """
        query_str = self._build_query(
            query=query,
            gene_name=gene_name,
            organism=organism,
            taxonomy_id=taxonomy_id,
            keyword=keyword,
            go_term=go_term,
            reviewed=reviewed,
            plants_only=plants_only,
        )

        logger.debug(f"Searching UniProt with query: {query_str}")

        params = {
            "query": query_str,
            "format": "json",
            "size": limit,
        }

        # Add fields if specified
        if fields:
            params["fields"] = ",".join(fields)

        # Handle pagination via cursor (UniProt uses cursor-based pagination)
        # For simplicity, we use size and handle offset via streaming

        result = self._make_request("uniprotkb/search", params=params)

        results = []
        for entry in result.get("results", []):
            results.append(self._parse_search_result(entry))

        # Get total count from headers or estimate
        # UniProt returns total in the response for search
        total = len(results)  # Approximate for now

        return results, total

    def search_by_gene(
        self,
        gene_name: str,
        organism: Optional[str] = None,
        reviewed: Optional[bool] = None,
        plants_only: bool = False,
        limit: int = 25,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for proteins by gene name.

        Args:
            gene_name: Gene name to search for
            organism: Filter by organism
            reviewed: Filter by review status
            plants_only: Filter to plant proteins
            limit: Maximum number of results

        Returns:
            Tuple of (list of SearchResult objects, total count)
        """
        return self.search_proteins(
            gene_name=gene_name,
            organism=organism,
            reviewed=reviewed,
            plants_only=plants_only,
            limit=limit,
        )

    def search_by_keyword(
        self,
        keyword: str,
        organism: Optional[str] = None,
        reviewed: Optional[bool] = None,
        plants_only: bool = False,
        limit: int = 25,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for proteins by UniProt keyword.

        Args:
            keyword: UniProt keyword (e.g., "Stress response", "Drought")
            organism: Filter by organism
            reviewed: Filter by review status
            plants_only: Filter to plant proteins
            limit: Maximum number of results

        Returns:
            Tuple of (list of SearchResult objects, total count)
        """
        return self.search_proteins(
            keyword=keyword,
            organism=organism,
            reviewed=reviewed,
            plants_only=plants_only,
            limit=limit,
        )

    def search_by_taxonomy(
        self,
        taxonomy_id: int,
        query: Optional[str] = None,
        reviewed: Optional[bool] = None,
        limit: int = 25,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for proteins by taxonomy ID.

        Args:
            taxonomy_id: NCBI taxonomy ID
            query: Additional search query
            reviewed: Filter by review status
            limit: Maximum number of results

        Returns:
            Tuple of (list of SearchResult objects, total count)
        """
        return self.search_proteins(
            query=query,
            taxonomy_id=taxonomy_id,
            reviewed=reviewed,
            limit=limit,
        )

    def search_plant_proteins(
        self,
        query: Optional[str] = None,
        gene_name: Optional[str] = None,
        keyword: Optional[str] = None,
        reviewed: Optional[bool] = None,
        limit: int = 25,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for plant proteins (Viridiplantae).

        Args:
            query: Free text search query
            gene_name: Filter by gene name
            keyword: Filter by UniProt keyword
            reviewed: Filter by review status
            limit: Maximum number of results

        Returns:
            Tuple of (list of SearchResult objects, total count)
        """
        return self.search_proteins(
            query=query,
            gene_name=gene_name,
            keyword=keyword,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )

    # =========================================================================
    # Get Methods
    # =========================================================================

    def get_protein(self, accession: str) -> ProteinInfo:
        """
        Get detailed protein information by accession.

        Args:
            accession: UniProt accession number (e.g., "P0DKK8")

        Returns:
            ProteinInfo object with full details

        Raises:
            UniProtNotFoundError: If protein not found
        """
        logger.debug(f"Fetching protein: {accession}")

        result = self._make_request(f"uniprotkb/{accession}")
        return self._parse_protein_result(result)

    def get_proteins_batch(
        self,
        accessions: List[str],
    ) -> Dict[str, ProteinInfo]:
        """
        Get multiple proteins by accession (batch query).

        Args:
            accessions: List of UniProt accession numbers

        Returns:
            Dict mapping accession to ProteinInfo
        """
        if not accessions:
            return {}

        # UniProt allows searching by multiple accessions
        query = " OR ".join(f"(accession:{acc})" for acc in accessions)

        params = {
            "query": query,
            "format": "json",
            "size": len(accessions),
        }

        result = self._make_request("uniprotkb/search", params=params)

        proteins = {}
        for entry in result.get("results", []):
            protein = self._parse_protein_result(entry)
            proteins[protein.accession] = protein

        return proteins

    def get_sequence(
        self,
        accession: str,
        format: str = "fasta",
    ) -> str:
        """
        Get protein sequence.

        Args:
            accession: UniProt accession number
            format: Output format ("fasta" or "txt")

        Returns:
            Sequence in requested format
        """
        logger.debug(f"Fetching sequence for: {accession}")

        if format == "fasta":
            accept = "text/x-fasta"
        else:
            accept = "text/plain"

        return self._make_request(f"uniprotkb/{accession}.fasta", accept=accept)

    def get_go_terms(self, accession: str) -> List[GOTerm]:
        """
        Get GO terms for a protein.

        Args:
            accession: UniProt accession number

        Returns:
            List of GOTerm objects
        """
        protein = self.get_protein(accession)
        return protein.go_terms

    def get_pathways(self, accession: str) -> List[PathwayInfo]:
        """
        Get pathway information for a protein.

        Args:
            accession: UniProt accession number

        Returns:
            List of PathwayInfo objects
        """
        protein = self.get_protein(accession)
        return protein.pathways

    def get_function(self, accession: str) -> Optional[str]:
        """
        Get function annotation for a protein.

        Args:
            accession: UniProt accession number

        Returns:
            Function description or None
        """
        protein = self.get_protein(accession)
        return protein.function

    # =========================================================================
    # Feature Methods
    # =========================================================================

    def get_protein_features(
        self,
        accession: str,
        feature_types: Optional[List[str]] = None,
    ) -> List[ProteinFeature]:
        """
        Get protein sequence features (domains, binding sites, PTMs, etc.).

        Args:
            accession: UniProt accession number
            feature_types: Filter by feature types (e.g., ["DOMAIN", "BINDING"])

        Returns:
            List of ProteinFeature objects
        """
        result = self._make_request(f"uniprotkb/{accession}")

        features = []
        for feat in result.get("features", []):
            feat_type = feat.get("type", "")

            # Filter by type if specified
            if feature_types and feat_type not in feature_types:
                continue

            location = feat.get("location", {})
            start = location.get("start", {}).get("value")
            end = location.get("end", {}).get("value")

            features.append(
                ProteinFeature(
                    feature_type=feat_type,
                    feature_id=feat.get("featureId"),
                    description=feat.get("description"),
                    start=start,
                    end=end,
                    original_sequence=feat.get("alternativeSequence", {}).get("originalSequence"),
                    variant_sequence=(
                        feat.get("alternativeSequence", {}).get("alternativeSequences", [None])[0]
                        if feat.get("alternativeSequence")
                        else None
                    ),
                    evidence=(
                        feat.get("evidences", [{}])[0].get("code")
                        if feat.get("evidences")
                        else None
                    ),
                )
            )

        return features

    def get_domains(self, accession: str) -> List[ProteinFeature]:
        """
        Get protein domain annotations.

        Args:
            accession: UniProt accession number

        Returns:
            List of domain ProteinFeature objects
        """
        return self.get_protein_features(accession, ["DOMAIN", "REGION"])

    def get_binding_sites(self, accession: str) -> List[ProteinFeature]:
        """
        Get binding site annotations.

        Args:
            accession: UniProt accession number

        Returns:
            List of binding site ProteinFeature objects
        """
        return self.get_protein_features(accession, ["BINDING", "ACT_SITE"])

    def get_modifications(self, accession: str) -> List[ProteinFeature]:
        """
        Get post-translational modification annotations.

        Args:
            accession: UniProt accession number

        Returns:
            List of PTM ProteinFeature objects
        """
        return self.get_protein_features(
            accession,
            ["MOD_RES", "LIPID", "CARBOHYD", "DISULFID", "CROSSLNK", "SIGNAL", "TRANSIT", "PROPEP"],
        )

    def get_secondary_structure(self, accession: str) -> List[ProteinFeature]:
        """
        Get secondary structure annotations.

        Args:
            accession: UniProt accession number

        Returns:
            List of secondary structure ProteinFeature objects
        """
        return self.get_protein_features(accession, ["HELIX", "STRAND", "TURN"])

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def get_cross_references(
        self,
        accession: str,
        database: Optional[str] = None,
    ) -> List[CrossReference]:
        """
        Get external database cross-references.

        Args:
            accession: UniProt accession number
            database: Filter by database (e.g., "PDB", "EMBL", "GO")

        Returns:
            List of CrossReference objects
        """
        result = self._make_request(f"uniprotkb/{accession}")

        xrefs = []
        for xref in result.get("uniProtKBCrossReferences", []):
            db = xref.get("database", "")

            # Filter by database if specified
            if database and db != database:
                continue

            properties = {}
            for prop in xref.get("properties", []):
                properties[prop.get("key", "")] = prop.get("value", "")

            xrefs.append(
                CrossReference(
                    database=db,
                    identifier=xref.get("id", ""),
                    properties=properties,
                    isoform_id=xref.get("isoformId"),
                )
            )

        return xrefs

    def get_ensembl_xrefs(self, accession: str) -> List[CrossReference]:
        """
        Get Ensembl cross-references.

        Args:
            accession: UniProt accession number

        Returns:
            List of Ensembl CrossReference objects
        """
        return self.get_cross_references(accession, "Ensembl")

    def get_pdb_xrefs(self, accession: str) -> List[CrossReference]:
        """
        Get PDB cross-references.

        Args:
            accession: UniProt accession number

        Returns:
            List of PDB CrossReference objects
        """
        return self.get_cross_references(accession, "PDB")

    def get_interpro_xrefs(self, accession: str) -> List[CrossReference]:
        """
        Get InterPro cross-references.

        Args:
            accession: UniProt accession number

        Returns:
            List of InterPro CrossReference objects
        """
        return self.get_cross_references(accession, "InterPro")

    def get_pfam_xrefs(self, accession: str) -> List[CrossReference]:
        """
        Get Pfam cross-references.

        Args:
            accession: UniProt accession number

        Returns:
            List of Pfam CrossReference objects
        """
        return self.get_cross_references(accession, "Pfam")

    # =========================================================================
    # Structure Methods
    # =========================================================================

    def get_structures(self, accession: str) -> List[StructureInfo]:
        """
        Get 3D structure information.

        Args:
            accession: UniProt accession number

        Returns:
            List of StructureInfo objects
        """
        xrefs = self.get_cross_references(accession)

        structures = []
        for xref in xrefs:
            if xref.database in ["PDB", "AlphaFoldDB", "SMR"]:
                resolution = None
                method = xref.properties.get("Method")
                res_str = xref.properties.get("Resolution")
                if res_str:
                    try:
                        resolution = float(res_str.replace(" A", ""))
                    except ValueError:
                        pass

                # Parse chain info if available
                chains = xref.properties.get("Chains")
                start = None
                end = None
                if chains and "=" in chains:
                    # Format like "A=1-100"
                    try:
                        range_part = chains.split("=")[1]
                        if "-" in range_part:
                            start, end = map(int, range_part.split("-"))
                    except (ValueError, IndexError):
                        pass

                structures.append(
                    StructureInfo(
                        database=xref.database,
                        structure_id=xref.identifier,
                        method=method,
                        resolution=resolution,
                        chains=chains,
                        start=start,
                        end=end,
                    )
                )

        return structures

    def get_alphafold_structure(self, accession: str) -> Optional[StructureInfo]:
        """
        Get AlphaFold structure prediction.

        Args:
            accession: UniProt accession number

        Returns:
            StructureInfo or None
        """
        xrefs = self.get_cross_references(accession, "AlphaFoldDB")
        if xrefs:
            return StructureInfo(
                database="AlphaFoldDB",
                structure_id=xrefs[0].identifier,
                method="AlphaFold2",
            )
        return None

    # =========================================================================
    # Variant Methods
    # =========================================================================

    def get_variants(self, accession: str) -> List[ProteinVariant]:
        """
        Get natural variants and mutations.

        Args:
            accession: UniProt accession number

        Returns:
            List of ProteinVariant objects
        """
        features = self.get_protein_features(accession, ["VARIANT", "MUTAGEN"])

        variants = []
        for feat in features:
            variants.append(
                ProteinVariant(
                    variant_id=feat.feature_id,
                    position=feat.start,
                    original=feat.original_sequence,
                    variation=feat.variant_sequence,
                    description=feat.description,
                )
            )

        return variants

    def get_disease_associations(self, accession: str) -> List[DiseaseAssociation]:
        """
        Get disease associations.

        Args:
            accession: UniProt accession number

        Returns:
            List of DiseaseAssociation objects
        """
        result = self._make_request(f"uniprotkb/{accession}")

        diseases = []
        for comment in result.get("comments", []):
            if comment.get("commentType") == "DISEASE":
                disease = comment.get("disease", {})
                diseases.append(
                    DiseaseAssociation(
                        disease_id=disease.get("diseaseId"),
                        disease_name=disease.get("description"),
                        description=comment.get("note"),
                        evidence=(
                            disease.get("evidences", [{}])[0].get("code")
                            if disease.get("evidences")
                            else None
                        ),
                    )
                )

        return diseases

    # =========================================================================
    # Publication Methods
    # =========================================================================

    def get_publications(self, accession: str, limit: int = 20) -> List[PublicationRef]:
        """
        Get associated publications.

        Args:
            accession: UniProt accession number
            limit: Maximum publications to return

        Returns:
            List of PublicationRef objects
        """
        result = self._make_request(f"uniprotkb/{accession}")

        publications = []
        for ref in result.get("references", [])[:limit]:
            citation = ref.get("citation", {})

            # Get PubMed ID
            pubmed_id = None
            doi = None
            for xref in citation.get("citationCrossReferences", []):
                if xref.get("database") == "PubMed":
                    pubmed_id = xref.get("id")
                elif xref.get("database") == "DOI":
                    doi = xref.get("id")

            authors = []
            for author in citation.get("authors", []):
                authors.append(author)

            publications.append(
                PublicationRef(
                    pubmed_id=pubmed_id,
                    doi=doi,
                    title=citation.get("title"),
                    authors=authors,
                    journal=citation.get("journal"),
                    year=citation.get("publicationDate"),
                )
            )

        return publications

    # =========================================================================
    # Isoform Methods
    # =========================================================================

    def get_isoforms(self, accession: str) -> List[IsoformInfo]:
        """
        Get protein isoforms.

        Args:
            accession: UniProt accession number

        Returns:
            List of IsoformInfo objects
        """
        result = self._make_request(f"uniprotkb/{accession}")

        isoforms = []
        for comment in result.get("comments", []):
            if comment.get("commentType") == "ALTERNATIVE PRODUCTS":
                for event in comment.get("isoforms", []):
                    isoforms.append(
                        IsoformInfo(
                            isoform_id=event.get("isoformIds", [""])[0],
                            name=event.get("name", {}).get("value"),
                            sequence_status=event.get("isoformSequenceStatus"),
                            is_canonical=event.get("isoformSequenceStatus") == "Displayed",
                            note=event.get("note", {}).get("value") if event.get("note") else None,
                        )
                    )

        return isoforms

    def get_isoform_sequence(
        self,
        accession: str,
        isoform_id: str,
        format: str = "fasta",
    ) -> str:
        """
        Get specific isoform sequence.

        Args:
            accession: UniProt accession number
            isoform_id: Isoform identifier
            format: Output format

        Returns:
            Sequence in requested format
        """
        if format == "fasta":
            accept = "text/x-fasta"
        else:
            accept = "text/plain"

        return self._make_request(f"uniprotkb/{isoform_id}.fasta", accept=accept)

    # =========================================================================
    # Taxonomy Methods
    # =========================================================================

    def get_taxonomy_info(self, taxonomy_id: int) -> TaxonomyInfo:
        """
        Get taxonomy information.

        Args:
            taxonomy_id: NCBI taxonomy ID

        Returns:
            TaxonomyInfo object
        """
        result = self._make_request(f"taxonomy/{taxonomy_id}")

        return TaxonomyInfo(
            taxon_id=result.get("taxonId", taxonomy_id),
            scientific_name=result.get("scientificName", ""),
            common_name=result.get("commonName"),
            lineage=[l.get("scientificName", "") for l in result.get("lineage", [])],
            rank=result.get("rank"),
        )

    def search_taxonomy(
        self,
        query: str,
        limit: int = 10,
    ) -> List[TaxonomyInfo]:
        """
        Search for taxonomic entries.

        Args:
            query: Search query
            limit: Maximum results

        Returns:
            List of TaxonomyInfo objects
        """
        params = {
            "query": query,
            "format": "json",
            "size": limit,
        }

        result = self._make_request("taxonomy/search", params=params)

        taxa = []
        for entry in result.get("results", []):
            taxa.append(
                TaxonomyInfo(
                    taxon_id=entry.get("taxonId", 0),
                    scientific_name=entry.get("scientificName", ""),
                    common_name=entry.get("commonName"),
                    rank=entry.get("rank"),
                )
            )

        return taxa

    # =========================================================================
    # Proteome Methods
    # =========================================================================

    def get_proteome(self, proteome_id: str) -> ProteomeInfo:
        """
        Get proteome information.

        Args:
            proteome_id: UniProt proteome ID (e.g., "UP000002311")

        Returns:
            ProteomeInfo object
        """
        result = self._make_request(f"proteomes/{proteome_id}")

        return ProteomeInfo(
            proteome_id=result.get("id", proteome_id),
            organism_name=result.get("taxonomy", {}).get("scientificName", ""),
            taxonomy_id=result.get("taxonomy", {}).get("taxonId", 0),
            protein_count=result.get("proteinCount"),
            is_reference=result.get("isReferenceProteome", False),
            description=result.get("description"),
        )

    def search_proteomes(
        self,
        query: Optional[str] = None,
        taxonomy_id: Optional[int] = None,
        reference_only: bool = False,
        limit: int = 10,
    ) -> List[ProteomeInfo]:
        """
        Search for proteomes.

        Args:
            query: Search query
            taxonomy_id: Filter by taxonomy ID
            reference_only: Only return reference proteomes
            limit: Maximum results

        Returns:
            List of ProteomeInfo objects
        """
        query_parts = []
        if query:
            query_parts.append(query)
        if taxonomy_id:
            query_parts.append(f"taxonomy_id:{taxonomy_id}")
        if reference_only:
            query_parts.append("proteome_type:1")

        params = {
            "query": " AND ".join(query_parts) if query_parts else "*",
            "format": "json",
            "size": limit,
        }

        result = self._make_request("proteomes/search", params=params)

        proteomes = []
        for entry in result.get("results", []):
            proteomes.append(
                ProteomeInfo(
                    proteome_id=entry.get("id", ""),
                    organism_name=entry.get("taxonomy", {}).get("scientificName", ""),
                    taxonomy_id=entry.get("taxonomy", {}).get("taxonId", 0),
                    protein_count=entry.get("proteinCount"),
                    is_reference=entry.get("isReferenceProteome", False),
                )
            )

        return proteomes

    # =========================================================================
    # ID Mapping Methods
    # =========================================================================

    def submit_id_mapping(
        self,
        ids: List[str],
        from_db: str,
        to_db: str,
    ) -> str:
        """
        Submit ID mapping job.

        Args:
            ids: List of IDs to map
            from_db: Source database (e.g., "UniProtKB_AC-ID")
            to_db: Target database (e.g., "Ensembl_Protein")

        Returns:
            Job ID for polling
        """
        data = {
            "ids": ",".join(ids),
            "from": from_db,
            "to": to_db,
        }

        result = self._make_request(
            "idmapping/run",
            method="POST",
            params=data,
        )

        return result.get("jobId", "")

    def get_id_mapping_results(
        self,
        job_id: str,
        format: str = "json",
    ) -> Dict[str, List[str]]:
        """
        Get ID mapping results.

        Args:
            job_id: Job ID from submit_id_mapping
            format: Output format

        Returns:
            Dict mapping source ID to list of target IDs
        """
        # Check job status
        status_result = self._make_request(f"idmapping/status/{job_id}")

        if "jobStatus" in status_result and status_result["jobStatus"] != "FINISHED":
            return {"status": status_result["jobStatus"]}

        # Get results
        results_result = self._make_request(f"idmapping/results/{job_id}")

        mapping = {}
        for result in results_result.get("results", []):
            source = result.get("from", "")
            target = result.get("to", {}).get("primaryAccession", result.get("to", ""))
            if source not in mapping:
                mapping[source] = []
            mapping[source].append(target)

        return mapping

    def map_ids(
        self,
        ids: List[str],
        from_db: str = "UniProtKB_AC-ID",
        to_db: str = "Ensembl",
        poll_interval: float = 1.0,
        max_polls: int = 30,
    ) -> Dict[str, List[str]]:
        """
        Map IDs between databases (synchronous).

        Args:
            ids: List of IDs to map
            from_db: Source database
            to_db: Target database
            poll_interval: Seconds between status checks
            max_polls: Maximum status checks

        Returns:
            Dict mapping source ID to list of target IDs
        """
        job_id = self.submit_id_mapping(ids, from_db, to_db)

        for _ in range(max_polls):
            time.sleep(poll_interval)
            results = self.get_id_mapping_results(job_id)
            if "status" not in results:
                return results

        raise UniProtQueryError(f"ID mapping job {job_id} timed out")

    # =========================================================================
    # Summary Methods
    # =========================================================================

    def get_protein_summary(self, accession: str) -> Dict[str, Any]:
        """
        Get comprehensive protein summary.

        Args:
            accession: UniProt accession number

        Returns:
            Comprehensive summary dictionary
        """
        protein = self.get_protein(accession)

        summary = {
            "accession": protein.accession,
            "entry_name": protein.entry_name,
            "protein_name": protein.protein_name,
            "gene_names": protein.gene_names,
            "organism": protein.organism_name,
            "taxonomy_id": protein.organism_id,
            "length": protein.length,
            "reviewed": protein.reviewed,
            "function": protein.function,
            "subcellular_location": protein.subcellular_location,
        }

        # GO terms by namespace
        go_bp = [g for g in protein.go_terms if g.aspect == "P"]
        go_mf = [g for g in protein.go_terms if g.aspect == "F"]
        go_cc = [g for g in protein.go_terms if g.aspect == "C"]

        summary["go_biological_process"] = [g.to_dict() for g in go_bp]
        summary["go_molecular_function"] = [g.to_dict() for g in go_mf]
        summary["go_cellular_component"] = [g.to_dict() for g in go_cc]
        summary["go_count"] = len(protein.go_terms)

        # Pathways
        summary["pathways"] = [p.to_dict() for p in protein.pathways]
        summary["pathway_count"] = len(protein.pathways)

        # Keywords
        summary["keywords"] = protein.keywords

        # Features
        features = self.get_protein_features(accession)
        summary["feature_count"] = len(features)
        summary["domain_count"] = len([f for f in features if f.feature_type == "DOMAIN"])

        # Structures
        structures = self.get_structures(accession)
        summary["structure_count"] = len(structures)
        summary["has_experimental_structure"] = any(s.database == "PDB" for s in structures)
        summary["has_alphafold"] = any(s.database == "AlphaFoldDB" for s in structures)

        # Cross-references
        xrefs = self.get_cross_references(accession)
        summary["xref_databases"] = list(set(x.database for x in xrefs))
        summary["xref_count"] = len(xrefs)

        # Publications
        pubs = self.get_publications(accession, limit=5)
        summary["recent_publications"] = [p.to_dict() for p in pubs[:5]]
        summary["publication_count"] = len(pubs)

        # Isoforms
        isoforms = self.get_isoforms(accession)
        summary["isoform_count"] = len(isoforms)

        return summary

    def get_database_statistics(self) -> Dict[str, Any]:
        """
        Get UniProt database statistics.

        Returns:
            Database statistics dictionary
        """
        # Get counts for Swiss-Prot and TrEMBL
        swissprot_results, _ = self.search_proteins(reviewed=True, limit=1)
        trembl_results, _ = self.search_proteins(reviewed=False, limit=1)

        # Get plant protein counts
        plant_results, _ = self.search_proteins(plants_only=True, limit=1)

        return {
            "database": "UniProt",
            "api_version": "REST 2.0",
            "supported_plant_species": len(TAXONOMY_IDS),
            "plant_taxonomy_ids": TAXONOMY_IDS,
        }

    def compare_proteins(
        self,
        accession1: str,
        accession2: str,
    ) -> Dict[str, Any]:
        """
        Compare two proteins.

        Args:
            accession1: First protein accession
            accession2: Second protein accession

        Returns:
            Comparison results
        """
        p1 = self.get_protein(accession1)
        p2 = self.get_protein(accession2)

        # Compare GO terms
        go1_ids = {g.go_id for g in p1.go_terms}
        go2_ids = {g.go_id for g in p2.go_terms}
        shared_go = go1_ids & go2_ids

        # Compare keywords
        kw1 = set(p1.keywords)
        kw2 = set(p2.keywords)
        shared_kw = kw1 & kw2

        # Compare pathways
        pw1_ids = {p.pathway_id for p in p1.pathways}
        pw2_ids = {p.pathway_id for p in p2.pathways}
        shared_pathways = pw1_ids & pw2_ids

        return {
            "protein1": {
                "accession": p1.accession,
                "name": p1.protein_name,
                "organism": p1.organism_name,
                "length": p1.length,
            },
            "protein2": {
                "accession": p2.accession,
                "name": p2.protein_name,
                "organism": p2.organism_name,
                "length": p2.length,
            },
            "same_organism": p1.organism_id == p2.organism_id,
            "length_difference": abs((p1.length or 0) - (p2.length or 0)),
            "shared_go_terms": list(shared_go),
            "shared_go_count": len(shared_go),
            "shared_keywords": list(shared_kw),
            "shared_keyword_count": len(shared_kw),
            "shared_pathways": list(shared_pathways),
            "shared_pathway_count": len(shared_pathways),
            "jaccard_go": len(shared_go) / len(go1_ids | go2_ids) if (go1_ids | go2_ids) else 0,
        }

    # =========================================================================
    # Batch Methods
    # =========================================================================

    def batch_get_go_terms(
        self,
        accessions: List[str],
    ) -> Dict[str, List[GOTerm]]:
        """
        Get GO terms for multiple proteins.

        Args:
            accessions: List of accession numbers

        Returns:
            Dict mapping accession to GO terms
        """
        proteins = self.get_proteins_batch(accessions)
        return {acc: p.go_terms for acc, p in proteins.items()}

    def batch_get_sequences(
        self,
        accessions: List[str],
    ) -> Dict[str, str]:
        """
        Get sequences for multiple proteins.

        Args:
            accessions: List of accession numbers

        Returns:
            Dict mapping accession to sequence
        """
        sequences = {}
        for acc in accessions:
            try:
                seq = self.get_sequence(acc)
                # Parse FASTA to get just sequence
                lines = seq.strip().split("\n")
                sequences[acc] = "".join(lines[1:])
            except UniProtNotFoundError:
                sequences[acc] = None
        return sequences

    def batch_get_features(
        self,
        accessions: List[str],
        feature_types: Optional[List[str]] = None,
    ) -> Dict[str, List[ProteinFeature]]:
        """
        Get features for multiple proteins.

        Args:
            accessions: List of accession numbers
            feature_types: Optional feature type filter

        Returns:
            Dict mapping accession to features
        """
        results = {}
        for acc in accessions:
            try:
                results[acc] = self.get_protein_features(acc, feature_types)
            except UniProtNotFoundError:
                results[acc] = []
        return results

    def batch_get_proteins_detailed(
        self,
        accessions: List[str],
    ) -> BatchResult:
        """
        Get detailed information for multiple proteins with error tracking.

        Args:
            accessions: List of accession numbers

        Returns:
            BatchResult with detailed error tracking
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(accessions))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for acc in accessions:
            try:
                protein = self.get_protein(acc)
                result.successful.append(protein.to_dict())
            except UniProtNotFoundError:
                result.failed.append(
                    {"accession": acc, "error": "Protein not found", "error_type": "NotFoundError"}
                )
                errors_by_type["NotFoundError"] += 1
            except UniProtError as e:
                result.failed.append(
                    {"accession": acc, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1
            except Exception as e:
                result.failed.append(
                    {"accession": acc, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_proteins_to_fasta(
        self,
        proteins: List[ProteinInfo],
        include_description: bool = True,
    ) -> str:
        """
        Export proteins to FASTA format.

        Args:
            proteins: List of ProteinInfo objects
            include_description: Whether to include description in header

        Returns:
            FASTA formatted string
        """
        lines = []

        for protein in proteins:
            if protein.sequence:
                header = f">{protein.accession}"
                if protein.entry_name:
                    header += f"|{protein.entry_name}"
                if include_description and protein.protein_name:
                    header += f" {protein.protein_name}"
                if protein.organism_name:
                    header += f" OS={protein.organism_name}"

                lines.append(header)
                # Wrap sequence at 60 characters
                seq = protein.sequence
                for i in range(0, len(seq), 60):
                    lines.append(seq[i : i + 60])

        return "\n".join(lines)

    def export_proteins_to_tsv(
        self,
        proteins: List[ProteinInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export proteins to TSV format.

        Args:
            proteins: List of ProteinInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "accession",
                "entry_name",
                "protein_name",
                "gene_names",
                "organism_name",
                "organism_id",
                "length",
                "reviewed",
                "function",
                "subcellular_location",
                "keywords",
            ]
            lines.append("\t".join(headers))

        for protein in proteins:
            row = [
                protein.accession,
                protein.entry_name or "",
                protein.protein_name or "",
                "|".join(protein.gene_names) if protein.gene_names else "",
                protein.organism_name or "",
                str(protein.organism_id) if protein.organism_id else "",
                str(protein.length) if protein.length else "",
                "Swiss-Prot" if protein.reviewed else "TrEMBL",
                protein.function or "",
                protein.subcellular_location or "",
                "|".join(protein.keywords) if protein.keywords else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_proteins_to_json(
        self,
        proteins: List[ProteinInfo],
        include_metadata: bool = True,
    ) -> str:
        """
        Export proteins to JSON format.

        Args:
            proteins: List of ProteinInfo objects
            include_metadata: Whether to include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "proteins": [p.to_dict() for p in proteins],
        }

        if include_metadata:
            data["metadata"] = {
                "source": "UniProt",
                "export_date": datetime.now().isoformat(),
                "total_proteins": len(proteins),
                "reviewed_count": sum(1 for p in proteins if p.reviewed),
                "unreviewed_count": sum(1 for p in proteins if not p.reviewed),
                "client_version": "AgBioData-MCP-UniProtClient/1.0",
            }

        return json.dumps(data, indent=2)

    def export_go_annotations_to_gaf(
        self,
        proteins: List[ProteinInfo],
    ) -> str:
        """
        Export GO annotations to GAF (GO Annotation File) format.

        Args:
            proteins: List of ProteinInfo objects with GO terms

        Returns:
            GAF formatted string (version 2.2)
        """
        lines = []
        lines.append("!gaf-version: 2.2")
        lines.append(f"!generated-by: AgBioData-MCP-UniProtClient")
        lines.append(f"!date-generated: {datetime.now().strftime('%Y-%m-%d')}")

        for protein in proteins:
            for go in protein.go_terms:
                # GAF 2.2 columns
                db = "UniProtKB"
                db_object_id = protein.accession
                db_object_symbol = (
                    protein.gene_names[0] if protein.gene_names else protein.accession
                )
                qualifier = ""
                go_id = go.go_id
                db_ref = f"UniProtKB:{protein.accession}"
                evidence_code = "IEA"  # Default; would need actual evidence
                with_from = ""
                aspect = go.aspect or ""
                db_object_name = protein.protein_name or ""
                db_object_synonym = (
                    "|".join(protein.gene_names[1:]) if len(protein.gene_names) > 1 else ""
                )
                db_object_type = "protein"
                taxon = f"taxon:{protein.organism_id}" if protein.organism_id else ""
                date = datetime.now().strftime("%Y%m%d")
                assigned_by = "UniProtKB"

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
                        "",  # Annotation extension and gene product form ID
                    ]
                )
                lines.append(gaf_line)

        return "\n".join(lines)

    def export_features_to_gff3(
        self,
        accession: str,
        features: List[ProteinFeature],
    ) -> str:
        """
        Export protein features to GFF3 format.

        Args:
            accession: Protein accession
            features: List of ProteinFeature objects

        Returns:
            GFF3 formatted string
        """
        lines = []
        lines.append("##gff-version 3")
        lines.append(
            f"##sequence-region {accession} 1 {max(f.end or 0 for f in features) if features else 1}"
        )

        for i, feat in enumerate(features):
            if feat.start and feat.end:
                attributes = [f"ID={accession}_feature_{i+1}"]
                if feat.feature_id:
                    attributes.append(f"Name={feat.feature_id}")
                if feat.description:
                    desc_clean = feat.description.replace(";", ",").replace("=", "-")
                    attributes.append(f"description={desc_clean}")

                line = "\t".join(
                    [
                        accession,
                        "UniProtKB",
                        feat.feature_type,
                        str(feat.start),
                        str(feat.end),
                        ".",
                        ".",
                        ".",
                        ";".join(attributes),
                    ]
                )
                lines.append(line)

        return "\n".join(lines)

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_protein_family(
        self,
        accession: str,
    ) -> ProteinFamilyAnalysis:
        """
        Analyze protein family membership based on domains.

        Args:
            accession: UniProt accession number

        Returns:
            ProteinFamilyAnalysis with family information
        """
        analysis = ProteinFamilyAnalysis(accession=accession)

        try:
            protein = self.get_protein(accession)
            analysis.protein_name = protein.protein_name

            # Get domains
            domains = self.get_domains(accession)
            analysis.domains = [d.to_dict() for d in domains]

            # Get cross-references
            interpro_xrefs = self.get_interpro_xrefs(accession)
            analysis.interpro_matches = [x.identifier for x in interpro_xrefs]

            pfam_xrefs = self.get_pfam_xrefs(accession)
            analysis.pfam_matches = [x.identifier for x in pfam_xrefs]

            # Match against known plant protein families
            domain_names = {d.description for d in domains if d.description}

            for family_name, family_info in PLANT_PROTEIN_FAMILIES.items():
                family_domains = set(family_info.get("domains", []))
                # Check if any family domains match
                for domain in domains:
                    if domain.description:
                        for fam_domain in family_domains:
                            if fam_domain.lower() in domain.description.lower():
                                if family_name not in analysis.families:
                                    analysis.families.append(family_name)
                                    if not analysis.family_type:
                                        analysis.family_type = family_info.get("type")

        except UniProtError as e:
            logger.warning(f"Error analyzing protein family for {accession}: {e}")

        return analysis

    def get_subcellular_profile(
        self,
        accession: str,
    ) -> SubcellularProfile:
        """
        Get detailed subcellular localization profile.

        Args:
            accession: UniProt accession number

        Returns:
            SubcellularProfile with localization information
        """
        profile = SubcellularProfile(accession=accession)

        try:
            protein = self.get_protein(accession)
            profile.protein_name = protein.protein_name
            profile.primary_location = protein.subcellular_location

            # Get GO cellular component terms
            for go in protein.go_terms:
                if go.aspect == "C":
                    profile.go_cc_terms.append(go.to_dict())
                    if go.term and go.term not in profile.all_locations:
                        profile.all_locations.append(go.term)

            # Get signal peptide and transit peptide
            features = self.get_protein_features(accession)
            for feat in features:
                if feat.feature_type == "SIGNAL":
                    profile.signal_peptide = feat.to_dict()
                elif feat.feature_type == "TRANSIT":
                    profile.transit_peptide = feat.to_dict()
                elif feat.feature_type == "TRANSMEM":
                    profile.transmembrane_regions.append(feat.to_dict())

        except UniProtError as e:
            logger.warning(f"Error getting subcellular profile for {accession}: {e}")

        return profile

    def get_functional_enrichment(
        self,
        accessions: List[str],
        namespace: str = "GO",
    ) -> List[FunctionalEnrichment]:
        """
        Perform functional enrichment analysis on a protein set.

        Args:
            accessions: List of protein accession numbers
            namespace: Annotation namespace (GO, KEGG, Reactome)

        Returns:
            List of FunctionalEnrichment results sorted by count
        """
        # Count term occurrences
        term_counts: Dict[str, Dict[str, Any]] = defaultdict(
            lambda: {"name": "", "namespace": namespace, "count": 0, "proteins": []}
        )

        for acc in accessions:
            try:
                protein = self.get_protein(acc)

                if namespace == "GO":
                    for go in protein.go_terms:
                        term_counts[go.go_id]["name"] = go.term
                        term_counts[go.go_id]["namespace"] = go.namespace or namespace
                        term_counts[go.go_id]["count"] += 1
                        term_counts[go.go_id]["proteins"].append(acc)

                elif namespace == "KEGG" or namespace == "Reactome":
                    for pathway in protein.pathways:
                        if pathway.database == namespace:
                            term_counts[pathway.pathway_id]["name"] = pathway.pathway_name or ""
                            term_counts[pathway.pathway_id]["count"] += 1
                            term_counts[pathway.pathway_id]["proteins"].append(acc)

            except UniProtError:
                continue

        # Convert to enrichment results
        total_proteins = len(accessions)
        enrichments = []

        for term_id, data in term_counts.items():
            enrichments.append(
                FunctionalEnrichment(
                    term_id=term_id,
                    term_name=data["name"],
                    namespace=data["namespace"],
                    count=data["count"],
                    percentage=(data["count"] / total_proteins * 100) if total_proteins > 0 else 0,
                    proteins=data["proteins"],
                )
            )

        # Sort by count
        enrichments.sort(key=lambda x: x.count, reverse=True)

        return enrichments

    def find_stress_response_proteins(
        self,
        organism: Optional[str] = None,
        stress_type: Optional[str] = None,
        reviewed: bool = True,
        limit: int = 50,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for stress response proteins.

        Args:
            organism: Optional organism filter
            stress_type: Type of stress (drought, heat, salt, cold, oxidative)
            reviewed: Filter to Swiss-Prot entries
            limit: Maximum results

        Returns:
            Tuple of (results, total count)
        """
        keyword_map = {
            "drought": "Drought response",
            "heat": "Heat shock",
            "cold": "Cold shock",
            "salt": "Salt stress",
            "oxidative": "Oxidative stress",
        }

        keyword = keyword_map.get(stress_type.lower() if stress_type else "", "Stress response")

        return self.search_proteins(
            keyword=keyword,
            organism=organism,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )

    def find_transcription_factors(
        self,
        family: Optional[str] = None,
        organism: Optional[str] = None,
        reviewed: bool = True,
        limit: int = 50,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for plant transcription factors.

        Args:
            family: TF family (MYB, bHLH, WRKY, NAC, etc.)
            organism: Optional organism filter
            reviewed: Filter to Swiss-Prot entries
            limit: Maximum results

        Returns:
            Tuple of (results, total count)
        """
        if family:
            family_info = PLANT_PROTEIN_FAMILIES.get(family)
            if family_info and family_info.get("type") == "transcription_factor":
                query = f"transcription factor AND {family}"
            else:
                query = f"transcription factor {family}"
        else:
            query = "transcription factor"

        return self.search_proteins(
            query=query,
            organism=organism,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )

    def find_defense_proteins(
        self,
        organism: Optional[str] = None,
        reviewed: bool = True,
        limit: int = 50,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for plant defense/resistance proteins.

        Args:
            organism: Optional organism filter
            reviewed: Filter to Swiss-Prot entries
            limit: Maximum results

        Returns:
            Tuple of (results, total count)
        """
        return self.search_proteins(
            keyword="Plant defense",
            organism=organism,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )

    def find_photosynthesis_proteins(
        self,
        organism: Optional[str] = None,
        reviewed: bool = True,
        limit: int = 50,
    ) -> Tuple[List[SearchResult], int]:
        """
        Search for photosynthesis-related proteins.

        Args:
            organism: Optional organism filter
            reviewed: Filter to Swiss-Prot entries
            limit: Maximum results

        Returns:
            Tuple of (results, total count)
        """
        return self.search_proteins(
            keyword="Photosynthesis",
            organism=organism,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )

    def get_model_proteome_info(self, species: str) -> Optional[Dict[str, Any]]:
        """
        Get proteome information for a model plant species.

        Args:
            species: Species name (arabidopsis, rice, maize, etc.)

        Returns:
            Proteome information or None
        """
        species_lower = species.lower()
        if species_lower in MODEL_PLANT_PROTEOMES:
            info = MODEL_PLANT_PROTEOMES[species_lower].copy()
            # Try to get actual protein count
            try:
                proteome = self.get_proteome(info["proteome_id"])
                info["protein_count"] = proteome.protein_count
                info["is_reference"] = proteome.is_reference
            except UniProtError:
                pass
            return info
        return None

    def get_evidence_code_info(self, code: str) -> Optional[Dict[str, str]]:
        """
        Get information about a GO evidence code.

        Args:
            code: Evidence code (e.g., "EXP", "IDA", "IEA")

        Returns:
            Evidence code information or None
        """
        return GO_EVIDENCE_CODES.get(code)

    def get_plant_keywords(self, category: Optional[str] = None) -> Dict[str, Dict[str, str]]:
        """
        Get plant-related UniProt keywords.

        Args:
            category: Optional category filter

        Returns:
            Dictionary of keywords
        """
        if category:
            return {
                k: v for k, v in PLANT_UNIPROT_KEYWORDS.items() if v.get("category") == category
            }
        return PLANT_UNIPROT_KEYWORDS

    def get_plant_go_terms(self, namespace: Optional[str] = None) -> Dict[str, Dict[str, str]]:
        """
        Get important plant GO terms.

        Args:
            namespace: Optional namespace filter (biological_process, molecular_function, cellular_component)

        Returns:
            Dictionary of GO terms
        """
        if namespace:
            return {k: v for k, v in PLANT_GO_TERMS.items() if v.get("namespace") == namespace}
        return PLANT_GO_TERMS

    def get_protein_families(self, family_type: Optional[str] = None) -> Dict[str, Dict[str, Any]]:
        """
        Get plant protein family definitions.

        Args:
            family_type: Optional type filter (transcription_factor, kinase, etc.)

        Returns:
            Dictionary of protein families
        """
        if family_type:
            return {k: v for k, v in PLANT_PROTEIN_FAMILIES.items() if v.get("type") == family_type}
        return PLANT_PROTEIN_FAMILIES

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_taxonomy_id(self, organism: str) -> Optional[int]:
        """
        Get taxonomy ID for an organism name.

        Args:
            organism: Organism common or scientific name

        Returns:
            Taxonomy ID or None if not found
        """
        organism_lower = organism.lower().replace(" ", "_")
        return TAXONOMY_IDS.get(organism_lower)

    def list_plant_species(self) -> Dict[str, int]:
        """
        List available plant species with taxonomy IDs.

        Returns:
            Dict mapping species name to taxonomy ID
        """
        return dict(TAXONOMY_IDS)

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("UniProt client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_uniprot_client(**kwargs) -> UniProtClient:
    """
    Get a UniProt client with default configuration.

    Returns:
        Configured UniProtClient instance
    """
    return UniProtClient(**kwargs)


def search_plant_proteins(
    query: str,
    organism: Optional[str] = None,
    reviewed: bool = True,
    limit: int = 10,
) -> List[SearchResult]:
    """
    Convenience function to search for plant proteins.

    Args:
        query: Search query
        organism: Optional organism filter
        reviewed: Filter to Swiss-Prot entries
        limit: Maximum number of results

    Returns:
        List of SearchResult objects
    """
    with get_uniprot_client() as client:
        results, _ = client.search_proteins(
            query=query,
            organism=organism,
            reviewed=reviewed,
            plants_only=True,
            limit=limit,
        )
        return results


def get_protein_details(accession: str) -> ProteinInfo:
    """
    Get detailed protein information.

    Args:
        accession: UniProt accession number

    Returns:
        ProteinInfo object
    """
    with get_uniprot_client() as client:
        return client.get_protein(accession)


def get_protein_sequence_fasta(accession: str) -> str:
    """
    Get protein sequence in FASTA format.

    Args:
        accession: UniProt accession number

    Returns:
        FASTA formatted sequence
    """
    with get_uniprot_client() as client:
        return client.get_sequence(accession)


def search_stress_proteins(
    stress_type: str = "drought",
    organism: str = "arabidopsis",
    limit: int = 25,
) -> List[SearchResult]:
    """
    Search for stress response proteins.

    Args:
        stress_type: Type of stress (drought, heat, salt, cold, oxidative)
        organism: Organism name
        limit: Maximum results

    Returns:
        List of SearchResult objects
    """
    with get_uniprot_client() as client:
        results, _ = client.find_stress_response_proteins(
            organism=organism,
            stress_type=stress_type,
            limit=limit,
        )
        return results


def search_transcription_factors(
    family: str = "MYB",
    organism: str = "arabidopsis",
    limit: int = 25,
) -> List[SearchResult]:
    """
    Search for transcription factors.

    Args:
        family: TF family name
        organism: Organism name
        limit: Maximum results

    Returns:
        List of SearchResult objects
    """
    with get_uniprot_client() as client:
        results, _ = client.find_transcription_factors(
            family=family,
            organism=organism,
            limit=limit,
        )
        return results


def batch_get_proteins(accessions: List[str]) -> BatchResult:
    """
    Get multiple proteins with error tracking.

    Args:
        accessions: List of accession numbers

    Returns:
        BatchResult with proteins and errors
    """
    with get_uniprot_client() as client:
        return client.batch_get_proteins_detailed(accessions)


def analyze_protein_function(accession: str) -> Dict[str, Any]:
    """
    Get comprehensive functional analysis for a protein.

    Args:
        accession: UniProt accession number

    Returns:
        Dictionary with functional information
    """
    with get_uniprot_client() as client:
        return client.get_protein_summary(accession)


def analyze_family_membership(accession: str) -> ProteinFamilyAnalysis:
    """
    Analyze protein family membership.

    Args:
        accession: UniProt accession number

    Returns:
        ProteinFamilyAnalysis object
    """
    with get_uniprot_client() as client:
        return client.analyze_protein_family(accession)


def get_localization_profile(accession: str) -> SubcellularProfile:
    """
    Get subcellular localization profile.

    Args:
        accession: UniProt accession number

    Returns:
        SubcellularProfile object
    """
    with get_uniprot_client() as client:
        return client.get_subcellular_profile(accession)


def perform_go_enrichment(accessions: List[str]) -> List[FunctionalEnrichment]:
    """
    Perform GO enrichment analysis on a protein set.

    Args:
        accessions: List of protein accession numbers

    Returns:
        List of FunctionalEnrichment results
    """
    with get_uniprot_client() as client:
        return client.get_functional_enrichment(accessions, namespace="GO")


def export_proteins_fasta(accessions: List[str]) -> str:
    """
    Export multiple proteins to FASTA format.

    Args:
        accessions: List of accession numbers

    Returns:
        FASTA formatted string
    """
    with get_uniprot_client() as client:
        proteins_dict = client.get_proteins_batch(accessions)
        proteins = list(proteins_dict.values())
        return client.export_proteins_to_fasta(proteins)


def export_proteins_tsv(accessions: List[str]) -> str:
    """
    Export multiple proteins to TSV format.

    Args:
        accessions: List of accession numbers

    Returns:
        TSV formatted string
    """
    with get_uniprot_client() as client:
        proteins_dict = client.get_proteins_batch(accessions)
        proteins = list(proteins_dict.values())
        return client.export_proteins_to_tsv(proteins)


def get_model_species_proteome(species: str) -> Optional[Dict[str, Any]]:
    """
    Get proteome information for a model plant species.

    Args:
        species: Species name (arabidopsis, rice, maize, tomato, soybean, wheat)

    Returns:
        Proteome information or None
    """
    with get_uniprot_client() as client:
        return client.get_model_proteome_info(species)


def list_available_plant_species() -> Dict[str, int]:
    """
    List plant species with their taxonomy IDs.

    Returns:
        Dictionary of species names to taxonomy IDs
    """
    return dict(TAXONOMY_IDS)


def list_model_plant_proteomes() -> Dict[str, Dict[str, Any]]:
    """
    List model plant species with proteome information.

    Returns:
        Dictionary of species to proteome information
    """
    return dict(MODEL_PLANT_PROTEOMES)


def list_plant_protein_families() -> Dict[str, Dict[str, Any]]:
    """
    List plant protein families.

    Returns:
        Dictionary of family names to family information
    """
    return dict(PLANT_PROTEIN_FAMILIES)


def list_plant_uniprot_keywords() -> Dict[str, Dict[str, str]]:
    """
    List plant-related UniProt keywords.

    Returns:
        Dictionary of keywords
    """
    return dict(PLANT_UNIPROT_KEYWORDS)


def get_go_evidence_code(code: str) -> Optional[Dict[str, str]]:
    """
    Get information about a GO evidence code.

    Args:
        code: Evidence code

    Returns:
        Evidence code information or None
    """
    return GO_EVIDENCE_CODES.get(code)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("UniProt REST API Client - Quick Test")
    print("=" * 70)

    with get_uniprot_client() as client:
        # Test 1: Search for stress-response proteins in soybean
        print("\n1. Searching for stress response proteins in soybean...")
        results, total = client.search_proteins(
            query="stress response",
            organism="soybean",
            reviewed=True,
            limit=5,
        )
        print(f"   Found {len(results)} results:")
        for r in results:
            print(f"   - {r.accession}: {r.protein_name}")
            print(f"     Gene: {r.gene_names}, Organism: {r.organism_name}")

        # Test 2: Get detailed protein info
        if results:
            print(f"\n2. Getting details for {results[0].accession}...")
            protein = client.get_protein(results[0].accession)
            print(f"   Accession: {protein.accession}")
            print(f"   Protein name: {protein.protein_name}")
            print(f"   Gene names: {protein.gene_names}")
            print(f"   Function: {protein.function[:100] if protein.function else 'N/A'}...")
            print(f"   Length: {protein.length} aa")
            print(f"   Reviewed: {protein.reviewed}")

        # Test 3: Get GO terms
        if results:
            print(f"\n3. Getting GO terms for {results[0].accession}...")
            go_terms = client.get_go_terms(results[0].accession)
            print(f"   Found {len(go_terms)} GO terms:")
            for go in go_terms[:5]:
                print(f"   - {go.go_id}: {go.term} [{go.aspect}]")

        # Test 4: Get pathways
        if results:
            print(f"\n4. Getting pathways for {results[0].accession}...")
            pathways = client.get_pathways(results[0].accession)
            if pathways:
                print(f"   Found {len(pathways)} pathways:")
                for p in pathways[:5]:
                    print(f"   - {p.database}: {p.pathway_id} - {p.pathway_name}")
            else:
                print("   No pathway annotations found")

        # Test 5: Get sequence
        if results:
            print(f"\n5. Getting sequence for {results[0].accession}...")
            seq = client.get_sequence(results[0].accession)
            lines = seq.strip().split("\n")
            print(f"   Header: {lines[0]}")
            seq_only = "".join(lines[1:])
            print(f"   Sequence: {seq_only[:50]}... ({len(seq_only)} aa)")

        # Test 6: Search by gene name
        print("\n6. Searching by gene name 'DREB' in plants...")
        results, total = client.search_by_gene(
            gene_name="DREB",
            plants_only=True,
            reviewed=True,
            limit=5,
        )
        print(f"   Found {len(results)} results:")
        for r in results:
            print(f"   - {r.accession}: {r.gene_names} ({r.organism_name})")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
