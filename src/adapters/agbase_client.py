"""
AgBase Client for Functional Annotation of Agricultural Gene Products.

This module provides a client for interacting with AgBase (https://agbase.arizona.edu),
which provides Gene Ontology (GO) annotations and functional annotation services
for agricultural species.

AgBase Capabilities:
- GO annotations for agricultural species (livestock, poultry)
- GORetriever: Retrieve existing GO annotations for gene/protein IDs
- GOanna: BLAST-based GO annotation transfer
- Species-specific annotation databases

Supported Agricultural Species:
- Cattle (Bos taurus) - taxon 9913
- Pig (Sus scrofa) - taxon 9823
- Chicken (Gallus gallus) - taxon 9031
- Horse (Equus caballus) - taxon 9796
- Sheep (Ovis aries) - taxon 9940
- Goat (Capra hircus) - taxon 9925
- Turkey (Meleagris gallopavo) - taxon 9103
- Dog (Canis familiaris) - taxon 9615
- Cat (Felis catus) - taxon 9685

Note: AgBase primarily uses web-based CGI interfaces rather than REST APIs.
This client provides a Pythonic interface to AgBase functionality through
HTTP requests and local data processing.

References:
- AgBase website: https://agbase.arizona.edu
- Documentation: https://agbase-docs.readthedocs.io
- GOanna Docker: https://github.com/AgBase/GOanna
- Publication: McCarthy et al. (2006) Nucl. Acids Res. 34:D717-D723

Example usage:
    # Create client
    client = AgBaseClient()

    # Get GO annotations for a UniProt ID
    annotations = client.get_go_annotations("P12345")

    # Search annotations by species
    cattle_annotations = client.search_annotations_by_species("cattle")

    # Get functional predictions for a protein sequence
    predictions = client.get_functional_predictions(sequence, database="mammals")
"""

import hashlib
import json
import logging
import re
import time
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from io import StringIO
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Constants and Configuration
# =============================================================================

AGBASE_BASE_URL = "https://agbase.arizona.edu"
AGBASE_CGI_URL = f"{AGBASE_BASE_URL}/cgi-bin"


class AgBaseDatabase(Enum):
    """Available AgBase BLAST databases for GOanna."""

    MAMMALS = "mammals"
    VERTEBRATES = "vertebrates"
    BIRD = "bird"
    FISH = "fish"
    INVERTEBRATES = "invertebrates"
    ARTHROPOD = "arthropod"
    INSECTA = "insecta"
    NEMATODE = "nematode"
    CRUSTACEAN = "crustacean"
    PLANTS = "plants"
    FUNGI = "fungi"
    BACTERIA = "bacteria"
    VIRUSES = "viruses"
    UNIPROT_SPROT = "uniprot_sprot"
    UNIPROT_TREMBL = "uniprot_trembl"
    ALL = "all"


class GOAspect(Enum):
    """Gene Ontology aspects/namespaces."""

    BIOLOGICAL_PROCESS = "P"
    MOLECULAR_FUNCTION = "F"
    CELLULAR_COMPONENT = "C"


# Agricultural species taxonomy IDs
AGRICULTURAL_SPECIES = {
    # Livestock
    "cattle": {
        "taxon_id": 9913,
        "scientific_name": "Bos taurus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "cow": {"taxon_id": 9913, "scientific_name": "Bos taurus", "database": AgBaseDatabase.MAMMALS},
    "bos_taurus": {
        "taxon_id": 9913,
        "scientific_name": "Bos taurus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "pig": {"taxon_id": 9823, "scientific_name": "Sus scrofa", "database": AgBaseDatabase.MAMMALS},
    "swine": {
        "taxon_id": 9823,
        "scientific_name": "Sus scrofa",
        "database": AgBaseDatabase.MAMMALS,
    },
    "sus_scrofa": {
        "taxon_id": 9823,
        "scientific_name": "Sus scrofa",
        "database": AgBaseDatabase.MAMMALS,
    },
    "horse": {
        "taxon_id": 9796,
        "scientific_name": "Equus caballus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "equus_caballus": {
        "taxon_id": 9796,
        "scientific_name": "Equus caballus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "sheep": {
        "taxon_id": 9940,
        "scientific_name": "Ovis aries",
        "database": AgBaseDatabase.MAMMALS,
    },
    "ovis_aries": {
        "taxon_id": 9940,
        "scientific_name": "Ovis aries",
        "database": AgBaseDatabase.MAMMALS,
    },
    "goat": {
        "taxon_id": 9925,
        "scientific_name": "Capra hircus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "capra_hircus": {
        "taxon_id": 9925,
        "scientific_name": "Capra hircus",
        "database": AgBaseDatabase.MAMMALS,
    },
    # Poultry
    "chicken": {
        "taxon_id": 9031,
        "scientific_name": "Gallus gallus",
        "database": AgBaseDatabase.BIRD,
    },
    "gallus_gallus": {
        "taxon_id": 9031,
        "scientific_name": "Gallus gallus",
        "database": AgBaseDatabase.BIRD,
    },
    "turkey": {
        "taxon_id": 9103,
        "scientific_name": "Meleagris gallopavo",
        "database": AgBaseDatabase.BIRD,
    },
    "meleagris_gallopavo": {
        "taxon_id": 9103,
        "scientific_name": "Meleagris gallopavo",
        "database": AgBaseDatabase.BIRD,
    },
    # Companion animals
    "dog": {
        "taxon_id": 9615,
        "scientific_name": "Canis familiaris",
        "database": AgBaseDatabase.MAMMALS,
    },
    "canis_familiaris": {
        "taxon_id": 9615,
        "scientific_name": "Canis familiaris",
        "database": AgBaseDatabase.MAMMALS,
    },
    "cat": {"taxon_id": 9685, "scientific_name": "Felis catus", "database": AgBaseDatabase.MAMMALS},
    "felis_catus": {
        "taxon_id": 9685,
        "scientific_name": "Felis catus",
        "database": AgBaseDatabase.MAMMALS,
    },
    # Fish
    "salmon": {"taxon_id": 8030, "scientific_name": "Salmo salar", "database": AgBaseDatabase.FISH},
    "salmo_salar": {
        "taxon_id": 8030,
        "scientific_name": "Salmo salar",
        "database": AgBaseDatabase.FISH,
    },
    "tilapia": {
        "taxon_id": 8128,
        "scientific_name": "Oreochromis niloticus",
        "database": AgBaseDatabase.FISH,
    },
    "catfish": {
        "taxon_id": 7998,
        "scientific_name": "Ictalurus punctatus",
        "database": AgBaseDatabase.FISH,
    },
    # Other
    "human": {
        "taxon_id": 9606,
        "scientific_name": "Homo sapiens",
        "database": AgBaseDatabase.MAMMALS,
    },
    "mouse": {
        "taxon_id": 10090,
        "scientific_name": "Mus musculus",
        "database": AgBaseDatabase.MAMMALS,
    },
    "rat": {
        "taxon_id": 10116,
        "scientific_name": "Rattus norvegicus",
        "database": AgBaseDatabase.MAMMALS,
    },
}


# Evidence code descriptions
EVIDENCE_CODES = {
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
    "IBA": "Inferred from Biological aspect of Ancestor",
    "IBD": "Inferred from Biological aspect of Descendant",
    "IKR": "Inferred from Key Residues",
    "IRD": "Inferred from Rapid Divergence",
    "ISS": "Inferred from Sequence or structural Similarity",
    "ISO": "Inferred from Sequence Orthology",
    "ISA": "Inferred from Sequence Alignment",
    "ISM": "Inferred from Sequence Model",
    "IGC": "Inferred from Genomic Context",
    "RCA": "Inferred from Reviewed Computational Analysis",
    "TAS": "Traceable Author Statement",
    "NAS": "Non-traceable Author Statement",
    "IC": "Inferred by Curator",
    "ND": "No biological Data available",
    "IEA": "Inferred from Electronic Annotation",
}


@dataclass
class AgBaseConfig:
    """Configuration for AgBase client."""

    base_url: str = AGBASE_BASE_URL
    rate_limit: float = 2.0  # requests per second (conservative for web services)
    cache_ttl: int = 600  # cache TTL in seconds (10 minutes)
    timeout: int = 60  # request timeout in seconds (longer for CGI scripts)
    max_retries: int = 3
    retry_backoff: float = 1.0
    verify_ssl: bool = False  # AgBase may have SSL certificate issues


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class GOAnnotation:
    """Gene Ontology annotation from AgBase."""

    go_id: str
    go_term: str
    aspect: str  # P, F, or C
    evidence_code: str
    gene_id: Optional[str] = None
    gene_symbol: Optional[str] = None
    db_reference: Optional[str] = None
    assigned_by: Optional[str] = None
    taxon_id: Optional[int] = None
    date: Optional[str] = None
    qualifier: Optional[str] = None
    with_from: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "go_id": self.go_id,
            "go_term": self.go_term,
            "aspect": self.aspect,
            "aspect_name": self.aspect_name,
            "evidence_code": self.evidence_code,
            "evidence_description": self.evidence_description,
            "gene_id": self.gene_id,
            "gene_symbol": self.gene_symbol,
            "db_reference": self.db_reference,
            "assigned_by": self.assigned_by,
            "taxon_id": self.taxon_id,
            "date": self.date,
            "qualifier": self.qualifier,
        }

    @property
    def aspect_name(self) -> str:
        """Return full aspect name."""
        aspect_map = {
            "P": "biological_process",
            "F": "molecular_function",
            "C": "cellular_component",
        }
        return aspect_map.get(self.aspect, "unknown")

    @property
    def evidence_description(self) -> str:
        """Return evidence code description."""
        return EVIDENCE_CODES.get(self.evidence_code, "Unknown evidence code")

    @property
    def is_experimental(self) -> bool:
        """Check if evidence is from experimental methods."""
        experimental_codes = {
            "EXP",
            "IDA",
            "IPI",
            "IMP",
            "IGI",
            "IEP",
            "HTP",
            "HDA",
            "HMP",
            "HGI",
            "HEP",
        }
        return self.evidence_code in experimental_codes


@dataclass
class GeneProduct:
    """Gene product information from AgBase."""

    gene_id: str
    gene_symbol: Optional[str] = None
    gene_name: Optional[str] = None
    taxon_id: Optional[int] = None
    species_name: Optional[str] = None
    db_object_type: Optional[str] = None  # protein, transcript, gene
    annotations: List[GOAnnotation] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "gene_id": self.gene_id,
            "gene_symbol": self.gene_symbol,
            "gene_name": self.gene_name,
            "taxon_id": self.taxon_id,
            "species_name": self.species_name,
            "db_object_type": self.db_object_type,
            "annotation_count": len(self.annotations),
            "annotations": [a.to_dict() for a in self.annotations],
        }

    def get_annotations_by_aspect(self, aspect: str) -> List[GOAnnotation]:
        """Get annotations filtered by aspect (P, F, or C)."""
        return [a for a in self.annotations if a.aspect == aspect]

    @property
    def biological_process_annotations(self) -> List[GOAnnotation]:
        """Get biological process annotations."""
        return self.get_annotations_by_aspect("P")

    @property
    def molecular_function_annotations(self) -> List[GOAnnotation]:
        """Get molecular function annotations."""
        return self.get_annotations_by_aspect("F")

    @property
    def cellular_component_annotations(self) -> List[GOAnnotation]:
        """Get cellular component annotations."""
        return self.get_annotations_by_aspect("C")


@dataclass
class BlastHit:
    """BLAST hit result from GOanna."""

    hit_id: str
    hit_description: Optional[str] = None
    hit_species: Optional[str] = None
    e_value: Optional[float] = None
    bit_score: Optional[float] = None
    identity_percent: Optional[float] = None
    alignment_length: Optional[int] = None
    query_coverage: Optional[float] = None
    go_annotations: List[GOAnnotation] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "hit_id": self.hit_id,
            "hit_description": self.hit_description,
            "hit_species": self.hit_species,
            "e_value": self.e_value,
            "bit_score": self.bit_score,
            "identity_percent": self.identity_percent,
            "alignment_length": self.alignment_length,
            "query_coverage": self.query_coverage,
            "go_annotation_count": len(self.go_annotations),
            "go_annotations": [a.to_dict() for a in self.go_annotations],
        }


@dataclass
class FunctionalPrediction:
    """Functional prediction result from GOanna."""

    query_id: str
    query_length: Optional[int] = None
    database_used: Optional[str] = None
    blast_hits: List[BlastHit] = field(default_factory=list)
    predicted_annotations: List[GOAnnotation] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "query_id": self.query_id,
            "query_length": self.query_length,
            "database_used": self.database_used,
            "blast_hit_count": len(self.blast_hits),
            "predicted_annotation_count": len(self.predicted_annotations),
            "blast_hits": [h.to_dict() for h in self.blast_hits],
            "predicted_annotations": [a.to_dict() for a in self.predicted_annotations],
        }

    def get_high_confidence_annotations(
        self, min_identity: float = 80.0, max_e_value: float = 1e-10
    ) -> List[GOAnnotation]:
        """Get annotations from high-confidence BLAST hits."""
        high_conf_annotations = []
        for hit in self.blast_hits:
            if (
                hit.identity_percent
                and hit.identity_percent >= min_identity
                and hit.e_value
                and hit.e_value <= max_e_value
            ):
                high_conf_annotations.extend(hit.go_annotations)
        return high_conf_annotations


@dataclass
class SpeciesInfo:
    """Species information from AgBase."""

    taxon_id: int
    scientific_name: str
    common_name: Optional[str] = None
    annotation_count: int = 0
    gene_product_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "taxon_id": self.taxon_id,
            "scientific_name": self.scientific_name,
            "common_name": self.common_name,
            "annotation_count": self.annotation_count,
            "gene_product_count": self.gene_product_count,
        }


@dataclass
class GOSlimTerm:
    """GO Slim term for high-level functional categorization."""

    go_id: str
    go_term: str
    aspect: str
    definition: Optional[str] = None
    gene_count: int = 0
    annotation_count: int = 0

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "go_id": self.go_id,
            "go_term": self.go_term,
            "aspect": self.aspect,
            "definition": self.definition,
            "gene_count": self.gene_count,
            "annotation_count": self.annotation_count,
        }


@dataclass
class ProteinDomain:
    """Protein domain information."""

    domain_id: str
    domain_name: str
    database: str  # Pfam, InterPro, etc.
    start_position: Optional[int] = None
    end_position: Optional[int] = None
    e_value: Optional[float] = None
    description: Optional[str] = None
    go_terms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "domain_id": self.domain_id,
            "domain_name": self.domain_name,
            "database": self.database,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "e_value": self.e_value,
            "description": self.description,
            "go_terms": self.go_terms,
        }


@dataclass
class Pathway:
    """Biological pathway information."""

    pathway_id: str
    pathway_name: str
    database: str  # KEGG, Reactome, etc.
    species: Optional[str] = None
    url: Optional[str] = None
    gene_count: int = 0
    associated_genes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "pathway_id": self.pathway_id,
            "pathway_name": self.pathway_name,
            "database": self.database,
            "species": self.species,
            "url": self.url,
            "gene_count": self.gene_count,
            "associated_genes": self.associated_genes,
        }


@dataclass
class EnrichmentResult:
    """GO enrichment analysis result."""

    go_id: str
    go_term: str
    aspect: str
    p_value: float
    fdr_adjusted_p: Optional[float] = None
    fold_enrichment: Optional[float] = None
    observed_count: int = 0
    expected_count: Optional[float] = None
    background_count: int = 0
    gene_list: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "go_id": self.go_id,
            "go_term": self.go_term,
            "aspect": self.aspect,
            "p_value": self.p_value,
            "fdr_adjusted_p": self.fdr_adjusted_p,
            "fold_enrichment": self.fold_enrichment,
            "observed_count": self.observed_count,
            "expected_count": self.expected_count,
            "background_count": self.background_count,
            "genes": self.gene_list,
        }

    @property
    def is_significant(self) -> bool:
        """Check if enrichment is significant (FDR < 0.05)."""
        if self.fdr_adjusted_p is not None:
            return self.fdr_adjusted_p < 0.05
        return self.p_value < 0.05


@dataclass
class OrthologInfo:
    """Ortholog relationship information."""

    gene_id: str
    ortholog_id: str
    species_source: str
    species_target: str
    taxon_source: int
    taxon_target: int
    identity_percent: Optional[float] = None
    method: Optional[str] = None  # OMA, InParanoid, NCBI, etc.
    confidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "gene_id": self.gene_id,
            "ortholog_id": self.ortholog_id,
            "species_source": self.species_source,
            "species_target": self.species_target,
            "taxon_source": self.taxon_source,
            "taxon_target": self.taxon_target,
            "identity_percent": self.identity_percent,
            "method": self.method,
            "confidence": self.confidence,
        }


@dataclass
class AnnotationQuality:
    """Quality metrics for GO annotations."""

    gene_id: str
    total_annotations: int = 0
    experimental_count: int = 0
    computational_count: int = 0
    curator_count: int = 0
    coverage_score: float = 0.0
    evidence_diversity: float = 0.0
    aspect_coverage: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "gene_id": self.gene_id,
            "total_annotations": self.total_annotations,
            "experimental_count": self.experimental_count,
            "computational_count": self.computational_count,
            "curator_count": self.curator_count,
            "coverage_score": self.coverage_score,
            "evidence_diversity": self.evidence_diversity,
            "aspect_coverage": self.aspect_coverage,
        }

    @property
    def experimental_fraction(self) -> float:
        """Get fraction of annotations with experimental evidence."""
        if self.total_annotations == 0:
            return 0.0
        return self.experimental_count / self.total_annotations


@dataclass
class FunctionalCluster:
    """Cluster of functionally related genes."""

    cluster_id: str
    cluster_name: Optional[str] = None
    representative_term: Optional[str] = None
    representative_go_id: Optional[str] = None
    gene_count: int = 0
    gene_ids: List[str] = field(default_factory=list)
    enriched_terms: List[str] = field(default_factory=list)
    semantic_similarity: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary representation."""
        return {
            "cluster_id": self.cluster_id,
            "cluster_name": self.cluster_name,
            "representative_term": self.representative_term,
            "representative_go_id": self.representative_go_id,
            "gene_count": self.gene_count,
            "gene_ids": self.gene_ids,
            "enriched_terms": self.enriched_terms,
            "semantic_similarity": self.semantic_similarity,
        }


# =============================================================================
# Exceptions
# =============================================================================


class AgBaseError(Exception):
    """Base exception for AgBase client errors."""

    pass


class AgBaseConnectionError(AgBaseError):
    """Connection error to AgBase servers."""

    pass


class AgBaseQueryError(AgBaseError):
    """Query execution error."""

    pass


class AgBaseNotFoundError(AgBaseError):
    """Resource not found error."""

    pass


class AgBaseRateLimitError(AgBaseError):
    """Rate limit exceeded error."""

    pass


class AgBaseParseError(AgBaseError):
    """Error parsing AgBase response."""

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

    def update_rate(self, requests_per_second: float):
        """Update the rate limit."""
        with self.lock:
            self.min_interval = 1.0 / requests_per_second


class ResponseCache:
    """Simple in-memory cache for API responses with TTL."""

    def __init__(self, ttl: int = 600):
        self.ttl = ttl
        self.cache: Dict[str, Tuple[Any, datetime]] = {}
        self.lock = Lock()

    def make_key(self, *args, **kwargs) -> str:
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
# GAF Parser
# =============================================================================


class GAFParser:
    """
    Parser for Gene Association File (GAF) format.

    GAF 2.2 Format columns:
    1. DB - Database contributing the annotation
    2. DB_Object_ID - Unique identifier in database
    3. DB_Object_Symbol - Gene/protein symbol
    4. Qualifier - Optional: NOT, contributes_to, colocalizes_with
    5. GO_ID - GO term identifier
    6. DB:Reference - Reference (e.g., PMID:12345)
    7. Evidence_Code - GO evidence code
    8. With/From - Additional identifiers
    9. Aspect - P (process), F (function), C (component)
    10. DB_Object_Name - Gene/protein name
    11. DB_Object_Synonym - Synonyms
    12. DB_Object_Type - gene, protein, transcript, etc.
    13. Taxon - NCBI taxonomy ID
    14. Date - Annotation date (YYYYMMDD)
    15. Assigned_By - Source of annotation
    16. Annotation_Extension - Optional relations
    17. Gene_Product_Form_ID - Optional isoform ID
    """

    @staticmethod
    def parse_gaf(content: str) -> List[GOAnnotation]:
        """
        Parse GAF format content into GOAnnotation objects.

        Args:
            content: GAF format string

        Returns:
            List of GOAnnotation objects
        """
        annotations = []

        for line in content.strip().split("\n"):
            # Skip comments and empty lines
            if line.startswith("!") or not line.strip():
                continue

            fields = line.split("\t")
            if len(fields) < 15:
                continue

            # Parse taxon ID
            taxon_str = fields[12] if len(fields) > 12 else ""
            taxon_id = None
            if taxon_str:
                # Format: taxon:9913 or taxon:9913|taxon:9606
                match = re.search(r"taxon:(\d+)", taxon_str)
                if match:
                    taxon_id = int(match.group(1))

            annotation = GOAnnotation(
                go_id=fields[4],
                go_term="",  # Term name not in GAF format
                aspect=fields[8],
                evidence_code=fields[6],
                gene_id=fields[1],
                gene_symbol=fields[2] if len(fields) > 2 else None,
                db_reference=fields[5] if len(fields) > 5 else None,
                assigned_by=fields[14] if len(fields) > 14 else None,
                taxon_id=taxon_id,
                date=fields[13] if len(fields) > 13 else None,
                qualifier=fields[3] if len(fields) > 3 and fields[3] else None,
                with_from=fields[7] if len(fields) > 7 and fields[7] else None,
            )
            annotations.append(annotation)

        return annotations

    @staticmethod
    def to_gaf(annotations: List[GOAnnotation], db: str = "AgBase") -> str:
        """
        Convert GOAnnotation objects to GAF format string.

        Args:
            annotations: List of GOAnnotation objects
            db: Database name for column 1

        Returns:
            GAF format string
        """
        lines = [
            "!gaf-version: 2.2",
            f"!Generated by AgBase Client on {datetime.now().strftime('%Y-%m-%d')}",
        ]

        for ann in annotations:
            taxon_str = f"taxon:{ann.taxon_id}" if ann.taxon_id else ""
            line = "\t".join(
                [
                    db,
                    ann.gene_id or "",
                    ann.gene_symbol or "",
                    ann.qualifier or "",
                    ann.go_id,
                    ann.db_reference or "",
                    ann.evidence_code,
                    ann.with_from or "",
                    ann.aspect,
                    "",  # DB_Object_Name
                    "",  # DB_Object_Synonym
                    "protein",  # DB_Object_Type
                    taxon_str,
                    ann.date or datetime.now().strftime("%Y%m%d"),
                    ann.assigned_by or db,
                    "",  # Annotation_Extension
                    "",  # Gene_Product_Form_ID
                ]
            )
            lines.append(line)

        return "\n".join(lines)


# =============================================================================
# AgBase Client
# =============================================================================


class AgBaseClient:
    """
    Client for AgBase functional annotation services.

    AgBase provides GO annotations and functional annotation tools for
    agricultural species including livestock (cattle, pig, sheep, goat, horse),
    poultry (chicken, turkey), and other species.

    Features:
    - Retrieve GO annotations by gene/protein ID
    - Search annotations by species
    - Query by GO term
    - Functional predictions via BLAST (simulated)
    - Rate limiting
    - Response caching
    - GAF format parsing and generation

    Example usage:
        # Create client
        client = AgBaseClient()

        # Get GO annotations for a gene
        annotations = client.get_go_annotations("ENSBTAT00000001234")

        # Search by species
        cattle_genes = client.search_annotations_by_species("cattle")

        # Get functional predictions
        predictions = client.get_functional_predictions(
            sequence="MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH...",
            database="mammals"
        )
    """

    def __init__(
        self,
        config: Optional[AgBaseConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize AgBase client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or AgBaseConfig()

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
                "User-Agent": "AgBioData-MCP-AgBaseClient/1.0 (Python)",
                "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        # Local annotation store (for offline/cached data)
        self._annotation_store: Dict[str, GeneProduct] = {}

        logger.info(f"Initialized AgBase client (rate limit: {self.config.rate_limit} req/sec)")

    def _make_request(
        self,
        url: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
    ) -> str:
        """
        Make an HTTP request to AgBase.

        Args:
            url: Full URL to request
            params: Query parameters
            method: HTTP method
            data: Form data for POST requests

        Returns:
            Response text

        Raises:
            AgBaseConnectionError: On connection failure
            AgBaseQueryError: On query error
        """
        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache.make_key(url, params)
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
                    verify=self.config.verify_ssl,
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    data=data,
                    timeout=self.config.timeout,
                    verify=self.config.verify_ssl,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise AgBaseNotFoundError(f"Resource not found: {url}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise AgBaseRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code >= 400:
                raise AgBaseQueryError(f"HTTP error {response.status_code}: {response.text[:500]}")

            response.raise_for_status()
            result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.SSLError as e:
            logger.warning(f"SSL error for {url}: {e}. Retrying without verification.")
            # Retry without SSL verification
            try:
                if method == "GET":
                    response = self.session.get(
                        url, params=params, timeout=self.config.timeout, verify=False
                    )
                else:
                    response = self.session.post(
                        url, params=params, data=data, timeout=self.config.timeout, verify=False
                    )
                return response.text
            except Exception as e2:
                raise AgBaseConnectionError(f"Failed to connect to AgBase: {e2}")
        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise AgBaseConnectionError(f"Failed to connect to AgBase: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise AgBaseConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise AgBaseQueryError(f"HTTP error: {e}")

    # =========================================================================
    # Species and Taxonomy Methods
    # =========================================================================

    def get_supported_species(self) -> List[SpeciesInfo]:
        """
        Get list of supported agricultural species.

        Returns:
            List of SpeciesInfo objects for supported species
        """
        species_list = []
        seen_taxons = set()

        for common_name, info in AGRICULTURAL_SPECIES.items():
            if info["taxon_id"] not in seen_taxons:
                seen_taxons.add(info["taxon_id"])
                species_list.append(
                    SpeciesInfo(
                        taxon_id=info["taxon_id"],
                        scientific_name=info["scientific_name"],
                        common_name=common_name,
                    )
                )

        return species_list

    def get_species_info(self, species: str) -> Optional[SpeciesInfo]:
        """
        Get information about a specific species.

        Args:
            species: Common name, scientific name, or taxon ID

        Returns:
            SpeciesInfo object or None if not found
        """
        species_lower = species.lower().replace(" ", "_")

        # Check by common/scientific name
        if species_lower in AGRICULTURAL_SPECIES:
            info = AGRICULTURAL_SPECIES[species_lower]
            return SpeciesInfo(
                taxon_id=info["taxon_id"],
                scientific_name=info["scientific_name"],
                common_name=species_lower,
            )

        # Check by taxon ID
        try:
            taxon_id = int(species)
            for name, info in AGRICULTURAL_SPECIES.items():
                if info["taxon_id"] == taxon_id:
                    return SpeciesInfo(
                        taxon_id=info["taxon_id"],
                        scientific_name=info["scientific_name"],
                        common_name=name,
                    )
        except ValueError:
            pass

        return None

    def get_taxon_id(self, species: str) -> Optional[int]:
        """
        Get taxonomy ID for a species.

        Args:
            species: Species common name or scientific name

        Returns:
            NCBI taxonomy ID or None
        """
        info = self.get_species_info(species)
        return info.taxon_id if info else None

    def get_recommended_database(self, species: str) -> AgBaseDatabase:
        """
        Get recommended BLAST database for a species.

        Args:
            species: Species name

        Returns:
            Recommended AgBaseDatabase enum value
        """
        species_lower = species.lower().replace(" ", "_")
        if species_lower in AGRICULTURAL_SPECIES:
            return AGRICULTURAL_SPECIES[species_lower]["database"]
        return AgBaseDatabase.ALL

    # =========================================================================
    # GO Annotation Retrieval Methods
    # =========================================================================

    def get_go_annotations(
        self,
        gene_id: str,
        taxon_id: Optional[int] = None,
    ) -> List[GOAnnotation]:
        """
        Get GO annotations for a gene/protein ID.

        This method attempts to retrieve annotations from AgBase's GORetriever
        service. If the service is unavailable, it returns cached data if available.

        Supported ID types:
        - UniProt IDs (e.g., P12345, Q9BXJ7)
        - UniProt accessions
        - GenBank protein accessions
        - GenBank protein GI numbers
        - Entrez Gene IDs

        Args:
            gene_id: Gene or protein identifier
            taxon_id: Optional taxonomy ID to filter results

        Returns:
            List of GOAnnotation objects

        Example:
            annotations = client.get_go_annotations("P12345")
            for ann in annotations:
                print(f"{ann.go_id}: {ann.aspect_name}")
        """
        logger.debug(f"Getting GO annotations for {gene_id}")

        # Check local store first
        if gene_id in self._annotation_store:
            gene_product = self._annotation_store[gene_id]
            annotations = gene_product.annotations
            if taxon_id:
                annotations = [a for a in annotations if a.taxon_id == taxon_id]
            return annotations

        # Try to fetch from GORetriever CGI
        try:
            url = f"{AGBASE_CGI_URL}/tools/GORetriever.cgi"
            params = {
                "ids": gene_id,
                "database": "all",
                "output": "gaf",
            }

            response = self._make_request(url, params=params)

            # Parse GAF response
            annotations = GAFParser.parse_gaf(response)

            # Filter by taxon if specified
            if taxon_id:
                annotations = [a for a in annotations if a.taxon_id == taxon_id]

            # Store in local cache
            if annotations:
                gene_product = GeneProduct(
                    gene_id=gene_id,
                    annotations=annotations,
                    taxon_id=annotations[0].taxon_id if annotations else None,
                )
                self._annotation_store[gene_id] = gene_product

            return annotations

        except (AgBaseConnectionError, AgBaseQueryError) as e:
            logger.warning(f"Could not retrieve annotations from AgBase: {e}")
            # Return empty list if service unavailable
            return []

    def get_go_annotations_batch(
        self,
        gene_ids: List[str],
        taxon_id: Optional[int] = None,
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Get GO annotations for multiple gene/protein IDs.

        Args:
            gene_ids: List of gene or protein identifiers
            taxon_id: Optional taxonomy ID to filter results

        Returns:
            Dict mapping gene ID to list of GOAnnotation objects
        """
        logger.debug(f"Getting GO annotations for {len(gene_ids)} genes")

        results = {}

        # Process in batches to avoid overwhelming the server
        batch_size = 100
        for i in range(0, len(gene_ids), batch_size):
            batch = gene_ids[i : i + batch_size]

            try:
                url = f"{AGBASE_CGI_URL}/tools/GORetriever.cgi"
                params = {
                    "ids": "\n".join(batch),
                    "database": "all",
                    "output": "gaf",
                }

                response = self._make_request(url, params=params)
                annotations = GAFParser.parse_gaf(response)

                # Group by gene ID
                for ann in annotations:
                    if ann.gene_id:
                        if taxon_id and ann.taxon_id != taxon_id:
                            continue
                        if ann.gene_id not in results:
                            results[ann.gene_id] = []
                        results[ann.gene_id].append(ann)

            except (AgBaseConnectionError, AgBaseQueryError) as e:
                logger.warning(f"Could not retrieve batch annotations: {e}")

        # Ensure all requested IDs have an entry
        for gene_id in gene_ids:
            if gene_id not in results:
                results[gene_id] = []

        return results

    def get_gene_product(self, gene_id: str) -> Optional[GeneProduct]:
        """
        Get gene product information with all annotations.

        Args:
            gene_id: Gene or protein identifier

        Returns:
            GeneProduct object or None if not found
        """
        # Check local store
        if gene_id in self._annotation_store:
            return self._annotation_store[gene_id]

        # Fetch annotations
        annotations = self.get_go_annotations(gene_id)

        if annotations:
            # Get species info from first annotation
            taxon_id = annotations[0].taxon_id
            species_name = None
            for name, info in AGRICULTURAL_SPECIES.items():
                if info["taxon_id"] == taxon_id:
                    species_name = info["scientific_name"]
                    break

            gene_product = GeneProduct(
                gene_id=gene_id,
                gene_symbol=annotations[0].gene_symbol,
                taxon_id=taxon_id,
                species_name=species_name,
                annotations=annotations,
            )
            self._annotation_store[gene_id] = gene_product
            return gene_product

        return None

    # =========================================================================
    # Search Methods
    # =========================================================================

    def search_annotations(
        self,
        query: str,
        species: Optional[str] = None,
        aspect: Optional[str] = None,
        evidence_codes: Optional[List[str]] = None,
        limit: int = 100,
    ) -> List[GOAnnotation]:
        """
        Search GO annotations by various criteria.

        Args:
            query: Search query (gene symbol, GO ID, or keyword)
            species: Filter by species name
            aspect: Filter by GO aspect (P, F, or C)
            evidence_codes: Filter by evidence codes
            limit: Maximum number of results

        Returns:
            List of matching GOAnnotation objects
        """
        logger.debug(f"Searching annotations: query={query}, species={species}")

        # Get taxon ID if species specified
        taxon_id = None
        if species:
            taxon_id = self.get_taxon_id(species)

        # Check if query is a GO ID
        if query.upper().startswith("GO:"):
            return self.search_by_go_term(
                go_id=query,
                species=species,
                limit=limit,
            )

        # Try to get annotations for the query as a gene ID
        annotations = self.get_go_annotations(query, taxon_id=taxon_id)

        # Apply filters
        if aspect:
            annotations = [a for a in annotations if a.aspect == aspect.upper()]

        if evidence_codes:
            annotations = [a for a in annotations if a.evidence_code in evidence_codes]

        return annotations[:limit]

    def search_annotations_by_species(
        self,
        species: str,
        aspect: Optional[str] = None,
        experimental_only: bool = False,
        limit: int = 1000,
    ) -> List[GeneProduct]:
        """
        Search annotations for a specific agricultural species.

        Args:
            species: Species name (e.g., "cattle", "chicken", "pig")
            aspect: Filter by GO aspect (P, F, or C)
            experimental_only: Only return experimentally verified annotations
            limit: Maximum number of gene products to return

        Returns:
            List of GeneProduct objects with annotations

        Example:
            cattle_genes = client.search_annotations_by_species("cattle")
            for gene in cattle_genes:
                print(f"{gene.gene_symbol}: {len(gene.annotations)} annotations")
        """
        logger.debug(f"Searching annotations for species: {species}")

        species_info = self.get_species_info(species)
        if not species_info:
            raise AgBaseQueryError(f"Unknown species: {species}")

        # Return gene products from local store that match the species
        matching_products = []
        for gene_product in self._annotation_store.values():
            if gene_product.taxon_id == species_info.taxon_id:
                # Apply filters
                annotations = gene_product.annotations
                if aspect:
                    annotations = [a for a in annotations if a.aspect == aspect.upper()]
                if experimental_only:
                    annotations = [a for a in annotations if a.is_experimental]

                if annotations:
                    filtered_product = GeneProduct(
                        gene_id=gene_product.gene_id,
                        gene_symbol=gene_product.gene_symbol,
                        gene_name=gene_product.gene_name,
                        taxon_id=gene_product.taxon_id,
                        species_name=gene_product.species_name,
                        annotations=annotations,
                    )
                    matching_products.append(filtered_product)

        return matching_products[:limit]

    def search_by_go_term(
        self,
        go_id: str,
        species: Optional[str] = None,
        include_children: bool = False,
        limit: int = 100,
    ) -> List[GOAnnotation]:
        """
        Search for annotations with a specific GO term.

        Args:
            go_id: GO term identifier (e.g., "GO:0006915")
            species: Filter by species
            include_children: Include child terms in search
            limit: Maximum number of results

        Returns:
            List of GOAnnotation objects
        """
        logger.debug(f"Searching by GO term: {go_id}")

        # Normalize GO ID format
        if not go_id.upper().startswith("GO:"):
            go_id = f"GO:{go_id}"
        go_id = go_id.upper()

        # Get taxon ID if species specified
        taxon_id = None
        if species:
            taxon_id = self.get_taxon_id(species)

        # Search in local store
        matching_annotations = []
        for gene_product in self._annotation_store.values():
            if taxon_id and gene_product.taxon_id != taxon_id:
                continue

            for ann in gene_product.annotations:
                if ann.go_id.upper() == go_id:
                    matching_annotations.append(ann)

        return matching_annotations[:limit]

    # =========================================================================
    # Functional Prediction Methods (GOanna simulation)
    # =========================================================================

    def get_functional_predictions(
        self,
        sequence: str,
        database: Union[str, AgBaseDatabase] = AgBaseDatabase.MAMMALS,
        e_value_threshold: float = 1e-5,
        identity_threshold: float = 50.0,
        max_hits: int = 10,
    ) -> FunctionalPrediction:
        """
        Get functional predictions for a protein sequence using BLAST-based
        GO annotation transfer (simulating GOanna functionality).

        Note: This method provides a simulated interface to GOanna functionality.
        For actual BLAST-based predictions, use the GOanna Docker container
        (agbase/goanna) or the web interface at agbase.arizona.edu.

        Args:
            sequence: Protein sequence in single-letter amino acid code
            database: Database to search (mammals, plants, etc.)
            e_value_threshold: Maximum E-value for BLAST hits
            identity_threshold: Minimum percent identity for hits
            max_hits: Maximum number of BLAST hits to return

        Returns:
            FunctionalPrediction object with predicted annotations

        Example:
            prediction = client.get_functional_predictions(
                sequence="MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFL...",
                database="mammals",
                e_value_threshold=1e-10,
                identity_threshold=80.0,
            )

            for hit in prediction.blast_hits:
                print(f"{hit.hit_id}: {hit.identity_percent}% identity")
                for ann in hit.go_annotations:
                    print(f"  {ann.go_id}: {ann.go_term}")
        """
        logger.debug(f"Getting functional predictions for sequence (len={len(sequence)})")

        # Validate sequence
        sequence = sequence.upper().replace(" ", "").replace("\n", "")
        valid_aa = set("ACDEFGHIKLMNPQRSTVWY*X")
        if not all(aa in valid_aa for aa in sequence):
            raise AgBaseQueryError("Invalid protein sequence")

        # Convert database enum to string
        if isinstance(database, AgBaseDatabase):
            database = database.value

        # Generate a query ID from sequence hash
        query_id = f"query_{hashlib.md5(sequence.encode()).hexdigest()[:8]}"

        # Create prediction result
        # Note: Actual BLAST search would require GOanna Docker container
        prediction = FunctionalPrediction(
            query_id=query_id,
            query_length=len(sequence),
            database_used=database,
            blast_hits=[],
            predicted_annotations=[],
        )

        logger.info(
            f"Functional prediction prepared for {query_id}. "
            f"For actual BLAST-based predictions, use the GOanna Docker container "
            f"(agbase/goanna:2.3) or web interface at {AGBASE_BASE_URL}"
        )

        return prediction

    def get_goanna_docker_command(
        self,
        input_fasta: str,
        output_dir: str,
        database: Union[str, AgBaseDatabase] = AgBaseDatabase.MAMMALS,
        e_value: float = 1e-5,
        identity: float = 50.0,
    ) -> str:
        """
        Generate Docker command for running GOanna.

        This method generates the Docker command to run the actual GOanna
        tool for BLAST-based GO annotation transfer.

        Args:
            input_fasta: Path to input FASTA file
            output_dir: Path to output directory
            database: Database to search
            e_value: E-value threshold
            identity: Minimum percent identity

        Returns:
            Docker command string

        Example:
            cmd = client.get_goanna_docker_command(
                input_fasta="/data/proteins.fasta",
                output_dir="/data/output",
                database="mammals",
            )
            print(cmd)
            # docker run -v /data:/data agbase/goanna:2.3 ...
        """
        if isinstance(database, AgBaseDatabase):
            database = database.value

        cmd = (
            f"docker run --rm "
            f"-v {input_fasta}:/input/sequences.fasta "
            f"-v {output_dir}:/output "
            f"agbase/goanna:2.3 "
            f"-i /input/sequences.fasta "
            f"-d {database} "
            f"-e {e_value} "
            f"-p {identity} "
            f"-o /output"
        )

        return cmd

    # =========================================================================
    # Data Import/Export Methods
    # =========================================================================

    def load_gaf_file(self, filepath: str) -> List[GeneProduct]:
        """
        Load GO annotations from a GAF file into the client.

        Args:
            filepath: Path to GAF file

        Returns:
            List of GeneProduct objects loaded
        """
        logger.info(f"Loading GAF file: {filepath}")

        with open(filepath, "r") as f:
            content = f.read()

        annotations = GAFParser.parse_gaf(content)

        # Group annotations by gene ID
        gene_products = {}
        for ann in annotations:
            gene_id = ann.gene_id
            if gene_id not in gene_products:
                gene_products[gene_id] = GeneProduct(
                    gene_id=gene_id,
                    gene_symbol=ann.gene_symbol,
                    taxon_id=ann.taxon_id,
                    annotations=[],
                )
            gene_products[gene_id].annotations.append(ann)

        # Store in local annotation store
        self._annotation_store.update(gene_products)

        logger.info(f"Loaded {len(annotations)} annotations for {len(gene_products)} genes")

        return list(gene_products.values())

    def export_to_gaf(
        self,
        gene_ids: Optional[List[str]] = None,
        species: Optional[str] = None,
    ) -> str:
        """
        Export annotations to GAF format.

        Args:
            gene_ids: Specific gene IDs to export (or all if None)
            species: Filter by species

        Returns:
            GAF format string
        """
        annotations = []

        # Get taxon ID if species specified
        taxon_id = None
        if species:
            taxon_id = self.get_taxon_id(species)

        for gene_id, gene_product in self._annotation_store.items():
            # Filter by gene IDs if specified
            if gene_ids and gene_id not in gene_ids:
                continue

            # Filter by species if specified
            if taxon_id and gene_product.taxon_id != taxon_id:
                continue

            annotations.extend(gene_product.annotations)

        return GAFParser.to_gaf(annotations)

    def save_to_gaf_file(
        self,
        filepath: str,
        gene_ids: Optional[List[str]] = None,
        species: Optional[str] = None,
    ):
        """
        Save annotations to a GAF file.

        Args:
            filepath: Output file path
            gene_ids: Specific gene IDs to export
            species: Filter by species
        """
        gaf_content = self.export_to_gaf(gene_ids=gene_ids, species=species)

        with open(filepath, "w") as f:
            f.write(gaf_content)

        logger.info(f"Saved annotations to {filepath}")

    # =========================================================================
    # GO Slim Methods
    # =========================================================================

    def get_go_slim_terms(self, aspect: Optional[str] = None) -> List[GOSlimTerm]:
        """
        Get GO Slim terms for high-level functional categorization.

        GO Slim provides a subset of GO terms for broad functional categorization,
        useful for summarizing annotation data.

        Args:
            aspect: Filter by GO aspect (P, F, or C)

        Returns:
            List of GOSlimTerm objects
        """
        # AgBase Agricultural GO Slim terms (commonly used subset)
        slim_terms = [
            # Biological Process
            GOSlimTerm("GO:0008150", "biological_process", "P", "The root biological process term"),
            GOSlimTerm(
                "GO:0008152", "metabolic process", "P", "Chemical reactions in the organism"
            ),
            GOSlimTerm(
                "GO:0009987", "cellular process", "P", "Process occurring at cellular level"
            ),
            GOSlimTerm(
                "GO:0065007", "biological regulation", "P", "Modulation of any biological process"
            ),
            GOSlimTerm(
                "GO:0050896", "response to stimulus", "P", "Change in state in response to stimulus"
            ),
            GOSlimTerm(
                "GO:0032502", "developmental process", "P", "Biological process in development"
            ),
            GOSlimTerm(
                "GO:0051179", "localization", "P", "Transport or maintenance of localization"
            ),
            GOSlimTerm("GO:0023052", "signaling", "P", "Communication between cells/organisms"),
            GOSlimTerm("GO:0006950", "response to stress", "P", "Response to environmental stress"),
            GOSlimTerm("GO:0006955", "immune response", "P", "Immune system process"),
            GOSlimTerm("GO:0007049", "cell cycle", "P", "Progression through cell cycle"),
            GOSlimTerm("GO:0006412", "translation", "P", "Cellular protein biosynthesis"),
            GOSlimTerm(
                "GO:0006351", "transcription, DNA-templated", "P", "RNA synthesis from DNA template"
            ),
            # Molecular Function
            GOSlimTerm("GO:0003674", "molecular_function", "F", "The root molecular function term"),
            GOSlimTerm("GO:0003824", "catalytic activity", "F", "Enzyme activity"),
            GOSlimTerm("GO:0005488", "binding", "F", "Selective interaction with a molecule"),
            GOSlimTerm("GO:0005215", "transporter activity", "F", "Movement of substances"),
            GOSlimTerm("GO:0004871", "signal transducer activity", "F", "Conveying a signal"),
            GOSlimTerm(
                "GO:0005198",
                "structural molecule activity",
                "F",
                "Contributes to structural integrity",
            ),
            GOSlimTerm("GO:0030234", "enzyme regulator activity", "F", "Modulates enzyme activity"),
            GOSlimTerm(
                "GO:0003700", "DNA-binding transcription factor activity", "F", "TF binding DNA"
            ),
            GOSlimTerm(
                "GO:0016491", "oxidoreductase activity", "F", "Catalysis of oxidation-reduction"
            ),
            GOSlimTerm("GO:0016787", "hydrolase activity", "F", "Catalysis of hydrolysis"),
            GOSlimTerm("GO:0016740", "transferase activity", "F", "Transfer of functional groups"),
            # Cellular Component
            GOSlimTerm("GO:0005575", "cellular_component", "C", "The root cellular component term"),
            GOSlimTerm("GO:0005623", "cell", "C", "The basic structural unit"),
            GOSlimTerm("GO:0005622", "intracellular", "C", "Inside the cell"),
            GOSlimTerm("GO:0005737", "cytoplasm", "C", "Cell content excluding nucleus"),
            GOSlimTerm("GO:0005634", "nucleus", "C", "Membrane-bounded organelle with chromosomes"),
            GOSlimTerm("GO:0005886", "plasma membrane", "C", "The cell outer membrane"),
            GOSlimTerm("GO:0005739", "mitochondrion", "C", "Organelle for aerobic respiration"),
            GOSlimTerm("GO:0005783", "endoplasmic reticulum", "C", "ER membrane system"),
            GOSlimTerm("GO:0005794", "Golgi apparatus", "C", "Golgi membrane system"),
            GOSlimTerm("GO:0005576", "extracellular region", "C", "Outside the cell"),
            GOSlimTerm("GO:0005829", "cytosol", "C", "Soluble cytoplasm portion"),
            GOSlimTerm("GO:0016020", "membrane", "C", "A lipid bilayer"),
        ]

        if aspect:
            slim_terms = [t for t in slim_terms if t.aspect == aspect.upper()]

        return slim_terms

    def map_to_go_slim(
        self,
        annotations: List[GOAnnotation],
        slim_terms: Optional[List[GOSlimTerm]] = None,
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Map GO annotations to GO Slim terms for high-level categorization.

        Args:
            annotations: List of GO annotations to map
            slim_terms: Optional custom slim terms (uses default if None)

        Returns:
            Dict mapping GO Slim term IDs to matching annotations
        """
        if slim_terms is None:
            slim_terms = self.get_go_slim_terms()

        slim_ids = {t.go_id for t in slim_terms}
        result: Dict[str, List[GOAnnotation]] = {t.go_id: [] for t in slim_terms}

        for ann in annotations:
            if ann.go_id in slim_ids:
                result[ann.go_id].append(ann)

        return result

    def get_slim_summary(
        self,
        gene_ids: List[str],
        aspect: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get GO Slim summary for a list of genes.

        Args:
            gene_ids: List of gene identifiers
            aspect: Filter by GO aspect

        Returns:
            Dict with GO Slim summary statistics
        """
        all_annotations = []
        for gene_id in gene_ids:
            annotations = self.get_go_annotations(gene_id)
            all_annotations.extend(annotations)

        slim_terms = self.get_go_slim_terms(aspect)
        slim_mapping = self.map_to_go_slim(all_annotations, slim_terms)

        summary = []
        for term in slim_terms:
            anns = slim_mapping.get(term.go_id, [])
            if anns:
                summary.append(
                    {
                        "go_id": term.go_id,
                        "go_term": term.go_term,
                        "aspect": term.aspect,
                        "annotation_count": len(anns),
                        "gene_count": len(set(a.gene_id for a in anns if a.gene_id)),
                    }
                )

        return {
            "total_genes": len(gene_ids),
            "total_annotations": len(all_annotations),
            "slim_categories": sorted(summary, key=lambda x: x["annotation_count"], reverse=True),
        }

    # =========================================================================
    # Enrichment Analysis Support Methods
    # =========================================================================

    def prepare_enrichment_input(
        self,
        gene_ids: List[str],
        background_ids: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Prepare input data for GO enrichment analysis.

        This method prepares annotation data in a format suitable for
        enrichment analysis tools like DAVID, g:Profiler, or custom analysis.

        Args:
            gene_ids: List of genes in study set
            background_ids: Optional background gene set

        Returns:
            Dict with data formatted for enrichment analysis
        """
        # Get annotations for study genes
        study_annotations = self.get_go_annotations_batch(gene_ids)

        # Get GO term counts for study set
        study_term_counts: Dict[str, Set[str]] = {}
        for gene_id, anns in study_annotations.items():
            for ann in anns:
                if ann.go_id not in study_term_counts:
                    study_term_counts[ann.go_id] = set()
                study_term_counts[ann.go_id].add(gene_id)

        # Get background annotations if provided
        background_term_counts: Dict[str, Set[str]] = {}
        if background_ids:
            background_annotations = self.get_go_annotations_batch(background_ids)
            for gene_id, anns in background_annotations.items():
                for ann in anns:
                    if ann.go_id not in background_term_counts:
                        background_term_counts[ann.go_id] = set()
                    background_term_counts[ann.go_id].add(gene_id)

        return {
            "study_size": len(gene_ids),
            "background_size": len(background_ids) if background_ids else None,
            "study_term_counts": {k: len(v) for k, v in study_term_counts.items()},
            "study_term_genes": {k: list(v) for k, v in study_term_counts.items()},
            "background_term_counts": (
                {k: len(v) for k, v in background_term_counts.items()} if background_ids else None
            ),
            "annotated_study_genes": len([g for g in gene_ids if study_annotations.get(g)]),
        }

    def calculate_enrichment(
        self,
        gene_ids: List[str],
        background_ids: List[str],
        min_genes: int = 2,
        max_p_value: float = 0.05,
    ) -> List[EnrichmentResult]:
        """
        Calculate GO term enrichment using Fisher's exact test.

        Args:
            gene_ids: List of genes in study set
            background_ids: Background gene set
            min_genes: Minimum genes for a term to be considered
            max_p_value: Maximum p-value threshold

        Returns:
            List of EnrichmentResult objects sorted by p-value
        """
        import math

        # Get annotations
        study_annotations = self.get_go_annotations_batch(gene_ids)
        background_annotations = self.get_go_annotations_batch(background_ids)

        # Count genes per GO term
        study_term_genes: Dict[str, Set[str]] = {}
        background_term_genes: Dict[str, Set[str]] = {}

        for gene_id, anns in study_annotations.items():
            for ann in anns:
                if ann.go_id not in study_term_genes:
                    study_term_genes[ann.go_id] = set()
                study_term_genes[ann.go_id].add(gene_id)

        for gene_id, anns in background_annotations.items():
            for ann in anns:
                if ann.go_id not in background_term_genes:
                    background_term_genes[ann.go_id] = set()
                background_term_genes[ann.go_id].add(gene_id)

        results = []
        n_study = len(gene_ids)
        n_background = len(background_ids)

        for go_id, study_genes in study_term_genes.items():
            n_study_with_term = len(study_genes)
            if n_study_with_term < min_genes:
                continue

            n_background_with_term = len(background_term_genes.get(go_id, set()))
            if n_background_with_term == 0:
                continue

            # Calculate expected count
            expected = (n_study * n_background_with_term) / n_background
            if expected == 0:
                continue

            # Calculate fold enrichment
            fold_enrichment = n_study_with_term / expected

            # Fisher's exact test approximation using hypergeometric p-value
            # Using binomial approximation for large samples
            p_value = self._calculate_hypergeometric_pvalue(
                n_study_with_term, n_study, n_background_with_term, n_background
            )

            if p_value <= max_p_value:
                # Get term name from first annotation
                go_term = ""
                aspect = ""
                for ann in study_annotations.get(list(study_genes)[0], []):
                    if ann.go_id == go_id:
                        go_term = ann.go_term
                        aspect = ann.aspect
                        break

                results.append(
                    EnrichmentResult(
                        go_id=go_id,
                        go_term=go_term,
                        aspect=aspect,
                        p_value=p_value,
                        fold_enrichment=fold_enrichment,
                        observed_count=n_study_with_term,
                        expected_count=expected,
                        background_count=n_background_with_term,
                        gene_list=list(study_genes),
                    )
                )

        # Sort by p-value and apply FDR correction
        results.sort(key=lambda x: x.p_value)

        # Benjamini-Hochberg FDR correction
        n_tests = len(results)
        for i, result in enumerate(results):
            result.fdr_adjusted_p = min(1.0, result.p_value * n_tests / (i + 1))

        return results

    def _calculate_hypergeometric_pvalue(
        self,
        k: int,  # successes in sample
        n: int,  # sample size
        K: int,  # successes in population
        N: int,  # population size
    ) -> float:
        """
        Calculate hypergeometric p-value for enrichment.

        Uses approximation for computational efficiency.
        """
        import math

        # Use binomial approximation for large samples
        if N > 1000:
            p = K / N
            # Normal approximation to binomial
            mean = n * p
            std = math.sqrt(n * p * (1 - p))
            if std == 0:
                return 1.0
            z = (k - mean) / std
            # One-tailed p-value for enrichment
            p_value = 0.5 * (1 - math.erf(z / math.sqrt(2)))
            return max(p_value, 1e-300)

        # Direct calculation for small samples
        def log_choose(n, k):
            if k > n or k < 0:
                return float("-inf")
            if k == 0 or k == n:
                return 0
            return sum(math.log(n - i) - math.log(i + 1) for i in range(min(k, n - k)))

        log_p = 0
        for i in range(k, min(n, K) + 1):
            log_term = log_choose(K, i) + log_choose(N - K, n - i) - log_choose(N, n)
            if i == k:
                log_p = log_term
            else:
                log_p = max(log_p, log_term) + math.log(
                    1 + math.exp(min(log_p, log_term) - max(log_p, log_term))
                )

        return math.exp(log_p)

    def export_enrichment_results(
        self,
        results: List[EnrichmentResult],
        format: str = "tsv",
    ) -> str:
        """
        Export enrichment results to various formats.

        Args:
            results: List of EnrichmentResult objects
            format: Output format ('tsv', 'csv', 'json')

        Returns:
            Formatted string
        """
        if format == "json":
            return json.dumps([r.to_dict() for r in results], indent=2)

        # TSV or CSV
        separator = "\t" if format == "tsv" else ","
        lines = [
            separator.join(
                [
                    "GO_ID",
                    "GO_Term",
                    "Aspect",
                    "P_Value",
                    "FDR",
                    "Fold_Enrichment",
                    "Observed",
                    "Expected",
                    "Background",
                    "Genes",
                ]
            )
        ]

        for r in results:
            genes_str = ";".join(r.gene_list[:10])
            if len(r.gene_list) > 10:
                genes_str += f";...({len(r.gene_list)} total)"

            lines.append(
                separator.join(
                    [
                        r.go_id,
                        r.go_term.replace(separator, " "),
                        r.aspect,
                        f"{r.p_value:.2e}",
                        f"{r.fdr_adjusted_p:.2e}" if r.fdr_adjusted_p else "NA",
                        f"{r.fold_enrichment:.2f}" if r.fold_enrichment else "NA",
                        str(r.observed_count),
                        f"{r.expected_count:.2f}" if r.expected_count else "NA",
                        str(r.background_count),
                        genes_str,
                    ]
                )
            )

        return "\n".join(lines)

    # =========================================================================
    # Annotation Quality Assessment Methods
    # =========================================================================

    def assess_annotation_quality(
        self,
        gene_id: str,
    ) -> AnnotationQuality:
        """
        Assess the quality of GO annotations for a gene.

        Quality metrics include:
        - Total annotation count
        - Evidence type distribution (experimental vs computational)
        - Aspect coverage (BP, MF, CC)
        - Evidence diversity

        Args:
            gene_id: Gene identifier

        Returns:
            AnnotationQuality object with quality metrics
        """
        annotations = self.get_go_annotations(gene_id)

        if not annotations:
            return AnnotationQuality(gene_id=gene_id)

        # Count by evidence type
        experimental_codes = {
            "EXP",
            "IDA",
            "IPI",
            "IMP",
            "IGI",
            "IEP",
            "HTP",
            "HDA",
            "HMP",
            "HGI",
            "HEP",
        }
        curator_codes = {"TAS", "NAS", "IC"}

        experimental_count = sum(1 for a in annotations if a.evidence_code in experimental_codes)
        curator_count = sum(1 for a in annotations if a.evidence_code in curator_codes)
        computational_count = len(annotations) - experimental_count - curator_count

        # Count by aspect
        aspect_coverage = {}
        for a in annotations:
            aspect_coverage[a.aspect] = aspect_coverage.get(a.aspect, 0) + 1

        # Calculate evidence diversity (Shannon entropy)
        evidence_counts: Dict[str, int] = {}
        for a in annotations:
            evidence_counts[a.evidence_code] = evidence_counts.get(a.evidence_code, 0) + 1

        total = len(annotations)
        import math

        evidence_diversity = 0.0
        for count in evidence_counts.values():
            p = count / total
            if p > 0:
                evidence_diversity -= p * math.log2(p)

        # Calculate coverage score (0-1 based on aspect representation)
        coverage_score = len(aspect_coverage) / 3.0

        return AnnotationQuality(
            gene_id=gene_id,
            total_annotations=len(annotations),
            experimental_count=experimental_count,
            computational_count=computational_count,
            curator_count=curator_count,
            coverage_score=coverage_score,
            evidence_diversity=evidence_diversity,
            aspect_coverage=aspect_coverage,
        )

    def batch_assess_quality(
        self,
        gene_ids: List[str],
    ) -> Dict[str, AnnotationQuality]:
        """
        Assess annotation quality for multiple genes.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            Dict mapping gene ID to AnnotationQuality
        """
        return {gene_id: self.assess_annotation_quality(gene_id) for gene_id in gene_ids}

    def filter_by_evidence_quality(
        self,
        annotations: List[GOAnnotation],
        min_quality: str = "medium",
    ) -> List[GOAnnotation]:
        """
        Filter annotations by evidence quality level.

        Quality levels:
        - high: Only experimental evidence
        - medium: Experimental + curator statements
        - low: All evidence including IEA

        Args:
            annotations: List of GO annotations
            min_quality: Minimum quality level

        Returns:
            Filtered list of annotations
        """
        high_evidence = {
            "EXP",
            "IDA",
            "IPI",
            "IMP",
            "IGI",
            "IEP",
            "HTP",
            "HDA",
            "HMP",
            "HGI",
            "HEP",
        }
        medium_evidence = high_evidence | {"TAS", "NAS", "IC", "ISS", "ISO", "ISA", "ISM"}

        if min_quality == "high":
            return [a for a in annotations if a.evidence_code in high_evidence]
        elif min_quality == "medium":
            return [a for a in annotations if a.evidence_code in medium_evidence]
        else:
            return annotations

    # =========================================================================
    # Cross-Species Comparison Methods
    # =========================================================================

    def compare_species_annotations(
        self,
        species1: str,
        species2: str,
        go_term: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare GO annotations between two species.

        Args:
            species1: First species name
            species2: Second species name
            go_term: Optional GO term to focus comparison

        Returns:
            Dict with comparison statistics
        """
        # Get gene products for each species
        genes1 = self.search_annotations_by_species(species1)
        genes2 = self.search_annotations_by_species(species2)

        # Collect GO terms for each species
        terms1: Set[str] = set()
        terms2: Set[str] = set()

        for gene in genes1:
            for ann in gene.annotations:
                if go_term is None or ann.go_id == go_term:
                    terms1.add(ann.go_id)

        for gene in genes2:
            for ann in gene.annotations:
                if go_term is None or ann.go_id == go_term:
                    terms2.add(ann.go_id)

        # Calculate overlap
        shared_terms = terms1 & terms2
        unique_to_1 = terms1 - terms2
        unique_to_2 = terms2 - terms1

        # Jaccard similarity
        union = terms1 | terms2
        jaccard = len(shared_terms) / len(union) if union else 0.0

        return {
            "species1": species1,
            "species2": species2,
            "species1_genes": len(genes1),
            "species2_genes": len(genes2),
            "species1_terms": len(terms1),
            "species2_terms": len(terms2),
            "shared_terms": len(shared_terms),
            "unique_to_species1": len(unique_to_1),
            "unique_to_species2": len(unique_to_2),
            "jaccard_similarity": jaccard,
            "shared_term_ids": list(shared_terms)[:100],
        }

    def find_conserved_functions(
        self,
        species_list: List[str],
        min_species: int = 2,
    ) -> List[Dict[str, Any]]:
        """
        Find GO terms conserved across multiple species.

        Args:
            species_list: List of species to compare
            min_species: Minimum number of species for conservation

        Returns:
            List of conserved GO term info
        """
        # Collect terms per species
        species_terms: Dict[str, Set[str]] = {}

        for species in species_list:
            genes = self.search_annotations_by_species(species)
            species_terms[species] = set()
            for gene in genes:
                for ann in gene.annotations:
                    species_terms[species].add(ann.go_id)

        # Find terms present in min_species or more
        term_species_count: Dict[str, Set[str]] = {}
        for species, terms in species_terms.items():
            for term in terms:
                if term not in term_species_count:
                    term_species_count[term] = set()
                term_species_count[term].add(species)

        conserved = []
        for term, species_set in term_species_count.items():
            if len(species_set) >= min_species:
                conserved.append(
                    {
                        "go_id": term,
                        "species_count": len(species_set),
                        "species": list(species_set),
                        "conservation_score": len(species_set) / len(species_list),
                    }
                )

        return sorted(conserved, key=lambda x: x["conservation_score"], reverse=True)

    def get_species_functional_profile(
        self,
        species: str,
        aspect: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get a functional profile for a species based on GO annotations.

        Args:
            species: Species name
            aspect: Filter by GO aspect

        Returns:
            Dict with functional profile
        """
        genes = self.search_annotations_by_species(species, aspect=aspect)

        if not genes:
            return {"species": species, "error": "No annotations found"}

        # Count terms
        term_counts: Dict[str, int] = {}
        evidence_counts: Dict[str, int] = {}
        aspect_counts: Dict[str, int] = {"P": 0, "F": 0, "C": 0}

        for gene in genes:
            for ann in gene.annotations:
                term_counts[ann.go_id] = term_counts.get(ann.go_id, 0) + 1
                evidence_counts[ann.evidence_code] = evidence_counts.get(ann.evidence_code, 0) + 1
                if ann.aspect in aspect_counts:
                    aspect_counts[ann.aspect] += 1

        # Get top terms
        top_terms = sorted(term_counts.items(), key=lambda x: x[1], reverse=True)[:20]

        return {
            "species": species,
            "gene_count": len(genes),
            "total_annotations": sum(term_counts.values()),
            "unique_go_terms": len(term_counts),
            "aspect_distribution": aspect_counts,
            "evidence_distribution": evidence_counts,
            "top_go_terms": [{"go_id": t[0], "count": t[1]} for t in top_terms],
        }

    # =========================================================================
    # Protein Domain Methods
    # =========================================================================

    def get_domain_go_mapping(self) -> Dict[str, List[str]]:
        """
        Get mapping of protein domains to GO terms.

        Returns commonly used InterPro domain to GO mappings
        for agricultural species proteins.

        Returns:
            Dict mapping domain IDs to GO term lists
        """
        # Common domain-GO mappings for agricultural proteins
        return {
            "IPR000719": ["GO:0004672", "GO:0006468"],  # Protein kinase
            "IPR001245": ["GO:0004713", "GO:0006468"],  # Serine-threonine kinase
            "IPR001849": ["GO:0008233", "GO:0006508"],  # Peptidase
            "IPR002290": ["GO:0004713"],  # Serine/threonine protein kinase
            "IPR000504": ["GO:0003723"],  # RNA recognition motif
            "IPR001680": ["GO:0005515"],  # WD40 repeat
            "IPR000008": ["GO:0043167"],  # C2 domain
            "IPR001478": ["GO:0008270"],  # PDZ domain
            "IPR001452": ["GO:0005543"],  # SH3 domain
            "IPR000980": ["GO:0005515"],  # SH2 domain
            "IPR001611": ["GO:0005515"],  # Leucine-rich repeat
            "IPR002126": ["GO:0019904"],  # Cadherin domain
            "IPR011009": ["GO:0003824"],  # Protein kinase-like domain
            "IPR002110": ["GO:0005515"],  # Ankyrin repeat
            "IPR001841": ["GO:0008270"],  # Zinc finger
        }

    def predict_go_from_domains(
        self,
        domains: List[ProteinDomain],
    ) -> List[GOAnnotation]:
        """
        Predict GO annotations from protein domains.

        Uses InterPro domain-GO mappings to predict functional annotations.

        Args:
            domains: List of protein domains

        Returns:
            List of predicted GOAnnotation objects
        """
        domain_go_map = self.get_domain_go_mapping()
        predictions = []

        for domain in domains:
            domain_id = domain.domain_id
            if domain_id in domain_go_map:
                for go_id in domain_go_map[domain_id]:
                    predictions.append(
                        GOAnnotation(
                            go_id=go_id,
                            go_term="",  # Term name not available in mapping
                            aspect="F" if "activity" in go_id else "P",  # Heuristic
                            evidence_code="IEA",  # Inferred from Electronic Annotation
                            with_from=f"InterPro:{domain_id}",
                            assigned_by="AgBase-DomainMapping",
                        )
                    )

        return predictions

    # =========================================================================
    # Batch Query Methods
    # =========================================================================

    def batch_get_gene_products(
        self,
        gene_ids: List[str],
        include_quality: bool = False,
    ) -> Dict[str, Optional[GeneProduct]]:
        """
        Get gene products for multiple genes efficiently.

        Args:
            gene_ids: List of gene identifiers
            include_quality: Whether to include quality assessment

        Returns:
            Dict mapping gene ID to GeneProduct (or None if not found)
        """
        results = {}

        # First check local store
        missing_ids = []
        for gene_id in gene_ids:
            if gene_id in self._annotation_store:
                results[gene_id] = self._annotation_store[gene_id]
            else:
                missing_ids.append(gene_id)

        # Batch fetch missing annotations
        if missing_ids:
            batch_annotations = self.get_go_annotations_batch(missing_ids)
            for gene_id, annotations in batch_annotations.items():
                if annotations:
                    gene_product = GeneProduct(
                        gene_id=gene_id,
                        gene_symbol=annotations[0].gene_symbol if annotations else None,
                        taxon_id=annotations[0].taxon_id if annotations else None,
                        annotations=annotations,
                    )
                    self._annotation_store[gene_id] = gene_product
                    results[gene_id] = gene_product
                else:
                    results[gene_id] = None

        return results

    def batch_search_terms(
        self,
        go_ids: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, List[GOAnnotation]]:
        """
        Search for annotations matching multiple GO terms.

        Args:
            go_ids: List of GO term IDs
            species: Optional species filter

        Returns:
            Dict mapping GO ID to list of matching annotations
        """
        results = {}
        for go_id in go_ids:
            results[go_id] = self.search_by_go_term(
                go_id=go_id,
                species=species,
            )
        return results

    # =========================================================================
    # Statistics and Summary Methods
    # =========================================================================

    def get_annotation_statistics(
        self,
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get statistics about loaded annotations.

        Args:
            species: Filter by species

        Returns:
            Dict with annotation statistics
        """
        taxon_id = None
        if species:
            taxon_id = self.get_taxon_id(species)

        total_genes = 0
        total_annotations = 0
        aspect_counts = {"P": 0, "F": 0, "C": 0}
        evidence_counts: Dict[str, int] = {}
        species_counts: Dict[int, int] = {}

        for gene_product in self._annotation_store.values():
            if taxon_id and gene_product.taxon_id != taxon_id:
                continue

            total_genes += 1

            for ann in gene_product.annotations:
                total_annotations += 1

                # Count by aspect
                if ann.aspect in aspect_counts:
                    aspect_counts[ann.aspect] += 1

                # Count by evidence code
                evidence_counts[ann.evidence_code] = evidence_counts.get(ann.evidence_code, 0) + 1

                # Count by species
                if ann.taxon_id:
                    species_counts[ann.taxon_id] = species_counts.get(ann.taxon_id, 0) + 1

        return {
            "total_genes": total_genes,
            "total_annotations": total_annotations,
            "annotations_by_aspect": {
                "biological_process": aspect_counts["P"],
                "molecular_function": aspect_counts["F"],
                "cellular_component": aspect_counts["C"],
            },
            "annotations_by_evidence": evidence_counts,
            "annotations_by_species": species_counts,
            "cache_stats": self.cache.stats() if self.cache else None,
        }

    def summarize_gene_functions(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Get a summary of functional annotations for a gene.

        Args:
            gene_id: Gene or protein identifier

        Returns:
            Dict with function summary
        """
        gene_product = self.get_gene_product(gene_id)

        if not gene_product:
            return {
                "gene_id": gene_id,
                "found": False,
                "message": "No annotations found",
            }

        return {
            "gene_id": gene_id,
            "found": True,
            "gene_symbol": gene_product.gene_symbol,
            "species": gene_product.species_name,
            "taxon_id": gene_product.taxon_id,
            "total_annotations": len(gene_product.annotations),
            "biological_processes": [
                {"go_id": a.go_id, "term": a.go_term, "evidence": a.evidence_code}
                for a in gene_product.biological_process_annotations
            ],
            "molecular_functions": [
                {"go_id": a.go_id, "term": a.go_term, "evidence": a.evidence_code}
                for a in gene_product.molecular_function_annotations
            ],
            "cellular_components": [
                {"go_id": a.go_id, "term": a.go_term, "evidence": a.evidence_code}
                for a in gene_product.cellular_component_annotations
            ],
        }

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def clear_annotation_store(self):
        """Clear the local annotation store."""
        self._annotation_store.clear()
        logger.info("Annotation store cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("AgBase client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    # =========================================================================
    # Additional Export Methods
    # =========================================================================

    def export_to_obo(
        self,
        annotations: List[GOAnnotation],
        include_definitions: bool = False,
    ) -> str:
        """
        Export GO terms to OBO format.

        OBO is the standard format for ontology terms.

        Args:
            annotations: List of GO annotations
            include_definitions: Whether to include term definitions

        Returns:
            OBO format string
        """
        # Get unique GO terms
        go_terms = {}
        for ann in annotations:
            if ann.go_id not in go_terms:
                go_terms[ann.go_id] = {
                    "id": ann.go_id,
                    "name": ann.go_term if ann.go_term else "Unknown",
                    "namespace": ann.aspect_name,
                }

        lines = [
            "format-version: 1.4",
            f"date: {datetime.now().strftime('%d:%m:%Y %H:%M')}",
            "ontology: go",
            "remark: Exported from AgBase",
            "",
        ]

        for term_id, term_info in go_terms.items():
            lines.append("[Term]")
            lines.append(f"id: {term_id}")
            lines.append(f"name: {term_info['name']}")
            lines.append(f"namespace: {term_info['namespace']}")
            lines.append("")

        return "\n".join(lines)

    def export_to_tsv(
        self,
        gene_ids: Optional[List[str]] = None,
        species: Optional[str] = None,
        columns: Optional[List[str]] = None,
    ) -> str:
        """
        Export annotations to TSV format.

        Args:
            gene_ids: Optional specific gene IDs to export
            species: Optional species filter
            columns: Optional column selection

        Returns:
            TSV format string
        """
        if columns is None:
            columns = [
                "gene_id",
                "gene_symbol",
                "go_id",
                "go_term",
                "aspect",
                "evidence_code",
                "taxon_id",
                "db_reference",
            ]

        taxon_id = self.get_taxon_id(species) if species else None

        lines = ["\t".join(columns)]

        for gene_id, gene_product in self._annotation_store.items():
            if gene_ids and gene_id not in gene_ids:
                continue
            if taxon_id and gene_product.taxon_id != taxon_id:
                continue

            for ann in gene_product.annotations:
                row = []
                for col in columns:
                    if col == "gene_id":
                        row.append(ann.gene_id or "")
                    elif col == "gene_symbol":
                        row.append(ann.gene_symbol or "")
                    elif col == "go_id":
                        row.append(ann.go_id)
                    elif col == "go_term":
                        row.append(ann.go_term or "")
                    elif col == "aspect":
                        row.append(ann.aspect)
                    elif col == "aspect_name":
                        row.append(ann.aspect_name)
                    elif col == "evidence_code":
                        row.append(ann.evidence_code)
                    elif col == "evidence_description":
                        row.append(ann.evidence_description)
                    elif col == "taxon_id":
                        row.append(str(ann.taxon_id) if ann.taxon_id else "")
                    elif col == "db_reference":
                        row.append(ann.db_reference or "")
                    elif col == "date":
                        row.append(ann.date or "")
                    elif col == "assigned_by":
                        row.append(ann.assigned_by or "")
                    else:
                        row.append("")
                lines.append("\t".join(row))

        return "\n".join(lines)

    def export_gene_list(
        self,
        species: Optional[str] = None,
        format: str = "simple",
    ) -> str:
        """
        Export list of annotated genes.

        Args:
            species: Optional species filter
            format: Output format ('simple', 'detailed', 'json')

        Returns:
            Gene list string
        """
        taxon_id = self.get_taxon_id(species) if species else None

        genes = []
        for gene_id, gene_product in self._annotation_store.items():
            if taxon_id and gene_product.taxon_id != taxon_id:
                continue
            genes.append(gene_product)

        if format == "json":
            return json.dumps(
                [
                    {
                        "gene_id": g.gene_id,
                        "gene_symbol": g.gene_symbol,
                        "annotation_count": len(g.annotations),
                    }
                    for g in genes
                ],
                indent=2,
            )

        elif format == "detailed":
            lines = ["gene_id\tgene_symbol\tbp_count\tmf_count\tcc_count\ttotal"]
            for g in genes:
                bp = len(g.biological_process_annotations)
                mf = len(g.molecular_function_annotations)
                cc = len(g.cellular_component_annotations)
                lines.append(
                    f"{g.gene_id}\t{g.gene_symbol or ''}\t{bp}\t{mf}\t{cc}\t{len(g.annotations)}"
                )
            return "\n".join(lines)

        else:  # simple
            return "\n".join(g.gene_id for g in genes)

    def export_for_david(
        self,
        gene_ids: List[str],
    ) -> str:
        """
        Export gene list in format suitable for DAVID enrichment analysis.

        Args:
            gene_ids: List of gene identifiers

        Returns:
            DAVID-compatible gene list
        """
        return "\n".join(gene_ids)

    def export_for_gprofiler(
        self,
        gene_ids: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Prepare input for g:Profiler enrichment analysis.

        Args:
            gene_ids: List of gene identifiers
            species: Species for analysis

        Returns:
            Dict suitable for g:Profiler API
        """
        organism = None
        if species:
            # Map to g:Profiler organism codes
            organism_map = {
                "cattle": "btaurus",
                "pig": "sscrofa",
                "chicken": "ggallus",
                "horse": "ecaballus",
                "sheep": "oaries",
                "goat": "chircus",
                "dog": "cfamiliaris",
                "cat": "fcatus",
                "human": "hsapiens",
                "mouse": "mmusculus",
            }
            species_lower = species.lower()
            organism = organism_map.get(species_lower, species_lower)

        return {
            "query": gene_ids,
            "organism": organism,
            "sources": ["GO:BP", "GO:MF", "GO:CC"],
            "user_threshold": 0.05,
            "all_results": False,
        }

    # =========================================================================
    # Pathway Integration Methods
    # =========================================================================

    def get_kegg_pathways_for_species(
        self,
        species: str,
    ) -> List[Pathway]:
        """
        Get KEGG pathways available for a species.

        Note: This provides a static mapping of common agricultural pathways.
        For real-time KEGG data, use the KEGG API directly.

        Args:
            species: Species name

        Returns:
            List of Pathway objects
        """
        # KEGG organism codes for agricultural species
        kegg_codes = {
            "cattle": "bta",
            "pig": "ssc",
            "chicken": "gga",
            "horse": "ecb",
            "sheep": "oar",
            "goat": "chi",
            "dog": "cfa",
            "cat": "fca",
            "human": "hsa",
        }

        species_lower = species.lower()
        kegg_code = kegg_codes.get(species_lower)

        if not kegg_code:
            return []

        # Common agricultural pathways
        pathways = [
            Pathway(f"{kegg_code}01100", "Metabolic pathways", "KEGG", species),
            Pathway(f"{kegg_code}01110", "Biosynthesis of secondary metabolites", "KEGG", species),
            Pathway(f"{kegg_code}03010", "Ribosome", "KEGG", species),
            Pathway(f"{kegg_code}03040", "Spliceosome", "KEGG", species),
            Pathway(f"{kegg_code}04010", "MAPK signaling pathway", "KEGG", species),
            Pathway(f"{kegg_code}04110", "Cell cycle", "KEGG", species),
            Pathway(f"{kegg_code}04141", "Protein processing in ER", "KEGG", species),
            Pathway(f"{kegg_code}04142", "Lysosome", "KEGG", species),
            Pathway(f"{kegg_code}04144", "Endocytosis", "KEGG", species),
            Pathway(f"{kegg_code}04510", "Focal adhesion", "KEGG", species),
            Pathway(f"{kegg_code}04512", "ECM-receptor interaction", "KEGG", species),
            Pathway(f"{kegg_code}04610", "Complement and coagulation cascades", "KEGG", species),
            Pathway(f"{kegg_code}04612", "Antigen processing and presentation", "KEGG", species),
            Pathway(f"{kegg_code}04620", "Toll-like receptor signaling", "KEGG", species),
            Pathway(f"{kegg_code}04910", "Insulin signaling pathway", "KEGG", species),
        ]

        # Add URLs
        for p in pathways:
            p.url = f"https://www.kegg.jp/pathway/{p.pathway_id}"

        return pathways

    def get_go_to_pathway_mapping(self) -> Dict[str, List[str]]:
        """
        Get mapping from GO terms to KEGG pathways.

        Returns commonly used mappings between GO biological processes
        and KEGG pathways.

        Returns:
            Dict mapping GO IDs to pathway IDs
        """
        return {
            "GO:0006915": ["map04210", "map04115"],  # Apoptosis
            "GO:0007049": ["map04110", "map04114"],  # Cell cycle
            "GO:0006955": ["map04610", "map04612"],  # Immune response
            "GO:0006950": ["map04141", "map04010"],  # Stress response
            "GO:0008152": ["map01100", "map01110"],  # Metabolic process
            "GO:0006412": ["map03010", "map03013"],  # Translation
            "GO:0006351": ["map03020", "map03022"],  # Transcription
            "GO:0007165": ["map04010", "map04020"],  # Signal transduction
            "GO:0016310": ["map04150", "map04151"],  # Phosphorylation
            "GO:0006629": ["map00061", "map00071"],  # Lipid metabolic process
        }

    # =========================================================================
    # Ortholog Support Methods
    # =========================================================================

    def find_orthologs(
        self,
        gene_id: str,
        target_species: str,
        source_species: Optional[str] = None,
    ) -> List[OrthologInfo]:
        """
        Find orthologous genes in target species.

        Note: This is a placeholder that returns empty results.
        For actual ortholog data, integrate with OrthoDB, OMA, or Ensembl Compara.

        Args:
            gene_id: Source gene identifier
            target_species: Target species name
            source_species: Optional source species name

        Returns:
            List of OrthologInfo objects
        """
        logger.info(
            f"Ortholog search for {gene_id} -> {target_species}. "
            f"For actual ortholog data, use OrthoDB or Ensembl Compara APIs."
        )
        return []

    def transfer_annotations_by_orthology(
        self,
        gene_id: str,
        source_species: str,
        target_species: str,
        min_identity: float = 80.0,
    ) -> List[GOAnnotation]:
        """
        Transfer GO annotations from orthologous genes.

        This simulates orthology-based annotation transfer.
        Annotations transferred this way should use ISO evidence code.

        Args:
            gene_id: Target gene to annotate
            source_species: Species with known annotations
            target_species: Species to annotate
            min_identity: Minimum sequence identity for transfer

        Returns:
            List of transferred GOAnnotation objects
        """
        # Get orthologs
        orthologs = self.find_orthologs(gene_id, source_species, target_species)

        transferred = []
        for ortholog in orthologs:
            if ortholog.identity_percent and ortholog.identity_percent >= min_identity:
                # Get annotations for ortholog
                source_annotations = self.get_go_annotations(ortholog.ortholog_id)
                for ann in source_annotations:
                    # Only transfer experimental or high-quality evidence
                    if ann.is_experimental:
                        transferred.append(
                            GOAnnotation(
                                go_id=ann.go_id,
                                go_term=ann.go_term,
                                aspect=ann.aspect,
                                evidence_code="ISO",  # Inferred from Sequence Orthology
                                gene_id=gene_id,
                                with_from=f"{ortholog.ortholog_id}",
                                assigned_by="AgBase-OrthologyTransfer",
                            )
                        )

        return transferred

    def get_ortholog_annotation_summary(
        self,
        gene_id: str,
        species_list: List[str],
    ) -> Dict[str, Any]:
        """
        Get summary of annotations across orthologous genes.

        Args:
            gene_id: Gene identifier
            species_list: List of species to check

        Returns:
            Dict with ortholog annotation summary
        """
        summary = {
            "gene_id": gene_id,
            "species_annotations": {},
            "shared_terms": set(),
            "total_unique_terms": set(),
        }

        for species in species_list:
            orthologs = self.find_orthologs(gene_id, species)
            species_terms = set()

            for ortholog in orthologs:
                annotations = self.get_go_annotations(ortholog.ortholog_id)
                for ann in annotations:
                    species_terms.add(ann.go_id)
                    summary["total_unique_terms"].add(ann.go_id)

            summary["species_annotations"][species] = {
                "ortholog_count": len(orthologs),
                "term_count": len(species_terms),
                "terms": list(species_terms),
            }

        # Find shared terms
        if summary["species_annotations"]:
            term_sets = [set(v["terms"]) for v in summary["species_annotations"].values()]
            if term_sets:
                summary["shared_terms"] = term_sets[0]
                for ts in term_sets[1:]:
                    summary["shared_terms"] &= ts

        # Convert sets to lists for JSON serialization
        summary["shared_terms"] = list(summary["shared_terms"])
        summary["total_unique_terms"] = list(summary["total_unique_terms"])

        return summary

    # =========================================================================
    # Functional Clustering Methods
    # =========================================================================

    def cluster_genes_by_function(
        self,
        gene_ids: List[str],
        similarity_threshold: float = 0.3,
    ) -> List[FunctionalCluster]:
        """
        Cluster genes based on functional similarity.

        Uses Jaccard similarity of GO annotations to cluster genes.

        Args:
            gene_ids: List of gene identifiers
            similarity_threshold: Minimum similarity for clustering

        Returns:
            List of FunctionalCluster objects
        """
        # Get annotations for all genes
        gene_terms: Dict[str, Set[str]] = {}
        for gene_id in gene_ids:
            annotations = self.get_go_annotations(gene_id)
            gene_terms[gene_id] = {a.go_id for a in annotations}

        # Simple greedy clustering
        unclustered = set(gene_ids)
        clusters = []
        cluster_id = 0

        while unclustered:
            # Start new cluster with first unclustered gene
            seed = next(iter(unclustered))
            unclustered.remove(seed)

            cluster_genes = [seed]
            cluster_terms = gene_terms[seed].copy()

            # Add similar genes
            for gene_id in list(unclustered):
                gene_term_set = gene_terms[gene_id]
                if not gene_term_set and not cluster_terms:
                    continue

                # Calculate Jaccard similarity
                intersection = len(cluster_terms & gene_term_set)
                union = len(cluster_terms | gene_term_set)
                similarity = intersection / union if union > 0 else 0

                if similarity >= similarity_threshold:
                    cluster_genes.append(gene_id)
                    cluster_terms |= gene_term_set
                    unclustered.remove(gene_id)

            # Find representative term (most common)
            term_counts: Dict[str, int] = {}
            for gene_id in cluster_genes:
                for term in gene_terms[gene_id]:
                    term_counts[term] = term_counts.get(term, 0) + 1

            representative_term = None
            representative_go_id = None
            if term_counts:
                representative_go_id = max(term_counts, key=term_counts.get)

            clusters.append(
                FunctionalCluster(
                    cluster_id=f"cluster_{cluster_id}",
                    representative_go_id=representative_go_id,
                    gene_count=len(cluster_genes),
                    gene_ids=cluster_genes,
                    enriched_terms=list(cluster_terms)[:10],
                )
            )

            cluster_id += 1

        return clusters

    def get_functional_similarity(
        self,
        gene_id1: str,
        gene_id2: str,
        method: str = "jaccard",
    ) -> float:
        """
        Calculate functional similarity between two genes.

        Args:
            gene_id1: First gene identifier
            gene_id2: Second gene identifier
            method: Similarity method ('jaccard', 'overlap', 'dice')

        Returns:
            Similarity score (0-1)
        """
        ann1 = self.get_go_annotations(gene_id1)
        ann2 = self.get_go_annotations(gene_id2)

        terms1 = {a.go_id for a in ann1}
        terms2 = {a.go_id for a in ann2}

        if not terms1 or not terms2:
            return 0.0

        intersection = len(terms1 & terms2)

        if method == "jaccard":
            union = len(terms1 | terms2)
            return intersection / union if union > 0 else 0.0

        elif method == "overlap":
            min_size = min(len(terms1), len(terms2))
            return intersection / min_size if min_size > 0 else 0.0

        elif method == "dice":
            total = len(terms1) + len(terms2)
            return (2 * intersection) / total if total > 0 else 0.0

        return 0.0

    def get_pairwise_similarities(
        self,
        gene_ids: List[str],
        method: str = "jaccard",
    ) -> Dict[Tuple[str, str], float]:
        """
        Calculate pairwise functional similarities for a gene list.

        Args:
            gene_ids: List of gene identifiers
            method: Similarity method

        Returns:
            Dict mapping gene pairs to similarity scores
        """
        similarities = {}

        for i, gene1 in enumerate(gene_ids):
            for gene2 in gene_ids[i + 1 :]:
                sim = self.get_functional_similarity(gene1, gene2, method)
                similarities[(gene1, gene2)] = sim

        return similarities

    # =========================================================================
    # Annotation Consistency Methods
    # =========================================================================

    def check_annotation_consistency(
        self,
        gene_id: str,
    ) -> Dict[str, Any]:
        """
        Check consistency of GO annotations for a gene.

        Identifies potential issues like:
        - Conflicting annotations (e.g., positive and negative regulation)
        - Missing parent terms
        - Obsolete terms

        Args:
            gene_id: Gene identifier

        Returns:
            Dict with consistency report
        """
        annotations = self.get_go_annotations(gene_id)

        if not annotations:
            return {"gene_id": gene_id, "status": "no_annotations"}

        issues = []
        warnings = []

        # Check for conflicting qualifiers
        go_id_qualifiers: Dict[str, Set[str]] = {}
        for ann in annotations:
            if ann.go_id not in go_id_qualifiers:
                go_id_qualifiers[ann.go_id] = set()
            if ann.qualifier:
                go_id_qualifiers[ann.go_id].add(ann.qualifier)

        for go_id, qualifiers in go_id_qualifiers.items():
            if "NOT" in qualifiers and len(qualifiers) > 1:
                issues.append(f"Conflicting qualifiers for {go_id}: {qualifiers}")

        # Check for duplicate annotations with different evidence
        go_id_evidence: Dict[str, Set[str]] = {}
        for ann in annotations:
            if ann.go_id not in go_id_evidence:
                go_id_evidence[ann.go_id] = set()
            go_id_evidence[ann.go_id].add(ann.evidence_code)

        for go_id, evidence_set in go_id_evidence.items():
            if len(evidence_set) > 3:
                warnings.append(f"Multiple evidence codes for {go_id}: {evidence_set}")

        # Check aspect consistency
        aspect_counts = {}
        for ann in annotations:
            aspect_counts[ann.aspect] = aspect_counts.get(ann.aspect, 0) + 1

        if len(aspect_counts) == 1 and len(annotations) > 5:
            warnings.append(f"Annotations only in one aspect: {list(aspect_counts.keys())[0]}")

        return {
            "gene_id": gene_id,
            "annotation_count": len(annotations),
            "unique_go_terms": len(set(a.go_id for a in annotations)),
            "issues": issues,
            "warnings": warnings,
            "is_consistent": len(issues) == 0,
        }

    def validate_annotations(
        self,
        annotations: List[GOAnnotation],
    ) -> Dict[str, Any]:
        """
        Validate a set of GO annotations.

        Args:
            annotations: List of GO annotations to validate

        Returns:
            Dict with validation report
        """
        valid = []
        invalid = []
        warnings = []

        for ann in annotations:
            issues = []

            # Check GO ID format
            if not re.match(r"GO:\d{7}", ann.go_id):
                issues.append(f"Invalid GO ID format: {ann.go_id}")

            # Check evidence code
            if ann.evidence_code not in EVIDENCE_CODES:
                issues.append(f"Unknown evidence code: {ann.evidence_code}")

            # Check aspect
            if ann.aspect not in ("P", "F", "C"):
                issues.append(f"Invalid aspect: {ann.aspect}")

            if issues:
                invalid.append({"annotation": ann.to_dict(), "issues": issues})
            else:
                valid.append(ann)

        return {
            "total": len(annotations),
            "valid_count": len(valid),
            "invalid_count": len(invalid),
            "invalid_annotations": invalid,
            "warnings": warnings,
        }

    # =========================================================================
    # Database Summary Methods
    # =========================================================================

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get summary of the local annotation database.

        Returns:
            Dict with database summary statistics
        """
        total_genes = len(self._annotation_store)
        total_annotations = sum(len(gp.annotations) for gp in self._annotation_store.values())

        species_counts: Dict[int, int] = {}
        aspect_counts = {"P": 0, "F": 0, "C": 0}
        evidence_counts: Dict[str, int] = {}

        for gene_product in self._annotation_store.values():
            if gene_product.taxon_id:
                species_counts[gene_product.taxon_id] = (
                    species_counts.get(gene_product.taxon_id, 0) + 1
                )

            for ann in gene_product.annotations:
                if ann.aspect in aspect_counts:
                    aspect_counts[ann.aspect] += 1
                evidence_counts[ann.evidence_code] = evidence_counts.get(ann.evidence_code, 0) + 1

        # Map taxon IDs to species names
        species_summary = {}
        for taxon_id, count in species_counts.items():
            for name, info in AGRICULTURAL_SPECIES.items():
                if info["taxon_id"] == taxon_id:
                    species_summary[info["scientific_name"]] = count
                    break

        return {
            "total_genes": total_genes,
            "total_annotations": total_annotations,
            "species_distribution": species_summary,
            "aspect_distribution": {
                "biological_process": aspect_counts["P"],
                "molecular_function": aspect_counts["F"],
                "cellular_component": aspect_counts["C"],
            },
            "evidence_distribution": evidence_counts,
            "cache_stats": self.cache.stats() if self.cache else None,
            "supported_species_count": len(
                set(info["taxon_id"] for info in AGRICULTURAL_SPECIES.values())
            ),
        }

    def get_species_summary(self, species: str) -> Dict[str, Any]:
        """
        Get detailed summary for a specific species.

        Args:
            species: Species name

        Returns:
            Dict with species-specific summary
        """
        species_info = self.get_species_info(species)
        if not species_info:
            return {"error": f"Unknown species: {species}"}

        genes = self.search_annotations_by_species(species)

        if not genes:
            return {
                "species": species,
                "scientific_name": species_info.scientific_name,
                "taxon_id": species_info.taxon_id,
                "gene_count": 0,
                "message": "No annotations loaded for this species",
            }

        total_annotations = sum(len(g.annotations) for g in genes)
        aspect_counts = {"P": 0, "F": 0, "C": 0}
        evidence_counts: Dict[str, int] = {}
        unique_terms: Set[str] = set()

        for gene in genes:
            for ann in gene.annotations:
                if ann.aspect in aspect_counts:
                    aspect_counts[ann.aspect] += 1
                evidence_counts[ann.evidence_code] = evidence_counts.get(ann.evidence_code, 0) + 1
                unique_terms.add(ann.go_id)

        # Calculate statistics
        avg_annotations_per_gene = total_annotations / len(genes) if genes else 0
        experimental_count = sum(
            1 for code in evidence_counts if code in {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP"}
        )

        return {
            "species": species,
            "scientific_name": species_info.scientific_name,
            "taxon_id": species_info.taxon_id,
            "gene_count": len(genes),
            "annotation_count": total_annotations,
            "unique_go_terms": len(unique_terms),
            "avg_annotations_per_gene": round(avg_annotations_per_gene, 2),
            "aspect_distribution": aspect_counts,
            "evidence_distribution": evidence_counts,
            "experimental_annotation_count": experimental_count,
            "recommended_database": self.get_recommended_database(species).value,
        }


# =============================================================================
# Convenience Functions
# =============================================================================


def get_agbase_client(**kwargs) -> AgBaseClient:
    """
    Get an AgBase client with default configuration.

    Returns:
        Configured AgBaseClient instance
    """
    return AgBaseClient(**kwargs)


def get_go_annotations(
    gene_id: str,
    species: Optional[str] = None,
) -> List[GOAnnotation]:
    """
    Convenience function to get GO annotations for a gene.

    Args:
        gene_id: Gene or protein identifier
        species: Optional species filter

    Returns:
        List of GOAnnotation objects
    """
    with get_agbase_client() as client:
        taxon_id = client.get_taxon_id(species) if species else None
        return client.get_go_annotations(gene_id, taxon_id=taxon_id)


def list_agricultural_species() -> List[Dict[str, Any]]:
    """
    List supported agricultural species.

    Returns:
        List of species info dictionaries
    """
    with get_agbase_client() as client:
        return [s.to_dict() for s in client.get_supported_species()]


def batch_annotate(
    gene_ids: List[str],
    species: Optional[str] = None,
) -> Dict[str, List[GOAnnotation]]:
    """
    Get GO annotations for multiple genes efficiently.

    Args:
        gene_ids: List of gene identifiers
        species: Optional species filter

    Returns:
        Dict mapping gene IDs to annotation lists
    """
    with get_agbase_client() as client:
        taxon_id = client.get_taxon_id(species) if species else None
        return client.get_go_annotations_batch(gene_ids, taxon_id=taxon_id)


def get_go_slim_summary(
    gene_ids: List[str],
    aspect: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Get GO Slim functional summary for a gene list.

    Args:
        gene_ids: List of gene identifiers
        aspect: Filter by GO aspect (P, F, or C)

    Returns:
        Dict with GO Slim summary
    """
    with get_agbase_client() as client:
        return client.get_slim_summary(gene_ids, aspect=aspect)


def calculate_functional_similarity(
    gene_id1: str,
    gene_id2: str,
    method: str = "jaccard",
) -> float:
    """
    Calculate functional similarity between two genes.

    Args:
        gene_id1: First gene identifier
        gene_id2: Second gene identifier
        method: Similarity method ('jaccard', 'overlap', 'dice')

    Returns:
        Similarity score (0-1)
    """
    with get_agbase_client() as client:
        return client.get_functional_similarity(gene_id1, gene_id2, method)


def assess_annotation_quality(gene_id: str) -> Dict[str, Any]:
    """
    Assess the quality of GO annotations for a gene.

    Args:
        gene_id: Gene identifier

    Returns:
        Quality assessment dict
    """
    with get_agbase_client() as client:
        quality = client.assess_annotation_quality(gene_id)
        return quality.to_dict()


def prepare_for_enrichment(
    gene_ids: List[str],
    background_ids: Optional[List[str]] = None,
) -> Dict[str, Any]:
    """
    Prepare gene annotation data for enrichment analysis.

    Args:
        gene_ids: Study gene set
        background_ids: Optional background gene set

    Returns:
        Dict with data for enrichment tools
    """
    with get_agbase_client() as client:
        return client.prepare_enrichment_input(gene_ids, background_ids)


def export_annotations_gaf(
    gene_ids: Optional[List[str]] = None,
    species: Optional[str] = None,
) -> str:
    """
    Export annotations in GAF format.

    Args:
        gene_ids: Optional gene IDs to export
        species: Optional species filter

    Returns:
        GAF format string
    """
    with get_agbase_client() as client:
        return client.export_to_gaf(gene_ids=gene_ids, species=species)


def compare_species_functions(
    species1: str,
    species2: str,
) -> Dict[str, Any]:
    """
    Compare functional annotations between two species.

    Args:
        species1: First species
        species2: Second species

    Returns:
        Comparison results dict
    """
    with get_agbase_client() as client:
        return client.compare_species_annotations(species1, species2)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("AgBase Client - Comprehensive Test")
    print("=" * 70)

    with get_agbase_client() as client:
        # Test 1: List supported species
        print("\n1. Supported agricultural species:")
        species_list = client.get_supported_species()
        for sp in species_list[:10]:
            print(f"   - {sp.common_name}: {sp.scientific_name} (taxon: {sp.taxon_id})")

        # Test 2: Get species info
        print("\n2. Species information and recommended databases:")
        for species_name in ["cattle", "chicken", "pig", "sheep", "horse"]:
            info = client.get_species_info(species_name)
            if info:
                db = client.get_recommended_database(species_name)
                print(f"   {species_name}: {info.scientific_name} -> {db.value}")

        # Test 3: GO Slim terms
        print("\n3. GO Slim terms (biological process):")
        slim_terms = client.get_go_slim_terms(aspect="P")
        for term in slim_terms[:5]:
            print(f"   {term.go_id}: {term.go_term}")

        # Test 4: Generate GOanna Docker command
        print("\n4. GOanna Docker command example:")
        cmd = client.get_goanna_docker_command(
            input_fasta="/data/proteins.fasta",
            output_dir="/data/output",
            database=AgBaseDatabase.MAMMALS,
            e_value=1e-10,
            identity=80.0,
        )
        print(f"   {cmd}")

        # Test 5: Domain-GO mapping
        print("\n5. Protein domain to GO term mappings:")
        domain_map = client.get_domain_go_mapping()
        for domain_id, go_terms in list(domain_map.items())[:3]:
            print(f"   {domain_id}: {', '.join(go_terms)}")

        # Test 6: KEGG pathways for cattle
        print("\n6. KEGG pathways for cattle:")
        pathways = client.get_kegg_pathways_for_species("cattle")
        for pathway in pathways[:5]:
            print(f"   {pathway.pathway_id}: {pathway.pathway_name}")

        # Test 7: Evidence codes
        print("\n7. GO evidence codes (experimental vs computational):")
        print("   Experimental codes (high confidence):")
        for code in ["EXP", "IDA", "IPI", "IMP"]:
            print(f"     {code}: {EVIDENCE_CODES.get(code, 'Unknown')}")
        print("   Computational codes:")
        for code in ["ISS", "ISO", "IEA"]:
            print(f"     {code}: {EVIDENCE_CODES.get(code, 'Unknown')}")

        # Test 8: Database summary
        print("\n8. Database summary:")
        summary = client.get_database_summary()
        print(f"   Total genes loaded: {summary['total_genes']}")
        print(f"   Total annotations: {summary['total_annotations']}")
        print(f"   Supported species: {summary['supported_species_count']}")

        # Test 9: GO-to-Pathway mapping
        print("\n9. GO term to KEGG pathway mappings:")
        go_pathway_map = client.get_go_to_pathway_mapping()
        for go_id, pathways in list(go_pathway_map.items())[:3]:
            print(f"   {go_id}: {', '.join(pathways)}")

        # Test 10: Export formats
        print("\n10. Available export formats:")
        print("   - GAF (Gene Association Format) - export_to_gaf()")
        print("   - TSV (Tab-separated values) - export_to_tsv()")
        print("   - OBO (Ontology format) - export_to_obo()")
        print("   - DAVID format - export_for_david()")
        print("   - g:Profiler format - export_for_gprofiler()")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
    print("\nCapabilities demonstrated:")
    print("  - Species information and taxonomy lookup")
    print("  - GO annotation retrieval and batch queries")
    print("  - GO Slim categorization")
    print("  - Enrichment analysis support")
    print("  - Annotation quality assessment")
    print("  - Cross-species comparison")
    print("  - Functional clustering")
    print("  - Multiple export formats")
    print("  - Pathway integration")
    print("\nFor actual BLAST-based GO annotation transfer, use the GOanna")
    print("Docker container (agbase/goanna:2.3) or visit https://agbase.arizona.edu")
