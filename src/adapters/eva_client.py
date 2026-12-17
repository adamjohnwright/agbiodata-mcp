"""
European Variation Archive (EVA) REST API Client.

This module provides a client for querying the European Variation Archive (EVA)
REST API for genetic variation data.

EVA provides:
- Genetic variation data (SNPs, indels, structural variants)
- dbSNP data
- Variant annotations (consequence types, functional effects)
- Population frequency data

API Base URL: https://www.ebi.ac.uk/eva/webservices/rest/v1
API Documentation: https://www.ebi.ac.uk/eva/webservices/rest/swagger-ui.html
GitHub: https://github.com/EBIvariation/eva-ws

Features:
- Search variants by region, gene, or rs ID
- Get variant details and annotations
- Get population frequencies
- Search by consequence type
- Rate limiting (max 10 requests/second)
- Response caching with TTL
- Automatic retries with exponential backoff

Example usage:
    # Create client
    client = EVAClient()

    # Search variants by region
    variants = client.get_variants_by_region("hsapiens_grch38", "1", 100000, 200000)

    # Search variants by gene
    variants = client.get_variants_by_gene("hsapiens_grch38", "BRCA1")

    # Get variant by rs ID
    variant = client.get_variant_by_id("hsapiens_grch38", "rs699")

    # Search by consequence type
    variants = client.get_variants_by_region(
        "hsapiens_grch38", "1", 100000, 200000,
        consequence_type="missense_variant"
    )
"""

import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from threading import Lock
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlsplit

import requests
from requests.adapters import HTTPAdapter

try:
    from ._http_policy import (
        COOLDOWNS,
        PROJECT_URL,
        ResponseCache,
        SingleFlight,
        polite_retry,
        retry_after_seconds,
        timeouts,
    )
except ImportError:  # imported as a bare module via sys.path
    from _http_policy import (  # type: ignore[no-redef]
        COOLDOWNS,
        PROJECT_URL,
        ResponseCache,
        SingleFlight,
        polite_retry,
        retry_after_seconds,
        timeouts,
    )

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================


@dataclass
class EVAConfig:
    """Configuration for EVA client."""

    base_url: str = "https://www.ebi.ac.uk/eva/webservices/rest/v1"
    identifiers_url: str = "https://www.ebi.ac.uk/eva/webservices/identifiers/v1"
    rate_limit: float = 4.0  # requests per second; EBI services are overloaded
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 25  # read timeout in seconds (connect timeout is 5 s)
    max_retries: int = 1  # one retry, gateway errors (502/504) only
    retry_backoff: float = 1.0
    retry_statuses: Tuple[int, ...] = (502, 504)
    default_limit: int = 100  # default number of results per query


# Common species identifiers in EVA format (taxonomy_assembly)
EVA_SPECIES = {
    "human_grch38": "hsapiens_grch38",
    "human_grch37": "hsapiens_grch37",
    "mouse_grcm38": "mmusculus_grcm38",
    "mouse_grcm39": "mmusculus_grcm39",
    "arabidopsis": "athaliana",
    "rice": "osativa",
    "maize": "zmays",
    "wheat": "taestivum",
    "tomato": "slycopersicum",
    "potato": "stuberosum",
    "soybean": "gmax",
    "barley": "hvulgare",
    "chicken": "ggallus_grcg6a",
    "cattle": "btaurus_umd31",
    "pig": "sscrofa_111",
    "sheep": "oaries_oarv31",
}


# =============================================================================
# Extended Domain-Specific Dictionaries
# =============================================================================

# Detailed species information
SPECIES_INFO = {
    "hsapiens_grch38": {
        "common_name": "Human",
        "scientific_name": "Homo sapiens",
        "assembly": "GRCh38",
        "taxonomy_id": 9606,
    },
    "hsapiens_grch37": {
        "common_name": "Human",
        "scientific_name": "Homo sapiens",
        "assembly": "GRCh37",
        "taxonomy_id": 9606,
    },
    "mmusculus_grcm38": {
        "common_name": "Mouse",
        "scientific_name": "Mus musculus",
        "assembly": "GRCm38",
        "taxonomy_id": 10090,
    },
    "athaliana": {
        "common_name": "Arabidopsis",
        "scientific_name": "Arabidopsis thaliana",
        "assembly": "TAIR10",
        "taxonomy_id": 3702,
    },
    "osativa": {
        "common_name": "Rice",
        "scientific_name": "Oryza sativa",
        "assembly": "IRGSP-1.0",
        "taxonomy_id": 4530,
    },
    "zmays": {
        "common_name": "Maize",
        "scientific_name": "Zea mays",
        "assembly": "B73_RefGen_v4",
        "taxonomy_id": 4577,
    },
    "taestivum": {
        "common_name": "Wheat",
        "scientific_name": "Triticum aestivum",
        "assembly": "IWGSC RefSeq v1.0",
        "taxonomy_id": 4565,
    },
    "slycopersicum": {
        "common_name": "Tomato",
        "scientific_name": "Solanum lycopersicum",
        "assembly": "SL3.0",
        "taxonomy_id": 4081,
    },
    "gmax": {
        "common_name": "Soybean",
        "scientific_name": "Glycine max",
        "assembly": "Wm82.a2.v1",
        "taxonomy_id": 3847,
    },
    "hvulgare": {
        "common_name": "Barley",
        "scientific_name": "Hordeum vulgare",
        "assembly": "IBSC_v2",
        "taxonomy_id": 4513,
    },
}

# Variant types
VARIANT_TYPES = {
    "SNV": {"name": "Single Nucleotide Variant", "description": "Single base substitution"},
    "SNP": {"name": "Single Nucleotide Polymorphism", "description": "Common single base variant"},
    "INDEL": {"name": "Insertion/Deletion", "description": "Small insertions or deletions"},
    "INS": {"name": "Insertion", "description": "Sequence insertion"},
    "DEL": {"name": "Deletion", "description": "Sequence deletion"},
    "MNV": {
        "name": "Multi-Nucleotide Variant",
        "description": "Multiple consecutive nucleotide changes",
    },
    "SV": {"name": "Structural Variant", "description": "Large genomic rearrangement"},
    "CNV": {"name": "Copy Number Variant", "description": "Copy number variation"},
    "INV": {"name": "Inversion", "description": "Sequence inversion"},
    "DUP": {"name": "Duplication", "description": "Sequence duplication"},
    "TRANSLOCATION": {"name": "Translocation", "description": "Chromosomal translocation"},
}

# Consequence types (Sequence Ontology terms)
CONSEQUENCE_TYPES = {
    # High impact
    "transcript_ablation": {
        "impact": "HIGH",
        "description": "A variant causing the complete loss of a transcript",
    },
    "splice_acceptor_variant": {
        "impact": "HIGH",
        "description": "A variant affecting the splice acceptor site",
    },
    "splice_donor_variant": {
        "impact": "HIGH",
        "description": "A variant affecting the splice donor site",
    },
    "stop_gained": {"impact": "HIGH", "description": "A variant causing a premature stop codon"},
    "frameshift_variant": {"impact": "HIGH", "description": "A variant causing a frameshift"},
    "stop_lost": {"impact": "HIGH", "description": "A variant causing loss of the stop codon"},
    "start_lost": {"impact": "HIGH", "description": "A variant causing loss of the start codon"},
    "transcript_amplification": {
        "impact": "HIGH",
        "description": "A variant causing transcript amplification",
    },
    # Moderate impact
    "missense_variant": {
        "impact": "MODERATE",
        "description": "A variant causing an amino acid substitution",
    },
    "inframe_insertion": {"impact": "MODERATE", "description": "An in-frame insertion"},
    "inframe_deletion": {"impact": "MODERATE", "description": "An in-frame deletion"},
    "protein_altering_variant": {
        "impact": "MODERATE",
        "description": "A variant affecting protein sequence",
    },
    # Low impact
    "splice_region_variant": {"impact": "LOW", "description": "A variant in a splice region"},
    "incomplete_terminal_codon_variant": {
        "impact": "LOW",
        "description": "Incomplete terminal codon",
    },
    "start_retained_variant": {
        "impact": "LOW",
        "description": "A variant that preserves the start codon",
    },
    "stop_retained_variant": {
        "impact": "LOW",
        "description": "A variant that preserves the stop codon",
    },
    "synonymous_variant": {
        "impact": "LOW",
        "description": "A variant not changing the amino acid sequence",
    },
    # Modifier impact
    "coding_sequence_variant": {
        "impact": "MODIFIER",
        "description": "A variant in coding sequence",
    },
    "mature_miRNA_variant": {
        "impact": "MODIFIER",
        "description": "A variant affecting mature miRNA",
    },
    "5_prime_UTR_variant": {"impact": "MODIFIER", "description": "A variant in the 5' UTR"},
    "3_prime_UTR_variant": {"impact": "MODIFIER", "description": "A variant in the 3' UTR"},
    "non_coding_transcript_exon_variant": {
        "impact": "MODIFIER",
        "description": "A variant in non-coding transcript exon",
    },
    "intron_variant": {"impact": "MODIFIER", "description": "A variant in an intron"},
    "upstream_gene_variant": {"impact": "MODIFIER", "description": "A variant upstream of a gene"},
    "downstream_gene_variant": {
        "impact": "MODIFIER",
        "description": "A variant downstream of a gene",
    },
    "intergenic_variant": {"impact": "MODIFIER", "description": "A variant between genes"},
}

# Impact categories
IMPACT_CATEGORIES = {
    "HIGH": {
        "description": "Likely to have a disruptive effect on protein function",
        "examples": ["frameshift", "stop_gained"],
    },
    "MODERATE": {
        "description": "May have a non-disruptive effect on protein function",
        "examples": ["missense_variant"],
    },
    "LOW": {
        "description": "Unlikely to change protein behavior",
        "examples": ["synonymous_variant"],
    },
    "MODIFIER": {
        "description": "Non-coding variants or variants with no clear effect",
        "examples": ["intron_variant"],
    },
}

# SIFT predictions
SIFT_PREDICTIONS = {
    "deleterious": {"description": "Likely damaging (score < 0.05)", "pathogenic": True},
    "deleterious_low_confidence": {"description": "Possibly damaging", "pathogenic": True},
    "tolerated": {"description": "Likely benign (score >= 0.05)", "pathogenic": False},
    "tolerated_low_confidence": {"description": "Possibly benign", "pathogenic": False},
}

# PolyPhen predictions
POLYPHEN_PREDICTIONS = {
    "probably_damaging": {"description": "Likely pathogenic (score > 0.908)", "pathogenic": True},
    "possibly_damaging": {
        "description": "Possibly pathogenic (0.446 < score <= 0.908)",
        "pathogenic": True,
    },
    "benign": {"description": "Likely benign (score <= 0.446)", "pathogenic": False},
    "unknown": {"description": "Unknown effect", "pathogenic": None},
}

# Population codes
POPULATION_CODES = {
    # 1000 Genomes
    "ALL": {"name": "All populations", "source": "1000 Genomes"},
    "AFR": {"name": "African", "source": "1000 Genomes"},
    "AMR": {"name": "American", "source": "1000 Genomes"},
    "EAS": {"name": "East Asian", "source": "1000 Genomes"},
    "EUR": {"name": "European", "source": "1000 Genomes"},
    "SAS": {"name": "South Asian", "source": "1000 Genomes"},
    # gnomAD
    "gnomAD_ALL": {"name": "gnomAD All", "source": "gnomAD"},
    "gnomAD_NFE": {"name": "gnomAD Non-Finnish European", "source": "gnomAD"},
    "gnomAD_AFR": {"name": "gnomAD African", "source": "gnomAD"},
    "gnomAD_EAS": {"name": "gnomAD East Asian", "source": "gnomAD"},
}

# Clinical significance (ClinVar)
CLINICAL_SIGNIFICANCE = {
    "pathogenic": {"severity": 5, "description": "Causes disease"},
    "likely_pathogenic": {"severity": 4, "description": "Likely causes disease"},
    "uncertain_significance": {"severity": 3, "description": "Unknown significance"},
    "likely_benign": {"severity": 2, "description": "Likely does not cause disease"},
    "benign": {"severity": 1, "description": "Does not cause disease"},
}

# Allele frequency thresholds
FREQUENCY_THRESHOLDS = {
    "common": {"min": 0.05, "description": ">5% population frequency"},
    "low_frequency": {"min": 0.01, "max": 0.05, "description": "1-5% population frequency"},
    "rare": {"min": 0.001, "max": 0.01, "description": "0.1-1% population frequency"},
    "very_rare": {"min": 0.0001, "max": 0.001, "description": "0.01-0.1% population frequency"},
    "ultra_rare": {"max": 0.0001, "description": "<0.01% population frequency"},
}


# =============================================================================
# Data Classes
# =============================================================================


@dataclass
class VariantInfo:
    """Variant information from EVA."""

    id: Optional[str] = None  # rs ID or variant ID
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    reference: Optional[str] = None
    alternate: Optional[str] = None
    variant_type: Optional[str] = None  # SNV, INDEL, SV, etc.
    # Annotations
    consequence_types: List[str] = field(default_factory=list)
    genes: List[str] = field(default_factory=list)
    hgvs: List[str] = field(default_factory=list)
    # Source
    study_ids: List[str] = field(default_factory=list)
    source_entries: List[Dict[str, Any]] = field(default_factory=list)
    # Raw data
    raw_data: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "reference": self.reference,
            "alternate": self.alternate,
            "variant_type": self.variant_type,
            "consequence_types": self.consequence_types,
            "genes": self.genes,
            "hgvs": self.hgvs,
            "study_ids": self.study_ids,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.start:
            if self.end and self.end != self.start:
                return f"{self.chromosome}:{self.start}-{self.end}"
            return f"{self.chromosome}:{self.start}"
        return None

    @property
    def variant_string(self) -> Optional[str]:
        """Return variant in chr:pos:ref:alt format."""
        if self.chromosome and self.start and self.reference and self.alternate:
            return f"{self.chromosome}:{self.start}:{self.reference}:{self.alternate}"
        return None


@dataclass
class AnnotationInfo:
    """Variant annotation information."""

    consequence_type: str
    gene_name: Optional[str] = None
    gene_id: Optional[str] = None
    transcript_id: Optional[str] = None
    biotype: Optional[str] = None
    hgvs_coding: Optional[str] = None
    hgvs_protein: Optional[str] = None
    sift_score: Optional[float] = None
    sift_prediction: Optional[str] = None
    polyphen_score: Optional[float] = None
    polyphen_prediction: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "consequence_type": self.consequence_type,
            "gene_name": self.gene_name,
            "gene_id": self.gene_id,
            "transcript_id": self.transcript_id,
            "biotype": self.biotype,
            "hgvs_coding": self.hgvs_coding,
            "hgvs_protein": self.hgvs_protein,
            "sift_score": self.sift_score,
            "sift_prediction": self.sift_prediction,
            "polyphen_score": self.polyphen_score,
            "polyphen_prediction": self.polyphen_prediction,
        }


@dataclass
class PopulationFrequency:
    """Population frequency data for a variant."""

    population: str
    study_id: Optional[str] = None
    ref_allele_freq: Optional[float] = None
    alt_allele_freq: Optional[float] = None
    ref_allele_count: Optional[int] = None
    alt_allele_count: Optional[int] = None
    ref_homozygote_count: Optional[int] = None
    het_count: Optional[int] = None
    alt_homozygote_count: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "population": self.population,
            "study_id": self.study_id,
            "ref_allele_freq": self.ref_allele_freq,
            "alt_allele_freq": self.alt_allele_freq,
            "ref_allele_count": self.ref_allele_count,
            "alt_allele_count": self.alt_allele_count,
        }


@dataclass
class StudyInfo:
    """Study information from EVA."""

    id: str
    name: Optional[str] = None
    description: Optional[str] = None
    experiment_type: Optional[str] = None
    center: Optional[str] = None
    platform: Optional[str] = None
    url: Optional[str] = None
    num_samples: Optional[int] = None
    num_variants: Optional[int] = None
    species: Optional[str] = None
    assembly: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "description": self.description,
            "experiment_type": self.experiment_type,
            "center": self.center,
            "platform": self.platform,
            "url": self.url,
            "num_samples": self.num_samples,
            "num_variants": self.num_variants,
            "species": self.species,
            "assembly": self.assembly,
        }


@dataclass
class SpeciesInfo:
    """Species information from EVA."""

    taxonomy_code: str
    assembly_code: str
    taxonomy_id: Optional[int] = None
    scientific_name: Optional[str] = None
    common_name: Optional[str] = None
    assembly_name: Optional[str] = None
    assembly_accession: Optional[str] = None

    @property
    def species_id(self) -> str:
        """Return species ID in EVA format (taxonomy_assembly)."""
        return f"{self.taxonomy_code}_{self.assembly_code}"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "taxonomy_code": self.taxonomy_code,
            "assembly_code": self.assembly_code,
            "taxonomy_id": self.taxonomy_id,
            "scientific_name": self.scientific_name,
            "common_name": self.common_name,
            "assembly_name": self.assembly_name,
            "assembly_accession": self.assembly_accession,
            "species_id": self.species_id,
        }


@dataclass
class VariantAnnotationSummary:
    """Summary of variant annotations."""

    variant_id: str
    total_consequences: int = 0
    affected_genes: List[str] = field(default_factory=list)
    affected_transcripts: List[str] = field(default_factory=list)
    consequence_types: Dict[str, int] = field(default_factory=dict)
    has_sift: bool = False
    has_polyphen: bool = False
    most_severe_consequence: Optional[str] = None
    sift_predictions: Dict[str, int] = field(default_factory=dict)
    polyphen_predictions: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "total_consequences": self.total_consequences,
            "affected_genes": self.affected_genes,
            "affected_transcripts": self.affected_transcripts,
            "consequence_types": self.consequence_types,
            "has_sift": self.has_sift,
            "has_polyphen": self.has_polyphen,
            "most_severe_consequence": self.most_severe_consequence,
            "sift_predictions": self.sift_predictions,
            "polyphen_predictions": self.polyphen_predictions,
        }


@dataclass
class RegionStatistics:
    """Statistics for a genomic region."""

    region: str
    chromosome: str
    start: int
    end: int
    total_variants: int = 0
    snp_count: int = 0
    indel_count: int = 0
    sv_count: int = 0
    coding_variant_count: int = 0
    noncoding_variant_count: int = 0
    consequence_distribution: Dict[str, int] = field(default_factory=dict)
    gene_counts: Dict[str, int] = field(default_factory=dict)
    variant_density: float = 0.0  # variants per kb

    def to_dict(self) -> Dict[str, Any]:
        return {
            "region": self.region,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "total_variants": self.total_variants,
            "snp_count": self.snp_count,
            "indel_count": self.indel_count,
            "sv_count": self.sv_count,
            "coding_variant_count": self.coding_variant_count,
            "noncoding_variant_count": self.noncoding_variant_count,
            "consequence_distribution": self.consequence_distribution,
            "gene_counts": self.gene_counts,
            "variant_density": self.variant_density,
        }


@dataclass
class GeneVariantProfile:
    """Variant profile for a gene."""

    gene_symbol: str
    gene_id: Optional[str] = None
    total_variants: int = 0
    coding_variants: int = 0
    missense_count: int = 0
    synonymous_count: int = 0
    stop_gain_count: int = 0
    frameshift_count: int = 0
    splice_count: int = 0
    utr_variants: int = 0
    intronic_variants: int = 0
    damaging_predictions: int = 0
    tolerated_predictions: int = 0
    variant_ids: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_symbol": self.gene_symbol,
            "gene_id": self.gene_id,
            "total_variants": self.total_variants,
            "coding_variants": self.coding_variants,
            "missense_count": self.missense_count,
            "synonymous_count": self.synonymous_count,
            "stop_gain_count": self.stop_gain_count,
            "frameshift_count": self.frameshift_count,
            "splice_count": self.splice_count,
            "utr_variants": self.utr_variants,
            "intronic_variants": self.intronic_variants,
            "damaging_predictions": self.damaging_predictions,
            "tolerated_predictions": self.tolerated_predictions,
            "variant_ids": self.variant_ids,
        }


@dataclass
class FrequencyStatistics:
    """Statistics about variant frequencies."""

    variant_id: str
    populations_with_data: int = 0
    min_frequency: Optional[float] = None
    max_frequency: Optional[float] = None
    mean_frequency: Optional[float] = None
    median_frequency: Optional[float] = None
    is_common: bool = False  # AF >= 0.01
    is_rare: bool = False  # AF < 0.01
    is_very_rare: bool = False  # AF < 0.001
    population_list: List[str] = field(default_factory=list)
    frequency_by_population: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "populations_with_data": self.populations_with_data,
            "min_frequency": self.min_frequency,
            "max_frequency": self.max_frequency,
            "mean_frequency": self.mean_frequency,
            "median_frequency": self.median_frequency,
            "is_common": self.is_common,
            "is_rare": self.is_rare,
            "is_very_rare": self.is_very_rare,
            "population_list": self.population_list,
            "frequency_by_population": self.frequency_by_population,
        }


@dataclass
class BatchVariantResult:
    """Result of a batch variant operation."""

    total_requested: int
    total_found: int
    found_variants: Dict[str, VariantInfo] = field(default_factory=dict)
    not_found: List[str] = field(default_factory=list)
    errors: Dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_requested": self.total_requested,
            "total_found": self.total_found,
            "found_variants": {k: v.to_dict() for k, v in self.found_variants.items()},
            "not_found": self.not_found,
            "errors": self.errors,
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


# =============================================================================
# Enhanced Data Classes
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
class VariantProfile:
    """Comprehensive variant profile with all annotations."""

    variant: VariantInfo
    annotations: List[AnnotationInfo] = field(default_factory=list)
    population_frequencies: List[PopulationFrequency] = field(default_factory=list)
    clinical_significance: Optional[str] = None
    impact: Optional[str] = None
    pathogenicity_score: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant": self.variant.to_dict(),
            "annotations": [a.to_dict() for a in self.annotations],
            "population_frequencies": [p.to_dict() for p in self.population_frequencies],
            "clinical_significance": self.clinical_significance,
            "impact": self.impact,
            "pathogenicity_score": self.pathogenicity_score,
        }


@dataclass
class RegionSummary:
    """Summary statistics for variants in a genomic region."""

    chromosome: str
    start: int
    end: int
    species: str
    total_variants: int = 0
    snvs: int = 0
    indels: int = 0
    consequence_counts: Dict[str, int] = field(default_factory=dict)
    impact_counts: Dict[str, int] = field(default_factory=dict)
    gene_counts: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "region": f"{self.chromosome}:{self.start}-{self.end}",
            "species": self.species,
            "total_variants": self.total_variants,
            "snvs": self.snvs,
            "indels": self.indels,
            "consequence_counts": self.consequence_counts,
            "impact_counts": self.impact_counts,
            "gene_counts": dict(sorted(self.gene_counts.items(), key=lambda x: -x[1])[:10]),
        }


@dataclass
class GeneVariantSummary:
    """Summary of variants affecting a gene."""

    gene_name: str
    species: str
    total_variants: int = 0
    coding_variants: int = 0
    high_impact: int = 0
    moderate_impact: int = 0
    missense_variants: int = 0
    synonymous_variants: int = 0
    lof_variants: int = 0  # Loss of function
    variants: List[VariantInfo] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_name": self.gene_name,
            "species": self.species,
            "total_variants": self.total_variants,
            "coding_variants": self.coding_variants,
            "high_impact": self.high_impact,
            "moderate_impact": self.moderate_impact,
            "missense_variants": self.missense_variants,
            "synonymous_variants": self.synonymous_variants,
            "lof_variants": self.lof_variants,
        }


@dataclass
class FrequencyAnalysis:
    """Allele frequency analysis across populations."""

    variant_id: str
    populations: Dict[str, float] = field(default_factory=dict)
    max_frequency: float = 0.0
    min_frequency: float = 1.0
    mean_frequency: float = 0.0
    frequency_category: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "populations": self.populations,
            "max_frequency": round(self.max_frequency, 6),
            "min_frequency": round(self.min_frequency, 6),
            "mean_frequency": round(self.mean_frequency, 6),
            "frequency_category": self.frequency_category,
        }


# =============================================================================
# Exceptions
# =============================================================================


class EVAError(Exception):
    """Base exception for EVA client errors."""

    pass


class EVAConnectionError(EVAError):
    """Connection error to EVA server."""

    pass


class EVAAPIError(EVAError):
    """API error from EVA server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class EVANotFoundError(EVAError):
    """Resource not found error."""

    pass


class EVARateLimitError(EVAError):
    """Rate limit exceeded error."""

    pass


class EVAValidationError(EVAError):
    """Input validation error."""

    pass


# =============================================================================
# EVA Client
# =============================================================================


class EVAClient:
    """
    European Variation Archive (EVA) REST API client.

    Provides access to genetic variation data through the EVA REST API.

    Features:
    - Search variants by region, gene, or rs ID
    - Get variant annotations and details
    - Get population frequencies
    - Search by consequence type
    - Rate limiting (10 req/sec)
    - Response caching
    - Automatic retries

    Example usage:
        # Create client
        client = EVAClient()

        # Search for variants in a region
        variants = client.get_variants_by_region("hsapiens_grch38", "1", 100000, 200000)
        for v in variants:
            print(f"{v.id}: {v.location}")

        # Get variant by rs ID
        variant = client.get_variant_by_id("hsapiens_grch38", "rs699")
        print(f"Location: {variant.location}")
        print(f"Consequence: {variant.consequence_types}")

        # Search by gene
        variants = client.get_variants_by_gene("hsapiens_grch38", "BRCA1", limit=10)
    """

    def __init__(
        self,
        config: Optional[EVAConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize EVA client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or EVAConfig()

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = polite_retry(
            self.config.max_retries,
            self.config.retry_backoff,
            self.config.retry_statuses,
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": f"agbiodata-mcp (+{PROJECT_URL})",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None
        self._flights = SingleFlight()

        logger.info(f"Initialized EVA client at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
        base_url: Optional[str] = None,
    ) -> Any:
        """Make a request; concurrent identical cached GETs share one fetch (spec 014)."""
        if self.cache and method == "GET":
            key = self.cache._make_key(f"{base_url or self.config.base_url}/{endpoint}", params)
            return self._flights.do(
                key, lambda: self._request_once(endpoint, params, method, data, base_url=base_url)
            )
        return self._request_once(endpoint, params, method, data, base_url=base_url)

    def _request_once(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
        base_url: Optional[str] = None,
    ) -> Any:
        """
        Make an HTTP request to the EVA REST API.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests
            base_url: Override base URL (for identifiers API)

        Returns:
            Parsed JSON response

        Raises:
            EVAConnectionError: On connection failure
            EVAAPIError: On API error
            EVANotFoundError: When resource not found
            EVARateLimitError: When rate limited
        """
        url_base = base_url or self.config.base_url
        url = f"{url_base}/{endpoint}"

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Don't contact a host that has asked us to back off
        host = urlsplit(url).netloc
        wait = COOLDOWNS.remaining(host)
        if wait > 0:
            raise EVARateLimitError(
                f"{host} asked clients to back off; retry after {int(wait) + 1} seconds."
            )

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=timeouts(self.config.timeout),
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    timeout=timeouts(self.config.timeout),
                )

            # Back off from the whole host when it asks (429, or 503 + Retry-After)
            backoff = retry_after_seconds(response.status_code, response.headers)
            if backoff is not None:
                COOLDOWNS.trip(host, backoff)
                raise EVARateLimitError(
                    f"{host} returned {response.status_code}; "
                    f"retry after {int(backoff)} seconds."
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise EVANotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("error", str(response.text))
                except Exception:
                    error_msg = response.text
                raise EVAAPIError(f"Bad request: {error_msg}", status_code=400)

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise EVAConnectionError(f"Failed to connect to EVA: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise EVAConnectionError(f"Request timeout for EVA: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise EVAAPIError(
                f"HTTP error: {e}",
                status_code=e.response.status_code if e.response is not None else None,
            )
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise EVAAPIError(f"Invalid JSON response: {e}")

    # =========================================================================
    # Metadata Endpoints
    # =========================================================================

    def get_species_list(self, loaded: bool = True) -> List[SpeciesInfo]:
        """
        Get list of available species in EVA.

        Args:
            loaded: If True, only return species loaded in the variant browser

        Returns:
            List of SpeciesInfo objects
        """
        params = {"loaded": "true" if loaded else "false"}
        result = self._make_request("meta/species/list", params=params)

        species_list = []
        for item in result.get("response", [{}])[0].get("result", []):
            species_list.append(
                SpeciesInfo(
                    taxonomy_code=item.get("taxonomyCode", ""),
                    assembly_code=item.get("assemblyCode", ""),
                    taxonomy_id=item.get("taxonomyId"),
                    scientific_name=item.get("scientificName"),
                    common_name=item.get("commonName"),
                    assembly_name=item.get("assemblyName"),
                    assembly_accession=item.get("assemblyAccession"),
                )
            )

        return species_list

    def get_species_count(self) -> int:
        """
        Get the count of species in EVA.

        Returns:
            Number of species
        """
        result = self._make_request("meta/species/count")
        return result.get("response", [{}])[0].get("numTotalResults", 0)

    def get_studies_list(self, species: str) -> List[StudyInfo]:
        """
        Get list of studies available for a species.

        Args:
            species: Species identifier (e.g., "hsapiens_grch38")

        Returns:
            List of StudyInfo objects
        """
        params = {"species": species}
        result = self._make_request("meta/studies/list", params=params)

        studies = []
        for item in result.get("response", [{}])[0].get("result", []):
            studies.append(
                StudyInfo(
                    id=item.get("studyId", ""),
                    name=item.get("studyName"),
                    description=item.get("description"),
                    experiment_type=item.get("experimentType"),
                    center=item.get("center"),
                    platform=item.get("platform"),
                    species=species,
                )
            )

        return studies

    def get_all_studies(self, structural: bool = False) -> List[StudyInfo]:
        """
        Get all studies in EVA.

        Args:
            structural: If True, get structural variant studies from DGVA

        Returns:
            List of StudyInfo objects
        """
        params = {}
        if structural:
            params["structural"] = "true"

        result = self._make_request("meta/studies/all", params=params)

        studies = []
        for item in result.get("response", [{}])[0].get("result", []):
            studies.append(
                StudyInfo(
                    id=item.get("id", item.get("studyId", "")),
                    name=item.get("name", item.get("studyName")),
                    description=item.get("description"),
                    experiment_type=item.get("experimentType"),
                    center=item.get("center"),
                    platform=item.get("platform"),
                    species=item.get("speciesScientificName"),
                    assembly=item.get("assemblyAccession"),
                )
            )

        return studies

    # =========================================================================
    # Study Endpoints
    # =========================================================================

    def get_study_summary(
        self,
        study_id: str,
        structural: bool = False,
    ) -> Optional[StudyInfo]:
        """
        Get summary information for a study.

        Args:
            study_id: Study accession (e.g., "PRJEB4019")
            structural: If True, query DGVA for structural variants

        Returns:
            StudyInfo object or None if not found
        """
        params = {}
        if structural:
            params["structural"] = "true"

        try:
            result = self._make_request(f"studies/{study_id}/summary", params=params)
            items = result.get("response", [{}])[0].get("result", [])
            if items:
                item = items[0]
                return StudyInfo(
                    id=item.get("id", study_id),
                    name=item.get("name"),
                    description=item.get("description"),
                    experiment_type=item.get("experimentType"),
                    center=item.get("center"),
                    platform=item.get("platform"),
                    species=item.get("speciesScientificName"),
                    assembly=item.get("assemblyAccession"),
                )
        except EVANotFoundError:
            pass

        return None

    def get_study_info(self, study_id: str, species: str) -> Optional[StudyInfo]:
        """
        Get study information for the variant browser.

        Args:
            study_id: Study accession
            species: Species identifier

        Returns:
            StudyInfo object or None if not found
        """
        params = {"species": species}

        try:
            result = self._make_request(f"studies/{study_id}/view", params=params)
            items = result.get("response", [{}])[0].get("result", [])
            if items:
                item = items[0]
                return StudyInfo(
                    id=item.get("studyId", study_id),
                    name=item.get("studyName"),
                    num_samples=item.get("numSamples"),
                    num_variants=item.get("numVariants"),
                    species=species,
                )
        except EVANotFoundError:
            pass

        return None

    # =========================================================================
    # Variant Query Endpoints
    # =========================================================================

    def get_variants_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        consequence_type: Optional[str] = None,
        polyphen: Optional[str] = None,
        sift: Optional[str] = None,
        studies: Optional[List[str]] = None,
        limit: Optional[int] = None,
        skip: int = 0,
    ) -> List[VariantInfo]:
        """
        Get variants in a genomic region.

        Args:
            species: Species identifier (e.g., "hsapiens_grch38")
            chromosome: Chromosome name (e.g., "1", "X")
            start: Start position (1-based)
            end: End position (1-based)
            consequence_type: Filter by SO consequence term (e.g., "missense_variant")
            polyphen: Filter by PolyPhen prediction (possibly_damaging, probably_damaging)
            sift: Filter by SIFT prediction (deleterious, tolerated)
            studies: Filter by study IDs
            limit: Maximum number of results (default from config)
            skip: Number of results to skip (for pagination)

        Returns:
            List of VariantInfo objects
        """
        region = f"{chromosome}:{start}-{end}"
        params = {
            "species": species,
            "limit": limit or self.config.default_limit,
            "skip": skip,
        }

        if consequence_type:
            params["annot-ct"] = consequence_type
        if polyphen:
            params["polyphen2"] = polyphen
        if sift:
            params["sift"] = sift
        if studies:
            params["studies"] = ",".join(studies)

        result = self._make_request(f"segments/{region}/variants", params=params)

        return self._parse_variants(result)

    def get_variants_by_gene(
        self,
        species: str,
        gene: str,
        consequence_type: Optional[str] = None,
        polyphen: Optional[str] = None,
        sift: Optional[str] = None,
        studies: Optional[List[str]] = None,
        limit: Optional[int] = None,
        skip: int = 0,
    ) -> List[VariantInfo]:
        """
        Get variants in a gene.

        Args:
            species: Species identifier (e.g., "hsapiens_grch38")
            gene: Gene symbol (e.g., "BRCA1", "TP53")
            consequence_type: Filter by SO consequence term
            polyphen: Filter by PolyPhen prediction
            sift: Filter by SIFT prediction
            studies: Filter by study IDs
            limit: Maximum number of results
            skip: Number of results to skip

        Returns:
            List of VariantInfo objects
        """
        params = {
            "species": species,
            "limit": limit or self.config.default_limit,
            "skip": skip,
        }

        if consequence_type:
            params["annot-ct"] = consequence_type
        if polyphen:
            params["polyphen2"] = polyphen
        if sift:
            params["sift"] = sift
        if studies:
            params["studies"] = ",".join(studies)

        result = self._make_request(f"genes/{gene}/variants", params=params)

        return self._parse_variants(result)

    def get_variant_by_id(
        self,
        species: str,
        variant_id: str,
    ) -> Optional[VariantInfo]:
        """
        Get variant information by rs ID.

        Args:
            species: Species identifier (e.g., "hsapiens_grch38")
            variant_id: Variant rs ID (e.g., "rs699")

        Returns:
            VariantInfo object or None if not found
        """
        params = {"species": species}

        try:
            result = self._make_request(f"variants/{variant_id}/info", params=params)
            variants = self._parse_variants(result)
            return variants[0] if variants else None
        except EVANotFoundError:
            return None

    def get_variant_by_coordinates(
        self,
        species: str,
        chromosome: str,
        position: int,
        reference: str,
        alternate: str,
    ) -> Optional[VariantInfo]:
        """
        Get variant information by coordinates.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            position: Position (1-based)
            reference: Reference allele
            alternate: Alternate allele

        Returns:
            VariantInfo object or None if not found
        """
        variant_str = f"{chromosome}:{position}:{reference}:{alternate}"
        params = {"species": species}

        try:
            result = self._make_request(f"variants/{variant_str}/info", params=params)
            variants = self._parse_variants(result)
            return variants[0] if variants else None
        except EVANotFoundError:
            return None

    def variant_exists(
        self,
        species: str,
        chromosome: str,
        position: int,
        reference: str,
        alternate: str,
    ) -> bool:
        """
        Check if a variant exists in EVA.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            position: Position (1-based)
            reference: Reference allele
            alternate: Alternate allele

        Returns:
            True if variant exists, False otherwise
        """
        variant_str = f"{chromosome}:{position}:{reference}:{alternate}"
        params = {"species": species}

        try:
            result = self._make_request(f"variants/{variant_str}/exists", params=params)
            responses = result.get("response", [])
            if responses:
                return responses[0].get("numTotalResults", 0) > 0
        except EVANotFoundError:
            pass

        return False

    def get_clustered_variant(self, rs_id: int) -> Optional[Dict[str, Any]]:
        """
        Get clustered variant information by RefSNP ID using the identifiers API.

        Args:
            rs_id: RefSNP ID number (without 'rs' prefix)

        Returns:
            Dict with variant information or None if not found
        """
        try:
            result = self._make_request(
                f"clustered-variants/{rs_id}",
                base_url=self.config.identifiers_url,
            )
            return result
        except EVANotFoundError:
            return None

    # =========================================================================
    # Annotation and Frequency Methods
    # =========================================================================

    def get_variant_annotations(
        self,
        species: str,
        variant_id: str,
    ) -> List[AnnotationInfo]:
        """
        Get annotations for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            List of AnnotationInfo objects
        """
        variant = self.get_variant_by_id(species, variant_id)
        if not variant or not variant.raw_data:
            return []

        annotations = []
        annotation_data = variant.raw_data.get("annotation", {})

        # Parse consequence types
        for ct in annotation_data.get("consequenceTypes", []):
            annotation = AnnotationInfo(
                consequence_type=ct.get("soTerms", [{}])[0].get("soName", "unknown"),
                gene_name=ct.get("geneName"),
                gene_id=ct.get("ensemblGeneId"),
                transcript_id=ct.get("ensemblTranscriptId"),
                biotype=ct.get("biotype"),
            )

            # Get protein substitution scores
            protein_subs = ct.get("proteinSubstitutionScores", [])
            for ps in protein_subs:
                source = ps.get("source", "").lower()
                if source == "sift":
                    annotation.sift_score = ps.get("score")
                    annotation.sift_prediction = ps.get("description")
                elif source == "polyphen":
                    annotation.polyphen_score = ps.get("score")
                    annotation.polyphen_prediction = ps.get("description")

            annotations.append(annotation)

        return annotations

    def get_population_frequencies(
        self,
        species: str,
        variant_id: str,
    ) -> List[PopulationFrequency]:
        """
        Get population frequency data for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            List of PopulationFrequency objects
        """
        variant = self.get_variant_by_id(species, variant_id)
        if not variant or not variant.raw_data:
            return []

        frequencies = []
        annotation_data = variant.raw_data.get("annotation", {})

        # Parse population frequencies
        for pf in annotation_data.get("populationFrequencies", []):
            frequencies.append(
                PopulationFrequency(
                    population=pf.get("population", "unknown"),
                    study_id=pf.get("study"),
                    ref_allele_freq=pf.get("refAlleleFreq"),
                    alt_allele_freq=pf.get("altAlleleFreq"),
                    ref_allele_count=pf.get("refAlleleCount"),
                    alt_allele_count=pf.get("altAlleleCount"),
                    ref_homozygote_count=pf.get("refHomGenotypeCount"),
                    het_count=pf.get("hetGenotypeCount"),
                    alt_homozygote_count=pf.get("altHomGenotypeCount"),
                )
            )

        # Also check source entries for study-specific frequencies
        for source_entry in variant.source_entries:
            stats = source_entry.get("stats", {})
            for stat_key, stat_data in stats.items():
                if isinstance(stat_data, dict):
                    frequencies.append(
                        PopulationFrequency(
                            population=stat_key,
                            study_id=source_entry.get("studyId"),
                            ref_allele_freq=stat_data.get("refAlleleFreq"),
                            alt_allele_freq=stat_data.get("altAlleleFreq"),
                            ref_allele_count=stat_data.get("refAlleleCount"),
                            alt_allele_count=stat_data.get("altAlleleCount"),
                        )
                    )

        return frequencies

    def search_by_consequence_type(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        consequence_types: List[str],
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Search for variants by consequence type in a region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position
            consequence_types: List of SO consequence terms
                (e.g., ["missense_variant", "stop_gained"])
            limit: Maximum number of results

        Returns:
            List of VariantInfo objects matching the consequence types
        """
        all_variants = []

        for ct in consequence_types:
            variants = self.get_variants_by_region(
                species=species,
                chromosome=chromosome,
                start=start,
                end=end,
                consequence_type=ct,
                limit=limit,
            )
            all_variants.extend(variants)

        # Remove duplicates based on variant ID
        seen = set()
        unique_variants = []
        for v in all_variants:
            key = v.variant_string or v.id
            if key and key not in seen:
                seen.add(key)
                unique_variants.append(v)

        return unique_variants

    # =========================================================================
    # GA4GH Beacon API
    # =========================================================================

    def beacon_query(
        self,
        chromosome: str,
        start: int,
        allele: str,
        dataset_ids: Optional[List[str]] = None,
    ) -> bool:
        """
        Query the GA4GH Beacon for variant presence.

        Args:
            chromosome: Reference chromosome (e.g., "1", "X")
            start: Start position (0-based)
            allele: Alternate allele
            dataset_ids: Optional list of dataset IDs to query

        Returns:
            True if variant exists in the beacon
        """
        params = {
            "referenceName": chromosome,
            "start": start,
            "allele": allele,
        }

        if dataset_ids:
            params["datasetIds"] = ",".join(dataset_ids)

        try:
            result = self._make_request("ga4gh/beacon", params=params)
            return result.get("exists", False)
        except EVAError:
            return False

    # =========================================================================
    # Helper Methods
    # =========================================================================

    def _parse_variants(self, result: Dict[str, Any]) -> List[VariantInfo]:
        """Parse variant data from API response."""
        variants = []

        for response in result.get("response", []):
            for item in response.get("result", []):
                # Extract basic info
                variant = VariantInfo(
                    id=item.get("id") or item.get("ids", [None])[0] if item.get("ids") else None,
                    chromosome=item.get("chromosome"),
                    start=item.get("start"),
                    end=item.get("end"),
                    reference=item.get("reference"),
                    alternate=item.get("alternate"),
                    variant_type=item.get("type"),
                    source_entries=item.get("sourceEntries", []),
                    raw_data=item,
                )

                # Extract study IDs from source entries
                for source in variant.source_entries:
                    study_id = source.get("studyId")
                    if study_id and study_id not in variant.study_ids:
                        variant.study_ids.append(study_id)

                # Extract annotations if present
                annotation = item.get("annotation", {})
                if annotation:
                    # Consequence types
                    for ct in annotation.get("consequenceTypes", []):
                        for so_term in ct.get("soTerms", []):
                            so_name = so_term.get("soName")
                            if so_name and so_name not in variant.consequence_types:
                                variant.consequence_types.append(so_name)

                        gene_name = ct.get("geneName")
                        if gene_name and gene_name not in variant.genes:
                            variant.genes.append(gene_name)

                    # HGVS notation
                    for hgvs in annotation.get("hgvs", []):
                        if hgvs and hgvs not in variant.hgvs:
                            variant.hgvs.append(hgvs)

                # Also check for IDs in the main object
                if not variant.id and item.get("ids"):
                    for id_val in item.get("ids", []):
                        if id_val.startswith("rs"):
                            variant.id = id_val
                            break

                variants.append(variant)

        return variants

    # =========================================================================
    # Utility Methods
    # =========================================================================

    # =========================================================================
    # Batch Query Methods
    # =========================================================================

    def get_variants_batch(
        self,
        species: str,
        variant_ids: List[str],
    ) -> List[VariantInfo]:
        """
        Get information for multiple variants by ID in batch.

        Args:
            species: Species identifier
            variant_ids: List of variant rs IDs

        Returns:
            List of VariantInfo objects
        """
        variants = []
        for variant_id in variant_ids:
            variant = self.get_variant_by_id(species, variant_id)
            if variant:
                variants.append(variant)
        return variants

    def get_variants_by_coordinates_batch(
        self,
        species: str,
        coordinates: List[Dict[str, Any]],
    ) -> List[VariantInfo]:
        """
        Get variants for multiple coordinate sets.

        Args:
            species: Species identifier
            coordinates: List of dicts with chr, pos, ref, alt keys

        Returns:
            List of VariantInfo objects
        """
        variants = []
        for coord in coordinates:
            variant = self.get_variant_by_coordinates(
                species=species,
                chromosome=coord.get("chromosome", coord.get("chr", "")),
                position=coord.get("position", coord.get("pos", 0)),
                reference=coord.get("reference", coord.get("ref", "")),
                alternate=coord.get("alternate", coord.get("alt", "")),
            )
            if variant:
                variants.append(variant)
        return variants

    # =========================================================================
    # Structural Variant Methods
    # =========================================================================

    def get_structural_variants_by_region(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        sv_type: Optional[str] = None,
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Get structural variants in a genomic region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position
            sv_type: Filter by SV type (DEL, DUP, INV, INS, CNV)
            limit: Maximum results

        Returns:
            List of VariantInfo objects for structural variants
        """
        region = f"{chromosome}:{start}-{end}"
        params = {
            "species": species,
            "limit": limit or self.config.default_limit,
            "structural": "true",
        }

        if sv_type:
            params["type"] = sv_type

        try:
            result = self._make_request(f"segments/{region}/variants", params=params)
            return self._parse_variants(result)
        except EVANotFoundError:
            return []

    def get_structural_variant_studies(self) -> List[StudyInfo]:
        """
        Get all structural variant studies from DGVA.

        Returns:
            List of StudyInfo objects for structural variant studies
        """
        return self.get_all_studies(structural=True)

    # =========================================================================
    # Clinical and Functional Annotation Methods
    # =========================================================================

    def get_clinical_significance(
        self,
        species: str,
        variant_id: str,
    ) -> Dict[str, Any]:
        """
        Get clinical significance annotations for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            Dict with clinical significance data
        """
        variant = self.get_variant_by_id(species, variant_id)
        if not variant or not variant.raw_data:
            return {"variant_id": variant_id, "clinical_significance": []}

        annotation = variant.raw_data.get("annotation", {})
        clinical_data = []

        # Extract clinical significance from annotation
        for trait_assoc in annotation.get("traitAssociation", []):
            clinical_data.append(
                {
                    "trait": trait_assoc.get("trait"),
                    "source": trait_assoc.get("source"),
                    "clinical_significance": trait_assoc.get("clinicalSignificance"),
                    "review_status": trait_assoc.get("reviewStatus"),
                }
            )

        # Check for ClinVar data
        clinvar = annotation.get("clinvar", {})
        if clinvar:
            clinical_data.append(
                {
                    "source": "ClinVar",
                    "clinical_significance": clinvar.get("clinicalSignificance"),
                    "review_status": clinvar.get("reviewStatus"),
                    "accession": clinvar.get("accession"),
                }
            )

        return {
            "variant_id": variant_id,
            "clinical_significance": clinical_data,
        }

    def get_variant_functional_effects(
        self,
        species: str,
        variant_id: str,
    ) -> Dict[str, Any]:
        """
        Get detailed functional effect predictions for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            Dict with functional effect data
        """
        variant = self.get_variant_by_id(species, variant_id)
        if not variant or not variant.raw_data:
            return {"variant_id": variant_id, "effects": []}

        annotation = variant.raw_data.get("annotation", {})
        effects = []

        for ct in annotation.get("consequenceTypes", []):
            effect = {
                "gene_name": ct.get("geneName"),
                "gene_id": ct.get("ensemblGeneId"),
                "transcript_id": ct.get("ensemblTranscriptId"),
                "biotype": ct.get("biotype"),
                "consequences": [so.get("soName") for so in ct.get("soTerms", [])],
                "codon_change": ct.get("codon"),
                "amino_acid_change": ct.get("aaChange"),
                "hgvs_c": ct.get("hgvsc"),
                "hgvs_p": ct.get("hgvsp"),
                "exon_number": ct.get("exonNumber"),
                "intron_number": ct.get("intronNumber"),
            }

            # Add prediction scores
            predictions = {}
            for ps in ct.get("proteinSubstitutionScores", []):
                source = ps.get("source", "unknown").lower()
                predictions[source] = {
                    "score": ps.get("score"),
                    "prediction": ps.get("description"),
                }
            effect["predictions"] = predictions

            effects.append(effect)

        return {
            "variant_id": variant_id,
            "effects": effects,
        }

    def search_pathogenic_variants(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Search for potentially pathogenic variants in a region.

        Filters for missense, stop_gained, frameshift, and splice variants.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position
            limit: Maximum results

        Returns:
            List of VariantInfo objects for potentially pathogenic variants
        """
        pathogenic_consequences = [
            "missense_variant",
            "stop_gained",
            "stop_lost",
            "frameshift_variant",
            "splice_acceptor_variant",
            "splice_donor_variant",
        ]

        return self.search_by_consequence_type(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            consequence_types=pathogenic_consequences,
            limit=limit,
        )

    # =========================================================================
    # Population Comparison Methods
    # =========================================================================

    def compare_population_frequencies(
        self,
        species: str,
        variant_id: str,
        populations: Optional[List[str]] = None,
    ) -> Dict[str, Any]:
        """
        Compare allele frequencies across populations for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID
            populations: Optional list of populations to include

        Returns:
            Dict with population frequency comparison
        """
        frequencies = self.get_population_frequencies(species, variant_id)

        if not frequencies:
            return {"variant_id": variant_id, "comparison": {}}

        comparison = {}
        for freq in frequencies:
            pop = freq.population
            if populations and pop not in populations:
                continue

            comparison[pop] = {
                "ref_freq": freq.ref_allele_freq,
                "alt_freq": freq.alt_allele_freq,
                "study_id": freq.study_id,
            }

        # Calculate summary statistics
        alt_freqs = [c["alt_freq"] for c in comparison.values() if c["alt_freq"] is not None]
        summary = {}
        if alt_freqs:
            summary = {
                "min_alt_freq": min(alt_freqs),
                "max_alt_freq": max(alt_freqs),
                "mean_alt_freq": sum(alt_freqs) / len(alt_freqs),
                "freq_range": max(alt_freqs) - min(alt_freqs),
            }

        return {
            "variant_id": variant_id,
            "populations": comparison,
            "summary": summary,
        }

    def get_rare_variants(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
        max_frequency: float = 0.01,
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Get rare variants (MAF < threshold) in a region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position
            max_frequency: Maximum allele frequency threshold (default 1%)
            limit: Maximum results

        Returns:
            List of rare VariantInfo objects
        """
        variants = self.get_variants_by_region(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            limit=limit or 1000,
        )

        rare_variants = []
        for variant in variants:
            freqs = self.get_population_frequencies(species, variant.id) if variant.id else []
            is_rare = True
            for freq in freqs:
                if freq.alt_allele_freq and freq.alt_allele_freq > max_frequency:
                    is_rare = False
                    break
            if is_rare:
                rare_variants.append(variant)

            if limit and len(rare_variants) >= limit:
                break

        return rare_variants

    # =========================================================================
    # Gene-centric Methods
    # =========================================================================

    def get_coding_variants_by_gene(
        self,
        species: str,
        gene: str,
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Get coding variants (affecting protein sequence) for a gene.

        Args:
            species: Species identifier
            gene: Gene symbol
            limit: Maximum results

        Returns:
            List of VariantInfo objects for coding variants
        """
        coding_consequences = [
            "missense_variant",
            "synonymous_variant",
            "stop_gained",
            "stop_lost",
            "start_lost",
            "frameshift_variant",
            "inframe_insertion",
            "inframe_deletion",
        ]

        all_variants = []
        for ct in coding_consequences:
            try:
                variants = self.get_variants_by_gene(
                    species=species,
                    gene=gene,
                    consequence_type=ct,
                    limit=limit,
                )
                all_variants.extend(variants)
            except EVAError:
                continue

        # Remove duplicates
        seen = set()
        unique_variants = []
        for v in all_variants:
            key = v.variant_string or v.id
            if key and key not in seen:
                seen.add(key)
                unique_variants.append(v)

        return unique_variants[:limit] if limit else unique_variants

    def get_splice_variants_by_gene(
        self,
        species: str,
        gene: str,
        limit: Optional[int] = None,
    ) -> List[VariantInfo]:
        """
        Get splice site variants for a gene.

        Args:
            species: Species identifier
            gene: Gene symbol
            limit: Maximum results

        Returns:
            List of VariantInfo objects for splice variants
        """
        splice_consequences = [
            "splice_acceptor_variant",
            "splice_donor_variant",
            "splice_region_variant",
        ]

        all_variants = []
        for ct in splice_consequences:
            try:
                variants = self.get_variants_by_gene(
                    species=species,
                    gene=gene,
                    consequence_type=ct,
                    limit=limit,
                )
                all_variants.extend(variants)
            except EVAError:
                continue

        # Remove duplicates
        seen = set()
        unique_variants = []
        for v in all_variants:
            key = v.variant_string or v.id
            if key and key not in seen:
                seen.add(key)
                unique_variants.append(v)

        return unique_variants[:limit] if limit else unique_variants

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_region_variant_summary(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> Dict[str, Any]:
        """
        Get variant summary statistics for a genomic region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            Dict with variant summary statistics
        """
        variants = self.get_variants_by_region(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            limit=10000,  # Get as many as possible
        )

        # Count by type
        type_counts = {}
        consequence_counts = {}
        gene_counts = {}

        for v in variants:
            # Variant type
            vtype = v.variant_type or "unknown"
            type_counts[vtype] = type_counts.get(vtype, 0) + 1

            # Consequence types
            for ct in v.consequence_types:
                consequence_counts[ct] = consequence_counts.get(ct, 0) + 1

            # Genes
            for gene in v.genes:
                gene_counts[gene] = gene_counts.get(gene, 0) + 1

        return {
            "region": f"{chromosome}:{start}-{end}",
            "total_variants": len(variants),
            "variants_by_type": type_counts,
            "variants_by_consequence": consequence_counts,
            "affected_genes": gene_counts,
            "unique_genes": len(gene_counts),
        }

    def get_gene_variant_summary(
        self,
        species: str,
        gene: str,
    ) -> Dict[str, Any]:
        """
        Get variant summary statistics for a gene.

        Args:
            species: Species identifier
            gene: Gene symbol

        Returns:
            Dict with variant summary statistics for the gene
        """
        variants = self.get_variants_by_gene(
            species=species,
            gene=gene,
            limit=10000,
        )

        # Count by type and consequence
        type_counts = {}
        consequence_counts = {}
        prediction_counts = {"damaging": 0, "tolerated": 0, "unknown": 0}

        for v in variants:
            # Variant type
            vtype = v.variant_type or "unknown"
            type_counts[vtype] = type_counts.get(vtype, 0) + 1

            # Consequence types
            for ct in v.consequence_types:
                consequence_counts[ct] = consequence_counts.get(ct, 0) + 1

            # Get predictions if available
            annotations = self.get_variant_annotations(species, v.id) if v.id else []
            for ann in annotations:
                if ann.sift_prediction:
                    if "deleterious" in ann.sift_prediction.lower():
                        prediction_counts["damaging"] += 1
                    elif "tolerated" in ann.sift_prediction.lower():
                        prediction_counts["tolerated"] += 1
                    else:
                        prediction_counts["unknown"] += 1
                    break  # Count once per variant

        return {
            "gene": gene,
            "total_variants": len(variants),
            "variants_by_type": type_counts,
            "variants_by_consequence": consequence_counts,
            "prediction_summary": prediction_counts,
        }

    # =========================================================================
    # Enhanced Statistics Methods
    # =========================================================================

    def get_region_statistics(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> RegionStatistics:
        """
        Get detailed statistics for a genomic region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            RegionStatistics object with comprehensive statistics
        """
        variants = self.get_variants_by_region(
            species=species,
            chromosome=chromosome,
            start=start,
            end=end,
            limit=10000,
        )

        region = f"{chromosome}:{start}-{end}"
        region_length = end - start + 1

        stats = RegionStatistics(
            region=region,
            chromosome=chromosome,
            start=start,
            end=end,
            total_variants=len(variants),
        )

        coding_consequences = {
            "missense_variant",
            "synonymous_variant",
            "stop_gained",
            "stop_lost",
            "start_lost",
            "frameshift_variant",
            "inframe_insertion",
            "inframe_deletion",
        }

        for v in variants:
            # Count by type
            vtype = (v.variant_type or "").upper()
            if vtype in ("SNV", "SNP"):
                stats.snp_count += 1
            elif vtype in ("INDEL", "INS", "DEL"):
                stats.indel_count += 1
            elif vtype in ("SV", "CNV", "DUP", "INV"):
                stats.sv_count += 1

            # Count consequences
            has_coding = False
            for ct in v.consequence_types:
                stats.consequence_distribution[ct] = stats.consequence_distribution.get(ct, 0) + 1
                if ct in coding_consequences:
                    has_coding = True

            if has_coding:
                stats.coding_variant_count += 1
            else:
                stats.noncoding_variant_count += 1

            # Count genes
            for gene in v.genes:
                stats.gene_counts[gene] = stats.gene_counts.get(gene, 0) + 1

        # Calculate density
        stats.variant_density = (len(variants) / region_length) * 1000 if region_length > 0 else 0

        return stats

    def get_gene_variant_profile(
        self,
        species: str,
        gene: str,
    ) -> GeneVariantProfile:
        """
        Get a comprehensive variant profile for a gene.

        Args:
            species: Species identifier
            gene: Gene symbol

        Returns:
            GeneVariantProfile object
        """
        variants = self.get_variants_by_gene(
            species=species,
            gene=gene,
            limit=10000,
        )

        profile = GeneVariantProfile(
            gene_symbol=gene,
            total_variants=len(variants),
        )

        for v in variants:
            if v.id:
                profile.variant_ids.append(v.id)

            for ct in v.consequence_types:
                if ct == "missense_variant":
                    profile.missense_count += 1
                    profile.coding_variants += 1
                elif ct == "synonymous_variant":
                    profile.synonymous_count += 1
                    profile.coding_variants += 1
                elif ct == "stop_gained":
                    profile.stop_gain_count += 1
                    profile.coding_variants += 1
                elif ct == "frameshift_variant":
                    profile.frameshift_count += 1
                    profile.coding_variants += 1
                elif ct in (
                    "splice_acceptor_variant",
                    "splice_donor_variant",
                    "splice_region_variant",
                ):
                    profile.splice_count += 1
                elif ct in ("5_prime_UTR_variant", "3_prime_UTR_variant"):
                    profile.utr_variants += 1
                elif ct == "intron_variant":
                    profile.intronic_variants += 1

        return profile

    def get_frequency_statistics(
        self,
        species: str,
        variant_id: str,
    ) -> FrequencyStatistics:
        """
        Get detailed frequency statistics for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            FrequencyStatistics object
        """
        frequencies = self.get_population_frequencies(species, variant_id)

        stats = FrequencyStatistics(variant_id=variant_id)

        if not frequencies:
            return stats

        alt_freqs = []
        for freq in frequencies:
            if freq.alt_allele_freq is not None:
                alt_freqs.append(freq.alt_allele_freq)
                stats.population_list.append(freq.population)
                stats.frequency_by_population[freq.population] = freq.alt_allele_freq

        if alt_freqs:
            stats.populations_with_data = len(alt_freqs)
            stats.min_frequency = min(alt_freqs)
            stats.max_frequency = max(alt_freqs)
            stats.mean_frequency = sum(alt_freqs) / len(alt_freqs)

            # Calculate median
            sorted_freqs = sorted(alt_freqs)
            mid = len(sorted_freqs) // 2
            if len(sorted_freqs) % 2 == 0:
                stats.median_frequency = (sorted_freqs[mid - 1] + sorted_freqs[mid]) / 2
            else:
                stats.median_frequency = sorted_freqs[mid]

            # Classify rarity
            max_freq = stats.max_frequency
            stats.is_common = max_freq >= 0.01
            stats.is_rare = max_freq < 0.01
            stats.is_very_rare = max_freq < 0.001

        return stats

    def get_annotation_summary(
        self,
        species: str,
        variant_id: str,
    ) -> VariantAnnotationSummary:
        """
        Get summarized annotation information for a variant.

        Args:
            species: Species identifier
            variant_id: Variant rs ID

        Returns:
            VariantAnnotationSummary object
        """
        annotations = self.get_variant_annotations(species, variant_id)

        summary = VariantAnnotationSummary(
            variant_id=variant_id,
            total_consequences=len(annotations),
        )

        # Severity ranking for consequences
        severity_order = [
            "stop_gained",
            "frameshift_variant",
            "splice_acceptor_variant",
            "splice_donor_variant",
            "stop_lost",
            "start_lost",
            "missense_variant",
            "inframe_insertion",
            "inframe_deletion",
            "splice_region_variant",
            "synonymous_variant",
            "5_prime_UTR_variant",
            "3_prime_UTR_variant",
            "intron_variant",
            "upstream_gene_variant",
            "downstream_gene_variant",
            "intergenic_variant",
        ]

        most_severe_rank = len(severity_order)

        for ann in annotations:
            # Track genes and transcripts
            if ann.gene_name and ann.gene_name not in summary.affected_genes:
                summary.affected_genes.append(ann.gene_name)
            if ann.transcript_id and ann.transcript_id not in summary.affected_transcripts:
                summary.affected_transcripts.append(ann.transcript_id)

            # Track consequence types
            ct = ann.consequence_type
            summary.consequence_types[ct] = summary.consequence_types.get(ct, 0) + 1

            # Track most severe
            if ct in severity_order:
                rank = severity_order.index(ct)
                if rank < most_severe_rank:
                    most_severe_rank = rank
                    summary.most_severe_consequence = ct

            # Track predictions
            if ann.sift_prediction:
                summary.has_sift = True
                summary.sift_predictions[ann.sift_prediction] = (
                    summary.sift_predictions.get(ann.sift_prediction, 0) + 1
                )

            if ann.polyphen_prediction:
                summary.has_polyphen = True
                summary.polyphen_predictions[ann.polyphen_prediction] = (
                    summary.polyphen_predictions.get(ann.polyphen_prediction, 0) + 1
                )

        return summary

    # =========================================================================
    # Enhanced Batch Operations
    # =========================================================================

    def get_variants_batch_detailed(
        self,
        species: str,
        variant_ids: List[str],
    ) -> BatchVariantResult:
        """
        Get detailed information for multiple variants with error tracking.

        Args:
            species: Species identifier
            variant_ids: List of variant rs IDs

        Returns:
            BatchVariantResult with found/not found variants and errors
        """
        result = BatchVariantResult(
            total_requested=len(variant_ids),
            total_found=0,
        )

        for variant_id in variant_ids:
            try:
                variant = self.get_variant_by_id(species, variant_id)
                if variant:
                    result.found_variants[variant_id] = variant
                    result.total_found += 1
                else:
                    result.not_found.append(variant_id)
            except EVAError as e:
                result.errors[variant_id] = str(e)
                result.not_found.append(variant_id)

        return result

    def search_variants_batch(
        self,
        species: str,
        regions: List[Dict[str, Any]],
        limit_per_region: int = 100,
    ) -> Dict[str, List[VariantInfo]]:
        """
        Search variants in multiple regions.

        Args:
            species: Species identifier
            regions: List of region dicts with chr, start, end keys
            limit_per_region: Maximum variants per region

        Returns:
            Dict mapping region string to variant list
        """
        results = {}

        for region in regions:
            chr_name = region.get("chromosome", region.get("chr", ""))
            start = region.get("start", 0)
            end = region.get("end", 0)
            region_str = f"{chr_name}:{start}-{end}"

            try:
                variants = self.get_variants_by_region(
                    species=species,
                    chromosome=chr_name,
                    start=start,
                    end=end,
                    limit=limit_per_region,
                )
                results[region_str] = variants
            except EVAError as e:
                logger.warning(f"Failed to search region {region_str}: {e}")
                results[region_str] = []

        return results

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_variants_vcf(
        self,
        species: str,
        variants: List[VariantInfo],
        include_annotations: bool = True,
    ) -> str:
        """
        Export variants in VCF format.

        Args:
            species: Species identifier
            variants: List of VariantInfo objects
            include_annotations: Include annotation info in INFO field

        Returns:
            VCF formatted string
        """
        lines = [
            "##fileformat=VCFv4.2",
            f"##source=EVA-{species}",
            '##INFO=<ID=CT,Number=.,Type=String,Description="Consequence types">',
            '##INFO=<ID=GENE,Number=.,Type=String,Description="Gene symbols">',
            '##INFO=<ID=STUDIES,Number=.,Type=String,Description="Study IDs">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        ]

        for v in variants:
            if not v.chromosome or not v.start or not v.reference or not v.alternate:
                continue

            # Build INFO field
            info_parts = []
            if include_annotations:
                if v.consequence_types:
                    info_parts.append(f"CT={','.join(v.consequence_types)}")
                if v.genes:
                    info_parts.append(f"GENE={','.join(v.genes)}")
                if v.study_ids:
                    info_parts.append(f"STUDIES={','.join(v.study_ids)}")

            info = ";".join(info_parts) if info_parts else "."

            line = "\t".join(
                [
                    str(v.chromosome),
                    str(v.start),
                    v.id or ".",
                    v.reference,
                    v.alternate,
                    ".",
                    "PASS",
                    info,
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_variants_tsv(
        self,
        variants: List[VariantInfo],
    ) -> str:
        """
        Export variants in TSV format.

        Args:
            variants: List of VariantInfo objects

        Returns:
            TSV formatted string
        """
        lines = [
            "variant_id\tchromosome\tposition\treference\talternate\ttype\tconsequences\tgenes\tstudies"
        ]

        for v in variants:
            line = "\t".join(
                [
                    v.id or "",
                    v.chromosome or "",
                    str(v.start or ""),
                    v.reference or "",
                    v.alternate or "",
                    v.variant_type or "",
                    ",".join(v.consequence_types),
                    ",".join(v.genes),
                    ",".join(v.study_ids),
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_variants_json(
        self,
        variants: List[VariantInfo],
        include_raw: bool = False,
    ) -> str:
        """
        Export variants in JSON format.

        Args:
            variants: List of VariantInfo objects
            include_raw: Include raw API response data

        Returns:
            JSON formatted string
        """
        data = []
        for v in variants:
            v_dict = v.to_dict()
            if not include_raw:
                v_dict.pop("raw_data", None)
            data.append(v_dict)

        return json.dumps(
            {
                "total": len(data),
                "variants": data,
            },
            indent=2,
        )

    def export_frequencies_tsv(
        self,
        species: str,
        variant_ids: List[str],
    ) -> str:
        """
        Export population frequencies for multiple variants.

        Args:
            species: Species identifier
            variant_ids: List of variant rs IDs

        Returns:
            TSV formatted string with population frequencies
        """
        lines = ["variant_id\tpopulation\tstudy_id\tref_allele_freq\talt_allele_freq"]

        for variant_id in variant_ids:
            try:
                freqs = self.get_population_frequencies(species, variant_id)
                for f in freqs:
                    line = "\t".join(
                        [
                            variant_id,
                            f.population,
                            f.study_id or "",
                            f"{f.ref_allele_freq:.6f}" if f.ref_allele_freq is not None else "",
                            f"{f.alt_allele_freq:.6f}" if f.alt_allele_freq is not None else "",
                        ]
                    )
                    lines.append(line)
            except EVAError:
                continue

        return "\n".join(lines)

    # =========================================================================
    # Comparison Methods
    # =========================================================================

    def compare_variants_across_species(
        self,
        variant_id: str,
        species_list: List[str],
    ) -> Dict[str, Optional[VariantInfo]]:
        """
        Check if a variant exists across multiple species.

        Args:
            variant_id: Variant rs ID
            species_list: List of species identifiers

        Returns:
            Dict mapping species to VariantInfo (or None if not found)
        """
        results = {}

        for species in species_list:
            try:
                variant = self.get_variant_by_id(species, variant_id)
                results[species] = variant
            except EVAError:
                results[species] = None

        return results

    def find_shared_variants(
        self,
        species: str,
        gene1: str,
        gene2: str,
        limit: int = 100,
    ) -> List[VariantInfo]:
        """
        Find variants that affect both genes (e.g., for fusion genes).

        Args:
            species: Species identifier
            gene1: First gene symbol
            gene2: Second gene symbol
            limit: Maximum results

        Returns:
            List of variants affecting both genes
        """
        variants1 = self.get_variants_by_gene(species, gene1, limit=limit * 5)
        variants2 = self.get_variants_by_gene(species, gene2, limit=limit * 5)

        # Find shared by variant ID or location
        ids1 = {v.variant_string or v.id for v in variants1 if v.variant_string or v.id}
        ids2 = {v.variant_string or v.id for v in variants2 if v.variant_string or v.id}

        shared_ids = ids1 & ids2

        shared = [v for v in variants1 if (v.variant_string or v.id) in shared_ids]
        return shared[:limit]

    # =========================================================================
    # Batch Operations with Error Tracking
    # =========================================================================

    def batch_get_variants_by_ids(
        self,
        species: str,
        variant_ids: List[str],
    ) -> BatchResult:
        """
        Get multiple variants by their IDs with error tracking.

        Args:
            species: Species identifier
            variant_ids: List of variant IDs (rs IDs)

        Returns:
            BatchResult with VariantInfo objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(variant_ids))

        for var_id in variant_ids:
            try:
                variant = self.get_variant_by_id(species, var_id)
                if variant:
                    result.add_success(variant)
                else:
                    result.add_failure(var_id, "Variant not found")
            except EVANotFoundError as e:
                result.add_failure(var_id, f"Not found: {e}")
            except EVAError as e:
                result.add_failure(var_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_get_variants_by_genes(
        self,
        species: str,
        gene_names: List[str],
    ) -> BatchResult:
        """
        Get variants for multiple genes with error tracking.

        Args:
            species: Species identifier
            gene_names: List of gene names

        Returns:
            BatchResult with lists of VariantInfo per gene
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(gene_names))

        for gene_name in gene_names:
            try:
                variants = self.get_variants_by_gene(species, gene_name)
                result.add_success(
                    {
                        "gene": gene_name,
                        "variants": variants,
                        "count": len(variants),
                    }
                )
            except EVANotFoundError as e:
                result.add_failure(gene_name, f"Not found: {e}")
            except EVAError as e:
                result.add_failure(gene_name, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_build_variant_profiles(
        self,
        species: str,
        variant_ids: List[str],
    ) -> BatchResult:
        """
        Build comprehensive profiles for multiple variants.

        Args:
            species: Species identifier
            variant_ids: List of variant IDs

        Returns:
            BatchResult with VariantProfile objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(variant_ids))

        for var_id in variant_ids:
            try:
                variant = self.get_variant_by_id(species, var_id)
                if not variant:
                    result.add_failure(var_id, "Variant not found")
                    continue

                profile = VariantProfile(variant=variant)

                # Determine highest impact
                if variant.consequence_types:
                    impacts = []
                    for ct in variant.consequence_types:
                        ct_info = CONSEQUENCE_TYPES.get(ct, {})
                        if ct_info.get("impact"):
                            impacts.append(ct_info["impact"])
                    if "HIGH" in impacts:
                        profile.impact = "HIGH"
                    elif "MODERATE" in impacts:
                        profile.impact = "MODERATE"
                    elif "LOW" in impacts:
                        profile.impact = "LOW"
                    else:
                        profile.impact = "MODIFIER"

                # Get population frequencies
                try:
                    freqs = self.get_population_frequencies(species, var_id)
                    profile.population_frequencies = freqs
                except EVAError:
                    pass

                result.add_success(profile)

            except EVAError as e:
                result.add_failure(var_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def analyze_region_variants(
        self,
        species: str,
        chromosome: str,
        start: int,
        end: int,
    ) -> RegionSummary:
        """
        Analyze variants in a genomic region.

        Args:
            species: Species identifier
            chromosome: Chromosome name
            start: Start position
            end: End position

        Returns:
            RegionSummary with statistics
        """
        summary = RegionSummary(
            chromosome=chromosome,
            start=start,
            end=end,
            species=species,
        )

        variants = self.get_variants_by_region(species, chromosome, start, end, limit=1000)
        summary.total_variants = len(variants)

        consequence_counts: Dict[str, int] = defaultdict(int)
        impact_counts: Dict[str, int] = defaultdict(int)
        gene_counts: Dict[str, int] = defaultdict(int)

        for variant in variants:
            # Count variant types
            if variant.variant_type == "SNV" or variant.variant_type == "SNP":
                summary.snvs += 1
            elif variant.variant_type in ["INDEL", "INS", "DEL"]:
                summary.indels += 1

            # Count consequences
            for ct in variant.consequence_types:
                consequence_counts[ct] += 1
                ct_info = CONSEQUENCE_TYPES.get(ct, {})
                if ct_info.get("impact"):
                    impact_counts[ct_info["impact"]] += 1

            # Count genes
            for gene in variant.genes:
                gene_counts[gene] += 1

        summary.consequence_counts = dict(consequence_counts)
        summary.impact_counts = dict(impact_counts)
        summary.gene_counts = dict(gene_counts)

        return summary

    def analyze_gene_variants(
        self,
        species: str,
        gene_name: str,
    ) -> GeneVariantSummary:
        """
        Analyze all variants affecting a gene.

        Args:
            species: Species identifier
            gene_name: Gene name

        Returns:
            GeneVariantSummary with statistics
        """
        summary = GeneVariantSummary(
            gene_name=gene_name,
            species=species,
        )

        variants = self.get_variants_by_gene(species, gene_name, limit=1000)
        summary.total_variants = len(variants)
        summary.variants = variants[:100]  # Store first 100

        lof_consequences = {
            "stop_gained",
            "frameshift_variant",
            "splice_acceptor_variant",
            "splice_donor_variant",
            "start_lost",
            "stop_lost",
        }

        for variant in variants:
            for ct in variant.consequence_types:
                ct_info = CONSEQUENCE_TYPES.get(ct, {})

                # Count impacts
                if ct_info.get("impact") == "HIGH":
                    summary.high_impact += 1
                elif ct_info.get("impact") == "MODERATE":
                    summary.moderate_impact += 1

                # Count specific types
                if ct == "missense_variant":
                    summary.missense_variants += 1
                    summary.coding_variants += 1
                elif ct == "synonymous_variant":
                    summary.synonymous_variants += 1
                    summary.coding_variants += 1
                elif ct in lof_consequences:
                    summary.lof_variants += 1
                    summary.coding_variants += 1

        return summary

    def analyze_frequency_distribution(
        self,
        species: str,
        variant_id: str,
    ) -> FrequencyAnalysis:
        """
        Analyze allele frequency distribution across populations.

        Args:
            species: Species identifier
            variant_id: Variant ID

        Returns:
            FrequencyAnalysis with distribution data
        """
        analysis = FrequencyAnalysis(variant_id=variant_id)

        freqs = self.get_population_frequencies(species, variant_id)

        frequencies = []
        for pf in freqs:
            if pf.alt_allele_freq is not None:
                analysis.populations[pf.population] = pf.alt_allele_freq
                frequencies.append(pf.alt_allele_freq)

        if frequencies:
            analysis.max_frequency = max(frequencies)
            analysis.min_frequency = min(frequencies)
            analysis.mean_frequency = sum(frequencies) / len(frequencies)

            # Categorize based on max frequency
            max_f = analysis.max_frequency
            if max_f >= 0.05:
                analysis.frequency_category = "common"
            elif max_f >= 0.01:
                analysis.frequency_category = "low_frequency"
            elif max_f >= 0.001:
                analysis.frequency_category = "rare"
            elif max_f >= 0.0001:
                analysis.frequency_category = "very_rare"
            else:
                analysis.frequency_category = "ultra_rare"

        return analysis

    def filter_variants_by_impact(
        self,
        variants: List[VariantInfo],
        min_impact: str = "MODERATE",
    ) -> List[VariantInfo]:
        """
        Filter variants by minimum impact level.

        Args:
            variants: List of variants to filter
            min_impact: Minimum impact level (HIGH, MODERATE, LOW, MODIFIER)

        Returns:
            Filtered list of variants
        """
        impact_order = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}
        min_level = impact_order.get(min_impact, 0)

        filtered = []
        for variant in variants:
            max_impact = 0
            for ct in variant.consequence_types:
                ct_info = CONSEQUENCE_TYPES.get(ct, {})
                impact = ct_info.get("impact", "MODIFIER")
                max_impact = max(max_impact, impact_order.get(impact, 0))

            if max_impact >= min_level:
                filtered.append(variant)

        return filtered

    def filter_variants_by_frequency(
        self,
        species: str,
        variants: List[VariantInfo],
        max_frequency: float = 0.01,
        population: Optional[str] = None,
    ) -> List[VariantInfo]:
        """
        Filter variants by maximum allele frequency.

        Args:
            species: Species identifier
            variants: List of variants to filter
            max_frequency: Maximum allele frequency
            population: Specific population to check (optional)

        Returns:
            Filtered list of variants
        """
        filtered = []
        for variant in variants:
            if not variant.id:
                continue

            try:
                freqs = self.get_population_frequencies(species, variant.id)

                passes = True
                for pf in freqs:
                    if population and pf.population != population:
                        continue
                    if pf.alt_allele_freq is not None and pf.alt_allele_freq > max_frequency:
                        passes = False
                        break

                if passes:
                    filtered.append(variant)
            except EVAError:
                # Include variants without frequency data
                filtered.append(variant)

        return filtered

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_variants_to_vcf(
        self,
        variants: List[VariantInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export variants to VCF format.

        Args:
            variants: List of VariantInfo objects
            include_header: Include VCF header

        Returns:
            VCF formatted string
        """
        lines = []

        if include_header:
            lines.append("##fileformat=VCFv4.2")
            lines.append("##source=EVAClient")
            lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

        for v in variants:
            if v.chromosome and v.start and v.reference and v.alternate:
                info_parts = []
                if v.consequence_types:
                    info_parts.append(f"CSQ={','.join(v.consequence_types)}")
                if v.genes:
                    info_parts.append(f"GENES={','.join(v.genes)}")

                info = ";".join(info_parts) if info_parts else "."

                lines.append(
                    "\t".join(
                        [
                            v.chromosome,
                            str(v.start),
                            v.id or ".",
                            v.reference,
                            v.alternate,
                            ".",
                            "PASS",
                            info,
                        ]
                    )
                )

        return "\n".join(lines)

    def export_variants_to_tsv(
        self,
        variants: List[VariantInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export variants to TSV format.

        Args:
            variants: List of VariantInfo objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "id",
                "chromosome",
                "start",
                "end",
                "ref",
                "alt",
                "type",
                "consequences",
                "genes",
            ]
            lines.append("\t".join(headers))

        for v in variants:
            row = [
                v.id or "",
                v.chromosome or "",
                str(v.start) if v.start else "",
                str(v.end) if v.end else "",
                v.reference or "",
                v.alternate or "",
                v.variant_type or "",
                ",".join(v.consequence_types),
                ",".join(v.genes),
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
            include_items: Include successful items

        Returns:
            JSON string
        """
        output = result.to_dict()
        if include_items:
            output["items"] = [
                item.to_dict() if hasattr(item, "to_dict") else item for item in result.successful
            ]
        return json.dumps(output, indent=2, default=str)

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
        logger.info("Closed EVA client")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_eva_client(**kwargs) -> EVAClient:
    """Get a pre-configured EVA client."""
    return EVAClient(**kwargs)


def normalize_species_id(species: str, assembly: Optional[str] = None) -> str:
    """
    Normalize a species identifier to EVA format.

    Args:
        species: Species name or code
        assembly: Optional assembly code

    Returns:
        EVA-formatted species identifier (taxonomy_assembly)
    """
    # Check predefined species first
    species_lower = species.lower().strip().replace(" ", "_")
    if species_lower in EVA_SPECIES:
        return EVA_SPECIES[species_lower]

    # If already in EVA format, return as-is
    if "_" in species and not assembly:
        return species_lower

    # Combine with assembly if provided
    if assembly:
        return f"{species_lower}_{assembly.lower()}"

    return species_lower


# Species info functions
def get_species_info(species_id: str) -> Optional[Dict[str, Any]]:
    """Get detailed species information."""
    return SPECIES_INFO.get(species_id)


def list_supported_species() -> List[str]:
    """List supported species identifiers."""
    return list(EVA_SPECIES.keys())


def list_plant_species() -> List[str]:
    """List supported plant species."""
    plants = ["arabidopsis", "rice", "maize", "wheat", "tomato", "potato", "soybean", "barley"]
    return [s for s in plants if s in EVA_SPECIES]


# Variant type functions
def list_variant_types() -> Dict[str, Dict[str, str]]:
    """Get variant type definitions."""
    return VARIANT_TYPES.copy()


def get_variant_type_info(var_type: str) -> Optional[Dict[str, str]]:
    """Get information about a variant type."""
    return VARIANT_TYPES.get(var_type)


# Consequence type functions
def list_consequence_types() -> Dict[str, Dict[str, str]]:
    """Get consequence type definitions."""
    return CONSEQUENCE_TYPES.copy()


def get_consequence_info(consequence: str) -> Optional[Dict[str, str]]:
    """Get information about a consequence type."""
    return CONSEQUENCE_TYPES.get(consequence)


def get_high_impact_consequences() -> List[str]:
    """Get list of high impact consequence types."""
    return [k for k, v in CONSEQUENCE_TYPES.items() if v.get("impact") == "HIGH"]


def get_coding_consequences() -> List[str]:
    """Get list of coding consequence types."""
    coding = [
        "missense_variant",
        "synonymous_variant",
        "frameshift_variant",
        "stop_gained",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
    ]
    return [c for c in coding if c in CONSEQUENCE_TYPES]


# Impact functions
def list_impact_categories() -> Dict[str, Dict[str, Any]]:
    """Get impact category definitions."""
    return IMPACT_CATEGORIES.copy()


# Population functions
def list_population_codes() -> Dict[str, Dict[str, str]]:
    """Get population codes."""
    return POPULATION_CODES.copy()


# Frequency functions
def list_frequency_thresholds() -> Dict[str, Dict[str, Any]]:
    """Get allele frequency threshold definitions."""
    return FREQUENCY_THRESHOLDS.copy()


def categorize_frequency(frequency: float) -> str:
    """Categorize an allele frequency."""
    if frequency >= 0.05:
        return "common"
    elif frequency >= 0.01:
        return "low_frequency"
    elif frequency >= 0.001:
        return "rare"
    elif frequency >= 0.0001:
        return "very_rare"
    else:
        return "ultra_rare"


# Pathogenicity prediction functions
def list_sift_predictions() -> Dict[str, Dict[str, Any]]:
    """Get SIFT prediction definitions."""
    return SIFT_PREDICTIONS.copy()


def list_polyphen_predictions() -> Dict[str, Dict[str, Any]]:
    """Get PolyPhen prediction definitions."""
    return POLYPHEN_PREDICTIONS.copy()


# Batch convenience functions
def batch_lookup_variants(
    species: str,
    variant_ids: List[str],
) -> BatchResult:
    """
    Look up multiple variants with error tracking.

    Args:
        species: Species identifier
        variant_ids: List of variant IDs

    Returns:
        BatchResult with VariantInfo objects
    """
    with get_eva_client() as client:
        return client.batch_get_variants_by_ids(species, variant_ids)


def analyze_gene_variants(
    species: str,
    gene_name: str,
) -> GeneVariantSummary:
    """
    Analyze variants for a gene.

    Args:
        species: Species identifier
        gene_name: Gene name

    Returns:
        GeneVariantSummary
    """
    with get_eva_client() as client:
        return client.analyze_gene_variants(species, gene_name)


def analyze_region(
    species: str,
    chromosome: str,
    start: int,
    end: int,
) -> RegionSummary:
    """
    Analyze variants in a region.

    Args:
        species: Species identifier
        chromosome: Chromosome name
        start: Start position
        end: End position

    Returns:
        RegionSummary
    """
    with get_eva_client() as client:
        return client.analyze_region_variants(species, chromosome, start, end)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("EVA Client - Quick Test")
    print("=" * 70)

    with get_eva_client() as client:
        # Test species list
        print("\n1. Getting species list...")
        try:
            species = client.get_species_list()
            print(f"   Found {len(species)} species in EVA")
            for sp in species[:5]:
                print(f"   - {sp.scientific_name} ({sp.species_id})")
        except EVAError as e:
            print(f"   Error: {e}")

        # Test variant search by rs ID
        print("\n2. Looking up variant rs699 (human)...")
        try:
            variant = client.get_variant_by_id("hsapiens_grch38", "rs699")
            if variant:
                print(f"   ID: {variant.id}")
                print(f"   Location: {variant.location}")
                print(f"   Type: {variant.variant_type}")
                print(f"   Ref/Alt: {variant.reference}/{variant.alternate}")
                print(f"   Consequence types: {variant.consequence_types[:3]}")
                print(f"   Genes: {variant.genes}")
            else:
                print("   Variant not found")
        except EVAError as e:
            print(f"   Error: {e}")

        # Test region query
        print("\n3. Querying variants in region 1:100000-110000 (human)...")
        try:
            variants = client.get_variants_by_region(
                "hsapiens_grch38", "1", 100000, 110000, limit=5
            )
            print(f"   Found {len(variants)} variants:")
            for v in variants[:3]:
                print(f"   - {v.id or v.variant_string}: {v.consequence_types[:2]}")
        except EVAError as e:
            print(f"   Error: {e}")

        # Test gene query
        print("\n4. Querying variants in BRCA1 gene (human)...")
        try:
            variants = client.get_variants_by_gene("hsapiens_grch38", "BRCA1", limit=5)
            print(f"   Found {len(variants)} variants:")
            for v in variants[:3]:
                print(f"   - {v.id or v.variant_string}: {v.consequence_types[:2]}")
        except EVAError as e:
            print(f"   Error: {e}")

        # Test population frequencies
        print("\n5. Getting population frequencies for rs699...")
        try:
            freqs = client.get_population_frequencies("hsapiens_grch38", "rs699")
            print(f"   Found {len(freqs)} frequency records:")
            for f in freqs[:3]:
                if f.alt_allele_freq is not None:
                    print(f"   - {f.population}: AF={f.alt_allele_freq:.4f}")
        except EVAError as e:
            print(f"   Error: {e}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
