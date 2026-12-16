"""
WheatIS (Wheat Information System) / FAIDARE Client.

This module provides a production-ready client for querying the WheatIS
federated search portal and FAIDARE (FAIR Data-finder for Agronomic REsearch)
for wheat and other plant genetic resources data.

WheatIS Portal:
- Primary: https://urgi.versailles.inrae.fr/wheatis/
- API Docs: https://urgi.versailles.inrae.fr/faidare/swagger-ui/index.html

WheatIS provides federated search across:
- Gene/marker data from multiple databases
- Germplasm/genetic resources data
- Phenotype/trial study data
- Publication data
- QTL and genomic feature data

FAIDARE (FAIR Data-finder for Agronomic REsearch):
- Parent portal that WheatIS is based on
- Provides BrAPI-compliant search across 40+ plant databases worldwide
- Supports Elasticsearch-based full-text search with filtering

Features:
- Federated search across international wheat databases
- Search genes/markers by name, description, or database
- Search germplasm by name, species, or source
- Search phenotype studies and trials
- Search publications
- Autocomplete/suggestion support
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation:
- Swagger UI: https://urgi.versailles.inrae.fr/faidare/swagger-ui/index.html
- BrAPI Spec: https://brapi.org/specification

Example usage:
    # Create client for WheatIS
    client = WheatISClient()

    # Search for wheat genes
    results = client.search("Vrn-A1")

    # Search germplasm
    germplasm = client.search_germplasm("Chinese Spring")

    # Search studies/trials
    studies = client.search_studies(crop="wheat", location="France")

    # Get suggestions/autocomplete
    suggestions = client.suggest("flowering")
"""

import hashlib
import json
import logging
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


class WheatISServer(Enum):
    """Supported WheatIS/FAIDARE server instances."""

    WHEATIS = "wheatis"  # Wheat-specific portal
    FAIDARE = "faidare"  # Full FAIDARE portal (all crops)
    CUSTOM = "custom"


@dataclass
class WheatISConfig:
    """Configuration for WheatIS client."""

    server: WheatISServer
    base_url: str
    name: str
    rate_limit: float = 5.0  # requests per second
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 30  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 0.5


# Pre-configured server instances
SERVER_CONFIGS = {
    WheatISServer.WHEATIS: WheatISConfig(
        server=WheatISServer.WHEATIS,
        base_url="https://urgi.versailles.inrae.fr/wheatis",
        name="WheatIS",
        rate_limit=5.0,
    ),
    WheatISServer.FAIDARE: WheatISConfig(
        server=WheatISServer.FAIDARE,
        base_url="https://urgi.versailles.inrae.fr/faidare",
        name="FAIDARE",
        rate_limit=5.0,
    ),
}


# Data types supported by WheatIS/FAIDARE
class DataType(Enum):
    """Data types available in WheatIS/FAIDARE search."""

    GERMPLASM = "Germplasm"
    STUDY = "Study"
    SITE = "Site"
    GENE = "Gene"
    MARKER = "Marker"
    QTL = "QTL"
    GWAS = "GWAS"
    TRAIT = "Trait"
    PUBLICATION = "Publication"
    ANNOTATION = "Annotation"


# Common wheat species names
WHEAT_SPECIES = {
    "bread_wheat": "Triticum aestivum",
    "durum_wheat": "Triticum turgidum subsp. durum",
    "emmer_wheat": "Triticum turgidum subsp. dicoccum",
    "wild_emmer": "Triticum turgidum subsp. dicoccoides",
    "einkorn": "Triticum monococcum",
    "spelt": "Triticum spelta",
    "wild_wheat": "Triticum urartu",
    "aegilops": "Aegilops tauschii",
}


# =============================================================================
# Data Classes for WheatIS Responses
# =============================================================================


@dataclass
class SearchResult:
    """
    Generic search result from WheatIS/FAIDARE.

    Represents any type of data returned by the federated search.
    """

    identifier: str
    name: str
    entry_type: str
    description: Optional[str] = None
    species: Optional[str] = None
    database_name: Optional[str] = None
    url: Optional[str] = None
    score: Optional[float] = None
    # Additional metadata
    node: Optional[str] = None  # Source database node
    source: Optional[str] = None
    annotations: List[str] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "identifier": self.identifier,
            "name": self.name,
            "entry_type": self.entry_type,
            "description": self.description,
            "species": self.species,
            "database_name": self.database_name,
            "url": self.url,
            "score": self.score,
            "node": self.node,
            "source": self.source,
            "annotations": self.annotations,
            "properties": self.properties,
        }


@dataclass
class GermplasmResult:
    """
    Germplasm/accession search result from WheatIS/FAIDARE.

    Represents genetic resources from genebanks and research collections.
    """

    germplasm_id: str
    name: str
    accession_number: Optional[str] = None
    pui: Optional[str] = None  # Permanent Unique Identifier
    species: Optional[str] = None
    genus: Optional[str] = None
    subtaxa: Optional[str] = None
    common_crop_name: Optional[str] = None
    holding_institute: Optional[str] = None
    institute_code: Optional[str] = None
    biological_status: Optional[str] = None
    country_of_origin: Optional[str] = None
    collection_date: Optional[str] = None
    source_database: Optional[str] = None
    url: Optional[str] = None
    # Pedigree and taxonomy
    pedigree: Optional[str] = None
    taxon_ids: List[Dict[str, str]] = field(default_factory=list)
    synonyms: List[str] = field(default_factory=list)
    donors: List[Dict[str, Any]] = field(default_factory=list)
    # Additional info
    external_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_id": self.germplasm_id,
            "name": self.name,
            "accession_number": self.accession_number,
            "pui": self.pui,
            "species": self.species,
            "genus": self.genus,
            "subtaxa": self.subtaxa,
            "common_crop_name": self.common_crop_name,
            "holding_institute": self.holding_institute,
            "institute_code": self.institute_code,
            "biological_status": self.biological_status,
            "country_of_origin": self.country_of_origin,
            "collection_date": self.collection_date,
            "source_database": self.source_database,
            "url": self.url,
            "pedigree": self.pedigree,
            "taxon_ids": self.taxon_ids,
            "synonyms": self.synonyms,
            "donors": self.donors,
            "external_references": self.external_references,
            "properties": self.properties,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.name or self.accession_number or self.germplasm_id


@dataclass
class GeneResult:
    """
    Gene/marker search result from WheatIS/FAIDARE.

    Represents genes, markers, and other genomic features.
    """

    gene_id: str
    name: str
    symbol: Optional[str] = None
    description: Optional[str] = None
    species: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    strand: Optional[str] = None
    biotype: Optional[str] = None
    source_database: Optional[str] = None
    url: Optional[str] = None
    # Cross-references
    ensembl_id: Optional[str] = None
    uniprot_id: Optional[str] = None
    aliases: List[str] = field(default_factory=list)
    go_terms: List[str] = field(default_factory=list)
    # Annotations
    functional_annotation: Optional[str] = None
    interpro_domains: List[str] = field(default_factory=list)
    external_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "name": self.name,
            "symbol": self.symbol,
            "description": self.description,
            "species": self.species,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "biotype": self.biotype,
            "source_database": self.source_database,
            "url": self.url,
            "ensembl_id": self.ensembl_id,
            "uniprot_id": self.uniprot_id,
            "aliases": self.aliases,
            "go_terms": self.go_terms,
            "functional_annotation": self.functional_annotation,
            "interpro_domains": self.interpro_domains,
            "external_references": self.external_references,
            "properties": self.properties,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome:
            if self.start and self.end:
                strand_str = f"({self.strand})" if self.strand else ""
                return f"{self.chromosome}:{self.start}-{self.end}{strand_str}"
            return self.chromosome
        return None

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.symbol or self.name or self.gene_id


@dataclass
class MarkerResult:
    """
    Genetic marker search result from WheatIS/FAIDARE.

    Represents SSR, SNP, DArT, and other marker types.
    """

    marker_id: str
    name: str
    marker_type: Optional[str] = None  # SSR, SNP, DArT, RFLP, etc.
    species: Optional[str] = None
    chromosome: Optional[str] = None
    position: Optional[float] = None  # Genetic position (cM)
    physical_position: Optional[int] = None  # Physical position (bp)
    reference_allele: Optional[str] = None
    alternate_alleles: List[str] = field(default_factory=list)
    source_database: Optional[str] = None
    url: Optional[str] = None
    # Primer information (for PCR markers)
    primer_forward: Optional[str] = None
    primer_reverse: Optional[str] = None
    product_size: Optional[str] = None
    # Associated data
    aliases: List[str] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    associated_traits: List[str] = field(default_factory=list)
    external_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_id": self.marker_id,
            "name": self.name,
            "marker_type": self.marker_type,
            "species": self.species,
            "chromosome": self.chromosome,
            "position": self.position,
            "physical_position": self.physical_position,
            "reference_allele": self.reference_allele,
            "alternate_alleles": self.alternate_alleles,
            "source_database": self.source_database,
            "url": self.url,
            "primer_forward": self.primer_forward,
            "primer_reverse": self.primer_reverse,
            "product_size": self.product_size,
            "aliases": self.aliases,
            "associated_genes": self.associated_genes,
            "associated_traits": self.associated_traits,
            "external_references": self.external_references,
            "properties": self.properties,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return self.name or self.marker_id


@dataclass
class StudyResult:
    """
    Study/trial search result from WheatIS/FAIDARE.

    Represents phenotyping studies, field trials, and experiments.
    """

    study_id: str
    name: str
    description: Optional[str] = None
    study_type: Optional[str] = None
    start_date: Optional[str] = None
    end_date: Optional[str] = None
    active: Optional[bool] = None
    # Location info
    location_name: Optional[str] = None
    location_country: Optional[str] = None
    latitude: Optional[float] = None
    longitude: Optional[float] = None
    # Program/trial info
    program_name: Optional[str] = None
    trial_name: Optional[str] = None
    crop: Optional[str] = None
    species: Optional[str] = None
    # Data availability
    observation_count: Optional[int] = None
    germplasm_count: Optional[int] = None
    variable_count: Optional[int] = None
    source_database: Optional[str] = None
    url: Optional[str] = None
    # Contact info
    contacts: List[Dict[str, Any]] = field(default_factory=list)
    data_links: List[Dict[str, Any]] = field(default_factory=list)
    external_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "study_id": self.study_id,
            "name": self.name,
            "description": self.description,
            "study_type": self.study_type,
            "start_date": self.start_date,
            "end_date": self.end_date,
            "active": self.active,
            "location_name": self.location_name,
            "location_country": self.location_country,
            "latitude": self.latitude,
            "longitude": self.longitude,
            "program_name": self.program_name,
            "trial_name": self.trial_name,
            "crop": self.crop,
            "species": self.species,
            "observation_count": self.observation_count,
            "germplasm_count": self.germplasm_count,
            "variable_count": self.variable_count,
            "source_database": self.source_database,
            "url": self.url,
            "contacts": self.contacts,
            "data_links": self.data_links,
            "external_references": self.external_references,
            "properties": self.properties,
        }


@dataclass
class SiteResult:
    """
    Site/location search result from WheatIS/FAIDARE.

    Represents experimental sites and locations.
    """

    site_id: str
    name: str
    country: Optional[str] = None
    country_code: Optional[str] = None
    institution: Optional[str] = None
    latitude: Optional[float] = None
    longitude: Optional[float] = None
    altitude: Optional[float] = None
    description: Optional[str] = None
    source_database: Optional[str] = None
    url: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "site_id": self.site_id,
            "name": self.name,
            "country": self.country,
            "country_code": self.country_code,
            "institution": self.institution,
            "latitude": self.latitude,
            "longitude": self.longitude,
            "altitude": self.altitude,
            "description": self.description,
            "source_database": self.source_database,
            "url": self.url,
            "properties": self.properties,
        }

    @property
    def coordinates(self) -> Optional[str]:
        """Return formatted coordinates."""
        if self.latitude is not None and self.longitude is not None:
            return f"{self.latitude:.4f}, {self.longitude:.4f}"
        return None


@dataclass
class Suggestion:
    """Autocomplete suggestion from WheatIS/FAIDARE."""

    text: str
    category: Optional[str] = None
    count: Optional[int] = None
    score: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "text": self.text,
            "category": self.category,
            "count": self.count,
            "score": self.score,
        }


@dataclass
class SearchResponse:
    """Complete search response with pagination and facets."""

    results: List[SearchResult]
    total_count: int
    page: int
    page_size: int
    total_pages: int
    facets: Dict[str, List[Dict[str, Any]]] = field(default_factory=dict)
    query: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "results": [r.to_dict() for r in self.results],
            "total_count": self.total_count,
            "page": self.page,
            "page_size": self.page_size,
            "total_pages": self.total_pages,
            "facets": self.facets,
            "query": self.query,
        }


@dataclass
class QTLResult:
    """
    QTL (Quantitative Trait Locus) search result from WheatIS/FAIDARE.

    Represents mapped QTL from linkage analysis or GWAS studies.
    """

    qtl_id: str
    name: str
    trait_name: Optional[str] = None
    chromosome: Optional[str] = None
    start_position: Optional[float] = None  # Genetic position (cM) or physical
    end_position: Optional[float] = None
    peak_position: Optional[float] = None
    lod_score: Optional[float] = None
    effect_size: Optional[float] = None
    species: Optional[str] = None
    population: Optional[str] = None
    study: Optional[str] = None
    flanking_markers: List[str] = field(default_factory=list)
    peak_marker: Optional[str] = None
    source_database: Optional[str] = None
    url: Optional[str] = None
    external_references: List[Dict[str, str]] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "name": self.name,
            "trait_name": self.trait_name,
            "chromosome": self.chromosome,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "peak_position": self.peak_position,
            "lod_score": self.lod_score,
            "effect_size": self.effect_size,
            "species": self.species,
            "population": self.population,
            "study": self.study,
            "flanking_markers": self.flanking_markers,
            "peak_marker": self.peak_marker,
            "source_database": self.source_database,
            "url": self.url,
            "external_references": self.external_references,
            "properties": self.properties,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome:
            if self.start_position and self.end_position:
                return f"{self.chromosome}:{self.start_position:.2f}-{self.end_position:.2f}"
            elif self.peak_position:
                return f"{self.chromosome}:{self.peak_position:.2f}"
            return self.chromosome
        return None


@dataclass
class TraitResult:
    """
    Trait search result from WheatIS/FAIDARE.

    Represents phenotypic traits and observation variables.
    """

    trait_id: str
    name: str
    description: Optional[str] = None
    ontology_id: Optional[str] = None
    ontology_name: Optional[str] = None
    trait_class: Optional[str] = None  # e.g., "Agronomic", "Morphological"
    entity: Optional[str] = None  # The entity being observed
    attribute: Optional[str] = None  # The attribute being measured
    method: Optional[str] = None  # Measurement method
    scale: Optional[str] = None  # Measurement scale
    synonyms: List[str] = field(default_factory=list)
    xrefs: List[str] = field(default_factory=list)  # Cross-references to other ontologies
    source_database: Optional[str] = None
    url: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "name": self.name,
            "description": self.description,
            "ontology_id": self.ontology_id,
            "ontology_name": self.ontology_name,
            "trait_class": self.trait_class,
            "entity": self.entity,
            "attribute": self.attribute,
            "method": self.method,
            "scale": self.scale,
            "synonyms": self.synonyms,
            "xrefs": self.xrefs,
            "source_database": self.source_database,
            "url": self.url,
            "properties": self.properties,
        }


@dataclass
class PublicationResult:
    """
    Publication search result from WheatIS/FAIDARE.

    Represents scientific publications associated with data.
    """

    publication_id: str
    title: str
    authors: List[str] = field(default_factory=list)
    journal: Optional[str] = None
    year: Optional[int] = None
    volume: Optional[str] = None
    pages: Optional[str] = None
    doi: Optional[str] = None
    pmid: Optional[str] = None
    abstract: Optional[str] = None
    keywords: List[str] = field(default_factory=list)
    source_database: Optional[str] = None
    url: Optional[str] = None
    # Associated data
    associated_germplasm: List[str] = field(default_factory=list)
    associated_genes: List[str] = field(default_factory=list)
    associated_qtls: List[str] = field(default_factory=list)
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "publication_id": self.publication_id,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "volume": self.volume,
            "pages": self.pages,
            "doi": self.doi,
            "pmid": self.pmid,
            "abstract": self.abstract,
            "keywords": self.keywords,
            "source_database": self.source_database,
            "url": self.url,
            "associated_germplasm": self.associated_germplasm,
            "associated_genes": self.associated_genes,
            "associated_qtls": self.associated_qtls,
            "properties": self.properties,
        }

    @property
    def citation(self) -> str:
        """Return formatted citation string."""
        author_str = ", ".join(self.authors[:3])
        if len(self.authors) > 3:
            author_str += " et al."
        parts = [author_str] if author_str else []
        if self.year:
            parts.append(f"({self.year})")
        parts.append(self.title)
        if self.journal:
            parts.append(self.journal)
        if self.volume:
            vol_str = self.volume
            if self.pages:
                vol_str += f": {self.pages}"
            parts.append(vol_str)
        return ". ".join(parts)


@dataclass
class PhenotypeResult:
    """
    Phenotype observation result from WheatIS/FAIDARE.

    Represents individual phenotype observations/measurements.
    """

    observation_id: str
    germplasm_id: str
    germplasm_name: Optional[str] = None
    trait_id: Optional[str] = None
    trait_name: Optional[str] = None
    value: Optional[str] = None
    unit: Optional[str] = None
    observation_time: Optional[str] = None
    study_id: Optional[str] = None
    study_name: Optional[str] = None
    location: Optional[str] = None
    season: Optional[str] = None
    replicate: Optional[str] = None
    collector: Optional[str] = None
    source_database: Optional[str] = None
    properties: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "observation_id": self.observation_id,
            "germplasm_id": self.germplasm_id,
            "germplasm_name": self.germplasm_name,
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "value": self.value,
            "unit": self.unit,
            "observation_time": self.observation_time,
            "study_id": self.study_id,
            "study_name": self.study_name,
            "location": self.location,
            "season": self.season,
            "replicate": self.replicate,
            "collector": self.collector,
            "source_database": self.source_database,
            "properties": self.properties,
        }


@dataclass
class DataSourceSummary:
    """Summary information about a federated data source."""

    source_id: str
    source_name: str
    base_url: Optional[str] = None
    description: Optional[str] = None
    institution: Optional[str] = None
    country: Optional[str] = None
    crops: List[str] = field(default_factory=list)
    data_types: List[str] = field(default_factory=list)
    germplasm_count: int = 0
    study_count: int = 0
    gene_count: int = 0
    marker_count: int = 0
    is_active: bool = True
    last_indexed: Optional[str] = None
    brapi_version: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_id": self.source_id,
            "source_name": self.source_name,
            "base_url": self.base_url,
            "description": self.description,
            "institution": self.institution,
            "country": self.country,
            "crops": self.crops,
            "data_types": self.data_types,
            "germplasm_count": self.germplasm_count,
            "study_count": self.study_count,
            "gene_count": self.gene_count,
            "marker_count": self.marker_count,
            "is_active": self.is_active,
            "last_indexed": self.last_indexed,
            "brapi_version": self.brapi_version,
        }


@dataclass
class FederatedSearchSummary:
    """Summary of a federated search across multiple sources."""

    query: str
    total_results: int
    sources_searched: int
    sources_with_results: int
    results_by_source: Dict[str, int] = field(default_factory=dict)
    results_by_type: Dict[str, int] = field(default_factory=dict)
    search_time_ms: Optional[int] = None
    facets: Dict[str, List[Dict[str, Any]]] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "query": self.query,
            "total_results": self.total_results,
            "sources_searched": self.sources_searched,
            "sources_with_results": self.sources_with_results,
            "results_by_source": self.results_by_source,
            "results_by_type": self.results_by_type,
            "search_time_ms": self.search_time_ms,
            "facets": self.facets,
        }


@dataclass
class GenomicRegion:
    """Represents a genomic region for range queries."""

    chromosome: str
    start: Optional[int] = None
    end: Optional[int] = None
    assembly: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "assembly": self.assembly,
        }

    def __str__(self) -> str:
        if self.start and self.end:
            return f"{self.chromosome}:{self.start}-{self.end}"
        return self.chromosome


@dataclass
class CrossReference:
    """Cross-reference between entries in different databases."""

    source_id: str
    source_type: str
    source_database: str
    target_id: str
    target_type: str
    target_database: str
    relationship: str = "related"  # e.g., "same_as", "derived_from", "associated_with"

    def to_dict(self) -> Dict[str, Any]:
        return {
            "source_id": self.source_id,
            "source_type": self.source_type,
            "source_database": self.source_database,
            "target_id": self.target_id,
            "target_type": self.target_type,
            "target_database": self.target_database,
            "relationship": self.relationship,
        }


@dataclass
class BatchSearchResult:
    """Result of a batch search operation."""

    queries: List[str]
    results: Dict[str, SearchResponse]
    total_results: int
    successful_queries: int
    failed_queries: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "queries": self.queries,
            "results": {q: r.to_dict() for q, r in self.results.items()},
            "total_results": self.total_results,
            "successful_queries": self.successful_queries,
            "failed_queries": self.failed_queries,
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


class WheatISError(Exception):
    """Base exception for WheatIS client errors."""

    pass


class WheatISConnectionError(WheatISError):
    """Connection error to WheatIS server."""

    pass


class WheatISNotFoundError(WheatISError):
    """Resource not found error."""

    pass


class WheatISValidationError(WheatISError):
    """Request validation error."""

    pass


class WheatISRateLimitError(WheatISError):
    """Rate limit exceeded error."""

    pass


class WheatISServerError(WheatISError):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# WheatIS Client
# =============================================================================


def _join(value: Any) -> Optional[str]:
    """FAIDARE returns species as a list; the dataclasses hold a string."""
    if isinstance(value, list):
        return ", ".join(str(v) for v in value if v) or None
    return value


class WheatISClient:
    """
    WheatIS / FAIDARE federated search client.

    Provides access to wheat and plant genetic resources data through
    the WheatIS portal and FAIDARE federated search infrastructure.

    Features:
    - Federated search across international databases
    - Gene/marker search
    - Germplasm search
    - Study/trial search
    - Autocomplete/suggestions
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client
        client = WheatISClient()

        # General search
        results = client.search("Vrn-A1")

        # Search specific data types
        genes = client.search_genes("flowering time")
        germplasm = client.search_germplasm("Chinese Spring")
        studies = client.search_studies(crop="wheat")

        # Get suggestions
        suggestions = client.suggest("vernaliz")
    """

    def __init__(
        self,
        server: Union[WheatISServer, str] = WheatISServer.WHEATIS,
        config: Optional[WheatISConfig] = None,
        base_url: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize WheatIS client.

        Args:
            server: The WheatIS server to connect to (enum or string name)
            config: Optional custom configuration (overrides server defaults)
            base_url: Optional base URL (for custom servers)
            enable_cache: Whether to enable response caching
        """
        # Handle string server names
        if isinstance(server, str):
            try:
                server = WheatISServer(server.lower())
            except ValueError:
                server = WheatISServer.CUSTOM

        self.server = server

        # Use provided config or get from defaults
        if config:
            self.config = config
        elif server == WheatISServer.CUSTOM:
            if not base_url:
                raise ValueError("base_url is required for custom WheatIS servers")
            self.config = WheatISConfig(
                server=server,
                base_url=base_url,
                name="Custom WheatIS Server",
            )
        else:
            self.config = SERVER_CONFIGS[server]

        # Override base_url if provided
        if base_url and server != WheatISServer.CUSTOM:
            self.config = WheatISConfig(
                server=self.config.server,
                base_url=base_url,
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
                "User-Agent": "AgBioData-MCP-WheatISClient/1.0",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized WheatIS client for {self.config.name} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
    ) -> Any:
        """
        Make an HTTP request to the WheatIS server.

        Args:
            endpoint: API endpoint (relative to base URL)
            method: HTTP method (GET, POST)
            params: Query parameters
            data: Request body for POST requests
            use_cache: Whether to use caching for this request

        Returns:
            Parsed JSON response

        Raises:
            WheatISConnectionError: On connection failure
            WheatISNotFoundError: When resource not found
            WheatISRateLimitError: When rate limited
            WheatISServerError: On server error
        """
        # Normalize endpoint
        endpoint = endpoint.lstrip("/")
        url = f"{self.config.base_url}/{endpoint}"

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
            logger.debug(f"WheatIS request: {method} {url}")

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
            if response.status_code == 404:
                raise WheatISNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise WheatISRateLimitError(
                    f"Rate limit exceeded. Retry after {retry_after} seconds."
                )
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    error_msg = error_data.get("message", str(response.text))
                except Exception:
                    error_msg = response.text
                raise WheatISValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse JSON response
            try:
                result = response.json()
            except json.JSONDecodeError:
                # Some endpoints may return empty responses
                result = {}

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise WheatISConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise WheatISConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise WheatISServerError(f"HTTP error: {e}", status_code=status_code)

    # =========================================================================
    # Connection and Discovery
    # =========================================================================

    def ping(self) -> bool:
        """
        Check if the WheatIS server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            # Try to access the main page or API endpoint
            response = self.session.get(
                self.config.base_url,
                timeout=self.config.timeout,
            )
            return response.status_code == 200
        except Exception:
            return False

    def get_data_sources(self) -> List[Dict[str, Any]]:
        """
        Get list of data sources (databases) in the federation.

        Returns:
            List of data source information dictionaries
        """
        try:
            response = self._make_request("api/sources")
            if isinstance(response, list):
                return response
            return response.get("sources", response.get("data", []))
        except WheatISError:
            return []

    def get_available_data_types(self) -> List[str]:
        """
        Get list of available data types for searching.

        Returns:
            List of data type names
        """
        return [dt.value for dt in DataType]

    # =========================================================================
    # General Search
    # =========================================================================

    def search(
        self,
        query: str,
        data_types: Optional[List[str]] = None,
        sources: Optional[List[str]] = None,
        species: Optional[str] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> SearchResponse:
        """
        Perform a federated search across all data types.

        Args:
            query: Search query string
            data_types: Filter by data types (Germplasm, Study, Gene, etc.)
            sources: Filter by source databases
            species: Filter by species name
            page: Page number (0-indexed)
            page_size: Results per page

        Returns:
            SearchResponse with results and pagination info
        """
        # The data-discovery API takes `query` (not `q`), ranks by relevance,
        # and always returns pages of 20; page_size is applied client-side.
        params = {
            "query": query,
            "page": page,
        }

        if data_types:
            params["types"] = ",".join(data_types)
        if sources:
            params["sources"] = ",".join(sources)
        if species:
            params["species"] = species

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            # Try alternative endpoint
            response = self._make_request("search", params=params)

        return self._parse_search_response(response, query, page, page_size)

    def search_advanced(
        self,
        query: Optional[str] = None,
        filters: Optional[Dict[str, Any]] = None,
        facets: Optional[List[str]] = None,
        sort_by: Optional[str] = None,
        sort_order: str = "desc",
        page: int = 0,
        page_size: int = 20,
    ) -> SearchResponse:
        """
        Perform an advanced search with filters and facets.

        Args:
            query: Search query string (optional)
            filters: Dictionary of filter criteria
            facets: List of facet fields to return
            sort_by: Field to sort by
            sort_order: Sort order (asc/desc)
            page: Page number
            page_size: Results per page

        Returns:
            SearchResponse with results, pagination, and facets
        """
        search_body = {
            "page": page,
            "pageSize": page_size,
        }

        if query:
            search_body["query"] = query
        if filters:
            search_body["filters"] = filters
        if facets:
            search_body["facets"] = facets
        if sort_by:
            search_body["sortBy"] = sort_by
            search_body["sortOrder"] = sort_order

        try:
            response = self._make_request(
                "api/search",
                method="POST",
                data=search_body,
                use_cache=False,
            )
        except WheatISNotFoundError:
            response = self._make_request(
                "search",
                method="POST",
                data=search_body,
                use_cache=False,
            )

        return self._parse_search_response(response, query, page, page_size)

    def _parse_search_response(
        self,
        response: Any,
        query: Optional[str],
        page: int,
        page_size: int,
    ) -> SearchResponse:
        """Parse search response into SearchResponse object."""
        if not isinstance(response, dict):
            return SearchResponse(
                results=[],
                total_count=0,
                page=page,
                page_size=page_size,
                total_pages=0,
                query=query,
            )

        # Extract results
        results_data = response.get(
            "content", response.get("results", response.get("data", response.get("hits", [])))
        )
        results = []

        for item in results_data[: page_size if page_size > 0 else None]:
            results.append(self._parse_search_result(item))

        # Extract pagination (FAIDARE caps totalElements at maxResults, 10000)
        total_count = response.get(
            "totalElements", response.get("totalCount", response.get("total", len(results)))
        )
        total_pages = (total_count + page_size - 1) // page_size if page_size > 0 else 0

        # Extract facets
        facets = response.get("facets", response.get("aggregations", {}))

        return SearchResponse(
            results=results,
            total_count=total_count,
            page=page,
            page_size=page_size,
            total_pages=total_pages,
            facets=facets,
            query=query,
        )

    def _parse_search_result(self, data: Dict[str, Any]) -> SearchResult:
        """Parse a single search result."""
        return SearchResult(
            identifier=data.get("identifier", data.get("id", data.get("@id", ""))),
            name=data.get("name", data.get("label", "")),
            entry_type=data.get("entryType", data.get("type", data.get("@type", "Unknown"))),
            description=data.get("description", data.get("comment")),
            species=_join(data.get("species", data.get("organism"))),
            database_name=data.get("databaseName", data.get("source", data.get("node"))),
            url=data.get("url", data.get("uri")),
            score=data.get("score", data.get("_score")),
            node=data.get("node"),
            source=data.get("source"),
            annotations=data.get("annotations", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Gene/Marker Search
    # =========================================================================

    def search_genes(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[GeneResult]:
        """
        Search for genes in WheatIS.

        Args:
            query: General search query
            name: Gene name or symbol
            species: Filter by species
            chromosome: Filter by chromosome
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of GeneResult objects
        """
        search_query = query or name or ""
        params = {
            "q": search_query,
            "types": DataType.GENE.value,
            "page": page,
            "pageSize": page_size,
        }

        if species:
            params["species"] = species
        if chromosome:
            params["chromosome"] = chromosome
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_gene_result(item) for item in results_data]

    def search_markers(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        marker_type: Optional[str] = None,
        species: Optional[str] = None,
        chromosome: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[MarkerResult]:
        """
        Search for genetic markers in WheatIS.

        Args:
            query: General search query
            name: Marker name
            marker_type: Marker type (SSR, SNP, DArT, etc.)
            species: Filter by species
            chromosome: Filter by chromosome
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of MarkerResult objects
        """
        search_query = query or name or ""
        params = {
            "q": search_query,
            "types": DataType.MARKER.value,
            "page": page,
            "pageSize": page_size,
        }

        if species:
            params["species"] = species
        if chromosome:
            params["chromosome"] = chromosome
        if marker_type:
            params["markerType"] = marker_type
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_marker_result(item) for item in results_data]

    def _parse_gene_result(self, data: Dict[str, Any]) -> GeneResult:
        """Parse gene search result."""
        return GeneResult(
            gene_id=data.get("identifier", data.get("id", data.get("geneId", ""))),
            name=data.get("name", data.get("label", "")),
            symbol=data.get("symbol", data.get("geneSymbol")),
            description=data.get("description", data.get("comment")),
            species=_join(data.get("species", data.get("organism"))),
            chromosome=data.get("chromosome", data.get("chr")),
            start=data.get("start", data.get("startPosition")),
            end=data.get("end", data.get("endPosition")),
            strand=data.get("strand"),
            biotype=data.get("biotype", data.get("geneType")),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            ensembl_id=data.get("ensemblId"),
            uniprot_id=data.get("uniprotId"),
            aliases=data.get("aliases", data.get("synonyms", [])),
            go_terms=data.get("goTerms", data.get("go", [])),
            functional_annotation=data.get("functionalAnnotation"),
            interpro_domains=data.get("interproDomains", []),
            external_references=data.get("externalReferences", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    def _parse_marker_result(self, data: Dict[str, Any]) -> MarkerResult:
        """Parse marker search result."""
        return MarkerResult(
            marker_id=data.get("identifier", data.get("id", data.get("markerId", ""))),
            name=data.get("name", data.get("label", "")),
            marker_type=data.get("markerType", data.get("type")),
            species=_join(data.get("species", data.get("organism"))),
            chromosome=data.get("chromosome", data.get("chr")),
            position=data.get("position", data.get("geneticPosition")),
            physical_position=data.get("physicalPosition"),
            reference_allele=data.get("referenceAllele", data.get("refAllele")),
            alternate_alleles=data.get("alternateAlleles", data.get("altAlleles", [])),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            primer_forward=data.get("primerForward", data.get("forwardPrimer")),
            primer_reverse=data.get("primerReverse", data.get("reversePrimer")),
            product_size=data.get("productSize"),
            aliases=data.get("aliases", data.get("synonyms", [])),
            associated_genes=data.get("associatedGenes", []),
            associated_traits=data.get("associatedTraits", []),
            external_references=data.get("externalReferences", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Germplasm Search
    # =========================================================================

    def search_germplasm(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        accession_number: Optional[str] = None,
        species: Optional[str] = None,
        genus: Optional[str] = None,
        crop: Optional[str] = None,
        country: Optional[str] = None,
        institute: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[GermplasmResult]:
        """
        Search for germplasm in WheatIS.

        Args:
            query: General search query
            name: Germplasm name
            accession_number: Accession number
            species: Filter by species
            genus: Filter by genus
            crop: Filter by crop name
            country: Filter by country of origin
            institute: Filter by holding institute
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of GermplasmResult objects
        """
        search_query = query or name or accession_number or ""
        params = {
            "q": search_query,
            "types": DataType.GERMPLASM.value,
            "page": page,
            "pageSize": page_size,
        }

        if species:
            params["species"] = species
        if genus:
            params["genus"] = genus
        if crop:
            params["crop"] = crop
        if country:
            params["country"] = country
        if institute:
            params["institute"] = institute
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_germplasm_result(item) for item in results_data]

    def get_germplasm(self, germplasm_id: str) -> GermplasmResult:
        """
        Get detailed germplasm information by ID.

        Args:
            germplasm_id: Germplasm identifier or PUI

        Returns:
            GermplasmResult with detailed information

        Raises:
            WheatISNotFoundError: If germplasm not found
        """
        try:
            response = self._make_request(f"api/germplasm/{germplasm_id}")
        except WheatISNotFoundError:
            try:
                response = self._make_request(f"germplasm/{germplasm_id}")
            except WheatISNotFoundError:
                raise WheatISNotFoundError(f"Germplasm not found: {germplasm_id}")

        if not response:
            raise WheatISNotFoundError(f"Germplasm not found: {germplasm_id}")

        return self._parse_germplasm_result(response)

    def _parse_germplasm_result(self, data: Dict[str, Any]) -> GermplasmResult:
        """Parse germplasm search result."""
        return GermplasmResult(
            germplasm_id=data.get("identifier", data.get("germplasmDbId", data.get("id", ""))),
            name=data.get("name", data.get("germplasmName", data.get("label", ""))),
            accession_number=data.get("accessionNumber"),
            pui=data.get("germplasmPUI", data.get("pui")),
            species=data.get("species"),
            genus=data.get("genus"),
            subtaxa=data.get("subtaxa"),
            common_crop_name=data.get("commonCropName", data.get("crop")),
            holding_institute=data.get("holdingInstitute", data.get("instituteName")),
            institute_code=data.get("instituteCode"),
            biological_status=data.get(
                "biologicalStatusOfAccessionCode", data.get("biologicalStatus")
            ),
            country_of_origin=data.get("countryOfOriginCode", data.get("country")),
            collection_date=data.get("collectionDate", data.get("acquisitionDate")),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            pedigree=data.get("pedigree"),
            taxon_ids=data.get("taxonIds", []),
            synonyms=data.get("synonyms", []),
            donors=data.get("donors", []),
            external_references=data.get("externalReferences", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Study/Trial Search
    # =========================================================================

    def search_studies(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        study_type: Optional[str] = None,
        crop: Optional[str] = None,
        species: Optional[str] = None,
        location: Optional[str] = None,
        country: Optional[str] = None,
        program: Optional[str] = None,
        active: Optional[bool] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[StudyResult]:
        """
        Search for studies/trials in WheatIS.

        Args:
            query: General search query
            name: Study name
            study_type: Type of study
            crop: Filter by crop
            species: Filter by species
            location: Filter by location name
            country: Filter by country
            program: Filter by breeding program
            active: Filter by active status
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of StudyResult objects
        """
        search_query = query or name or ""
        params = {
            "q": search_query,
            "types": DataType.STUDY.value,
            "page": page,
            "pageSize": page_size,
        }

        if species:
            params["species"] = species
        if crop:
            params["crop"] = crop
        if study_type:
            params["studyType"] = study_type
        if location:
            params["location"] = location
        if country:
            params["country"] = country
        if program:
            params["program"] = program
        if active is not None:
            params["active"] = str(active).lower()
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_study_result(item) for item in results_data]

    def get_study(self, study_id: str) -> StudyResult:
        """
        Get detailed study information by ID.

        Args:
            study_id: Study identifier

        Returns:
            StudyResult with detailed information

        Raises:
            WheatISNotFoundError: If study not found
        """
        try:
            response = self._make_request(f"api/study/{study_id}")
        except WheatISNotFoundError:
            try:
                response = self._make_request(f"study/{study_id}")
            except WheatISNotFoundError:
                raise WheatISNotFoundError(f"Study not found: {study_id}")

        if not response:
            raise WheatISNotFoundError(f"Study not found: {study_id}")

        return self._parse_study_result(response)

    def _parse_study_result(self, data: Dict[str, Any]) -> StudyResult:
        """Parse study search result."""
        # Parse location coordinates
        latitude = None
        longitude = None
        location_info = data.get("location", {})
        if isinstance(location_info, dict):
            latitude = location_info.get("latitude")
            longitude = location_info.get("longitude")

        return StudyResult(
            study_id=data.get("identifier", data.get("studyDbId", data.get("id", ""))),
            name=data.get("name", data.get("studyName", data.get("label", ""))),
            description=data.get("description", data.get("studyDescription")),
            study_type=data.get("studyType"),
            start_date=data.get("startDate"),
            end_date=data.get("endDate"),
            active=data.get("active"),
            location_name=data.get(
                "locationName",
                location_info.get("locationName") if isinstance(location_info, dict) else None,
            ),
            location_country=data.get("locationCountry", data.get("country")),
            latitude=latitude,
            longitude=longitude,
            program_name=data.get("programName"),
            trial_name=data.get("trialName"),
            crop=data.get("commonCropName", data.get("crop")),
            species=data.get("species"),
            observation_count=data.get("observationCount"),
            germplasm_count=data.get("germplasmCount"),
            variable_count=data.get("variableCount"),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            contacts=data.get("contacts", []),
            data_links=data.get("dataLinks", []),
            external_references=data.get("externalReferences", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Site/Location Search
    # =========================================================================

    def search_sites(
        self,
        query: Optional[str] = None,
        name: Optional[str] = None,
        country: Optional[str] = None,
        institution: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[SiteResult]:
        """
        Search for sites/locations in WheatIS.

        Args:
            query: General search query
            name: Site name
            country: Filter by country
            institution: Filter by institution
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of SiteResult objects
        """
        search_query = query or name or ""
        params = {
            "q": search_query,
            "types": DataType.SITE.value,
            "page": page,
            "pageSize": page_size,
        }

        if country:
            params["country"] = country
        if institution:
            params["institution"] = institution
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_site_result(item) for item in results_data]

    def _parse_site_result(self, data: Dict[str, Any]) -> SiteResult:
        """Parse site search result."""
        return SiteResult(
            site_id=data.get("identifier", data.get("locationDbId", data.get("id", ""))),
            name=data.get("name", data.get("locationName", data.get("label", ""))),
            country=data.get("country", data.get("countryName")),
            country_code=data.get("countryCode"),
            institution=data.get("institution", data.get("instituteName")),
            latitude=data.get("latitude"),
            longitude=data.get("longitude"),
            altitude=data.get("altitude"),
            description=data.get("description"),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # QTL Search
    # =========================================================================

    def search_qtls(
        self,
        query: Optional[str] = None,
        trait: Optional[str] = None,
        chromosome: Optional[str] = None,
        species: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[QTLResult]:
        """
        Search for QTLs in WheatIS.

        Args:
            query: General search query
            trait: Filter by trait name
            chromosome: Filter by chromosome
            species: Filter by species
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of QTLResult objects
        """
        search_query = query or trait or ""
        params = {
            "q": search_query,
            "types": DataType.QTL.value,
            "page": page,
            "pageSize": page_size,
        }

        if species:
            params["species"] = species
        if chromosome:
            params["chromosome"] = chromosome
        if trait:
            params["trait"] = trait
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_qtl_result(item) for item in results_data]

    def _parse_qtl_result(self, data: Dict[str, Any]) -> QTLResult:
        """Parse QTL search result."""
        return QTLResult(
            qtl_id=data.get("identifier", data.get("qtlId", data.get("id", ""))),
            name=data.get("name", data.get("qtlName", data.get("label", ""))),
            trait_name=data.get("traitName", data.get("trait")),
            chromosome=data.get("chromosome", data.get("chr")),
            start_position=data.get("startPosition", data.get("start")),
            end_position=data.get("endPosition", data.get("end")),
            peak_position=data.get("peakPosition", data.get("peak")),
            lod_score=data.get("lodScore", data.get("lod")),
            effect_size=data.get("effectSize", data.get("effect")),
            species=_join(data.get("species", data.get("organism"))),
            population=data.get("population"),
            study=data.get("study", data.get("studyName")),
            flanking_markers=data.get("flankingMarkers", []),
            peak_marker=data.get("peakMarker"),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            external_references=data.get("externalReferences", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Trait Search
    # =========================================================================

    def search_traits(
        self,
        query: Optional[str] = None,
        trait_class: Optional[str] = None,
        ontology: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[TraitResult]:
        """
        Search for traits in WheatIS.

        Args:
            query: General search query
            trait_class: Filter by trait class (e.g., "Agronomic")
            ontology: Filter by ontology (e.g., "CO_321")
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of TraitResult objects
        """
        search_query = query or ""
        params = {
            "q": search_query,
            "types": DataType.TRAIT.value,
            "page": page,
            "pageSize": page_size,
        }

        if trait_class:
            params["traitClass"] = trait_class
        if ontology:
            params["ontology"] = ontology
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_trait_result(item) for item in results_data]

    def _parse_trait_result(self, data: Dict[str, Any]) -> TraitResult:
        """Parse trait search result."""
        return TraitResult(
            trait_id=data.get("identifier", data.get("traitDbId", data.get("id", ""))),
            name=data.get("name", data.get("traitName", data.get("label", ""))),
            description=data.get("description", data.get("traitDescription")),
            ontology_id=data.get("ontologyDbId", data.get("ontologyId")),
            ontology_name=data.get("ontologyName"),
            trait_class=data.get("traitClass", data.get("class")),
            entity=data.get("entity"),
            attribute=data.get("attribute"),
            method=data.get("method", data.get("methodName")),
            scale=data.get("scale", data.get("scaleName")),
            synonyms=data.get("synonyms", []),
            xrefs=data.get("xrefs", data.get("xref", [])),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Publication Search
    # =========================================================================

    def search_publications(
        self,
        query: Optional[str] = None,
        author: Optional[str] = None,
        year: Optional[int] = None,
        journal: Optional[str] = None,
        doi: Optional[str] = None,
        sources: Optional[List[str]] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> List[PublicationResult]:
        """
        Search for publications in WheatIS.

        Args:
            query: General search query
            author: Filter by author name
            year: Filter by publication year
            journal: Filter by journal name
            doi: Search by DOI
            sources: Filter by source databases
            page: Page number
            page_size: Results per page

        Returns:
            List of PublicationResult objects
        """
        search_query = query or author or doi or ""
        params = {
            "q": search_query,
            "types": DataType.PUBLICATION.value,
            "page": page,
            "pageSize": page_size,
        }

        if author:
            params["author"] = author
        if year:
            params["year"] = year
        if journal:
            params["journal"] = journal
        if sources:
            params["sources"] = ",".join(sources)

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", response.get("hits", [])))
        return [self._parse_publication_result(item) for item in results_data]

    def _parse_publication_result(self, data: Dict[str, Any]) -> PublicationResult:
        """Parse publication search result."""
        return PublicationResult(
            publication_id=data.get("identifier", data.get("publicationDbId", data.get("id", ""))),
            title=data.get("title", data.get("name", data.get("label", ""))),
            authors=data.get("authors", []),
            journal=data.get("journal", data.get("journalName")),
            year=data.get("year", data.get("publicationYear")),
            volume=data.get("volume"),
            pages=data.get("pages"),
            doi=data.get("doi"),
            pmid=data.get("pmid", data.get("pubmedId")),
            abstract=data.get("abstract", data.get("description")),
            keywords=data.get("keywords", []),
            source_database=data.get("databaseName", data.get("source")),
            url=data.get("url", data.get("uri")),
            associated_germplasm=data.get("associatedGermplasm", []),
            associated_genes=data.get("associatedGenes", []),
            associated_qtls=data.get("associatedQtls", []),
            properties=data.get("properties", data.get("additionalInfo", {})),
        )

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def search_batch(
        self,
        queries: List[str],
        data_types: Optional[List[str]] = None,
        page_size: int = 10,
    ) -> BatchSearchResult:
        """
        Perform multiple searches in batch.

        Args:
            queries: List of search queries
            data_types: Optional data type filter
            page_size: Results per query

        Returns:
            BatchSearchResult with results for all queries

        Example:
            results = client.search_batch([
                "Vrn-A1",
                "Ppd-D1",
                "Rht-B1"
            ])
        """
        results: Dict[str, SearchResponse] = {}
        failed = []
        total = 0

        for query in queries:
            try:
                response = self.search(
                    query=query,
                    data_types=data_types,
                    page_size=page_size,
                )
                results[query] = response
                total += response.total_count
            except WheatISError as e:
                logger.warning(f"Batch search failed for '{query}': {e}")
                failed.append(query)
                results[query] = SearchResponse(
                    results=[],
                    total_count=0,
                    page=0,
                    page_size=page_size,
                    total_pages=0,
                    query=query,
                )

        return BatchSearchResult(
            queries=queries,
            results=results,
            total_results=total,
            successful_queries=len(queries) - len(failed),
            failed_queries=failed,
        )

    def search_genes_batch(
        self,
        gene_names: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, List[GeneResult]]:
        """
        Search for multiple genes in batch.

        Args:
            gene_names: List of gene names/symbols
            species: Optional species filter

        Returns:
            Dict mapping gene name to list of results

        Example:
            genes = client.search_genes_batch([
                "Vrn-A1", "Vrn-B1", "Vrn-D1"
            ], species="Triticum aestivum")
        """
        results: Dict[str, List[GeneResult]] = {}

        for name in gene_names:
            try:
                genes = self.search_genes(name=name, species=species, page_size=10)
                results[name] = genes
            except WheatISError as e:
                logger.warning(f"Gene search failed for '{name}': {e}")
                results[name] = []

        return results

    def search_germplasm_batch(
        self,
        names: List[str],
        species: Optional[str] = None,
    ) -> Dict[str, List[GermplasmResult]]:
        """
        Search for multiple germplasm accessions in batch.

        Args:
            names: List of germplasm names/accessions
            species: Optional species filter

        Returns:
            Dict mapping name to list of results

        Example:
            germplasm = client.search_germplasm_batch([
                "Chinese Spring", "Norin 61", "Thatcher"
            ])
        """
        results: Dict[str, List[GermplasmResult]] = {}

        for name in names:
            try:
                germ = self.search_germplasm(name=name, species=species, page_size=10)
                results[name] = germ
            except WheatISError as e:
                logger.warning(f"Germplasm search failed for '{name}': {e}")
                results[name] = []

        return results

    def get_germplasm_batch(
        self,
        germplasm_ids: List[str],
    ) -> Dict[str, Optional[GermplasmResult]]:
        """
        Get multiple germplasm entries by ID.

        Args:
            germplasm_ids: List of germplasm IDs

        Returns:
            Dict mapping ID to GermplasmResult (or None if not found)
        """
        results: Dict[str, Optional[GermplasmResult]] = {}

        for germ_id in germplasm_ids:
            try:
                results[germ_id] = self.get_germplasm(germ_id)
            except WheatISNotFoundError:
                results[germ_id] = None
            except WheatISError as e:
                logger.warning(f"Failed to get germplasm '{germ_id}': {e}")
                results[germ_id] = None

        return results

    # =========================================================================
    # Region-Based Search
    # =========================================================================

    def search_by_region(
        self,
        region: GenomicRegion,
        data_types: Optional[List[str]] = None,
        species: Optional[str] = None,
        page: int = 0,
        page_size: int = 20,
    ) -> SearchResponse:
        """
        Search for features in a genomic region.

        Args:
            region: GenomicRegion specifying chromosome and position range
            data_types: Optional data type filter (Gene, Marker, QTL, etc.)
            species: Optional species filter
            page: Page number
            page_size: Results per page

        Returns:
            SearchResponse with features in the region

        Example:
            region = GenomicRegion("5A", 100000000, 150000000)
            results = client.search_by_region(region)
        """
        params = {
            "chromosome": region.chromosome,
            "page": page,
            "pageSize": page_size,
        }

        if region.start is not None:
            params["start"] = region.start
        if region.end is not None:
            params["end"] = region.end
        if region.assembly:
            params["assembly"] = region.assembly
        if data_types:
            params["types"] = ",".join(data_types)
        if species:
            params["species"] = species

        try:
            response = self._make_request("api/region", params=params)
        except WheatISNotFoundError:
            # Fall back to search with position filter
            query = str(region)
            response = self._make_request(
                "api/search",
                params={
                    "q": query,
                    **{k: v for k, v in params.items() if k not in ("chromosome", "start", "end")},
                },
            )

        return self._parse_search_response(response, str(region), page, page_size)

    def find_genes_in_region(
        self,
        chromosome: str,
        start: Optional[int] = None,
        end: Optional[int] = None,
        species: Optional[str] = None,
    ) -> List[GeneResult]:
        """
        Find genes in a genomic region.

        Args:
            chromosome: Chromosome name
            start: Start position (bp)
            end: End position (bp)
            species: Optional species filter

        Returns:
            List of GeneResult objects in the region
        """
        region = GenomicRegion(chromosome, start, end)
        response = self.search_by_region(
            region,
            data_types=[DataType.GENE.value],
            species=species,
            page_size=100,
        )

        return [
            self._parse_gene_result(r.properties)
            for r in response.results
            if r.entry_type == DataType.GENE.value
        ]

    def find_markers_in_region(
        self,
        chromosome: str,
        start: Optional[int] = None,
        end: Optional[int] = None,
        marker_type: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[MarkerResult]:
        """
        Find markers in a genomic region.

        Args:
            chromosome: Chromosome name
            start: Start position (bp or cM)
            end: End position (bp or cM)
            marker_type: Optional marker type filter (SNP, SSR, etc.)
            species: Optional species filter

        Returns:
            List of MarkerResult objects in the region
        """
        region = GenomicRegion(chromosome, start, end)
        response = self.search_by_region(
            region,
            data_types=[DataType.MARKER.value],
            species=species,
            page_size=100,
        )

        results = [
            self._parse_marker_result(r.properties)
            for r in response.results
            if r.entry_type == DataType.MARKER.value
        ]

        if marker_type:
            results = [
                m for m in results if m.marker_type and m.marker_type.lower() == marker_type.lower()
            ]

        return results

    def find_qtls_in_region(
        self,
        chromosome: str,
        start: Optional[float] = None,
        end: Optional[float] = None,
        trait: Optional[str] = None,
        species: Optional[str] = None,
    ) -> List[QTLResult]:
        """
        Find QTLs in a genomic/genetic region.

        Args:
            chromosome: Chromosome name
            start: Start position (cM)
            end: End position (cM)
            trait: Optional trait filter
            species: Optional species filter

        Returns:
            List of QTLResult objects in the region
        """
        # For QTLs, we search by chromosome and trait
        params = {
            "types": DataType.QTL.value,
            "chromosome": chromosome,
            "pageSize": 100,
        }

        if trait:
            params["trait"] = trait
        if species:
            params["species"] = species

        try:
            response = self._make_request("api/search", params=params)
        except WheatISNotFoundError:
            response = self._make_request("search", params=params)

        results_data = response.get("results", response.get("data", []))
        qtls = [self._parse_qtl_result(item) for item in results_data]

        # Filter by position if specified
        if start is not None or end is not None:
            filtered = []
            for qtl in qtls:
                # Check if QTL overlaps with the region
                qtl_start = qtl.start_position or qtl.peak_position or 0
                qtl_end = qtl.end_position or qtl.peak_position or float("inf")

                region_start = start or 0
                region_end = end or float("inf")

                if qtl_start <= region_end and qtl_end >= region_start:
                    filtered.append(qtl)
            qtls = filtered

        return qtls

    # =========================================================================
    # Statistics and Summary Methods
    # =========================================================================

    def get_federated_search_summary(
        self,
        query: str,
    ) -> FederatedSearchSummary:
        """
        Get a summary of federated search results.

        Args:
            query: Search query

        Returns:
            FederatedSearchSummary with counts by source and type
        """
        import time as time_module

        start_time = time_module.time()

        response = self.search(query, page_size=0)

        # Calculate results by type from facets
        results_by_type: Dict[str, int] = {}
        results_by_source: Dict[str, int] = {}

        if "entryType" in response.facets:
            for facet in response.facets["entryType"]:
                results_by_type[facet.get("value", facet.get("key", ""))] = facet.get("count", 0)

        if "source" in response.facets or "databaseName" in response.facets:
            source_facets = response.facets.get("source", response.facets.get("databaseName", []))
            for facet in source_facets:
                results_by_source[facet.get("value", facet.get("key", ""))] = facet.get("count", 0)

        elapsed_ms = int((time_module.time() - start_time) * 1000)

        return FederatedSearchSummary(
            query=query,
            total_results=response.total_count,
            sources_searched=len(results_by_source) if results_by_source else 0,
            sources_with_results=len([v for v in results_by_source.values() if v > 0]),
            results_by_source=results_by_source,
            results_by_type=results_by_type,
            search_time_ms=elapsed_ms,
            facets=response.facets,
        )

    def get_data_source_summary(
        self,
        source_id: str,
    ) -> Optional[DataSourceSummary]:
        """
        Get summary information about a data source.

        Args:
            source_id: Source/database identifier

        Returns:
            DataSourceSummary or None if not found
        """
        sources = self.get_data_sources()

        for source in sources:
            if source.get("id") == source_id or source.get("name") == source_id:
                return DataSourceSummary(
                    source_id=source.get("id", source_id),
                    source_name=source.get("name", source_id),
                    base_url=source.get("url", source.get("baseUrl")),
                    description=source.get("description"),
                    institution=source.get("institution"),
                    country=source.get("country"),
                    crops=source.get("crops", []),
                    data_types=source.get("dataTypes", source.get("types", [])),
                    germplasm_count=source.get("germplasmCount", 0),
                    study_count=source.get("studyCount", 0),
                    gene_count=source.get("geneCount", 0),
                    marker_count=source.get("markerCount", 0),
                    is_active=source.get("isActive", source.get("active", True)),
                    last_indexed=source.get("lastIndexed"),
                    brapi_version=source.get("brapiVersion"),
                )

        return None

    def get_all_source_summaries(self) -> List[DataSourceSummary]:
        """
        Get summary information for all data sources.

        Returns:
            List of DataSourceSummary objects
        """
        sources = self.get_data_sources()
        summaries = []

        for source in sources:
            summaries.append(
                DataSourceSummary(
                    source_id=source.get("id", ""),
                    source_name=source.get("name", ""),
                    base_url=source.get("url", source.get("baseUrl")),
                    description=source.get("description"),
                    institution=source.get("institution"),
                    country=source.get("country"),
                    crops=source.get("crops", []),
                    data_types=source.get("dataTypes", source.get("types", [])),
                    germplasm_count=source.get("germplasmCount", 0),
                    study_count=source.get("studyCount", 0),
                    gene_count=source.get("geneCount", 0),
                    marker_count=source.get("markerCount", 0),
                    is_active=source.get("isActive", source.get("active", True)),
                    last_indexed=source.get("lastIndexed"),
                    brapi_version=source.get("brapiVersion"),
                )
            )

        return summaries

    def get_data_type_counts(self) -> Dict[str, int]:
        """
        Get counts of available data by type.

        Returns:
            Dict mapping data type to count
        """
        counts: Dict[str, int] = {}

        for data_type in DataType:
            try:
                response = self.search(
                    "",
                    data_types=[data_type.value],
                    page_size=0,
                )
                counts[data_type.value] = response.total_count
            except WheatISError:
                counts[data_type.value] = 0

        return counts

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_search_results_tsv(
        self,
        query: str,
        data_types: Optional[List[str]] = None,
        max_results: int = 1000,
    ) -> str:
        """
        Export search results in TSV format.

        Args:
            query: Search query
            data_types: Optional data type filter
            max_results: Maximum results to export

        Returns:
            TSV formatted string
        """
        results = []
        page = 0
        page_size = min(100, max_results)

        while len(results) < max_results:
            response = self.search(
                query,
                data_types=data_types,
                page=page,
                page_size=page_size,
            )

            results.extend(response.results)

            if len(response.results) < page_size or len(results) >= response.total_count:
                break

            page += 1

        results = results[:max_results]

        # Build TSV
        lines = ["identifier\tname\ttype\tspecies\tdatabase\tdescription\turl"]

        for r in results:
            line = "\t".join(
                [
                    r.identifier,
                    r.name,
                    r.entry_type,
                    r.species or "",
                    r.database_name or "",
                    (r.description or "").replace("\t", " ").replace("\n", " ")[:200],
                    r.url or "",
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_germplasm_mcpd(
        self,
        germplasm_list: List[GermplasmResult],
    ) -> str:
        """
        Export germplasm in MCPD (Multi-Crop Passport Descriptor) format.

        Args:
            germplasm_list: List of GermplasmResult objects

        Returns:
            MCPD formatted TSV string
        """
        # MCPD v2.1 fields
        lines = [
            "INSTCODE\tACCENUMB\tCOLLNUMB\tCOLLCODE\tGENUS\tSPECIES\tSPAUTHOR\tSUBTAXA\tSUBTAUTHOR\tCROPNAME\tACCENAME\tACQDATE\tORIGCTY\tCOLLSITE\tDECLATITUDE\tDECLONGITUDE\tELEVATION\tCOLLDATE\tBREDCODE\tBREDNAME\tBIOLSTATUS\tANCEST\tCOLLSRC\tDONORCODE\tDONORNUMB\tOTHERNUMB\tDUPLSITE\tDUPLINST\tSTORAGE\tMLSSTAT\tREMARKS"
        ]

        for g in germplasm_list:
            # Parse species into genus and species
            genus = g.genus or ""
            species = ""
            if g.species:
                parts = g.species.split(" ", 1)
                if len(parts) >= 2:
                    genus = genus or parts[0]
                    species = parts[1] if len(parts) > 1 else ""
                else:
                    species = g.species

            line = "\t".join(
                [
                    g.institute_code or "",  # INSTCODE
                    g.accession_number or "",  # ACCENUMB
                    "",  # COLLNUMB
                    "",  # COLLCODE
                    genus,  # GENUS
                    species,  # SPECIES
                    "",  # SPAUTHOR
                    g.subtaxa or "",  # SUBTAXA
                    "",  # SUBTAUTHOR
                    g.common_crop_name or "",  # CROPNAME
                    g.name,  # ACCENAME
                    "",  # ACQDATE
                    g.country_of_origin or "",  # ORIGCTY
                    "",  # COLLSITE
                    "",  # DECLATITUDE
                    "",  # DECLONGITUDE
                    "",  # ELEVATION
                    g.collection_date or "",  # COLLDATE
                    "",  # BREDCODE
                    "",  # BREDNAME
                    g.biological_status or "",  # BIOLSTATUS
                    g.pedigree or "",  # ANCEST
                    "",  # COLLSRC
                    "",  # DONORCODE
                    "",  # DONORNUMB
                    "",  # OTHERNUMB
                    "",  # DUPLSITE
                    "",  # DUPLINST
                    "",  # STORAGE
                    "",  # MLSSTAT
                    "",  # REMARKS
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_results_json(
        self,
        query: str,
        data_types: Optional[List[str]] = None,
        max_results: int = 1000,
    ) -> str:
        """
        Export search results in JSON format.

        Args:
            query: Search query
            data_types: Optional data type filter
            max_results: Maximum results to export

        Returns:
            JSON formatted string
        """
        results = []
        page = 0
        page_size = min(100, max_results)

        while len(results) < max_results:
            response = self.search(
                query,
                data_types=data_types,
                page=page,
                page_size=page_size,
            )

            results.extend([r.to_dict() for r in response.results])

            if len(response.results) < page_size or len(results) >= response.total_count:
                break

            page += 1

        results = results[:max_results]

        export_data = {
            "query": query,
            "data_types": data_types,
            "total_exported": len(results),
            "results": results,
        }

        return json.dumps(export_data, indent=2)

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def find_cross_references(
        self,
        identifier: str,
        entry_type: Optional[str] = None,
    ) -> List[CrossReference]:
        """
        Find cross-references for an entry.

        Args:
            identifier: Entry identifier
            entry_type: Optional entry type hint

        Returns:
            List of CrossReference objects
        """
        xrefs = []

        try:
            details = self.get_result_details(identifier, entry_type)

            # Extract external references
            ext_refs = details.get("externalReferences", [])
            for ref in ext_refs:
                xrefs.append(
                    CrossReference(
                        source_id=identifier,
                        source_type=entry_type or "Unknown",
                        source_database=details.get("databaseName", ""),
                        target_id=ref.get("id", ref.get("referenceId", "")),
                        target_type=ref.get("referenceType", "Unknown"),
                        target_database=ref.get("referenceSource", ref.get("source", "")),
                        relationship=ref.get("relationship", "related"),
                    )
                )

        except WheatISNotFoundError:
            pass

        return xrefs

    def find_related_entries(
        self,
        identifier: str,
        relationship_types: Optional[List[str]] = None,
    ) -> List[SearchResult]:
        """
        Find entries related to a given entry.

        Args:
            identifier: Entry identifier
            relationship_types: Optional filter for relationship types

        Returns:
            List of related SearchResult objects
        """
        related = []

        # Search for entries that reference this identifier
        response = self.search(identifier, page_size=50)

        for result in response.results:
            if result.identifier != identifier:
                related.append(result)

        return related

    # =========================================================================
    # Suggestions/Autocomplete
    # =========================================================================

    def suggest(
        self,
        query: str,
        data_types: Optional[List[str]] = None,
        limit: int = 10,
    ) -> List[Suggestion]:
        """
        Get autocomplete suggestions for a query.

        Args:
            query: Partial search query
            data_types: Filter suggestions by data types
            limit: Maximum number of suggestions

        Returns:
            List of Suggestion objects
        """
        params = {
            "q": query,
            "limit": limit,
        }

        if data_types:
            params["types"] = ",".join(data_types)

        try:
            response = self._make_request("api/suggest", params=params)
        except WheatISNotFoundError:
            try:
                response = self._make_request("suggest", params=params)
            except WheatISNotFoundError:
                return []

        suggestions = []
        if isinstance(response, list):
            for item in response:
                if isinstance(item, str):
                    suggestions.append(Suggestion(text=item))
                elif isinstance(item, dict):
                    suggestions.append(
                        Suggestion(
                            text=item.get("text", item.get("value", "")),
                            category=item.get("category", item.get("type")),
                            count=item.get("count"),
                            score=item.get("score"),
                        )
                    )
        elif isinstance(response, dict):
            for item in response.get("suggestions", response.get("data", [])):
                if isinstance(item, str):
                    suggestions.append(Suggestion(text=item))
                elif isinstance(item, dict):
                    suggestions.append(
                        Suggestion(
                            text=item.get("text", item.get("value", "")),
                            category=item.get("category", item.get("type")),
                            count=item.get("count"),
                            score=item.get("score"),
                        )
                    )

        return suggestions[:limit]

    # =========================================================================
    # Result Details
    # =========================================================================

    def get_result_details(
        self,
        identifier: str,
        data_type: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Get detailed information for a specific result.

        Args:
            identifier: Result identifier or PUI
            data_type: Optional data type hint

        Returns:
            Dictionary with detailed result information

        Raises:
            WheatISNotFoundError: If result not found
        """
        # Try type-specific endpoints first
        if data_type:
            endpoint_map = {
                DataType.GERMPLASM.value: "api/germplasm",
                DataType.STUDY.value: "api/study",
                DataType.GENE.value: "api/gene",
                DataType.MARKER.value: "api/marker",
                DataType.SITE.value: "api/site",
            }

            if data_type in endpoint_map:
                try:
                    return self._make_request(f"{endpoint_map[data_type]}/{identifier}")
                except WheatISNotFoundError:
                    pass

        # Try generic detail endpoint
        try:
            return self._make_request(f"api/detail/{identifier}")
        except WheatISNotFoundError:
            pass

        # Try by document ID
        try:
            return self._make_request(f"api/document/{identifier}")
        except WheatISNotFoundError:
            pass

        raise WheatISNotFoundError(f"Result not found: {identifier}")

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_wheat_species(self) -> Dict[str, str]:
        """
        Get dictionary of common wheat species names.

        Returns:
            Dict mapping common names to scientific names
        """
        return WHEAT_SPECIES.copy()

    def normalize_species_name(self, name: str) -> str:
        """
        Normalize a species name to scientific format.

        Args:
            name: Species name (common or scientific)

        Returns:
            Scientific species name
        """
        name_lower = name.lower().strip().replace(" ", "_")
        if name_lower in WHEAT_SPECIES:
            return WHEAT_SPECIES[name_lower]
        return name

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
        logger.info(f"Closed WheatIS client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_wheatis_client(**kwargs) -> WheatISClient:
    """Get a pre-configured WheatIS client (wheat-specific portal)."""
    return WheatISClient(WheatISServer.WHEATIS, **kwargs)


def get_faidare_client(**kwargs) -> WheatISClient:
    """Get a pre-configured FAIDARE client (all crops)."""
    return WheatISClient(WheatISServer.FAIDARE, **kwargs)


def create_custom_client(base_url: str, name: str = "Custom", **kwargs) -> WheatISClient:
    """
    Create a client for a custom WheatIS/FAIDARE server.

    Args:
        base_url: Base URL of the server
        name: Name for the server
        **kwargs: Additional arguments passed to WheatISClient

    Returns:
        Configured WheatISClient instance
    """
    config = WheatISConfig(
        server=WheatISServer.CUSTOM,
        base_url=base_url,
        name=name,
    )
    return WheatISClient(WheatISServer.CUSTOM, config=config, **kwargs)


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("WheatIS Client - Quick Test")
    print("=" * 70)

    with get_wheatis_client() as client:
        # Test connectivity
        print("\n1. Testing connection...")
        if client.ping():
            print("   Server is available!")
        else:
            print("   Server is not available")

        # Test general search
        print("\n2. Searching for 'Vrn-A1' (vernalization gene)...")
        try:
            results = client.search("Vrn-A1", page_size=5)
            print(f"   Found {results.total_count} results:")
            for r in results.results[:5]:
                print(f"   - [{r.entry_type}] {r.name}: {r.description or 'No description'}")
        except WheatISError as e:
            print(f"   Error: {e}")

        # Test germplasm search
        print("\n3. Searching for germplasm 'Chinese Spring'...")
        try:
            germplasm = client.search_germplasm(name="Chinese Spring", page_size=5)
            print(f"   Found {len(germplasm)} germplasm entries:")
            for g in germplasm[:5]:
                print(f"   - {g.display_name} ({g.species or 'Unknown species'})")
                if g.holding_institute:
                    print(f"     Held at: {g.holding_institute}")
        except WheatISError as e:
            print(f"   Error: {e}")

        # Test gene search
        print("\n4. Searching for genes related to 'flowering time'...")
        try:
            genes = client.search_genes(
                query="flowering time", species="Triticum aestivum", page_size=5
            )
            print(f"   Found {len(genes)} genes:")
            for g in genes[:5]:
                print(f"   - {g.display_name}: {g.description or 'No description'}")
                if g.location:
                    print(f"     Location: {g.location}")
        except WheatISError as e:
            print(f"   Error: {e}")

        # Test study search
        print("\n5. Searching for wheat studies...")
        try:
            studies = client.search_studies(crop="wheat", page_size=5)
            print(f"   Found {len(studies)} studies:")
            for s in studies[:5]:
                print(f"   - {s.name}")
                if s.location_name:
                    print(f"     Location: {s.location_name}, {s.location_country or ''}")
        except WheatISError as e:
            print(f"   Error: {e}")

        # Test suggestions
        print("\n6. Getting suggestions for 'vernaliz'...")
        try:
            suggestions = client.suggest("vernaliz", limit=5)
            print(f"   Found {len(suggestions)} suggestions:")
            for s in suggestions:
                print(f"   - {s.text} ({s.category or 'Unknown category'})")
        except WheatISError as e:
            print(f"   Error: {e}")

        # Show wheat species
        print("\n7. Available wheat species:")
        species = client.get_wheat_species()
        for common, scientific in list(species.items())[:5]:
            print(f"   - {common}: {scientific}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
