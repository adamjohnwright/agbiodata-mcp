"""
Unified Database Adapter for AgBioData MCP.

This module provides a unified interface to query multiple biological databases
through their respective APIs. It routes requests to the appropriate real client
based on the database name.

Supported databases and their adapters:
- SoyBase (GlycineMine): InterMine client
- Gramene: Ensembl Plants client
- Ensembl Plants: Ensembl Plants client
- TAIR: Ensembl Plants client (Arabidopsis)
- NCBI: NCBI E-utilities client
- UniProt: UniProt REST client

Features:
- Unified interface for GO term retrieval across databases
- Gene lookup with cross-database ID mapping
- Ortholog discovery
- Rate limiting and caching handled by underlying clients
"""

import logging
import os
from contextlib import contextmanager
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Set, Tuple

logger = logging.getLogger(__name__)


class DatabaseType(Enum):
    """Supported database types with real API clients."""

    INTERMINE = "intermine"  # SoyBase, MaizeGDB, LIS legumes, MedicagoMine
    ENSEMBL = "ensembl"  # Gramene, Ensembl Plants, TAIR, SorghumBase
    GRAMENE = "gramene"  # Gramene (uses Ensembl API with different server)
    NCBI = "ncbi"  # NCBI Gene, Protein
    UNIPROT = "uniprot"  # UniProt protein database
    PHYTOZOME = "phytozome"  # JGI Phytozome plant database
    BRAPI = "brapi"  # BrAPI databases (CassavaBase, MusaBase, T3, etc.)
    SGN = "sgn"  # Sol Genomics Network (Solanaceae)
    BAR = "bar"  # Bio-Analytic Resource (Arabidopsis)
    PLANTEOME = "planteome"  # Planteome ontologies
    TRIPAL = "tripal"  # Tripal databases (CottonGen, GDR, etc.)
    PMN = "pmn"  # Plant Metabolic Network / BioCyc
    GRIN = "grin"  # GRIN germplasm database
    GRAINGENES = "graingenes"  # GrainGenes (wheat, barley, oats)
    AGBASE = "agbase"  # AgBase (agricultural animal GO)
    ANIMALQTLDB = "animalqtldb"  # Animal QTL database
    EVA = "eva"  # European Variation Archive
    T3 = "t3"  # Triticeae Toolbox (BrAPI)
    CROP_ONTOLOGY = "crop_ontology"  # Crop Ontology
    AGROPORTAL = "agroportal"  # AgroPortal ontology repository
    I5K = "i5k"  # i5K arthropod genomes
    WHEATIS = "wheatis"  # WheatIS federated search
    FAANG = "faang"  # FAANG animal genomes
    PULSEDB = "pulsedb"  # PulseDB pulse crops
    KNOWPULSE = "knowpulse"  # KnowPulse breeding data
    LIVESTOCK = "livestock"  # Livestock genomics (BovineGDB, etc.)
    UNKNOWN = "unknown"  # No real client available


@dataclass
class GOTermResult:
    """Unified GO term result from any database."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None
    source_database: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
            "source_database": self.source_database,
        }


@dataclass
class GeneResult:
    """Unified gene result from any database."""

    gene_id: str
    symbol: Optional[str] = None
    name: Optional[str] = None
    description: Optional[str] = None
    organism: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    go_terms: List[GOTermResult] = field(default_factory=list)
    source_database: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "symbol": self.symbol,
            "name": self.name,
            "description": self.description,
            "organism": self.organism,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "go_terms": [go.to_dict() for go in self.go_terms],
            "source_database": self.source_database,
        }


@dataclass
class OrthologResult:
    """Ortholog information."""

    source_gene_id: str
    source_species: str
    target_gene_id: str
    target_species: str
    homology_type: str  # ortholog_one2one, ortholog_one2many, paralog
    percent_identity: Optional[float] = None
    source_database: Optional[str] = None


# Database to adapter type mapping
DATABASE_ADAPTERS: Dict[str, DatabaseType] = {
    # InterMine databases
    "soybase": DatabaseType.INTERMINE,
    "glycinemine": DatabaseType.INTERMINE,
    "maizegdb": DatabaseType.INTERMINE,  # May be blocked by Cloudflare
    "maizemine": DatabaseType.INTERMINE,
    "lis": DatabaseType.INTERMINE,  # Legume Information System
    "legumeinfo": DatabaseType.INTERMINE,
    "peanutbase": DatabaseType.INTERMINE,  # Part of LIS
    # Ensembl/Gramene databases
    "gramene": DatabaseType.GRAMENE,
    "ensembl": DatabaseType.ENSEMBL,
    "ensembl_plants": DatabaseType.ENSEMBL,
    "tair": DatabaseType.ENSEMBL,  # Arabidopsis through Ensembl
    "sorghumbase": DatabaseType.ENSEMBL,  # Uses Ensembl API
    # NCBI databases
    "ncbi": DatabaseType.NCBI,
    "ncbi_gene": DatabaseType.NCBI,
    "genbank": DatabaseType.NCBI,
    # UniProt
    "uniprot": DatabaseType.UNIPROT,
    "swissprot": DatabaseType.UNIPROT,
    "trembl": DatabaseType.UNIPROT,
    # Phytozome (JGI)
    "phytozome": DatabaseType.PHYTOZOME,
    "jgi": DatabaseType.PHYTOZOME,
    # BrAPI databases (BreedBase instances)
    "cassavabase": DatabaseType.BRAPI,
    "musabase": DatabaseType.BRAPI,
    "sweetpotatobase": DatabaseType.BRAPI,
    "yambase": DatabaseType.BRAPI,
    # Sol Genomics Network (Solanaceae)
    "sgn": DatabaseType.SGN,
    "solgenomics": DatabaseType.SGN,
    "tomato": DatabaseType.SGN,
    "potato": DatabaseType.SGN,
    "pepper": DatabaseType.SGN,
    # Bio-Analytic Resource
    "bar": DatabaseType.BAR,
    "bar_utoronto": DatabaseType.BAR,
    # Planteome
    "planteome": DatabaseType.PLANTEOME,
    # Tripal databases
    "cottongen": DatabaseType.TRIPAL,
    "gdr": DatabaseType.TRIPAL,  # Genome Database for Rosaceae
    "rosaceae": DatabaseType.TRIPAL,
    "citrusgdb": DatabaseType.TRIPAL,
    "treegenes": DatabaseType.TRIPAL,
    "cucurbitgdb": DatabaseType.TRIPAL,
    "vacciniumgdb": DatabaseType.TRIPAL,
    # Plant Metabolic Network
    "pmn": DatabaseType.PMN,
    "plantcyc": DatabaseType.PMN,
    "aracyc": DatabaseType.PMN,
    "corncyc": DatabaseType.PMN,
    "ricecyc": DatabaseType.PMN,
    # GRIN
    "grin": DatabaseType.GRIN,
    "npgs": DatabaseType.GRIN,
    "grin_global": DatabaseType.GRIN,
    # GrainGenes
    "graingenes": DatabaseType.GRAINGENES,
    "wheat": DatabaseType.GRAINGENES,
    "barley": DatabaseType.GRAINGENES,
    "oat": DatabaseType.GRAINGENES,
    # AgBase
    "agbase": DatabaseType.AGBASE,
    # Animal QTL database
    "animalqtldb": DatabaseType.ANIMALQTLDB,
    "animal_qtl": DatabaseType.ANIMALQTLDB,
    "cattle_qtl": DatabaseType.ANIMALQTLDB,
    "pig_qtl": DatabaseType.ANIMALQTLDB,
    "chicken_qtl": DatabaseType.ANIMALQTLDB,
    # European Variation Archive
    "eva": DatabaseType.EVA,
    "eva_ebi": DatabaseType.EVA,
    "european_variation_archive": DatabaseType.EVA,
    # Triticeae Toolbox (T3)
    "t3": DatabaseType.T3,
    "triticeae_toolbox": DatabaseType.T3,
    "t3_wheat": DatabaseType.T3,
    "t3_barley": DatabaseType.T3,
    "t3_oat": DatabaseType.T3,
    # Crop Ontology
    "crop_ontology": DatabaseType.CROP_ONTOLOGY,
    "cropontology": DatabaseType.CROP_ONTOLOGY,
    # AgroPortal
    "agroportal": DatabaseType.AGROPORTAL,
    # i5K / Arthropod databases
    "i5k": DatabaseType.I5K,
    "i5k_workspace": DatabaseType.I5K,
    "hymenopteragdb": DatabaseType.I5K,
    "hymenoptera": DatabaseType.I5K,
    "ibeetlebase": DatabaseType.I5K,
    "ibeetle": DatabaseType.I5K,
    # WheatIS
    "wheatis": DatabaseType.WHEATIS,
    "faidare": DatabaseType.WHEATIS,
    # FAANG
    "faang": DatabaseType.FAANG,
    "faang_data": DatabaseType.FAANG,
    # PulseDB
    "pulsedb": DatabaseType.PULSEDB,
    "lentil": DatabaseType.PULSEDB,
    "chickpea": DatabaseType.PULSEDB,
    # KnowPulse
    "knowpulse": DatabaseType.KNOWPULSE,
    # Livestock genomics
    "livestock": DatabaseType.LIVESTOCK,
    "bovinegdb": DatabaseType.LIVESTOCK,
    "bovine": DatabaseType.LIVESTOCK,
    "cattle": DatabaseType.LIVESTOCK,
    "pig": DatabaseType.LIVESTOCK,
    "chicken": DatabaseType.LIVESTOCK,
    "sheep": DatabaseType.LIVESTOCK,
    "goat": DatabaseType.LIVESTOCK,
    "horse": DatabaseType.LIVESTOCK,
    # MedicagoMine (InterMine)
    "medicago": DatabaseType.INTERMINE,
    "medicagomine": DatabaseType.INTERMINE,
    "medicmine": DatabaseType.INTERMINE,
    "medicagoportal": DatabaseType.INTERMINE,
}

# Databases whose clients could not return real data in the live audit of
# 2026-12-16 (specs/009-adapter-audit). The clients stay in the repo, but the
# adapter does not route to them, so callers get "not supported" (with the
# reason) instead of empty results that look like "no data". To try one again,
# e.g. once credentials or a working endpoint exist, list its type in the
# AGBIODATA_ENABLE environment variable (comma-separated, e.g. "t3,brapi").
INACTIVE_DATABASES: Dict[DatabaseType, str] = {
    DatabaseType.INTERMINE: (
        "SoyBase/MaizeGDB/LIS InterMine sites block automated clients (Cloudflare)"
    ),
    DatabaseType.PHYTOZOME: "Phytozome has no public API this client can use",
    DatabaseType.BRAPI: "Breedbase BrAPI servers require a login",
    DatabaseType.SGN: "SGN endpoints used by the client return 404/405",
    DatabaseType.BAR: "BAR endpoints used by the client have changed and return no data",
    DatabaseType.PMN: "BioCyc/PMN web services require an account",
    DatabaseType.GRAINGENES: "GrainGenes web-service endpoints return 404",
    DatabaseType.AGBASE: "AgBase web-service endpoints return 404",
    DatabaseType.ANIMALQTLDB: "AnimalQTLdb endpoint returns an HTML page, not data",
    DatabaseType.T3: "Triticeae Toolbox BrAPI requires a login",
    DatabaseType.AGROPORTAL: "AgroPortal requires an API key",
    DatabaseType.I5K: "i5k Apollo/JBrowse endpoints return 404",
    DatabaseType.PULSEDB: "PulseDB API endpoints return 404",
    DatabaseType.KNOWPULSE: "KnowPulse did not respond",
}


def _enabled_overrides() -> Set[str]:
    raw = os.environ.get("AGBIODATA_ENABLE", "")
    return {x.strip().lower() for x in raw.split(",") if x.strip()}


def inactive_reason(database: str) -> Optional[str]:
    """Why a known database is switched off, or None if it is active/unknown."""
    db_type = DATABASE_ADAPTERS.get(database.lower().replace(" ", "_").replace("-", "_"))
    if db_type in INACTIVE_DATABASES and db_type.value not in _enabled_overrides():
        return INACTIVE_DATABASES[db_type]
    return None


# Species mapping for Ensembl
SPECIES_TO_ENSEMBL = {
    "glycine max": "glycine_max",
    "soybean": "glycine_max",
    "zea mays": "zea_mays",
    "maize": "zea_mays",
    "corn": "zea_mays",
    "oryza sativa": "oryza_sativa",
    "rice": "oryza_sativa",
    "arabidopsis thaliana": "arabidopsis_thaliana",
    "arabidopsis": "arabidopsis_thaliana",
    "triticum aestivum": "triticum_aestivum",
    "wheat": "triticum_aestivum",
    "solanum lycopersicum": "solanum_lycopersicum",
    "tomato": "solanum_lycopersicum",
    "sorghum bicolor": "sorghum_bicolor",
    "sorghum": "sorghum_bicolor",
}


class DatabaseAdapterError(Exception):
    """Base exception for database adapter errors."""

    pass


class DatabaseNotSupportedError(DatabaseAdapterError):
    """Database doesn't have a real API client available."""

    pass


class DatabaseAdapter:
    """
    Unified database adapter that routes to appropriate real clients.

    This adapter provides a consistent interface for querying multiple
    biological databases, handling the complexity of different APIs
    internally.

    Example usage:
        adapter = DatabaseAdapter()

        # Get GO terms for a gene from SoyBase
        go_terms = adapter.get_go_terms("Glyma.01G000100", database="soybase")

        # Get GO terms for a gene from Ensembl
        go_terms = adapter.get_go_terms("AT1G01010", database="ensembl")

        # Get orthologs from Ensembl
        orthologs = adapter.get_orthologs(
            "AT1G01010",
            source_species="arabidopsis",
            target_species="rice"
        )
    """

    def __init__(self):
        """Initialize the database adapter."""
        self._intermine_clients: Dict[str, Any] = {}
        self._ensembl_client = None
        self._gramene_client = None
        self._ncbi_client = None
        self._uniprot_client = None
        self._phytozome_client = None
        # Phase 1 clients
        self._brapi_clients: Dict[str, Any] = {}
        self._sgn_client = None
        self._bar_client = None
        self._planteome_client = None
        self._tripal_clients: Dict[str, Any] = {}
        self._pmn_clients: Dict[str, Any] = {}
        self._grin_client = None
        self._graingenes_client = None
        self._agbase_client = None
        # Phase 2 clients
        self._animalqtldb_client = None
        self._eva_client = None
        self._t3_clients: Dict[str, Any] = {}
        self._crop_ontology_client = None
        self._agroportal_client = None
        self._i5k_clients: Dict[str, Any] = {}
        self._wheatis_client = None
        self._faang_client = None
        self._pulsedb_client = None
        self._knowpulse_client = None
        self._livestock_client = None

    def _get_adapter_type(self, database: str) -> DatabaseType:
        """Get the adapter type for a database."""
        db_lower = database.lower().replace(" ", "_").replace("-", "_")
        db_type = DATABASE_ADAPTERS.get(db_lower, DatabaseType.UNKNOWN)
        reason = inactive_reason(db_lower)
        if reason:
            logger.warning(f"Database {database} is inactive: {reason}")
            return DatabaseType.UNKNOWN
        return db_type

    def _get_intermine_client(self, database: str):
        """Get or create InterMine client for a database."""
        if database not in self._intermine_clients:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .intermine_client import (
                        InterMineClient,
                        InterMineDatabase,
                        get_soybase_client,
                    )
                except ImportError:
                    from intermine_client import (
                        InterMineClient,
                        InterMineDatabase,
                        get_soybase_client,
                    )

                db_lower = database.lower()
                if "soy" in db_lower or "glycine" in db_lower:
                    self._intermine_clients[database] = get_soybase_client()
                else:
                    # Default to SoyBase for now (MaizeGDB often blocked)
                    self._intermine_clients[database] = get_soybase_client()

            except ImportError as e:
                logger.error(f"InterMine client not available: {e}")
                raise DatabaseAdapterError(f"InterMine client not available: {e}")

        return self._intermine_clients[database]

    def _get_ensembl_client(self):
        """Get or create Ensembl client."""
        if self._ensembl_client is None:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .ensembl_client import get_ensembl_plants_client
                except ImportError:
                    from ensembl_client import get_ensembl_plants_client
                self._ensembl_client = get_ensembl_plants_client()
            except ImportError as e:
                logger.error(f"Ensembl client not available: {e}")
                raise DatabaseAdapterError(f"Ensembl client not available: {e}")
        return self._ensembl_client

    def _get_gramene_client(self):
        """Get or create Gramene client (uses Ensembl API with Gramene server)."""
        if self._gramene_client is None:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .ensembl_client import get_gramene_client
                except ImportError:
                    from ensembl_client import get_gramene_client
                self._gramene_client = get_gramene_client()
            except ImportError as e:
                logger.error(f"Gramene client not available: {e}")
                raise DatabaseAdapterError(f"Gramene client not available: {e}")
        return self._gramene_client

    def _get_phytozome_client(self):
        """Get or create Phytozome client."""
        if self._phytozome_client is None:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .phytozome_client import get_phytozome_client
                except ImportError:
                    from phytozome_client import get_phytozome_client
                self._phytozome_client = get_phytozome_client()
            except ImportError as e:
                logger.error(f"Phytozome client not available: {e}")
                raise DatabaseAdapterError(f"Phytozome client not available: {e}")
        return self._phytozome_client

    def _get_ncbi_client(self):
        """Get or create NCBI client."""
        if self._ncbi_client is None:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .ncbi_client import get_ncbi_client
                except ImportError:
                    from ncbi_client import get_ncbi_client
                self._ncbi_client = get_ncbi_client()
            except ImportError as e:
                logger.error(f"NCBI client not available: {e}")
                raise DatabaseAdapterError(f"NCBI client not available: {e}")
        return self._ncbi_client

    def _get_uniprot_client(self):
        """Get or create UniProt client."""
        if self._uniprot_client is None:
            try:
                # Try relative import first, fall back to direct import
                try:
                    from .uniprot_client import get_uniprot_client
                except ImportError:
                    from uniprot_client import get_uniprot_client
                self._uniprot_client = get_uniprot_client()
            except ImportError as e:
                logger.error(f"UniProt client not available: {e}")
                raise DatabaseAdapterError(f"UniProt client not available: {e}")
        return self._uniprot_client

    def _get_brapi_client(self, database: str):
        """Get or create BrAPI client for a database."""
        if database not in self._brapi_clients:
            try:
                try:
                    from .brapi_client import (
                        get_cassavabase_client,
                        get_musabase_client,
                        get_sweetpotatobase_client,
                        get_yambase_client,
                    )
                except ImportError:
                    from brapi_client import (
                        get_cassavabase_client,
                        get_musabase_client,
                        get_sweetpotatobase_client,
                        get_yambase_client,
                    )

                db_lower = database.lower()
                if "cassava" in db_lower:
                    self._brapi_clients[database] = get_cassavabase_client()
                elif "musa" in db_lower or "banana" in db_lower:
                    self._brapi_clients[database] = get_musabase_client()
                elif "sweetpotato" in db_lower or "sweet_potato" in db_lower:
                    self._brapi_clients[database] = get_sweetpotatobase_client()
                elif "yam" in db_lower:
                    self._brapi_clients[database] = get_yambase_client()
                else:
                    self._brapi_clients[database] = get_cassavabase_client()

            except ImportError as e:
                logger.error(f"BrAPI client not available: {e}")
                raise DatabaseAdapterError(f"BrAPI client not available: {e}")

        return self._brapi_clients[database]

    def _get_sgn_client(self):
        """Get or create SGN (Sol Genomics Network) client."""
        if self._sgn_client is None:
            try:
                try:
                    from .sgn_client import get_sgn_client
                except ImportError:
                    from sgn_client import get_sgn_client
                self._sgn_client = get_sgn_client()
            except ImportError as e:
                logger.error(f"SGN client not available: {e}")
                raise DatabaseAdapterError(f"SGN client not available: {e}")
        return self._sgn_client

    def _get_bar_client(self):
        """Get or create BAR (Bio-Analytic Resource) client."""
        if self._bar_client is None:
            try:
                try:
                    from .bar_client import get_bar_client
                except ImportError:
                    from bar_client import get_bar_client
                self._bar_client = get_bar_client()
            except ImportError as e:
                logger.error(f"BAR client not available: {e}")
                raise DatabaseAdapterError(f"BAR client not available: {e}")
        return self._bar_client

    def _get_planteome_client(self):
        """Get or create Planteome client."""
        if self._planteome_client is None:
            try:
                try:
                    from .planteome_client import get_planteome_client
                except ImportError:
                    from planteome_client import get_planteome_client
                self._planteome_client = get_planteome_client()
            except ImportError as e:
                logger.error(f"Planteome client not available: {e}")
                raise DatabaseAdapterError(f"Planteome client not available: {e}")
        return self._planteome_client

    def _get_tripal_client(self, database: str):
        """Get or create Tripal client for a database."""
        if database not in self._tripal_clients:
            try:
                try:
                    from .tripal_client import (
                        get_citrusgdb_client,
                        get_cottongen_client,
                        get_cucurbitgdb_client,
                        get_gdr_client,
                        get_treegenes_client,
                        get_vacciniumgdb_client,
                    )
                except ImportError:
                    from tripal_client import (
                        get_citrusgdb_client,
                        get_cottongen_client,
                        get_cucurbitgdb_client,
                        get_gdr_client,
                        get_treegenes_client,
                        get_vacciniumgdb_client,
                    )

                db_lower = database.lower()
                if "cotton" in db_lower:
                    self._tripal_clients[database] = get_cottongen_client()
                elif "gdr" in db_lower or "rosaceae" in db_lower:
                    self._tripal_clients[database] = get_gdr_client()
                elif "citrus" in db_lower:
                    self._tripal_clients[database] = get_citrusgdb_client()
                elif "tree" in db_lower:
                    self._tripal_clients[database] = get_treegenes_client()
                elif "cucurbit" in db_lower:
                    self._tripal_clients[database] = get_cucurbitgdb_client()
                elif "vaccinium" in db_lower:
                    self._tripal_clients[database] = get_vacciniumgdb_client()
                else:
                    self._tripal_clients[database] = get_cottongen_client()

            except ImportError as e:
                logger.error(f"Tripal client not available: {e}")
                raise DatabaseAdapterError(f"Tripal client not available: {e}")

        return self._tripal_clients[database]

    def _get_pmn_client(self, database: str):
        """Get or create PMN (Plant Metabolic Network) client."""
        if database not in self._pmn_clients:
            try:
                try:
                    from .pmn_client import (
                        get_aracyc_client,
                        get_corncyc_client,
                        get_plantcyc_client,
                        get_pmn_client,
                        get_ricecyc_client,
                    )
                except ImportError:
                    from pmn_client import (
                        get_aracyc_client,
                        get_corncyc_client,
                        get_plantcyc_client,
                        get_pmn_client,
                        get_ricecyc_client,
                    )

                db_lower = database.lower()
                if "ara" in db_lower:
                    self._pmn_clients[database] = get_aracyc_client()
                elif "corn" in db_lower or "maize" in db_lower:
                    self._pmn_clients[database] = get_corncyc_client()
                elif "rice" in db_lower:
                    self._pmn_clients[database] = get_ricecyc_client()
                else:
                    self._pmn_clients[database] = get_plantcyc_client()

            except ImportError as e:
                logger.error(f"PMN client not available: {e}")
                raise DatabaseAdapterError(f"PMN client not available: {e}")

        return self._pmn_clients[database]

    def _get_grin_client(self):
        """Get or create GRIN client."""
        if self._grin_client is None:
            try:
                try:
                    from .grin_client import get_grin_client
                except ImportError:
                    from grin_client import get_grin_client
                self._grin_client = get_grin_client()
            except ImportError as e:
                logger.error(f"GRIN client not available: {e}")
                raise DatabaseAdapterError(f"GRIN client not available: {e}")
        return self._grin_client

    def _get_graingenes_client(self):
        """Get or create GrainGenes client."""
        if self._graingenes_client is None:
            try:
                try:
                    from .graingenes_client import get_graingenes_client
                except ImportError:
                    from graingenes_client import get_graingenes_client
                self._graingenes_client = get_graingenes_client()
            except ImportError as e:
                logger.error(f"GrainGenes client not available: {e}")
                raise DatabaseAdapterError(f"GrainGenes client not available: {e}")
        return self._graingenes_client

    def _get_agbase_client(self):
        """Get or create AgBase client."""
        if self._agbase_client is None:
            try:
                try:
                    from .agbase_client import get_agbase_client
                except ImportError:
                    from agbase_client import get_agbase_client
                self._agbase_client = get_agbase_client()
            except ImportError as e:
                logger.error(f"AgBase client not available: {e}")
                raise DatabaseAdapterError(f"AgBase client not available: {e}")
        return self._agbase_client

    def _get_animalqtldb_client(self):
        """Get or create AnimalQTLdb client."""
        if self._animalqtldb_client is None:
            try:
                try:
                    from .animalqtldb_client import get_animalqtldb_client
                except ImportError:
                    from animalqtldb_client import get_animalqtldb_client
                self._animalqtldb_client = get_animalqtldb_client()
            except ImportError as e:
                logger.error(f"AnimalQTLdb client not available: {e}")
                raise DatabaseAdapterError(f"AnimalQTLdb client not available: {e}")
        return self._animalqtldb_client

    def _get_eva_client(self):
        """Get or create EVA (European Variation Archive) client."""
        if self._eva_client is None:
            try:
                try:
                    from .eva_client import get_eva_client
                except ImportError:
                    from eva_client import get_eva_client
                self._eva_client = get_eva_client()
            except ImportError as e:
                logger.error(f"EVA client not available: {e}")
                raise DatabaseAdapterError(f"EVA client not available: {e}")
        return self._eva_client

    def _get_t3_client(self, database: str):
        """Get or create T3 (Triticeae Toolbox) client."""
        if database not in self._t3_clients:
            try:
                try:
                    from .t3_client import get_barley_client, get_oat_client, get_wheat_client
                except ImportError:
                    from t3_client import get_barley_client, get_oat_client, get_wheat_client

                db_lower = database.lower()
                if "barley" in db_lower:
                    self._t3_clients[database] = get_barley_client()
                elif "oat" in db_lower:
                    self._t3_clients[database] = get_oat_client()
                else:
                    self._t3_clients[database] = get_wheat_client()

            except ImportError as e:
                logger.error(f"T3 client not available: {e}")
                raise DatabaseAdapterError(f"T3 client not available: {e}")
        return self._t3_clients[database]

    def _get_crop_ontology_client(self):
        """Get or create Crop Ontology client."""
        if self._crop_ontology_client is None:
            try:
                try:
                    from .crop_ontology_client import get_crop_ontology_client
                except ImportError:
                    from crop_ontology_client import get_crop_ontology_client
                self._crop_ontology_client = get_crop_ontology_client()
            except ImportError as e:
                logger.error(f"Crop Ontology client not available: {e}")
                raise DatabaseAdapterError(f"Crop Ontology client not available: {e}")
        return self._crop_ontology_client

    def _get_agroportal_client(self):
        """Get or create AgroPortal client."""
        if self._agroportal_client is None:
            try:
                try:
                    from .agroportal_client import get_agroportal_client
                except ImportError:
                    from agroportal_client import get_agroportal_client
                self._agroportal_client = get_agroportal_client()
            except ImportError as e:
                logger.error(f"AgroPortal client not available: {e}")
                raise DatabaseAdapterError(f"AgroPortal client not available: {e}")
        return self._agroportal_client

    def _get_i5k_client(self, database: str):
        """Get or create i5K/Arthropod client."""
        if database not in self._i5k_clients:
            try:
                try:
                    from .i5k_client import (
                        get_hymenoptera_client,
                        get_i5k_workspace_client,
                        get_ibeetle_client,
                    )
                except ImportError:
                    from i5k_client import (
                        get_hymenoptera_client,
                        get_i5k_workspace_client,
                        get_ibeetle_client,
                    )

                db_lower = database.lower()
                if "hymenoptera" in db_lower:
                    self._i5k_clients[database] = get_hymenoptera_client()
                elif "beetle" in db_lower or "ibeetle" in db_lower:
                    self._i5k_clients[database] = get_ibeetle_client()
                else:
                    self._i5k_clients[database] = get_i5k_workspace_client()

            except ImportError as e:
                logger.error(f"i5K client not available: {e}")
                raise DatabaseAdapterError(f"i5K client not available: {e}")
        return self._i5k_clients[database]

    def _get_wheatis_client(self):
        """Get or create WheatIS client."""
        if self._wheatis_client is None:
            try:
                try:
                    from .wheatis_client import get_wheatis_client
                except ImportError:
                    from wheatis_client import get_wheatis_client
                self._wheatis_client = get_wheatis_client()
            except ImportError as e:
                logger.error(f"WheatIS client not available: {e}")
                raise DatabaseAdapterError(f"WheatIS client not available: {e}")
        return self._wheatis_client

    def _get_faang_client(self):
        """Get or create FAANG client."""
        if self._faang_client is None:
            try:
                try:
                    from .faang_client import get_faang_client
                except ImportError:
                    from faang_client import get_faang_client
                self._faang_client = get_faang_client()
            except ImportError as e:
                logger.error(f"FAANG client not available: {e}")
                raise DatabaseAdapterError(f"FAANG client not available: {e}")
        return self._faang_client

    def _get_pulsedb_client(self):
        """Get or create PulseDB client."""
        if self._pulsedb_client is None:
            try:
                try:
                    from .pulsedb_client import get_pulsedb_client
                except ImportError:
                    from pulsedb_client import get_pulsedb_client
                self._pulsedb_client = get_pulsedb_client()
            except ImportError as e:
                logger.error(f"PulseDB client not available: {e}")
                raise DatabaseAdapterError(f"PulseDB client not available: {e}")
        return self._pulsedb_client

    def _get_knowpulse_client(self):
        """Get or create KnowPulse client."""
        if self._knowpulse_client is None:
            try:
                try:
                    from .knowpulse_client import get_knowpulse_client
                except ImportError:
                    from knowpulse_client import get_knowpulse_client
                self._knowpulse_client = get_knowpulse_client()
            except ImportError as e:
                logger.error(f"KnowPulse client not available: {e}")
                raise DatabaseAdapterError(f"KnowPulse client not available: {e}")
        return self._knowpulse_client

    def _get_livestock_client(self):
        """Get or create Livestock genomics client."""
        if self._livestock_client is None:
            try:
                try:
                    from .livestock_client import get_livestock_client
                except ImportError:
                    from livestock_client import get_livestock_client
                self._livestock_client = get_livestock_client()
            except ImportError as e:
                logger.error(f"Livestock client not available: {e}")
                raise DatabaseAdapterError(f"Livestock client not available: {e}")
        return self._livestock_client

    def get_go_terms(
        self,
        gene_id: str,
        database: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """
        Get GO terms for a gene from a specific database.

        Args:
            gene_id: Gene identifier
            database: Database to query
            organism: Optional organism hint for Ensembl queries

        Returns:
            List of GOTermResult objects
        """
        adapter_type = self._get_adapter_type(database)

        if adapter_type == DatabaseType.INTERMINE:
            return self._get_go_terms_intermine(gene_id, database)
        elif adapter_type == DatabaseType.ENSEMBL:
            return self._get_go_terms_ensembl(gene_id, organism)
        elif adapter_type == DatabaseType.GRAMENE:
            return self._get_go_terms_gramene(gene_id, organism)
        elif adapter_type == DatabaseType.NCBI:
            return self._get_go_terms_ncbi(gene_id)
        elif adapter_type == DatabaseType.UNIPROT:
            return self._get_go_terms_uniprot(gene_id, organism)
        elif adapter_type == DatabaseType.PHYTOZOME:
            return self._get_go_terms_phytozome(gene_id, organism)
        elif adapter_type == DatabaseType.SGN:
            return self._get_go_terms_sgn(gene_id)
        elif adapter_type == DatabaseType.TRIPAL:
            return self._get_go_terms_tripal(gene_id, database)
        elif adapter_type == DatabaseType.PLANTEOME:
            return self._get_go_terms_planteome(gene_id)
        elif adapter_type == DatabaseType.AGBASE:
            return self._get_go_terms_agbase(gene_id, organism)
        elif adapter_type == DatabaseType.GRAINGENES:
            return self._get_go_terms_graingenes(gene_id)
        elif adapter_type == DatabaseType.LIVESTOCK:
            return self._get_go_terms_livestock(gene_id, organism)
        elif adapter_type == DatabaseType.PULSEDB:
            return self._get_go_terms_pulsedb(gene_id)
        elif adapter_type == DatabaseType.I5K:
            return self._get_go_terms_i5k(gene_id, database)
        else:
            logger.warning(f"No real client for database: {database}")
            return []

    def _get_go_terms_intermine(self, gene_id: str, database: str) -> List[GOTermResult]:
        """Get GO terms using InterMine client."""
        try:
            client = self._get_intermine_client(database)
            annotations = client.get_gene_annotations(gene_id)

            results = []
            for go in annotations.get("go_annotations", []):
                results.append(
                    GOTermResult(
                        go_id=go.get("go_id", ""),
                        term_name=go.get("term_name", ""),
                        namespace=go.get("namespace"),
                        evidence_code=go.get("evidence_code"),
                        source_database=database,
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"InterMine GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_ensembl(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using Ensembl client."""
        try:
            client = self._get_ensembl_client()
            go_annotations = client.get_go_annotations(gene_id)

            results = []
            for go in go_annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database="ensembl",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Ensembl GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_gramene(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using Gramene client (Ensembl API with Gramene server)."""
        try:
            client = self._get_gramene_client()
            go_annotations = client.get_go_annotations(gene_id)

            results = []
            for go in go_annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database="gramene",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Gramene GO query failed for {gene_id}: {e}")
            # Fall back to Ensembl Plants
            return self._get_go_terms_ensembl(gene_id, organism)

    def _get_go_terms_phytozome(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using Phytozome client."""
        try:
            client = self._get_phytozome_client()
            go_annotations = client.get_go_annotations(gene_id, organism)

            results = []
            for go in go_annotations:
                go_dict = go.to_dict()
                results.append(
                    GOTermResult(
                        go_id=go_dict.get("go_id", ""),
                        term_name=go_dict.get("term_name", ""),
                        namespace=go_dict.get("namespace"),
                        evidence_code=go_dict.get("evidence_code"),
                        source_database="phytozome",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Phytozome GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_ncbi(self, gene_id: str) -> List[GOTermResult]:
        """Get GO terms using NCBI client."""
        try:
            client = self._get_ncbi_client()
            gene_info = client.get_gene(gene_id)

            results = []
            for go in gene_info.go_terms:
                # Map NCBI category to standard namespace
                namespace = None
                if go.category:
                    cat_lower = go.category.lower()
                    if "process" in cat_lower:
                        namespace = "biological_process"
                    elif "function" in cat_lower:
                        namespace = "molecular_function"
                    elif "component" in cat_lower:
                        namespace = "cellular_component"

                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term,
                        namespace=namespace,
                        evidence_code=go.evidence,
                        source_database="ncbi",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"NCBI GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_uniprot(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using UniProt client."""
        try:
            client = self._get_uniprot_client()

            # Search for protein by gene name
            results_list, _ = client.search_by_gene(
                gene_name=gene_id,
                organism=organism,
                plants_only=True if organism is None else False,
                limit=1,
            )

            if not results_list:
                return []

            # Get full protein info with GO terms
            protein = client.get_protein(results_list[0].accession)

            results = []
            for go in protein.go_terms:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term,
                        namespace=go.namespace,
                        evidence_code=None,
                        source_database="uniprot",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"UniProt GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_sgn(self, gene_id: str) -> List[GOTermResult]:
        """Get GO terms using SGN client."""
        try:
            client = self._get_sgn_client()
            # Try to get locus ID from gene name
            loci = client.search_loci(gene_id, limit=1)
            if not loci:
                return []

            annotations = client.get_locus_annotations(loci[0].locus_id)
            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.go_term,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database="sgn",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"SGN GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_tripal(self, gene_id: str, database: str) -> List[GOTermResult]:
        """Get GO terms using Tripal client."""
        try:
            client = self._get_tripal_client(database)
            # Search for the feature first
            features = client.search_features(name=gene_id, feature_type="gene", limit=1)
            if not features:
                return []

            annotations = client.get_go_annotations(features[0].feature_id)
            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.go_term,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database=database,
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Tripal GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_planteome(self, gene_id: str) -> List[GOTermResult]:
        """Get GO terms using Planteome client."""
        try:
            client = self._get_planteome_client()
            annotations = client.get_gene_annotations(gene_id)

            results = []
            for ann in annotations:
                if ann.term_id.startswith("GO:"):
                    results.append(
                        GOTermResult(
                            go_id=ann.term_id,
                            term_name=ann.term_label,
                            namespace=ann.aspect,
                            evidence_code=ann.evidence_code,
                            source_database="planteome",
                        )
                    )
            return results

        except Exception as e:
            logger.warning(f"Planteome GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_agbase(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using AgBase client."""
        try:
            client = self._get_agbase_client()
            # Map organism to taxon ID if provided
            taxon_id = None
            if organism:
                org_lower = organism.lower()
                taxon_map = {
                    "cattle": 9913,
                    "cow": 9913,
                    "bos taurus": 9913,
                    "pig": 9823,
                    "sus scrofa": 9823,
                    "chicken": 9031,
                    "gallus gallus": 9031,
                    "horse": 9796,
                    "equus caballus": 9796,
                    "sheep": 9940,
                    "ovis aries": 9940,
                    "goat": 9925,
                    "capra hircus": 9925,
                }
                taxon_id = taxon_map.get(org_lower)

            annotations = client.get_go_annotations(gene_id, taxon_id)

            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.go_term,
                        namespace=go.aspect,
                        evidence_code=go.evidence_code,
                        source_database="agbase",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"AgBase GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_graingenes(self, gene_id: str) -> List[GOTermResult]:
        """Get GO terms using GrainGenes client."""
        try:
            client = self._get_graingenes_client()
            gene = client.get_gene(gene_id)
            if not gene:
                return []

            # GrainGenes may have GO annotations in gene details
            results = []
            if hasattr(gene, "go_terms") and gene.go_terms:
                for go in gene.go_terms:
                    results.append(
                        GOTermResult(
                            go_id=go.get("go_id", ""),
                            term_name=go.get("term_name", ""),
                            namespace=go.get("namespace"),
                            evidence_code=go.get("evidence_code"),
                            source_database="graingenes",
                        )
                    )
            return results

        except Exception as e:
            logger.warning(f"GrainGenes GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_livestock(
        self,
        gene_id: str,
        organism: Optional[str] = None,
    ) -> List[GOTermResult]:
        """Get GO terms using Livestock genomics client."""
        try:
            client = self._get_livestock_client()
            annotations = client.get_go_annotations(gene_id)

            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database="livestock",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Livestock GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_pulsedb(self, gene_id: str) -> List[GOTermResult]:
        """Get GO terms using PulseDB client."""
        try:
            client = self._get_pulsedb_client()
            annotations = client.get_go_annotations(gene_id)

            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database="pulsedb",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"PulseDB GO query failed for {gene_id}: {e}")
            return []

    def _get_go_terms_i5k(self, gene_id: str, database: str) -> List[GOTermResult]:
        """Get GO terms using i5K/Arthropod client."""
        try:
            client = self._get_i5k_client(database)
            annotations = client.get_go_annotations(gene_id)

            results = []
            for go in annotations:
                results.append(
                    GOTermResult(
                        go_id=go.go_id,
                        term_name=go.term_name,
                        namespace=go.namespace,
                        evidence_code=go.evidence_code,
                        source_database=database,
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"i5K GO query failed for {gene_id}: {e}")
            return []

    def get_gene(
        self,
        gene_id: str,
        database: str,
        include_go_terms: bool = True,
    ) -> Optional[GeneResult]:
        """
        Get gene information from a specific database.

        Args:
            gene_id: Gene identifier
            database: Database to query
            include_go_terms: Whether to include GO term annotations

        Returns:
            GeneResult object or None if not found
        """
        adapter_type = self._get_adapter_type(database)

        if adapter_type == DatabaseType.INTERMINE:
            return self._get_gene_intermine(gene_id, database, include_go_terms)
        elif adapter_type == DatabaseType.ENSEMBL:
            return self._get_gene_ensembl(gene_id, include_go_terms)
        elif adapter_type == DatabaseType.NCBI:
            return self._get_gene_ncbi(gene_id, include_go_terms)
        else:
            logger.warning(f"No real client for database: {database}")
            return None

    def _get_gene_intermine(
        self,
        gene_id: str,
        database: str,
        include_go_terms: bool,
    ) -> Optional[GeneResult]:
        """Get gene using InterMine client."""
        try:
            client = self._get_intermine_client(database)
            gene = client.get_gene_by_id(gene_id, include_annotations=include_go_terms)

            if gene is None:
                return None

            go_terms = []
            if include_go_terms and gene.go_annotations:
                for go in gene.go_annotations:
                    go_terms.append(
                        GOTermResult(
                            go_id=go.go_id,
                            term_name=go.term_name,
                            namespace=go.namespace,
                            evidence_code=go.evidence_code,
                            source_database=database,
                        )
                    )

            return GeneResult(
                gene_id=gene.primary_id,
                symbol=gene.symbol,
                name=gene.name,
                description=gene.description,
                organism=gene.organism,
                chromosome=gene.chromosome,
                start=gene.start,
                end=gene.end,
                go_terms=go_terms,
                source_database=database,
            )

        except Exception as e:
            logger.warning(f"InterMine gene query failed for {gene_id}: {e}")
            return None

    def _get_gene_ensembl(
        self,
        gene_id: str,
        include_go_terms: bool,
    ) -> Optional[GeneResult]:
        """Get gene using Ensembl client."""
        try:
            client = self._get_ensembl_client()
            gene = client.lookup_gene(gene_id)

            go_terms = []
            if include_go_terms:
                go_annotations = client.get_go_annotations(gene_id)
                for go in go_annotations:
                    go_terms.append(
                        GOTermResult(
                            go_id=go.go_id,
                            term_name=go.term_name,
                            namespace=go.namespace,
                            evidence_code=go.evidence_code,
                            source_database="ensembl",
                        )
                    )

            return GeneResult(
                gene_id=gene.id,
                symbol=gene.display_name,
                name=gene.display_name,
                description=gene.description,
                organism=gene.species,
                chromosome=gene.seq_region_name,
                start=gene.start,
                end=gene.end,
                go_terms=go_terms,
                source_database="ensembl",
            )

        except Exception as e:
            logger.warning(f"Ensembl gene query failed for {gene_id}: {e}")
            return None

    def _get_gene_ncbi(
        self,
        gene_id: str,
        include_go_terms: bool,
    ) -> Optional[GeneResult]:
        """Get gene using NCBI client."""
        try:
            client = self._get_ncbi_client()
            gene = client.get_gene(gene_id)

            go_terms = []
            if include_go_terms:
                for go in gene.go_terms:
                    namespace = None
                    if go.category:
                        cat_lower = go.category.lower()
                        if "process" in cat_lower:
                            namespace = "biological_process"
                        elif "function" in cat_lower:
                            namespace = "molecular_function"
                        elif "component" in cat_lower:
                            namespace = "cellular_component"

                    go_terms.append(
                        GOTermResult(
                            go_id=go.go_id,
                            term_name=go.term,
                            namespace=namespace,
                            evidence_code=go.evidence,
                            source_database="ncbi",
                        )
                    )

            return GeneResult(
                gene_id=gene.gene_id,
                symbol=gene.symbol,
                name=gene.name,
                description=gene.description,
                organism=gene.organism,
                chromosome=gene.chromosome,
                go_terms=go_terms,
                source_database="ncbi",
            )

        except Exception as e:
            logger.warning(f"NCBI gene query failed for {gene_id}: {e}")
            return None

    def get_orthologs(
        self,
        gene_id: str,
        source_species: Optional[str] = None,
        target_species: Optional[str] = None,
    ) -> List[OrthologResult]:
        """
        Get orthologs for a gene using Ensembl.

        Args:
            gene_id: Gene identifier (Ensembl format)
            source_species: Source species name
            target_species: Target species to find orthologs in

        Returns:
            List of OrthologResult objects
        """
        try:
            client = self._get_ensembl_client()

            # Normalize species names
            if source_species:
                source_species = SPECIES_TO_ENSEMBL.get(
                    source_species.lower(), source_species.lower().replace(" ", "_")
                )
            if target_species:
                target_species = SPECIES_TO_ENSEMBL.get(
                    target_species.lower(), target_species.lower().replace(" ", "_")
                )

            homologies = client.get_orthologs(
                gene_id,
                species=source_species,
                target_species=target_species,
            )

            results = []
            for hom in homologies:
                results.append(
                    OrthologResult(
                        source_gene_id=hom.source_id or gene_id,
                        source_species=hom.source_species or source_species or "",
                        target_gene_id=hom.target_id or "",
                        target_species=hom.target_species or "",
                        homology_type=hom.type,
                        percent_identity=hom.perc_id,
                        source_database="ensembl",
                    )
                )
            return results

        except Exception as e:
            logger.warning(f"Ortholog query failed for {gene_id}: {e}")
            return []

    def search_genes(
        self,
        query: str,
        database: str,
        organism: Optional[str] = None,
        limit: int = 10,
    ) -> List[GeneResult]:
        """
        Search for genes by keyword.

        Args:
            query: Search query
            database: Database to search
            organism: Optional organism filter
            limit: Maximum results to return

        Returns:
            List of GeneResult objects
        """
        adapter_type = self._get_adapter_type(database)

        if adapter_type == DatabaseType.INTERMINE:
            try:
                client = self._get_intermine_client(database)
                genes = client.search_genes(query, organism=organism, limit=limit)

                results = []
                for gene in genes:
                    results.append(
                        GeneResult(
                            gene_id=gene.primary_id,
                            symbol=gene.symbol,
                            name=gene.name,
                            description=gene.description,
                            organism=gene.organism,
                            source_database=database,
                        )
                    )
                return results
            except Exception as e:
                logger.warning(f"InterMine search failed: {e}")
                return []

        elif adapter_type == DatabaseType.ENSEMBL:
            try:
                client = self._get_ensembl_client()

                # Ensembl requires species for search
                species = SPECIES_TO_ENSEMBL.get(
                    (organism or "arabidopsis").lower(), "arabidopsis_thaliana"
                )

                genes = client.search_gene(query, species)

                results = []
                for gene in genes[:limit]:
                    results.append(
                        GeneResult(
                            gene_id=gene.id,
                            symbol=gene.display_name,
                            description=gene.description,
                            organism=gene.species,
                            source_database="ensembl",
                        )
                    )
                return results
            except Exception as e:
                logger.warning(f"Ensembl search failed: {e}")
                return []

        else:
            logger.warning(f"No real client for database: {database}")
            return []

    def get_supported_databases(self) -> List[str]:
        """Get list of databases with real API support (inactive ones excluded)."""
        return [name for name in DATABASE_ADAPTERS if inactive_reason(name) is None]

    def is_database_supported(self, database: str) -> bool:
        """Check if a database has real API support."""
        return self._get_adapter_type(database) != DatabaseType.UNKNOWN

    def close(self):
        """Close all client connections."""
        for client in self._intermine_clients.values():
            try:
                client.close()
            except Exception:
                pass

        if self._ensembl_client:
            try:
                self._ensembl_client.close()
            except Exception:
                pass

        if self._gramene_client:
            try:
                self._gramene_client.close()
            except Exception:
                pass

        if self._ncbi_client:
            try:
                self._ncbi_client.close()
            except Exception:
                pass

        if self._uniprot_client:
            try:
                self._uniprot_client.close()
            except Exception:
                pass

        if self._phytozome_client:
            try:
                self._phytozome_client.close()
            except Exception:
                pass

        # Close new clients
        for client in self._brapi_clients.values():
            try:
                client.close()
            except Exception:
                pass

        if self._sgn_client:
            try:
                self._sgn_client.close()
            except Exception:
                pass

        if self._bar_client:
            try:
                self._bar_client.close()
            except Exception:
                pass

        if self._planteome_client:
            try:
                self._planteome_client.close()
            except Exception:
                pass

        for client in self._tripal_clients.values():
            try:
                client.close()
            except Exception:
                pass

        for client in self._pmn_clients.values():
            try:
                client.close()
            except Exception:
                pass

        if self._grin_client:
            try:
                self._grin_client.close()
            except Exception:
                pass

        if self._graingenes_client:
            try:
                self._graingenes_client.close()
            except Exception:
                pass

        if self._agbase_client:
            try:
                self._agbase_client.close()
            except Exception:
                pass

        # Close phase 2 clients
        if self._animalqtldb_client:
            try:
                self._animalqtldb_client.close()
            except Exception:
                pass

        if self._eva_client:
            try:
                self._eva_client.close()
            except Exception:
                pass

        for client in self._t3_clients.values():
            try:
                client.close()
            except Exception:
                pass

        if self._crop_ontology_client:
            try:
                self._crop_ontology_client.close()
            except Exception:
                pass

        if self._agroportal_client:
            try:
                self._agroportal_client.close()
            except Exception:
                pass

        for client in self._i5k_clients.values():
            try:
                client.close()
            except Exception:
                pass

        if self._wheatis_client:
            try:
                self._wheatis_client.close()
            except Exception:
                pass

        if self._faang_client:
            try:
                self._faang_client.close()
            except Exception:
                pass

        if self._pulsedb_client:
            try:
                self._pulsedb_client.close()
            except Exception:
                pass

        if self._knowpulse_client:
            try:
                self._knowpulse_client.close()
            except Exception:
                pass

        if self._livestock_client:
            try:
                self._livestock_client.close()
            except Exception:
                pass

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# Convenience function
def get_database_adapter() -> DatabaseAdapter:
    """Get a database adapter instance."""
    return DatabaseAdapter()


# Example usage
if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Database Adapter - Testing Real API Calls")
    print("=" * 70)

    with get_database_adapter() as adapter:
        # Test Ensembl GO terms
        print("\n1. Getting GO terms from Ensembl for AT1G01010...")
        go_terms = adapter.get_go_terms("AT1G01010", database="ensembl")
        print(f"   Found {len(go_terms)} GO terms:")
        for go in go_terms[:5]:
            print(f"   - {go.go_id}: {go.term_name}")

        # Test gene lookup
        print("\n2. Looking up gene AT1G01010 from Ensembl...")
        gene = adapter.get_gene("AT1G01010", database="ensembl")
        if gene:
            print(f"   Gene ID: {gene.gene_id}")
            print(f"   Symbol: {gene.symbol}")
            print(f"   Description: {gene.description}")
            print(f"   Organism: {gene.organism}")

        # Test orthologs
        print("\n3. Getting orthologs for AT1G01010 in rice...")
        orthologs = adapter.get_orthologs(
            "AT1G01010",
            source_species="arabidopsis",
            target_species="rice",
        )
        print(f"   Found {len(orthologs)} orthologs:")
        for orth in orthologs[:3]:
            print(f"   - {orth.target_gene_id} ({orth.target_species})")
            if orth.percent_identity:
                print(f"     Identity: {orth.percent_identity:.1f}%")

        # Test supported databases
        print("\n4. Supported databases:")
        for db in sorted(adapter.get_supported_databases()):
            print(f"   - {db}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
