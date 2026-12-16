"""
Database Adapters for AgBioData MCP.

Adapters translate between different database systems and AgBioData MCP's
common entity model. This allows diverse AgBioData databases to
participate regardless of their underlying technology.

Supported adapter types:
- InterMineAdapter: For InterMine-based databases (MaizeGDB, SoyBase, etc.)
- BrAPIAdapter: For Breeding API compliant databases (CassavaBase, etc.)
- FileAdapter: For file-based data import (CSV, JSON, TSV)
- GenericRESTAdapter: For databases with custom REST APIs

REST API Clients:
- NCBIClient: For NCBI E-utilities API (genes, proteins, taxonomy)
- EnsemblPlantsClient: For Ensembl Plants REST API
- UniProtClient: For UniProt REST API (proteins, GO terms, pathways)
- TripalClient: For Tripal-based databases (CottonGen, GDR, CitrusGDB, etc.)
- PlanteomeClient: For Planteome AmiGO/GOlr API (plant ontologies and annotations)
- AgBaseClient: For AgBase functional annotation of agricultural species (cattle, pig, chicken, etc.)
- GRINClient: For GRIN-Global germplasm database (accessions, taxonomy, characterization)
"""

from .agbase_client import AgBaseClient, get_agbase_client
from .base import AdapterConfig, DatabaseAdapter
from .brapi import BrAPIAdapter
from .ensembl_client import EnsemblPlantsClient, get_ensembl_plants_client
from .file_adapter import CSVAdapter, FileAdapter, JSONAdapter
from .grin_client import GRINClient, get_grin_client, get_npgs_client
from .intermine import InterMineAdapter

# REST API Clients
from .ncbi_client import NCBIClient, get_ncbi_client
from .planteome_client import PlanteomeClient, get_planteome_client
from .tripal_client import TripalClient, get_cottongen_client, get_gdr_client
from .uniprot_client import UniProtClient, get_uniprot_client

__all__ = [
    # Base classes
    "DatabaseAdapter",
    "AdapterConfig",
    # Database adapters
    "InterMineAdapter",
    "BrAPIAdapter",
    "FileAdapter",
    "CSVAdapter",
    "JSONAdapter",
    # REST API clients
    "NCBIClient",
    "get_ncbi_client",
    "EnsemblPlantsClient",
    "get_ensembl_plants_client",
    "UniProtClient",
    "get_uniprot_client",
    "TripalClient",
    "get_cottongen_client",
    "get_gdr_client",
    "PlanteomeClient",
    "get_planteome_client",
    "AgBaseClient",
    "get_agbase_client",
    "GRINClient",
    "get_grin_client",
    "get_npgs_client",
]
