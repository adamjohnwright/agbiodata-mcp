"""
Core models for AgBioData MCP.

- Entity definitions (genes, variants, accessions, phenotypes)
- Cross-database ID mapping (load PANTHER/Gramene files or register mappings)
- Ortholog lookup via Ensembl Compara (orthologs.py)
"""

from .entities import Accession, Entity, Gene, Phenotype, Variant
from .id_mapping import (
    CanonicalID,
    IDMapper,
    IDNormalizer,
    get_canonical_id,
    get_id_mapper,
    register_mapping,
)

__all__ = [
    "Entity",
    "Gene",
    "Variant",
    "Accession",
    "Phenotype",
    "IDMapper",
    "IDNormalizer",
    "CanonicalID",
    "get_id_mapper",
    "register_mapping",
    "get_canonical_id",
]
