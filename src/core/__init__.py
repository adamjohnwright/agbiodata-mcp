"""
Core MPC functionality for AgBioData.

This module contains:
- Entity definitions (genes, variants, accessions, phenotypes)
- Secret sharing implementation
- MPC node and hub coordination
- Cross-database ID mapping (PANTHER, Gramene, etc.)
"""

from .entities import Entity, Gene, Variant, Accession, Phenotype
from .shares import SecretShare, ShareManager
from .mpc_node import MPCNode, MPCHub
from .id_mapping import (
    IDMapper, IDNormalizer, CanonicalID,
    get_id_mapper, register_mapping, get_canonical_id
)

__all__ = [
    "Entity",
    "Gene",
    "Variant",
    "Accession",
    "Phenotype",
    "SecretShare",
    "ShareManager",
    "MPCNode",
    "MPCHub",
    "IDMapper",
    "IDNormalizer",
    "CanonicalID",
    "get_id_mapper",
    "register_mapping",
    "get_canonical_id",
]
