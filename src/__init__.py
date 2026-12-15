"""
AgBioData MPC - Multi-Party Computation for Agricultural Biological Databases

A privacy-preserving federated query system for the AgBioData consortium.
Enables researchers to query across 44+ member databases without exposing
the underlying data of any individual database.

Key Features:
- Private Set Intersection (PSI) for finding common entities
- Secure aggregation for computing statistics
- Database adapters for InterMine and other platforms
- REST API for researcher queries

Architecture:
- 3-party computation with honest majority (semi-honest security)
- Additive secret sharing for efficient computation
- Central MPC Hub with distributed computing nodes
"""

__version__ = "0.1.0"
__version_info__ = tuple(int(x) for x in __version__.split("."))
__author__ = "AgBioData Consortium"
__email__ = "contact@agbiodata.org"
__license__ = "MIT"
__url__ = "https://github.com/agbiodata/agbiodata-mpc"

from .core.entities import Entity, Gene, Variant, Accession, Phenotype
from .core.shares import SecretShare, ShareManager
from .core.mpc_node import MPCNode, MPCHub

__all__ = [
    # Version info
    "__version__",
    "__version_info__",
    "__author__",
    "__email__",
    "__license__",
    "__url__",
    # Core classes
    "Entity",
    "Gene",
    "Variant",
    "Accession",
    "Phenotype",
    "SecretShare",
    "ShareManager",
    "MPCNode",
    "MPCHub",
]
