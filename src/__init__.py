"""
AgBioData MCP - Model Context Protocol server for agricultural biological databases.

Lets LLMs query AgBioData member databases (SoyBase, Ensembl Plants, GRIN,
EVA, Ensembl Compara orthologs and others) through federated, real API calls.

Subpackages:
- adapters: one client per upstream database
- core: entity models and cross-database ID mapping
- tools: federated BLAST, enrichment and expression analysis
- api: optional FastAPI REST wrapper
"""

__version__ = "0.2.0"
__version_info__ = tuple(int(x) for x in __version__.split("."))
__license__ = "MIT"
__url__ = "https://github.com/adamjohnwright/agbiodata-mcp"

from .core.entities import Accession, Entity, Gene, Phenotype, Variant

__all__ = [
    "__version__",
    "__version_info__",
    "__license__",
    "__url__",
    "Entity",
    "Gene",
    "Variant",
    "Accession",
    "Phenotype",
]
