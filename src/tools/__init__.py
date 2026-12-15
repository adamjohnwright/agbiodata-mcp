"""
Federated Tool Execution for AgBioData MPC.

This module enables running analysis tools across multiple databases
in a privacy-preserving federated manner.

Supported tool types:
- BLAST sequence search
- GO/Pathway enrichment analysis
- Gene expression comparison
- Ortholog/homolog finding

Architecture:
1. User submits analysis request (e.g., "enrich this gene list")
2. MPC determines which databases have relevant data
3. Each database runs its local tools
4. Results are aggregated (with privacy controls)
"""

from .registry import ToolRegistry, Tool, ToolCategory
from .blast import FederatedBLAST
from .enrichment import FederatedEnrichment
from .expression import FederatedExpression

__all__ = [
    "ToolRegistry",
    "Tool",
    "ToolCategory",
    "FederatedBLAST",
    "FederatedEnrichment",
    "FederatedExpression",
]
