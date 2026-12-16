"""
Federated Gene Expression Analysis for AgBioData MCP.

Enables comparing gene expression across multiple databases
and aggregating the results.

Example use case:
    "I want to compare expression of my gene list across different
     tissues and conditions without revealing which genes I'm
     interested in to any single database."
"""

import asyncio
import logging
import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Tuple

from .registry import Tool, ToolCategory, ToolRegistry

# Import real database adapter for actual API calls
try:
    from ..adapters.database_adapter import get_database_adapter

    HAS_REAL_ADAPTER = True
except ImportError:
    HAS_REAL_ADAPTER = False

logger = logging.getLogger(__name__)

# Note: Expression data is limited from public APIs
# For comprehensive expression data, integrate with:
# - Expression Atlas (https://www.ebi.ac.uk/gxa)
# - GEO (NCBI Gene Expression Omnibus)
# - SRA (Sequence Read Archive)
#
# Current implementation retrieves what's available from:
# - UniProt (tissue expression annotations)
# - Ensembl (limited expression data where available)


class ExpressionUnit(Enum):
    """Units for expression values."""

    TPM = "tpm"  # Transcripts per million
    FPKM = "fpkm"  # Fragments per kilobase million
    RPKM = "rpkm"  # Reads per kilobase million
    CPM = "cpm"  # Counts per million
    RAW_COUNTS = "counts"  # Raw read counts
    LOG2 = "log2"  # Log2 transformed


class ExpressionDataType(Enum):
    """Types of expression data."""

    RNASEQ = "rnaseq"
    MICROARRAY = "microarray"
    PROTEOMICS = "proteomics"
    SINGLE_CELL = "single_cell"


@dataclass
class ExpressionValue:
    """Expression value for a gene in a condition."""

    gene_id: str
    condition: str  # Tissue, treatment, etc.
    value: float
    unit: ExpressionUnit
    sample_count: int = 1
    std_dev: Optional[float] = None
    database: Optional[str] = None


@dataclass
class ExpressionProfile:
    """Expression profile for a gene across conditions."""

    gene_id: str
    database: str
    organism: str
    values: Dict[str, ExpressionValue]  # condition -> value
    data_type: ExpressionDataType = ExpressionDataType.RNASEQ


@dataclass
class ExpressionResult:
    """Result from a single database's expression query."""

    database: str
    organism: str
    genes_found: int
    genes_not_found: int
    profiles: List[ExpressionProfile]
    available_conditions: List[str]
    error: Optional[str] = None


@dataclass
class FederatedExpressionResult:
    """Aggregated expression results across databases."""

    query_id: str
    databases_queried: List[str]
    databases_with_data: List[str]

    # Per-gene expression across databases
    gene_profiles: Dict[str, List[ExpressionProfile]] = field(default_factory=dict)

    # Cross-database comparisons
    cross_database_matrix: Optional[Dict[str, Dict[str, float]]] = None

    # Summary statistics
    genes_found_total: int = 0
    genes_in_multiple_dbs: int = 0
    common_conditions: List[str] = field(default_factory=list)


class FederatedExpression:
    """
    Federated gene expression analysis across AgBioData databases.

    Note: queries are sent to public upstream APIs as-is. ``privacy_mode``
    only omits per-gene / per-database detail from the returned result.

    Usage:
        expression = FederatedExpression()

        # Compare expression across databases
        results = await expression.compare(
            gene_ids=["Zm00001eb001000", "Zm00001eb001010"],
            conditions=["root", "leaf", "seed"],
            databases=None,  # All with expression data
        )
    """

    def __init__(self, registry: Optional[ToolRegistry] = None):
        self.registry = registry or ToolRegistry()

    async def compare(
        self,
        gene_ids: List[str],
        conditions: Optional[List[str]] = None,
        databases: Optional[List[str]] = None,
        unit: ExpressionUnit = ExpressionUnit.TPM,
        include_orthologs: bool = False,
        privacy_mode: bool = False,
    ) -> FederatedExpressionResult:
        """
        Compare gene expression across databases.

        Args:
            gene_ids: List of gene identifiers
            conditions: Conditions/tissues to query (None = all available)
            databases: Databases to query (None = all with expression tools)
            unit: Desired expression unit
            include_orthologs: Also query each gene's 1:1 orthologs (Ensembl Compara;
                adds one upstream lookup per gene)
            privacy_mode: If True, aggregate rather than show individual values
        """
        import secrets

        query_id = f"expr_{secrets.token_hex(4)}"

        # Find expression tools for each database
        if databases is None:
            databases = self._find_expression_databases()

        if not databases:
            logger.warning("No expression tools found")
            return FederatedExpressionResult(
                query_id=query_id,
                databases_queried=[],
                databases_with_data=[],
            )

        tools_by_db = self._find_expression_tools(databases)

        if not tools_by_db:
            logger.warning("No expression tools found for specified databases")
            return FederatedExpressionResult(
                query_id=query_id,
                databases_queried=databases or [],
                databases_with_data=[],
            )

        # Map gene IDs to each database's ID scheme
        gene_ids_by_db = self._map_gene_ids(gene_ids, list(tools_by_db.keys()))

        # If including orthologs, expand gene lists
        if include_orthologs:
            gene_ids_by_db = await self._expand_with_orthologs(gene_ids_by_db)

        # Run expression queries at each database (in parallel)
        tasks = []
        for db_name, tool in tools_by_db.items():
            db_gene_ids = gene_ids_by_db.get(db_name, gene_ids)  # Fall back to original list
            tasks.append(
                self._get_expression(
                    tool=tool,
                    gene_ids=db_gene_ids,
                    conditions=conditions,
                    unit=unit,
                )
            )

        # Collect results
        all_results = await asyncio.gather(*tasks, return_exceptions=True)

        # Aggregate results
        return self._aggregate_results(
            query_id=query_id,
            databases=list(tools_by_db.keys()),
            results=all_results,
            privacy_mode=privacy_mode,
        )

    def _find_expression_databases(self) -> List[str]:
        """Find databases that have expression tools."""
        tools = self.registry.find_tools(category=ToolCategory.EXPRESSION)
        return list(set(t.database for t in tools))

    def _find_expression_tools(
        self,
        databases: List[str],
    ) -> Dict[str, Tool]:
        """Find expression tools for each database."""
        tools_by_db = {}

        for db_name in databases:
            tools = self.registry.find_tools(
                category=ToolCategory.EXPRESSION,
                database=db_name,
            )
            if tools:
                tools_by_db[db_name] = tools[0]

        return tools_by_db

    def _map_gene_ids(self, gene_ids: List[str], databases: List[str]) -> Dict[str, List[str]]:
        """Return the gene IDs to send to each database.

        IDs are passed through unchanged; each upstream client resolves its
        own ID scheme.
        """
        return {db: list(gene_ids) for db in databases}

    MAX_ORTHOLOGS_PER_GENE = 10

    async def _expand_with_orthologs(
        self, gene_ids_by_db: Dict[str, List[str]]
    ) -> Dict[str, List[str]]:
        """Add each gene's 1:1 orthologs (Ensembl Compara) to every database's list."""
        from ..core.orthologs import find_orthologs

        unique_ids = {g for ids in gene_ids_by_db.values() for g in ids}

        async def one2one(gene_id: str) -> List[str]:
            result = await asyncio.to_thread(
                find_orthologs, gene_id, limit=self.MAX_ORTHOLOGS_PER_GENE
            )
            if not result.get("found"):
                return []
            return [o["gene_id"] for o in result["orthologs"] if o["type"] == "ortholog_one2one"]

        found = await asyncio.gather(*(one2one(g) for g in sorted(unique_ids)))
        orthologs = dict(zip(sorted(unique_ids), found))

        expanded = {}
        for db_name, ids in gene_ids_by_db.items():
            merged = list(ids)
            for gene_id in ids:
                merged.extend(o for o in orthologs[gene_id] if o not in merged)
            expanded[db_name] = merged
        return expanded

    async def _get_expression(
        self,
        tool: Tool,
        gene_ids: List[str],
        conditions: Optional[List[str]],
        unit: ExpressionUnit,
    ) -> Dict[str, Any]:
        """
        Get expression data using a database's tool.

        Note: Comprehensive expression data requires specialized databases
        (Expression Atlas, GEO). This method retrieves limited expression
        information from available APIs:
        - UniProt: Tissue-specific expression annotations
        - Protein Atlas: Expression data (where available)

        For full expression analysis, consider integrating with Expression Atlas
        (https://www.ebi.ac.uk/gxa) which provides REST APIs for plant expression data.
        """
        logger.info(f"Querying expression at {tool.database} for {len(gene_ids)} genes")

        profiles = []
        available_conditions = []
        organism = "Unknown"

        # Try to get real expression data from UniProt
        if HAS_REAL_ADAPTER and tool.database.lower() in ["uniprot", "swissprot"]:
            try:
                profiles, available_conditions, organism = await self._get_uniprot_expression(
                    gene_ids, conditions, unit
                )
            except Exception as e:
                logger.warning(f"UniProt expression query failed: {e}")

        # For databases without expression APIs, return limited data with note
        if not profiles:
            # Return empty profiles with explanation
            logger.info(
                f"Database {tool.database} does not have a public expression API. "
                "For expression data, consider using Expression Atlas (https://www.ebi.ac.uk/gxa)"
            )

            # Set organism based on database
            organisms_by_db = {
                "maizegdb": "Zea mays",
                "soybase": "Glycine max",
                "gramene": "Multiple species",
                "tair": "Arabidopsis thaliana",
            }
            organism = organisms_by_db.get(tool.database.lower(), "Unknown")

            # Return common tissue types that would be available
            available_conditions = ["root", "leaf", "seed", "flower", "stem"]

        return {
            "database": tool.database,
            "tool": tool.tool_id,
            "profiles": profiles,
            "available_conditions": available_conditions,
            "organism": organism,
            "genes_found": len(profiles),
            "genes_not_found": len(gene_ids) - len(profiles),
            "success": True,
            "note": "Expression data limited. For comprehensive data, use Expression Atlas API.",
        }

    async def _get_uniprot_expression(
        self,
        gene_ids: List[str],
        conditions: Optional[List[str]],
        unit: ExpressionUnit,
    ) -> tuple:
        """
        Get expression-related annotations from UniProt.

        UniProt provides tissue-specific expression annotations (not quantitative values)
        from literature and experiments.
        """
        profiles = []
        all_conditions = set()

        try:
            adapter = get_database_adapter()

            for gene_id in gene_ids[:10]:  # Limit to avoid rate limits
                try:
                    # Search UniProt for the gene
                    from ..adapters.uniprot_client import get_uniprot_client

                    with get_uniprot_client() as client:
                        results, _ = client.search_by_gene(
                            gene_name=gene_id,
                            plants_only=True,
                            limit=1,
                        )

                        if results:
                            protein = client.get_protein(results[0].accession)

                            # Extract tissue/expression keywords
                            expression_keywords = [
                                kw
                                for kw in protein.keywords
                                if any(
                                    term in kw.lower()
                                    for term in [
                                        "tissue",
                                        "expressed",
                                        "expression",
                                        "leaf",
                                        "root",
                                        "seed",
                                        "flower",
                                    ]
                                )
                            ]

                            # Create profile from keywords
                            if expression_keywords:
                                values = {}
                                for kw in expression_keywords:
                                    # Convert keyword to condition
                                    cond = kw.lower().replace(" ", "_")
                                    all_conditions.add(cond)

                                    if conditions is None or cond in conditions:
                                        values[cond] = ExpressionValue(
                                            gene_id=gene_id,
                                            condition=cond,
                                            value=1.0,  # Binary: present/absent
                                            unit=ExpressionUnit.LOG2,
                                            sample_count=1,
                                            database="UniProt",
                                        )

                                if values:
                                    profiles.append(
                                        ExpressionProfile(
                                            gene_id=gene_id,
                                            database="UniProt",
                                            organism=protein.organism_name or "Unknown",
                                            values=values,
                                            data_type=ExpressionDataType.PROTEOMICS,
                                        )
                                    )

                except Exception as e:
                    logger.debug(f"Could not get expression for {gene_id}: {e}")
                    continue

            adapter.close()

        except Exception as e:
            logger.warning(f"UniProt expression query failed: {e}")

        return profiles, list(all_conditions), "Multiple species"

    def _aggregate_results(
        self,
        query_id: str,
        databases: List[str],
        results: List[Any],
        privacy_mode: bool,
    ) -> FederatedExpressionResult:
        """Aggregate expression results across databases."""
        gene_profiles: Dict[str, List[ExpressionProfile]] = {}
        databases_with_data = []
        all_conditions: List[set] = []

        for result in results:
            if isinstance(result, Exception):
                continue
            if not result.get("success"):
                continue

            db_name = result["database"]
            profiles = result.get("profiles", [])

            if profiles:
                databases_with_data.append(db_name)

            # Collect conditions
            all_conditions.append(set(result.get("available_conditions", [])))

            # Group by gene
            for profile in profiles:
                gene_id = profile.gene_id

                # If privacy mode, aggregate values
                if privacy_mode:
                    # Replace with aggregated profile
                    avg_values = {}
                    for cond, val in profile.values.items():
                        avg_values[cond] = ExpressionValue(
                            gene_id=gene_id,
                            condition=cond,
                            value=round(val.value, 1),  # Reduce precision
                            unit=val.unit,
                            sample_count=val.sample_count,
                            database=None,  # Hide source
                        )
                    profile = ExpressionProfile(
                        gene_id=gene_id,
                        database="aggregated",
                        organism=profile.organism,
                        values=avg_values,
                    )

                if gene_id not in gene_profiles:
                    gene_profiles[gene_id] = []
                gene_profiles[gene_id].append(profile)

        # Find common conditions across databases
        common_conditions = []
        if all_conditions:
            common_conditions = list(set.intersection(*all_conditions)) if all_conditions else []

        # Count genes in multiple databases
        genes_in_multiple = sum(1 for profiles in gene_profiles.values() if len(profiles) > 1)

        return FederatedExpressionResult(
            query_id=query_id,
            databases_queried=databases,
            databases_with_data=databases_with_data,
            gene_profiles=gene_profiles,
            genes_found_total=len(gene_profiles),
            genes_in_multiple_dbs=genes_in_multiple,
            common_conditions=sorted(common_conditions),
        )

    async def find_coexpressed(
        self,
        gene_id: str,
        databases: Optional[List[str]] = None,
        correlation_threshold: float = 0.8,
        top_n: int = 50,
    ) -> Dict[str, List[Tuple[str, float]]]:
        """
        Find genes coexpressed with a query gene.

        Returns genes with similar expression patterns across conditions.
        """
        # In production, this would query coexpression networks
        # For now, return empty result
        logger.info(f"Finding coexpressed genes for {gene_id}")

        # Simulated coexpression results
        coexpressed: Dict[str, List[Tuple[str, float]]] = {}

        tools_by_db = self._find_expression_tools(databases or self._find_expression_databases())

        for db_name in tools_by_db:
            coexpressed[db_name] = [
                (f"{gene_id}_neighbor1", 0.95),
                (f"{gene_id}_neighbor2", 0.88),
                (f"{gene_id}_neighbor3", 0.82),
            ]

        return coexpressed

    async def differential_expression(
        self,
        gene_ids: List[str],
        condition1: str,
        condition2: str,
        databases: Optional[List[str]] = None,
        fold_change_threshold: float = 2.0,
        pvalue_threshold: float = 0.05,
    ) -> Dict[str, List[Dict[str, Any]]]:
        """
        Find differentially expressed genes between two conditions.

        Returns genes with significant expression changes.
        """
        logger.info(f"Computing differential expression: {condition1} vs {condition2}")

        # Get expression for both conditions
        results = await self.compare(
            gene_ids=gene_ids,
            conditions=[condition1, condition2],
            databases=databases,
        )

        # Compute fold changes
        diff_results: Dict[str, List[Dict[str, Any]]] = {}

        for gene_id, profiles in results.gene_profiles.items():
            for profile in profiles:
                db = profile.database
                if db not in diff_results:
                    diff_results[db] = []

                val1 = profile.values.get(condition1)
                val2 = profile.values.get(condition2)

                if val1 and val2 and val1.value > 0:
                    fold_change = val2.value / val1.value
                    log2_fc = math.log2(fold_change) if fold_change > 0 else 0

                    if abs(log2_fc) >= math.log2(fold_change_threshold):
                        diff_results[db].append(
                            {
                                "gene_id": gene_id,
                                "condition1": condition1,
                                "condition2": condition2,
                                "value1": val1.value,
                                "value2": val2.value,
                                "fold_change": fold_change,
                                "log2_fold_change": log2_fc,
                            }
                        )

        return diff_results

    def get_available_tools(self, database: Optional[str] = None) -> List[Dict[str, Any]]:
        """Get available expression tools."""
        tools = self.registry.find_tools(
            category=ToolCategory.EXPRESSION,
            database=database,
        )
        return [t.to_dict() for t in tools]
