"""
Tests for Tool Registry and Federated Tools.

Tests the ToolRegistry, FederatedBLAST, and FederatedEnrichment classes.
"""

import pytest
import asyncio
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.tools.registry import (
    ToolCategory,
    ToolEndpoint,
    Tool,
    ToolRegistry,
    KNOWN_TOOLS,
)
from src.tools.blast import (
    BlastProgram,
    BlastDatabase,
    BlastHit,
    BlastResult,
    FederatedBlastResult,
    FederatedBLAST,
)
from src.tools.enrichment import (
    EnrichmentType,
    EnrichmentResult,
    FederatedEnrichmentResult,
    FederatedEnrichment,
)
from src.core.mpc_node import MPCHub
from src.core.entities import Gene, Organism


class TestToolCategory:
    """Tests for ToolCategory enum."""

    def test_all_categories_have_values(self):
        """Test that all categories have string values."""
        for category in ToolCategory:
            assert isinstance(category.value, str)
            assert len(category.value) > 0

    def test_expected_categories_exist(self):
        """Test that expected categories exist."""
        expected = ["blast", "enrichment", "expression", "pathway", "qtl"]
        category_values = [c.value for c in ToolCategory]
        for exp in expected:
            assert exp in category_values


class TestToolEndpoint:
    """Tests for ToolEndpoint dataclass."""

    def test_endpoint_creation(self):
        """Test creating a tool endpoint."""
        endpoint = ToolEndpoint(url="https://example.com/api")
        assert endpoint.url == "https://example.com/api"
        assert endpoint.method == "POST"  # Default
        assert endpoint.auth_required is False
        assert endpoint.rate_limit == 10
        assert endpoint.timeout_seconds == 300

    def test_endpoint_custom_values(self):
        """Test endpoint with custom values."""
        endpoint = ToolEndpoint(
            url="https://example.com/api",
            method="GET",
            auth_required=True,
            rate_limit=5,
            timeout_seconds=60
        )
        assert endpoint.method == "GET"
        assert endpoint.auth_required is True
        assert endpoint.rate_limit == 5
        assert endpoint.timeout_seconds == 60


class TestTool:
    """Tests for Tool dataclass."""

    def test_tool_creation(self):
        """Test creating a tool."""
        tool = Tool(
            tool_id="test_blast",
            name="Test BLAST",
            category=ToolCategory.BLAST,
            database="TestDB",
            description="A test BLAST tool"
        )
        assert tool.tool_id == "test_blast"
        assert tool.category == ToolCategory.BLAST
        assert tool.database == "TestDB"

    def test_tool_with_endpoint(self):
        """Test tool with endpoint."""
        endpoint = ToolEndpoint(url="https://example.com/blast")
        tool = Tool(
            tool_id="test_blast",
            name="Test BLAST",
            category=ToolCategory.BLAST,
            database="TestDB",
            description="A test BLAST tool",
            endpoint=endpoint
        )
        assert tool.endpoint.url == "https://example.com/blast"

    def test_tool_with_organisms(self):
        """Test tool with organism list."""
        tool = Tool(
            tool_id="test_blast",
            name="Test BLAST",
            category=ToolCategory.BLAST,
            database="TestDB",
            description="A test BLAST tool",
            organisms=["Zea mays", "Glycine max"]
        )
        assert "Zea mays" in tool.organisms
        assert "Glycine max" in tool.organisms

    def test_tool_to_dict(self):
        """Test tool serialization to dict."""
        tool = Tool(
            tool_id="test_blast",
            name="Test BLAST",
            category=ToolCategory.BLAST,
            database="TestDB",
            description="A test BLAST tool",
            input_types=["sequence"],
            output_types=["blast_hits"],
            organisms=["Zea mays"]
        )
        d = tool.to_dict()

        assert d["tool_id"] == "test_blast"
        assert d["category"] == "blast"
        assert d["database"] == "TestDB"
        assert d["input_types"] == ["sequence"]
        assert d["organisms"] == ["Zea mays"]


class TestToolRegistry:
    """Tests for ToolRegistry class."""

    def test_registry_with_defaults(self):
        """Test registry loads default tools."""
        registry = ToolRegistry(load_defaults=True)
        summary = registry.get_tools_summary()

        assert summary["total_tools"] > 0
        assert len(summary["by_category"]) > 0
        assert len(summary["by_database"]) > 0

    def test_registry_without_defaults(self):
        """Test registry without defaults is empty."""
        registry = ToolRegistry(load_defaults=False)
        summary = registry.get_tools_summary()

        assert summary["total_tools"] == 0

    def test_register_tool(self):
        """Test registering a custom tool."""
        registry = ToolRegistry(load_defaults=False)
        tool = Tool(
            tool_id="custom_tool",
            name="Custom Tool",
            category=ToolCategory.BLAST,
            database="CustomDB",
            description="A custom tool"
        )
        registry.register(tool)

        assert registry.get("custom_tool") is not None
        assert registry.get("custom_tool").name == "Custom Tool"

    def test_get_nonexistent_tool(self):
        """Test getting a tool that doesn't exist."""
        registry = ToolRegistry(load_defaults=False)
        assert registry.get("nonexistent") is None

    def test_find_tools_by_category(self):
        """Test finding tools by category."""
        registry = ToolRegistry(load_defaults=True)
        blast_tools = registry.find_tools(category=ToolCategory.BLAST)

        assert len(blast_tools) > 0
        assert all(t.category == ToolCategory.BLAST for t in blast_tools)

    def test_find_tools_by_database(self):
        """Test finding tools by database."""
        registry = ToolRegistry(load_defaults=True)
        maize_tools = registry.find_tools(database="MaizeGDB")

        assert len(maize_tools) > 0
        assert all(t.database == "MaizeGDB" for t in maize_tools)

    def test_find_tools_by_organism(self):
        """Test finding tools by organism."""
        registry = ToolRegistry(load_defaults=True)
        maize_tools = registry.find_tools(organism="Zea mays")

        assert len(maize_tools) > 0
        for tool in maize_tools:
            assert "Zea mays" in tool.organisms or "multi" in tool.organisms

    def test_find_tools_by_input_type(self):
        """Test finding tools by input type."""
        registry = ToolRegistry(load_defaults=True)
        sequence_tools = registry.find_tools(input_type="sequence")

        assert len(sequence_tools) > 0
        for tool in sequence_tools:
            assert "sequence" in tool.input_types

    def test_find_tools_combined_filters(self):
        """Test finding tools with combined filters."""
        registry = ToolRegistry(load_defaults=True)
        tools = registry.find_tools(
            category=ToolCategory.BLAST,
            organism="Zea mays"
        )

        for tool in tools:
            assert tool.category == ToolCategory.BLAST
            assert "Zea mays" in tool.organisms or "multi" in tool.organisms

    def test_list_categories(self):
        """Test listing all categories."""
        registry = ToolRegistry(load_defaults=True)
        categories = registry.list_categories()

        assert len(categories) > 0
        assert "blast" in categories
        assert "enrichment" in categories

    def test_list_databases(self):
        """Test listing all databases."""
        registry = ToolRegistry(load_defaults=True)
        databases = registry.list_databases()

        assert len(databases) > 0
        assert "MaizeGDB" in databases
        assert "SoyBase" in databases


class TestKnownTools:
    """Tests for the KNOWN_TOOLS list."""

    def test_known_tools_not_empty(self):
        """Test that KNOWN_TOOLS has entries."""
        assert len(KNOWN_TOOLS) > 0

    def test_all_known_tools_valid(self):
        """Test that all known tools have required fields."""
        for tool in KNOWN_TOOLS:
            assert tool.tool_id is not None
            assert tool.name is not None
            assert tool.category is not None
            assert tool.database is not None
            assert tool.description is not None

    def test_known_tools_have_unique_ids(self):
        """Test that all tool IDs are unique."""
        tool_ids = [t.tool_id for t in KNOWN_TOOLS]
        assert len(tool_ids) == len(set(tool_ids))

    def test_blast_tools_have_sequence_input(self):
        """Test that BLAST tools accept sequence input."""
        blast_tools = [t for t in KNOWN_TOOLS if t.category == ToolCategory.BLAST]
        for tool in blast_tools:
            assert "sequence" in tool.input_types

    def test_enrichment_tools_have_gene_list_input(self):
        """Test that enrichment tools accept gene list input."""
        enrichment_tools = [t for t in KNOWN_TOOLS if t.category == ToolCategory.ENRICHMENT]
        for tool in enrichment_tools:
            assert "gene_list" in tool.input_types


class TestBlastProgram:
    """Tests for BlastProgram enum."""

    def test_blast_programs_exist(self):
        """Test expected BLAST programs exist."""
        assert BlastProgram.BLASTN.value == "blastn"
        assert BlastProgram.BLASTP.value == "blastp"
        assert BlastProgram.BLASTX.value == "blastx"
        assert BlastProgram.TBLASTN.value == "tblastn"
        assert BlastProgram.TBLASTX.value == "tblastx"


class TestBlastHit:
    """Tests for BlastHit dataclass."""

    def test_blast_hit_creation(self):
        """Test creating a BLAST hit."""
        hit = BlastHit(
            database="TestDB",
            subject_id="SEQ001",
            subject_description="Test sequence",
            identity=95.5,
            alignment_length=100,
            mismatches=5,
            gap_opens=0,
            query_start=1,
            query_end=100,
            subject_start=1,
            subject_end=100,
            evalue=1e-50,
            bit_score=200.0
        )
        assert hit.database == "TestDB"
        assert hit.identity == 95.5
        assert hit.evalue == 1e-50


class TestFederatedBLAST:
    """Tests for FederatedBLAST class."""

    @pytest.fixture
    def blast(self):
        """Create FederatedBLAST instance."""
        hub = MPCHub()
        return FederatedBLAST(hub)

    def test_get_available_databases(self, blast):
        """Test getting available databases."""
        databases = blast.get_available_databases()
        assert len(databases) > 0

        # Check structure
        for db in databases:
            assert "database" in db
            assert "organisms" in db
            assert "tool_id" in db

    def test_get_available_databases_includes_maizegdb(self, blast):
        """Test that MaizeGDB is in available databases."""
        databases = blast.get_available_databases()
        db_names = [d["database"] for d in databases]
        assert "MaizeGDB" in db_names

    @pytest.mark.asyncio
    async def test_search_basic(self, blast):
        """Test basic BLAST search."""
        query = "ATGGCGATCGATCGATCGATCG"

        result = await blast.search(
            query_sequence=query,
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB"],
            evalue_threshold=1e-5
        )

        assert isinstance(result, FederatedBlastResult)
        assert result.program == BlastProgram.BLASTN
        assert "MaizeGDB" in result.databases_queried

    @pytest.mark.asyncio
    async def test_search_multiple_databases(self, blast):
        """Test BLAST search across multiple databases."""
        query = "ATGGCGATCGATCGATCGATCG"

        result = await blast.search(
            query_sequence=query,
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB", "SoyBase"],
            evalue_threshold=1e-5
        )

        assert len(result.databases_queried) == 2

    @pytest.mark.asyncio
    async def test_search_with_identity_filter(self, blast):
        """Test BLAST search with identity threshold."""
        query = "ATGGCGATCGATCGATCGATCG"

        result = await blast.search(
            query_sequence=query,
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB"],
            identity_threshold=90.0
        )

        # All hits should meet identity threshold
        for hit in result.top_hits:
            assert hit.identity >= 90.0

    @pytest.mark.asyncio
    async def test_search_privacy_mode(self, blast):
        """Test BLAST search in privacy mode."""
        query = "ATGGCGATCGATCGATCGATCG"

        result = await blast.search(
            query_sequence=query,
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB"],
            privacy_mode=True
        )

        # Privacy mode should not include per-database results
        assert result.per_database == {}

    @pytest.mark.asyncio
    async def test_search_all_databases(self, blast):
        """Test BLAST search with no database filter."""
        query = "ATGGCGATCGATCGATCGATCG"

        result = await blast.search(
            query_sequence=query,
            program=BlastProgram.BLASTN,
            databases=None  # All databases
        )

        assert len(result.databases_queried) > 0


class TestEnrichmentType:
    """Tests for EnrichmentType enum."""

    def test_enrichment_types_exist(self):
        """Test expected enrichment types exist."""
        assert EnrichmentType.GO_BIOLOGICAL_PROCESS.value == "go_bp"
        assert EnrichmentType.GO_MOLECULAR_FUNCTION.value == "go_mf"
        assert EnrichmentType.GO_CELLULAR_COMPONENT.value == "go_cc"
        assert EnrichmentType.PATHWAY.value == "pathway"
        assert EnrichmentType.GENE_FAMILY.value == "gene_family"


class TestEnrichmentResult:
    """Tests for EnrichmentResult dataclass."""

    def test_enrichment_result_creation(self):
        """Test creating an enrichment result."""
        result = EnrichmentResult(
            database="TestDB",
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            term_id="GO:0009414",
            term_name="response to water deprivation",
            p_value=0.001,
            adjusted_p_value=0.01,
            gene_count=10,
            background_count=100,
            fold_enrichment=5.0
        )
        assert result.term_id == "GO:0009414"
        assert result.p_value == 0.001


class TestFederatedEnrichment:
    """Tests for FederatedEnrichment class."""

    @pytest.fixture
    def enrichment(self):
        """Create FederatedEnrichment instance."""
        hub = MPCHub()
        return FederatedEnrichment(hub)

    def test_get_available_tools(self, enrichment):
        """Test getting available enrichment tools."""
        tools = enrichment.get_available_tools()
        assert len(tools) > 0

        # Check structure
        for tool in tools:
            assert "tool_id" in tool
            assert "category" in tool
            assert tool["category"] == "enrichment"

    def test_get_available_tools_by_database(self, enrichment):
        """Test getting enrichment tools for specific database."""
        tools = enrichment.get_available_tools(database="MaizeGDB")

        for tool in tools:
            assert tool["database"] == "MaizeGDB"

    @pytest.mark.asyncio
    async def test_analyze_basic(self, enrichment):
        """Test basic enrichment analysis."""
        gene_ids = ["Zm00001eb001000", "Zm00001eb001010", "Zm00001eb001020"]

        result = await enrichment.analyze(
            gene_ids=gene_ids,
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            databases=["MaizeGDB"]
        )

        assert isinstance(result, FederatedEnrichmentResult)
        assert result.enrichment_type == EnrichmentType.GO_BIOLOGICAL_PROCESS

    @pytest.mark.asyncio
    async def test_analyze_multiple_databases(self, enrichment):
        """Test enrichment analysis across multiple databases."""
        gene_ids = ["GENE001", "GENE002", "GENE003"]

        result = await enrichment.analyze(
            gene_ids=gene_ids,
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            databases=["MaizeGDB", "Gramene"]
        )

        assert len(result.databases_queried) == 2

    @pytest.mark.asyncio
    async def test_analyze_pathway_enrichment(self, enrichment):
        """Test pathway enrichment analysis."""
        gene_ids = ["GENE001", "GENE002", "GENE003"]

        result = await enrichment.analyze(
            gene_ids=gene_ids,
            enrichment_type=EnrichmentType.PATHWAY,
            databases=["SoyBase"]
        )

        assert result.enrichment_type == EnrichmentType.PATHWAY

    @pytest.mark.asyncio
    async def test_analyze_privacy_mode(self, enrichment):
        """Test enrichment analysis in privacy mode."""
        gene_ids = ["GENE001", "GENE002"]

        result = await enrichment.analyze(
            gene_ids=gene_ids,
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            databases=["MaizeGDB"],
            privacy_mode=True
        )

        # Privacy mode should not include per-database results
        assert result.per_database == {}

    @pytest.mark.asyncio
    async def test_analyze_returns_top_terms(self, enrichment):
        """Test that analysis returns top enriched terms."""
        gene_ids = ["GENE001", "GENE002", "GENE003"]

        result = await enrichment.analyze(
            gene_ids=gene_ids,
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            databases=["MaizeGDB"]
        )

        # Should have top terms
        assert isinstance(result.top_terms, list)

        # Check term structure
        if result.top_terms:
            term = result.top_terms[0]
            assert "term_id" in term
            assert "term_name" in term
            assert "combined_p_value" in term


class TestIntegration:
    """Integration tests for tools with MPC hub."""

    @pytest.fixture
    def hub_with_data(self):
        """Create hub with sample data."""
        hub = MPCHub()

        maize_genes = [
            Gene(identifier="Zm00001eb001000", source_database="MaizeGDB", organism=Organism.MAIZE),
            Gene(identifier="Zm00001eb001010", source_database="MaizeGDB", organism=Organism.MAIZE),
            Gene(identifier="SHARED_GENE", source_database="MaizeGDB", organism=Organism.MAIZE),
        ]
        hub.ingest_database("MaizeGDB", maize_genes)

        soy_genes = [
            Gene(identifier="Glyma.01G000100", source_database="SoyBase", organism=Organism.SOYBEAN),
            Gene(identifier="SHARED_GENE", source_database="SoyBase", organism=Organism.SOYBEAN),
        ]
        hub.ingest_database("SoyBase", soy_genes)

        return hub

    @pytest.mark.asyncio
    async def test_blast_with_hub(self, hub_with_data):
        """Test BLAST search with MPC hub."""
        blast = FederatedBLAST(hub_with_data)

        result = await blast.search(
            query_sequence="ATGGCGATCGATCG",
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB"]
        )

        assert result is not None

    @pytest.mark.asyncio
    async def test_enrichment_with_hub(self, hub_with_data):
        """Test enrichment with MPC hub."""
        enrichment = FederatedEnrichment(hub_with_data)

        result = await enrichment.analyze(
            gene_ids=["Zm00001eb001000", "Zm00001eb001010"],
            databases=["MaizeGDB"]
        )

        assert result is not None


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
