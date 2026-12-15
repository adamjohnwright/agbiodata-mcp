"""
Tests for MPC Hub and queries.
"""

import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.mpc_node import MPCHub, MPCNode, Query, QueryType
from src.core.entities import Gene, Variant, EntityType, Organism


class TestMPCNode:
    """Tests for MPCNode class."""

    def test_node_creation(self):
        """Test creating MPC nodes."""
        node0 = MPCNode(party_id=0)
        node1 = MPCNode(party_id=1)
        node2 = MPCNode(party_id=2)

        assert node0.party_id == 0
        assert node1.party_id == 1
        assert node2.party_id == 2

    def test_invalid_party_id(self):
        """Test that invalid party ID raises error."""
        with pytest.raises(ValueError):
            MPCNode(party_id=3)
        with pytest.raises(ValueError):
            MPCNode(party_id=-1)


class TestMPCHub:
    """Tests for MPCHub class."""

    @pytest.fixture
    def hub_with_data(self):
        """Create a hub with sample data."""
        hub = MPCHub()

        # Database 1: Maize genes
        maize_genes = [
            Gene(identifier="Zm00001eb000010", source_database="MaizeGDB", organism=Organism.MAIZE),
            Gene(identifier="Zm00001eb000020", source_database="MaizeGDB", organism=Organism.MAIZE),
            Gene(identifier="SHARED_GENE_001", source_database="MaizeGDB", organism=Organism.MAIZE),
        ]
        hub.ingest_database("MaizeGDB", maize_genes)

        # Database 2: Soy genes
        soy_genes = [
            Gene(identifier="Glyma.01G000100", source_database="SoyBase", organism=Organism.SOYBEAN),
            Gene(identifier="Glyma.01G000200", source_database="SoyBase", organism=Organism.SOYBEAN),
            Gene(identifier="SHARED_GENE_001", source_database="SoyBase", organism=Organism.SOYBEAN),
        ]
        hub.ingest_database("SoyBase", soy_genes)

        return hub

    def test_hub_creation(self):
        """Test creating MPC hub."""
        hub = MPCHub()
        assert len(hub.nodes) == 3
        assert hub.get_databases() == []

    def test_ingest_database(self):
        """Test ingesting a database."""
        hub = MPCHub()
        genes = [
            Gene(identifier="GENE001", source_database="TestDB"),
            Gene(identifier="GENE002", source_database="TestDB"),
        ]
        count = hub.ingest_database("TestDB", genes)

        assert count == 2
        assert "TestDB" in hub.get_databases()
        assert hub.get_database_size("TestDB") == 2

    def test_psi_exists_found(self, hub_with_data):
        """Test existence query for existing entity."""
        result = hub_with_data.exists("Zm00001eb000010", "MaizeGDB")
        assert result is True

    def test_psi_exists_not_found(self, hub_with_data):
        """Test existence query for non-existing entity."""
        result = hub_with_data.exists("FAKE_GENE", "MaizeGDB")
        assert result is False

    def test_psi_exists_wrong_database(self, hub_with_data):
        """Test existence query for entity in wrong database."""
        # Maize gene should not be in SoyBase
        result = hub_with_data.exists("Zm00001eb000010", "SoyBase")
        assert result is False

    def test_count_databases(self, hub_with_data):
        """Test counting databases with entity."""
        # Shared gene should be in 2 databases
        count = hub_with_data.count_databases("SHARED_GENE_001")
        assert count == 2

        # Maize-only gene should be in 1 database
        count = hub_with_data.count_databases("Zm00001eb000010")
        assert count == 1

    def test_intersection_size(self, hub_with_data):
        """Test intersection size between databases."""
        size = hub_with_data.intersection_size("MaizeGDB", "SoyBase")
        assert size == 1  # Only SHARED_GENE_001

    def test_find_shared_entities(self, hub_with_data):
        """Test finding shared entities."""
        shared = hub_with_data.find_shared_entities("MaizeGDB", "SoyBase")
        assert len(shared) == 1
        assert shared[0]["identifier"] == "SHARED_GENE_001"

    def test_get_statistics(self, hub_with_data):
        """Test getting system statistics."""
        stats = hub_with_data.get_statistics()
        assert stats["num_databases"] == 2
        assert stats["total_entities"] == 6
        assert stats["databases"]["MaizeGDB"] == 3
        assert stats["databases"]["SoyBase"] == 3


class TestQueryExecution:
    """Tests for query execution."""

    @pytest.fixture
    def hub(self):
        """Create a hub with sample data."""
        hub = MPCHub()
        genes = [
            Gene(identifier="GENE001", source_database="DB1"),
            Gene(identifier="GENE002", source_database="DB1"),
            Gene(identifier="GENE001", source_database="DB2"),  # Shared
        ]
        hub.ingest_database("DB1", genes[:2])
        hub.ingest_database("DB2", genes[2:])
        return hub

    def test_psi_exists_query(self, hub):
        """Test PSI_EXISTS query."""
        query = Query(
            query_type=QueryType.PSI_EXISTS,
            parameters={"entity_id": "GENE001", "database": "DB1"}
        )
        result = hub.execute_query(query)
        assert result.success
        assert result.result is True

    def test_psi_count_query(self, hub):
        """Test PSI_COUNT query."""
        query = Query(
            query_type=QueryType.PSI_COUNT,
            parameters={"entity_id": "GENE001"}
        )
        result = hub.execute_query(query)
        assert result.success
        assert result.result == 2  # In both databases

    def test_psi_cardinality_query(self, hub):
        """Test PSI_CARDINALITY query."""
        query = Query(
            query_type=QueryType.PSI_CARDINALITY,
            parameters={"database1": "DB1", "database2": "DB2"}
        )
        result = hub.execute_query(query)
        assert result.success
        assert result.result == 1  # Only GENE001 shared

    def test_query_missing_parameters(self, hub):
        """Test query with missing parameters."""
        query = Query(
            query_type=QueryType.PSI_EXISTS,
            parameters={"entity_id": "GENE001"}  # Missing database
        )
        result = hub.execute_query(query)
        assert result.success is False
        assert result.error is not None


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
