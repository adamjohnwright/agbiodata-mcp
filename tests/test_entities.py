"""
Tests for entity classes.
"""

import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.entities import (
    Entity, Gene, Variant, Accession, Phenotype,
    EntityType, Organism, EntityIndex
)


class TestEntity:
    """Tests for base Entity class."""

    def test_normalize_identifier(self):
        """Test identifier normalization."""
        assert Entity.normalize_identifier("abc123") == "ABC123"
        assert Entity.normalize_identifier("  ABC  ") == "ABC"
        assert Entity.normalize_identifier("gene.1") == "GENE"  # Remove version

    def test_entity_hash(self):
        """Test that identical entities have same hash."""
        e1 = Entity(
            identifier="GENE001",
            entity_type=EntityType.GENE,
            source_database="TestDB"
        )
        e2 = Entity(
            identifier="gene001",  # Different case
            entity_type=EntityType.GENE,
            source_database="TestDB"
        )
        assert e1.get_hash() == e2.get_hash()

    def test_different_types_different_hash(self):
        """Test that same ID with different types have different hashes."""
        gene = Entity(
            identifier="ID001",
            entity_type=EntityType.GENE,
            source_database="TestDB"
        )
        variant = Entity(
            identifier="ID001",
            entity_type=EntityType.VARIANT,
            source_database="TestDB"
        )
        assert gene.get_hash() != variant.get_hash()

    def test_entity_matches(self):
        """Test entity matching."""
        e1 = Entity(
            identifier="GENE001",
            entity_type=EntityType.GENE,
            source_database="DB1",
            alternate_ids={"ALT001"}
        )
        e2 = Entity(
            identifier="ALT001",
            entity_type=EntityType.GENE,
            source_database="DB2"
        )
        assert e1.matches(e2)

    def test_to_dict_and_from_dict(self):
        """Test serialization round-trip."""
        original = Gene(
            identifier="Zm00001eb000010",
            source_database="MaizeGDB",
            organism=Organism.MAIZE,
            symbol="ZmBx1",
            chromosome="1",
            start=100000,
            end=105000,
        )
        data = original.to_dict()
        restored = Entity.from_dict(data)

        assert restored.identifier == original.identifier
        assert restored.entity_type == original.entity_type


class TestGene:
    """Tests for Gene entity."""

    def test_gene_creation(self):
        """Test creating a gene entity."""
        gene = Gene(
            identifier="Zm00001eb000010",
            source_database="MaizeGDB",
            organism=Organism.MAIZE,
            symbol="ZmBx1",
            chromosome="1",
            start=100000,
            end=105000,
            strand="+",
        )
        assert gene.identifier == "ZM00001EB000010"
        assert gene.symbol == "ZmBx1"
        assert gene.chromosome == "1"
        assert gene.location == "1:100000-105000"

    def test_gene_attributes(self):
        """Test gene attributes."""
        gene = Gene(
            identifier="GENE001",
            source_database="TestDB",
            go_terms=["GO:0009414", "GO:0006950"],
        )
        assert "go_terms" in gene.attributes
        assert len(gene.attributes["go_terms"]) == 2


class TestVariant:
    """Tests for Variant entity."""

    def test_variant_creation(self):
        """Test creating a variant."""
        variant = Variant(
            identifier="chr1:100500:A:G",
            source_database="TestDB",
            chromosome="1",
            position=100500,
            reference="A",
            alternate="G",
        )
        assert variant.attributes["chromosome"] == "1"
        assert variant.attributes["position"] == 100500

    def test_make_identifier(self):
        """Test variant identifier generation."""
        var_id = Variant.make_identifier("chr1", 100500, "A", "G")
        assert var_id == "chr1:100500:A:G"


class TestAccession:
    """Tests for Accession entity."""

    def test_accession_creation(self):
        """Test creating an accession."""
        acc = Accession(
            identifier="IITA-TMS-IBA000001",
            source_database="CassavaBase",
            organism=Organism.CASSAVA,
            name="TMS-I000001",
            country_of_origin="Nigeria",
        )
        assert acc.attributes["name"] == "TMS-I000001"
        assert acc.attributes["country_of_origin"] == "Nigeria"


class TestEntityIndex:
    """Tests for EntityIndex."""

    def test_add_and_lookup(self):
        """Test adding and looking up entities."""
        index = EntityIndex()
        gene = Gene(
            identifier="GENE001",
            source_database="TestDB",
            alternate_ids={"ALT001"}
        )
        index.add(gene)

        # Lookup by primary ID
        assert index.get_by_id("GENE001") == gene

        # Lookup by alternate ID
        assert index.get_by_id("ALT001") == gene

        # Lookup by hash
        assert index.get_by_hash(gene.get_hash()) == gene

    def test_get_by_database(self):
        """Test filtering by database."""
        index = EntityIndex()
        gene1 = Gene(identifier="GENE001", source_database="DB1")
        gene2 = Gene(identifier="GENE002", source_database="DB2")
        index.add(gene1)
        index.add(gene2)

        db1_genes = index.get_by_database("DB1")
        assert len(db1_genes) == 1
        assert db1_genes[0] == gene1

    def test_get_all_hashes(self):
        """Test getting all hashes."""
        index = EntityIndex()
        gene1 = Gene(identifier="GENE001", source_database="TestDB")
        gene2 = Gene(identifier="GENE002", source_database="TestDB")
        index.add(gene1)
        index.add(gene2)

        hashes = index.get_all_hashes()
        assert len(hashes) == 2
        assert gene1.get_hash() in hashes
        assert gene2.get_hash() in hashes


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
