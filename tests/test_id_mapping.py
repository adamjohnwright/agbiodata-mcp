"""
Tests for Cross-Database ID Mapping.

Tests the IDMapper, IDNormalizer, and CanonicalID classes that handle
mapping biological entity identifiers across different databases.
"""

import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.id_mapping import (
    IDScheme,
    CanonicalID,
    IDNormalizer,
    IDMapper,
    get_id_mapper,
    register_mapping,
    get_canonical_id,
    get_cross_database_hash,
)


class TestIDNormalizer:
    """Tests for ID normalization."""

    def test_normalize_uppercase(self):
        """Test that normalization converts to uppercase."""
        result = IDNormalizer.normalize("zm00001eb001000")
        assert result == "ZM00001EB001000"

    def test_normalize_strips_whitespace(self):
        """Test that normalization strips whitespace."""
        result = IDNormalizer.normalize("  Zm00001eb001000  ")
        assert result == "ZM00001EB001000"

    def test_normalize_removes_version_suffix(self):
        """Test that version suffixes are removed."""
        result = IDNormalizer.normalize("Zm00001eb001000.1")
        assert result == "ZM00001EB001000"

        result = IDNormalizer.normalize("GRMZM2G001000.2")
        assert result == "GRMZM2G001000"

        result = IDNormalizer.normalize("Glyma.01G000100.3")
        assert result == "GLYMA.01G000100"

    def test_normalize_handles_no_version(self):
        """Test normalization of IDs without version suffix."""
        result = IDNormalizer.normalize("Zm00001eb001000")
        assert result == "ZM00001EB001000"

    def test_detect_scheme_maizegdb_v5(self):
        """Test detection of MaizeGDB v5 identifiers."""
        scheme = IDNormalizer.detect_scheme("Zm00001eb001000")
        assert scheme == IDScheme.MAIZEGDB_V5

        # Also works uppercase
        scheme = IDNormalizer.detect_scheme("ZM00001EB001000")
        assert scheme == IDScheme.MAIZEGDB_V5

    def test_detect_scheme_maizegdb_v3(self):
        """Test detection of MaizeGDB v3 (Gramene) identifiers."""
        scheme = IDNormalizer.detect_scheme("GRMZM2G001000")
        assert scheme == IDScheme.MAIZEGDB_V3

        scheme = IDNormalizer.detect_scheme("grmzm2g001000")
        assert scheme == IDScheme.MAIZEGDB_V3

    def test_detect_scheme_soybase(self):
        """Test detection of SoyBase identifiers."""
        scheme = IDNormalizer.detect_scheme("Glyma.01G000100")
        assert scheme == IDScheme.SOYBASE

    def test_detect_scheme_iwgsc_wheat(self):
        """Test detection of IWGSC wheat identifiers."""
        scheme = IDNormalizer.detect_scheme("TraesCS1A02G000100")
        assert scheme == IDScheme.IWGSC

    def test_detect_scheme_rap_db_rice(self):
        """Test detection of RAP-DB rice identifiers."""
        scheme = IDNormalizer.detect_scheme("Os01g0100100")
        assert scheme == IDScheme.RAP_DB

    def test_detect_scheme_msu_rice(self):
        """Test detection of MSU rice identifiers."""
        scheme = IDNormalizer.detect_scheme("LOC_Os01g12345")
        assert scheme == IDScheme.MSU

    def test_detect_scheme_ncbi_gene(self):
        """Test detection of NCBI gene identifiers."""
        scheme = IDNormalizer.detect_scheme("LOC100273531")
        assert scheme == IDScheme.NCBI_GENE

    def test_detect_scheme_ensembl(self):
        """Test detection of Ensembl identifiers."""
        scheme = IDNormalizer.detect_scheme("ENSBTAG00000001234")
        assert scheme == IDScheme.ENSEMBL

    def test_detect_scheme_unknown(self):
        """Test detection of unknown identifiers."""
        scheme = IDNormalizer.detect_scheme("UNKNOWN_GENE_ID")
        assert scheme == IDScheme.UNKNOWN

        scheme = IDNormalizer.detect_scheme("12345")
        assert scheme == IDScheme.UNKNOWN


class TestCanonicalID:
    """Tests for CanonicalID class."""

    def test_canonical_id_creation(self):
        """Test creating a canonical ID."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        assert canon.canonical == "ZM00001EB001000"
        assert canon.scheme == IDScheme.MAIZEGDB_V5
        assert canon.organism == "maize"
        assert len(canon.equivalent_ids) == 0

    def test_add_equivalent(self):
        """Test adding equivalent identifiers."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        canon.add_equivalent("GRMZM2G001000")
        canon.add_equivalent("LOC100273531")

        assert "GRMZM2G001000" in canon.equivalent_ids
        assert "LOC100273531" in canon.equivalent_ids

    def test_add_equivalent_normalizes(self):
        """Test that adding equivalent IDs normalizes them."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        canon.add_equivalent("grmzm2g001000")  # lowercase

        # Should be stored uppercase
        assert "GRMZM2G001000" in canon.equivalent_ids

    def test_matches_canonical(self):
        """Test matching against canonical ID."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )

        assert canon.matches("ZM00001EB001000")
        assert canon.matches("zm00001eb001000")  # case insensitive

    def test_matches_equivalent(self):
        """Test matching against equivalent IDs."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        canon.add_equivalent("GRMZM2G001000")

        assert canon.matches("GRMZM2G001000")
        assert canon.matches("grmzm2g001000")

    def test_matches_no_match(self):
        """Test matching when ID doesn't match."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )

        assert not canon.matches("DIFFERENT_GENE")

    def test_get_hash(self):
        """Test getting hash for PSI operations."""
        canon = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )

        hash1 = canon.get_hash()
        assert isinstance(hash1, bytes)
        assert len(hash1) == 16  # 128 bits

    def test_hash_consistency(self):
        """Test that same canonical ID always gives same hash."""
        canon1 = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        canon2 = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )

        assert canon1.get_hash() == canon2.get_hash()

    def test_different_ids_different_hashes(self):
        """Test that different canonical IDs give different hashes."""
        canon1 = CanonicalID(
            canonical="ZM00001EB001000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )
        canon2 = CanonicalID(
            canonical="ZM00001EB002000",
            scheme=IDScheme.MAIZEGDB_V5,
            organism="maize"
        )

        assert canon1.get_hash() != canon2.get_hash()


class TestIDMapper:
    """Tests for IDMapper class."""

    def test_mapper_creation_with_defaults(self):
        """Test creating mapper with default mappings."""
        mapper = IDMapper(load_defaults=True)
        stats = mapper.get_statistics()

        assert stats["total_ids_mapped"] > 0
        assert stats["canonical_groups"] > 0

    def test_mapper_creation_without_defaults(self):
        """Test creating mapper without default mappings."""
        mapper = IDMapper(load_defaults=False)
        stats = mapper.get_statistics()

        assert stats["total_ids_mapped"] == 0
        assert stats["canonical_groups"] == 0

    def test_register_equivalence(self):
        """Test registering equivalent IDs."""
        mapper = IDMapper(load_defaults=False)

        canon = mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000", "LOC100273531"],
            organism="maize"
        )

        assert canon.canonical == "ZM00001EB001000"
        assert "GRMZM2G001000" in canon.equivalent_ids
        assert "LOC100273531" in canon.equivalent_ids

    def test_get_canonical_for_canonical_id(self):
        """Test getting canonical for a canonical ID."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )

        result = mapper.get_canonical("ZM00001EB001000")
        assert result is not None
        assert result.canonical == "ZM00001EB001000"

    def test_get_canonical_for_equivalent_id(self):
        """Test getting canonical for an equivalent ID."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )

        result = mapper.get_canonical("GRMZM2G001000")
        assert result is not None
        assert result.canonical == "ZM00001EB001000"

    def test_get_canonical_with_version(self):
        """Test getting canonical for ID with version suffix."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )

        # Version suffix should be stripped
        result = mapper.get_canonical("GRMZM2G001000.1")
        assert result is not None
        assert result.canonical == "ZM00001EB001000"

    def test_get_canonical_not_found(self):
        """Test getting canonical for unknown ID."""
        mapper = IDMapper(load_defaults=False)

        result = mapper.get_canonical("UNKNOWN_GENE")
        assert result is None

    def test_are_equivalent_same_id(self):
        """Test equivalence of same ID."""
        mapper = IDMapper(load_defaults=False)

        # Even without mappings, same normalized ID should be equivalent
        assert mapper.are_equivalent("Gene001", "GENE001")

    def test_are_equivalent_mapped_ids(self):
        """Test equivalence of mapped IDs."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )

        assert mapper.are_equivalent("ZM00001EB001000", "GRMZM2G001000")

    def test_are_equivalent_not_equivalent(self):
        """Test non-equivalent IDs."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )
        mapper.register_equivalence(
            canonical="ZM00001EB002000",
            equivalents=["GRMZM2G002000"],
            organism="maize"
        )

        assert not mapper.are_equivalent("GRMZM2G001000", "GRMZM2G002000")

    def test_are_equivalent_unknown_ids(self):
        """Test equivalence with unknown IDs."""
        mapper = IDMapper(load_defaults=False)

        # Unknown IDs are not equivalent to each other
        assert not mapper.are_equivalent("UNKNOWN1", "UNKNOWN2")

    def test_get_all_equivalents(self):
        """Test getting all equivalent IDs."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000", "LOC100273531"],
            organism="maize"
        )

        # Query from canonical
        equivalents = mapper.get_all_equivalents("ZM00001EB001000")
        assert "ZM00001EB001000" in equivalents
        assert "GRMZM2G001000" in equivalents
        assert "LOC100273531" in equivalents

    def test_get_all_equivalents_from_equivalent(self):
        """Test getting all equivalents starting from an equivalent ID."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000", "LOC100273531"],
            organism="maize"
        )

        # Query from equivalent
        equivalents = mapper.get_all_equivalents("GRMZM2G001000")
        assert "ZM00001EB001000" in equivalents
        assert "GRMZM2G001000" in equivalents
        assert "LOC100273531" in equivalents

    def test_get_all_equivalents_unknown(self):
        """Test getting equivalents for unknown ID."""
        mapper = IDMapper(load_defaults=False)

        equivalents = mapper.get_all_equivalents("UNKNOWN_GENE")
        assert "UNKNOWN_GENE" in equivalents
        assert len(equivalents) == 1

    def test_get_orthologs(self):
        """Test getting orthologs."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ORTHOGROUP_1",
            equivalents=["ZM00001EB001000", "GLYMA.01G000100", "OS01G0100100"],
            organism="multi"
        )

        orthologs = mapper.get_orthologs("ZM00001EB001000")
        assert "GLYMA.01G000100" in orthologs
        assert "OS01G0100100" in orthologs
        # Should not include the query itself
        assert "ZM00001EB001000" not in orthologs

    def test_get_orthologs_none(self):
        """Test getting orthologs when none exist."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=[],  # No equivalents
            organism="maize"
        )

        orthologs = mapper.get_orthologs("ZM00001EB001000")
        assert len(orthologs) == 0

    def test_get_canonical_hash_mapped_id(self):
        """Test getting canonical hash for mapped ID."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000"],
            organism="maize"
        )

        hash1 = mapper.get_canonical_hash("ZM00001EB001000")
        hash2 = mapper.get_canonical_hash("GRMZM2G001000")

        # Equivalent IDs should produce same hash
        assert hash1 == hash2

    def test_get_canonical_hash_unknown_id(self):
        """Test getting canonical hash for unknown ID."""
        mapper = IDMapper(load_defaults=False)

        hash1 = mapper.get_canonical_hash("UNKNOWN_GENE")
        assert isinstance(hash1, bytes)
        assert len(hash1) == 16

    def test_get_statistics(self):
        """Test getting mapper statistics."""
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence(
            canonical="GENE1",
            equivalents=["GENE1_ALT1", "GENE1_ALT2"],
            organism="test"
        )
        mapper.register_equivalence(
            canonical="GENE2",
            equivalents=["GENE2_ALT1"],
            organism="test"
        )

        stats = mapper.get_statistics()
        assert stats["canonical_groups"] == 2
        # GENE1 (1) + GENE1_ALT1 (1) + GENE1_ALT2 (1) + GENE2 (1) + GENE2_ALT1 (1) = 5
        assert stats["total_ids_mapped"] == 5


class TestIDMapperWithDefaults:
    """Tests for IDMapper with default mappings loaded."""

    @pytest.fixture
    def mapper(self):
        """Create mapper with default mappings."""
        return IDMapper(load_defaults=True)

    def test_maize_v5_to_v3_mapping(self, mapper):
        """Test that maize v5 to v3 mappings are loaded."""
        # Check that a known mapping exists
        canon = mapper.get_canonical("ZM00001EB001000")
        if canon:
            equivalents = mapper.get_all_equivalents("ZM00001EB001000")
            assert len(equivalents) > 1

    def test_cross_species_orthologs(self, mapper):
        """Test that cross-species ortholog mappings are loaded."""
        stats = mapper.get_statistics()
        # Default mappings include cross-species orthologs
        assert stats["canonical_groups"] > 0


class TestGlobalMapperFunctions:
    """Tests for global mapper convenience functions."""

    def test_get_id_mapper_singleton(self):
        """Test that get_id_mapper returns same instance."""
        mapper1 = get_id_mapper()
        mapper2 = get_id_mapper()
        assert mapper1 is mapper2

    def test_register_mapping(self):
        """Test registering mapping via global function."""
        register_mapping(
            canonical="TEST_GLOBAL_001",
            equivalents=["TEST_GLOBAL_001_ALT"],
            organism="test"
        )

        canon = get_canonical_id("TEST_GLOBAL_001_ALT")
        assert canon is not None
        assert canon.canonical == "TEST_GLOBAL_001"

    def test_get_cross_database_hash(self):
        """Test getting cross-database hash."""
        # Register mapping
        register_mapping(
            canonical="HASH_TEST_001",
            equivalents=["HASH_TEST_001_ALT"],
            organism="test"
        )

        hash1 = get_cross_database_hash("HASH_TEST_001")
        hash2 = get_cross_database_hash("HASH_TEST_001_ALT")

        assert hash1 == hash2


class TestIDScheme:
    """Tests for IDScheme enum."""

    def test_all_schemes_have_values(self):
        """Test that all schemes have string values."""
        for scheme in IDScheme:
            assert isinstance(scheme.value, str)
            assert len(scheme.value) > 0

    def test_scheme_values_unique(self):
        """Test that all scheme values are unique."""
        values = [scheme.value for scheme in IDScheme]
        assert len(values) == len(set(values))


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
