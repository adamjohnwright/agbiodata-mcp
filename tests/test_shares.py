"""
Tests for secret sharing.
"""

import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.shares import (
    SecretShare, ShareManager, SharedValue, SharedEntity,
    SharedDatabase, PRIME, mod
)


class TestSecretShare:
    """Tests for SecretShare class."""

    def test_share_creation(self):
        """Test creating a share."""
        share = SecretShare(party_id=0, value=12345)
        assert share.party_id == 0
        assert share.value == 12345

    def test_share_value_mod(self):
        """Test that share value is taken mod PRIME."""
        share = SecretShare(party_id=0, value=PRIME + 100)
        assert share.value == 100

    def test_share_addition(self):
        """Test adding shares."""
        s1 = SecretShare(party_id=0, value=100)
        s2 = SecretShare(party_id=0, value=200)
        result = s1 + s2
        assert result.value == 300
        assert result.party_id == 0

    def test_share_subtraction(self):
        """Test subtracting shares."""
        s1 = SecretShare(party_id=0, value=300)
        s2 = SecretShare(party_id=0, value=100)
        result = s1 - s2
        assert result.value == 200

    def test_share_scalar_multiplication(self):
        """Test multiplying share by scalar."""
        share = SecretShare(party_id=0, value=100)
        result = share * 5
        assert result.value == 500

    def test_cannot_add_different_parties(self):
        """Test that adding shares from different parties raises error."""
        s1 = SecretShare(party_id=0, value=100)
        s2 = SecretShare(party_id=1, value=100)
        with pytest.raises(ValueError):
            s1 + s2

    def test_serialization(self):
        """Test share serialization."""
        original = SecretShare(party_id=1, value=987654321)
        data = original.to_bytes()
        restored = SecretShare.from_bytes(data)
        assert restored.party_id == original.party_id
        assert restored.value == original.value


class TestShareManager:
    """Tests for ShareManager class."""

    def test_share_and_reconstruct(self):
        """Test sharing a value and reconstructing it."""
        manager = ShareManager()
        original_value = 42

        shares = manager.share(original_value)
        assert len(shares) == 3

        reconstructed = manager.reconstruct(shares)
        assert reconstructed == original_value

    def test_share_large_value(self):
        """Test sharing a large value."""
        manager = ShareManager()
        large_value = 2**100

        shares = manager.share(large_value)
        reconstructed = manager.reconstruct(shares)
        assert reconstructed == mod(large_value)

    def test_share_zero(self):
        """Test sharing zero."""
        manager = ShareManager()
        shares = manager.share(0)
        reconstructed = manager.reconstruct(shares)
        assert reconstructed == 0

    def test_random_shares_sum_to_random(self):
        """Test that random shares reconstruct to a random value."""
        manager = ShareManager()
        shares1 = manager.random_share()
        shares2 = manager.random_share()

        # Two random sharings should give different values
        v1 = manager.reconstruct(shares1)
        v2 = manager.reconstruct(shares2)
        assert v1 != v2  # Extremely unlikely to be equal

    def test_zero_share(self):
        """Test shares that sum to zero."""
        manager = ShareManager()
        shares = manager.zero_share()
        assert manager.reconstruct(shares) == 0

    def test_additive_homomorphism(self):
        """Test that addition is homomorphic."""
        manager = ShareManager()
        a = 100
        b = 200

        shares_a = manager.share(a)
        shares_b = manager.share(b)

        # Add corresponding shares
        shares_sum = [
            SecretShare(party_id=i, value=mod(shares_a[i].value + shares_b[i].value))
            for i in range(3)
        ]

        result = manager.reconstruct(shares_sum)
        assert result == a + b


class TestSharedValue:
    """Tests for SharedValue class."""

    def test_get_share(self):
        """Test getting share for specific party."""
        manager = ShareManager()
        shares = manager.share(42)
        sv = SharedValue(shares=shares)

        for i in range(3):
            assert sv.get_share(i).party_id == i

    def test_reconstruct(self):
        """Test reconstructing shared value."""
        manager = ShareManager()
        shares = manager.share(42)
        sv = SharedValue(shares=shares)

        assert sv.reconstruct(manager) == 42


class TestSharedDatabase:
    """Tests for SharedDatabase class."""

    def test_add_and_lookup(self):
        """Test adding entity hashes to shared database."""
        db = SharedDatabase("TestDB")
        entity_hash = b"0123456789abcdef"
        db.add_entity_hash(entity_hash)

        assert len(db) == 1
        assert entity_hash in db

    def test_get_shares_for_party(self):
        """Test getting all shares for a party."""
        db = SharedDatabase("TestDB")
        db.add_entity_hash(b"hash1___________")
        db.add_entity_hash(b"hash2___________")

        shares_0 = db.get_all_shares_for_party(0)
        shares_1 = db.get_all_shares_for_party(1)

        assert len(shares_0) == 2
        assert len(shares_1) == 2
        assert all(s.party_id == 0 for s in shares_0)
        assert all(s.party_id == 1 for s in shares_1)

    def test_get_hash_set(self):
        """Test getting all hashes."""
        db = SharedDatabase("TestDB")
        hash1 = b"hash1___________"
        hash2 = b"hash2___________"
        db.add_entity_hash(hash1)
        db.add_entity_hash(hash2)

        hashes = db.get_hash_set()
        assert hash1 in hashes
        assert hash2 in hashes


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
