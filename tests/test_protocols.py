"""
Tests for MPC Protocols.

Tests the PSI (Private Set Intersection), Secure Comparison,
and Differential Privacy protocols.
"""

import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.protocols.psi import (
    PSIResult,
    DiffieHellmanPSI,
    SecretSharingPSI,
    MultiPartyPSI,
)
from src.protocols.comparison import (
    SecureComparison,
    SecureBitDecomposition,
)
from src.protocols.aggregation import (
    SecureAggregation,
    DifferentialPrivacy,
    SecureHistogram,
)
from src.core.shares import ShareManager, SecretShare, PRIME, mod


class TestPSIResult:
    """Tests for PSIResult dataclass."""

    def test_result_creation(self):
        """Test creating a PSI result."""
        result = PSIResult(
            intersection_size=5,
            intersection_elements=[b"elem1", b"elem2"],
            protocol_used="test"
        )
        assert result.intersection_size == 5
        assert len(result.intersection_elements) == 2
        assert result.protocol_used == "test"

    def test_result_with_metadata(self):
        """Test PSI result with metadata."""
        result = PSIResult(
            intersection_size=3,
            protocol_used="test",
            metadata={"set_a_size": 10, "set_b_size": 20}
        )
        assert result.metadata["set_a_size"] == 10
        assert result.metadata["set_b_size"] == 20

    def test_result_default_metadata(self):
        """Test that metadata defaults to empty dict."""
        result = PSIResult(intersection_size=0, protocol_used="test")
        assert result.metadata == {}


class TestDiffieHellmanPSI:
    """Tests for Diffie-Hellman based PSI."""

    @pytest.fixture
    def psi(self):
        """Create a DH-PSI instance."""
        return DiffieHellmanPSI()

    def test_empty_intersection(self, psi):
        """Test PSI with disjoint sets."""
        set_a = {b"element1", b"element2", b"element3"}
        set_b = {b"element4", b"element5", b"element6"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.intersection_size == 0
        assert result.protocol_used == "diffie_hellman_psi"

    def test_full_intersection(self, psi):
        """Test PSI with identical sets."""
        elements = {b"element1", b"element2", b"element3"}

        result = psi.compute_intersection(elements, elements)
        assert result.intersection_size == 3

    def test_partial_intersection(self, psi):
        """Test PSI with partial overlap."""
        set_a = {b"shared1", b"shared2", b"only_a"}
        set_b = {b"shared1", b"shared2", b"only_b"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.intersection_size == 2

    def test_reveal_elements(self, psi):
        """Test PSI with element revelation."""
        set_a = {b"shared", b"only_a"}
        set_b = {b"shared", b"only_b"}

        result = psi.compute_intersection(set_a, set_b, reveal_elements=True)
        assert result.intersection_size == 1
        assert result.intersection_elements is not None
        assert b"shared" in result.intersection_elements

    def test_no_reveal_elements(self, psi):
        """Test PSI without element revelation."""
        set_a = {b"shared", b"only_a"}
        set_b = {b"shared", b"only_b"}

        result = psi.compute_intersection(set_a, set_b, reveal_elements=False)
        assert result.intersection_elements is None

    def test_compute_cardinality(self, psi):
        """Test cardinality-only computation."""
        set_a = {b"shared1", b"shared2", b"only_a"}
        set_b = {b"shared1", b"shared2", b"only_b"}

        cardinality = psi.compute_cardinality(set_a, set_b)
        assert cardinality == 2

    def test_metadata_includes_set_sizes(self, psi):
        """Test that result includes set sizes in metadata."""
        set_a = {b"a1", b"a2", b"a3"}
        set_b = {b"b1", b"b2"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.metadata["set_a_size"] == 3
        assert result.metadata["set_b_size"] == 2

    def test_single_element_sets(self, psi):
        """Test PSI with single element sets."""
        set_a = {b"element"}
        set_b = {b"element"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.intersection_size == 1

    def test_empty_sets(self, psi):
        """Test PSI with empty sets."""
        result = psi.compute_intersection(set(), set())
        assert result.intersection_size == 0


class TestSecretSharingPSI:
    """Tests for Secret Sharing based PSI."""

    @pytest.fixture
    def psi(self):
        """Create a secret sharing PSI instance."""
        return SecretSharingPSI()

    def test_empty_intersection(self, psi):
        """Test PSI with disjoint sets."""
        set_a = {b"element1________", b"element2________"}
        set_b = {b"element3________", b"element4________"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.intersection_size == 0
        assert result.protocol_used == "secret_sharing_psi"

    def test_full_intersection(self, psi):
        """Test PSI with identical sets."""
        elements = {b"element1________", b"element2________"}

        result = psi.compute_intersection(elements, elements)
        assert result.intersection_size == 2

    def test_partial_intersection(self, psi):
        """Test PSI with partial overlap."""
        set_a = {b"shared__________", b"only_a__________"}
        set_b = {b"shared__________", b"only_b__________"}

        result = psi.compute_intersection(set_a, set_b)
        assert result.intersection_size == 1

    def test_reveal_elements(self, psi):
        """Test PSI with element revelation."""
        set_a = {b"shared__________", b"only_a__________"}
        set_b = {b"shared__________", b"only_b__________"}

        result = psi.compute_intersection(set_a, set_b, reveal_elements=True)
        assert result.intersection_elements is not None
        assert len(result.intersection_elements) == 1

    def test_compute_cardinality(self, psi):
        """Test cardinality computation."""
        set_a = {b"shared1_________", b"shared2_________", b"only_a__________"}
        set_b = {b"shared1_________", b"shared2_________", b"only_b__________"}

        cardinality = psi.compute_cardinality(set_a, set_b)
        assert cardinality == 2

    def test_metadata_includes_comparison_count(self, psi):
        """Test that metadata includes number of comparisons."""
        set_a = {b"a1______________", b"a2______________"}
        set_b = {b"b1______________", b"b2______________", b"b3______________"}

        result = psi.compute_intersection(set_a, set_b)
        # Should compare all pairs: 2 * 3 = 6
        assert result.metadata["num_comparisons"] == 6


class TestMultiPartyPSI:
    """Tests for Multi-Party PSI."""

    @pytest.fixture
    def multi_psi(self):
        """Create multi-party PSI instance."""
        return MultiPartyPSI()

    def test_two_party_intersection(self, multi_psi):
        """Test multi-party PSI with 2 parties."""
        sets = {
            "party_a": {b"shared", b"only_a"},
            "party_b": {b"shared", b"only_b"},
        }

        result = multi_psi.compute_multi_intersection(sets, min_parties=2)
        assert result.intersection_size == 1
        assert b"shared" in result.intersection_elements

    def test_three_party_intersection(self, multi_psi):
        """Test multi-party PSI with 3 parties."""
        sets = {
            "party_a": {b"all", b"ab", b"ac", b"only_a"},
            "party_b": {b"all", b"ab", b"bc", b"only_b"},
            "party_c": {b"all", b"ac", b"bc", b"only_c"},
        }

        # Elements in all 3 parties
        result = multi_psi.compute_multi_intersection(sets, min_parties=3)
        assert result.intersection_size == 1
        assert b"all" in result.intersection_elements

    def test_min_parties_threshold(self, multi_psi):
        """Test minimum parties threshold."""
        sets = {
            "party_a": {b"all", b"ab", b"ac", b"only_a"},
            "party_b": {b"all", b"ab", b"bc", b"only_b"},
            "party_c": {b"all", b"ac", b"bc", b"only_c"},
        }

        # Elements in at least 2 parties
        result = multi_psi.compute_multi_intersection(sets, min_parties=2)
        # all (3), ab (2), ac (2), bc (2) = 4 elements
        assert result.intersection_size == 4

    def test_single_party_raises_error(self, multi_psi):
        """Test that single party raises error."""
        sets = {"party_a": {b"element"}}

        with pytest.raises(ValueError):
            multi_psi.compute_multi_intersection(sets)

    def test_pairwise_cardinalities(self, multi_psi):
        """Test computing pairwise cardinalities."""
        sets = {
            "party_a": {b"shared_ab_______", b"shared_ac_______", b"only_a__________"},
            "party_b": {b"shared_ab_______", b"shared_bc_______", b"only_b__________"},
            "party_c": {b"shared_ac_______", b"shared_bc_______", b"only_c__________"},
        }

        cardinalities = multi_psi.compute_pairwise_cardinalities(sets)

        assert cardinalities[("party_a", "party_b")] == 1
        assert cardinalities[("party_a", "party_c")] == 1
        assert cardinalities[("party_b", "party_c")] == 1

    def test_metadata_includes_party_info(self, multi_psi):
        """Test that result includes party information."""
        sets = {
            "party_a": {b"elem1", b"elem2"},
            "party_b": {b"elem2", b"elem3"},
        }

        result = multi_psi.compute_multi_intersection(sets, min_parties=2)
        assert result.metadata["num_parties"] == 2
        assert result.metadata["min_parties"] == 2
        assert result.metadata["party_sizes"]["party_a"] == 2


class TestSecureComparison:
    """Tests for Secure Comparison protocols."""

    @pytest.fixture
    def comparator(self):
        """Create secure comparator."""
        return SecureComparison()

    @pytest.fixture
    def manager(self):
        """Create share manager."""
        return ShareManager()

    def test_secure_equality_equal(self, comparator, manager):
        """Test equality check for equal values."""
        value = 42
        shares_a = manager.share(value)
        shares_b = manager.share(value)

        result_shares, is_equal = comparator.secure_equality(shares_a, shares_b)
        assert is_equal is True

    def test_secure_equality_not_equal(self, comparator, manager):
        """Test equality check for different values."""
        shares_a = manager.share(42)
        shares_b = manager.share(43)

        result_shares, is_equal = comparator.secure_equality(shares_a, shares_b)
        assert is_equal is False

    def test_secure_equality_zero(self, comparator, manager):
        """Test equality check with zero."""
        shares_a = manager.share(0)
        shares_b = manager.share(0)

        result_shares, is_equal = comparator.secure_equality(shares_a, shares_b)
        assert is_equal is True

    def test_secure_less_than_true(self, comparator, manager):
        """Test less than check when a < b."""
        shares_a = manager.share(10)
        shares_b = manager.share(20)

        result_shares, is_less = comparator.secure_less_than(shares_a, shares_b)
        assert is_less is True

    def test_secure_less_than_false(self, comparator, manager):
        """Test less than check when a >= b."""
        shares_a = manager.share(20)
        shares_b = manager.share(10)

        result_shares, is_less = comparator.secure_less_than(shares_a, shares_b)
        assert is_less is False

    def test_secure_less_than_equal(self, comparator, manager):
        """Test less than check when a == b."""
        shares_a = manager.share(10)
        shares_b = manager.share(10)

        result_shares, is_less = comparator.secure_less_than(shares_a, shares_b)
        assert is_less is False

    def test_secure_greater_than_true(self, comparator, manager):
        """Test greater than check when a > b."""
        shares_a = manager.share(20)
        shares_b = manager.share(10)

        result_shares, is_greater = comparator.secure_greater_than(shares_a, shares_b)
        assert is_greater is True

    def test_secure_greater_than_false(self, comparator, manager):
        """Test greater than check when a <= b."""
        shares_a = manager.share(10)
        shares_b = manager.share(20)

        result_shares, is_greater = comparator.secure_greater_than(shares_a, shares_b)
        assert is_greater is False

    def test_secure_range_check_in_range(self, comparator, manager):
        """Test range check for value in range."""
        shares_a = manager.share(50)

        result_shares, in_range = comparator.secure_range_check(shares_a, low=10, high=100)
        assert in_range is True

    def test_secure_range_check_below_range(self, comparator, manager):
        """Test range check for value below range."""
        shares_a = manager.share(5)

        result_shares, in_range = comparator.secure_range_check(shares_a, low=10, high=100)
        assert in_range is False

    def test_secure_range_check_above_range(self, comparator, manager):
        """Test range check for value above range."""
        shares_a = manager.share(150)

        result_shares, in_range = comparator.secure_range_check(shares_a, low=10, high=100)
        assert in_range is False

    def test_secure_range_check_at_boundary(self, comparator, manager):
        """Test range check at boundary values."""
        # At lower boundary
        shares_low = manager.share(10)
        _, in_range_low = comparator.secure_range_check(shares_low, low=10, high=100)
        assert in_range_low is True

        # At upper boundary
        shares_high = manager.share(100)
        _, in_range_high = comparator.secure_range_check(shares_high, low=10, high=100)
        assert in_range_high is True


class TestSecureBitDecomposition:
    """Tests for Secure Bit Decomposition."""

    @pytest.fixture
    def decomposer(self):
        """Create bit decomposer."""
        return SecureBitDecomposition(bit_length=8)

    @pytest.fixture
    def manager(self):
        """Create share manager."""
        return ShareManager()

    def test_decompose_simple(self, decomposer, manager):
        """Test decomposing a simple value."""
        value = 5  # Binary: 101
        shares = manager.share(value)

        bit_shares = decomposer.decompose(shares)

        # Should have 8 bit shares
        assert len(bit_shares) == 8

        # Verify each bit share has 3 shares
        for bs in bit_shares:
            assert len(bs) == 3

    def test_decompose_recompose(self, decomposer, manager):
        """Test that decompose/recompose preserves value."""
        value = 42
        shares = manager.share(value)

        bit_shares = decomposer.decompose(shares)
        recomposed = decomposer.recompose(bit_shares)

        result = manager.reconstruct(recomposed)
        assert result == value

    def test_decompose_zero(self, decomposer, manager):
        """Test decomposing zero."""
        shares = manager.share(0)

        bit_shares = decomposer.decompose(shares)
        recomposed = decomposer.recompose(bit_shares)

        result = manager.reconstruct(recomposed)
        assert result == 0

    def test_decompose_max_value(self, decomposer, manager):
        """Test decomposing maximum value for bit length."""
        value = 255  # Max for 8 bits
        shares = manager.share(value)

        bit_shares = decomposer.decompose(shares)
        recomposed = decomposer.recompose(bit_shares)

        result = manager.reconstruct(recomposed)
        assert result == value


class TestSecureAggregation:
    """Tests for Secure Aggregation protocols."""

    @pytest.fixture
    def aggregator(self):
        """Create secure aggregator."""
        return SecureAggregation()

    @pytest.fixture
    def manager(self):
        """Create share manager."""
        return ShareManager()

    def test_secure_sum_empty(self, aggregator):
        """Test sum of empty list."""
        manager = aggregator.manager
        result = aggregator.secure_sum([])
        assert manager.reconstruct(result) == 0

    def test_secure_sum_single(self, aggregator, manager):
        """Test sum of single value."""
        shares = [manager.share(42)]
        result = aggregator.secure_sum(shares)
        assert manager.reconstruct(result) == 42

    def test_secure_sum_multiple(self, aggregator, manager):
        """Test sum of multiple values."""
        values = [10, 20, 30, 40]
        shares_list = [manager.share(v) for v in values]

        result = aggregator.secure_sum(shares_list)
        assert manager.reconstruct(result) == sum(values)

    def test_secure_count(self, aggregator, manager):
        """Test counting indicators."""
        # Create indicators: 1, 0, 1, 1, 0
        indicators = [1, 0, 1, 1, 0]
        indicator_shares = [manager.share(i) for i in indicators]

        count_shares, count = aggregator.secure_count(indicator_shares)
        assert count == 3

    def test_secure_mean_simple(self, aggregator, manager):
        """Test computing mean."""
        values = [10, 20, 30]
        shares_list = [manager.share(v) for v in values]

        mean = aggregator.secure_mean(shares_list)
        assert mean == 20.0

    def test_secure_mean_empty(self, aggregator):
        """Test mean of empty list."""
        mean = aggregator.secure_mean([])
        assert mean == 0.0

    def test_secure_mean_with_explicit_count(self, aggregator, manager):
        """Test mean with explicit count."""
        values = [10, 20, 30]
        shares_list = [manager.share(v) for v in values]

        # Use count of 2 instead of 3
        mean = aggregator.secure_mean(shares_list, count=2)
        assert mean == 30.0

    def test_secure_weighted_sum(self, aggregator, manager):
        """Test weighted sum."""
        values = [10, 20, 30]
        weights = [1, 2, 3]  # 10*1 + 20*2 + 30*3 = 140
        shares_list = [manager.share(v) for v in values]

        result = aggregator.secure_weighted_sum(shares_list, weights)
        assert manager.reconstruct(result) == 140

    def test_secure_weighted_sum_mismatched_lengths(self, aggregator, manager):
        """Test weighted sum with mismatched lengths raises error."""
        shares_list = [manager.share(10), manager.share(20)]
        weights = [1, 2, 3]

        with pytest.raises(ValueError):
            aggregator.secure_weighted_sum(shares_list, weights)


class TestDifferentialPrivacy:
    """Tests for Differential Privacy mechanisms."""

    def test_default_parameters(self):
        """Test default DP parameters."""
        dp = DifferentialPrivacy()
        assert dp.epsilon == 1.0
        assert dp.sensitivity == 1.0

    def test_custom_parameters(self):
        """Test custom DP parameters."""
        dp = DifferentialPrivacy(epsilon=0.5, sensitivity=2.0)
        assert dp.epsilon == 0.5
        assert dp.sensitivity == 2.0

    def test_add_noise_to_count_returns_int(self):
        """Test that noisy count is an integer."""
        dp = DifferentialPrivacy(epsilon=1.0)
        noisy_count = dp.add_noise_to_count(100)
        assert isinstance(noisy_count, int)

    def test_add_noise_to_count_non_negative(self):
        """Test that noisy count is non-negative."""
        dp = DifferentialPrivacy(epsilon=0.1)  # High noise
        for _ in range(100):
            noisy_count = dp.add_noise_to_count(5)
            assert noisy_count >= 0

    def test_add_noise_to_count_varied(self):
        """Test that noise adds variation to counts."""
        dp = DifferentialPrivacy(epsilon=1.0)
        counts = [dp.add_noise_to_count(100) for _ in range(50)]

        # With noise, not all counts should be exactly 100
        assert len(set(counts)) > 1

    def test_add_noise_to_sum(self):
        """Test adding noise to sum."""
        dp = DifferentialPrivacy(epsilon=1.0)
        noisy_sum = dp.add_noise_to_sum(100.0, max_contribution=10.0)
        assert isinstance(noisy_sum, float)

    def test_high_epsilon_less_noise(self):
        """Test that higher epsilon means less noise."""
        dp_high = DifferentialPrivacy(epsilon=10.0)
        dp_low = DifferentialPrivacy(epsilon=0.1)

        # Run multiple trials
        high_eps_deviations = []
        low_eps_deviations = []

        for _ in range(100):
            high_eps_deviations.append(abs(dp_high.add_noise_to_count(100) - 100))
            low_eps_deviations.append(abs(dp_low.add_noise_to_count(100) - 100))

        # High epsilon should have smaller average deviation
        avg_high = sum(high_eps_deviations) / len(high_eps_deviations)
        avg_low = sum(low_eps_deviations) / len(low_eps_deviations)

        assert avg_high < avg_low


class TestSecureHistogram:
    """Tests for Secure Histogram computation."""

    @pytest.fixture
    def histogram(self):
        """Create secure histogram computer."""
        return SecureHistogram()

    @pytest.fixture
    def manager(self):
        """Create share manager."""
        return ShareManager()

    def test_compute_histogram_basic(self, histogram, manager):
        """Test basic histogram computation."""
        values = [5, 15, 25, 35, 45]
        value_shares = [manager.share(v) for v in values]
        bin_edges = [0, 10, 20, 30, 40, 50]

        result = histogram.compute_histogram(
            value_shares, bin_edges, apply_dp=False
        )

        assert result["0-10"] == 1
        assert result["10-20"] == 1
        assert result["20-30"] == 1
        assert result["30-40"] == 1
        assert result["40-50"] == 1

    def test_compute_histogram_multiple_in_bin(self, histogram, manager):
        """Test histogram with multiple values in same bin."""
        values = [5, 7, 8]  # All in 0-10 bin
        value_shares = [manager.share(v) for v in values]
        bin_edges = [0, 10, 20]

        result = histogram.compute_histogram(
            value_shares, bin_edges, apply_dp=False
        )

        assert result["0-10"] == 3
        assert result["10-20"] == 0

    def test_compute_histogram_with_dp(self, histogram, manager):
        """Test histogram computation with differential privacy."""
        values = [5, 15, 25]
        value_shares = [manager.share(v) for v in values]
        bin_edges = [0, 10, 20, 30]

        # Run multiple times to verify DP adds noise
        results = []
        for _ in range(20):
            result = histogram.compute_histogram(
                value_shares, bin_edges, apply_dp=True, epsilon=1.0
            )
            results.append(tuple(result.values()))

        # With DP noise, not all results should be identical
        unique_results = set(results)
        assert len(unique_results) > 1


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
