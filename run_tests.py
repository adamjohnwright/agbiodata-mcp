#!/usr/bin/env python3
"""
Simple test runner for AgBioData MPC tests.
This can run tests without requiring pytest to be installed.
"""

import sys
import os
import traceback
import asyncio
from typing import List, Tuple, Callable

# Add project to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


class TestResult:
    """Stores test results."""
    def __init__(self):
        self.passed = 0
        self.failed = 0
        self.errors = []


def run_test(name: str, func: Callable, result: TestResult):
    """Run a single test function."""
    try:
        if asyncio.iscoroutinefunction(func):
            asyncio.get_event_loop().run_until_complete(func())
        else:
            func()
        result.passed += 1
        print(f"  PASS: {name}")
    except AssertionError as e:
        result.failed += 1
        result.errors.append((name, str(e)))
        print(f"  FAIL: {name} - {e}")
    except Exception as e:
        result.failed += 1
        result.errors.append((name, str(e)))
        print(f"  ERROR: {name} - {e}")


def test_id_mapping():
    """Test ID mapping module."""
    from src.core.id_mapping import (
        IDScheme, CanonicalID, IDNormalizer, IDMapper,
        get_id_mapper, register_mapping, get_canonical_id, get_cross_database_hash
    )

    result = TestResult()
    print("\n=== ID Mapping Tests ===")

    # IDNormalizer tests
    def test_normalize_uppercase():
        assert IDNormalizer.normalize("zm00001eb001000") == "ZM00001EB001000"
    run_test("normalize_uppercase", test_normalize_uppercase, result)

    def test_normalize_strips_whitespace():
        assert IDNormalizer.normalize("  Zm00001eb001000  ") == "ZM00001EB001000"
    run_test("normalize_strips_whitespace", test_normalize_strips_whitespace, result)

    def test_normalize_removes_version():
        assert IDNormalizer.normalize("Zm00001eb001000.1") == "ZM00001EB001000"
    run_test("normalize_removes_version", test_normalize_removes_version, result)

    def test_detect_scheme_maizegdb_v5():
        assert IDNormalizer.detect_scheme("Zm00001eb001000") == IDScheme.MAIZEGDB_V5
    run_test("detect_scheme_maizegdb_v5", test_detect_scheme_maizegdb_v5, result)

    def test_detect_scheme_soybase():
        assert IDNormalizer.detect_scheme("Glyma.01G000100") == IDScheme.SOYBASE
    run_test("detect_scheme_soybase", test_detect_scheme_soybase, result)

    # CanonicalID tests
    def test_canonical_id_creation():
        canon = CanonicalID(canonical="ZM00001EB001000", scheme=IDScheme.MAIZEGDB_V5, organism="maize")
        assert canon.canonical == "ZM00001EB001000"
    run_test("canonical_id_creation", test_canonical_id_creation, result)

    def test_canonical_add_equivalent():
        canon = CanonicalID(canonical="ZM00001EB001000", scheme=IDScheme.MAIZEGDB_V5, organism="maize")
        canon.add_equivalent("GRMZM2G001000")
        assert "GRMZM2G001000" in canon.equivalent_ids
    run_test("canonical_add_equivalent", test_canonical_add_equivalent, result)

    def test_canonical_matches():
        canon = CanonicalID(canonical="ZM00001EB001000", scheme=IDScheme.MAIZEGDB_V5, organism="maize")
        canon.add_equivalent("GRMZM2G001000")
        assert canon.matches("GRMZM2G001000")
        assert canon.matches("ZM00001EB001000")
    run_test("canonical_matches", test_canonical_matches, result)

    def test_canonical_hash():
        canon = CanonicalID(canonical="ZM00001EB001000", scheme=IDScheme.MAIZEGDB_V5, organism="maize")
        h = canon.get_hash()
        assert isinstance(h, bytes)
        assert len(h) == 16
    run_test("canonical_hash", test_canonical_hash, result)

    # IDMapper tests
    def test_mapper_register():
        mapper = IDMapper(load_defaults=False)
        canon = mapper.register_equivalence("ZM00001EB001000", ["GRMZM2G001000"], "maize")
        assert canon.canonical == "ZM00001EB001000"
    run_test("mapper_register", test_mapper_register, result)

    def test_mapper_get_canonical():
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence("ZM00001EB001000", ["GRMZM2G001000"], "maize")
        result2 = mapper.get_canonical("GRMZM2G001000")
        assert result2 is not None
        assert result2.canonical == "ZM00001EB001000"
    run_test("mapper_get_canonical", test_mapper_get_canonical, result)

    def test_mapper_are_equivalent():
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence("ZM00001EB001000", ["GRMZM2G001000"], "maize")
        assert mapper.are_equivalent("ZM00001EB001000", "GRMZM2G001000")
    run_test("mapper_are_equivalent", test_mapper_are_equivalent, result)

    def test_mapper_get_all_equivalents():
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence("ZM00001EB001000", ["GRMZM2G001000", "LOC100273531"], "maize")
        equivs = mapper.get_all_equivalents("ZM00001EB001000")
        assert "GRMZM2G001000" in equivs
        assert "LOC100273531" in equivs
    run_test("mapper_get_all_equivalents", test_mapper_get_all_equivalents, result)

    def test_mapper_get_orthologs():
        mapper = IDMapper(load_defaults=False)
        mapper.register_equivalence("ORTHOGROUP", ["ZM00001EB001000", "GLYMA.01G000100"], "multi")
        orthologs = mapper.get_orthologs("ZM00001EB001000")
        assert "GLYMA.01G000100" in orthologs
    run_test("mapper_get_orthologs", test_mapper_get_orthologs, result)

    return result


def test_protocols():
    """Test protocol modules."""
    from src.protocols.psi import DiffieHellmanPSI, SecretSharingPSI, MultiPartyPSI
    from src.protocols.comparison import SecureComparison
    from src.protocols.aggregation import SecureAggregation, DifferentialPrivacy
    from src.core.shares import ShareManager

    result = TestResult()
    print("\n=== Protocol Tests ===")

    # DH-PSI tests
    def test_dh_psi_empty_intersection():
        psi = DiffieHellmanPSI()
        set_a = {b"element1", b"element2"}
        set_b = {b"element3", b"element4"}
        r = psi.compute_intersection(set_a, set_b)
        assert r.intersection_size == 0
    run_test("dh_psi_empty_intersection", test_dh_psi_empty_intersection, result)

    def test_dh_psi_full_intersection():
        psi = DiffieHellmanPSI()
        elements = {b"elem1", b"elem2", b"elem3"}
        r = psi.compute_intersection(elements, elements)
        assert r.intersection_size == 3
    run_test("dh_psi_full_intersection", test_dh_psi_full_intersection, result)

    def test_dh_psi_partial():
        psi = DiffieHellmanPSI()
        set_a = {b"shared", b"only_a"}
        set_b = {b"shared", b"only_b"}
        r = psi.compute_intersection(set_a, set_b)
        assert r.intersection_size == 1
    run_test("dh_psi_partial", test_dh_psi_partial, result)

    def test_dh_psi_cardinality():
        psi = DiffieHellmanPSI()
        set_a = {b"shared1", b"shared2", b"only_a"}
        set_b = {b"shared1", b"shared2", b"only_b"}
        c = psi.compute_cardinality(set_a, set_b)
        assert c == 2
    run_test("dh_psi_cardinality", test_dh_psi_cardinality, result)

    # Secret Sharing PSI tests
    def test_ss_psi_intersection():
        psi = SecretSharingPSI()
        set_a = {b"shared__________", b"only_a__________"}
        set_b = {b"shared__________", b"only_b__________"}
        r = psi.compute_intersection(set_a, set_b)
        assert r.intersection_size == 1
    run_test("ss_psi_intersection", test_ss_psi_intersection, result)

    # Multi-party PSI tests
    def test_multi_psi():
        multi = MultiPartyPSI()
        sets = {
            "a": {b"all", b"ab", b"only_a"},
            "b": {b"all", b"ab", b"only_b"},
        }
        r = multi.compute_multi_intersection(sets, min_parties=2)
        assert r.intersection_size == 2  # "all" and "ab"
    run_test("multi_psi", test_multi_psi, result)

    # Secure Comparison tests
    def test_secure_equality():
        comp = SecureComparison()
        mgr = ShareManager()
        shares_a = mgr.share(42)
        shares_b = mgr.share(42)
        _, is_eq = comp.secure_equality(shares_a, shares_b)
        assert is_eq is True
    run_test("secure_equality", test_secure_equality, result)

    def test_secure_less_than():
        comp = SecureComparison()
        mgr = ShareManager()
        shares_a = mgr.share(10)
        shares_b = mgr.share(20)
        _, is_less = comp.secure_less_than(shares_a, shares_b)
        assert is_less is True
    run_test("secure_less_than", test_secure_less_than, result)

    def test_secure_range():
        comp = SecureComparison()
        mgr = ShareManager()
        shares = mgr.share(50)
        _, in_range = comp.secure_range_check(shares, 10, 100)
        assert in_range is True
    run_test("secure_range", test_secure_range, result)

    # Aggregation tests
    def test_secure_sum():
        agg = SecureAggregation()
        mgr = agg.manager
        values = [mgr.share(10), mgr.share(20), mgr.share(30)]
        r = agg.secure_sum(values)
        assert mgr.reconstruct(r) == 60
    run_test("secure_sum", test_secure_sum, result)

    def test_secure_mean():
        agg = SecureAggregation()
        mgr = agg.manager
        values = [mgr.share(10), mgr.share(20), mgr.share(30)]
        mean = agg.secure_mean(values)
        assert mean == 20.0
    run_test("secure_mean", test_secure_mean, result)

    # Differential Privacy tests
    def test_dp_noise_count():
        dp = DifferentialPrivacy(epsilon=1.0)
        noisy = dp.add_noise_to_count(100)
        assert isinstance(noisy, int)
        assert noisy >= 0
    run_test("dp_noise_count", test_dp_noise_count, result)

    return result


def test_tools():
    """Test tools module."""
    from src.tools.registry import ToolRegistry, ToolCategory, Tool, ToolEndpoint, KNOWN_TOOLS
    from src.tools.blast import FederatedBLAST, BlastProgram
    from src.tools.enrichment import FederatedEnrichment, EnrichmentType
    from src.core.mpc_node import MPCHub

    result = TestResult()
    print("\n=== Tools Tests ===")

    # Registry tests
    def test_registry_defaults():
        reg = ToolRegistry(load_defaults=True)
        summary = reg.get_tools_summary()
        assert summary["total_tools"] > 0
    run_test("registry_defaults", test_registry_defaults, result)

    def test_registry_find_by_category():
        reg = ToolRegistry(load_defaults=True)
        tools = reg.find_tools(category=ToolCategory.BLAST)
        assert len(tools) > 0
        assert all(t.category == ToolCategory.BLAST for t in tools)
    run_test("registry_find_by_category", test_registry_find_by_category, result)

    def test_registry_find_by_database():
        reg = ToolRegistry(load_defaults=True)
        tools = reg.find_tools(database="MaizeGDB")
        assert len(tools) > 0
        assert all(t.database == "MaizeGDB" for t in tools)
    run_test("registry_find_by_database", test_registry_find_by_database, result)

    def test_registry_find_by_organism():
        reg = ToolRegistry(load_defaults=True)
        tools = reg.find_tools(organism="Zea mays")
        assert len(tools) > 0
    run_test("registry_find_by_organism", test_registry_find_by_organism, result)

    def test_registry_list_categories():
        reg = ToolRegistry(load_defaults=True)
        cats = reg.list_categories()
        assert "blast" in cats
        assert "enrichment" in cats
    run_test("registry_list_categories", test_registry_list_categories, result)

    def test_known_tools_unique_ids():
        ids = [t.tool_id for t in KNOWN_TOOLS]
        assert len(ids) == len(set(ids))
    run_test("known_tools_unique_ids", test_known_tools_unique_ids, result)

    # Tool creation tests
    def test_tool_creation():
        tool = Tool(
            tool_id="test", name="Test", category=ToolCategory.BLAST,
            database="TestDB", description="A test"
        )
        assert tool.tool_id == "test"
    run_test("tool_creation", test_tool_creation, result)

    def test_tool_to_dict():
        tool = Tool(
            tool_id="test", name="Test", category=ToolCategory.BLAST,
            database="TestDB", description="A test"
        )
        d = tool.to_dict()
        assert d["tool_id"] == "test"
        assert d["category"] == "blast"
    run_test("tool_to_dict", test_tool_to_dict, result)

    # Federated BLAST tests
    def test_blast_available_databases():
        hub = MPCHub()
        blast = FederatedBLAST(hub)
        dbs = blast.get_available_databases()
        assert len(dbs) > 0
    run_test("blast_available_databases", test_blast_available_databases, result)

    async def test_blast_search():
        hub = MPCHub()
        blast = FederatedBLAST(hub)
        r = await blast.search(
            query_sequence="ATGGCGATCGATCG",
            program=BlastProgram.BLASTN,
            databases=["MaizeGDB"]
        )
        assert r is not None
        assert "MaizeGDB" in r.databases_queried
    run_test("blast_search", test_blast_search, result)

    # Federated Enrichment tests
    def test_enrichment_available_tools():
        hub = MPCHub()
        enr = FederatedEnrichment(hub)
        tools = enr.get_available_tools()
        assert len(tools) > 0
    run_test("enrichment_available_tools", test_enrichment_available_tools, result)

    async def test_enrichment_analyze():
        hub = MPCHub()
        enr = FederatedEnrichment(hub)
        r = await enr.analyze(
            gene_ids=["GENE001", "GENE002"],
            enrichment_type=EnrichmentType.GO_BIOLOGICAL_PROCESS,
            databases=["MaizeGDB"]
        )
        assert r is not None
    run_test("enrichment_analyze", test_enrichment_analyze, result)

    return result


def test_auth():
    """Test authentication module."""
    from src.core.auth import (
        Permission, Role, ROLE_PERMISSIONS, APIKey, AuthManager, AuditLogger
    )
    from datetime import datetime, timedelta

    result = TestResult()
    print("\n=== Auth Tests ===")

    # Permission/Role tests
    def test_anonymous_permissions():
        perms = ROLE_PERMISSIONS[Role.ANONYMOUS]
        assert Permission.EXISTS in perms
        assert Permission.ADMIN not in perms
    run_test("anonymous_permissions", test_anonymous_permissions, result)

    def test_admin_has_all_permissions():
        admin_perms = ROLE_PERMISSIONS[Role.ADMIN]
        assert admin_perms == set(Permission)
    run_test("admin_has_all_permissions", test_admin_has_all_permissions, result)

    # APIKey tests
    def test_api_key_creation():
        key = APIKey(
            key_id="ak_test", key_hash="hash",
            user_id="user@test.com", role=Role.RESEARCHER,
            created_at=datetime.utcnow()
        )
        assert key.is_active is True
    run_test("api_key_creation", test_api_key_creation, result)

    def test_api_key_not_expired():
        key = APIKey(
            key_id="ak_test", key_hash="hash",
            user_id="user@test.com", role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            expires_at=datetime.utcnow() + timedelta(days=365)
        )
        assert key.is_expired() is False
    run_test("api_key_not_expired", test_api_key_not_expired, result)

    def test_api_key_expired():
        key = APIKey(
            key_id="ak_test", key_hash="hash",
            user_id="user@test.com", role=Role.RESEARCHER,
            created_at=datetime.utcnow() - timedelta(days=400),
            expires_at=datetime.utcnow() - timedelta(days=1)
        )
        assert key.is_expired() is True
    run_test("api_key_expired", test_api_key_expired, result)

    def test_api_key_database_access():
        key = APIKey(
            key_id="ak_test", key_hash="hash",
            user_id="user@test.com", role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            allowed_databases={"MaizeGDB", "SoyBase"}
        )
        assert key.can_access_database("MaizeGDB") is True
        assert key.can_access_database("GrainGenes") is False
    run_test("api_key_database_access", test_api_key_database_access, result)

    def test_api_key_has_permission():
        key = APIKey(
            key_id="ak_test", key_hash="hash",
            user_id="user@test.com", role=Role.RESEARCHER,
            created_at=datetime.utcnow()
        )
        assert key.has_permission(Permission.COUNT) is True
        assert key.has_permission(Permission.ADMIN) is False
    run_test("api_key_has_permission", test_api_key_has_permission, result)

    # AuthManager tests
    def test_create_api_key():
        auth = AuthManager()
        key = auth.create_api_key(user_id="user@test.com")
        assert key.startswith("ak_")
        assert "." in key
    run_test("create_api_key", test_create_api_key, result)

    def test_validate_api_key():
        auth = AuthManager()
        key = auth.create_api_key(user_id="user@test.com")
        info = auth.validate_key(key)
        assert info is not None
        assert info.user_id == "user@test.com"
    run_test("validate_api_key", test_validate_api_key, result)

    def test_validate_invalid_key():
        auth = AuthManager()
        assert auth.validate_key("invalid") is None
        assert auth.validate_key("") is None
    run_test("validate_invalid_key", test_validate_invalid_key, result)

    def test_rate_limit():
        auth = AuthManager()
        for i in range(5):
            assert auth.check_rate_limit("test_key", 5) is True
        assert auth.check_rate_limit("test_key", 5) is False
    run_test("rate_limit", test_rate_limit, result)

    def test_authorize_request_valid():
        auth = AuthManager()
        key = auth.create_api_key(user_id="user@test.com", role=Role.RESEARCHER)
        r = auth.authorize_request(api_key=key, permission=Permission.COUNT)
        assert r["authorized"] is True
    run_test("authorize_request_valid", test_authorize_request_valid, result)

    def test_authorize_request_invalid_key():
        auth = AuthManager()
        r = auth.authorize_request(api_key="invalid", permission=Permission.COUNT)
        assert r["authorized"] is False
    run_test("authorize_request_invalid_key", test_authorize_request_invalid_key, result)

    def test_authorize_request_permission_denied():
        auth = AuthManager()
        key = auth.create_api_key(user_id="user@test.com", role=Role.RESEARCHER)
        r = auth.authorize_request(api_key=key, permission=Permission.ADMIN)
        assert r["authorized"] is False
    run_test("authorize_request_permission_denied", test_authorize_request_permission_denied, result)

    def test_revoke_key():
        auth = AuthManager()
        key = auth.create_api_key(user_id="user@test.com")
        key_id = key.split(".")[0]
        assert auth.revoke_key(key_id) is True
        assert auth.validate_key(key) is None
    run_test("revoke_key", test_revoke_key, result)

    # AuditLogger tests
    def test_audit_log():
        logger = AuditLogger()
        logger.log(
            user_id="user@test.com", action="query",
            query_type="COUNT", parameters={}, result_summary=""
        )
        entries = logger.get_entries()
        assert len(entries) == 1
    run_test("audit_log", test_audit_log, result)

    def test_audit_log_filter_by_user():
        logger = AuditLogger()
        logger.log(user_id="user1@test.com", action="query",
                  query_type="COUNT", parameters={}, result_summary="")
        logger.log(user_id="user2@test.com", action="query",
                  query_type="COUNT", parameters={}, result_summary="")
        entries = logger.get_entries(user_id="user1@test.com")
        assert len(entries) == 1
    run_test("audit_log_filter_by_user", test_audit_log_filter_by_user, result)

    return result


def main():
    """Run all tests."""
    print("=" * 60)
    print("AgBioData MPC Test Suite")
    print("=" * 60)

    total_passed = 0
    total_failed = 0
    all_errors = []

    # Run all test modules
    for test_func in [test_id_mapping, test_protocols, test_tools, test_auth]:
        result = test_func()
        total_passed += result.passed
        total_failed += result.failed
        all_errors.extend(result.errors)

    # Print summary
    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Passed: {total_passed}")
    print(f"Failed: {total_failed}")
    print(f"Total:  {total_passed + total_failed}")

    if all_errors:
        print("\nFailed tests:")
        for name, error in all_errors:
            print(f"  - {name}: {error}")

    return 0 if total_failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
