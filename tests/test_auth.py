"""
Tests for Authentication and Authorization.

Tests the AuthManager, APIKey, and related authentication functionality.
"""

import os
import sys
import time
from datetime import datetime, timedelta

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.core.auth import (
    ROLE_PERMISSIONS,
    APIKey,
    AuditLogEntry,
    AuditLogger,
    AuthManager,
    Permission,
    RateLimitEntry,
    Role,
)


class TestPermission:
    """Tests for Permission enum."""

    def test_all_permissions_have_values(self):
        """Test that all permissions have string values."""
        for perm in Permission:
            assert isinstance(perm.value, str)
            assert len(perm.value) > 0

    def test_expected_permissions_exist(self):
        """Test that expected permissions exist."""
        expected = ["exists", "count", "cardinality", "intersect", "aggregate", "admin"]
        perm_values = [p.value for p in Permission]
        for exp in expected:
            assert exp in perm_values


class TestRole:
    """Tests for Role enum."""

    def test_all_roles_have_values(self):
        """Test that all roles have string values."""
        for role in Role:
            assert isinstance(role.value, str)
            assert len(role.value) > 0

    def test_expected_roles_exist(self):
        """Test that expected roles exist."""
        expected = ["anonymous", "researcher", "curator", "admin"]
        role_values = [r.value for r in Role]
        for exp in expected:
            assert exp in role_values


class TestRolePermissions:
    """Tests for role-permission mappings."""

    def test_anonymous_has_limited_permissions(self):
        """Test that anonymous role has very limited permissions."""
        anon_perms = ROLE_PERMISSIONS[Role.ANONYMOUS]
        assert Permission.EXISTS in anon_perms
        assert Permission.INTERSECT not in anon_perms
        assert Permission.ADMIN not in anon_perms

    def test_researcher_has_basic_permissions(self):
        """Test that researcher role has basic query permissions."""
        researcher_perms = ROLE_PERMISSIONS[Role.RESEARCHER]
        assert Permission.EXISTS in researcher_perms
        assert Permission.COUNT in researcher_perms
        assert Permission.CARDINALITY in researcher_perms
        assert Permission.ADMIN not in researcher_perms

    def test_curator_has_more_permissions(self):
        """Test that curator role has more permissions than researcher."""
        curator_perms = ROLE_PERMISSIONS[Role.CURATOR]
        researcher_perms = ROLE_PERMISSIONS[Role.RESEARCHER]

        # Curator should have everything researcher has
        assert researcher_perms.issubset(curator_perms)

        # Plus intersection
        assert Permission.INTERSECT in curator_perms

    def test_admin_has_all_permissions(self):
        """Test that admin role has all permissions."""
        admin_perms = ROLE_PERMISSIONS[Role.ADMIN]
        all_perms = set(Permission)
        assert admin_perms == all_perms


class TestAPIKey:
    """Tests for APIKey dataclass."""

    def test_api_key_creation(self):
        """Test creating an API key."""
        key = APIKey(
            key_id="ak_test123",
            key_hash="abc123",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
        )
        assert key.key_id == "ak_test123"
        assert key.role == Role.RESEARCHER
        assert key.is_active is True

    def test_api_key_not_expired_no_expiry(self):
        """Test that key without expiry is not expired."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            expires_at=None,
        )
        assert key.is_expired() is False

    def test_api_key_not_expired_future_expiry(self):
        """Test that key with future expiry is not expired."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            expires_at=datetime.utcnow() + timedelta(days=365),
        )
        assert key.is_expired() is False

    def test_api_key_expired_past_expiry(self):
        """Test that key with past expiry is expired."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow() - timedelta(days=400),
            expires_at=datetime.utcnow() - timedelta(days=1),
        )
        assert key.is_expired() is True

    def test_can_access_database_no_restriction(self):
        """Test database access with no restrictions."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            allowed_databases=None,  # No restrictions
        )
        assert key.can_access_database("MaizeGDB") is True
        assert key.can_access_database("SoyBase") is True

    def test_can_access_database_with_restrictions(self):
        """Test database access with restrictions."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
            allowed_databases={"MaizeGDB", "SoyBase"},
        )
        assert key.can_access_database("MaizeGDB") is True
        assert key.can_access_database("SoyBase") is True
        assert key.can_access_database("GrainGenes") is False

    def test_has_permission_researcher(self):
        """Test permission check for researcher."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="user@example.com",
            role=Role.RESEARCHER,
            created_at=datetime.utcnow(),
        )
        assert key.has_permission(Permission.EXISTS) is True
        assert key.has_permission(Permission.COUNT) is True
        assert key.has_permission(Permission.INTERSECT) is False
        assert key.has_permission(Permission.ADMIN) is False

    def test_has_permission_admin(self):
        """Test permission check for admin."""
        key = APIKey(
            key_id="ak_test",
            key_hash="hash",
            user_id="admin@example.com",
            role=Role.ADMIN,
            created_at=datetime.utcnow(),
        )
        assert key.has_permission(Permission.EXISTS) is True
        assert key.has_permission(Permission.ADMIN) is True
        assert key.has_permission(Permission.INTERSECT) is True


class TestAuthManager:
    """Tests for AuthManager class."""

    @pytest.fixture
    def auth(self):
        """Create an AuthManager instance."""
        return AuthManager()

    def test_create_api_key_format(self, auth):
        """Test that created API key has correct format."""
        key = auth.create_api_key(user_id="user@example.com")

        # Key should have format: ak_<hex>.<secret>
        assert key.startswith("ak_")
        assert "." in key

        parts = key.split(".")
        assert len(parts) == 2
        assert parts[0].startswith("ak_")

    def test_create_api_key_unique(self, auth):
        """Test that each created key is unique."""
        key1 = auth.create_api_key(user_id="user1@example.com")
        key2 = auth.create_api_key(user_id="user2@example.com")

        assert key1 != key2

    def test_create_api_key_with_role(self, auth):
        """Test creating key with specific role."""
        key = auth.create_api_key(user_id="curator@example.com", role=Role.CURATOR)

        # Validate and check role
        key_info = auth.validate_key(key)
        assert key_info is not None
        assert key_info.role == Role.CURATOR

    def test_create_api_key_with_database_restriction(self, auth):
        """Test creating key with database restrictions."""
        key = auth.create_api_key(
            user_id="user@example.com", allowed_databases=["MaizeGDB", "SoyBase"]
        )

        key_info = auth.validate_key(key)
        assert key_info is not None
        assert key_info.allowed_databases == {"MaizeGDB", "SoyBase"}

    def test_create_api_key_with_rate_limit(self, auth):
        """Test creating key with custom rate limit."""
        key = auth.create_api_key(user_id="user@example.com", rate_limit=50)

        key_info = auth.validate_key(key)
        assert key_info is not None
        assert key_info.rate_limit == 50

    def test_validate_key_valid(self, auth):
        """Test validating a valid key."""
        key = auth.create_api_key(user_id="user@example.com")
        key_info = auth.validate_key(key)

        assert key_info is not None
        assert key_info.user_id == "user@example.com"

    def test_validate_key_invalid_format(self, auth):
        """Test validating key with invalid format."""
        assert auth.validate_key("invalid_key") is None
        assert auth.validate_key("") is None
        assert auth.validate_key(None) is None

    def test_validate_key_wrong_secret(self, auth):
        """Test validating key with wrong secret."""
        key = auth.create_api_key(user_id="user@example.com")
        key_id = key.split(".")[0]

        # Use wrong secret
        wrong_key = f"{key_id}.wrong_secret"
        assert auth.validate_key(wrong_key) is None

    def test_validate_key_nonexistent(self, auth):
        """Test validating nonexistent key."""
        fake_key = "ak_nonexistent.secret"
        assert auth.validate_key(fake_key) is None

    def test_validate_key_revoked(self, auth):
        """Test validating revoked key."""
        key = auth.create_api_key(user_id="user@example.com")
        key_id = key.split(".")[0]

        # Revoke the key
        auth.revoke_key(key_id)

        # Should no longer validate
        assert auth.validate_key(key) is None

    def test_check_rate_limit_first_request(self, auth):
        """Test rate limit on first request."""
        result = auth.check_rate_limit("test_key", limit=10)
        assert result is True

    def test_check_rate_limit_within_limit(self, auth):
        """Test rate limit within allowed requests."""
        for i in range(5):
            result = auth.check_rate_limit("test_key", limit=10)
            assert result is True

    def test_check_rate_limit_exceeded(self, auth):
        """Test rate limit when exceeded."""
        # Make 10 requests (at limit)
        for i in range(10):
            auth.check_rate_limit("test_key", limit=10)

        # 11th request should be denied
        result = auth.check_rate_limit("test_key", limit=10)
        assert result is False

    def test_authorize_request_valid(self, auth):
        """Test authorizing a valid request."""
        key = auth.create_api_key(user_id="user@example.com", role=Role.RESEARCHER)

        result = auth.authorize_request(api_key=key, permission=Permission.COUNT)

        assert result["authorized"] is True
        assert result["user_id"] == "user@example.com"
        assert result["role"] == "researcher"

    def test_authorize_request_invalid_key(self, auth):
        """Test authorizing with invalid key."""
        result = auth.authorize_request(api_key="invalid_key", permission=Permission.COUNT)

        assert result["authorized"] is False
        assert "Invalid" in result["reason"]

    def test_authorize_request_permission_denied(self, auth):
        """Test authorizing with insufficient permission."""
        key = auth.create_api_key(user_id="user@example.com", role=Role.RESEARCHER)

        result = auth.authorize_request(
            api_key=key, permission=Permission.ADMIN  # Researcher doesn't have this
        )

        assert result["authorized"] is False
        assert "Permission denied" in result["reason"]

    def test_authorize_request_database_denied(self, auth):
        """Test authorizing with database access denied."""
        key = auth.create_api_key(user_id="user@example.com", allowed_databases=["MaizeGDB"])

        result = auth.authorize_request(
            api_key=key, permission=Permission.COUNT, database="SoyBase"  # Not in allowed list
        )

        assert result["authorized"] is False
        assert "Access denied" in result["reason"]

    def test_authorize_request_rate_limited(self, auth):
        """Test authorizing when rate limited."""
        key = auth.create_api_key(user_id="user@example.com", rate_limit=5)

        # Make 5 requests (at limit)
        for _ in range(5):
            auth.authorize_request(api_key=key, permission=Permission.EXISTS)

        # 6th request should be rate limited
        result = auth.authorize_request(api_key=key, permission=Permission.EXISTS)

        assert result["authorized"] is False
        assert "Rate limit" in result["reason"]

    def test_revoke_key_success(self, auth):
        """Test revoking an existing key."""
        key = auth.create_api_key(user_id="user@example.com")
        key_id = key.split(".")[0]

        result = auth.revoke_key(key_id)
        assert result is True

        # Key should no longer validate
        assert auth.validate_key(key) is None

    def test_revoke_key_nonexistent(self, auth):
        """Test revoking a nonexistent key."""
        result = auth.revoke_key("ak_nonexistent")
        assert result is False

    def test_list_keys_all(self, auth):
        """Test listing all keys."""
        auth.create_api_key(user_id="user1@example.com")
        auth.create_api_key(user_id="user2@example.com")

        keys = auth.list_keys()
        assert len(keys) == 2

    def test_list_keys_by_user(self, auth):
        """Test listing keys for specific user."""
        auth.create_api_key(user_id="user1@example.com")
        auth.create_api_key(user_id="user1@example.com")
        auth.create_api_key(user_id="user2@example.com")

        keys = auth.list_keys(user_id="user1@example.com")
        assert len(keys) == 2
        assert all(k["user_id"] == "user1@example.com" for k in keys)

    def test_list_keys_includes_info(self, auth):
        """Test that listed keys include expected info."""
        auth.create_api_key(
            user_id="user@example.com", role=Role.CURATOR, allowed_databases=["MaizeGDB"]
        )

        keys = auth.list_keys()
        key = keys[0]

        assert "key_id" in key
        assert "user_id" in key
        assert "role" in key
        assert "created_at" in key
        assert "is_active" in key
        assert "allowed_databases" in key

        # Should not include key_hash or actual secret
        assert "key_hash" not in key


class TestAuditLogEntry:
    """Tests for AuditLogEntry dataclass."""

    def test_entry_creation(self):
        """Test creating an audit log entry."""
        entry = AuditLogEntry(
            timestamp=datetime.utcnow(),
            user_id="user@example.com",
            action="query",
            query_type="COUNT",
            parameters={"entity_id": "GENE001"},
            result_summary="Found in 2 databases",
        )

        assert entry.user_id == "user@example.com"
        assert entry.action == "query"
        assert entry.success is True

    def test_entry_with_error(self):
        """Test audit log entry with error."""
        entry = AuditLogEntry(
            timestamp=datetime.utcnow(),
            user_id="user@example.com",
            action="query",
            query_type="COUNT",
            parameters={},
            result_summary="",
            success=False,
            error="Permission denied",
        )

        assert entry.success is False
        assert entry.error == "Permission denied"


class TestAuditLogger:
    """Tests for AuditLogger class."""

    @pytest.fixture
    def logger(self):
        """Create an AuditLogger instance."""
        return AuditLogger()

    def test_log_entry(self, logger):
        """Test logging an entry."""
        logger.log(
            user_id="user@example.com",
            action="query",
            query_type="COUNT",
            parameters={"entity_id": "GENE001"},
            result_summary="Found in 2 databases",
        )

        entries = logger.get_entries()
        assert len(entries) == 1
        assert entries[0]["user_id"] == "user@example.com"

    def test_log_multiple_entries(self, logger):
        """Test logging multiple entries."""
        for i in range(5):
            logger.log(
                user_id=f"user{i}@example.com",
                action="query",
                query_type="COUNT",
                parameters={},
                result_summary="",
            )

        entries = logger.get_entries()
        assert len(entries) == 5

    def test_get_entries_by_user(self, logger):
        """Test filtering entries by user."""
        logger.log(
            user_id="user1@example.com",
            action="query",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user2@example.com",
            action="query",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user1@example.com",
            action="query",
            query_type="EXISTS",
            parameters={},
            result_summary="",
        )

        entries = logger.get_entries(user_id="user1@example.com")
        assert len(entries) == 2
        assert all(e["user_id"] == "user1@example.com" for e in entries)

    def test_get_entries_by_action(self, logger):
        """Test filtering entries by action."""
        logger.log(
            user_id="user@example.com",
            action="query",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user@example.com",
            action="admin",
            query_type="CREATE_KEY",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user@example.com",
            action="query",
            query_type="EXISTS",
            parameters={},
            result_summary="",
        )

        entries = logger.get_entries(action="query")
        assert len(entries) == 2
        assert all(e["action"] == "query" for e in entries)

    def test_get_entries_with_limit(self, logger):
        """Test limiting number of entries returned."""
        for i in range(10):
            logger.log(
                user_id="user@example.com",
                action="query",
                query_type="COUNT",
                parameters={},
                result_summary="",
            )

        entries = logger.get_entries(limit=5)
        assert len(entries) == 5

    def test_get_entries_since_time(self, logger):
        """Test filtering entries by time."""
        # Log some entries
        for i in range(3):
            logger.log(
                user_id="user@example.com",
                action="query",
                query_type="COUNT",
                parameters={},
                result_summary="",
            )

        # Get timestamp after all entries
        now = datetime.utcnow()

        # Entries since now should be empty
        entries = logger.get_entries(since=now + timedelta(seconds=1))
        assert len(entries) == 0

        # Entries since past should include all
        entries = logger.get_entries(since=now - timedelta(hours=1))
        assert len(entries) == 3

    def test_max_entries_limit(self):
        """Test that logger respects max entries limit."""
        logger = AuditLogger(max_entries=10)

        # Log 15 entries
        for i in range(15):
            logger.log(
                user_id=f"user{i}@example.com",
                action="query",
                query_type="COUNT",
                parameters={},
                result_summary="",
            )

        # Should only keep most recent 10
        entries = logger.get_entries(limit=100)
        assert len(entries) == 10

    def test_entries_ordered_newest_first(self, logger):
        """Test that entries are returned newest first."""
        logger.log(
            user_id="user1@example.com",
            action="first",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user2@example.com",
            action="second",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )
        logger.log(
            user_id="user3@example.com",
            action="third",
            query_type="COUNT",
            parameters={},
            result_summary="",
        )

        entries = logger.get_entries()
        assert entries[0]["action"] == "third"  # Most recent first
        assert entries[2]["action"] == "first"


class TestAuthIntegration:
    """Integration tests for authentication system."""

    @pytest.fixture
    def auth_with_users(self):
        """Create auth manager with multiple users."""
        auth = AuthManager()

        # Create users with different roles
        auth.researcher_key = auth.create_api_key(
            user_id="researcher@university.edu",
            role=Role.RESEARCHER,
            allowed_databases=["MaizeGDB", "SoyBase"],
        )

        auth.curator_key = auth.create_api_key(user_id="curator@database.org", role=Role.CURATOR)

        auth.admin_key = auth.create_api_key(user_id="admin@agbiodata.org", role=Role.ADMIN)

        return auth

    def test_researcher_workflow(self, auth_with_users):
        """Test typical researcher workflow."""
        auth = auth_with_users

        # Can do basic queries
        result = auth.authorize_request(
            api_key=auth.researcher_key, permission=Permission.COUNT, database="MaizeGDB"
        )
        assert result["authorized"] is True

        # Cannot do intersection queries
        result = auth.authorize_request(
            api_key=auth.researcher_key, permission=Permission.INTERSECT
        )
        assert result["authorized"] is False

        # Cannot access unauthorized database
        result = auth.authorize_request(
            api_key=auth.researcher_key, permission=Permission.COUNT, database="Gramene"
        )
        assert result["authorized"] is False

    def test_curator_workflow(self, auth_with_users):
        """Test typical curator workflow."""
        auth = auth_with_users

        # Can do intersection queries
        result = auth.authorize_request(
            api_key=auth.curator_key, permission=Permission.INTERSECT, database="MaizeGDB"
        )
        assert result["authorized"] is True

        # Cannot do admin operations
        result = auth.authorize_request(api_key=auth.curator_key, permission=Permission.ADMIN)
        assert result["authorized"] is False

    def test_admin_workflow(self, auth_with_users):
        """Test typical admin workflow."""
        auth = auth_with_users

        # Can do everything
        for perm in Permission:
            result = auth.authorize_request(api_key=auth.admin_key, permission=perm)
            assert result["authorized"] is True, f"Admin should have {perm}"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
