"""
Authentication and Authorization for AgBioData MCP.

Provides:
- API key authentication
- Role-based access control (RBAC)
- Query permissions per database
- Rate limiting

In production, this would integrate with:
- ORCID for researcher authentication
- ELIXIR AAI for federated identity
- Institution-specific identity providers
"""

import hashlib
import logging
import secrets
import time
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone


def utcnow() -> datetime:
    """Current UTC time as a naive datetime (replaces deprecated datetime.utcnow)."""
    return datetime.now(timezone.utc).replace(tzinfo=None)


from enum import Enum
from typing import Any, Dict, List, Optional, Set

logger = logging.getLogger(__name__)


class Permission(Enum):
    """Query permissions."""

    # Basic queries
    EXISTS = "exists"  # Check if entity exists
    COUNT = "count"  # Count queries
    CARDINALITY = "cardinality"  # Intersection size

    # More sensitive queries
    INTERSECT = "intersect"  # Get actual intersection elements
    AGGREGATE = "aggregate"  # Compute statistics

    # Administrative
    ADMIN = "admin"  # Full access


class Role(Enum):
    """User roles with predefined permissions."""

    ANONYMOUS = "anonymous"  # Very limited access
    RESEARCHER = "researcher"  # Standard research queries
    CURATOR = "curator"  # Can see more details
    ADMIN = "admin"  # Full access


# Role -> Permissions mapping
ROLE_PERMISSIONS: Dict[Role, Set[Permission]] = {
    Role.ANONYMOUS: {Permission.EXISTS},
    Role.RESEARCHER: {
        Permission.EXISTS,
        Permission.COUNT,
        Permission.CARDINALITY,
    },
    Role.CURATOR: {
        Permission.EXISTS,
        Permission.COUNT,
        Permission.CARDINALITY,
        Permission.INTERSECT,
    },
    Role.ADMIN: set(Permission),  # All permissions
}


@dataclass
class APIKey:
    """An API key for authentication."""

    key_id: str
    key_hash: str  # Store hash, not actual key
    user_id: str
    role: Role
    created_at: datetime
    expires_at: Optional[datetime] = None
    allowed_databases: Optional[Set[str]] = None  # None = all
    rate_limit: int = 100  # requests per minute
    is_active: bool = True
    metadata: Dict[str, Any] = field(default_factory=dict)

    def is_expired(self) -> bool:
        if self.expires_at is None:
            return False
        return utcnow() > self.expires_at

    def can_access_database(self, database: str) -> bool:
        if self.allowed_databases is None:
            return True
        return database in self.allowed_databases

    def has_permission(self, permission: Permission) -> bool:
        return permission in ROLE_PERMISSIONS.get(self.role, set())


@dataclass
class RateLimitEntry:
    """Track rate limit for a key."""

    key_id: str
    window_start: datetime
    request_count: int = 0


class AuthManager:
    """
    Manages authentication and authorization.

    Usage:
        auth = AuthManager()

        # Create API key for a researcher
        key = auth.create_api_key(
            user_id="researcher@university.edu",
            role=Role.RESEARCHER,
            allowed_databases=["MaizeGDB", "SoyBase"]
        )

        # Validate a request
        result = auth.authorize_request(
            api_key="ak_...",
            permission=Permission.COUNT,
            database="MaizeGDB"
        )
    """

    def __init__(self):
        self._keys: Dict[str, APIKey] = {}
        self._rate_limits: Dict[str, RateLimitEntry] = {}
        self._rate_limit_window = 60  # seconds

    def create_api_key(
        self,
        user_id: str,
        role: Role = Role.RESEARCHER,
        allowed_databases: Optional[List[str]] = None,
        expires_in_days: Optional[int] = 365,
        rate_limit: int = 100,
    ) -> str:
        """
        Create a new API key.

        Returns the actual key (only shown once).
        """
        # Generate key
        key_id = f"ak_{secrets.token_hex(8)}"
        key_secret = secrets.token_urlsafe(32)
        full_key = f"{key_id}.{key_secret}"

        # Hash for storage
        key_hash = hashlib.sha256(full_key.encode()).hexdigest()

        # Calculate expiry
        expires_at = None
        if expires_in_days:
            expires_at = utcnow() + timedelta(days=expires_in_days)

        # Create key object
        api_key = APIKey(
            key_id=key_id,
            key_hash=key_hash,
            user_id=user_id,
            role=role,
            created_at=utcnow(),
            expires_at=expires_at,
            allowed_databases=set(allowed_databases) if allowed_databases else None,
            rate_limit=rate_limit,
        )

        self._keys[key_id] = api_key
        logger.info(f"Created API key {key_id} for {user_id} with role {role.value}")

        return full_key

    def validate_key(self, api_key: str) -> Optional[APIKey]:
        """
        Validate an API key and return key info if valid.
        """
        if not api_key or "." not in api_key:
            return None

        key_id = api_key.split(".")[0]
        key_hash = hashlib.sha256(api_key.encode()).hexdigest()

        stored_key = self._keys.get(key_id)
        if not stored_key:
            return None

        # Constant-time comparison
        if not secrets.compare_digest(key_hash, stored_key.key_hash):
            return None

        if not stored_key.is_active:
            return None

        if stored_key.is_expired():
            return None

        return stored_key

    def check_rate_limit(self, key_id: str, limit: int) -> bool:
        """
        Check if request is within rate limit.

        Returns True if allowed, False if rate limited.
        """
        now = utcnow()
        entry = self._rate_limits.get(key_id)

        if entry is None:
            # First request
            self._rate_limits[key_id] = RateLimitEntry(
                key_id=key_id, window_start=now, request_count=1
            )
            return True

        # Check if window has expired
        window_age = (now - entry.window_start).total_seconds()
        if window_age > self._rate_limit_window:
            # Reset window
            entry.window_start = now
            entry.request_count = 1
            return True

        # Check count
        if entry.request_count >= limit:
            return False

        entry.request_count += 1
        return True

    def authorize_request(
        self,
        api_key: str,
        permission: Permission,
        database: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Authorize a request.

        Returns:
            {
                "authorized": bool,
                "reason": str (if not authorized),
                "user_id": str (if authorized),
                "role": str (if authorized),
            }
        """
        # Validate key
        key_info = self.validate_key(api_key)
        if not key_info:
            return {"authorized": False, "reason": "Invalid or expired API key"}

        # Check rate limit
        if not self.check_rate_limit(key_info.key_id, key_info.rate_limit):
            return {
                "authorized": False,
                "reason": f"Rate limit exceeded ({key_info.rate_limit}/min)",
            }

        # Check permission
        if not key_info.has_permission(permission):
            return {
                "authorized": False,
                "reason": f"Permission denied: {permission.value} requires higher role",
            }

        # Check database access
        if database and not key_info.can_access_database(database):
            return {"authorized": False, "reason": f"Access denied to database: {database}"}

        return {
            "authorized": True,
            "user_id": key_info.user_id,
            "role": key_info.role.value,
        }

    def revoke_key(self, key_id: str) -> bool:
        """Revoke an API key."""
        if key_id in self._keys:
            self._keys[key_id].is_active = False
            logger.info(f"Revoked API key {key_id}")
            return True
        return False

    def list_keys(self, user_id: Optional[str] = None) -> List[Dict[str, Any]]:
        """List API keys (without secrets)."""
        keys = []
        for key in self._keys.values():
            if user_id and key.user_id != user_id:
                continue
            keys.append(
                {
                    "key_id": key.key_id,
                    "user_id": key.user_id,
                    "role": key.role.value,
                    "created_at": key.created_at.isoformat(),
                    "expires_at": key.expires_at.isoformat() if key.expires_at else None,
                    "is_active": key.is_active,
                    "allowed_databases": (
                        list(key.allowed_databases) if key.allowed_databases else None
                    ),
                }
            )
        return keys


@dataclass
class AuditLogEntry:
    """An entry in the audit log."""

    timestamp: datetime
    user_id: str
    action: str
    query_type: str
    parameters: Dict[str, Any]
    result_summary: str
    ip_address: Optional[str] = None
    success: bool = True
    error: Optional[str] = None


class AuditLogger:
    """
    Audit logging for compliance and security.

    Logs all queries with:
    - Who made the query
    - What they queried for
    - When
    - Result (success/failure, size)
    """

    def __init__(self, max_entries: int = 100000):
        self._entries: List[AuditLogEntry] = []
        self._max_entries = max_entries

    def log(
        self,
        user_id: str,
        action: str,
        query_type: str,
        parameters: Dict[str, Any],
        result_summary: str,
        ip_address: Optional[str] = None,
        success: bool = True,
        error: Optional[str] = None,
    ) -> None:
        """Log a query."""
        entry = AuditLogEntry(
            timestamp=utcnow(),
            user_id=user_id,
            action=action,
            query_type=query_type,
            parameters=parameters,
            result_summary=result_summary,
            ip_address=ip_address,
            success=success,
            error=error,
        )
        self._entries.append(entry)

        # Trim if too many entries
        if len(self._entries) > self._max_entries:
            self._entries = self._entries[-self._max_entries :]

        # Also log to standard logger
        log_msg = f"AUDIT: user={user_id} action={action} query={query_type} success={success}"
        if success:
            logger.info(log_msg)
        else:
            logger.warning(f"{log_msg} error={error}")

    def get_entries(
        self,
        user_id: Optional[str] = None,
        action: Optional[str] = None,
        since: Optional[datetime] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """Query audit log entries."""
        results = []
        for entry in reversed(self._entries):
            if user_id and entry.user_id != user_id:
                continue
            if action and entry.action != action:
                continue
            if since and entry.timestamp < since:
                continue

            results.append(
                {
                    "timestamp": entry.timestamp.isoformat(),
                    "user_id": entry.user_id,
                    "action": entry.action,
                    "query_type": entry.query_type,
                    "parameters": entry.parameters,
                    "result_summary": entry.result_summary,
                    "success": entry.success,
                    "error": entry.error,
                }
            )

            if len(results) >= limit:
                break

        return results

    def export(self, filepath: str) -> int:
        """Export audit log to file."""
        import json

        entries = self.get_entries(limit=len(self._entries))
        with open(filepath, "w") as f:
            json.dump(entries, f, indent=2)
        return len(entries)
