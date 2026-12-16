"""
API Middleware for AgBioData MCP.

Production-ready middleware components:
- Rate limiting (token bucket algorithm)
- API key authentication with configurable storage
- Request logging with structured output
- Metrics collection
"""

import hashlib
import json
import logging
import os
import threading
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from functools import wraps
from typing import Any, Callable, Dict, Optional

from fastapi import HTTPException, Request, status
from starlette.middleware.base import BaseHTTPMiddleware
from starlette.responses import JSONResponse, Response

logger = logging.getLogger(__name__)


# =============================================================================
# Rate Limiting
# =============================================================================


@dataclass
class RateLimitConfig:
    """Rate limit configuration."""

    requests_per_minute: int = 60
    requests_per_hour: int = 1000
    burst_size: int = 10  # Allow short bursts


@dataclass
class RateLimitBucket:
    """Token bucket for rate limiting."""

    tokens: float
    last_update: float
    requests_this_minute: int = 0
    requests_this_hour: int = 0
    minute_start: float = field(default_factory=time.time)
    hour_start: float = field(default_factory=time.time)


class RateLimiter:
    """
    Token bucket rate limiter with per-client tracking.

    Supports:
    - Per-minute and per-hour limits
    - Burst allowance
    - Different limits for authenticated vs anonymous users
    """

    def __init__(
        self,
        default_config: Optional[RateLimitConfig] = None,
        authenticated_config: Optional[RateLimitConfig] = None,
    ):
        self.default_config = default_config or RateLimitConfig(
            requests_per_minute=60,
            requests_per_hour=500,
            burst_size=10,
        )
        self.authenticated_config = authenticated_config or RateLimitConfig(
            requests_per_minute=300,
            requests_per_hour=5000,
            burst_size=50,
        )
        self.buckets: Dict[str, RateLimitBucket] = {}
        self._lock = threading.Lock()
        self._cleanup_interval = 300  # Cleanup old buckets every 5 minutes
        self._last_cleanup = time.time()

    def _get_client_id(self, request: Request, api_key: Optional[str] = None) -> str:
        """Get unique client identifier."""
        if api_key:
            return f"key:{hashlib.sha256(api_key.encode()).hexdigest()[:16]}"

        # Use IP address for anonymous clients
        forwarded = request.headers.get("X-Forwarded-For")
        if forwarded:
            ip = forwarded.split(",")[0].strip()
        else:
            ip = request.client.host if request.client else "unknown"

        return f"ip:{ip}"

    def _get_or_create_bucket(self, client_id: str, config: RateLimitConfig) -> RateLimitBucket:
        """Get or create a rate limit bucket for a client."""
        with self._lock:
            # Periodic cleanup
            if time.time() - self._last_cleanup > self._cleanup_interval:
                self._cleanup_old_buckets()

            if client_id not in self.buckets:
                self.buckets[client_id] = RateLimitBucket(
                    tokens=config.burst_size,
                    last_update=time.time(),
                )

            return self.buckets[client_id]

    def _cleanup_old_buckets(self):
        """Remove buckets that haven't been used in an hour."""
        cutoff = time.time() - 3600
        self.buckets = {k: v for k, v in self.buckets.items() if v.last_update > cutoff}
        self._last_cleanup = time.time()

    def check_rate_limit(
        self,
        request: Request,
        api_key: Optional[str] = None,
    ) -> tuple[bool, Dict[str, Any]]:
        """
        Check if request is within rate limits.

        Returns:
            (allowed, headers): Whether request is allowed and rate limit headers
        """
        is_authenticated = api_key is not None
        config = self.authenticated_config if is_authenticated else self.default_config
        client_id = self._get_client_id(request, api_key)

        bucket = self._get_or_create_bucket(client_id, config)
        now = time.time()

        with self._lock:
            # Reset minute counter if needed
            if now - bucket.minute_start >= 60:
                bucket.requests_this_minute = 0
                bucket.minute_start = now

            # Reset hour counter if needed
            if now - bucket.hour_start >= 3600:
                bucket.requests_this_hour = 0
                bucket.hour_start = now

            # Refill tokens based on time passed
            time_passed = now - bucket.last_update
            tokens_to_add = time_passed * (config.requests_per_minute / 60)
            bucket.tokens = min(config.burst_size, bucket.tokens + tokens_to_add)
            bucket.last_update = now

            # Check limits
            minute_remaining = config.requests_per_minute - bucket.requests_this_minute
            hour_remaining = config.requests_per_hour - bucket.requests_this_hour

            headers = {
                "X-RateLimit-Limit-Minute": str(config.requests_per_minute),
                "X-RateLimit-Remaining-Minute": str(max(0, minute_remaining - 1)),
                "X-RateLimit-Limit-Hour": str(config.requests_per_hour),
                "X-RateLimit-Remaining-Hour": str(max(0, hour_remaining - 1)),
                "X-RateLimit-Reset": str(int(bucket.minute_start + 60)),
            }

            # Check if request is allowed
            if bucket.tokens < 1:
                headers["Retry-After"] = str(int(60 - (now - bucket.minute_start)))
                return False, headers

            if bucket.requests_this_minute >= config.requests_per_minute:
                headers["Retry-After"] = str(int(60 - (now - bucket.minute_start)))
                return False, headers

            if bucket.requests_this_hour >= config.requests_per_hour:
                headers["Retry-After"] = str(int(3600 - (now - bucket.hour_start)))
                return False, headers

            # Allow request and update counters
            bucket.tokens -= 1
            bucket.requests_this_minute += 1
            bucket.requests_this_hour += 1

            return True, headers


class RateLimitMiddleware(BaseHTTPMiddleware):
    """FastAPI middleware for rate limiting."""

    def __init__(self, app, rate_limiter: Optional[RateLimiter] = None):
        super().__init__(app)
        self.rate_limiter = rate_limiter or RateLimiter()

    async def dispatch(self, request: Request, call_next) -> Response:
        # Skip rate limiting for health endpoints
        if request.url.path.startswith("/health"):
            return await call_next(request)

        # Get API key if present
        api_key = request.headers.get("X-API-Key")

        # Check rate limit
        allowed, headers = self.rate_limiter.check_rate_limit(request, api_key)

        if not allowed:
            response = JSONResponse(
                status_code=status.HTTP_429_TOO_MANY_REQUESTS,
                content={
                    "error": "Rate limit exceeded",
                    "detail": "Too many requests. Please try again later.",
                    "status_code": 429,
                },
            )
            for key, value in headers.items():
                response.headers[key] = value
            return response

        # Process request
        response = await call_next(request)

        # Add rate limit headers
        for key, value in headers.items():
            response.headers[key] = value

        return response


# =============================================================================
# API Key Management
# =============================================================================


@dataclass
class APIKeyInfo:
    """API key information."""

    key_hash: str
    name: str
    created_at: datetime
    expires_at: Optional[datetime] = None
    rate_limit_override: Optional[RateLimitConfig] = None
    scopes: list = field(default_factory=list)
    enabled: bool = True
    metadata: dict = field(default_factory=dict)


class APIKeyManager:
    """
    API key management with configurable storage backends.

    For production, extend with database or Redis storage.
    """

    def __init__(self, storage_backend: str = "memory"):
        self.storage_backend = storage_backend
        self._keys: Dict[str, APIKeyInfo] = {}
        self._load_default_keys()

    def _load_default_keys(self):
        """Load default API keys from environment."""
        # Demo key (always available in development)
        env = os.environ.get("AGBIODATA_ENV", "development")
        if env == "development":
            demo_hash = self._hash_key("demo-api-key-12345")
            self._keys[demo_hash] = APIKeyInfo(
                key_hash=demo_hash,
                name="Demo User",
                created_at=datetime.now(),
                scopes=["read", "enrichment", "blast"],
            )

        # Load keys from environment
        api_keys_json = os.environ.get("API_KEYS")
        if api_keys_json:
            try:
                keys_config = json.loads(api_keys_json)
                for key_config in keys_config:
                    key_hash = self._hash_key(key_config["key"])
                    self._keys[key_hash] = APIKeyInfo(
                        key_hash=key_hash,
                        name=key_config.get("name", "Unknown"),
                        created_at=datetime.now(),
                        scopes=key_config.get("scopes", ["read"]),
                    )
            except (json.JSONDecodeError, KeyError) as e:
                logger.warning(f"Failed to parse API_KEYS: {e}")

    @staticmethod
    def _hash_key(key: str) -> str:
        """Hash an API key for secure storage."""
        return hashlib.sha256(key.encode()).hexdigest()

    def validate_key(self, api_key: str) -> Optional[APIKeyInfo]:
        """Validate an API key and return its info."""
        key_hash = self._hash_key(api_key)
        key_info = self._keys.get(key_hash)

        if not key_info:
            return None

        if not key_info.enabled:
            return None

        if key_info.expires_at and key_info.expires_at < datetime.now():
            return None

        return key_info

    def create_key(
        self,
        name: str,
        scopes: Optional[list] = None,
        expires_in_days: Optional[int] = None,
    ) -> str:
        """Create a new API key."""
        import secrets

        # Generate secure key
        key = f"agbd_{secrets.token_urlsafe(32)}"
        key_hash = self._hash_key(key)

        expires_at = None
        if expires_in_days:
            expires_at = datetime.now() + timedelta(days=expires_in_days)

        self._keys[key_hash] = APIKeyInfo(
            key_hash=key_hash,
            name=name,
            created_at=datetime.now(),
            expires_at=expires_at,
            scopes=scopes or ["read"],
        )

        return key  # Only time the actual key is returned

    def revoke_key(self, api_key: str) -> bool:
        """Revoke an API key."""
        key_hash = self._hash_key(api_key)
        if key_hash in self._keys:
            self._keys[key_hash].enabled = False
            return True
        return False


# Global API key manager instance
_api_key_manager: Optional[APIKeyManager] = None


def get_api_key_manager() -> APIKeyManager:
    """Get the global API key manager."""
    global _api_key_manager
    if _api_key_manager is None:
        _api_key_manager = APIKeyManager()
    return _api_key_manager


# =============================================================================
# Structured Logging
# =============================================================================


@dataclass
class RequestLog:
    """Structured request log entry."""

    request_id: str
    timestamp: str
    method: str
    path: str
    status_code: int
    duration_ms: float
    client_ip: str
    user_agent: Optional[str]
    api_key_name: Optional[str]
    error: Optional[str] = None

    def to_dict(self) -> dict:
        return {
            "request_id": self.request_id,
            "timestamp": self.timestamp,
            "method": self.method,
            "path": self.path,
            "status_code": self.status_code,
            "duration_ms": self.duration_ms,
            "client_ip": self.client_ip,
            "user_agent": self.user_agent,
            "api_key_name": self.api_key_name,
            "error": self.error,
        }

    def to_json(self) -> str:
        return json.dumps(self.to_dict())


class StructuredLogger:
    """Structured logging for requests."""

    def __init__(self, log_format: str = "json"):
        self.log_format = log_format
        self.logger = logging.getLogger("agbiodata.api.requests")

    def log_request(self, log_entry: RequestLog):
        """Log a request."""
        if self.log_format == "json":
            self.logger.info(log_entry.to_json())
        else:
            self.logger.info(
                f"{log_entry.method} {log_entry.path} "
                f"{log_entry.status_code} {log_entry.duration_ms:.2f}ms"
            )


# =============================================================================
# Metrics Collection
# =============================================================================


class MetricsCollector:
    """
    Simple metrics collector.

    For production, integrate with Prometheus/StatsD/Datadog.
    """

    def __init__(self):
        self._request_counts: Dict[str, int] = defaultdict(int)
        self._request_durations: Dict[str, list] = defaultdict(list)
        self._error_counts: Dict[str, int] = defaultdict(int)
        self._lock = threading.Lock()
        self._max_durations = 1000  # Keep last 1000 durations per endpoint

    def record_request(
        self,
        method: str,
        path: str,
        status_code: int,
        duration_ms: float,
    ):
        """Record a request metric."""
        with self._lock:
            key = f"{method}:{path}"
            self._request_counts[key] += 1

            # Track duration
            durations = self._request_durations[key]
            durations.append(duration_ms)
            if len(durations) > self._max_durations:
                self._request_durations[key] = durations[-self._max_durations :]

            # Track errors
            if status_code >= 400:
                error_key = f"{method}:{path}:{status_code}"
                self._error_counts[error_key] += 1

    def get_metrics(self) -> dict:
        """Get current metrics."""
        with self._lock:
            metrics = {
                "total_requests": sum(self._request_counts.values()),
                "total_errors": sum(self._error_counts.values()),
                "endpoints": {},
            }

            for key, count in self._request_counts.items():
                durations = self._request_durations.get(key, [])
                metrics["endpoints"][key] = {
                    "count": count,
                    "avg_duration_ms": sum(durations) / len(durations) if durations else 0,
                    "min_duration_ms": min(durations) if durations else 0,
                    "max_duration_ms": max(durations) if durations else 0,
                }

            return metrics


# Global metrics collector
_metrics_collector: Optional[MetricsCollector] = None


def get_metrics_collector() -> MetricsCollector:
    """Get the global metrics collector."""
    global _metrics_collector
    if _metrics_collector is None:
        _metrics_collector = MetricsCollector()
    return _metrics_collector


# =============================================================================
# Combined Logging/Metrics Middleware
# =============================================================================


class LoggingMetricsMiddleware(BaseHTTPMiddleware):
    """Middleware for request logging and metrics collection."""

    def __init__(
        self,
        app,
        structured_logger: Optional[StructuredLogger] = None,
        metrics_collector: Optional[MetricsCollector] = None,
        api_key_manager: Optional[APIKeyManager] = None,
    ):
        super().__init__(app)
        self.logger = structured_logger or StructuredLogger()
        self.metrics = metrics_collector or get_metrics_collector()
        self.api_key_manager = api_key_manager or get_api_key_manager()

    async def dispatch(self, request: Request, call_next) -> Response:
        import secrets

        start_time = time.time()
        request_id = secrets.token_hex(8)

        # Get client info
        forwarded = request.headers.get("X-Forwarded-For")
        client_ip = (
            forwarded.split(",")[0].strip()
            if forwarded
            else (request.client.host if request.client else "unknown")
        )
        user_agent = request.headers.get("User-Agent")

        # Get API key info
        api_key = request.headers.get("X-API-Key")
        api_key_name = None
        if api_key:
            key_info = self.api_key_manager.validate_key(api_key)
            if key_info:
                api_key_name = key_info.name

        # Store request ID for later use
        request.state.request_id = request_id

        # Process request
        error = None
        try:
            response = await call_next(request)
            status_code = response.status_code
        except Exception as e:
            error = str(e)
            status_code = 500
            raise
        finally:
            duration_ms = (time.time() - start_time) * 1000

            # Log request
            log_entry = RequestLog(
                request_id=request_id,
                timestamp=datetime.now().isoformat(),
                method=request.method,
                path=request.url.path,
                status_code=status_code,
                duration_ms=duration_ms,
                client_ip=client_ip,
                user_agent=user_agent,
                api_key_name=api_key_name,
                error=error,
            )
            self.logger.log_request(log_entry)

            # Record metrics
            self.metrics.record_request(
                method=request.method,
                path=request.url.path,
                status_code=status_code,
                duration_ms=duration_ms,
            )

        # Add request ID header
        response.headers["X-Request-ID"] = request_id
        response.headers["X-Response-Time"] = f"{duration_ms:.2f}ms"

        return response
