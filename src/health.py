"""
Health Checks for AgBioData MCP.

Provides health check endpoints for monitoring all database connections
and system components.

Usage:
    from health import HealthChecker, get_health_checker

    checker = get_health_checker()

    # Check all services
    results = checker.check_all()

    # Check specific service
    result = checker.check("ensembl")

    # Get overall system health
    status = checker.get_system_status()
"""

import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from datetime import datetime
from enum import Enum
from typing import Any, Callable, Dict, List, Optional

logger = logging.getLogger(__name__)


class HealthState(Enum):
    """Health states."""

    HEALTHY = "healthy"
    DEGRADED = "degraded"  # Some services down
    UNHEALTHY = "unhealthy"


@dataclass
class ServiceHealth:
    """Health status of a single service."""

    name: str
    healthy: bool
    latency_ms: Optional[float] = None
    message: Optional[str] = None
    error: Optional[str] = None
    details: Dict[str, Any] = field(default_factory=dict)
    checked_at: datetime = field(default_factory=datetime.now)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "healthy": self.healthy,
            "latency_ms": round(self.latency_ms, 2) if self.latency_ms else None,
            "message": self.message,
            "error": self.error,
            "details": self.details,
            "checked_at": self.checked_at.isoformat(),
        }


@dataclass
class SystemHealth:
    """Overall system health status."""

    state: HealthState
    healthy_services: int
    total_services: int
    services: List[ServiceHealth]
    checked_at: datetime = field(default_factory=datetime.now)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "state": self.state.value,
            "healthy": self.state == HealthState.HEALTHY,
            "healthy_services": self.healthy_services,
            "total_services": self.total_services,
            "services": [s.to_dict() for s in self.services],
            "checked_at": self.checked_at.isoformat(),
        }


class HealthChecker:
    """
    Health checker for all AgBioData MCP services.

    Provides:
    - Individual service health checks
    - Parallel health checks for all services
    - Overall system health status
    - Caching to prevent excessive checking

    Example:
        checker = HealthChecker()

        # Check all services
        health = checker.check_all()
        print(f"System state: {health.state.value}")

        # Check specific service
        ensembl = checker.check("ensembl")
        print(f"Ensembl healthy: {ensembl.healthy}")
    """

    def __init__(
        self,
        timeout: float = 10.0,
        cache_ttl: float = 30.0,
        max_workers: int = 5,
    ):
        """
        Initialize health checker.

        Args:
            timeout: Timeout for each health check (seconds)
            cache_ttl: How long to cache results (seconds)
            max_workers: Maximum concurrent checks
        """
        self.timeout = timeout
        self.cache_ttl = cache_ttl
        self.max_workers = max_workers

        self._checks: Dict[str, Callable[[], ServiceHealth]] = {}
        self._cache: Dict[str, tuple] = {}  # name -> (result, timestamp)

        # Register default checks
        self._register_default_checks()

    def _register_default_checks(self):
        """Register health checks for all known services."""
        # Ensembl Plants
        self.register("ensembl", self._check_ensembl)

        # UniProt
        self.register("uniprot", self._check_uniprot)

        # NCBI
        self.register("ncbi", self._check_ncbi)

        # SoyBase
        self.register("soybase", self._check_soybase)

        # NCBI BLAST
        self.register("ncbi_blast", self._check_ncbi_blast)

    def register(self, name: str, check_func: Callable[[], ServiceHealth]):
        """Register a health check function."""
        self._checks[name] = check_func
        logger.debug(f"Registered health check: {name}")

    def _check_with_timeout(self, name: str) -> ServiceHealth:
        """Run a health check with timeout."""
        check_func = self._checks.get(name)
        if not check_func:
            return ServiceHealth(
                name=name,
                healthy=False,
                error=f"Unknown service: {name}",
            )

        start_time = time.time()

        try:
            # Check cache first
            if name in self._cache:
                cached_result, cached_time = self._cache[name]
                if time.time() - cached_time < self.cache_ttl:
                    return cached_result

            # Run the check
            result = check_func()
            result.latency_ms = (time.time() - start_time) * 1000

            # Cache the result
            self._cache[name] = (result, time.time())

            return result

        except Exception as e:
            logger.error(f"Health check failed for {name}: {e}")
            return ServiceHealth(
                name=name,
                healthy=False,
                latency_ms=(time.time() - start_time) * 1000,
                error=str(e),
            )

    def check(self, name: str) -> ServiceHealth:
        """Check health of a specific service."""
        return self._check_with_timeout(name)

    def check_all(self, parallel: bool = True) -> SystemHealth:
        """
        Check health of all registered services.

        Args:
            parallel: Whether to run checks in parallel

        Returns:
            SystemHealth object with all results
        """
        results = []

        if parallel:
            with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
                futures = {
                    executor.submit(self._check_with_timeout, name): name
                    for name in self._checks.keys()
                }

                for future in as_completed(futures, timeout=self.timeout * 2):
                    try:
                        results.append(future.result())
                    except Exception as e:
                        name = futures[future]
                        results.append(
                            ServiceHealth(
                                name=name,
                                healthy=False,
                                error=str(e),
                            )
                        )
        else:
            for name in self._checks.keys():
                results.append(self._check_with_timeout(name))

        # Calculate overall health
        healthy_count = sum(1 for r in results if r.healthy)
        total_count = len(results)

        if healthy_count == total_count:
            state = HealthState.HEALTHY
        elif healthy_count > 0:
            state = HealthState.DEGRADED
        else:
            state = HealthState.UNHEALTHY

        return SystemHealth(
            state=state,
            healthy_services=healthy_count,
            total_services=total_count,
            services=results,
        )

    def get_system_status(self) -> Dict[str, Any]:
        """Get system status as dictionary (for API responses)."""
        health = self.check_all()
        return health.to_dict()

    def clear_cache(self):
        """Clear the health check cache."""
        self._cache.clear()

    # =========================================================================
    # Individual Health Check Implementations
    # =========================================================================

    def _check_ensembl(self) -> ServiceHealth:
        """Check Ensembl Plants API health."""
        try:
            # Try multiple import paths for different contexts
            try:
                from src.adapters.ensembl_client import get_ensembl_plants_client
            except ImportError:
                try:
                    from adapters.ensembl_client import get_ensembl_plants_client
                except ImportError:
                    import os
                    import sys

                    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "adapters"))
                    from ensembl_client import get_ensembl_plants_client

            with get_ensembl_plants_client() as client:
                if client.ping():
                    # Also verify we can get species list
                    species = client.get_species_list()
                    return ServiceHealth(
                        name="ensembl",
                        healthy=True,
                        message="API responding",
                        details={"species_count": len(species)},
                    )
                else:
                    return ServiceHealth(
                        name="ensembl",
                        healthy=False,
                        error="API ping failed",
                    )

        except Exception as e:
            return ServiceHealth(
                name="ensembl",
                healthy=False,
                error=str(e),
            )

    def _check_uniprot(self) -> ServiceHealth:
        """Check UniProt API health."""
        try:
            try:
                from src.adapters.uniprot_client import get_uniprot_client
            except ImportError:
                try:
                    from adapters.uniprot_client import get_uniprot_client
                except ImportError:
                    import os
                    import sys

                    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "adapters"))
                    from uniprot_client import get_uniprot_client

            with get_uniprot_client() as client:
                # Try a simple search
                results, _ = client.search_proteins(
                    query="test",
                    limit=1,
                )
                return ServiceHealth(
                    name="uniprot",
                    healthy=True,
                    message="API responding",
                )

        except Exception as e:
            return ServiceHealth(
                name="uniprot",
                healthy=False,
                error=str(e),
            )

    def _check_ncbi(self) -> ServiceHealth:
        """Check NCBI E-utilities health."""
        try:
            try:
                from src.adapters.ncbi_client import get_ncbi_client
            except ImportError:
                try:
                    from adapters.ncbi_client import get_ncbi_client
                except ImportError:
                    import os
                    import sys

                    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "adapters"))
                    from ncbi_client import get_ncbi_client

            with get_ncbi_client() as client:
                # Try to get info about a well-known gene
                results = client.search_genes("human BRCA1", limit=1)
                return ServiceHealth(
                    name="ncbi",
                    healthy=True,
                    message="API responding",
                )

        except Exception as e:
            return ServiceHealth(
                name="ncbi",
                healthy=False,
                error=str(e),
            )

    def _check_soybase(self) -> ServiceHealth:
        """Check SoyBase (GlycineMine) health."""
        try:
            try:
                from src.adapters.intermine_client import get_soybase_client
            except ImportError:
                try:
                    from adapters.intermine_client import get_soybase_client
                except ImportError:
                    import os
                    import sys

                    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "adapters"))
                    from intermine_client import get_soybase_client

            with get_soybase_client() as client:
                organisms = client.list_organisms()
                return ServiceHealth(
                    name="soybase",
                    healthy=True,
                    message="API responding",
                    details={"organism_count": len(organisms)},
                )

        except Exception as e:
            return ServiceHealth(
                name="soybase",
                healthy=False,
                error=str(e),
            )

    def _check_ncbi_blast(self) -> ServiceHealth:
        """Check NCBI BLAST service health."""
        try:
            import requests

            # Just check if the BLAST service is reachable
            response = requests.get(
                "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
                params={"CMD": "Web", "PAGE_TYPE": "BlastHome"},
                timeout=10,
            )

            if response.status_code == 200:
                return ServiceHealth(
                    name="ncbi_blast",
                    healthy=True,
                    message="Service reachable",
                )
            else:
                return ServiceHealth(
                    name="ncbi_blast",
                    healthy=False,
                    error=f"HTTP {response.status_code}",
                )

        except Exception as e:
            return ServiceHealth(
                name="ncbi_blast",
                healthy=False,
                error=str(e),
            )


# Singleton instance
_health_checker: Optional[HealthChecker] = None


def get_health_checker() -> HealthChecker:
    """Get the global health checker instance."""
    global _health_checker
    if _health_checker is None:
        _health_checker = HealthChecker()
    return _health_checker


def check_all_services() -> SystemHealth:
    """Convenience function to check all services."""
    return get_health_checker().check_all()


def get_system_status() -> Dict[str, Any]:
    """Convenience function to get system status."""
    return get_health_checker().get_system_status()


# CLI entry point
if __name__ == "__main__":
    import json

    logging.basicConfig(level=logging.INFO)

    print("=" * 60)
    print("AgBioData MCP Health Check")
    print("=" * 60)

    checker = get_health_checker()
    health = checker.check_all()

    print(f"\nSystem State: {health.state.value.upper()}")
    print(f"Healthy Services: {health.healthy_services}/{health.total_services}")
    print()

    for service in health.services:
        status = "OK" if service.healthy else "FAIL"
        latency = f"{service.latency_ms:.0f}ms" if service.latency_ms else "N/A"
        print(f"  [{status}] {service.name}: {latency}")
        if service.error:
            print(f"        Error: {service.error}")
        if service.message:
            print(f"        Message: {service.message}")

    print()
    print("=" * 60)
