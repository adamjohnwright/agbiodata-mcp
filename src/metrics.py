"""
Metrics Collection for AgBioData MPC.

Production-ready metrics with:
- Prometheus-compatible format
- Request latency histograms
- Error counters
- Database health metrics
- Circuit breaker state metrics
"""

import time
import threading
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Callable
from datetime import datetime
import math


# =============================================================================
# Metric Types
# =============================================================================

@dataclass
class Counter:
    """A counter that only increases."""
    name: str
    help: str
    labels: tuple = ()
    _values: Dict[tuple, float] = field(default_factory=lambda: defaultdict(float))
    _lock: threading.Lock = field(default_factory=threading.Lock)

    def inc(self, value: float = 1, **labels):
        """Increment the counter."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            self._values[label_values] += value

    def get(self, **labels) -> float:
        """Get the counter value."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            return self._values.get(label_values, 0)

    def to_prometheus(self) -> str:
        """Export to Prometheus format."""
        lines = [
            f"# HELP {self.name} {self.help}",
            f"# TYPE {self.name} counter",
        ]
        with self._lock:
            for label_values, value in self._values.items():
                if self.labels:
                    label_str = ",".join(
                        f'{k}="{v}"' for k, v in zip(self.labels, label_values)
                    )
                    lines.append(f"{self.name}{{{label_str}}} {value}")
                else:
                    lines.append(f"{self.name} {value}")
        return "\n".join(lines)


@dataclass
class Gauge:
    """A gauge that can increase or decrease."""
    name: str
    help: str
    labels: tuple = ()
    _values: Dict[tuple, float] = field(default_factory=lambda: defaultdict(float))
    _lock: threading.Lock = field(default_factory=threading.Lock)

    def set(self, value: float, **labels):
        """Set the gauge value."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            self._values[label_values] = value

    def inc(self, value: float = 1, **labels):
        """Increment the gauge."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            self._values[label_values] += value

    def dec(self, value: float = 1, **labels):
        """Decrement the gauge."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            self._values[label_values] -= value

    def get(self, **labels) -> float:
        """Get the gauge value."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            return self._values.get(label_values, 0)

    def to_prometheus(self) -> str:
        """Export to Prometheus format."""
        lines = [
            f"# HELP {self.name} {self.help}",
            f"# TYPE {self.name} gauge",
        ]
        with self._lock:
            for label_values, value in self._values.items():
                if self.labels:
                    label_str = ",".join(
                        f'{k}="{v}"' for k, v in zip(self.labels, label_values)
                    )
                    lines.append(f"{self.name}{{{label_str}}} {value}")
                else:
                    lines.append(f"{self.name} {value}")
        return "\n".join(lines)


@dataclass
class Histogram:
    """
    A histogram for tracking distributions.

    Uses exponential buckets for latency measurements.
    """
    name: str
    help: str
    labels: tuple = ()
    buckets: tuple = (0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10, float("inf"))
    _bucket_counts: Dict[tuple, Dict[float, int]] = field(default_factory=dict)
    _sums: Dict[tuple, float] = field(default_factory=lambda: defaultdict(float))
    _counts: Dict[tuple, int] = field(default_factory=lambda: defaultdict(int))
    _lock: threading.Lock = field(default_factory=threading.Lock)

    def observe(self, value: float, **labels):
        """Observe a value."""
        label_values = tuple(labels.get(l, "") for l in self.labels)
        with self._lock:
            # Initialize buckets if needed
            if label_values not in self._bucket_counts:
                self._bucket_counts[label_values] = {b: 0 for b in self.buckets}

            # Update buckets
            for bucket in self.buckets:
                if value <= bucket:
                    self._bucket_counts[label_values][bucket] += 1

            # Update sum and count
            self._sums[label_values] += value
            self._counts[label_values] += 1

    def to_prometheus(self) -> str:
        """Export to Prometheus format."""
        lines = [
            f"# HELP {self.name} {self.help}",
            f"# TYPE {self.name} histogram",
        ]
        with self._lock:
            for label_values in self._bucket_counts:
                label_parts = list(zip(self.labels, label_values)) if self.labels else []

                # Output bucket counts
                for bucket, count in sorted(self._bucket_counts[label_values].items()):
                    bucket_label = f'le="{bucket}"' if bucket != float("inf") else 'le="+Inf"'
                    if label_parts:
                        label_str = ",".join(f'{k}="{v}"' for k, v in label_parts)
                        lines.append(f"{self.name}_bucket{{{label_str},{bucket_label}}} {count}")
                    else:
                        lines.append(f"{self.name}_bucket{{{bucket_label}}} {count}")

                # Output sum
                if label_parts:
                    label_str = ",".join(f'{k}="{v}"' for k, v in label_parts)
                    lines.append(f"{self.name}_sum{{{label_str}}} {self._sums[label_values]}")
                    lines.append(f"{self.name}_count{{{label_str}}} {self._counts[label_values]}")
                else:
                    lines.append(f"{self.name}_sum {self._sums[label_values]}")
                    lines.append(f"{self.name}_count {self._counts[label_values]}")

        return "\n".join(lines)


# =============================================================================
# Metrics Registry
# =============================================================================

class MetricsRegistry:
    """
    Registry for application metrics.

    Provides centralized access to all metrics and Prometheus export.
    """

    def __init__(self):
        self._metrics: Dict[str, Any] = {}
        self._lock = threading.Lock()

        # Initialize default metrics
        self._init_default_metrics()

    def _init_default_metrics(self):
        """Initialize default application metrics."""
        # Request metrics
        self.request_total = Counter(
            name="agbiodata_http_requests_total",
            help="Total HTTP requests",
            labels=("method", "path", "status"),
        )
        self._metrics["request_total"] = self.request_total

        self.request_duration = Histogram(
            name="agbiodata_http_request_duration_seconds",
            help="HTTP request duration in seconds",
            labels=("method", "path"),
            buckets=(0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10, 30, 60),
        )
        self._metrics["request_duration"] = self.request_duration

        # Database metrics
        self.db_queries_total = Counter(
            name="agbiodata_db_queries_total",
            help="Total database queries",
            labels=("database", "operation", "status"),
        )
        self._metrics["db_queries_total"] = self.db_queries_total

        self.db_query_duration = Histogram(
            name="agbiodata_db_query_duration_seconds",
            help="Database query duration in seconds",
            labels=("database", "operation"),
            buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, 2, 5),
        )
        self._metrics["db_query_duration"] = self.db_query_duration

        # Circuit breaker metrics
        self.circuit_breaker_state = Gauge(
            name="agbiodata_circuit_breaker_state",
            help="Circuit breaker state (0=closed, 1=open, 2=half_open)",
            labels=("name",),
        )
        self._metrics["circuit_breaker_state"] = self.circuit_breaker_state

        self.circuit_breaker_failures = Counter(
            name="agbiodata_circuit_breaker_failures_total",
            help="Total circuit breaker failures",
            labels=("name",),
        )
        self._metrics["circuit_breaker_failures"] = self.circuit_breaker_failures

        # Health metrics
        self.service_health = Gauge(
            name="agbiodata_service_health",
            help="Service health status (1=healthy, 0=unhealthy)",
            labels=("service",),
        )
        self._metrics["service_health"] = self.service_health

        self.service_latency = Gauge(
            name="agbiodata_service_latency_seconds",
            help="Service health check latency in seconds",
            labels=("service",),
        )
        self._metrics["service_latency"] = self.service_latency

        # Analysis metrics
        self.enrichment_analyses_total = Counter(
            name="agbiodata_enrichment_analyses_total",
            help="Total enrichment analyses",
            labels=("type", "status"),
        )
        self._metrics["enrichment_analyses_total"] = self.enrichment_analyses_total

        self.blast_searches_total = Counter(
            name="agbiodata_blast_searches_total",
            help="Total BLAST searches",
            labels=("program", "status"),
        )
        self._metrics["blast_searches_total"] = self.blast_searches_total

        # System metrics
        self.active_requests = Gauge(
            name="agbiodata_active_requests",
            help="Number of currently active requests",
        )
        self._metrics["active_requests"] = self.active_requests

        self.rate_limit_exceeded = Counter(
            name="agbiodata_rate_limit_exceeded_total",
            help="Total rate limit exceeded events",
            labels=("client_type",),
        )
        self._metrics["rate_limit_exceeded"] = self.rate_limit_exceeded

    def register(self, metric):
        """Register a custom metric."""
        with self._lock:
            self._metrics[metric.name] = metric

    def get(self, name: str):
        """Get a metric by name."""
        return self._metrics.get(name)

    def to_prometheus(self) -> str:
        """Export all metrics to Prometheus format."""
        lines = []
        with self._lock:
            for metric in self._metrics.values():
                lines.append(metric.to_prometheus())
                lines.append("")  # Empty line between metrics
        return "\n".join(lines)

    def collect_system_metrics(self):
        """Collect system-level metrics."""
        try:
            import os
            import psutil

            # Process metrics
            process = psutil.Process(os.getpid())

            # Memory
            memory_info = process.memory_info()
            if "process_memory_bytes" not in self._metrics:
                self._metrics["process_memory_bytes"] = Gauge(
                    name="agbiodata_process_memory_bytes",
                    help="Process memory usage in bytes",
                    labels=("type",),
                )
            self._metrics["process_memory_bytes"].set(memory_info.rss, type="rss")
            self._metrics["process_memory_bytes"].set(memory_info.vms, type="vms")

            # CPU
            cpu_percent = process.cpu_percent()
            if "process_cpu_percent" not in self._metrics:
                self._metrics["process_cpu_percent"] = Gauge(
                    name="agbiodata_process_cpu_percent",
                    help="Process CPU usage percentage",
                )
            self._metrics["process_cpu_percent"].set(cpu_percent)

            # File descriptors
            num_fds = process.num_fds()
            if "process_open_fds" not in self._metrics:
                self._metrics["process_open_fds"] = Gauge(
                    name="agbiodata_process_open_fds",
                    help="Number of open file descriptors",
                )
            self._metrics["process_open_fds"].set(num_fds)

        except ImportError:
            pass  # psutil not available
        except Exception:
            pass  # Ignore errors in metrics collection


# =============================================================================
# Global Registry
# =============================================================================

_registry: Optional[MetricsRegistry] = None


def get_metrics_registry() -> MetricsRegistry:
    """Get the global metrics registry."""
    global _registry
    if _registry is None:
        _registry = MetricsRegistry()
    return _registry


# =============================================================================
# Decorators
# =============================================================================

def timed(metric_name: str = "request_duration", **labels):
    """Decorator to time function execution."""
    def decorator(func: Callable):
        def wrapper(*args, **kwargs):
            registry = get_metrics_registry()
            metric = registry.get(metric_name)
            if metric is None:
                return func(*args, **kwargs)

            start = time.time()
            try:
                result = func(*args, **kwargs)
                return result
            finally:
                duration = time.time() - start
                metric.observe(duration, **labels)
        return wrapper
    return decorator


def counted(metric_name: str, status_label: str = "status", **labels):
    """Decorator to count function calls."""
    def decorator(func: Callable):
        def wrapper(*args, **kwargs):
            registry = get_metrics_registry()
            metric = registry.get(metric_name)
            if metric is None:
                return func(*args, **kwargs)

            try:
                result = func(*args, **kwargs)
                metric.inc(**labels, **{status_label: "success"})
                return result
            except Exception:
                metric.inc(**labels, **{status_label: "error"})
                raise
        return wrapper
    return decorator


# =============================================================================
# FastAPI Integration
# =============================================================================

def setup_metrics_endpoint(app):
    """
    Set up Prometheus metrics endpoint for FastAPI.

    Args:
        app: FastAPI application instance
    """
    from fastapi import Response

    @app.get("/metrics", include_in_schema=False)
    async def metrics():
        """Prometheus metrics endpoint."""
        registry = get_metrics_registry()
        registry.collect_system_metrics()
        content = registry.to_prometheus()
        return Response(content=content, media_type="text/plain; charset=utf-8")


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    # Test metrics
    registry = get_metrics_registry()

    # Record some requests
    registry.request_total.inc(method="GET", path="/health", status="200")
    registry.request_total.inc(method="GET", path="/health", status="200")
    registry.request_total.inc(method="POST", path="/enrichment", status="200")
    registry.request_total.inc(method="POST", path="/enrichment", status="500")

    # Record some latencies
    registry.request_duration.observe(0.05, method="GET", path="/health")
    registry.request_duration.observe(0.1, method="GET", path="/health")
    registry.request_duration.observe(2.5, method="POST", path="/enrichment")

    # Record database metrics
    registry.db_queries_total.inc(database="ensembl", operation="lookup", status="success")
    registry.db_query_duration.observe(0.15, database="ensembl", operation="lookup")

    # Record service health
    registry.service_health.set(1, service="ensembl")
    registry.service_health.set(1, service="uniprot")
    registry.service_health.set(0, service="ncbi")

    # Export to Prometheus format
    print("=" * 70)
    print("Prometheus Metrics Export")
    print("=" * 70)
    print(registry.to_prometheus())
