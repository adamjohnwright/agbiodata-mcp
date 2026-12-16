"""
Resilience Patterns for AgBioData MCP.

Implements production-ready patterns for handling failures:
- Circuit Breaker: Prevents cascading failures
- Retry with backoff: Handles transient errors
- Timeout handling: Prevents hung connections
- Fallback mechanisms: Graceful degradation

Usage:
    from resilience import CircuitBreaker, retry_with_backoff

    # Create a circuit breaker for a service
    breaker = CircuitBreaker("ensembl", failure_threshold=5)

    @breaker
    def call_ensembl_api():
        # API call that might fail
        pass

    # Or use retry decorator
    @retry_with_backoff(max_retries=3)
    def unreliable_operation():
        pass
"""

import functools
import logging
import threading
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from typing import Any, Callable, Dict, List, Optional, TypeVar

logger = logging.getLogger(__name__)

T = TypeVar("T")


# ============================================================================
# Circuit Breaker
# ============================================================================


class CircuitState(Enum):
    """Circuit breaker states."""

    CLOSED = "closed"  # Normal operation, requests pass through
    OPEN = "open"  # Failures exceeded threshold, requests blocked
    HALF_OPEN = "half_open"  # Testing if service recovered


@dataclass
class CircuitBreakerStats:
    """Statistics for a circuit breaker."""

    total_calls: int = 0
    successful_calls: int = 0
    failed_calls: int = 0
    rejected_calls: int = 0  # Calls rejected while open
    last_failure_time: Optional[datetime] = None
    last_success_time: Optional[datetime] = None
    state_changes: List[tuple] = field(default_factory=list)

    def record_success(self):
        self.total_calls += 1
        self.successful_calls += 1
        self.last_success_time = datetime.now()

    def record_failure(self):
        self.total_calls += 1
        self.failed_calls += 1
        self.last_failure_time = datetime.now()

    def record_rejected(self):
        self.rejected_calls += 1

    def record_state_change(self, from_state: CircuitState, to_state: CircuitState):
        self.state_changes.append((datetime.now(), from_state, to_state))

    @property
    def failure_rate(self) -> float:
        if self.total_calls == 0:
            return 0.0
        return self.failed_calls / self.total_calls

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_calls": self.total_calls,
            "successful_calls": self.successful_calls,
            "failed_calls": self.failed_calls,
            "rejected_calls": self.rejected_calls,
            "failure_rate": f"{self.failure_rate:.2%}",
            "last_failure": self.last_failure_time.isoformat() if self.last_failure_time else None,
            "last_success": self.last_success_time.isoformat() if self.last_success_time else None,
        }


class CircuitBreakerError(Exception):
    """Raised when circuit breaker is open."""

    def __init__(
        self, service_name: str, state: CircuitState, recovery_time: Optional[datetime] = None
    ):
        self.service_name = service_name
        self.state = state
        self.recovery_time = recovery_time

        if recovery_time:
            msg = f"Circuit breaker for '{service_name}' is {state.value}. Recovery at {recovery_time.isoformat()}"
        else:
            msg = f"Circuit breaker for '{service_name}' is {state.value}"
        super().__init__(msg)


class CircuitBreaker:
    """
    Circuit breaker pattern implementation.

    The circuit breaker prevents cascading failures by:
    1. CLOSED: Normal operation, tracking failures
    2. OPEN: After too many failures, reject all calls for a period
    3. HALF_OPEN: After recovery period, allow test calls

    Example:
        breaker = CircuitBreaker("ensembl", failure_threshold=5, recovery_timeout=30)

        @breaker
        def call_api():
            response = requests.get("https://rest.ensembl.org/...")
            return response.json()

        # Or use as context manager
        with breaker:
            response = requests.get("https://rest.ensembl.org/...")
    """

    def __init__(
        self,
        name: str,
        failure_threshold: int = 5,
        recovery_timeout: int = 30,
        half_open_max_calls: int = 1,
        excluded_exceptions: Optional[tuple] = None,
    ):
        """
        Initialize circuit breaker.

        Args:
            name: Name of the service/resource
            failure_threshold: Number of failures before opening circuit
            recovery_timeout: Seconds to wait before trying again
            half_open_max_calls: Max calls allowed in half-open state
            excluded_exceptions: Exceptions that don't count as failures
        """
        self.name = name
        self.failure_threshold = failure_threshold
        self.recovery_timeout = recovery_timeout
        self.half_open_max_calls = half_open_max_calls
        self.excluded_exceptions = excluded_exceptions or ()

        self._state = CircuitState.CLOSED
        self._failure_count = 0
        self._last_failure_time: Optional[datetime] = None
        self._half_open_calls = 0

        self._lock = threading.RLock()
        self.stats = CircuitBreakerStats()

        logger.info(
            f"Circuit breaker '{name}' initialized (threshold={failure_threshold}, timeout={recovery_timeout}s)"
        )

    @property
    def state(self) -> CircuitState:
        """Get current circuit state, potentially transitioning from OPEN to HALF_OPEN."""
        with self._lock:
            if self._state == CircuitState.OPEN:
                if self._should_attempt_reset():
                    self._transition_to(CircuitState.HALF_OPEN)
            return self._state

    def _should_attempt_reset(self) -> bool:
        """Check if enough time has passed to try recovery."""
        if self._last_failure_time is None:
            return True
        elapsed = (datetime.now() - self._last_failure_time).total_seconds()
        return elapsed >= self.recovery_timeout

    def _transition_to(self, new_state: CircuitState):
        """Transition to a new state."""
        old_state = self._state
        self._state = new_state
        self.stats.record_state_change(old_state, new_state)

        if new_state == CircuitState.HALF_OPEN:
            self._half_open_calls = 0

        logger.info(f"Circuit breaker '{self.name}': {old_state.value} -> {new_state.value}")

    def _handle_success(self):
        """Handle a successful call."""
        with self._lock:
            self.stats.record_success()

            if self._state == CircuitState.HALF_OPEN:
                # Success in half-open state closes the circuit
                self._transition_to(CircuitState.CLOSED)
                self._failure_count = 0

            elif self._state == CircuitState.CLOSED:
                # Reset failure count on success
                self._failure_count = 0

    def _handle_failure(self, exception: Exception):
        """Handle a failed call."""
        with self._lock:
            self.stats.record_failure()
            self._last_failure_time = datetime.now()
            self._failure_count += 1

            if self._state == CircuitState.HALF_OPEN:
                # Failure in half-open state opens the circuit again
                self._transition_to(CircuitState.OPEN)

            elif self._state == CircuitState.CLOSED:
                # Check if we should open the circuit
                if self._failure_count >= self.failure_threshold:
                    self._transition_to(CircuitState.OPEN)
                    logger.warning(
                        f"Circuit breaker '{self.name}' opened after {self._failure_count} failures"
                    )

    def _can_execute(self) -> bool:
        """Check if a call is allowed."""
        state = self.state  # This may trigger OPEN -> HALF_OPEN transition

        if state == CircuitState.CLOSED:
            return True

        if state == CircuitState.OPEN:
            self.stats.record_rejected()
            return False

        if state == CircuitState.HALF_OPEN:
            with self._lock:
                if self._half_open_calls < self.half_open_max_calls:
                    self._half_open_calls += 1
                    return True
                self.stats.record_rejected()
                return False

        return False

    def _get_recovery_time(self) -> Optional[datetime]:
        """Get estimated recovery time if circuit is open."""
        if self._state != CircuitState.OPEN or self._last_failure_time is None:
            return None
        return self._last_failure_time + timedelta(seconds=self.recovery_timeout)

    def call(self, func: Callable[..., T], *args, **kwargs) -> T:
        """
        Execute a function through the circuit breaker.

        Args:
            func: Function to execute
            *args, **kwargs: Arguments to pass to the function

        Returns:
            Function result

        Raises:
            CircuitBreakerError: If circuit is open
            Exception: Original exception if call fails
        """
        if not self._can_execute():
            raise CircuitBreakerError(
                self.name,
                self._state,
                self._get_recovery_time(),
            )

        try:
            result = func(*args, **kwargs)
            self._handle_success()
            return result

        except self.excluded_exceptions:
            # These exceptions don't count as failures
            raise

        except Exception as e:
            self._handle_failure(e)
            raise

    def __call__(self, func: Callable) -> Callable:
        """Decorator to wrap a function with circuit breaker."""

        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            return self.call(func, *args, **kwargs)

        return wrapper

    @contextmanager
    def context(self):
        """Context manager for circuit breaker."""
        if not self._can_execute():
            raise CircuitBreakerError(
                self.name,
                self._state,
                self._get_recovery_time(),
            )

        try:
            yield
            self._handle_success()
        except self.excluded_exceptions:
            raise
        except Exception as e:
            self._handle_failure(e)
            raise

    def __enter__(self):
        if not self._can_execute():
            raise CircuitBreakerError(
                self.name,
                self._state,
                self._get_recovery_time(),
            )
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if exc_type is None:
            self._handle_success()
        elif not isinstance(exc_val, self.excluded_exceptions):
            self._handle_failure(exc_val)
        return False  # Don't suppress exceptions

    def reset(self):
        """Manually reset the circuit breaker to closed state."""
        with self._lock:
            self._transition_to(CircuitState.CLOSED)
            self._failure_count = 0
            self._last_failure_time = None
            logger.info(f"Circuit breaker '{self.name}' manually reset")

    def get_status(self) -> Dict[str, Any]:
        """Get circuit breaker status."""
        return {
            "name": self.name,
            "state": self.state.value,
            "failure_count": self._failure_count,
            "failure_threshold": self.failure_threshold,
            "recovery_timeout": self.recovery_timeout,
            "recovery_time": (
                self._get_recovery_time().isoformat() if self._get_recovery_time() else None
            ),
            "stats": self.stats.to_dict(),
        }


# ============================================================================
# Circuit Breaker Registry
# ============================================================================


class CircuitBreakerRegistry:
    """
    Registry for managing multiple circuit breakers.

    Example:
        registry = CircuitBreakerRegistry()

        # Get or create circuit breaker for a service
        breaker = registry.get("ensembl")

        # Check health of all services
        health = registry.get_health()
    """

    _instance: Optional["CircuitBreakerRegistry"] = None
    _lock = threading.Lock()

    def __new__(cls):
        with cls._lock:
            if cls._instance is None:
                cls._instance = super().__new__(cls)
                cls._instance._breakers: Dict[str, CircuitBreaker] = {}
                cls._instance._config_lock = threading.Lock()
            return cls._instance

    def get(
        self,
        name: str,
        failure_threshold: int = 5,
        recovery_timeout: int = 30,
    ) -> CircuitBreaker:
        """Get or create a circuit breaker."""
        with self._config_lock:
            if name not in self._breakers:
                self._breakers[name] = CircuitBreaker(
                    name=name,
                    failure_threshold=failure_threshold,
                    recovery_timeout=recovery_timeout,
                )
            return self._breakers[name]

    def get_health(self) -> Dict[str, Dict[str, Any]]:
        """Get health status of all circuit breakers."""
        return {name: breaker.get_status() for name, breaker in self._breakers.items()}

    def reset_all(self):
        """Reset all circuit breakers."""
        for breaker in self._breakers.values():
            breaker.reset()


def get_circuit_breaker(name: str, **kwargs) -> CircuitBreaker:
    """Get a circuit breaker from the global registry."""
    return CircuitBreakerRegistry().get(name, **kwargs)


# ============================================================================
# Retry with Backoff
# ============================================================================


def retry_with_backoff(
    max_retries: int = 3,
    initial_delay: float = 0.5,
    max_delay: float = 30.0,
    backoff_factor: float = 2.0,
    retryable_exceptions: tuple = (Exception,),
    on_retry: Optional[Callable[[Exception, int], None]] = None,
):
    """
    Decorator for retrying operations with exponential backoff.

    Args:
        max_retries: Maximum number of retry attempts
        initial_delay: Initial delay between retries (seconds)
        max_delay: Maximum delay between retries (seconds)
        backoff_factor: Multiplier for delay on each retry
        retryable_exceptions: Tuple of exception types to retry
        on_retry: Callback function called on each retry

    Example:
        @retry_with_backoff(max_retries=3, initial_delay=1.0)
        def unreliable_api_call():
            response = requests.get("https://api.example.com")
            response.raise_for_status()
            return response.json()
    """

    def decorator(func: Callable[..., T]) -> Callable[..., T]:
        @functools.wraps(func)
        def wrapper(*args, **kwargs) -> T:
            delay = initial_delay
            last_exception = None

            for attempt in range(max_retries + 1):
                try:
                    return func(*args, **kwargs)
                except retryable_exceptions as e:
                    last_exception = e

                    if attempt < max_retries:
                        if on_retry:
                            on_retry(e, attempt + 1)
                        else:
                            logger.warning(
                                f"Retry {attempt + 1}/{max_retries} for {func.__name__} "
                                f"after {type(e).__name__}: {e}"
                            )

                        time.sleep(delay)
                        delay = min(delay * backoff_factor, max_delay)
                    else:
                        logger.error(f"All {max_retries} retries failed for {func.__name__}: {e}")

            raise last_exception

        return wrapper

    return decorator


# ============================================================================
# Timeout Handler
# ============================================================================


class TimeoutError(Exception):
    """Raised when an operation times out."""

    pass


def with_timeout(seconds: float):
    """
    Decorator to add timeout to a function.

    Note: This uses threading, not signals, so it works on all platforms
    but the function continues running in the background if it times out.

    For true cancellation, consider using asyncio or multiprocessing.

    Args:
        seconds: Timeout in seconds

    Example:
        @with_timeout(30)
        def slow_operation():
            time.sleep(60)  # Will timeout after 30 seconds
    """

    def decorator(func: Callable[..., T]) -> Callable[..., T]:
        @functools.wraps(func)
        def wrapper(*args, **kwargs) -> T:
            result = [None]
            exception = [None]

            def target():
                try:
                    result[0] = func(*args, **kwargs)
                except Exception as e:
                    exception[0] = e

            thread = threading.Thread(target=target)
            thread.daemon = True
            thread.start()
            thread.join(timeout=seconds)

            if thread.is_alive():
                raise TimeoutError(f"Operation timed out after {seconds} seconds")

            if exception[0]:
                raise exception[0]

            return result[0]

        return wrapper

    return decorator


# ============================================================================
# Fallback Handler
# ============================================================================


def with_fallback(fallback_value: Any = None, fallback_func: Optional[Callable] = None):
    """
    Decorator to provide fallback value on failure.

    Args:
        fallback_value: Value to return on failure
        fallback_func: Function to call for fallback (receives exception)

    Example:
        @with_fallback(fallback_value=[])
        def get_data():
            return api_call()

        @with_fallback(fallback_func=lambda e: {"error": str(e)})
        def get_data():
            return api_call()
    """

    def decorator(func: Callable[..., T]) -> Callable[..., T]:
        @functools.wraps(func)
        def wrapper(*args, **kwargs) -> T:
            try:
                return func(*args, **kwargs)
            except Exception as e:
                logger.warning(f"Using fallback for {func.__name__} due to: {e}")
                if fallback_func:
                    return fallback_func(e)
                return fallback_value

        return wrapper

    return decorator


# ============================================================================
# Health Check
# ============================================================================


@dataclass
class HealthStatus:
    """Health status of a service."""

    name: str
    healthy: bool
    latency_ms: Optional[float] = None
    error: Optional[str] = None
    last_check: datetime = field(default_factory=datetime.now)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "healthy": self.healthy,
            "latency_ms": self.latency_ms,
            "error": self.error,
            "last_check": self.last_check.isoformat(),
        }


def check_health(
    name: str,
    check_func: Callable[[], bool],
    timeout: float = 5.0,
) -> HealthStatus:
    """
    Run a health check on a service.

    Args:
        name: Name of the service
        check_func: Function that returns True if healthy
        timeout: Maximum time to wait

    Returns:
        HealthStatus object
    """
    start_time = time.time()

    try:
        # Run with timeout
        result = [None]
        exception = [None]

        def target():
            try:
                result[0] = check_func()
            except Exception as e:
                exception[0] = e

        thread = threading.Thread(target=target)
        thread.daemon = True
        thread.start()
        thread.join(timeout=timeout)

        latency = (time.time() - start_time) * 1000

        if thread.is_alive():
            return HealthStatus(
                name=name,
                healthy=False,
                latency_ms=latency,
                error=f"Health check timed out after {timeout}s",
            )

        if exception[0]:
            return HealthStatus(
                name=name,
                healthy=False,
                latency_ms=latency,
                error=str(exception[0]),
            )

        return HealthStatus(
            name=name,
            healthy=bool(result[0]),
            latency_ms=latency,
        )

    except Exception as e:
        return HealthStatus(
            name=name,
            healthy=False,
            error=str(e),
        )


# Example usage
if __name__ == "__main__":
    import random

    logging.basicConfig(level=logging.INFO)

    print("=" * 50)
    print("Circuit Breaker Demo")
    print("=" * 50)

    # Create circuit breaker
    breaker = CircuitBreaker("demo_service", failure_threshold=3, recovery_timeout=5)

    def unreliable_service():
        """Simulates an unreliable service."""
        if random.random() < 0.7:  # noqa: S311 - demo failure simulation, not crypto
            raise ConnectionError("Service unavailable")
        return "Success!"

    # Make several calls
    for i in range(10):
        try:
            result = breaker.call(unreliable_service)
            print(f"Call {i+1}: {result}")
        except CircuitBreakerError as e:
            print(f"Call {i+1}: Circuit breaker blocked - {e}")
        except ConnectionError as e:
            print(f"Call {i+1}: Failed - {e}")

        time.sleep(1)

    print("\nCircuit Breaker Status:")
    print(breaker.get_status())
