"""
Logging Configuration for AgBioData MCP.

Production-ready logging with:
- Structured JSON logging for log aggregation (ELK, Splunk, etc.)
- Console logging for development
- Log rotation support
- Request correlation IDs
- Configurable log levels per module
"""

import json
import logging
import logging.handlers
import os
import sys
from contextvars import ContextVar
from datetime import datetime, timezone
from typing import Any, Dict, Optional

# Context variable for request ID (thread-safe)
request_id_var: ContextVar[Optional[str]] = ContextVar("request_id", default=None)


def get_request_id() -> Optional[str]:
    """Get the current request ID."""
    return request_id_var.get()


def set_request_id(request_id: str):
    """Set the current request ID."""
    request_id_var.set(request_id)


class JSONFormatter(logging.Formatter):
    """
    JSON log formatter for structured logging.

    Outputs log records as JSON objects for easy parsing by
    log aggregation systems.
    """

    def __init__(
        self,
        include_timestamp: bool = True,
        include_hostname: bool = True,
        extra_fields: Optional[Dict[str, Any]] = None,
    ):
        super().__init__()
        self.include_timestamp = include_timestamp
        self.include_hostname = include_hostname
        self.extra_fields = extra_fields or {}

        # Get hostname once
        if include_hostname:
            import socket

            self._hostname = socket.gethostname()
        else:
            self._hostname = None

    def format(self, record: logging.LogRecord) -> str:
        """Format the log record as JSON."""
        log_data = {
            "level": record.levelname,
            "logger": record.name,
            "message": record.getMessage(),
        }

        if self.include_timestamp:
            log_data["timestamp"] = datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")

        if self.include_hostname and self._hostname:
            log_data["hostname"] = self._hostname

        # Add request ID if available
        request_id = get_request_id()
        if request_id:
            log_data["request_id"] = request_id

        # Add exception info if present
        if record.exc_info:
            log_data["exception"] = self.formatException(record.exc_info)

        # Add extra fields from record
        if hasattr(record, "extra_data"):
            log_data.update(record.extra_data)

        # Add configured extra fields
        log_data.update(self.extra_fields)

        # Add source location for debug/error levels
        if record.levelno >= logging.DEBUG:
            log_data["source"] = {
                "file": record.filename,
                "line": record.lineno,
                "function": record.funcName,
            }

        return json.dumps(log_data, default=str)


class ConsoleFormatter(logging.Formatter):
    """
    Colorized console formatter for development.

    Uses ANSI colors for different log levels.
    """

    COLORS = {
        "DEBUG": "\033[36m",  # Cyan
        "INFO": "\033[32m",  # Green
        "WARNING": "\033[33m",  # Yellow
        "ERROR": "\033[31m",  # Red
        "CRITICAL": "\033[35m",  # Magenta
    }
    RESET = "\033[0m"

    def __init__(self, use_colors: bool = True):
        super().__init__()
        self.use_colors = use_colors and sys.stderr.isatty()

    def format(self, record: logging.LogRecord) -> str:
        """Format the log record with optional colors."""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        level = record.levelname

        # Add request ID if available
        request_id = get_request_id()
        request_id_str = f"[{request_id}] " if request_id else ""

        if self.use_colors:
            color = self.COLORS.get(level, "")
            level_str = f"{color}{level:8}{self.RESET}"
        else:
            level_str = f"{level:8}"

        message = record.getMessage()

        output = f"{timestamp} {level_str} {request_id_str}{record.name}: {message}"

        # Add exception info if present
        if record.exc_info:
            output += "\n" + self.formatException(record.exc_info)

        return output


def configure_logging(
    log_level: str = "INFO",
    log_format: str = "json",
    log_file: Optional[str] = None,
    max_bytes: int = 10 * 1024 * 1024,  # 10MB
    backup_count: int = 5,
    extra_fields: Optional[Dict[str, Any]] = None,
):
    """
    Configure logging for the application.

    Args:
        log_level: Log level (DEBUG, INFO, WARNING, ERROR, CRITICAL)
        log_format: Log format ('json' or 'console')
        log_file: Optional log file path
        max_bytes: Max log file size before rotation
        backup_count: Number of backup log files to keep
        extra_fields: Extra fields to include in JSON logs
    """
    # Get root logger
    root_logger = logging.getLogger()
    root_logger.setLevel(getattr(logging, log_level.upper(), logging.INFO))

    # Clear existing handlers
    root_logger.handlers.clear()

    # Choose formatter based on format
    if log_format == "json":
        formatter = JSONFormatter(extra_fields=extra_fields or {"service": "agbiodata-mcp"})
    else:
        formatter = ConsoleFormatter()

    # Console handler: stderr, never stdout (stdout carries MCP messages)
    console_handler = logging.StreamHandler(sys.stderr)
    console_handler.setFormatter(formatter)
    root_logger.addHandler(console_handler)

    # File handler (if specified)
    if log_file:
        file_handler = logging.handlers.RotatingFileHandler(
            log_file,
            maxBytes=max_bytes,
            backupCount=backup_count,
        )
        file_handler.setFormatter(JSONFormatter(extra_fields=extra_fields))
        root_logger.addHandler(file_handler)

    # Configure specific loggers
    # Reduce noise from third-party libraries
    logging.getLogger("urllib3").setLevel(logging.WARNING)
    logging.getLogger("requests").setLevel(logging.WARNING)
    logging.getLogger("aiohttp").setLevel(logging.WARNING)

    # Keep our loggers at the configured level
    logging.getLogger("agbiodata").setLevel(root_logger.level)


def configure_from_environment():
    """
    Configure logging from environment variables.

    Environment variables:
        LOG_LEVEL: Log level (default: INFO)
        LOG_FORMAT: Log format - 'json' or 'console' (default: json in production)
        LOG_FILE: Optional log file path
        AGBIODATA_ENV: Environment (production, development, testing)
    """
    env = os.environ.get("AGBIODATA_ENV", "development")
    log_level = os.environ.get("LOG_LEVEL", "INFO")
    log_format = os.environ.get("LOG_FORMAT")
    log_file = os.environ.get("LOG_FILE")

    # Default to JSON in production, console in development
    if log_format is None:
        log_format = "json" if env == "production" else "console"

    extra_fields = {
        "service": "agbiodata-mcp",
        "environment": env,
    }

    configure_logging(
        log_level=log_level,
        log_format=log_format,
        log_file=log_file,
        extra_fields=extra_fields,
    )

    logger = logging.getLogger(__name__)
    logger.info(f"Logging configured: level={log_level}, format={log_format}, env={env}")


# Logger adapter that includes extra data
class ExtraLogger(logging.LoggerAdapter):
    """Logger adapter that includes extra context data."""

    def process(self, msg, kwargs):
        extra = kwargs.get("extra", {})
        if self.extra:
            extra.update(self.extra)
        kwargs["extra"] = {"extra_data": extra}
        return msg, kwargs


def get_logger(name: str, **extra) -> ExtraLogger:
    """
    Get a logger with optional extra fields.

    Args:
        name: Logger name
        **extra: Extra fields to include in all log messages

    Returns:
        ExtraLogger instance
    """
    return ExtraLogger(logging.getLogger(name), extra)


# Example usage
if __name__ == "__main__":
    # Test logging configuration
    configure_logging(log_level="DEBUG", log_format="console")

    logger = get_logger(__name__, service="test")

    logger.debug("Debug message")
    logger.info("Info message")
    logger.warning("Warning message")
    logger.error("Error message")

    # Test with request ID
    set_request_id("test-request-123")
    logger.info("Message with request ID")

    # Test JSON format
    print("\n--- JSON Format ---")
    configure_logging(log_level="INFO", log_format="json")
    logger.info("JSON formatted message")

    try:
        raise ValueError("Test exception")
    except ValueError:
        logger.exception("Error with exception")
