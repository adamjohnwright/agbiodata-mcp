"""
Configuration Management for AgBioData MCP.

Centralized configuration with environment variable support for:
- API keys and authentication
- Rate limits and timeouts
- Database endpoints
- Feature flags

Environment Variables:
- AGBIODATA_ENV: Environment (development, staging, production)
- NCBI_API_KEY: NCBI E-utilities API key (optional, increases rate limit)
- ENSEMBL_RATE_LIMIT: Requests per second for Ensembl (default: 15)
- UNIPROT_RATE_LIMIT: Requests per second for UniProt (default: 10)
- CACHE_TTL: Cache time-to-live in seconds (default: 300)
- LOG_LEVEL: Logging level (DEBUG, INFO, WARNING, ERROR)
- REQUEST_TIMEOUT: Default request timeout in seconds (default: 30)
- MAX_RETRIES: Maximum retry attempts (default: 3)

Usage:
    from config import get_config, Config

    config = get_config()
    print(config.ncbi_api_key)
    print(config.ensembl_rate_limit)
"""

import logging
import os
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional

logger = logging.getLogger(__name__)


class Environment(Enum):
    """Deployment environment."""

    DEVELOPMENT = "development"
    STAGING = "staging"
    PRODUCTION = "production"


@dataclass
class DatabaseConfig:
    """Configuration for a specific database."""

    name: str
    enabled: bool = True
    base_url: Optional[str] = None
    api_key: Optional[str] = None
    rate_limit: float = 10.0  # requests per second
    timeout: int = 30  # seconds
    max_retries: int = 3
    retry_backoff: float = 0.5
    cache_ttl: int = 300  # seconds


@dataclass
class Config:
    """
    Central configuration for AgBioData MCP.

    All settings can be overridden via environment variables.
    """

    # Environment
    env: Environment = Environment.DEVELOPMENT
    debug: bool = False

    # Logging
    log_level: str = "INFO"
    log_format: str = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"

    # Global defaults
    default_timeout: int = 30
    default_max_retries: int = 3
    default_retry_backoff: float = 0.5
    default_cache_ttl: int = 300

    # API Keys
    ncbi_api_key: Optional[str] = None

    # Rate limits (requests per second)
    ensembl_rate_limit: float = 15.0
    uniprot_rate_limit: float = 10.0
    ncbi_rate_limit: float = 3.0  # 10 with API key
    intermine_rate_limit: float = 2.0

    # Database-specific configs
    databases: Dict[str, DatabaseConfig] = field(default_factory=dict)

    # Feature flags
    enable_caching: bool = True
    enable_rate_limiting: bool = True
    enable_circuit_breaker: bool = True

    # Circuit breaker settings
    circuit_breaker_failure_threshold: int = 5
    circuit_breaker_recovery_timeout: int = 30

    # Validation settings
    max_gene_ids_per_request: int = 1000
    max_sequence_length: int = 100000
    allowed_blast_programs: List[str] = field(
        default_factory=lambda: ["blastn", "blastp", "blastx", "tblastn", "tblastx"]
    )

    def __post_init__(self):
        """Load configuration from environment variables."""
        self._load_from_env()
        self._setup_database_configs()
        self._configure_logging()

    def _load_from_env(self):
        """Load settings from environment variables."""
        # Environment
        env_str = os.getenv("AGBIODATA_ENV", "development").lower()
        try:
            self.env = Environment(env_str)
        except ValueError:
            logger.warning(f"Unknown environment '{env_str}', using development")
            self.env = Environment.DEVELOPMENT

        self.debug = os.getenv("DEBUG", "").lower() in ("true", "1", "yes")

        # Logging
        self.log_level = os.getenv("LOG_LEVEL", "INFO").upper()

        # Timeouts and retries
        self.default_timeout = int(os.getenv("REQUEST_TIMEOUT", "30"))
        self.default_max_retries = int(os.getenv("MAX_RETRIES", "3"))
        self.default_cache_ttl = int(os.getenv("CACHE_TTL", "300"))

        # API Keys
        self.ncbi_api_key = os.getenv("NCBI_API_KEY")

        # Rate limits
        self.ensembl_rate_limit = float(os.getenv("ENSEMBL_RATE_LIMIT", "15"))
        self.uniprot_rate_limit = float(os.getenv("UNIPROT_RATE_LIMIT", "10"))
        self.intermine_rate_limit = float(os.getenv("INTERMINE_RATE_LIMIT", "2"))

        # NCBI rate limit depends on API key
        if self.ncbi_api_key:
            self.ncbi_rate_limit = float(os.getenv("NCBI_RATE_LIMIT", "10"))
        else:
            self.ncbi_rate_limit = float(os.getenv("NCBI_RATE_LIMIT", "3"))

        # Feature flags
        self.enable_caching = os.getenv("ENABLE_CACHING", "true").lower() in ("true", "1", "yes")
        self.enable_rate_limiting = os.getenv("ENABLE_RATE_LIMITING", "true").lower() in (
            "true",
            "1",
            "yes",
        )
        self.enable_circuit_breaker = os.getenv("ENABLE_CIRCUIT_BREAKER", "true").lower() in (
            "true",
            "1",
            "yes",
        )

        # Circuit breaker
        self.circuit_breaker_failure_threshold = int(
            os.getenv("CIRCUIT_BREAKER_FAILURE_THRESHOLD", "5")
        )
        self.circuit_breaker_recovery_timeout = int(
            os.getenv("CIRCUIT_BREAKER_RECOVERY_TIMEOUT", "30")
        )

        # Validation limits
        self.max_gene_ids_per_request = int(os.getenv("MAX_GENE_IDS_PER_REQUEST", "1000"))
        self.max_sequence_length = int(os.getenv("MAX_SEQUENCE_LENGTH", "100000"))

    def _setup_database_configs(self):
        """Set up database-specific configurations."""
        self.databases = {
            "ensembl": DatabaseConfig(
                name="Ensembl Plants",
                base_url="https://rest.ensembl.org",
                rate_limit=self.ensembl_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "gramene": DatabaseConfig(
                name="Gramene",
                base_url="https://data.gramene.org",
                rate_limit=self.ensembl_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "uniprot": DatabaseConfig(
                name="UniProt",
                base_url="https://rest.uniprot.org",
                rate_limit=self.uniprot_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "ncbi": DatabaseConfig(
                name="NCBI",
                base_url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils",
                api_key=self.ncbi_api_key,
                rate_limit=self.ncbi_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "soybase": DatabaseConfig(
                name="SoyBase (GlycineMine)",
                base_url="https://mines.legumeinfo.org/glycinemine",
                enabled=False,  # Blocked by Cloudflare (spec 009)
                rate_limit=self.intermine_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "maizegdb": DatabaseConfig(
                name="MaizeGDB (MaizeMine)",
                base_url="https://maizemine.maizegdb.org/maizemine",
                enabled=False,  # Blocked by Cloudflare
                rate_limit=self.intermine_rate_limit,
                timeout=self.default_timeout,
                max_retries=self.default_max_retries,
                cache_ttl=self.default_cache_ttl,
            ),
            "ncbi_blast": DatabaseConfig(
                name="NCBI BLAST",
                base_url="https://blast.ncbi.nlm.nih.gov/Blast.cgi",
                api_key=self.ncbi_api_key,
                rate_limit=1.0,  # BLAST is slow, don't hammer it
                timeout=120,  # BLAST can take a while
                max_retries=2,
                cache_ttl=3600,  # Cache BLAST results longer
            ),
        }

        # Check for database-specific environment overrides
        for db_name in self.databases:
            env_prefix = db_name.upper().replace("-", "_")

            # Check if disabled
            if os.getenv(f"{env_prefix}_ENABLED", "").lower() == "false":
                self.databases[db_name].enabled = False

            # Override URL
            url = os.getenv(f"{env_prefix}_URL")
            if url:
                self.databases[db_name].base_url = url

            # Override API key
            api_key = os.getenv(f"{env_prefix}_API_KEY")
            if api_key:
                self.databases[db_name].api_key = api_key

    def _configure_logging(self):
        """Configure logging based on settings."""
        logging.basicConfig(
            level=getattr(logging, self.log_level, logging.INFO),
            format=self.log_format,
        )

        # Reduce noise from HTTP libraries in production
        if self.env == Environment.PRODUCTION:
            logging.getLogger("urllib3").setLevel(logging.WARNING)
            logging.getLogger("requests").setLevel(logging.WARNING)

    def get_database_config(self, database: str) -> Optional[DatabaseConfig]:
        """Get configuration for a specific database."""
        db_lower = database.lower().replace(" ", "_").replace("-", "_")
        return self.databases.get(db_lower)

    def is_database_enabled(self, database: str) -> bool:
        """Check if a database is enabled."""
        config = self.get_database_config(database)
        return config is not None and config.enabled

    def to_dict(self) -> Dict[str, Any]:
        """Export configuration as dictionary (for logging/debugging)."""
        return {
            "env": self.env.value,
            "debug": self.debug,
            "log_level": self.log_level,
            "default_timeout": self.default_timeout,
            "default_max_retries": self.default_max_retries,
            "default_cache_ttl": self.default_cache_ttl,
            "ncbi_api_key": "***" if self.ncbi_api_key else None,
            "rate_limits": {
                "ensembl": self.ensembl_rate_limit,
                "uniprot": self.uniprot_rate_limit,
                "ncbi": self.ncbi_rate_limit,
                "intermine": self.intermine_rate_limit,
            },
            "features": {
                "caching": self.enable_caching,
                "rate_limiting": self.enable_rate_limiting,
                "circuit_breaker": self.enable_circuit_breaker,
            },
            "databases": {
                name: {
                    "enabled": db.enabled,
                    "base_url": db.base_url,
                    "rate_limit": db.rate_limit,
                }
                for name, db in self.databases.items()
            },
        }


# Singleton instance
_config: Optional[Config] = None


def get_config() -> Config:
    """
    Get the global configuration instance.

    Configuration is loaded once and cached.
    """
    global _config
    if _config is None:
        _config = Config()
        logger.info(f"Loaded configuration for environment: {_config.env.value}")
    return _config


def reload_config() -> Config:
    """
    Reload configuration from environment.

    Useful for testing or when environment variables change.
    """
    global _config
    _config = Config()
    logger.info(f"Reloaded configuration for environment: {_config.env.value}")
    return _config


# Convenience functions
def get_database_config(database: str) -> Optional[DatabaseConfig]:
    """Get configuration for a specific database."""
    return get_config().get_database_config(database)


def is_production() -> bool:
    """Check if running in production environment."""
    return get_config().env == Environment.PRODUCTION


def is_development() -> bool:
    """Check if running in development environment."""
    return get_config().env == Environment.DEVELOPMENT


# Example usage
if __name__ == "__main__":
    import json

    config = get_config()
    print("AgBioData MCP Configuration")
    print("=" * 50)
    print(json.dumps(config.to_dict(), indent=2))
