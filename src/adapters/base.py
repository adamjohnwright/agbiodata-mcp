"""
Base adapter classes for AgBioData MCP.

All database adapters inherit from DatabaseAdapter and implement
methods to fetch entities and transform them to the common model.
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import List, Dict, Optional, Any, Iterator, Set
from enum import Enum
import logging

from ..core.entities import Entity, EntityType, Organism

logger = logging.getLogger(__name__)


class AdapterType(Enum):
    """Types of database adapters."""
    INTERMINE = "intermine"
    BRAPI = "brapi"
    REST = "rest"
    FILE = "file"
    CUSTOM = "custom"


@dataclass
class AdapterConfig:
    """
    Configuration for a database adapter.

    Attributes:
        database_name: Unique name for this database in AgBioData MCP
        adapter_type: Type of adapter to use
        base_url: Base URL for API access (if applicable)
        api_key: API key for authentication (if required)
        organism: Primary organism for this database
        entity_types: Types of entities to extract
        batch_size: Number of entities to fetch per request
        rate_limit: Maximum requests per second
        custom_config: Adapter-specific configuration
    """
    database_name: str
    adapter_type: AdapterType = AdapterType.INTERMINE
    base_url: Optional[str] = None
    api_key: Optional[str] = None
    organism: Organism = Organism.UNKNOWN
    entity_types: List[EntityType] = field(default_factory=lambda: [EntityType.GENE])
    batch_size: int = 1000
    rate_limit: float = 10.0  # requests per second
    custom_config: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if not self.database_name:
            raise ValueError("database_name is required")


class DatabaseAdapter(ABC):
    """
    Abstract base class for database adapters.

    Adapters are responsible for:
    1. Connecting to a data source
    2. Fetching entities (genes, variants, etc.)
    3. Transforming them to the common Entity model
    4. Handling pagination and rate limiting
    """

    def __init__(self, config: AdapterConfig):
        self.config = config
        self.database_name = config.database_name
        self._connected = False
        self._entity_cache: Dict[str, Entity] = {}

    @property
    def is_connected(self) -> bool:
        """Check if adapter is connected to data source."""
        return self._connected

    @abstractmethod
    def connect(self) -> bool:
        """
        Establish connection to the data source.

        Returns True if connection successful.
        """
        pass

    @abstractmethod
    def disconnect(self) -> None:
        """Close connection to data source."""
        pass

    @abstractmethod
    def fetch_entities(
        self,
        entity_type: EntityType,
        limit: Optional[int] = None,
        offset: int = 0,
        filters: Optional[Dict[str, Any]] = None
    ) -> List[Entity]:
        """
        Fetch entities of a given type from the data source.

        Args:
            entity_type: Type of entities to fetch
            limit: Maximum number to fetch (None = all)
            offset: Starting offset for pagination
            filters: Optional filters (database-specific)

        Returns:
            List of Entity objects
        """
        pass

    @abstractmethod
    def fetch_entity_by_id(
        self,
        identifier: str,
        entity_type: Optional[EntityType] = None
    ) -> Optional[Entity]:
        """
        Fetch a single entity by its identifier.

        Args:
            identifier: The entity identifier
            entity_type: Optional type hint for efficiency

        Returns:
            Entity if found, None otherwise
        """
        pass

    def fetch_all_entities(
        self,
        entity_types: Optional[List[EntityType]] = None
    ) -> Iterator[Entity]:
        """
        Iterate over all entities from this database.

        Uses pagination internally for efficiency.

        Args:
            entity_types: Types to fetch (default: from config)

        Yields:
            Entity objects
        """
        types_to_fetch = entity_types or self.config.entity_types

        for entity_type in types_to_fetch:
            offset = 0
            while True:
                batch = self.fetch_entities(
                    entity_type=entity_type,
                    limit=self.config.batch_size,
                    offset=offset
                )
                if not batch:
                    break

                for entity in batch:
                    yield entity

                offset += len(batch)
                if len(batch) < self.config.batch_size:
                    break

    def get_supported_entity_types(self) -> List[EntityType]:
        """Get entity types this adapter can provide."""
        return self.config.entity_types

    def get_entity_count(self, entity_type: EntityType) -> int:
        """
        Get count of entities of a given type.

        Default implementation fetches all and counts.
        Subclasses should override for efficiency.
        """
        entities = self.fetch_entities(entity_type)
        return len(entities)

    def search_entities(
        self,
        query: str,
        entity_type: Optional[EntityType] = None,
        limit: int = 100
    ) -> List[Entity]:
        """
        Search for entities matching a query string.

        Default implementation does basic substring matching.
        Subclasses should override for database-specific search.
        """
        results = []
        query_upper = query.upper()

        for etype in (self.config.entity_types if entity_type is None else [entity_type]):
            for entity in self.fetch_entities(etype):
                if query_upper in entity.identifier:
                    results.append(entity)
                    if len(results) >= limit:
                        return results
                elif any(query_upper in str(v).upper() for v in entity.attributes.values()):
                    results.append(entity)
                    if len(results) >= limit:
                        return results

        return results

    def __enter__(self):
        """Context manager entry."""
        self.connect()
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit."""
        self.disconnect()
        return False


class AdapterRegistry:
    """
    Registry for database adapters.

    Manages adapter instances and provides factory methods for
    creating adapters from configuration.
    """

    _adapters: Dict[str, DatabaseAdapter] = {}
    _adapter_classes: Dict[AdapterType, type] = {}

    @classmethod
    def register_adapter_class(cls, adapter_type: AdapterType, adapter_class: type) -> None:
        """Register an adapter class for a given type."""
        cls._adapter_classes[adapter_type] = adapter_class

    @classmethod
    def create_adapter(cls, config: AdapterConfig) -> DatabaseAdapter:
        """
        Create an adapter from configuration.

        Args:
            config: Adapter configuration

        Returns:
            Configured adapter instance
        """
        adapter_class = cls._adapter_classes.get(config.adapter_type)
        if adapter_class is None:
            raise ValueError(f"No adapter registered for type: {config.adapter_type}")

        adapter = adapter_class(config)
        cls._adapters[config.database_name] = adapter
        return adapter

    @classmethod
    def get_adapter(cls, database_name: str) -> Optional[DatabaseAdapter]:
        """Get a registered adapter by database name."""
        return cls._adapters.get(database_name)

    @classmethod
    def list_adapters(cls) -> List[str]:
        """List all registered adapter database names."""
        return list(cls._adapters.keys())
