"""
File-based Database Adapters.

These adapters load entity data from files (CSV, JSON, TSV).
Useful for:
- Testing and development
- Databases that provide bulk data exports
- Static data snapshots
"""

import csv
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, TextIO

from ..core.entities import Accession, Entity, EntityType, Gene, Organism, Phenotype, Variant
from .base import AdapterConfig, AdapterRegistry, AdapterType, DatabaseAdapter

logger = logging.getLogger(__name__)


class FileAdapter(DatabaseAdapter):
    """
    Base adapter for file-based data sources.

    Subclasses implement specific file format parsing.
    """

    def __init__(self, config: AdapterConfig):
        super().__init__(config)
        self.file_path = config.custom_config.get("file_path")
        self._loaded_entities: Dict[EntityType, List[Entity]] = {}
        self._entity_type_field = config.custom_config.get("entity_type_field", "type")

    def connect(self) -> bool:
        """Load data from file."""
        if not self.file_path:
            logger.error("No file_path specified in config")
            return False

        path = Path(self.file_path)
        if not path.exists():
            logger.error(f"File not found: {self.file_path}")
            return False

        try:
            self._load_file(path)
            self._connected = True
            logger.info(f"Loaded data from {self.file_path}")
            return True

        except Exception as e:
            logger.error(f"Failed to load file {self.file_path}: {e}")
            return False

    def disconnect(self) -> None:
        """Clear loaded data."""
        self._loaded_entities.clear()
        self._connected = False

    def _load_file(self, path: Path) -> None:
        """Override in subclasses to implement file parsing."""
        raise NotImplementedError()

    def add_entities(self, entities: List[Entity]) -> None:
        """Add entities directly (for programmatic loading)."""
        for entity in entities:
            if entity.entity_type not in self._loaded_entities:
                self._loaded_entities[entity.entity_type] = []
            self._loaded_entities[entity.entity_type].append(entity)
        self._connected = True

    def fetch_entities(
        self,
        entity_type: EntityType,
        limit: Optional[int] = None,
        offset: int = 0,
        filters: Optional[Dict[str, Any]] = None,
    ) -> List[Entity]:
        """Fetch entities from loaded data."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        entities = self._loaded_entities.get(entity_type, [])

        # Apply filters
        if filters:
            entities = [e for e in entities if self._matches_filters(e, filters)]

        # Apply pagination
        if offset >= len(entities):
            return []

        end_idx = None if limit is None else offset + limit
        return entities[offset:end_idx]

    def _matches_filters(self, entity: Entity, filters: Dict[str, Any]) -> bool:
        """Check if entity matches all filters."""
        for key, value in filters.items():
            if key == "identifier":
                if entity.identifier != Entity.normalize_identifier(value):
                    return False
            elif key in entity.attributes:
                if entity.attributes[key] != value:
                    return False
            else:
                return False
        return True

    def fetch_entity_by_id(
        self, identifier: str, entity_type: Optional[EntityType] = None
    ) -> Optional[Entity]:
        """Fetch entity by ID from loaded data."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        normalized = Entity.normalize_identifier(identifier)

        for etype, entities in self._loaded_entities.items():
            if entity_type and etype != entity_type:
                continue
            for entity in entities:
                if entity.identifier == normalized:
                    return entity
                if normalized in entity.alternate_ids:
                    return entity

        return None

    def get_entity_count(self, entity_type: EntityType) -> int:
        """Get count of entities of a given type."""
        return len(self._loaded_entities.get(entity_type, []))


class CSVAdapter(FileAdapter):
    """
    Adapter for CSV files.

    Expected columns depend on entity type, but typically:
    - identifier: Primary identifier (required)
    - type: Entity type (gene, variant, etc.)
    - organism: Organism name
    - Additional columns become attributes

    Config options:
    - file_path: Path to CSV file
    - delimiter: Field delimiter (default: ',')
    - id_column: Name of identifier column (default: 'identifier')
    - type_column: Name of type column (default: 'type')
    - organism_column: Name of organism column (default: 'organism')
    """

    def __init__(self, config: AdapterConfig):
        super().__init__(config)
        self.delimiter = config.custom_config.get("delimiter", ",")
        self.id_column = config.custom_config.get("id_column", "identifier")
        self.type_column = config.custom_config.get("type_column", "type")
        self.organism_column = config.custom_config.get("organism_column", "organism")

    def _load_file(self, path: Path) -> None:
        """Parse CSV file and create entities."""
        with open(path, "r", newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter=self.delimiter)

            for row in reader:
                entity = self._row_to_entity(row)
                if entity:
                    if entity.entity_type not in self._loaded_entities:
                        self._loaded_entities[entity.entity_type] = []
                    self._loaded_entities[entity.entity_type].append(entity)

    def _row_to_entity(self, row: Dict[str, str]) -> Optional[Entity]:
        """Convert a CSV row to an Entity."""
        identifier = row.get(self.id_column)
        if not identifier:
            return None

        # Determine entity type
        type_str = row.get(self.type_column, "gene").lower()
        entity_type = self._parse_entity_type(type_str)

        # Determine organism
        organism_str = row.get(self.organism_column, "unknown")
        organism = self._parse_organism(organism_str)

        # Build attributes from remaining columns
        reserved_cols = {self.id_column, self.type_column, self.organism_column}
        attributes = {k: v for k, v in row.items() if k not in reserved_cols and v}

        # Create appropriate entity subclass
        if entity_type == EntityType.GENE:
            return Gene(
                identifier=identifier,
                source_database=self.database_name,
                organism=organism,
                symbol=row.get("symbol"),
                chromosome=row.get("chromosome"),
                start=int(row["start"]) if row.get("start") else None,
                end=int(row["end"]) if row.get("end") else None,
                description=row.get("description"),
                attributes=attributes,
            )
        elif entity_type == EntityType.VARIANT:
            return Variant(
                identifier=identifier,
                source_database=self.database_name,
                organism=organism,
                chromosome=row.get("chromosome"),
                position=int(row["position"]) if row.get("position") else None,
                reference=row.get("reference"),
                alternate=row.get("alternate"),
                attributes=attributes,
            )
        elif entity_type == EntityType.ACCESSION:
            return Accession(
                identifier=identifier,
                source_database=self.database_name,
                organism=organism,
                name=row.get("name"),
                grin_id=row.get("grin_id"),
                attributes=attributes,
            )
        elif entity_type == EntityType.PHENOTYPE:
            return Phenotype(
                identifier=identifier,
                source_database=self.database_name,
                organism=organism,
                trait_name=row.get("trait_name"),
                value=row.get("value"),
                attributes=attributes,
            )
        else:
            return Entity(
                identifier=identifier,
                entity_type=entity_type,
                source_database=self.database_name,
                organism=organism,
                attributes=attributes,
            )

    def _parse_entity_type(self, type_str: str) -> EntityType:
        """Parse entity type from string."""
        type_map = {
            "gene": EntityType.GENE,
            "variant": EntityType.VARIANT,
            "snp": EntityType.VARIANT,
            "accession": EntityType.ACCESSION,
            "germplasm": EntityType.ACCESSION,
            "phenotype": EntityType.PHENOTYPE,
            "trait": EntityType.PHENOTYPE,
            "protein": EntityType.PROTEIN,
            "pathway": EntityType.PATHWAY,
            "qtl": EntityType.QTL,
        }
        return type_map.get(type_str.lower(), EntityType.GENE)

    def _parse_organism(self, organism_str: str) -> Organism:
        """Parse organism from string."""
        organism_map = {
            "maize": Organism.MAIZE,
            "zea mays": Organism.MAIZE,
            "corn": Organism.MAIZE,
            "soybean": Organism.SOYBEAN,
            "glycine max": Organism.SOYBEAN,
            "wheat": Organism.WHEAT,
            "rice": Organism.RICE,
            "oryza sativa": Organism.RICE,
            "arabidopsis": Organism.ARABIDOPSIS,
            "cassava": Organism.CASSAVA,
            "sorghum": Organism.SORGHUM,
            "cattle": Organism.CATTLE,
            "bos taurus": Organism.CATTLE,
            "pig": Organism.PIG,
            "chicken": Organism.CHICKEN,
        }
        return organism_map.get(organism_str.lower(), Organism.UNKNOWN)


class JSONAdapter(FileAdapter):
    """
    Adapter for JSON files.

    Expected format:
    {
        "entities": [
            {
                "identifier": "...",
                "entity_type": "gene",
                "organism": "maize",
                "attributes": {...}
            },
            ...
        ]
    }

    Or a simple list of entities:
    [
        {"identifier": "...", "entity_type": "gene", ...},
        ...
    ]
    """

    def _load_file(self, path: Path) -> None:
        """Parse JSON file and create entities."""
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)

        # Handle both formats
        if isinstance(data, dict):
            entities_data = data.get("entities", [])
        elif isinstance(data, list):
            entities_data = data
        else:
            raise ValueError("Invalid JSON format")

        for item in entities_data:
            entity = self._dict_to_entity(item)
            if entity:
                if entity.entity_type not in self._loaded_entities:
                    self._loaded_entities[entity.entity_type] = []
                self._loaded_entities[entity.entity_type].append(entity)

    def _dict_to_entity(self, data: Dict[str, Any]) -> Optional[Entity]:
        """Convert a dictionary to an Entity."""
        return Entity.from_dict(
            {
                **data,
                "source_database": self.database_name,
            }
        )


# Register adapters
AdapterRegistry.register_adapter_class(AdapterType.FILE, CSVAdapter)
