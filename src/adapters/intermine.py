"""
InterMine Database Adapter.

InterMine is a widely-used platform for biological databases.
Many AgBioData members use InterMine, including:
- MaizeGDB (MaizeMine)
- SoyBase (SoyMine)
- LegFed databases (PeanutMine, BeanMine, etc.)
- Others

This adapter uses the InterMine REST API to fetch entities.
See: https://intermine.readthedocs.io/en/latest/web-services/
"""

from typing import List, Dict, Optional, Any
import logging
import json

from .base import DatabaseAdapter, AdapterConfig, AdapterType, AdapterRegistry
from ..core.entities import Entity, Gene, Variant, Phenotype, EntityType, Organism

logger = logging.getLogger(__name__)


# Known InterMine instances in AgBioData
KNOWN_INTERMINE_INSTANCES = {
    "maizegdb": {
        "name": "MaizeGDB",
        "url": "https://maizegdb.org/maizemine",
        "organism": Organism.MAIZE,
    },
    "soybase": {
        "name": "SoyBase",
        "url": "https://soybase.org/soymine",
        "organism": Organism.SOYBEAN,
    },
    "gramene": {
        "name": "Gramene",
        "url": "https://ensembl.gramene.org/",
        "organism": Organism.MULTI,
    },
    "thalemine": {
        "name": "ThaleMine",
        "url": "https://apps.araport.org/thalemine",
        "organism": Organism.ARABIDOPSIS,
    },
    "medicmine": {
        "name": "MedicMine",
        "url": "https://medicmine.jcvi.org/medicmine",
        "organism": Organism.UNKNOWN,  # Medicago truncatula
    },
}


class InterMineAdapter(DatabaseAdapter):
    """
    Adapter for InterMine-based databases.

    Uses the InterMine REST API to fetch:
    - Genes (Gene class)
    - Proteins (Protein class)
    - Sequences (various classes)
    - Pathways (Pathway class)
    - Ontology terms (OntologyTerm class)
    """

    def __init__(self, config: AdapterConfig):
        super().__init__(config)

        # HTTP client (would use aiohttp or requests in production)
        self._session = None

        # InterMine-specific config
        self.api_version = config.custom_config.get("api_version", "v27")
        self.model_cache: Dict[str, Any] = {}

        # For simulation mode (no real API calls)
        self._simulation_mode = config.custom_config.get("simulation", True)
        self._simulated_data: Dict[EntityType, List[Entity]] = {}

    def connect(self) -> bool:
        """Connect to InterMine instance."""
        if self._simulation_mode:
            logger.info(f"InterMineAdapter {self.database_name}: simulation mode")
            self._connected = True
            return True

        try:
            # In production, would establish HTTP session and verify connectivity
            # self._session = requests.Session()
            # response = self._session.get(f"{self.config.base_url}/service/version")
            # response.raise_for_status()

            self._connected = True
            logger.info(f"Connected to InterMine: {self.database_name}")
            return True

        except Exception as e:
            logger.error(f"Failed to connect to {self.database_name}: {e}")
            self._connected = False
            return False

    def disconnect(self) -> None:
        """Disconnect from InterMine instance."""
        if self._session:
            # self._session.close()
            self._session = None
        self._connected = False
        logger.info(f"Disconnected from InterMine: {self.database_name}")

    def load_simulation_data(self, entity_type: EntityType, entities: List[Entity]) -> None:
        """Load data for simulation mode."""
        self._simulated_data[entity_type] = entities
        logger.info(f"Loaded {len(entities)} {entity_type.value}s for simulation")

    def fetch_entities(
        self,
        entity_type: EntityType,
        limit: Optional[int] = None,
        offset: int = 0,
        filters: Optional[Dict[str, Any]] = None
    ) -> List[Entity]:
        """Fetch entities from InterMine."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        if self._simulation_mode:
            return self._fetch_simulated(entity_type, limit, offset)

        # Build InterMine query
        query = self._build_query(entity_type, filters)

        # Execute query
        results = self._execute_query(query, limit, offset)

        # Transform to Entity objects
        return [self._transform_result(r, entity_type) for r in results]

    def _fetch_simulated(
        self,
        entity_type: EntityType,
        limit: Optional[int],
        offset: int
    ) -> List[Entity]:
        """Fetch from simulated data."""
        entities = self._simulated_data.get(entity_type, [])

        if offset >= len(entities):
            return []

        end_idx = None if limit is None else offset + limit
        return entities[offset:end_idx]

    def fetch_entity_by_id(
        self,
        identifier: str,
        entity_type: Optional[EntityType] = None
    ) -> Optional[Entity]:
        """Fetch a single entity by ID."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        if self._simulation_mode:
            # Search simulated data
            for etype, entities in self._simulated_data.items():
                if entity_type and etype != entity_type:
                    continue
                for entity in entities:
                    if entity.identifier == Entity.normalize_identifier(identifier):
                        return entity
            return None

        # Build ID lookup query
        types_to_search = [entity_type] if entity_type else self.config.entity_types
        for etype in types_to_search:
            query = self._build_id_query(identifier, etype)
            results = self._execute_query(query, limit=1)
            if results:
                return self._transform_result(results[0], etype)

        return None

    def _build_query(
        self,
        entity_type: EntityType,
        filters: Optional[Dict[str, Any]] = None
    ) -> Dict[str, Any]:
        """Build an InterMine PathQuery."""
        # Map entity types to InterMine classes
        type_to_class = {
            EntityType.GENE: "Gene",
            EntityType.PROTEIN: "Protein",
            EntityType.VARIANT: "SequenceAlteration",
            EntityType.PATHWAY: "Pathway",
            EntityType.ONTOLOGY_TERM: "OntologyTerm",
        }

        im_class = type_to_class.get(entity_type, "Gene")

        # Build query structure
        query = {
            "from": im_class,
            "select": self._get_fields_for_type(entity_type),
            "where": [],
        }

        # Add filters
        if filters:
            for field, value in filters.items():
                query["where"].append({
                    "path": field,
                    "op": "=",
                    "value": value
                })

        return query

    def _build_id_query(self, identifier: str, entity_type: EntityType) -> Dict[str, Any]:
        """Build query to fetch by ID."""
        query = self._build_query(entity_type)
        query["where"].append({
            "path": "primaryIdentifier",
            "op": "=",
            "value": identifier
        })
        return query

    def _get_fields_for_type(self, entity_type: EntityType) -> List[str]:
        """Get InterMine fields to select for each type."""
        common_fields = ["primaryIdentifier", "secondaryIdentifier", "symbol", "name"]

        type_specific = {
            EntityType.GENE: common_fields + [
                "chromosome.primaryIdentifier",
                "chromosomeLocation.start",
                "chromosomeLocation.end",
                "chromosomeLocation.strand",
                "description",
            ],
            EntityType.PROTEIN: common_fields + [
                "length",
                "molecularWeight",
            ],
            EntityType.VARIANT: [
                "primaryIdentifier",
                "chromosome.primaryIdentifier",
                "chromosomeLocation.start",
                "referenceAllele",
                "alternateAllele",
            ],
            EntityType.PATHWAY: common_fields + [
                "identifier",
            ],
        }

        return type_specific.get(entity_type, common_fields)

    def _execute_query(
        self,
        query: Dict[str, Any],
        limit: Optional[int] = None,
        offset: int = 0
    ) -> List[Dict[str, Any]]:
        """
        Execute an InterMine query.

        In production, this would make HTTP requests to the InterMine API.
        """
        if self._simulation_mode:
            return []

        # Would use InterMine REST API:
        # POST /query/results with JSON query
        # Handle pagination with size/start parameters

        # Placeholder for actual implementation
        logger.warning("InterMine API execution not implemented")
        return []

    def _transform_result(
        self,
        result: Dict[str, Any],
        entity_type: EntityType
    ) -> Entity:
        """Transform an InterMine result to an Entity."""
        identifier = result.get("primaryIdentifier", "")

        if entity_type == EntityType.GENE:
            return Gene(
                identifier=identifier,
                source_database=self.database_name,
                organism=self.config.organism,
                symbol=result.get("symbol"),
                chromosome=result.get("chromosome.primaryIdentifier"),
                start=result.get("chromosomeLocation.start"),
                end=result.get("chromosomeLocation.end"),
                strand=result.get("chromosomeLocation.strand"),
                description=result.get("description"),
                alternate_ids={result["secondaryIdentifier"]}
                    if result.get("secondaryIdentifier") else set(),
            )
        elif entity_type == EntityType.VARIANT:
            return Variant(
                identifier=identifier,
                source_database=self.database_name,
                organism=self.config.organism,
                chromosome=result.get("chromosome.primaryIdentifier"),
                position=result.get("chromosomeLocation.start"),
                reference=result.get("referenceAllele"),
                alternate=result.get("alternateAllele"),
            )
        else:
            return Entity(
                identifier=identifier,
                entity_type=entity_type,
                source_database=self.database_name,
                organism=self.config.organism,
                attributes=result,
            )

    def fetch_genes_by_pathway(self, pathway_id: str) -> List[Gene]:
        """Fetch all genes in a pathway."""
        entities = self.fetch_entities(
            EntityType.GENE,
            filters={"pathways.identifier": pathway_id}
        )
        return [e for e in entities if isinstance(e, Gene)]

    def fetch_genes_by_go_term(self, go_term: str) -> List[Gene]:
        """Fetch all genes with a GO annotation."""
        entities = self.fetch_entities(
            EntityType.GENE,
            filters={"goAnnotation.ontologyTerm.identifier": go_term}
        )
        return [e for e in entities if isinstance(e, Gene)]


# Register the adapter
AdapterRegistry.register_adapter_class(AdapterType.INTERMINE, InterMineAdapter)
