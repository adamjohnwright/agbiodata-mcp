"""
BrAPI (Breeding API) Database Adapter.

BrAPI is a standardized RESTful API for plant breeding databases.
Many AgBioData breeding platforms support BrAPI, including:
- CassavaBase
- SweetPotatoBase
- YamBase
- BreedingInsight
- And others

See: https://brapi.org/
"""

from typing import List, Dict, Optional, Any
import logging

from .base import DatabaseAdapter, AdapterConfig, AdapterType, AdapterRegistry
from ..core.entities import (
    Entity, Gene, Variant, Accession, Phenotype,
    EntityType, Organism
)

logger = logging.getLogger(__name__)


# Known BrAPI endpoints in AgBioData
KNOWN_BRAPI_INSTANCES = {
    "cassavabase": {
        "name": "CassavaBase",
        "url": "https://cassavabase.org/brapi/v2",
        "organism": Organism.CASSAVA,
    },
    "sweetpotatobase": {
        "name": "SweetPotatoBase",
        "url": "https://sweetpotatobase.org/brapi/v2",
        "organism": Organism.UNKNOWN,  # Sweet potato
    },
    "yambase": {
        "name": "YamBase",
        "url": "https://yambase.org/brapi/v2",
        "organism": Organism.UNKNOWN,  # Yam
    },
    "musabase": {
        "name": "MusaBase",
        "url": "https://musabase.org/brapi/v2",
        "organism": Organism.UNKNOWN,  # Banana/Musa
    },
}


class BrAPIAdapter(DatabaseAdapter):
    """
    Adapter for BrAPI-compliant breeding databases.

    BrAPI provides standardized endpoints for:
    - Germplasm (accessions)
    - Studies (trials)
    - Observations (phenotypes)
    - Variants (genotyping data)
    - Markers
    """

    def __init__(self, config: AdapterConfig):
        super().__init__(config)

        # BrAPI version (v1 or v2)
        self.brapi_version = config.custom_config.get("brapi_version", "v2")

        # HTTP session
        self._session = None

        # Simulation mode
        self._simulation_mode = config.custom_config.get("simulation", True)
        self._simulated_data: Dict[EntityType, List[Entity]] = {}

    def connect(self) -> bool:
        """Connect to BrAPI server."""
        if self._simulation_mode:
            logger.info(f"BrAPIAdapter {self.database_name}: simulation mode")
            self._connected = True
            return True

        try:
            # In production, verify BrAPI server is accessible
            # GET /brapi/v2/serverinfo
            self._connected = True
            logger.info(f"Connected to BrAPI: {self.database_name}")
            return True

        except Exception as e:
            logger.error(f"Failed to connect to {self.database_name}: {e}")
            self._connected = False
            return False

    def disconnect(self) -> None:
        """Disconnect from BrAPI server."""
        if self._session:
            self._session = None
        self._connected = False
        logger.info(f"Disconnected from BrAPI: {self.database_name}")

    def load_simulation_data(self, entity_type: EntityType, entities: List[Entity]) -> None:
        """Load data for simulation mode."""
        self._simulated_data[entity_type] = entities

    def fetch_entities(
        self,
        entity_type: EntityType,
        limit: Optional[int] = None,
        offset: int = 0,
        filters: Optional[Dict[str, Any]] = None
    ) -> List[Entity]:
        """Fetch entities from BrAPI server."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        if self._simulation_mode:
            entities = self._simulated_data.get(entity_type, [])
            if offset >= len(entities):
                return []
            end_idx = None if limit is None else offset + limit
            return entities[offset:end_idx]

        # Route to appropriate BrAPI endpoint
        endpoint_map = {
            EntityType.ACCESSION: "/germplasm",
            EntityType.PHENOTYPE: "/observations",
            EntityType.VARIANT: "/variants",
            EntityType.GENE: "/markers",  # Markers are closest to genes in BrAPI
        }

        endpoint = endpoint_map.get(entity_type)
        if not endpoint:
            logger.warning(f"Entity type {entity_type} not supported by BrAPI")
            return []

        # Execute request
        results = self._brapi_request(endpoint, limit, offset, filters)

        # Transform results
        return [self._transform_result(r, entity_type) for r in results]

    def fetch_entity_by_id(
        self,
        identifier: str,
        entity_type: Optional[EntityType] = None
    ) -> Optional[Entity]:
        """Fetch entity by ID."""
        if not self._connected:
            raise RuntimeError("Adapter not connected")

        if self._simulation_mode:
            for etype, entities in self._simulated_data.items():
                if entity_type and etype != entity_type:
                    continue
                for entity in entities:
                    if entity.identifier == Entity.normalize_identifier(identifier):
                        return entity
            return None

        # Would call specific BrAPI endpoint, e.g., /germplasm/{germplasmDbId}
        return None

    def _brapi_request(
        self,
        endpoint: str,
        limit: Optional[int] = None,
        offset: int = 0,
        filters: Optional[Dict[str, Any]] = None
    ) -> List[Dict[str, Any]]:
        """
        Make a BrAPI request.

        BrAPI uses consistent pagination:
        - pageSize: number of results per page
        - page: page number (0-indexed)
        """
        if self._simulation_mode:
            return []

        # Would make HTTP request with pagination
        # Handle BrAPI response format: { "result": { "data": [...] } }
        return []

    def _transform_result(
        self,
        result: Dict[str, Any],
        entity_type: EntityType
    ) -> Entity:
        """Transform BrAPI result to Entity."""
        if entity_type == EntityType.ACCESSION:
            return Accession(
                identifier=result.get("germplasmDbId", ""),
                source_database=self.database_name,
                organism=self.config.organism,
                name=result.get("germplasmName"),
                grin_id=result.get("accessionNumber"),
                country_of_origin=result.get("countryOfOriginCode"),
                attributes={
                    "pedigree": result.get("pedigree"),
                    "genus": result.get("genus"),
                    "species": result.get("species"),
                    "synonyms": result.get("synonyms", []),
                }
            )
        elif entity_type == EntityType.PHENOTYPE:
            return Phenotype(
                identifier=result.get("observationDbId", ""),
                source_database=self.database_name,
                organism=self.config.organism,
                trait_name=result.get("observationVariableName"),
                value=result.get("value"),
                linked_entity_id=result.get("germplasmDbId"),
                attributes={
                    "study_id": result.get("studyDbId"),
                    "observation_date": result.get("observationTimeStamp"),
                    "season": result.get("season"),
                }
            )
        elif entity_type == EntityType.VARIANT:
            return Variant(
                identifier=result.get("variantDbId", ""),
                source_database=self.database_name,
                organism=self.config.organism,
                chromosome=result.get("referenceName"),
                position=result.get("start"),
                reference=result.get("referenceBases"),
                alternate=",".join(result.get("alternateBases", [])),
            )
        else:
            return Entity(
                identifier=result.get("id", str(result)),
                entity_type=entity_type,
                source_database=self.database_name,
                organism=self.config.organism,
                attributes=result,
            )

    # BrAPI-specific methods

    def fetch_germplasm(
        self,
        study_id: Optional[str] = None,
        limit: Optional[int] = None
    ) -> List[Accession]:
        """Fetch germplasm/accessions."""
        filters = {"studyDbId": study_id} if study_id else None
        entities = self.fetch_entities(EntityType.ACCESSION, limit=limit, filters=filters)
        return [e for e in entities if isinstance(e, Accession)]

    def fetch_observations(
        self,
        study_id: Optional[str] = None,
        germplasm_id: Optional[str] = None,
        trait_id: Optional[str] = None,
        limit: Optional[int] = None
    ) -> List[Phenotype]:
        """Fetch phenotype observations."""
        filters = {}
        if study_id:
            filters["studyDbId"] = study_id
        if germplasm_id:
            filters["germplasmDbId"] = germplasm_id
        if trait_id:
            filters["observationVariableDbId"] = trait_id

        entities = self.fetch_entities(
            EntityType.PHENOTYPE,
            limit=limit,
            filters=filters if filters else None
        )
        return [e for e in entities if isinstance(e, Phenotype)]

    def fetch_studies(self) -> List[Dict[str, Any]]:
        """Fetch available studies/trials."""
        if self._simulation_mode:
            return []
        return self._brapi_request("/studies")

    def fetch_traits(self) -> List[Dict[str, Any]]:
        """Fetch available trait definitions."""
        if self._simulation_mode:
            return []
        return self._brapi_request("/observationvariables")


# Register the adapter
AdapterRegistry.register_adapter_class(AdapterType.BRAPI, BrAPIAdapter)
