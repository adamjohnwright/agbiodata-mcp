"""
Entity definitions for AgBioData MCP.

These represent the biological entities that databases contribute to AgBioData MCP.
Each entity has a normalized identifier and optional attributes/annotations.

Entity Types:
- Gene: Gene identifiers with optional annotations
- Variant: SNPs, indels, structural variants
- Accession: Germplasm/cultivar accession numbers
- Phenotype: Trait observations linked to entities

Identifiers are normalized to enable matching across databases that may use
different naming conventions (e.g., Zm00001d012345 vs GRMZM2G012345 for maize genes).
"""

import hashlib
import re
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Set


class EntityType(Enum):
    """Types of biological entities supported by AgBioData MCP."""

    GENE = "gene"
    VARIANT = "variant"
    ACCESSION = "accession"
    PHENOTYPE = "phenotype"
    PROTEIN = "protein"
    PATHWAY = "pathway"
    QTL = "qtl"
    ONTOLOGY_TERM = "ontology_term"


class Organism(Enum):
    """Organisms represented in AgBioData databases."""

    # Plants
    MAIZE = "Zea mays"
    SOYBEAN = "Glycine max"
    WHEAT = "Triticum aestivum"
    RICE = "Oryza sativa"
    ARABIDOPSIS = "Arabidopsis thaliana"
    CASSAVA = "Manihot esculenta"
    SORGHUM = "Sorghum bicolor"
    POTATO = "Solanum tuberosum"
    TOMATO = "Solanum lycopersicum"
    GRAPE = "Vitis vinifera"
    COTTON = "Gossypium hirsutum"
    BARLEY = "Hordeum vulgare"
    # Animals
    CATTLE = "Bos taurus"
    PIG = "Sus scrofa"
    CHICKEN = "Gallus gallus"
    SHEEP = "Ovis aries"
    # Other
    UNKNOWN = "unknown"
    MULTI = "multiple"


@dataclass
class Entity:
    """
    Base class for all biological entities in AgBioData MCP.

    Attributes:
        identifier: The primary identifier (normalized)
        entity_type: Type of entity (gene, variant, etc.)
        source_database: Which AgBioData database contributed this
        organism: The organism this entity belongs to
        attributes: Key-value annotations (ontology terms, descriptions, etc.)
        alternate_ids: Other identifiers that map to this entity
    """

    identifier: str
    entity_type: EntityType
    source_database: str
    organism: Organism = Organism.UNKNOWN
    attributes: Dict[str, Any] = field(default_factory=dict)
    alternate_ids: Set[str] = field(default_factory=set)

    def __post_init__(self):
        """Normalize the identifier after initialization."""
        self.identifier = self.normalize_identifier(self.identifier)
        self.alternate_ids = {self.normalize_identifier(aid) for aid in self.alternate_ids}

    @staticmethod
    def normalize_identifier(identifier: str) -> str:
        """
        Normalize an identifier for consistent matching.

        - Convert to uppercase
        - Remove common prefixes/suffixes
        - Strip whitespace
        """
        if not identifier:
            return ""
        normalized = identifier.strip().upper()
        # Remove version suffixes (e.g., .1, .2)
        normalized = re.sub(r"\.\d+$", "", normalized)
        return normalized

    def get_hash(self) -> bytes:
        """
        Get a cryptographic hash of this entity for PSI operations.

        Uses SHA-256 truncated to 128 bits for efficiency while maintaining
        security for set intersection operations.
        """
        # Include type and identifier in hash to avoid collisions across types
        hash_input = f"{self.entity_type.value}:{self.identifier}".encode("utf-8")
        return hashlib.sha256(hash_input).digest()[:16]

    def get_canonical_hash(self) -> bytes:
        """
        Get a hash that will match across equivalent IDs in different databases.

        Uses the ID mapper to find canonical IDs, so entities with different
        identifiers but representing the same biological entity will hash
        to the same value.
        """
        from .id_mapping import get_id_mapper

        mapper = get_id_mapper()
        canonical = mapper.get_canonical(self.identifier)

        if canonical:
            # Use canonical ID for hash
            hash_input = f"{self.entity_type.value}:canonical:{canonical.canonical}".encode("utf-8")
        else:
            # No known mapping - try alternate IDs
            for alt_id in self.alternate_ids:
                canonical = mapper.get_canonical(alt_id)
                if canonical:
                    hash_input = f"{self.entity_type.value}:canonical:{canonical.canonical}".encode(
                        "utf-8"
                    )
                    break
            else:
                # Fall back to regular hash
                return self.get_hash()

        return hashlib.sha256(hash_input).digest()[:16]

    def get_hash_int(self) -> int:
        """Get hash as an integer for arithmetic secret sharing."""
        return int.from_bytes(self.get_hash(), byteorder="big")

    def matches(self, other: "Entity") -> bool:
        """Check if this entity matches another (same type and identifier)."""
        if self.entity_type != other.entity_type:
            return False
        if self.identifier == other.identifier:
            return True
        # Check alternate IDs
        if self.identifier in other.alternate_ids:
            return True
        if other.identifier in self.alternate_ids:
            return True
        return bool(self.alternate_ids & other.alternate_ids)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary for serialization."""
        return {
            "identifier": self.identifier,
            "entity_type": self.entity_type.value,
            "source_database": self.source_database,
            "organism": self.organism.value,
            "attributes": self.attributes,
            "alternate_ids": list(self.alternate_ids),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "Entity":
        """Create entity from dictionary."""
        entity_type = EntityType(data["entity_type"])
        organism = Organism(data.get("organism", "unknown"))

        # Route to appropriate subclass
        subclass_map = {
            EntityType.GENE: Gene,
            EntityType.VARIANT: Variant,
            EntityType.ACCESSION: Accession,
            EntityType.PHENOTYPE: Phenotype,
        }

        target_class = subclass_map.get(entity_type, cls)
        return target_class(
            identifier=data["identifier"],
            entity_type=entity_type,
            source_database=data["source_database"],
            organism=organism,
            attributes=data.get("attributes", {}),
            alternate_ids=set(data.get("alternate_ids", [])),
        )


@dataclass
class Gene(Entity):
    """
    A gene entity with genomic location and functional annotations.

    Common attributes:
        - chromosome: Chromosome/scaffold location
        - start, end: Genomic coordinates
        - strand: + or -
        - symbol: Gene symbol (e.g., ZmBx1)
        - description: Functional description
        - go_terms: Gene Ontology annotations
        - pathways: Pathway memberships
    """

    def __init__(
        self,
        identifier: str,
        source_database: str,
        organism: Organism = Organism.UNKNOWN,
        symbol: Optional[str] = None,
        chromosome: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        strand: Optional[str] = None,
        description: Optional[str] = None,
        go_terms: Optional[List[str]] = None,
        attributes: Optional[Dict[str, Any]] = None,
        alternate_ids: Optional[Set[str]] = None,
        **kwargs,
    ):
        attrs = attributes or {}
        if symbol:
            attrs["symbol"] = symbol
        if chromosome:
            attrs["chromosome"] = chromosome
        if start is not None:
            attrs["start"] = start
        if end is not None:
            attrs["end"] = end
        if strand:
            attrs["strand"] = strand
        if description:
            attrs["description"] = description
        if go_terms:
            attrs["go_terms"] = go_terms

        super().__init__(
            identifier=identifier,
            entity_type=EntityType.GENE,
            source_database=source_database,
            organism=organism,
            attributes=attrs,
            alternate_ids=alternate_ids or set(),
        )

    @property
    def symbol(self) -> Optional[str]:
        return self.attributes.get("symbol")

    @property
    def chromosome(self) -> Optional[str]:
        return self.attributes.get("chromosome")

    @property
    def location(self) -> Optional[str]:
        """Get genomic location string."""
        chrom = self.attributes.get("chromosome")
        start = self.attributes.get("start")
        end = self.attributes.get("end")
        if chrom and start and end:
            return f"{chrom}:{start}-{end}"
        return None


@dataclass
class Variant(Entity):
    """
    A genetic variant (SNP, indel, structural variant).

    Common attributes:
        - chromosome: Chromosome/scaffold location
        - position: Genomic position
        - reference: Reference allele
        - alternate: Alternate allele(s)
        - variant_type: SNP, INDEL, SV, etc.
        - gene_id: Associated gene if in/near a gene
        - consequence: Functional consequence (missense, synonymous, etc.)
    """

    def __init__(
        self,
        identifier: str,
        source_database: str,
        organism: Organism = Organism.UNKNOWN,
        chromosome: Optional[str] = None,
        position: Optional[int] = None,
        reference: Optional[str] = None,
        alternate: Optional[str] = None,
        variant_type: Optional[str] = None,
        gene_id: Optional[str] = None,
        attributes: Optional[Dict[str, Any]] = None,
        alternate_ids: Optional[Set[str]] = None,
        **kwargs,
    ):
        attrs = attributes or {}
        if chromosome:
            attrs["chromosome"] = chromosome
        if position is not None:
            attrs["position"] = position
        if reference:
            attrs["reference"] = reference
        if alternate:
            attrs["alternate"] = alternate
        if variant_type:
            attrs["variant_type"] = variant_type
        if gene_id:
            attrs["gene_id"] = gene_id

        super().__init__(
            identifier=identifier,
            entity_type=EntityType.VARIANT,
            source_database=source_database,
            organism=organism,
            attributes=attrs,
            alternate_ids=alternate_ids or set(),
        )

    @staticmethod
    def make_identifier(chromosome: str, position: int, reference: str, alternate: str) -> str:
        """Create a standard identifier from variant components."""
        return f"{chromosome}:{position}:{reference}:{alternate}"


@dataclass
class Accession(Entity):
    """
    A germplasm/cultivar accession.

    Common attributes:
        - name: Accession name or cultivar name
        - grin_id: GRIN (Germplasm Resources Information Network) ID
        - collection: Source collection or genebank
        - country_of_origin: Country where collected/developed
        - improvement_status: Wild, landrace, breeding line, cultivar
    """

    def __init__(
        self,
        identifier: str,
        source_database: str,
        organism: Organism = Organism.UNKNOWN,
        name: Optional[str] = None,
        grin_id: Optional[str] = None,
        collection: Optional[str] = None,
        country_of_origin: Optional[str] = None,
        attributes: Optional[Dict[str, Any]] = None,
        alternate_ids: Optional[Set[str]] = None,
        **kwargs,
    ):
        attrs = attributes or {}
        if name:
            attrs["name"] = name
        if grin_id:
            attrs["grin_id"] = grin_id
        if collection:
            attrs["collection"] = collection
        if country_of_origin:
            attrs["country_of_origin"] = country_of_origin

        super().__init__(
            identifier=identifier,
            entity_type=EntityType.ACCESSION,
            source_database=source_database,
            organism=organism,
            attributes=attrs,
            alternate_ids=alternate_ids or set(),
        )


@dataclass
class Phenotype(Entity):
    """
    A phenotype observation or trait association.

    Common attributes:
        - trait_name: Name of the trait measured
        - trait_ontology_id: Crop Ontology or other trait ontology term
        - value: Measured value (may be numeric or categorical)
        - unit: Unit of measurement
        - linked_entity_id: Gene, QTL, or accession this phenotype is linked to
        - study_id: Study or trial this observation came from
    """

    def __init__(
        self,
        identifier: str,
        source_database: str,
        organism: Organism = Organism.UNKNOWN,
        trait_name: Optional[str] = None,
        trait_ontology_id: Optional[str] = None,
        value: Optional[Any] = None,
        unit: Optional[str] = None,
        linked_entity_id: Optional[str] = None,
        attributes: Optional[Dict[str, Any]] = None,
        alternate_ids: Optional[Set[str]] = None,
        **kwargs,
    ):
        attrs = attributes or {}
        if trait_name:
            attrs["trait_name"] = trait_name
        if trait_ontology_id:
            attrs["trait_ontology_id"] = trait_ontology_id
        if value is not None:
            attrs["value"] = value
        if unit:
            attrs["unit"] = unit
        if linked_entity_id:
            attrs["linked_entity_id"] = linked_entity_id

        super().__init__(
            identifier=identifier,
            entity_type=EntityType.PHENOTYPE,
            source_database=source_database,
            organism=organism,
            attributes=attrs,
            alternate_ids=alternate_ids or set(),
        )


class EntityIndex:
    """
    An index of entities for efficient lookup and matching.

    Supports lookup by:
    - Primary identifier
    - Alternate identifiers
    - Entity hash (for PSI operations)
    - Source database
    - Entity type
    """

    def __init__(self):
        self._by_id: Dict[str, Entity] = {}
        self._by_hash: Dict[bytes, Entity] = {}
        self._by_database: Dict[str, List[Entity]] = {}
        self._by_type: Dict[EntityType, List[Entity]] = {}

    def add(self, entity: Entity) -> None:
        """Add an entity to the index."""
        # Index by primary ID
        self._by_id[entity.identifier] = entity

        # Index alternate IDs
        for alt_id in entity.alternate_ids:
            self._by_id[alt_id] = entity

        # Index by hash
        self._by_hash[entity.get_hash()] = entity

        # Index by database
        if entity.source_database not in self._by_database:
            self._by_database[entity.source_database] = []
        self._by_database[entity.source_database].append(entity)

        # Index by type
        if entity.entity_type not in self._by_type:
            self._by_type[entity.entity_type] = []
        self._by_type[entity.entity_type].append(entity)

    def get_by_id(self, identifier: str) -> Optional[Entity]:
        """Look up entity by identifier."""
        normalized = Entity.normalize_identifier(identifier)
        return self._by_id.get(normalized)

    def get_by_hash(self, hash_bytes: bytes) -> Optional[Entity]:
        """Look up entity by hash."""
        return self._by_hash.get(hash_bytes)

    def get_by_database(self, database: str) -> List[Entity]:
        """Get all entities from a database."""
        return self._by_database.get(database, [])

    def get_by_type(self, entity_type: EntityType) -> List[Entity]:
        """Get all entities of a type."""
        return self._by_type.get(entity_type, [])

    def get_all_hashes(self) -> Set[bytes]:
        """Get all entity hashes (for PSI)."""
        return set(self._by_hash.keys())

    def __len__(self) -> int:
        return len(self._by_hash)

    def __contains__(self, entity: Entity) -> bool:
        return entity.get_hash() in self._by_hash
