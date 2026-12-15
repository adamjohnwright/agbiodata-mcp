"""
Cross-Database ID Mapping for AgBioData MPC.

Different AgBioData databases use different identifier schemes for the same
biological entities. For example, a maize gene might be known as:
- Zm00001eb001000 (MaizeGDB v5)
- GRMZM2G001000 (MaizeGDB v3 / Gramene)
- LOC100273531 (NCBI)
- Zea_mays_DREB1 (UniProt)

This module provides:
1. IDMapper: Maps between identifier schemes
2. CanonicalID: A normalized identifier that groups equivalent IDs
3. IDNormalizer: Rules for normalizing IDs within a scheme

The key insight is that for PSI to work across databases, we need entities
that represent the same biological entity to hash to the same value.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Set, Optional, Tuple, Any
from enum import Enum
import re
import hashlib


class IDScheme(Enum):
    """Known identifier schemes in AgBioData."""
    # Maize
    MAIZEGDB_V5 = "maizegdb_v5"      # Zm00001eb...
    MAIZEGDB_V3 = "maizegdb_v3"      # GRMZM2G...
    # Soybean
    SOYBASE = "soybase"              # Glyma.01G...
    # Wheat
    IWGSC = "iwgsc"                  # TraesCS1A02G...
    # Rice
    RAP_DB = "rap_db"                # Os01g...
    MSU = "msu"                      # LOC_Os01g...
    # General
    NCBI_GENE = "ncbi_gene"          # LOC...
    UNIPROT = "uniprot"              # P12345
    ENSEMBL = "ensembl"              # ENSBTAG...
    # Generic
    UNKNOWN = "unknown"


@dataclass
class CanonicalID:
    """
    A canonical identifier that groups equivalent IDs across databases.

    All equivalent IDs map to the same canonical ID, which is used for
    hashing in PSI operations.
    """
    canonical: str
    scheme: IDScheme
    organism: str
    equivalent_ids: Set[str] = field(default_factory=set)

    def get_hash(self) -> bytes:
        """Get hash for PSI operations using canonical ID."""
        hash_input = f"canonical:{self.canonical}".encode('utf-8')
        return hashlib.sha256(hash_input).digest()[:16]

    def add_equivalent(self, identifier: str) -> None:
        """Add an equivalent identifier."""
        self.equivalent_ids.add(identifier.upper())

    def matches(self, identifier: str) -> bool:
        """Check if an identifier matches this canonical ID."""
        normalized = identifier.upper()
        return (normalized == self.canonical or
                normalized in self.equivalent_ids)


class IDNormalizer:
    """
    Normalizes identifiers within a scheme.

    Handles version suffixes, case normalization, and scheme-specific patterns.
    """

    # Patterns for different ID schemes
    PATTERNS = {
        IDScheme.MAIZEGDB_V5: re.compile(r'^(ZM\d{5}[A-Z]{2}\d{6})(\.\d+)?$', re.I),
        IDScheme.MAIZEGDB_V3: re.compile(r'^(GRMZM\d[A-Z]\d{6})(\.\d+)?$', re.I),
        IDScheme.SOYBASE: re.compile(r'^(GLYMA\.\d{2}G\d{6})(\.\d+)?$', re.I),
        IDScheme.IWGSC: re.compile(r'^(TRAESCS\d[ABD]\d{2}G\d{6})(\.\d+)?$', re.I),
        IDScheme.ENSEMBL: re.compile(r'^(ENS[A-Z]{3}G\d{11})(\.\d+)?$', re.I),
    }

    @classmethod
    def detect_scheme(cls, identifier: str) -> IDScheme:
        """Detect the ID scheme from an identifier."""
        upper = identifier.upper()

        if upper.startswith('ZM') and len(upper) >= 14:
            return IDScheme.MAIZEGDB_V5
        elif upper.startswith('GRMZM'):
            return IDScheme.MAIZEGDB_V3
        elif upper.startswith('GLYMA'):
            return IDScheme.SOYBASE
        elif upper.startswith('TRAES'):
            return IDScheme.IWGSC
        elif upper.startswith('OS') and 'G' in upper:
            return IDScheme.RAP_DB
        elif upper.startswith('LOC_OS'):
            return IDScheme.MSU
        elif upper.startswith('LOC'):
            return IDScheme.NCBI_GENE
        elif upper.startswith('ENS') and 'G' in upper:
            return IDScheme.ENSEMBL

        return IDScheme.UNKNOWN

    @classmethod
    def normalize(cls, identifier: str) -> str:
        """
        Normalize an identifier.

        - Uppercase
        - Remove version suffixes (.1, .2, etc.)
        - Strip whitespace
        """
        normalized = identifier.strip().upper()

        # Remove version suffix
        normalized = re.sub(r'\.\d+$', '', normalized)

        return normalized


class IDMapper:
    """
    Maps identifiers across different databases and schemes.

    Supports loading mappings from external sources:
    - PANTHER (Protein ANalysis THrough Evolutionary Relationships)
    - Gramene Compara (plant comparative genomics)
    - Ensembl Compara (cross-species orthologs)
    - PLAZA (plant comparative genomics)
    - Custom mapping files

    Usage:
        mapper = IDMapper()

        # Load from PANTHER
        mapper.load_panther_orthologs("panther_orthologs.txt")

        # Load from Gramene
        mapper.load_gramene_homologs("gramene_homologs.tsv")

        # Or register manually
        mapper.register_equivalence(
            canonical="ZM00001EB001000",
            equivalents=["GRMZM2G001000", "LOC100273531"],
            organism="maize"
        )

        canonical = mapper.get_canonical("GRMZM2G001000")
    """

    def __init__(self, load_defaults: bool = True):
        # Map from any ID to its canonical form
        self._id_to_canonical: Dict[str, CanonicalID] = {}

        # All canonical IDs
        self._canonicals: Dict[str, CanonicalID] = {}

        # Track loaded sources
        self._loaded_sources: List[str] = []

        # Load default mappings if requested
        if load_defaults:
            self._load_known_mappings()

    def _load_known_mappings(self):
        """Load known cross-database ID mappings."""
        # Maize gene mappings (v5 to v3)
        maize_mappings = [
            # DREB/CBF transcription factors (drought response)
            ("ZM00001EB001000", ["GRMZM2G001000"], "maize"),
            ("ZM00001EB001010", ["GRMZM2G001010"], "maize"),
            ("ZM00001EB001020", ["GRMZM2G001020"], "maize"),
            # Starch biosynthesis
            ("ZM00001EB000030", ["GRMZM2G000030"], "maize"),
            ("ZM00001EB000050", ["GRMZM2G000050"], "maize"),
            # Anthocyanin pathway
            ("ZM00001EB000010", ["GRMZM2G000010"], "maize"),
            ("ZM00001EB000090", ["GRMZM2G000090"], "maize"),
        ]

        for canonical, equivalents, organism in maize_mappings:
            self.register_equivalence(canonical, equivalents, organism)

        # Cross-species ortholog mappings (simplified - real mappings from Gramene/PLAZA)
        # DREB1 orthologs across species
        dreb1_orthologs = [
            ("DREB1_ORTHOGROUP", [
                "ZM00001EB001000",   # Maize
                "GLYMA.01G000100",   # Soybean
                "TRAESCS1A02G000100", # Wheat A genome
                "OS01G0100100",       # Rice
            ], "multi"),
        ]

        for canonical, equivalents, organism in dreb1_orthologs:
            self.register_equivalence(canonical, equivalents, organism)

    def register_equivalence(
        self,
        canonical: str,
        equivalents: List[str],
        organism: str
    ) -> CanonicalID:
        """
        Register a set of equivalent identifiers.

        Args:
            canonical: The canonical/primary identifier
            equivalents: List of equivalent identifiers
            organism: Organism for this set of IDs

        Returns:
            The CanonicalID object
        """
        canonical_normalized = IDNormalizer.normalize(canonical)
        scheme = IDNormalizer.detect_scheme(canonical)

        # Create or get canonical ID
        if canonical_normalized in self._canonicals:
            canon = self._canonicals[canonical_normalized]
        else:
            canon = CanonicalID(
                canonical=canonical_normalized,
                scheme=scheme,
                organism=organism,
            )
            self._canonicals[canonical_normalized] = canon

        # Register the canonical ID itself
        self._id_to_canonical[canonical_normalized] = canon

        # Register all equivalents
        for equiv in equivalents:
            equiv_normalized = IDNormalizer.normalize(equiv)
            canon.add_equivalent(equiv_normalized)
            self._id_to_canonical[equiv_normalized] = canon

        return canon

    def get_canonical(self, identifier: str) -> Optional[CanonicalID]:
        """
        Get the canonical ID for an identifier.

        Returns None if no mapping is known.
        """
        normalized = IDNormalizer.normalize(identifier)
        return self._id_to_canonical.get(normalized)

    def are_equivalent(self, id1: str, id2: str) -> bool:
        """Check if two identifiers are equivalent."""
        norm1 = IDNormalizer.normalize(id1)
        norm2 = IDNormalizer.normalize(id2)

        if norm1 == norm2:
            return True

        canon1 = self._id_to_canonical.get(norm1)
        canon2 = self._id_to_canonical.get(norm2)

        if canon1 is None or canon2 is None:
            return False

        return canon1.canonical == canon2.canonical

    def get_all_equivalents(self, identifier: str) -> Set[str]:
        """Get all known equivalent IDs for an identifier."""
        canonical = self.get_canonical(identifier)
        if canonical:
            result = {canonical.canonical}
            result.update(canonical.equivalent_ids)
            return result
        return {IDNormalizer.normalize(identifier)}

    def get_orthologs(self, identifier: str) -> Set[str]:
        """
        Get orthologous gene IDs for an identifier.

        This returns genes from other species that are functionally related
        based on PANTHER/Gramene ortholog data.
        """
        canonical = self.get_canonical(identifier)
        if canonical:
            # Return all equivalent IDs except the query itself
            orthologs = set(canonical.equivalent_ids)
            orthologs.discard(identifier)
            orthologs.discard(canonical.canonical)
            return orthologs
        return set()

    def get_canonical_hash(self, identifier: str) -> bytes:
        """
        Get a hash for PSI that will match across equivalent IDs.

        If the identifier has a known canonical form, uses that for hashing.
        Otherwise, uses the normalized identifier.
        """
        canonical = self.get_canonical(identifier)
        if canonical:
            return canonical.get_hash()

        # No known mapping - hash the normalized ID
        normalized = IDNormalizer.normalize(identifier)
        hash_input = f"unknown:{normalized}".encode('utf-8')
        return hashlib.sha256(hash_input).digest()[:16]

    # ========== External Source Loaders ==========

    def load_panther_orthologs(self, filepath: str) -> int:
        """
        Load ortholog mappings from PANTHER database file.

        PANTHER format (RefGenomeOrthologs):
        Gene1<tab>Gene2<tab>Ortholog_Type<tab>PANTHER_Family<tab>...

        See: http://data.pantherdb.org/ftp/sequence_classifications/

        Args:
            filepath: Path to PANTHER orthologs file

        Returns:
            Number of ortholog groups loaded
        """
        import csv
        from pathlib import Path

        count = 0
        current_family = None
        family_genes: List[str] = []

        with open(filepath, 'r') as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if len(row) < 4:
                    continue

                gene1 = row[0]
                gene2 = row[1]
                family = row[3] if len(row) > 3 else None

                # Extract gene IDs from PANTHER format (e.g., "MAIZE|GRMZM2G001000")
                gene1_id = gene1.split('|')[-1] if '|' in gene1 else gene1
                gene2_id = gene2.split('|')[-1] if '|' in gene2 else gene2

                if family and family != current_family:
                    # Save previous family
                    if current_family and len(family_genes) >= 2:
                        self.register_equivalence(
                            canonical=f"PANTHER:{current_family}",
                            equivalents=family_genes,
                            organism="multi"
                        )
                        count += 1

                    # Start new family
                    current_family = family
                    family_genes = [gene1_id, gene2_id]
                else:
                    # Add to current family
                    if gene1_id not in family_genes:
                        family_genes.append(gene1_id)
                    if gene2_id not in family_genes:
                        family_genes.append(gene2_id)

            # Don't forget last family
            if current_family and len(family_genes) >= 2:
                self.register_equivalence(
                    canonical=f"PANTHER:{current_family}",
                    equivalents=family_genes,
                    organism="multi"
                )
                count += 1

        self._loaded_sources.append(f"PANTHER:{filepath}")
        return count

    def load_gramene_homologs(self, filepath: str) -> int:
        """
        Load homolog mappings from Gramene database.

        Gramene provides comparative genomics for plants including
        ortholog/paralog relationships from Ensembl Compara.

        Expected format (TSV):
        gene_stable_id<tab>homolog_gene_stable_id<tab>homology_type<tab>species

        See: https://www.gramene.org/

        Args:
            filepath: Path to Gramene homologs file

        Returns:
            Number of mappings loaded
        """
        import csv

        count = 0
        homolog_groups: Dict[str, Set[str]] = {}

        with open(filepath, 'r') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                gene1 = row.get('gene_stable_id', '')
                gene2 = row.get('homolog_gene_stable_id', '')
                homology_type = row.get('homology_type', '')

                if not gene1 or not gene2:
                    continue

                # Only use 1-to-1 orthologs for reliable mappings
                if 'ortholog_one2one' in homology_type:
                    # Create a group key from sorted IDs
                    group_key = tuple(sorted([gene1, gene2]))
                    if group_key not in homolog_groups:
                        homolog_groups[group_key] = set()
                    homolog_groups[group_key].add(gene1)
                    homolog_groups[group_key].add(gene2)

        # Register each group
        for group_key, genes in homolog_groups.items():
            if len(genes) >= 2:
                gene_list = list(genes)
                self.register_equivalence(
                    canonical=gene_list[0],
                    equivalents=gene_list[1:],
                    organism="multi"
                )
                count += 1

        self._loaded_sources.append(f"Gramene:{filepath}")
        return count

    def load_mapping_file(self, filepath: str, format: str = "tsv") -> int:
        """
        Load ID mappings from a generic file.

        Supported formats:
        - tsv: Tab-separated with columns [canonical, equivalent1, equivalent2, ...]
        - json: JSON with format {"canonical": [...equivalents...], ...}

        Args:
            filepath: Path to mapping file
            format: File format ("tsv" or "json")

        Returns:
            Number of mappings loaded
        """
        import json as json_module

        count = 0

        if format == "tsv":
            with open(filepath, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        canonical = parts[0]
                        equivalents = parts[1:]
                        self.register_equivalence(canonical, equivalents, "unknown")
                        count += 1

        elif format == "json":
            with open(filepath, 'r') as f:
                data = json_module.load(f)
                for canonical, equivalents in data.items():
                    if equivalents:
                        self.register_equivalence(canonical, equivalents, "unknown")
                        count += 1

        self._loaded_sources.append(f"file:{filepath}")
        return count

    def get_statistics(self) -> Dict[str, Any]:
        """Get statistics about loaded mappings."""
        return {
            "total_ids_mapped": len(self._id_to_canonical),
            "canonical_groups": len(self._canonicals),
            "loaded_sources": self._loaded_sources,
        }


# Global mapper instance
_global_mapper: Optional[IDMapper] = None


def get_id_mapper() -> IDMapper:
    """Get the global ID mapper instance."""
    global _global_mapper
    if _global_mapper is None:
        _global_mapper = IDMapper()
    return _global_mapper


def register_mapping(canonical: str, equivalents: List[str], organism: str) -> None:
    """Register an ID mapping in the global mapper."""
    get_id_mapper().register_equivalence(canonical, equivalents, organism)


def get_canonical_id(identifier: str) -> Optional[CanonicalID]:
    """Get canonical ID from global mapper."""
    return get_id_mapper().get_canonical(identifier)


def get_cross_database_hash(identifier: str) -> bytes:
    """Get a hash that will match across equivalent IDs in different databases."""
    return get_id_mapper().get_canonical_hash(identifier)
