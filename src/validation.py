"""
Input Validation for AgBioData MCP.

Provides validation and sanitization for:
- Gene identifiers
- Protein sequences
- Database names
- Query parameters

This prevents:
- Injection attacks
- Invalid data causing downstream errors
- Resource exhaustion from oversized inputs

Usage:
    from validation import (
        validate_gene_id,
        validate_sequence,
        validate_gene_ids,
        ValidationError,
    )

    # Validate a single gene ID
    gene_id = validate_gene_id("AT1G01010")

    # Validate a protein sequence
    sequence = validate_sequence("MKTAYIAKQRQISFVKSH...")

    # Validate a list of gene IDs
    gene_ids = validate_gene_ids(["AT1G01010", "AT1G01020"], max_count=100)
"""

import logging
import re
from dataclasses import dataclass
from typing import Any, List, Optional, Set

logger = logging.getLogger(__name__)


class ValidationError(Exception):
    """Raised when input validation fails."""

    def __init__(self, message: str, field: Optional[str] = None, value: Any = None):
        self.message = message
        self.field = field
        self.value = value
        super().__init__(message)

    def __str__(self):
        if self.field:
            return f"Validation error for '{self.field}': {self.message}"
        return f"Validation error: {self.message}"


# ============================================================================
# Gene ID Validation
# ============================================================================

# Patterns for common gene ID formats
GENE_ID_PATTERNS = {
    # Arabidopsis: AT1G01010, AT2G12345
    "arabidopsis": re.compile(r"^AT[1-5MC]G\d{5}$", re.IGNORECASE),
    # Maize: Zm00001eb000010, Zm00001d000001
    "maize": re.compile(r"^Zm\d{5}[a-z]{1,2}\d{6}$", re.IGNORECASE),
    # Soybean: Glyma.01G000100, glyma.Wm82.gnm4.ann1.Glyma.01G000100
    "soybean": re.compile(r"^(glyma\.)?[\w\.]+$", re.IGNORECASE),
    # Rice: Os01g0100100, LOC_Os01g01010
    "rice": re.compile(r"^(Os\d{2}g\d{7}|LOC_Os\d{2}g\d{5})$", re.IGNORECASE),
    # Ensembl: ENSG00000000001, AT1G01010
    "ensembl": re.compile(r"^(ENS[A-Z]{0,4}[GPT]\d{11}|AT[1-5MC]G\d{5})$", re.IGNORECASE),
    # UniProt: P12345, A0A0R0HW51
    "uniprot": re.compile(r"^[A-Z][A-Z0-9]{5,9}$", re.IGNORECASE),
    # NCBI Gene ID: numeric
    "ncbi": re.compile(r"^\d{1,12}$"),
    # Generic: alphanumeric with underscores, dots, hyphens
    "generic": re.compile(r"^[\w\.\-:]{1,100}$"),
}

# Characters that should never appear in gene IDs (potential injection)
DANGEROUS_CHARS = re.compile(r'[<>"\';`\$\{\}\[\]\(\)\\]')


def validate_gene_id(
    gene_id: str,
    field_name: str = "gene_id",
    allow_empty: bool = False,
    max_length: int = 200,
) -> str:
    """
    Validate and sanitize a gene identifier.

    Args:
        gene_id: The gene ID to validate
        field_name: Name of the field (for error messages)
        allow_empty: Whether to allow empty strings
        max_length: Maximum allowed length

    Returns:
        Sanitized gene ID

    Raises:
        ValidationError: If validation fails
    """
    # Type check
    if not isinstance(gene_id, str):
        raise ValidationError(
            f"Expected string, got {type(gene_id).__name__}",
            field=field_name,
            value=gene_id,
        )

    # Strip whitespace
    gene_id = gene_id.strip()

    # Empty check
    if not gene_id:
        if allow_empty:
            return ""
        raise ValidationError("Gene ID cannot be empty", field=field_name)

    # Length check
    if len(gene_id) > max_length:
        raise ValidationError(
            f"Gene ID exceeds maximum length of {max_length}",
            field=field_name,
            value=gene_id[:50] + "...",
        )

    # Check for dangerous characters
    if DANGEROUS_CHARS.search(gene_id):
        raise ValidationError(
            "Gene ID contains invalid characters",
            field=field_name,
            value=gene_id,
        )

    # Must match at least the generic pattern
    if not GENE_ID_PATTERNS["generic"].match(gene_id):
        raise ValidationError(
            "Gene ID contains invalid characters or format",
            field=field_name,
            value=gene_id,
        )

    return gene_id


def validate_gene_ids(
    gene_ids: List[str],
    field_name: str = "gene_ids",
    max_count: int = 1000,
    deduplicate: bool = True,
) -> List[str]:
    """
    Validate a list of gene identifiers.

    Args:
        gene_ids: List of gene IDs to validate
        field_name: Name of the field (for error messages)
        max_count: Maximum number of gene IDs allowed
        deduplicate: Whether to remove duplicates

    Returns:
        List of validated gene IDs

    Raises:
        ValidationError: If validation fails
    """
    if not isinstance(gene_ids, (list, tuple, set)):
        raise ValidationError(
            f"Expected list, got {type(gene_ids).__name__}",
            field=field_name,
        )

    if len(gene_ids) == 0:
        raise ValidationError("Gene ID list cannot be empty", field=field_name)

    if len(gene_ids) > max_count:
        raise ValidationError(
            f"Too many gene IDs ({len(gene_ids)}), maximum is {max_count}",
            field=field_name,
        )

    validated = []
    seen: Set[str] = set()

    for i, gene_id in enumerate(gene_ids):
        try:
            valid_id = validate_gene_id(gene_id, field_name=f"{field_name}[{i}]")

            if deduplicate:
                if valid_id.lower() not in seen:
                    seen.add(valid_id.lower())
                    validated.append(valid_id)
            else:
                validated.append(valid_id)

        except ValidationError as e:
            # Re-raise with context
            raise ValidationError(
                f"Invalid gene ID at position {i}: {e.message}",
                field=field_name,
                value=gene_id,
            )

    return validated


# ============================================================================
# Sequence Validation
# ============================================================================

# Valid amino acid characters (including ambiguity codes)
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWYBZXJUO*-")

# Valid nucleotide characters (including ambiguity codes)
NUCLEOTIDES = set("ACGTUNRYSWKMBDHV-")


def validate_sequence(
    sequence: str,
    field_name: str = "sequence",
    sequence_type: str = "auto",  # "protein", "nucleotide", or "auto"
    max_length: int = 100000,
    min_length: int = 1,
) -> str:
    """
    Validate and sanitize a biological sequence.

    Args:
        sequence: The sequence to validate
        field_name: Name of the field (for error messages)
        sequence_type: Type of sequence ("protein", "nucleotide", or "auto")
        max_length: Maximum allowed length
        min_length: Minimum required length

    Returns:
        Sanitized sequence (uppercase, no whitespace)

    Raises:
        ValidationError: If validation fails
    """
    if not isinstance(sequence, str):
        raise ValidationError(
            f"Expected string, got {type(sequence).__name__}",
            field=field_name,
        )

    # Remove whitespace and convert to uppercase
    sequence = "".join(sequence.split()).upper()

    # Length checks
    if len(sequence) < min_length:
        raise ValidationError(
            f"Sequence too short (minimum {min_length} characters)",
            field=field_name,
        )

    if len(sequence) > max_length:
        raise ValidationError(
            f"Sequence too long ({len(sequence)} characters, maximum {max_length})",
            field=field_name,
        )

    # Determine sequence type if auto
    if sequence_type == "auto":
        # If >80% of characters are nucleotides, treat as nucleotide
        nuc_chars = sum(1 for c in sequence if c in NUCLEOTIDES)
        if nuc_chars / len(sequence) > 0.8:
            sequence_type = "nucleotide"
        else:
            sequence_type = "protein"

    # Validate characters
    if sequence_type == "protein":
        valid_chars = AMINO_ACIDS
        type_name = "amino acid"
    else:
        valid_chars = NUCLEOTIDES
        type_name = "nucleotide"

    invalid_chars = set(sequence) - valid_chars
    if invalid_chars:
        raise ValidationError(
            f"Sequence contains invalid {type_name} characters: {', '.join(sorted(invalid_chars)[:5])}",
            field=field_name,
        )

    return sequence


# ============================================================================
# Database Name Validation
# ============================================================================

# Allowed database names
ALLOWED_DATABASES = {
    "ensembl",
    "ensembl_plants",
    "gramene",
    "uniprot",
    "swissprot",
    "trembl",
    "ncbi",
    "ncbi_gene",
    "genbank",
    "soybase",
    "glycinemine",
    "maizegdb",
    "maizemine",
    "tair",
    "phytozome",
    "plantgdb",
}


def validate_database_name(
    database: str,
    field_name: str = "database",
    allowed: Optional[Set[str]] = None,
) -> str:
    """
    Validate a database name.

    Args:
        database: Database name to validate
        field_name: Name of the field (for error messages)
        allowed: Set of allowed database names (uses default if None)

    Returns:
        Normalized database name (lowercase)

    Raises:
        ValidationError: If validation fails
    """
    if not isinstance(database, str):
        raise ValidationError(
            f"Expected string, got {type(database).__name__}",
            field=field_name,
        )

    # Normalize
    database = database.strip().lower().replace(" ", "_").replace("-", "_")

    if not database:
        raise ValidationError("Database name cannot be empty", field=field_name)

    # Check for dangerous characters
    if DANGEROUS_CHARS.search(database):
        raise ValidationError(
            "Database name contains invalid characters",
            field=field_name,
            value=database,
        )

    # Check if allowed
    allowed = allowed or ALLOWED_DATABASES
    if database not in allowed:
        raise ValidationError(
            f"Unknown database '{database}'. Allowed: {', '.join(sorted(allowed))}",
            field=field_name,
            value=database,
        )

    return database


# ============================================================================
# Query Parameter Validation
# ============================================================================


def validate_positive_int(
    value: Any,
    field_name: str,
    min_value: int = 1,
    max_value: int = 10000,
    default: Optional[int] = None,
) -> int:
    """
    Validate a positive integer parameter.

    Args:
        value: Value to validate
        field_name: Name of the field
        min_value: Minimum allowed value
        max_value: Maximum allowed value
        default: Default value if None is provided

    Returns:
        Validated integer

    Raises:
        ValidationError: If validation fails
    """
    if value is None:
        if default is not None:
            return default
        raise ValidationError(f"{field_name} is required", field=field_name)

    try:
        int_value = int(value)
    except (TypeError, ValueError):
        raise ValidationError(
            f"Expected integer, got {type(value).__name__}",
            field=field_name,
            value=value,
        )

    if int_value < min_value:
        raise ValidationError(
            f"Value must be at least {min_value}",
            field=field_name,
            value=int_value,
        )

    if int_value > max_value:
        raise ValidationError(
            f"Value must be at most {max_value}",
            field=field_name,
            value=int_value,
        )

    return int_value


def validate_float_range(
    value: Any,
    field_name: str,
    min_value: float = 0.0,
    max_value: float = 1.0,
    default: Optional[float] = None,
) -> float:
    """
    Validate a float within a range.

    Args:
        value: Value to validate
        field_name: Name of the field
        min_value: Minimum allowed value
        max_value: Maximum allowed value
        default: Default value if None is provided

    Returns:
        Validated float

    Raises:
        ValidationError: If validation fails
    """
    if value is None:
        if default is not None:
            return default
        raise ValidationError(f"{field_name} is required", field=field_name)

    try:
        float_value = float(value)
    except (TypeError, ValueError):
        raise ValidationError(
            f"Expected number, got {type(value).__name__}",
            field=field_name,
            value=value,
        )

    if float_value < min_value or float_value > max_value:
        raise ValidationError(
            f"Value must be between {min_value} and {max_value}",
            field=field_name,
            value=float_value,
        )

    return float_value


def validate_evalue(
    evalue: Any,
    field_name: str = "evalue",
    default: float = 1e-5,
) -> float:
    """
    Validate a BLAST e-value threshold.

    Args:
        evalue: E-value to validate
        field_name: Name of the field
        default: Default value if None

    Returns:
        Validated e-value

    Raises:
        ValidationError: If validation fails
    """
    if evalue is None:
        return default

    try:
        float_value = float(evalue)
    except (TypeError, ValueError):
        raise ValidationError(
            f"Expected number, got {type(evalue).__name__}",
            field=field_name,
            value=evalue,
        )

    if float_value <= 0:
        raise ValidationError(
            "E-value must be positive",
            field=field_name,
            value=float_value,
        )

    if float_value > 1000:
        raise ValidationError(
            "E-value is unusually high (>1000), did you mean a smaller value?",
            field=field_name,
            value=float_value,
        )

    return float_value


# ============================================================================
# Convenience Functions
# ============================================================================


@dataclass
class ValidationResult:
    """Result of batch validation."""

    valid: bool
    errors: List[str]
    warnings: List[str]
    sanitized_data: dict


def validate_enrichment_request(
    gene_ids: List[str],
    database: Optional[str] = None,
    p_value_threshold: float = 0.05,
    min_gene_count: int = 2,
) -> ValidationResult:
    """
    Validate a complete enrichment analysis request.

    Args:
        gene_ids: List of gene IDs
        database: Database name (optional)
        p_value_threshold: P-value threshold
        min_gene_count: Minimum genes per term

    Returns:
        ValidationResult with sanitized data or errors
    """
    errors = []
    warnings = []
    sanitized = {}

    # Validate gene IDs
    try:
        sanitized["gene_ids"] = validate_gene_ids(gene_ids, max_count=1000)
        if len(sanitized["gene_ids"]) < len(gene_ids):
            warnings.append(
                f"Removed {len(gene_ids) - len(sanitized['gene_ids'])} duplicate gene IDs"
            )
    except ValidationError as e:
        errors.append(str(e))

    # Validate database if provided
    if database:
        try:
            sanitized["database"] = validate_database_name(database)
        except ValidationError as e:
            errors.append(str(e))

    # Validate p-value
    try:
        sanitized["p_value_threshold"] = validate_float_range(
            p_value_threshold,
            "p_value_threshold",
            min_value=0.0,
            max_value=1.0,
            default=0.05,
        )
    except ValidationError as e:
        errors.append(str(e))

    # Validate min gene count
    try:
        sanitized["min_gene_count"] = validate_positive_int(
            min_gene_count,
            "min_gene_count",
            min_value=1,
            max_value=100,
            default=2,
        )
    except ValidationError as e:
        errors.append(str(e))

    return ValidationResult(
        valid=len(errors) == 0,
        errors=errors,
        warnings=warnings,
        sanitized_data=sanitized,
    )


def validate_blast_request(
    sequence: str,
    program: str = "blastp",
    database: Optional[str] = None,
    evalue: float = 1e-5,
    max_hits: int = 50,
) -> ValidationResult:
    """
    Validate a complete BLAST search request.

    Args:
        sequence: Query sequence
        program: BLAST program
        database: Target database
        evalue: E-value threshold
        max_hits: Maximum hits to return

    Returns:
        ValidationResult with sanitized data or errors
    """
    errors = []
    warnings = []
    sanitized = {}

    # Validate sequence
    try:
        # Determine sequence type from program
        if program in ("blastn", "tblastx"):
            seq_type = "nucleotide"
        elif program in ("blastp", "blastx", "tblastn"):
            seq_type = "protein"
        else:
            seq_type = "auto"

        sanitized["sequence"] = validate_sequence(
            sequence,
            sequence_type=seq_type,
            max_length=100000,
        )
    except ValidationError as e:
        errors.append(str(e))

    # Validate program
    allowed_programs = {"blastn", "blastp", "blastx", "tblastn", "tblastx"}
    if program.lower() not in allowed_programs:
        errors.append(f"Invalid BLAST program '{program}'. Allowed: {', '.join(allowed_programs)}")
    else:
        sanitized["program"] = program.lower()

    # Validate database if provided
    if database:
        try:
            sanitized["database"] = validate_database_name(database)
        except ValidationError as e:
            errors.append(str(e))

    # Validate e-value
    try:
        sanitized["evalue"] = validate_evalue(evalue)
    except ValidationError as e:
        errors.append(str(e))

    # Validate max hits
    try:
        sanitized["max_hits"] = validate_positive_int(
            max_hits,
            "max_hits",
            min_value=1,
            max_value=500,
            default=50,
        )
    except ValidationError as e:
        errors.append(str(e))

    return ValidationResult(
        valid=len(errors) == 0,
        errors=errors,
        warnings=warnings,
        sanitized_data=sanitized,
    )


# Example usage
if __name__ == "__main__":
    # Test gene ID validation
    print("Testing gene ID validation...")

    valid_ids = ["AT1G01010", "Zm00001eb000010", "Glyma.01G000100"]
    for gid in valid_ids:
        try:
            result = validate_gene_id(gid)
            print(f"  Valid: {gid} -> {result}")
        except ValidationError as e:
            print(f"  Invalid: {gid} -> {e}")

    # Test sequence validation
    print("\nTesting sequence validation...")
    sequences = [
        ("MKTAYIAKQRQISFVKSHFSRQ", "protein"),
        ("ATGCGATCGATCGATCGATCG", "nucleotide"),
        ("INVALID123!@#", "auto"),
    ]
    for seq, expected_type in sequences:
        try:
            result = validate_sequence(seq)
            print(f"  Valid ({expected_type}): {seq[:20]}... ({len(seq)} chars)")
        except ValidationError as e:
            print(f"  Invalid: {seq[:20]}... -> {e}")

    # Test request validation
    print("\nTesting enrichment request validation...")
    result = validate_enrichment_request(
        gene_ids=["AT1G01010", "AT1G01020", "AT1G01010"],  # Duplicate
        database="ensembl",
        p_value_threshold=0.05,
    )
    print(f"  Valid: {result.valid}")
    print(f"  Warnings: {result.warnings}")
    print(f"  Sanitized: {result.sanitized_data}")
