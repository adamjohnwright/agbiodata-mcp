"""
Ortholog lookup via Ensembl Compara (Ensembl Plants).

Used by the ``find_orthologs`` MCP tool and by federated expression analysis.
"""

import re
from collections import Counter
from typing import Any, Dict, List, Optional

SOURCE = "Ensembl Compara (Ensembl Plants)"

# Gene ID patterns whose species is unambiguous. Lets us skip a species
# lookup request, which can take 15s+ on Ensembl REST.
_SPECIES_PATTERNS = [
    (re.compile(r"^AT[1-5CM]G\d{5}", re.I), "arabidopsis_thaliana"),
    (re.compile(r"^Zm\d{5}[a-z]{1,2}\d", re.I), "zea_mays"),
    (re.compile(r"^TraesCS", re.I), "triticum_aestivum"),
    (re.compile(r"^(Os\d{2}g\d{7}|LOC_Os\d{2}g)", re.I), "oryza_sativa"),
    (re.compile(r"^Glyma[._]", re.I), "glycine_max"),
    (re.compile(r"^SORBI_", re.I), "sorghum_bicolor"),
    (re.compile(r"^HORVU", re.I), "hordeum_vulgare"),
    (re.compile(r"^Solyc\d{2}g", re.I), "solanum_lycopersicum"),
]

_COMMON_NAMES = {
    "arabidopsis": "arabidopsis_thaliana",
    "thale cress": "arabidopsis_thaliana",
    "maize": "zea_mays",
    "corn": "zea_mays",
    "rice": "oryza_sativa",
    "soybean": "glycine_max",
    "soy": "glycine_max",
    "wheat": "triticum_aestivum",
    "sorghum": "sorghum_bicolor",
    "barley": "hordeum_vulgare",
    "tomato": "solanum_lycopersicum",
    "potato": "solanum_tuberosum",
}

_TYPE_RANK = {"ortholog_one2one": 0, "ortholog_one2many": 1, "ortholog_many2many": 2}


_GLYMA_DOTTED = re.compile(r"^glyma\.(\d{2}g\d{6})$", re.I)


def normalize_gene_id(gene_id: str) -> str:
    """Convert common gene ID spellings to the form Ensembl Plants uses.

    Soybean: ``Glyma.06G202300`` (SoyBase/literature) -> ``GLYMA_06G202300``.
    """
    gene_id = gene_id.strip()
    match = _GLYMA_DOTTED.match(gene_id)
    if match:
        return f"GLYMA_{match.group(1).upper()}"
    return gene_id


def infer_species(gene_id: str) -> Optional[str]:
    """Return the Ensembl species name implied by a gene ID's prefix, if any."""
    for pattern, species in _SPECIES_PATTERNS:
        if pattern.match(gene_id.strip()):
            return species
    return None


def resolve_species_name(name: str) -> str:
    """Map a common or scientific name to an Ensembl species name."""
    key = name.strip().lower()
    return _COMMON_NAMES.get(key, key.replace(" ", "_"))


def _is_not_found(error: Exception) -> bool:
    from src.adapters.ensembl_client import EnsemblNotFoundError

    return isinstance(error, EnsemblNotFoundError) or "not found" in str(error).lower()


def find_orthologs(
    gene_id: str,
    species: Optional[str] = None,
    target_species: Optional[str] = None,
    limit: int = 20,
    client: Any = None,
) -> Dict[str, Any]:
    """
    Find orthologs of a gene in Ensembl Compara (plants).

    Args:
        gene_id: Ensembl Plants gene ID (e.g. AT1G65480, Zm00001eb001000);
            common spellings such as Glyma.06G202300 are normalised
        species: Source species; inferred from the ID when possible
        target_species: Restrict to one species (scientific or common name)
        limit: Maximum orthologs to return (best first)
        client: EnsemblPlantsClient (for tests); default shared client

    Returns:
        Dict with ``success``, ``found`` and, when found, ``orthologs``,
        ``total_orthologs``, ``species_counts``; ``normalized_id`` when the
        ID was rewritten.
    """
    normalized = normalize_gene_id(gene_id)
    result = _find_orthologs(gene_id, species, target_species, limit, client)
    if normalized != gene_id:
        result["normalized_id"] = normalized
    return result


def _find_orthologs(
    gene_id: str,
    species: Optional[str] = None,
    target_species: Optional[str] = None,
    limit: int = 20,
    client: Any = None,
) -> Dict[str, Any]:
    """Implementation of :func:`find_orthologs` (without ``normalized_id``)."""
    from src.adapters.ensembl_client import EnsemblError

    from .upstream import shared_ensembl_client

    client = client or shared_ensembl_client()
    gene_id = normalize_gene_id(gene_id)
    source_species = resolve_species_name(species) if species else infer_species(gene_id)
    target = resolve_species_name(target_species) if target_species else None

    try:
        homologies = client.get_homology(
            gene_id,
            species=source_species,
            target_species=target,
            homology_type="orthologues",
        )
    except EnsemblError as e:
        if _is_not_found(e):
            return {
                "success": True,
                "found": False,
                "query_gene": gene_id,
                "source": SOURCE,
                "message": (
                    f"Gene {gene_id} not found in Ensembl Plants. Use an Ensembl Plants "
                    "gene ID (e.g. AT1G65480, Zm00001eb001000, TraesCS5A02G391700, "
                    "Os01g0100100, Glyma.06G202300), or pass `species` if it is not inferred."
                ),
            }
        return {"success": False, "query_gene": gene_id, "source": SOURCE, "error": str(e)}

    if not homologies:
        where = f" in {target}" if target else ""
        return {
            "success": True,
            "found": False,
            "query_gene": gene_id,
            "source": SOURCE,
            "message": f"No orthologs of {gene_id}{where} found in Ensembl Compara (Ensembl Plants).",
        }

    ranked = sorted(
        homologies,
        key=lambda h: (_TYPE_RANK.get(h.type, 3), -(h.perc_id or 0.0)),
    )
    orthologs: List[Dict[str, Any]] = [
        {
            "gene_id": h.target_id,
            "species": h.target_species,
            "type": h.type,
            "percent_identity": h.perc_id,
        }
        for h in ranked[: max(limit, 0)]
    ]
    species_counts = dict(Counter(h.target_species for h in homologies).most_common())

    return {
        "success": True,
        "found": True,
        "query_gene": gene_id,
        "source_species": homologies[0].source_species or source_species,
        "source": SOURCE,
        "total_orthologs": len(homologies),
        "returned": len(orthologs),
        "species_counts": species_counts,
        "orthologs": orthologs,
    }
