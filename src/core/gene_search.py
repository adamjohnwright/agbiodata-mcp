"""
Gene search over Ensembl Plants genes (EBI Search) and plant genome listing
(Ensembl REST).

Used by the ``search_genes`` and ``list_organisms`` MCP tools.
"""

import re
import time
from typing import Any, Dict, List, Optional

import requests

from .orthologs import resolve_species_name

EBI_SEARCH_URL = "https://www.ebi.ac.uk/ebisearch/ws/rest/ensemblGenomes_gene"
SOURCE = "EBI Search (Ensembl Plants genes)"
TIMEOUT = 20
MAX_LIMIT = 100

_SPECIAL = re.compile(r"[:()\[\]{}^~*?\\/!]")
_SOURCE_SUFFIX = re.compile(r"\s*\[Source:[^\]]*\]\s*$")
_ABBREV = re.compile(r"^([a-z])\.\s*([a-z]+)$")

_species_cache: Optional[List[Dict[str, Any]]] = None
_species_failed_at: float = 0.0
SPECIES_RETRY_AFTER = 60.0  # seconds before retrying a failed species-list fetch


def plant_species() -> List[Dict[str, Any]]:
    """All Ensembl Plants genomes (cached per process).

    A failed fetch is remembered for SPECIES_RETRY_AFTER seconds so an outage
    doesn't turn every call into another large ``info/species`` request.
    """
    global _species_cache, _species_failed_at
    if _species_cache is None:
        if time.monotonic() - _species_failed_at < SPECIES_RETRY_AFTER and _species_failed_at:
            raise RuntimeError("Ensembl species list unavailable (recent fetch failed)")
        from .upstream import shared_ensembl_client

        try:
            _species_cache = shared_ensembl_client().get_species_list("EnsemblPlants")
        except Exception:
            _species_failed_at = time.monotonic()
            raise
    return _species_cache


def resolve_organism(name: str) -> Optional[str]:
    """Resolve a common/scientific/Ensembl/abbreviated name to an Ensembl species name."""
    species = plant_species()
    names = {s["name"] for s in species}
    key = name.strip().lower()

    match = _ABBREV.match(key)
    if match:
        initial, epithet = match.groups()
        candidates = sorted(
            n for n in names if n.startswith(initial) and n.split("_")[1:2] == [epithet]
        )
        # Prefer the reference genome (no strain/cultivar suffix).
        exact = [n for n in candidates if n.count("_") == 1]
        return (exact or candidates or [None])[0]

    resolved = resolve_species_name(key)
    if resolved in names:
        return resolved
    for s in species:
        if key in {
            (s.get("display_name") or "").lower(),
            *(a.lower() for a in s.get("aliases") or []),
        }:
            return s["name"]
    return None


def _sanitise(query: str) -> str:
    cleaned = _SPECIAL.sub(" ", query)
    if cleaned.count('"') % 2:  # an unbalanced quote makes EBI Search return 400
        cleaned = cleaned.replace('"', " ")
    return " ".join(cleaned.split())


def _first(fields: Dict[str, Any], key: str) -> Optional[str]:
    values = fields.get(key) or []
    return values[0] if values else None


def search_genes(
    query: str,
    organism: Optional[str] = None,
    limit: int = 10,
    session: Any = None,
) -> Dict[str, Any]:
    """Search Ensembl Plants genes by symbol, name or keyword."""
    terms = _sanitise(query)
    if not terms.strip('"'):
        return {"success": False, "error": "Query is empty after removing special characters."}

    if organism:
        try:
            species = resolve_organism(organism)
        except Exception as e:  # the species list comes from Ensembl REST
            return {
                "success": False,
                "source": SOURCE,
                "error": f"Could not resolve organism (Ensembl species list unavailable): {e}",
            }
        if species is None:
            return {
                "success": False,
                "error": (
                    f"Unknown organism '{organism}'. Use a common name (e.g. 'soybean'), "
                    "scientific name ('Glycine max') or see list_organisms."
                ),
            }
        scope = f"system_name:{species}"
    else:
        species = None
        scope = "genomic_unit:plants"

    params = {
        "query": f"({terms}) AND {scope}",
        "format": "json",
        "size": max(1, min(int(limit), MAX_LIMIT)),
        "fields": "name,description,species,system_name",
    }
    from .upstream import PoliteFetcher, UpstreamBusy, ebi_search_fetcher

    fetcher = (
        PoliteFetcher(session, cache_ttl=0, rate=1000, timeout=TIMEOUT)
        if session is not None
        else ebi_search_fetcher()
    )
    try:
        payload = fetcher.get_json(EBI_SEARCH_URL, params)
    except UpstreamBusy as e:
        return {"success": False, "source": SOURCE, "error": f"EBI Search is busy: {e}"}
    except (requests.RequestException, ValueError) as e:
        return {"success": False, "source": SOURCE, "error": f"EBI Search request failed: {e}"}

    genes = []
    for item in payload.get("entries", []):
        fields = item.get("fields", {})
        description = _first(fields, "description")
        if description:
            description = _SOURCE_SUFFIX.sub("", description) or None
        genes.append(
            {
                "id": item.get("id"),
                "symbol": _first(fields, "name"),
                "description": description,
                "species": _first(fields, "species"),
                "ensembl_species": _first(fields, "system_name"),
            }
        )

    result: Dict[str, Any] = {
        "success": True,
        "source": SOURCE,
        "query": query,
        "organism": species or "all plants",
        "total_hits": payload.get("hitCount", len(genes)),
        "count": len(genes),
        "genes": genes,
    }
    if not genes:
        result["message"] = (
            f"No genes matched '{query}' in {species or 'Ensembl Plants'}. "
            "Try a gene symbol (e.g. DREB1), a broader keyword, or no organism filter."
        )
    return result


def list_organisms(filter: Optional[str] = None) -> Dict[str, Any]:
    """List Ensembl Plants genomes, optionally filtered by a substring."""
    try:
        species = plant_species()
    except Exception as e:
        return {"success": False, "error": f"Could not fetch Ensembl Plants species: {e}"}

    needle = (filter or "").strip().lower()
    organisms = [
        {
            "name": s["name"],
            "display_name": s.get("display_name"),
            "common_name": s.get("common_name"),
            "taxon_id": s.get("taxon_id"),
            "assembly": s.get("assembly"),
        }
        for s in species
        if not needle
        or needle
        in " ".join(str(s.get(k) or "") for k in ("name", "display_name", "common_name")).lower()
    ]
    return {
        "success": True,
        "source": "Ensembl Plants",
        "count": len(organisms),
        "organisms": sorted(organisms, key=lambda o: o["name"]),
    }
