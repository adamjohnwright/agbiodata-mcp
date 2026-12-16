"""
Federated search: one query fanned out to every relevant source, concurrently.

Used by the ``federated_search`` MCP tool.
"""

import re
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from typing import Any

from .orthologs import infer_species, normalize_gene_id

LIMIT = 5

# Ensembl species -> GRIN genus/species and EVA species name.
CROPS: dict[str, dict[str, str]] = {
    "glycine_max": {"genus": "Glycine", "species": "max", "eva": "soybean"},
    "zea_mays": {"genus": "Zea", "species": "mays", "eva": "maize"},
    "triticum_aestivum": {"genus": "Triticum", "species": "aestivum", "eva": "wheat"},
    "oryza_sativa": {"genus": "Oryza", "species": "sativa", "eva": "rice"},
    "sorghum_bicolor": {"genus": "Sorghum", "species": "bicolor", "eva": "sorghum"},
    "hordeum_vulgare": {"genus": "Hordeum", "species": "vulgare", "eva": "barley"},
    "solanum_lycopersicum": {"genus": "Solanum", "species": "lycopersicum", "eva": "tomato"},
    "solanum_tuberosum": {"genus": "Solanum", "species": "tuberosum", "eva": "potato"},
    "arabidopsis_thaliana": {"genus": "Arabidopsis", "species": "thaliana", "eva": "arabidopsis"},
}

_CROP_WORDS = {
    "glycine_max": ["soybeans", "soybean", "soy", "glycine max", "glycine"],
    "zea_mays": ["maize", "corn", "zea mays", "zea"],
    "triticum_aestivum": ["wheat", "triticum aestivum", "triticum"],
    "oryza_sativa": ["rice", "oryza sativa", "oryza"],
    "sorghum_bicolor": ["sorghum bicolor", "sorghum"],
    "hordeum_vulgare": ["barley", "hordeum vulgare", "hordeum"],
    "solanum_lycopersicum": ["tomatoes", "tomato", "solanum lycopersicum"],
    "solanum_tuberosum": ["potatoes", "potato", "solanum tuberosum"],
    "arabidopsis_thaliana": ["arabidopsis thaliana", "arabidopsis"],
}

_CROP_PATTERNS = [
    (species, re.compile(r"\b(" + "|".join(re.escape(w) for w in words) + r")\b", re.I))
    for species, words in _CROP_WORDS.items()
]


def detect_crop(query: str) -> tuple[dict[str, str] | None, str]:
    """Find a crop named in the query (whole words only).

    Returns ``(crop, remaining_text)`` where ``crop`` has keys ``ensembl``,
    ``genus``, ``species``, ``eva`` (or is None), and ``remaining_text`` is the
    query with the crop words removed.
    """
    for species, pattern in _CROP_PATTERNS:
        if pattern.search(query):
            remaining = " ".join(pattern.sub(" ", query).split())
            return {"ensembl": species, **CROPS[species]}, remaining
    return None, query.strip()


def _crop_for_species(species: str | None) -> dict[str, str] | None:
    if species in CROPS:
        return {"ensembl": species, **CROPS[species]}
    return None


Jobs = dict[tuple[str, ...], Callable[[], dict[str, Any]]]
Notes = dict[tuple[str, ...], dict[str, str]]


def _plan(app: Any, query: str) -> tuple[str | None, dict[str, str] | None, Jobs, Notes]:
    """Decide which searches to run for a query: (gene_id, crop, jobs, notes)."""
    species = infer_species(normalize_gene_id(query)) if len(query.split()) == 1 else None
    gene_id = query if species else None
    if gene_id:
        crop, text = _crop_for_species(species), ""
    else:
        crop, text = detect_crop(query)

    jobs: Jobs = {}
    notes: Notes = {}
    if gene_id:
        jobs[("orthologs",)] = lambda: app.find_orthologs(gene_id, limit=10)
        jobs[("databases", "ensembl")] = lambda: app.lookup_gene(gene_id)
    elif text:
        organism = crop["ensembl"] if crop else None
        jobs[("databases", "genes")] = lambda: app.search_genes(
            text, organism=organism, limit=LIMIT
        )
    else:
        notes[("databases", "genes")] = {"note": "Add a gene name or keyword to search genes"}

    if crop:
        jobs[("databases", "grin")] = lambda: app.search_germplasm(
            crop["genus"], crop["species"], limit=LIMIT
        )
        jobs[("databases", "eva")] = lambda: app.search_variant_studies(crop["eva"], limit=LIMIT)
    else:
        notes[("databases", "grin")] = {"note": "Include a crop name to search germplasm"}
        notes[("databases", "eva")] = {"note": "Include a crop name to search variant studies"}
    return gene_id, crop, jobs, notes


def _run_all(jobs: Jobs) -> dict[tuple[str, ...], dict[str, Any]]:
    """Run the jobs concurrently; a job that raises becomes a structured error."""

    def run(job: Callable[[], dict[str, Any]]) -> dict[str, Any]:
        try:
            return job()
        except Exception as e:
            return {"success": False, "error": str(e)}

    with ThreadPoolExecutor(max_workers=max(len(jobs), 1)) as pool:
        futures = {key: pool.submit(run, job) for key, job in jobs.items()}
        return {key: future.result() for key, future in futures.items()}


def _report_sources(
    results: dict[str, Any], outputs: dict[tuple[str, ...], dict[str, Any]]
) -> None:
    """Constitution IV: say which sources answered, which failed, and which are
    known to be unavailable (e.g. germplasm search) rather than failing."""
    unavailable = [k[-1] for k, v in outputs.items() if v.get("available") is False]
    failed = [
        k[-1]
        for k, v in outputs.items()
        if not v.get("success", False) and v.get("available") is not False
    ]
    results["sources_queried"] = [key[-1] for key in outputs]
    results["sources_failed"] = failed
    results["sources_unavailable"] = unavailable
    answered = len(outputs) - len(failed) - len(unavailable)
    if outputs and answered == 0:
        results["success"] = False
        results["error"] = "No source returned results; see sources_failed."


def federated_search(app: Any, query: str) -> dict[str, Any]:
    """Run gene, ortholog, germplasm and variant searches for one query, concurrently.

    ``app`` provides the tool methods (an ``AgBioDataMCP``).
    """
    query = " ".join((query or "").split())
    if not query:
        return {"success": False, "error": "query is empty"}
    gene_id, crop, jobs, notes = _plan(app, query)

    results: dict[str, Any] = {
        "success": True,
        "query": query,
        "detected": {"gene_id": gene_id, "crop": crop["ensembl"] if crop else None},
        "databases": {},
    }
    outputs = _run_all(jobs)
    for key, value in {**notes, **outputs}.items():
        target = results
        for part in key[:-1]:
            target = target[part]
        target[key[-1]] = value
    _report_sources(results, outputs)
    return results
