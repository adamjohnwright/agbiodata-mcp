"""
Protein function for a plant gene from UniProtKB (spec 012).

One request per call to the public UniProt REST API. Only entries that UniProt
itself links to the gene ID are returned: full-text search also finds entries
that merely mention the ID, and those are dropped (constitution I).
"""

from typing import Any, Dict, List, Optional

import requests

SOURCE = "UniProtKB"
SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
ENTRY_URL = "https://www.uniprot.org/uniprotkb/{}/entry"
SEARCH_SIZE = 25  # room to drop unverified hits without a second request
MAX_LIMIT = 20
FIELDS = ",".join(
    [
        "accession",
        "id",
        "reviewed",
        "protein_name",
        "gene_names",
        "organism_name",
        "organism_id",
        "cc_function",
        "go",
        "keyword",
        "xref_ensemblplants",
        "xref_gramene",
        "annotation_score",
        "length",
    ]
)
_GO_ASPECTS = {"F": "molecular_function", "P": "biological_process", "C": "cellular_component"}
_GENE_XREF_DBS = {"EnsemblPlants", "Gramene"}


def _values(items: Optional[List[Dict[str, Any]]]) -> List[str]:
    return [i["value"] for i in items or [] if isinstance(i, dict) and i.get("value")]


def _gene_ids(entry: Dict[str, Any]) -> List[str]:
    """Every gene identifier UniProt records for the entry."""
    ids: List[str] = []
    for gene in entry.get("genes") or []:
        if gene.get("geneName", {}).get("value"):
            ids.append(gene["geneName"]["value"])
        for key in ("synonyms", "orderedLocusNames", "orfNames"):
            ids.extend(_values(gene.get(key)))
    for xref in entry.get("uniProtKBCrossReferences") or []:
        if xref.get("database") in _GENE_XREF_DBS:
            ids.extend(
                p["value"]
                for p in xref.get("properties") or []
                if p.get("key") == "GeneId" and p.get("value")
            )
    return ids


def _protein_name(entry: Dict[str, Any]) -> Optional[str]:
    desc = entry.get("proteinDescription") or {}
    name = desc.get("recommendedName") or next(iter(desc.get("submissionNames") or []), {})
    return (name.get("fullName") or {}).get("value")


def _shape(entry: Dict[str, Any]) -> Dict[str, Any]:
    accession = entry.get("primaryAccession")
    go: Dict[str, List[Dict[str, str]]] = {aspect: [] for aspect in _GO_ASPECTS.values()}
    for xref in entry.get("uniProtKBCrossReferences") or []:
        if xref.get("database") != "GO":
            continue
        props = {p.get("key"): p.get("value") for p in xref.get("properties") or []}
        aspect, _, term = (props.get("GoTerm") or "").partition(":")
        if aspect in _GO_ASPECTS and term:
            go[_GO_ASPECTS[aspect]].append(
                {"id": xref.get("id"), "term": term, "evidence": props.get("GoEvidenceType")}
            )
    organism = entry.get("organism") or {}
    gene_names = [
        g["geneName"]["value"]
        for g in entry.get("genes") or []
        if g.get("geneName", {}).get("value")
    ]
    return {
        "accession": accession,
        "entry_name": entry.get("uniProtkbId"),
        # Swiss-Prot only when UniProt says so; missing/odd types count as unreviewed.
        "reviewed": "reviewed (swiss-prot)" in (entry.get("entryType") or "").lower(),
        "protein_name": _protein_name(entry),
        "gene_names": gene_names,
        "organism": organism.get("scientificName"),
        "taxon_id": organism.get("taxonId"),
        "function": [
            text
            for c in entry.get("comments") or []
            if c.get("commentType") == "FUNCTION"
            for text in _values(c.get("texts"))
        ],
        "go_terms": go,
        "keywords": [k["name"] for k in entry.get("keywords") or [] if k.get("name")],
        "annotation_score": entry.get("annotationScore"),
        "length": (entry.get("sequence") or {}).get("length"),
        "url": ENTRY_URL.format(accession),
    }


def get_protein_function(gene_id: str, limit: int = 5) -> Dict[str, Any]:
    """UniProtKB entries linked to a plant gene ID, reviewed entries first."""
    from src.core.orthologs import invalid_gene_id, normalize_gene_id
    from src.core.upstream import UpstreamBusy, uniprot_fetcher

    bad_id = invalid_gene_id(gene_id)
    if bad_id:
        return {"success": False, "source": SOURCE, "error": bad_id}
    try:
        limit = max(1, min(int(limit), MAX_LIMIT))
    except (TypeError, ValueError, OverflowError):
        return {"success": False, "source": SOURCE, "error": "limit must be an integer"}

    gene_id = gene_id.strip()
    normalized = normalize_gene_id(gene_id)
    wanted = {gene_id.upper(), normalized.upper()}
    params = {
        "query": f'"{normalized}"',  # quoted: ':' and '-' are query syntax
        "fields": FIELDS,
        "format": "json",
        "size": SEARCH_SIZE,
    }
    try:
        payload = uniprot_fetcher().get_json(SEARCH_URL, params=params)
    except (UpstreamBusy, requests.RequestException, ValueError) as e:
        return {"success": False, "source": SOURCE, "error": f"UniProt request failed: {e}"}
    hits = payload.get("results") if isinstance(payload, dict) else None
    if not isinstance(hits, list):
        return {"success": False, "source": SOURCE, "error": "Unexpected UniProt response"}

    matched = [
        e for e in hits if isinstance(e, dict) and wanted & {i.upper() for i in _gene_ids(e)}
    ]
    proteins = [_shape(e) for e in matched]
    proteins.sort(key=lambda p: (not p["reviewed"], -(p["annotation_score"] or 0)))

    result: Dict[str, Any] = {"success": True, "source": SOURCE, "gene_id": gene_id}
    if normalized != gene_id:
        result["normalized_id"] = normalized
    result.update(
        {
            "count": len(proteins[:limit]),
            "total_linked": len(proteins),
            "proteins": proteins[:limit],
        }
    )
    if not proteins:
        result["message"] = (
            f"No UniProtKB entry is linked to gene {normalized}. "
            "Check the ID with lookup_gene, or use search_genes to find one."
        )
        if hits:
            result["unlinked_hits"] = len(hits)
    return result
