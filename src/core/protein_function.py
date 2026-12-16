"""
Protein function for a plant gene from UniProtKB (spec 012).

One request per call to the public UniProt REST API. Only entries that UniProt
itself links to the gene ID are returned: full-text search also finds entries
that merely mention the ID, and those are dropped (constitution I).
"""

import math
import re
from typing import Any, Dict, List, Optional, Set

import requests

SOURCE = "UniProtKB"
SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
ENTRY_URL = "https://www.uniprot.org/uniprotkb/{}/entry"
SEARCH_SIZE = 25  # room to drop unverified hits without a second request
PLANT_TAXON = 33090  # Viridiplantae: keeps fungal/animal entries out of the search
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
_VERSION_SUFFIX = re.compile(r"\.\d+$")


def _links_to(entry: Dict[str, Any], wanted: Set[str]) -> bool:
    """True if one of the entry's gene IDs is a wanted ID. An Ensembl Plants/
    Gramene gene ID also matches without its version suffix (UniProt records
    tomato's Solyc01g005000 as Solyc01g005000.3). Locus and ORF names are never
    stripped: ORF names are clone + number ("MSF3.17"), so "MSF3" would match
    every gene on that clone."""
    if wanted & {i.upper() for i in _gene_ids(entry)}:
        return True
    return any(_VERSION_SUFFIX.sub("", i.upper()) in wanted for i in _xref_gene_ids(entry))


def _values(items: Any) -> List[str]:
    if not isinstance(items, list):
        return []
    return [i["value"] for i in items if isinstance(i, dict) and isinstance(i.get("value"), str)]


def _dicts(items: Any) -> List[Dict[str, Any]]:
    return [i for i in items if isinstance(i, dict)] if isinstance(items, list) else []


def _gene_ids(entry: Dict[str, Any]) -> List[str]:
    """Gene identifiers UniProt records for the entry: locus and ORF names and
    Ensembl Plants/Gramene gene IDs. Gene names and synonyms are left out: they
    are symbols ("PHYB") shared by many genes and species."""
    ids: List[str] = []
    for gene in _dicts(entry.get("genes")):
        for key in ("orderedLocusNames", "orfNames"):
            ids.extend(_values(gene.get(key)))
    return ids + _xref_gene_ids(entry)


def _xref_gene_ids(entry: Dict[str, Any]) -> List[str]:
    """Ensembl Plants/Gramene gene IDs from the entry's cross-references."""
    return [
        p["value"]
        for xref in _dicts(entry.get("uniProtKBCrossReferences"))
        if xref.get("database") in _GENE_XREF_DBS
        for p in _dicts(xref.get("properties"))
        if p.get("key") == "GeneId" and isinstance(p.get("value"), str)
    ]


def _protein_name(entry: Dict[str, Any]) -> Optional[str]:
    desc = _dict(entry.get("proteinDescription"))
    name = _dict(desc.get("recommendedName")) or next(iter(_dicts(desc.get("submissionNames"))), {})
    value = _dict(name.get("fullName")).get("value")
    return value if isinstance(value, str) else None


def _dict(value: Any) -> Dict[str, Any]:
    return value if isinstance(value, dict) else {}


def _shape(entry: Dict[str, Any]) -> Dict[str, Any]:
    accession = entry.get("primaryAccession")
    if not isinstance(accession, str) or not accession:
        raise ValueError("entry without an accession")
    go: Dict[str, List[Dict[str, str]]] = {aspect: [] for aspect in _GO_ASPECTS.values()}
    for xref in _dicts(entry.get("uniProtKBCrossReferences")):
        if xref.get("database") != "GO":
            continue
        props = {p.get("key"): p.get("value") for p in _dicts(xref.get("properties"))}
        go_term = props.get("GoTerm")
        aspect, _, term = (go_term if isinstance(go_term, str) else "").partition(":")
        if aspect in _GO_ASPECTS and term:
            go[_GO_ASPECTS[aspect]].append(
                {"id": xref.get("id"), "term": term, "evidence": props.get("GoEvidenceType")}
            )
    organism = _dict(entry.get("organism"))
    gene_names = [
        g["geneName"]["value"]
        for g in _dicts(entry.get("genes"))
        if isinstance(_dict(g.get("geneName")).get("value"), str)
    ]
    entry_type = entry.get("entryType")
    score = entry.get("annotationScore")
    return {
        "accession": accession,
        "entry_name": entry.get("uniProtkbId"),
        # Swiss-Prot only when UniProt says so; missing/odd types count as unreviewed.
        "reviewed": isinstance(entry_type, str) and "reviewed (swiss-prot)" in entry_type.lower(),
        "protein_name": _protein_name(entry),
        "gene_names": gene_names,
        "organism": organism.get("scientificName"),
        "taxon_id": organism.get("taxonId"),
        "function": [
            text
            for c in _dicts(entry.get("comments"))
            if c.get("commentType") == "FUNCTION"
            for text in _values(c.get("texts"))
        ],
        "go_terms": go,
        "keywords": [
            k["name"] for k in _dicts(entry.get("keywords")) if isinstance(k.get("name"), str)
        ],
        "annotation_score": (
            score
            if isinstance(score, (int, float))
            and not isinstance(score, bool)
            and math.isfinite(score)
            else None
        ),
        "length": _dict(entry.get("sequence")).get("length"),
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
        # Quoted: ':' and '-' are query syntax. Plants only.
        "query": f'"{normalized}" AND taxonomy_id:{PLANT_TAXON}',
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

    proteins = []
    skipped = 0
    for hit in hits:
        try:
            if isinstance(hit, dict) and _links_to(hit, wanted):
                proteins.append(_shape(hit))
        except Exception:  # one malformed entry must not lose the others
            skipped += 1
    proteins.sort(key=lambda p: (not p["reviewed"], -(p["annotation_score"] or 0)))

    result: Dict[str, Any] = {"success": True, "source": SOURCE, "gene_id": gene_id}
    if normalized != gene_id:
        result["normalized_id"] = normalized
    result.update(
        {
            "count": len(proteins[:limit]),
            "linked_entries_found": len(proteins),
            "proteins": proteins[:limit],
        }
    )
    if len(hits) >= SEARCH_SIZE:
        # Only the first page of search hits was checked.
        result["search_truncated"] = True
    if skipped:
        result["skipped_malformed"] = skipped
    if not proteins:
        result["message"] = (
            f"No UniProtKB plant entry is linked to gene ID {normalized}. This tool needs a "
            "gene ID (e.g. AT1G01010, GLYMA_06G202300), not a gene symbol or a transcript ID "
            "(AT1G01010.1); search_genes finds gene IDs, lookup_gene checks one."
        )
        if hits:
            result["unlinked_hits"] = len(hits)
    return result
