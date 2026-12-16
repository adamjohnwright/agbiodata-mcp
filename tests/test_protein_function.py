"""Offline tests for get_protein_function (spec 012)."""

import pytest
import requests

from mcp_server import AgBioDataMCP
from src.core import protein_function as pf
from src.core import upstream


class FakeFetcher:
    def __init__(self, payload=None, error=None):
        self.payload = payload
        self.error = error
        self.calls = []

    def get_json(self, url, params=None):
        self.calls.append((url, params))
        if self.error:
            raise self.error
        return self.payload


def install(fetcher):
    upstream._shared["uniprot"] = fetcher
    return fetcher


def entry(acc, *, reviewed=False, score=1.0, gene_id=None, locus=None, name=None, mention=False):
    genes = []
    if name or locus:
        gene = {}
        if name:
            gene["geneName"] = {"value": name}
        if locus:
            gene["orderedLocusNames"] = [{"value": locus}]
        genes.append(gene)
    xrefs = [
        {
            "database": "GO",
            "id": "GO:0003677",
            "properties": [
                {"key": "GoTerm", "value": "F:DNA binding"},
                {"key": "GoEvidenceType", "value": "IEA:InterPro"},
            ],
        },
        {
            "database": "GO",
            "id": "GO:0016020",
            "properties": [{"key": "GoTerm", "value": "C:membrane"}],
        },
    ]
    if gene_id:
        xrefs.append(
            {
                "database": "EnsemblPlants",
                "id": gene_id + ".1",
                "properties": [{"key": "GeneId", "value": gene_id}],
            }
        )
    if mention:  # only mentions the ID somewhere else (e.g. a reference)
        xrefs.append({"database": "EMBL", "id": "X1", "properties": []})
    return {
        "entryType": (
            "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)"
        ),
        "primaryAccession": acc,
        "uniProtkbId": acc + "_X",
        "annotationScore": score,
        "organism": {"scientificName": "Glycine max", "taxonId": 3847},
        "proteinDescription": (
            {"recommendedName": {"fullName": {"value": "Real name"}}}
            if reviewed
            else {"submissionNames": [{"fullName": {"value": "Uncharacterized protein"}}]}
        ),
        "genes": genes,
        "comments": [
            {"commentType": "FUNCTION", "texts": [{"value": "Does a thing."}]},
            {"commentType": "SUBCELLULAR LOCATION", "texts": [{"value": "nope"}]},
        ],
        "keywords": [{"name": "DNA-binding"}],
        "uniProtKBCrossReferences": xrefs,
        "sequence": {"length": 120},
    }


def test_returns_only_entries_linked_to_the_gene():
    install(
        FakeFetcher(
            {
                "results": [
                    entry("A1", gene_id="GLYMA_06G202300"),
                    entry("B2", gene_id="GLYMA_06G202400"),  # neighbour gene
                    entry("C3", mention=True),  # full-text hit only
                ]
            }
        )
    )
    result = pf.get_protein_function("GLYMA_06G202300")
    assert result["success"] is True
    assert [p["accession"] for p in result["proteins"]] == ["A1"]
    assert result["count"] == result["linked_entries_found"] == 1


def test_shapes_entry():
    install(
        FakeFetcher({"results": [entry("Q0WV96", reviewed=True, locus="At1g01010", name="NAC001")]})
    )
    protein = pf.get_protein_function("AT1G01010")["proteins"][0]
    assert protein == {
        "accession": "Q0WV96",
        "entry_name": "Q0WV96_X",
        "reviewed": True,
        "protein_name": "Real name",
        "gene_names": ["NAC001"],
        "organism": "Glycine max",
        "taxon_id": 3847,
        "function": ["Does a thing."],
        "go_terms": {
            "molecular_function": [
                {"id": "GO:0003677", "term": "DNA binding", "evidence": "IEA:InterPro"}
            ],
            "biological_process": [],
            "cellular_component": [{"id": "GO:0016020", "term": "membrane", "evidence": None}],
        },
        "keywords": ["DNA-binding"],
        "annotation_score": 1.0,
        "length": 120,
        "url": "https://www.uniprot.org/uniprotkb/Q0WV96/entry",
    }


def test_matches_locus_name_case_insensitively():
    install(FakeFetcher({"results": [entry("Q1", locus="At1g01010")]}))
    assert pf.get_protein_function("AT1G01010")["count"] == 1


def test_gene_symbols_and_synonyms_never_match():
    # Review finding: "PHYB" returned proteins from 9 species incl. fungi.
    symbol = entry("P1", name="PHYB")
    synonym = entry("P2", locus="At2g18790")
    synonym["genes"][0]["synonyms"] = [{"value": "PHYB"}, {"value": "OUT OF PHASE 1"}]
    install(FakeFetcher({"results": [symbol, synonym]}))
    result = pf.get_protein_function("PHYB")
    assert result["success"] is True and result["count"] == 0
    assert "not a gene symbol" in result["message"]


def test_reviewed_first_then_annotation_score_and_limit():
    install(
        FakeFetcher(
            {
                "results": [
                    entry("U1", score=2.0, gene_id="G1"),
                    entry("U2", score=5.0, gene_id="G1"),
                    entry("R1", reviewed=True, score=1.0, gene_id="G1"),
                ]
            }
        )
    )
    result = pf.get_protein_function("G1", limit=2)
    assert [p["accession"] for p in result["proteins"]] == ["R1", "U2"]
    assert result["count"] == 2 and result["linked_entries_found"] == 3


def test_soybean_dotted_id_is_normalised_and_quoted():
    fetcher = install(FakeFetcher({"results": [entry("A1", gene_id="GLYMA_06G202300")]}))
    result = pf.get_protein_function("Glyma.06G202300")
    assert result["normalized_id"] == "GLYMA_06G202300" and result["count"] == 1
    ((url, params),) = fetcher.calls
    assert url == pf.SEARCH_URL
    assert params["query"] == '"GLYMA_06G202300" AND taxonomy_id:33090'
    assert params["size"] == pf.SEARCH_SIZE and "fields" in params


def test_no_linked_entry_is_not_an_error():
    install(FakeFetcher({"results": [entry("C3", mention=True)]}))
    result = pf.get_protein_function("GLYMA_99G999999")
    assert result["success"] is True and result["count"] == 0
    assert "No UniProtKB plant entry" in result["message"] and result["unlinked_hits"] == 1


def test_empty_results():
    install(FakeFetcher({"results": []}))
    result = pf.get_protein_function("AT1G01010")
    assert result["success"] is True and result["count"] == 0 and "unlinked_hits" not in result


@pytest.mark.parametrize("bad", ["", "  ", "../info/ping", 'AT1G"01010', None, 42, "x" * 200])
def test_invalid_ids_make_no_request(bad):
    fetcher = install(FakeFetcher({"results": []}))
    result = pf.get_protein_function(bad)
    assert result["success"] is False and result["error"]
    assert fetcher.calls == []


@pytest.mark.parametrize("limit", [None, "x", float("inf")])
def test_bad_limit_is_an_error(limit):
    fetcher = install(FakeFetcher({"results": []}))
    result = pf.get_protein_function("AT1G01010", limit=limit)
    assert result["success"] is False and "limit" in result["error"]
    assert fetcher.calls == []


@pytest.mark.parametrize(
    "error",
    [
        requests.ConnectionError("down"),
        requests.HTTPError("500 Server Error"),
        requests.ReadTimeout("slow"),
        ValueError("not JSON"),
        upstream.UpstreamBusy("rest.uniprot.org", 30),
    ],
)
def test_upstream_errors_are_structured(error):
    install(FakeFetcher(error=error))
    result = pf.get_protein_function("AT1G01010")
    assert result["success"] is False and result["source"] == "UniProtKB"
    assert "UniProt request failed" in result["error"]


@pytest.mark.parametrize("payload", [None, [], {"results": None}, {"messages": ["bad query"]}])
def test_odd_payloads_are_errors(payload):
    install(FakeFetcher(payload))
    result = pf.get_protein_function("AT1G01010")
    assert result["success"] is False and "Unexpected" in result["error"]


def test_odd_entries_do_not_crash():
    install(
        FakeFetcher(
            {
                "results": [
                    None,
                    "x",
                    {"primaryAccession": "M1", "genes": [{"orderedLocusNames": [{"value": "G1"}]}]},
                ]
            }
        )
    )
    result = pf.get_protein_function("G1")
    assert result["count"] == 1
    protein = result["proteins"][0]
    assert protein["protein_name"] is None and protein["function"] == []
    assert protein["reviewed"] is False  # no entryType: not claimed as Swiss-Prot


def test_tool_is_registered_with_bounded_limit():
    app = AgBioDataMCP()
    (spec,) = [t for t in app.tools if t["name"] == "get_protein_function"]
    assert spec["inputSchema"]["required"] == ["gene_id"]
    assert spec["inputSchema"]["properties"]["limit"]["maximum"] == pf.MAX_LIMIT
    install(FakeFetcher({"results": [entry("A1", gene_id="G1")]}))
    assert app.get_protein_function("G1")["count"] == 1


def test_shared_fetcher_is_polite():
    upstream.reset_shared()
    fetcher = upstream.uniprot_fetcher()
    assert fetcher is upstream.uniprot_fetcher()
    assert fetcher.cache is not None and fetcher.cache.ttl == upstream.UNIPROT_CACHE_TTL
    assert fetcher.session.headers["User-Agent"] == upstream.USER_AGENT


def test_malformed_parts_do_not_lose_other_entries():
    odd = entry("M1", gene_id="G1")
    odd.update(
        organism="Glycine max",
        annotationScore="5",
        comments=["x", {"commentType": "FUNCTION", "texts": "nope"}],
        keywords=[None, {"name": 3}],
        proteinDescription="x",
        genes=["x", {"geneName": "PHYB", "synonyms": [{"value": 7}]}],
    )
    odd["uniProtKBCrossReferences"] += [
        "x",
        {"database": "GO", "properties": ["x", {"key": "GoTerm", "value": None}]},
    ]
    install(FakeFetcher({"results": [odd, entry("OK", gene_id="G1", reviewed=True)]}))
    result = pf.get_protein_function("G1")
    assert [p["accession"] for p in result["proteins"]] == ["OK", "M1"]
    m1 = result["proteins"][1]
    assert m1["organism"] is None and m1["annotation_score"] is None
    assert m1["protein_name"] is None and m1["keywords"] == []


def test_entry_that_raises_is_skipped_and_counted(monkeypatch):
    real = pf._shape

    def shape(e):
        if e["primaryAccession"] == "BAD":
            raise KeyError("boom")
        return real(e)

    monkeypatch.setattr(pf, "_shape", shape)
    install(FakeFetcher({"results": [entry("BAD", gene_id="G1"), entry("OK", gene_id="G1")]}))
    result = pf.get_protein_function("G1")
    assert result["count"] == 1 and result["skipped_malformed"] == 1


def test_full_first_page_is_flagged_truncated():
    hits = [entry(f"A{i}", gene_id="OTHER") for i in range(pf.SEARCH_SIZE)]
    install(FakeFetcher({"results": hits}))
    result = pf.get_protein_function("G1")
    assert result["search_truncated"] is True and result["count"] == 0
    install(FakeFetcher({"results": hits[:3]}))
    assert "search_truncated" not in pf.get_protein_function("G2")


def test_unversioned_id_matches_versioned_gene_id():
    # Review finding: UniProt records tomato genes as Solyc01g005000.3.
    install(FakeFetcher({"results": [entry("T1", gene_id="Solyc01g005000.3")]}))
    assert pf.get_protein_function("Solyc01g005000")["count"] == 1
    assert pf.get_protein_function("Solyc01g005000.3")["count"] == 1


def test_version_suffix_is_only_stripped_from_the_linked_id():
    # A transcript-style query must not match the plain gene ID.
    install(FakeFetcher({"results": [entry("T1", locus="At1g01010")]}))
    assert pf.get_protein_function("AT1G01010.1")["count"] == 0


@pytest.mark.parametrize("accession", [None, "", ["a"], 5])
def test_entry_without_string_accession_is_skipped(accession):
    bad = entry("X", gene_id="G1")
    bad["primaryAccession"] = accession
    install(FakeFetcher({"results": [bad, entry("OK", gene_id="G1")]}))
    result = pf.get_protein_function("G1")
    assert [p["accession"] for p in result["proteins"]] == ["OK"]
    assert result["skipped_malformed"] == 1


@pytest.mark.parametrize("score", [True, float("nan"), float("inf"), "5"])
def test_odd_annotation_scores_are_dropped(score):
    odd = entry("A1", gene_id="G1")
    odd["annotationScore"] = score
    install(FakeFetcher({"results": [odd]}))
    assert pf.get_protein_function("G1")["proteins"][0]["annotation_score"] is None


@pytest.mark.parametrize("clone", ["MSF3", "T31P16"])
def test_clone_name_does_not_match_orf_names(clone):
    # Re-review finding: ORF names are clone + number; stripping ".17" from
    # "MSF3.17" made "MSF3" match every gene on the clone.
    hit = entry("P14713", locus="At2g18790")
    hit["genes"][0]["orfNames"] = [{"value": f"{clone}.17"}]
    install(FakeFetcher({"results": [hit]}))
    assert pf.get_protein_function(clone)["count"] == 0
    assert pf.get_protein_function(f"{clone}.17")["count"] == 1
