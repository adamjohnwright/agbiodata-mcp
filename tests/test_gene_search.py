"""Offline tests for gene search (EBI Search) and organism listing."""

import pytest
import requests

from src.core import gene_search
from src.core.gene_search import list_organisms, resolve_organism, search_genes

SPECIES = [
    {
        "name": "glycine_max",
        "display_name": "Glycine max",
        "common_name": "Soybean",
        "taxon_id": "3847",
        "assembly": "Glycine_max_v2.1",
        "strain": None,
    },
    {
        "name": "zea_mays",
        "display_name": "Zea mays",
        "common_name": "Maize",
        "taxon_id": "4577",
        "assembly": "Zm-B73-REFERENCE-NAM-5.0",
        "strain": None,
    },
    {
        "name": "triticum_aestivum",
        "display_name": "Triticum aestivum",
        "common_name": "Bread wheat",
        "taxon_id": "4565",
        "assembly": "IWGSC",
        "strain": None,
    },
    {
        "name": "triticum_aestivum_landmark",
        "display_name": "Triticum aestivum Landmark",
        "common_name": "Bread wheat",
        "taxon_id": "4565",
        "assembly": "Landmark",
        "strain": "Landmark",
    },
]


@pytest.fixture(autouse=True)
def species_list(monkeypatch):
    monkeypatch.setattr(gene_search, "plant_species", lambda: SPECIES)


class FakeResponse:
    def __init__(self, payload, status=200):
        self.payload = payload
        self.status_code = status
        self.headers = {}

    def json(self):
        return self.payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} error")


class FakeSession:
    def __init__(self, payload=None, status=200, error=None):
        self.payload = payload or {"hitCount": 0, "entries": []}
        self.status = status
        self.error = error
        self.calls = []

    def get(self, url, params=None, timeout=None):
        self.calls.append((url, params, timeout))
        if self.error:
            raise self.error
        return FakeResponse(self.payload, self.status)


def entry(gene_id, name, desc, species, system_name):
    return {
        "id": gene_id,
        "fields": {
            "name": [name] if name else [],
            "description": [desc] if desc else [],
            "species": [species],
            "system_name": [system_name],
        },
    }


@pytest.mark.parametrize(
    "name,expected",
    [
        ("soybean", "glycine_max"),
        ("Glycine max", "glycine_max"),
        ("glycine_max", "glycine_max"),
        ("G. max", "glycine_max"),
        ("g.max", "glycine_max"),
        ("Z. mays", "zea_mays"),
        ("wheat", "triticum_aestivum"),
        ("T. aestivum", "triticum_aestivum"),
    ],
)
def test_resolve_organism(name, expected):
    assert resolve_organism(name) == expected


def test_resolve_organism_unknown():
    assert resolve_organism("Q. nothing") is None
    assert resolve_organism("unobtainium") is None


def test_query_all_plants():
    session = FakeSession()
    search_genes("DREB1", session=session)
    url, params, timeout = session.calls[0]
    assert url.endswith("/ensemblGenomes_gene")
    assert params["query"] == "(DREB1) AND genomic_unit:plants"
    assert params["size"] == 10
    assert params["format"] == "json"
    assert timeout


def test_query_one_species_and_sanitised():
    session = FakeSession()
    search_genes("starch: synthase (SSII)*", organism="maize", limit=5, session=session)
    params = session.calls[0][1]
    assert params["query"] == "(starch synthase SSII) AND system_name:zea_mays"
    assert params["size"] == 5


def test_phrase_quotes_kept():
    session = FakeSession()
    search_genes('"flowering locus T"', organism="Glycine max", session=session)
    assert session.calls[0][1]["query"] == '("flowering locus T") AND system_name:glycine_max'


def test_limit_bounded():
    session = FakeSession()
    search_genes("x", limit=10_000, session=session)
    assert session.calls[0][1]["size"] == 100


def test_results_parsed():
    session = FakeSession(
        {
            "hitCount": 14,
            "entries": [
                entry(
                    "GLYMA_14G084700",
                    "DREB1",
                    "dehydration responsive element binding protein [Source:NCBI gene (formerly Entrezgene);Acc:547642]",
                    "Glycine max",
                    "glycine_max",
                ),
                entry("Zm00001eb000080", None, None, "Zea mays", "zea_mays"),
            ],
        }
    )
    result = search_genes("DREB1", session=session)
    assert result["success"] is True
    assert result["total_hits"] == 14
    assert result["count"] == 2
    assert "EBI Search" in result["source"]
    assert result["genes"][0] == {
        "id": "GLYMA_14G084700",
        "symbol": "DREB1",
        "description": "dehydration responsive element binding protein",
        "species": "Glycine max",
        "ensembl_species": "glycine_max",
    }
    assert result["genes"][1]["symbol"] is None
    assert result["genes"][1]["description"] is None


def test_no_hits_message():
    result = search_genes("zzzz", session=FakeSession())
    assert result["success"] is True
    assert result["count"] == 0
    assert "No genes" in result["message"]


def test_unresolvable_organism_is_error_without_request():
    session = FakeSession()
    result = search_genes("DREB1", organism="unobtainium", session=session)
    assert result["success"] is False
    assert "unobtainium" in result["error"]
    assert session.calls == []


def test_empty_query_after_sanitising_is_error():
    result = search_genes(":::", session=FakeSession())
    assert result["success"] is False


def test_upstream_error_structured():
    result = search_genes("DREB1", session=FakeSession(error=requests.ConnectionError("down")))
    assert result["success"] is False
    assert "down" in result["error"]


def test_list_organisms_all_and_filtered():
    all_ = list_organisms()
    assert all_["success"] is True
    assert all_["count"] == 4
    assert all_["organisms"][0] == {
        "name": "glycine_max",
        "display_name": "Glycine max",
        "common_name": "Soybean",
        "taxon_id": "3847",
        "assembly": "Glycine_max_v2.1",
    }

    wheat = list_organisms("wheat")
    assert [o["name"] for o in wheat["organisms"]] == [
        "triticum_aestivum",
        "triticum_aestivum_landmark",
    ]
