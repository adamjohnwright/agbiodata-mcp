"""Offline tests for spec 010: FAANG, WheatIS/FAIDARE, Tripal and Crop Ontology fixes."""

import pytest

from src.adapters import crop_ontology_client as co
from src.adapters import faang_client as faang
from src.adapters import tripal_client as tripal
from src.adapters import wheatis_client as wheatis

# --- FAANG -------------------------------------------------------------------


def test_faang_record_source_handles_envelope_and_bare():
    doc = {"organism": {"text": "Bos taurus"}}
    assert faang._record_source({"_source": doc}) == doc
    assert faang._record_source({"hits": {"hits": [{"_source": doc}]}}) == doc
    assert faang._record_source({"hits": {"total": 0, "hits": []}}) == {}
    assert faang._record_source("junk") == {}


def test_faang_field_tolerates_strings_and_nulls():
    assert faang._field({"text": "male"}, "text") == "male"
    assert faang._field("Germany", "text") == "Germany"
    assert faang._field(None, "text") is None
    assert faang._field("x", "ontologyTerms") is None


def test_faang_search_uses_trailing_slash_and_url_paging(monkeypatch):
    client = faang.get_faang_client()
    calls = []
    monkeypatch.setattr(
        client,
        "_make_request",
        lambda endpoint, params=None, method="GET", data=None: calls.append(
            (endpoint, params, method)
        )
        or {"hits": {"total": 0, "hits": []}},
    )
    client._search("organism", size=3, from_=5)
    endpoint, params, method = calls[0]
    assert endpoint == "organism/_search/"
    assert params == {"size": 3, "from": 5} and method == "POST"


def test_faang_get_organism_parses_envelope_and_missing(monkeypatch):
    client = faang.get_faang_client()
    hit = {
        "_id": "SAMEA1",
        "_source": {
            "biosampleId": "SAMEA1",
            "organism": {"text": "Sus scrofa"},
            "sex": {"text": "male"},
            "birthLocation": "Germany",
            "breed": None,
        },
    }
    monkeypatch.setattr(client, "_make_request", lambda *a, **k: {"hits": {"hits": [hit]}})
    org = client.get_organism("SAMEA1")
    assert org.organism == "Sus scrofa" and org.sex == "male"
    monkeypatch.setattr(client, "_make_request", lambda *a, **k: {"hits": {"hits": []}})
    assert client.get_organism("SAMEA0") is None


# --- WheatIS / FAIDARE -------------------------------------------------------


def test_wheatis_search_uses_query_param_and_parses_content(monkeypatch):
    client = wheatis.get_faidare_client()
    seen = {}
    item = {
        "identifier": "X",
        "name": "Hd3a",
        "entryType": "Gene",
        "databaseName": "Ensembl Plants",
        "species": ["Oryza sativa", "Oryza glaberrima"],
    }

    def fake(endpoint, params=None, **kw):
        seen.update(endpoint=endpoint, params=params)
        return {"content": [item] * 20, "totalElements": 580, "number": 0, "size": 20}

    monkeypatch.setattr(client, "_make_request", fake)
    result = client.search("Hd3a", page_size=3)
    assert seen["params"]["query"] == "Hd3a" and "q" not in seen["params"]
    assert result.total_count == 580
    assert len(result.results) == 3
    assert result.results[0].species == "Oryza sativa, Oryza glaberrima"


# --- Tripal ------------------------------------------------------------------


@pytest.mark.parametrize(
    "short,full",
    [
        ("content", "content/v0.1"),
        ("content/gene", "content/v0.1/Gene"),
        ("content/gene/123", "content/v0.1/Gene/123"),
        ("content/mRNA", "content/v0.1/mRNA"),
        ("content/qtl/7", "content/v0.1/QTL/7"),
        ("content/genetic_marker", "content/v0.1/Genetic_Marker"),
        ("content/v0.1/Gene", "content/v0.1/Gene"),
        ("other/path", "other/path"),
    ],
)
def test_tripal_content_endpoint(short, full):
    assert tripal._content_endpoint(short) == full


class _Resp:
    def __init__(self, payload, status=200):
        self.payload, self.status_code, self.headers, self.text = payload, status, {}, ""

    def json(self):
        return self.payload

    def raise_for_status(self):
        pass


class _Session:
    def __init__(self, payload):
        self.payload, self.calls = payload, []

    def get(self, url, params=None, timeout=None):
        self.calls.append((url, dict(params or {})))
        return _Resp(self.payload)


def test_tripal_error_body_raises_and_pages_are_one_based():
    client = tripal.get_cottongen_client()
    client.cache = None
    client.session = _Session({"error": "Unsupported service URL: 'gene'"})
    with pytest.raises(tripal.TripalNotFoundError):
        client._make_request("content/gene", params={"page": 0, "limit": 5})
    url, params = client.session.calls[0]
    assert url.endswith("/web-services/content/v0.1/Gene")
    assert params["page"] == 1


def test_tripal_content_types_from_hydra_collection():
    client = tripal.get_cottongen_client()
    client.cache = None
    client.session = _Session(
        {
            "member": [
                {"@id": "https://x/web-services/content/v0.1/Gene", "label": "Gene Collection"},
                {"@id": "https://x/web-services/content/v0.1/QTL", "label": "QTL Collection"},
            ]
        }
    )
    types = client.get_content_types()
    assert [(t.type_id, t.label) for t in types] == [("Gene", "Gene"), ("QTL", "QTL")]


def test_tripal_feature_id_is_entity_number():
    client = tripal.get_cottongen_client()
    f = client._parse_feature({"@id": "https://x/web-services/content/v0.1/Gene/1370809"})
    assert f.feature_id == "1370809"


# --- Crop Ontology -----------------------------------------------------------


def test_crop_ontology_ids_match_cropontology_org():
    assert co.CROP_ONTOLOGIES["CO_320"] == "Rice"
    assert co.CROP_ONTOLOGIES["CO_321"] == "Wheat"
    assert co.CROP_ONTOLOGIES["CO_322"] == "Maize"
    assert co.CROP_ONTOLOGIES["CO_336"] == "Soybean"
    assert co.get_ontology_id_for_crop("corn") == "CO_322"
    assert co.get_ontology_id_for_crop("rice") == "CO_320"
    assert co.get_ontology_id_for_crop("soy") == "CO_336"
    assert co.get_ontology_id_for_crop("unknown crop") is None


def test_crop_ontology_list_parses_live_format(monkeypatch):
    client = co.get_crop_ontology_client()
    payload = {
        "summary CO crops": {"Crops": ["CO_320 Rice"]},
        "summary per crop": [
            {
                "Ontology ID": "CO_320",
                "Ontology name": "Rice",
                "Number of traits": 10,
                "Number of variables": 12,
            }
        ],
    }
    monkeypatch.setattr(client, "_make_request", lambda *a, **k: payload)
    [rice] = client.get_ontology_list()
    assert (rice.ontology_id, rice.name, rice.trait_count) == ("CO_320", "Rice", 10)
    stats = client.get_ontology_statistics()
    assert stats["total_ontologies"] == 1 and stats["total_variables"] == 12


def test_crop_ontology_list_has_no_static_fallback(monkeypatch):
    client = co.get_crop_ontology_client()

    def boom(*a, **k):
        raise co.CropOntologyError("down")

    monkeypatch.setattr(client, "_make_request", boom)
    with pytest.raises(co.CropOntologyError):
        client.get_ontology_list()
    monkeypatch.setattr(client, "_make_request", lambda *a, **k: ["unexpected"])
    with pytest.raises(co.CropOntologyError):
        client.get_ontology_list()


def test_crop_ontology_search_requires_ontology(monkeypatch):
    client = co.get_crop_ontology_client()
    monkeypatch.setattr(client, "_make_request", lambda *a, **k: pytest.fail("must not download"))
    with pytest.raises(co.CropOntologyError, match="ontology_id"):
        client.search_terms("height")


def test_crop_ontology_is_polite():
    cfg = co.CropOntologyConfig()
    assert cfg.max_retries <= 1 and cfg.cache_ttl >= 86400
