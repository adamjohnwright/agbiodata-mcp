"""Offline tests for the MCP tool implementations in mcp_server.AgBioDataMCP (spec 011).

The protocol layer is tested in test_mcp_server.py with a stub app; these tests
exercise the real implementations with the shared upstream clients replaced by
fakes, so no network is used.
"""

from types import SimpleNamespace

import pytest

from mcp_server import AgBioDataMCP
from src.core import upstream


@pytest.fixture(autouse=True)
def clean_shared():
    upstream.reset_shared()
    yield
    upstream.reset_shared()


def install(name, client):
    upstream._shared[name] = client


GENE = SimpleNamespace(
    id="GLYMA_06G202300",
    display_name="SF3'H1",
    species="glycine_max",
    biotype="protein_coding",
    seq_region_name="6",
    start=1,
    end=100,
    strand=1,
    description="flavonoid 3'-hydroxylase",
)


class FakeEnsembl:
    def __init__(self, gene=None, error=None):
        self.gene, self.error, self.calls = gene, error, []

    def lookup_gene(self, gene_id):
        self.calls.append(gene_id)
        if self.error:
            raise self.error
        return self.gene


# --- lookup_gene ---------------------------------------------------------------


def test_lookup_gene_normalises_id_and_returns_fields():
    fake = FakeEnsembl(gene=GENE)
    install("ensembl", fake)
    result = AgBioDataMCP().lookup_gene("Glyma.06G202300")
    assert fake.calls == ["GLYMA_06G202300"]
    assert result["success"] and result["found"]
    assert result["normalized_id"] == "GLYMA_06G202300"
    assert result["gene"]["symbol"] == "SF3'H1" and result["gene"]["chromosome"] == "6"


def test_lookup_gene_without_normalisation_has_no_normalized_id():
    install("ensembl", FakeEnsembl(gene=GENE))
    result = AgBioDataMCP().lookup_gene("GLYMA_06G202300")
    assert "normalized_id" not in result


@pytest.mark.parametrize(
    "fake",
    [FakeEnsembl(gene=None), FakeEnsembl(error=RuntimeError("Resource not found: lookup/id/X"))],
)
def test_lookup_gene_not_found_is_success_false_found(fake):
    install("ensembl", fake)
    result = AgBioDataMCP().lookup_gene("NOPE1")
    assert result["success"] is True and result["found"] is False
    assert "search_genes" in result["message"]


def test_lookup_gene_upstream_error_is_reported_not_raised():
    install("ensembl", FakeEnsembl(error=RuntimeError("rest.ensembl.org returned 429")))
    result = AgBioDataMCP().lookup_gene("AT1G65480")
    assert result["success"] is False and "429" in result["error"]


# --- search_variant_studies -----------------------------------------------------


def study(i, name, species):
    return SimpleNamespace(id=f"PRJEB{i}", name=name, species=species)


class FakeEVA:
    def __init__(self, studies=None, error=None):
        self.studies, self.error, self.calls = studies or [], error, 0
        self.cache = None

    def get_all_studies(self):
        self.calls += 1
        if self.error:
            raise self.error
        return self.studies


@pytest.mark.parametrize(
    "species,expected",
    [
        ("corn", ["PRJEB1", "PRJEB2", "PRJEB12"]),
        ("Glycine max", ["PRJEB3"]),
        ("wheat", ["PRJEB4"]),
        ("rice", []),
        ("Sus scrofa", ["PRJEB5"]),
        # Review finding 3: scientific-name-only studies match common names,
        # and matching is by whole word ("wheat" is not "buckwheat").
        ("barley", ["PRJEB6"]),
        ("tomato", ["PRJEB7"]),
        ("potato", ["PRJEB8"]),
        # PR review finding 1: spellings other tools produce must still match.
        ("zea_mays", ["PRJEB1", "PRJEB2", "PRJEB12"]),
        ("Zea mays L.", ["PRJEB1", "PRJEB2", "PRJEB12"]),
        ("maize (Zea mays)", ["PRJEB1", "PRJEB2", "PRJEB12"]),
        ("bread wheat", ["PRJEB4"]),
        ("oryza_sativa", []),
        # Re-review finding C: related species are matched literally, and the
        # crop's own query doesn't pull them in via the bare genus.
        ("Glycine soja", ["PRJEB10"]),
        ("sweet potato", []),  # EVA has it as Ipomoea batatas; never potato studies
        ("soybean", ["PRJEB3"]),
        # Final-pass finding: punctuation in stored species; crop + extra words.
        ("Zea mays subsp. mays", ["PRJEB12"]),
        ("soybean cultivars", ["PRJEB3"]),
        ("sweet corn", ["PRJEB1", "PRJEB2", "PRJEB12"]),
        ("wild soybean", []),  # Glycine soja, not soybean: no crop fallback
    ],
)
def test_variant_studies_keyword_matching(species, expected):
    install(
        "eva",
        FakeEVA(
            [
                study(1, "Maize diversity", "Zea mays"),
                study(2, "Maize landraces", None),
                study(3, "Soybean panel", "Glycine max"),
                study(4, "SNP panel", "Triticum aestivum"),
                study(5, "Pig genomes", "Sus scrofa"),
                study(6, "PRJ diversity panel", "Hordeum vulgare"),
                study(7, "Fruit size QTL", "Solanum lycopersicum"),
                study(8, "Tuber panel", "Solanum tuberosum"),
                study(9, "Buckwheat SNPs", "Fagopyrum esculentum"),
                study(10, "Wild soybean panel", "Glycine soja"),
                study(11, "Sweet potato diversity", "Ipomoea batatas"),
                study(12, "Inbred lines", "Zea mays subsp. mays"),
            ]
        ),
    )
    result = AgBioDataMCP().search_variant_studies(species)
    assert result["success"]
    assert [s["study_id"] for s in result["studies"]] == expected
    assert result["count"] == len(expected)


def test_variant_studies_limit():
    install("eva", FakeEVA([study(i, "maize", "Zea mays") for i in range(20)]))
    result = AgBioDataMCP().search_variant_studies("maize", limit=3)
    assert result["count"] == 3


@pytest.mark.parametrize("limit,expected", [(0, 1), (-3, 1), (500, 20)])
def test_variant_studies_limit_clamped(limit, expected):
    install("eva", FakeEVA([study(i, "maize", "Zea mays") for i in range(20)]))
    assert AgBioDataMCP().search_variant_studies("maize", limit=limit)["count"] == expected


def test_variant_studies_error_reported():
    install("eva", FakeEVA(error=RuntimeError("EVA down")))
    result = AgBioDataMCP().search_variant_studies("maize")
    assert result["success"] is False and result["error"] == "EVA down"
    assert result["source"].startswith("EVA")


def test_variant_studies_empty_species_rejected():
    install("eva", FakeEVA([study(1, "maize", "Zea mays")]))
    result = AgBioDataMCP().search_variant_studies("  ")
    assert result["success"] is False


def test_variant_studies_empty_upstream_list_is_an_error_and_uncached():
    fake = FakeEVA([])

    class Cache:
        cleared = False

        def clear(self):
            Cache.cleared = True

    fake.cache = Cache()
    install("eva", fake)
    result = AgBioDataMCP().search_variant_studies("maize")
    assert result["success"] is False and "empty" in result["error"]
    assert Cache.cleared


# --- thin wrappers turn exceptions into structured errors ------------------------


def test_wrappers_catch_exceptions(monkeypatch):
    from src.core import gene_search, orthologs

    def boom(*a, **k):
        raise RuntimeError("boom")

    monkeypatch.setattr(gene_search, "search_genes", boom)
    monkeypatch.setattr(gene_search, "list_organisms", boom)
    monkeypatch.setattr(orthologs, "find_orthologs", boom)
    app = AgBioDataMCP()
    for result in (
        app.search_genes("x"),
        app.list_organisms(),
        app.find_orthologs("AT1G65480"),
    ):
        assert result == {"success": False, "error": "boom"}


# --- get_database_status ---------------------------------------------------------


def test_database_status_all_online(monkeypatch):
    from src.adapters import grin_client
    from src.core import gene_search

    monkeypatch.setattr(gene_search, "search_genes", lambda *a, **k: {"success": True})
    monkeypatch.setattr(gene_search, "plant_species", lambda: [{"name": "a"}, {"name": "b"}])
    install("eva", FakeEVA([study(1, "x", "y")]))

    class FakeGrin:
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def ping(self):
            return True

    monkeypatch.setattr(grin_client, "get_grin_client", lambda: FakeGrin())
    status = AgBioDataMCP().get_database_status()["databases"]
    assert status["ebi_search"]["online"] is True
    assert status["ensembl_plants"] == {"online": True, "species": 2}
    assert status["eva"] == {"online": True, "studies": 1}
    assert status["grin"] == {"online": True, "search_available": False}


def test_database_status_reports_each_failure(monkeypatch):
    from src.adapters import grin_client
    from src.core import gene_search

    def boom(*a, **k):
        raise RuntimeError("down")

    class DownFetcher:
        def get_json(self, url, params=None):
            raise RuntimeError("EBI 503")

    install("ebi_search", DownFetcher())
    monkeypatch.setattr(gene_search, "plant_species", boom)
    install("eva", FakeEVA(error=RuntimeError("EVA down")))
    monkeypatch.setattr(grin_client, "get_grin_client", boom)
    status = AgBioDataMCP().get_database_status()["databases"]
    assert status["ebi_search"]["online"] is False and "EBI 503" in status["ebi_search"]["error"]
    assert status["ensembl_plants"]["online"] is False
    assert status["eva"] == {"online": False, "error": "EVA down"}
    assert status["grin"]["online"] is False and status["grin"]["search_available"] is False


def test_database_status_survives_species_list_failure(monkeypatch):
    """Review finding 1: Ensembl down must not crash the status tool."""
    from src.adapters import grin_client
    from src.core import gene_search

    class OkFetcher:
        def get_json(self, url, params=None):
            return {"hitCount": 1, "entries": []}

    def boom():
        raise RuntimeError("Ensembl REST down")

    install("ebi_search", OkFetcher())
    monkeypatch.setattr(gene_search, "plant_species", boom)
    install("eva", FakeEVA([study(1, "x", "y")]))
    monkeypatch.setattr(grin_client, "get_grin_client", boom)
    status = AgBioDataMCP().get_database_status()["databases"]
    assert status["ebi_search"]["online"] is True
    assert status["ensembl_plants"]["online"] is False


def test_search_genes_reports_species_list_failure(monkeypatch):
    from src.core import gene_search

    def boom():
        raise RuntimeError("Ensembl REST down")

    monkeypatch.setattr(gene_search, "plant_species", boom)
    result = gene_search.search_genes("DREB1", organism="soybean")
    assert result["success"] is False and result["source"] == gene_search.SOURCE


@pytest.mark.parametrize("bad", ["../../info/ping", "X?expand=1&", "a/b", "", "AT1G..65480", "#x"])
def test_malformed_gene_ids_rejected_before_any_request(bad):
    fake = FakeEnsembl(gene=GENE)
    install("ensembl", fake)
    app = AgBioDataMCP()
    assert app.lookup_gene(bad)["success"] is False
    assert app.find_orthologs(bad)["success"] is False
    assert fake.calls == []


def test_ensembl_client_refuses_path_tricks():
    from src.adapters.ensembl_client import EnsemblAPIError, EnsemblPlantsClient

    client = EnsemblPlantsClient()
    for endpoint in ["lookup/id/../../info/ping", "lookup/id/X?expand=1", "lookup/id/X#y"]:
        with pytest.raises(EnsemblAPIError):
            client._make_request(endpoint)


def test_unknown_target_species_rejected(monkeypatch):
    """Review finding 9: species resolved like search_genes; unknown names rejected."""
    from src.core import gene_search

    monkeypatch.setattr(
        gene_search,
        "plant_species",
        lambda: [
            {
                "name": "triticum_aestivum",
                "display_name": "Triticum aestivum",
                "aliases": ["bread wheat"],
            },
            {"name": "glycine_max", "display_name": "Glycine max", "aliases": []},
        ],
    )
    fake = FakeEnsembl()
    install("ensembl", fake)
    result = AgBioDataMCP().find_orthologs("AT1G65480", target_species="nonsense plant")
    assert result["success"] is False and "Unknown target_species" in result["error"]
    from src.core.orthologs import resolve_species

    assert resolve_species("bread wheat") == "triticum_aestivum"
    assert resolve_species("G. max") == "glycine_max"


def test_unbalanced_quote_is_dropped():
    from src.core.gene_search import _sanitise

    assert '"' not in _sanitise('"drought tolerance')
    assert _sanitise('"heat shock" protein') == '"heat shock" protein'


def test_retry_policy_behaviour():
    """Review finding 2 / PR finding 3: read timeouts never retried; dropped
    connections and 502/504 retried once; POST never retried."""
    from urllib3.exceptions import MaxRetryError, ProtocolError, ReadTimeoutError

    from src.adapters._http_policy import polite_retry

    retry = polite_retry()
    with pytest.raises(ReadTimeoutError):  # re-raised as-is: surfaces as ReadTimeout
        retry.increment("GET", "/x", error=ReadTimeoutError(None, "/x", "timed out"))
    after_drop = retry.increment("GET", "/x", error=ProtocolError("Connection aborted."))
    with pytest.raises(MaxRetryError):
        after_drop.increment("GET", "/x", error=ProtocolError("again"))
    assert retry.is_retry("GET", 502) and retry.is_retry("GET", 504)
    assert not retry.is_retry("GET", 503) and not retry.is_retry("GET", 429)
    assert not retry.is_retry("POST", 502)


def test_every_integer_limit_is_bounded():
    """Review finding 4: every integer parameter in a tool schema has min and max."""
    for tool in AgBioDataMCP().tools:
        for name, prop in tool["inputSchema"]["properties"].items():
            if prop.get("type") == "integer":
                assert "minimum" in prop and "maximum" in prop, (tool["name"], name)


def test_server_does_not_import_stdout_logging():
    """stdout carries the MCP protocol; src/logging_config logs to stdout."""
    import subprocess
    import sys

    code = (
        "import sys, mcp_server; mcp_server.AgBioDataMCP(); "
        "print('src.logging_config' in sys.modules)"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_find_orthologs_resolves_each_species_once_and_outage_is_negative_cached(monkeypatch):
    """PR finding 2: no request storm for the species list during an outage."""
    from src.core import gene_search

    calls = []

    class DownEnsembl(FakeEnsembl):
        def get_species_list(self, division):
            calls.append(division)
            raise RuntimeError("Ensembl down")

        def get_homology(self, *a, **k):
            return []

    monkeypatch.setattr(gene_search, "_species_cache", None)
    monkeypatch.setattr(gene_search, "_species_failed_at", 0.0)
    install("ensembl", DownEnsembl())
    app = AgBioDataMCP()
    app.find_orthologs("AT1G65480", species="arabidopsis", target_species="rice")
    app.find_orthologs("AT1G65480", species="arabidopsis", target_species="rice")
    assert len(calls) == 1


def test_invalid_gene_id_handles_non_strings():
    from src.core.orthologs import invalid_gene_id

    assert invalid_gene_id(None)
    assert invalid_gene_id(" AT1G65480 ") is None


def test_variant_fallback_to_crop_is_flagged():
    install("eva", FakeEVA([study(1, "Panel", "Glycine max")]))
    result = AgBioDataMCP().search_variant_studies("soybean cultivars")
    assert result["count"] == 1 and "note" in result


@pytest.mark.parametrize(
    "query",
    [
        # Related species absent from EVA must not fall back to the crop.
        "Glycine soja",
        "Oryza glaberrima",
        "Triticum durum",
        "Zea mays subsp. parviglumis",
        "Arabidopsis lyrata",
        # Pests and diseases named after a crop are not crop studies.
        "soybean aphid",
        "corn earworm",
        "rice blast",
        "potato late blight",
        "sweet potato",
        "wild soybean",
    ],
)
def test_variant_no_crop_fallback_for_other_organisms(query):
    install(
        "eva",
        FakeEVA(
            [
                study(1, "Soy panel", "Glycine max"),
                study(2, "Rice panel", "Oryza sativa"),
                study(3, "Wheat panel", "Triticum aestivum"),
                study(4, "Maize panel", "Zea mays"),
                study(5, "Arabidopsis panel", "Arabidopsis thaliana"),
                study(6, "Potato panel", "Solanum tuberosum"),
            ]
        ),
    )
    result = AgBioDataMCP().search_variant_studies(query)
    assert result["success"] and result["studies"] == [] and "note" not in result


@pytest.mark.parametrize(
    "query", ["winter wheat", "wheat cultivars", "maize inbred lines", "Zea mays L. inbred lines"]
)
def test_variant_crop_fallback_for_same_crop(query):
    install("eva", FakeEVA([study(3, "Panel", "Triticum aestivum"), study(4, "Panel", "Zea mays")]))
    result = AgBioDataMCP().search_variant_studies(query)
    assert result["count"] == 1 and "note" in result


@pytest.mark.parametrize("limit", [None, "x", float("inf")])
def test_variant_bad_limit_is_an_error(limit):
    install("eva", FakeEVA([study(1, "Panel", "Glycine max")]))
    result = AgBioDataMCP().search_variant_studies("soybean", limit=limit)
    assert result["success"] is False and "limit" in result["error"]
