"""Offline tests for federated_search (tool methods stubbed)."""

import threading
import time

import pytest

from src.core.federated import detect_crop, federated_search


class RecordingApp:
    """Stand-in for AgBioDataMCP that records which tools were called."""

    def __init__(self, delay=0.0, fail=()):
        self.calls = []
        self.delay = delay
        self.fail = set(fail)
        self.lock = threading.Lock()

    def _record(self, name, **kwargs):
        with self.lock:
            self.calls.append((name, kwargs))
        time.sleep(self.delay)
        if name in self.fail:
            raise RuntimeError(f"{name} exploded")
        return {"success": True, "tool": name, **kwargs}

    def search_genes(self, query, organism=None, limit=10):
        return self._record("search_genes", query=query, organism=organism, limit=limit)

    def lookup_gene(self, gene_id):
        return self._record("lookup_gene", gene_id=gene_id)

    def find_orthologs(self, gene_id, limit=20):
        return self._record("find_orthologs", gene_id=gene_id, limit=limit)

    def search_germplasm(self, genus, species=None, limit=10):
        return self._record("search_germplasm", genus=genus, species=species, limit=limit)

    def search_variant_studies(self, species, limit=10):
        return self._record("search_variant_studies", species=species, limit=limit)

    def called(self, name):
        return [kw for n, kw in self.calls if n == name]


@pytest.mark.parametrize(
    "query,crop,remaining",
    [
        ("drought tolerance soybean", "glycine_max", "drought tolerance"),
        ("Soybean", "glycine_max", ""),
        ("starch synthase in corn", "zea_mays", "starch synthase in"),
        ("Rice blast resistance", "oryza_sativa", "blast resistance"),
        ("ATP synthase", None, "ATP synthase"),
        ("osmotic stress", None, "osmotic stress"),
        ("cornea opacity", None, "cornea opacity"),
        ("price elasticity", None, "price elasticity"),
    ],
)
def test_detect_crop(query, crop, remaining):
    detected, rest = detect_crop(query)
    assert (detected["ensembl"] if detected else None) == crop
    assert rest == remaining


def test_free_text_starting_with_at_makes_no_gene_id_calls():
    app = RecordingApp()
    result = federated_search(app, "ATP synthase")

    assert app.called("lookup_gene") == []
    assert app.called("find_orthologs") == []
    assert app.called("search_genes") == [{"query": "ATP synthase", "organism": None, "limit": 5}]
    assert result["detected"] == {"gene_id": None, "crop": None}
    assert "note" in result["databases"]["grin"]


def test_gene_id_triggers_lookup_orthologs_and_crop():
    app = RecordingApp()
    result = federated_search(app, "Zm00001eb001000")

    assert app.called("lookup_gene") == [{"gene_id": "Zm00001eb001000"}]
    assert app.called("find_orthologs") == [{"gene_id": "Zm00001eb001000", "limit": 10}]
    assert app.called("search_germplasm") == [{"genus": "Zea", "species": "mays", "limit": 5}]
    assert app.called("search_variant_studies") == [{"species": "maize", "limit": 5}]
    assert result["detected"] == {"gene_id": "Zm00001eb001000", "crop": "zea_mays"}
    assert result["orthologs"]["tool"] == "find_orthologs"
    assert result["databases"]["ensembl"]["tool"] == "lookup_gene"


def test_crop_word_restricts_gene_search_and_is_removed():
    app = RecordingApp()
    federated_search(app, "drought tolerance soybean")

    assert app.called("search_genes") == [
        {"query": "drought tolerance", "organism": "glycine_max", "limit": 5}
    ]
    assert app.called("search_germplasm") == [{"genus": "Glycine", "species": "max", "limit": 5}]


def test_crop_only_query_skips_gene_search():
    app = RecordingApp()
    result = federated_search(app, "soybean")
    assert app.called("search_genes") == []
    assert "note" in result["databases"]["genes"]


def test_sources_run_concurrently():
    app = RecordingApp(delay=0.5)
    start = time.monotonic()
    result = federated_search(app, "Zm00001eb001000")  # gene-ID path: 4 jobs
    assert time.monotonic() - start < 1.5
    assert sorted(result["sources_queried"]) == ["ensembl", "eva", "grin", "orthologs"]


def test_failed_sources_are_listed():
    """Review finding 8: callers can see which sources failed."""

    class App(RecordingApp):
        def search_variant_studies(self, *a, **k):
            raise RuntimeError("EVA down")

    result = federated_search(App(), "Zm00001eb001000")
    assert result["success"] is True
    assert "eva" in result["sources_failed"]
    assert "orthologs" not in result["sources_failed"]


def test_empty_query_rejected():
    result = federated_search(RecordingApp(), "   ")
    assert result == {"success": False, "error": "query is empty"}


def test_one_failing_source_is_isolated():
    app = RecordingApp(fail={"search_germplasm"})
    result = federated_search(app, "drought tolerance soybean")

    assert result["databases"]["grin"]["success"] is False
    assert "exploded" in result["databases"]["grin"]["error"]
    assert result["databases"]["genes"]["success"] is True
    assert result["databases"]["eva"]["success"] is True


def test_unavailable_sources_are_not_failures():
    """PR finding 4: germplasm is 'unavailable', not an outage."""

    class App(RecordingApp):
        def search_germplasm(self, *a, **k):
            return {"success": False, "available": False, "error": "unavailable"}

    result = federated_search(App(), "drought maize")
    assert "grin" in result["sources_unavailable"]
    assert "grin" not in result["sources_failed"]
    assert result["success"] is True


def test_all_sources_failing_sets_success_false():
    class App(RecordingApp):
        def _record(self, name, **kwargs):
            raise RuntimeError("down")

    result = federated_search(App(), "drought maize")
    assert result["success"] is False and result["sources_failed"]
