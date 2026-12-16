"""Offline tests for ortholog lookup (Ensembl client mocked)."""

import pytest

from src.adapters.ensembl_client import (
    EnsemblAPIError,
    EnsemblConnectionError,
    EnsemblNotFoundError,
    HomologyResult,
)
from src.core.orthologs import (
    find_orthologs,
    infer_species,
    normalize_gene_id,
    resolve_species_name,
)


def hom(target_id, species, type_="ortholog_one2one", perc_id=50.0):
    return HomologyResult(
        id="",
        type=type_,
        source_id="Q",
        source_species="zea_mays",
        target_id=target_id,
        target_species=species,
        perc_id=perc_id,
    )


class FakeClient:
    def __init__(self, results=None, error=None):
        self.results = results or []
        self.error = error
        self.calls = []

    def get_homology(self, gene_id, **kwargs):
        self.calls.append((gene_id, kwargs))
        if self.error:
            raise self.error
        return self.results


@pytest.mark.parametrize(
    "gene_id,species",
    [
        ("AT1G65480", "arabidopsis_thaliana"),
        ("at1g65480", "arabidopsis_thaliana"),
        ("Zm00001eb001000", "zea_mays"),
        ("Zm00001d027230", "zea_mays"),
        ("TraesCS5A02G391700", "triticum_aestivum"),
        ("Os01g0100100", "oryza_sativa"),
        ("LOC_Os01g01010", "oryza_sativa"),
        ("Glyma.06G202300", "glycine_max"),
        ("GLYMA_06G202300", "glycine_max"),
        ("SORBI_3001G000100", "sorghum_bicolor"),
        ("HORVU.MOREX.r3.1HG0000030", "hordeum_vulgare"),
        ("Solyc01g005000", "solanum_lycopersicum"),
        ("BRCA1", None),
        ("ATP synthase", None),
    ],
)
def test_infer_species(gene_id, species):
    assert infer_species(gene_id) == species


@pytest.mark.parametrize(
    "name,expected",
    [
        ("rice", "oryza_sativa"),
        ("Corn", "zea_mays"),
        ("maize", "zea_mays"),
        ("soybean", "glycine_max"),
        ("Oryza sativa", "oryza_sativa"),
        ("sorghum_bicolor", "sorghum_bicolor"),
    ],
)
def test_resolve_species_name(name, expected):
    assert resolve_species_name(name) == expected


def test_prefixed_id_makes_one_request_with_inferred_species():
    client = FakeClient([hom("Os1", "oryza_sativa")])
    find_orthologs("Zm00001eb001000", client=client)

    assert len(client.calls) == 1
    gene_id, kwargs = client.calls[0]
    assert gene_id == "Zm00001eb001000"
    assert kwargs["species"] == "zea_mays"
    assert kwargs["homology_type"] == "orthologues"


def test_explicit_species_and_target_species_passed_through():
    client = FakeClient([])
    find_orthologs("X1", species="Zea mays", target_species="rice", client=client)

    _, kwargs = client.calls[0]
    assert kwargs["species"] == "zea_mays"
    assert kwargs["target_species"] == "oryza_sativa"


def test_sorted_one2one_first_then_identity_and_limited():
    client = FakeClient(
        [
            hom("A", "oryza_sativa", "ortholog_many2many", 90.0),
            hom("B", "oryza_sativa", "ortholog_one2one", 40.0),
            hom("C", "sorghum_bicolor", "ortholog_one2one", 80.0),
            hom("D", "sorghum_bicolor", "ortholog_one2many", 95.0),
        ]
    )
    result = find_orthologs("Zm00001eb001000", limit=3, client=client)

    assert result["success"] is True
    assert result["found"] is True
    assert result["source"].startswith("Ensembl Compara")
    assert result["source_species"] == "zea_mays"
    assert result["total_orthologs"] == 4
    assert result["returned"] == 3
    assert [o["gene_id"] for o in result["orthologs"]] == ["C", "B", "D"]
    assert result["orthologs"][0] == {
        "gene_id": "C",
        "species": "sorghum_bicolor",
        "type": "ortholog_one2one",
        "percent_identity": 80.0,
    }
    assert result["species_counts"] == {"oryza_sativa": 2, "sorghum_bicolor": 2}


def test_no_orthologs_is_found_false():
    result = find_orthologs("AT1G65480", client=FakeClient([]))
    assert result["success"] is True
    assert result["found"] is False
    assert "Ensembl" in result["message"]
    assert "PANTHER" not in result["message"]


@pytest.mark.parametrize(
    "error",
    [
        EnsemblNotFoundError("Resource not found: homology/id/x"),
        EnsemblAPIError("Bad request: ID 'FAKE1' not found", status_code=400),
    ],
)
def test_unknown_id_is_found_false(error):
    result = find_orthologs("FAKE1", client=FakeClient(error=error))
    assert result["success"] is True
    assert result["found"] is False
    assert "not found in Ensembl Plants" in result["message"]


def test_upstream_failure_is_structured_error():
    result = find_orthologs("AT1G65480", client=FakeClient(error=EnsemblConnectionError("timeout")))
    assert result["success"] is False
    assert "timeout" in result["error"]


@pytest.mark.parametrize(
    "raw,normalised",
    [
        ("Glyma.06G202300", "GLYMA_06G202300"),
        ("glyma.06g202300", "GLYMA_06G202300"),
        ("  GLYMA_06G202300 ", "GLYMA_06G202300"),
        ("AT1G65480", "AT1G65480"),
        ("Zm00001eb001000", "Zm00001eb001000"),
    ],
)
def test_normalize_gene_id(raw, normalised):
    assert normalize_gene_id(raw) == normalised


def test_find_orthologs_uses_normalised_id():
    client = FakeClient([hom("X", "zea_mays")])
    result = find_orthologs("Glyma.06G202300", client=client)
    gene_id, kwargs = client.calls[0]
    assert gene_id == "GLYMA_06G202300"
    assert kwargs["species"] == "glycine_max"
    assert result["normalized_id"] == "GLYMA_06G202300"
