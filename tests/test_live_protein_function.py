"""Live UniProt checks for get_protein_function (spec 012). Run with -m live."""

import pytest

from src.core.protein_function import get_protein_function

pytestmark = pytest.mark.live


@pytest.mark.parametrize(
    "gene_id, accession",
    [
        ("AT1G01010", "Q0WV96"),  # reviewed NAC001
        ("Glyma.06G202300", None),
        ("Zm00001eb000010", None),
        ("TraesCS1A02G000100", None),
        ("Solyc01g005000", None),  # UniProt has it as Solyc01g005000.3
    ],
)
def test_linked_entries(gene_id, accession):
    result = get_protein_function(gene_id)
    assert result["success"] is True, result
    assert result["count"] >= 1
    if accession:
        assert result["proteins"][0]["accession"] == accession
        assert result["proteins"][0]["reviewed"] is True
        assert result["proteins"][0]["function"]


def test_unknown_gene():
    result = get_protein_function("AT9G99999")
    assert result["success"] is True and result["count"] == 0


def test_gene_symbol_is_not_treated_as_a_gene_id():
    # Review finding: a symbol matched proteins from many species, incl. fungi.
    result = get_protein_function("PHYB")
    assert result["success"] is True and result["count"] == 0
