"""Live tests for gene-ID handling and federated search. Run with: pytest -m live"""

import pytest

from mcp_server import AgBioDataMCP

pytestmark = pytest.mark.live


def test_lookup_soybean_dotted_id():
    result = AgBioDataMCP().lookup_gene("Glyma.06G202300")
    assert result.get("found") is True, result
    assert result["normalized_id"] == "GLYMA_06G202300"
    assert result["gene"]["species"] == "glycine_max"


def test_federated_free_text_no_gene_lookups():
    result = AgBioDataMCP().federated_search("ATP synthase")
    assert result["detected"] == {"gene_id": None, "crop": None}
    assert "orthologs" not in result
    assert "ensembl" not in result["databases"]
    assert result["databases"]["genes"]["success"] is True


def test_federated_crop_query():
    result = AgBioDataMCP().federated_search("dehydration soybean")
    assert result["detected"]["crop"] == "glycine_max"
    genes = result["databases"]["genes"]
    assert genes["success"] is True and genes["count"] > 0, genes
    assert {g["ensembl_species"] for g in genes["genes"]} == {"glycine_max"}


def test_federated_gene_id():
    result = AgBioDataMCP().federated_search("AT1G65480")
    assert result["detected"] == {"gene_id": "AT1G65480", "crop": "arabidopsis_thaliana"}
    assert result["databases"]["ensembl"]["found"] is True
    assert result["orthologs"]["found"] is True
