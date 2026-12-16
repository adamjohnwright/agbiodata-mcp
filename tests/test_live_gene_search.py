"""Live gene search / organism list tests. Run with: pytest -m live"""

import pytest

from mcp_server import AgBioDataMCP

pytestmark = pytest.mark.live


def test_dreb1_in_soybean():
    result = AgBioDataMCP().search_genes("DREB1", organism="soybean")
    assert result["success"] is True, result
    assert "GLYMA_14G084700" in [g["id"] for g in result["genes"]]


def test_flowering_locus_t_in_arabidopsis():
    result = AgBioDataMCP().search_genes('"flowering locus T"', organism="A. thaliana")
    assert "AT1G65480" in [g["id"] for g in result["genes"]], result


def test_all_plants_search():
    result = AgBioDataMCP().search_genes("starch synthase", limit=5)
    assert result["success"] is True and result["count"] == 5


def test_list_organisms_wheat():
    result = AgBioDataMCP().list_organisms("wheat")
    names = [o["name"] for o in result["organisms"]]
    assert "triticum_aestivum" in names


def test_status_reports_ebi_search_online():
    status = AgBioDataMCP().get_database_status()["databases"]
    assert status["ebi_search"]["online"] is True
    assert "soybase" not in status
