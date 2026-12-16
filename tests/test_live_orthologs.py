"""Live ortholog lookups against Ensembl Compara. Run with: pytest -m live"""

import pytest

from mcp_server import AgBioDataMCP

pytestmark = pytest.mark.live


@pytest.mark.parametrize(
    "gene_id",
    ["AT1G65480", "Zm00001eb001000", "TraesCS5A02G391700", "Os01g0100100", "SORBI_3001G000100"],
)
def test_real_genes_have_orthologs(gene_id):
    result = AgBioDataMCP().find_orthologs(gene_id, limit=5)
    assert result["success"] is True, result
    assert result["found"] is True, result
    assert result["total_orthologs"] > 0
    assert 0 < len(result["orthologs"]) <= 5


def test_target_species_common_name():
    result = AgBioDataMCP().find_orthologs("Zm00001eb001000", target_species="rice")
    assert result["found"] is True, result
    assert {o["species"] for o in result["orthologs"]} == {"oryza_sativa"}


def test_unknown_gene_not_found():
    result = AgBioDataMCP().find_orthologs("NOTAREALGENE123", species="zea_mays")
    assert result["success"] is True
    assert result["found"] is False
