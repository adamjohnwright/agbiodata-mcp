"""search_germplasm returns an honest 'unavailable' result with links."""

import time

from mcp_server import AgBioDataMCP
from src.core.germplasm import germplasm_unavailable


def test_shape_and_links():
    result = germplasm_unavailable("Zea", "mays")
    assert result["success"] is False
    assert result["available"] is False
    assert "accessions" not in result
    assert "GRIN" in result["error"]
    assert result["links"] == {
        "grin_taxonomy": "https://npgsweb.ars-grin.gov/gringlobal/taxon/taxonomysearch?t=Zea+mays",
        "grin_search": "https://npgsweb.ars-grin.gov/gringlobal/search",
    }


def test_genus_only_and_encoding():
    links = germplasm_unavailable(" Glycine ", None)["links"]
    assert links["grin_taxonomy"].endswith("?t=Glycine")
    odd = germplasm_unavailable("Zea", "mays & co")["links"]["grin_taxonomy"]
    assert odd.endswith("?t=Zea+mays+%26+co")


def test_tool_is_instant_and_offline():
    # The autouse conftest fixture blocks sockets, so any network call would fail.
    start = time.monotonic()
    result = AgBioDataMCP().search_germplasm("Zea", "mays", limit=3)
    assert time.monotonic() - start < 0.05
    assert result["available"] is False
    assert "accessions" not in result
