"""
Germplasm search status.

GRIN-Global's public site has no documented machine-readable search: its
search page is an ASP.NET WebForms form whose results only appear after a
stateful postback, and scraping it produced ID-shaped fragments of the page
rather than real accessions. Until a supported API is configured (e.g.
Genesys, which needs registered credentials), the tool returns links a
person can follow instead of results.
"""

from typing import Any, Dict, Optional
from urllib.parse import quote_plus

GRIN_BASE = "https://npgsweb.ars-grin.gov/gringlobal"


def germplasm_unavailable(genus: str, species: Optional[str] = None) -> Dict[str, Any]:
    """Explain that automated germplasm search is unavailable and link to GRIN."""
    taxon = " ".join(part.strip() for part in (genus, species or "") if part and part.strip())
    return {
        "success": False,
        "available": False,
        "taxon": taxon,
        "error": (
            "Automated germplasm search is not available: USDA GRIN-Global offers no public "
            "machine-readable search API. Use the links to search GRIN in a browser."
        ),
        "links": {
            "grin_taxonomy": f"{GRIN_BASE}/taxon/taxonomysearch?t={quote_plus(taxon)}",
            "grin_search": f"{GRIN_BASE}/search",
        },
    }
