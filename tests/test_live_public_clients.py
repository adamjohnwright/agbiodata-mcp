"""Live checks for spec 010 (run with: pytest -m live). One or two requests each."""

import pytest

pytestmark = pytest.mark.live


def test_faang_search_cattle():
    from src.adapters.faang_client import get_faang_client

    result = get_faang_client().search_organisms(species="Bos taurus", size=3)
    assert result.total > 0 and len(result.items) == 3
    assert all(o.organism == "Bos taurus" for o in result.items)


def test_faidare_search():
    from src.adapters.wheatis_client import get_faidare_client

    result = get_faidare_client().search("Hd3a", page_size=3)
    assert result.total_count > 0 and len(result.results) == 3
    assert all(r.name for r in result.results)


def test_cottongen_gene_search_and_lookup():
    from src.adapters.tripal_client import get_cottongen_client

    client = get_cottongen_client()
    [hit] = client.search_features(name="Gohir.A01G000100")
    gene = client.get_gene(hit.feature_id)
    assert gene.name == "Gohir.A01G000100"


def test_crop_ontology_list_is_live():
    from src.adapters.crop_ontology_client import get_crop_ontology_client

    ontologies = {o.ontology_id: o for o in get_crop_ontology_client().get_ontology_list()}
    assert ontologies["CO_320"].name == "Rice"
    assert ontologies["CO_321"].trait_count > 0
