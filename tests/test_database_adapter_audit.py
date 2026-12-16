"""Spec 009: databases whose clients can't return real data are switched off, not deleted."""

import importlib

import pytest

from src.adapters.database_adapter import (
    DATABASE_ADAPTERS,
    INACTIVE_DATABASES,
    DatabaseAdapter,
    DatabaseType,
    inactive_reason,
)

INACTIVE_NAMES = sorted(n for n, t in DATABASE_ADAPTERS.items() if t in INACTIVE_DATABASES)


def test_inactive_list_matches_audit():
    assert {t.value for t in INACTIVE_DATABASES} == {
        "intermine",
        "phytozome",
        "brapi",
        "sgn",
        "bar",
        "pmn",
        "graingenes",
        "agbase",
        "animalqtldb",
        "t3",
        "agroportal",
        "i5k",
        "pulsedb",
        "knowpulse",
    }
    assert "soybase" in INACTIVE_NAMES and "cassavabase" in INACTIVE_NAMES


@pytest.mark.parametrize("name", INACTIVE_NAMES)
def test_inactive_databases_report_unsupported_with_reason(name):
    adapter = DatabaseAdapter()
    assert inactive_reason(name)
    assert not adapter.is_database_supported(name)
    assert name not in adapter.get_supported_databases()
    assert adapter.get_go_terms("X1", database=name) == []
    assert adapter.get_gene("X1", database=name) is None
    assert adapter.search_genes("x", database=name) == []


def test_active_databases_still_supported():
    adapter = DatabaseAdapter()
    for name in ["ensembl", "ncbi", "uniprot", "planteome", "cottongen", "eva", "faang"]:
        assert inactive_reason(name) is None
        assert adapter.is_database_supported(name)


def test_env_override_reenables_a_database(monkeypatch):
    monkeypatch.setenv("AGBIODATA_ENABLE", "t3, brapi")
    adapter = DatabaseAdapter()
    assert adapter.is_database_supported("t3_wheat") or adapter.is_database_supported("t3")
    assert adapter.is_database_supported("cassavabase")
    assert not adapter.is_database_supported("soybase")


def test_every_client_module_is_kept_and_importable():
    for module in [
        "agbase_client",
        "agroportal_client",
        "animalqtldb_client",
        "bar_client",
        "brapi_client",
        "graingenes_client",
        "i5k_client",
        "intermine_client",
        "knowpulse_client",
        "medicago_client",
        "phytozome_client",
        "pmn_client",
        "pulsedb_client",
        "sgn_client",
        "t3_client",
    ]:
        importlib.import_module(f"src.adapters.{module}")


def test_phytozome_get_gene_no_longer_invents_a_record():
    from src.adapters.phytozome_client import PhytozomeAPIError, PhytozomeClient

    with pytest.raises(PhytozomeAPIError):
        PhytozomeClient().get_gene("AT1G65480")
