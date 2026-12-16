"""FederatedExpression ortholog expansion (ortholog lookup stubbed)."""

import src.core.orthologs as orthologs_module
from src.tools.expression import FederatedExpression


def fake_find_orthologs(gene_id, limit=20, **kwargs):
    table = {
        "Zm1": [("Os1", "ortholog_one2one"), ("Sb1", "ortholog_one2many")],
        "Zm2": [("Os1", "ortholog_one2one"), ("At2", "ortholog_one2one")],
    }
    if gene_id not in table:
        return {"success": True, "found": False}
    return {
        "success": True,
        "found": True,
        "orthologs": [{"gene_id": g, "type": t} for g, t in table[gene_id]],
    }


async def test_expansion_adds_one2one_orthologs_without_duplicates(monkeypatch):
    monkeypatch.setattr(orthologs_module, "find_orthologs", fake_find_orthologs)
    expression = FederatedExpression()

    expanded = await expression._expand_with_orthologs(
        {"DB_A": ["Zm1", "Zm2"], "DB_B": ["Zm1", "Unknown"]}
    )

    assert expanded == {
        "DB_A": ["Zm1", "Zm2", "Os1", "At2"],
        "DB_B": ["Zm1", "Unknown", "Os1"],
    }


async def test_compare_does_not_look_up_orthologs_by_default(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError("ortholog lookup should not run by default")

    monkeypatch.setattr(orthologs_module, "find_orthologs", fail)
    await FederatedExpression().compare(gene_ids=["Zm1"])
