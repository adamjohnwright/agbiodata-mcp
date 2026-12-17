# Changelog

Changes to the MCP tools (names, arguments, descriptions, results) are a
public contract (constitution II) and are listed here. Internal changes are
summarised; see `specs/` for detail.

## Unreleased (0.2.0)

### Tools
- Added `get_protein_function(gene_id, limit)`: protein name, function, GO
  terms and keywords from UniProtKB entries linked to a gene ID (spec 012).
- `search_variant_studies`: matches the recorded species literally first,
  then falls back to the crop's names with a `note`; an invalid `limit` is now
  `success: false` (spec 011).
- `search_germplasm` returns links to GRIN pages only; it no longer claims to
  list accessions (spec 006).
- `find_orthologs` returns real Ensembl Compara orthologs; optional
  `target_species` and `limit` (spec 003).
- `search_genes` uses EBI Search across all Ensembl Plants genomes;
  `list_organisms` takes an optional `filter` (spec 004).
- `federated_search` reports `success`, `sources_queried` and
  `sources_failed`; an empty query is rejected (specs 005, 011).
- Integer arguments are bounded (min 1, max 100) (spec 011).
- Served through the official MCP Python SDK (spec 002).

### Internal
- Concurrent identical upstream requests share one request (spec 014).
- Strict quality gates: ruff, `mypy --strict`, warnings as errors,
  `pip-audit`; shrink-only legacy baseline (spec 013).
- Test suite with coverage floors; periodic reviews in `docs/reviews/`
  (spec 011).
- Adapters for sources that need a login or no longer answer are switched
  off, code kept (spec 009).
- Polite upstream access: shared clients, long caches, host back-off on 429,
  one retry on gateway errors only (spec 007).
