# Implementation Plan: Gene search and organism list that work

**Branch**: `004-gene-search-ebi` | **Date**: 2026-12-16 | **Spec**: [spec.md](spec.md)

## Summary

New `src/core/gene_search.py`:
- `plant_species(client=None)` — cached Ensembl `info/species` (EnsemblPlants).
- `resolve_organism(name)` — common/scientific/Ensembl/abbreviated → Ensembl name, using `orthologs.resolve_species_name` plus the species list for `G. max`-style abbreviations.
- `search_genes(query, organism=None, limit=10, session=None)` — EBI Search
  `GET https://www.ebi.ac.uk/ebisearch/ws/rest/ensemblGenomes_gene` with
  `query=(<sanitised>) AND genomic_unit:plants` or `... AND system_name:<sp>`,
  `fields=name,description,species,system_name`, `size=limit`.
- `list_organisms(filter=None)`.

`mcp_server.py` delegates; descriptions updated; status checks EBI Search.

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ Replaces a dead source with a live, authoritative one |
| II. MCP contract | ⚠️ Names/required args unchanged; `organism` default now "all plants"; `list_organisms` gains optional `filter`; descriptions corrected |
| III. Offline tests | ✅ HTTP mocked via injected session |
| IV. Fail soft | ✅ 20 s timeout; errors structured |
| VI. Simplicity | ✅ ~150 lines, no new dependencies |

## Key Decisions

1. **Sanitising**: strip `: ( ) [ ] { } ^ ~ * ? \ / !` from user input; keep quotes for phrases; wrap in parentheses.
2. **Description cleanup**: remove trailing ` [Source:…]`.
3. **Abbreviations**: `^([A-Za-z])\.\s*([a-z]+)$` matched against species list names `<genus>_<epithet>`; prefer the exact reference (no strain suffix); error if none.
4. **Species cache**: module-level, per process.

## Complexity Tracking

None.
