# Tasks: Gene search and organism list that work

## Phase 1: Tests first

- [x] T001 `tests/test_gene_search.py`: query construction (plants vs species filter, sanitising), result parsing (description cleanup, fields), no-hit message, unresolvable organism error, upstream error, organism resolution incl. `G. max`, list_organisms filter (mocked HTTP)

## Phase 2: Implementation

- [x] T002 `src/core/gene_search.py`
- [x] T003 `mcp_server.py`: `search_genes`, `list_organisms` delegate; schemas/descriptions; `get_database_status` checks EBI Search
- [x] T004 `federated_search` uses new search (crop-aware organism filtering deferred to spec 005)

## Phase 3: Verification

- [x] T005 Live tests: DREB1 in soybean → GLYMA_14G084700; "flowering locus T" in Arabidopsis → AT1G65480; list_organisms("wheat")
- [x] T006 README tool table; suite on 3.10/3.12; CI green
