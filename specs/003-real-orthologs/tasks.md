# Tasks: Real ortholog lookup

**Input**: [spec.md](spec.md), [plan.md](plan.md)

## Phase 1: Tests first

- [x] T001 `tests/test_orthologs.py`: species inference table; common-name resolution; sorting/limit/species counts; target filter passed through; not-found vs error mapping; one upstream call for prefixed IDs (mocked client)

## Phase 2: US1 + US2 (P1/P2)

- [x] T002 `src/core/orthologs.py`: `infer_species`, `resolve_species_name`, `find_orthologs`
- [x] T003 `mcp_server.py`: `find_orthologs` delegates; schema adds optional `species`, `target_species`, `limit`; description names Ensembl Compara; `federated_search` uses limit 10
- [x] T004 `tests/test_mcp_server.py`: update listed-schema expectations if needed

## Phase 3: US3 (P3)

- [x] T005 `src/tools/expression.py`: `include_orthologs` default False; expansion via 1:1 orthologs (cap 10/gene)
- [x] T006 Offline test for expansion (mocked)

## Phase 4: Clean-up & verification

- [x] T007 `src/core/id_mapping.py`: remove invented default mappings; fix tests relying on them
- [x] T008 Live test: `find_orthologs` for AT1G65480, Zm00001eb001000, TraesCS5A02G391700 with target "rice"
- [x] T009 README tool table updated; full suite on 3.10 + 3.12; CI green
