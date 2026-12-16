# Tasks: Polite, cached access to EBI and Ensembl

## Phase 1: Tests first

- [x] T001 `tests/test_upstream.py`: PoliteFetcher.get_json caches, sets User-Agent, trips cooldown on 429 and fails fast, 503 without Retry-After does not trip cooldown; retry policy (1 retry, 502/504 only); shared clients are singletons; Ensembl client cooldown + bounded cache; EVA study list fetched once for repeated search_variant_studies

## Phase 2: Implementation

- [x] T002 Ensembl client: config defaults, retry policy, cooldown, bounded cache
- [x] T003 EVA client: same
- [x] T004 `src/core/upstream.py`
- [x] T005 `gene_search.py`, `orthologs.py` use shared access
- [x] T006 `mcp_server.py`: no sys.path hacks/bare imports; shared clients; status cached 5 min

## Phase 3: Verification

- [x] T007 Live suite; count upstream requests for repeated calls
- [x] T008 Suite on 3.10/3.12; CI green

## Verification notes

- Offline: 308 passed on Python 3.12 and 3.10 (20 new in `tests/test_upstream.py`).
- Live: 18 passed. Request count for 3 rounds of search_genes, find_orthologs,
  lookup_gene, search_variant_studies and get_database_status: round 1 made
  7 upstream requests (3 Ensembl, 3 EBI, 1 GRIN); rounds 2 and 3 made none.
