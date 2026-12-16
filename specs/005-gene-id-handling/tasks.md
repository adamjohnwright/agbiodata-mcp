# Tasks: Reliable gene-ID handling and federated search

## Phase 1: Tests first

- [x] T001 `tests/test_federated.py`: detect_crop (whole words, removal, no false positives), gene-ID detection, calls made per query type, concurrency (two slow stubs overlap), failure isolation
- [x] T002 `tests/test_orthologs.py`: normalize_gene_id cases; find_orthologs uses normalised ID

## Phase 2: Implementation

- [x] T003 `normalize_gene_id` in `src/core/orthologs.py`; use in `find_orthologs`
- [x] T004 `lookup_gene`: normalise, `normalized_id`, helpful not-found message
- [x] T005 `src/core/federated.py`; `AgBioDataMCP.federated_search` delegates

## Phase 3: Verification

- [x] T006 Live: lookup_gene("Glyma.06G202300") found; federated_search("ATP synthase") makes no ID lookups; "drought tolerance soybean" searches soybean
- [x] T007 Suite on 3.10/3.12; CI green
