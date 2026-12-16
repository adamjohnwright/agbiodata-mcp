# Feature Specification: Fix the public-API clients that returned no data

**Feature Branch**: `010-fix-public-clients`
**Created**: 2026-12-16
**Status**: Implemented

## Context

The spec 009 audit found four clients whose public, no-login APIs work but
whose code returned empty results (which read as "no data") or static data:

| Client | Problem found |
|---|---|
| FAANG | Search posted to `_search` (no trailing slash): HTML error page. Get-by-id read `_source` at the top level but records sit in `hits.hits[]`. `size`/`from` in the body are ignored. Parsers crashed on null or plain-string fields. |
| WheatIS/FAIDARE | Sent `q` (ignored; the parameter is `query`), read `results` (the key is `content`), so every search returned 0. |
| Tripal (CottonGen) | Called `content/gene`; the API is `content/v0.1/Gene`. Error bodies (HTTP 200 `{"error": ...}`) were parsed as data. Pages are 1-based on the server. |
| Crop Ontology | `search_terms` without an ontology downloaded every ontology (~70 slow requests, timed out). `CROP_ONTOLOGIES` and the crop-name lookup had **wrong IDs** (e.g. CO_320 labelled Banana; it is Rice). `get_ontology_list`/`get_ontology_statistics` fell back to that static table, so wrong names were shown as live data. |

## Requirements

- **FR-001**: Each client returns real records from its API for a known query.
- **FR-002**: API errors surface as client exceptions, not empty results or
  error objects parsed as data.
- **FR-003**: No static fallback presented as live data (Crop Ontology).
- **FR-004**: Static reference tables match the source (Crop Ontology IDs
  checked against `cropontology.org/ontos_stats`).
- **FR-005**: Politeness (spec 007): Crop Ontology at most one retry, 24 h
  cache, `search_terms` requires `ontology_id`.
- **FR-006**: Offline tests for each fix; live tests marked `live`.

## Success Criteria

- **SC-001**: Live: FAANG cattle search, FAIDARE "Hd3a", CottonGen gene
  `Gohir.A01G000100` lookup and the Crop Ontology list all return real data.
