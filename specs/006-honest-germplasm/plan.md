# Implementation Plan: Honest germplasm search

**Branch**: `006-honest-germplasm` | **Date**: 2026-12-16 | **Spec**: [spec.md](spec.md)

## Summary

Replace `AgBioDataMCP.search_germplasm` body with a pure function
`src/core/germplasm.py:germplasm_unavailable(genus, species)` building the
explanation and links:
- `https://npgsweb.ars-grin.gov/gringlobal/taxon/taxonomysearch?t=<Genus>+<species>` (verified: plain GET returns the taxonomy page)
- `https://npgsweb.ars-grin.gov/gringlobal/search`

`get_database_status` adds `search_available: false` to GRIN.

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ Removes misleading pseudo-results |
| II. MCP contract | ✅ Name/schema unchanged; description made truthful |
| III. Offline tests | ✅ Pure function |
| VI. Simplicity | ✅ |

## Complexity Tracking

None.
