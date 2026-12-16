# Implementation Plan: Real ortholog lookup

**Branch**: `003-real-orthologs` | **Date**: 2026-12-15 | **Spec**: [spec.md](spec.md)

## Summary

Add `src/core/orthologs.py` with `infer_species()`, `resolve_species_name()`
and `find_orthologs()` built on the existing `EnsemblPlantsClient.get_homology`.
`mcp_server.find_orthologs` delegates to it; `FederatedExpression` uses it for
1:1 expansion. Remove invented default mappings from `IDMapper`.

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ Core purpose: replaces invented data with Ensembl Compara |
| II. MCP contract | ⚠️ Additive: three optional args; description corrected (it was false). Name and required args unchanged |
| III. Offline tests | ✅ Ensembl client mocked; live test added |
| IV. Fail soft | ✅ Not-found vs upstream error distinguished; client timeouts reused |
| VI. Simplicity | ✅ Thin wrapper on existing client |

## Key Decisions

1. **Source**: Ensembl REST homology endpoint, `compara=plants`,
   `type=orthologues`, `sequence=none` (keeps percent identity; condensed
   format drops it).
2. **Species inference** (regex on ID): `AT[1-5CM]G…`→arabidopsis_thaliana,
   `Zm00001…`→zea_mays, `TraesCS…`→triticum_aestivum, `Os\d\dg…`/`LOC_Os`→oryza_sativa,
   `Glyma…`/`GLYMA_`→glycine_max, `SORBI_`→sorghum_bicolor, `HORVU`→hordeum_vulgare,
   `Solyc`→solanum_lycopersicum. Otherwise the client's own lookup is used.
3. **Common names** for `target_species`: rice, maize/corn, soybean, wheat,
   arabidopsis, sorghum, barley, tomato, potato.
4. **Errors**: `EnsemblNotFoundError`/`EnsemblAPIError` containing "not found"
   → `found: false`; other `EnsemblError` → `success: false`.
5. **IDMapper**: delete `_load_known_mappings`; `load_defaults` kept as an
   accepted no-op for compatibility.

## Complexity Tracking

None.
