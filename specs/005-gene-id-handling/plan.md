# Implementation Plan: Reliable gene-ID handling and federated search

**Branch**: `005-gene-id-handling` | **Date**: 2026-12-16 | **Spec**: [spec.md](spec.md)

## Summary

- `src/core/orthologs.py`: add `normalize_gene_id(gene_id) -> str`; used by
  `find_orthologs` (and so by expression expansion).
- `mcp_server.lookup_gene`: normalise, add `normalized_id`, better not-found message.
- New `src/core/federated.py` with `detect_crop(query)` and
  `federated_search(app, query)`; `AgBioDataMCP.federated_search` delegates.
  Uses `concurrent.futures.ThreadPoolExecutor` (tool methods are sync).

## Crop table

| words | Ensembl species | GRIN genus/species | EVA name |
|---|---|---|---|
| soybean, soy, soybeans, glycine | glycine_max | Glycine max | soybean |
| maize, corn, zea | zea_mays | Zea mays | maize |
| wheat, triticum | triticum_aestivum | Triticum aestivum | wheat |
| rice, oryza | oryza_sativa | Oryza sativa | rice |
| sorghum | sorghum_bicolor | Sorghum bicolor | sorghum |
| barley, hordeum | hordeum_vulgare | Hordeum vulgare | barley |
| tomato, tomatoes | solanum_lycopersicum | Solanum lycopersicum | tomato |
| potato, potatoes | solanum_tuberosum | Solanum tuberosum | potato |
| arabidopsis | arabidopsis_thaliana | Arabidopsis thaliana | arabidopsis |

For a gene ID, the crop comes from `infer_species`.

## Constitution Check

| Principle | Status |
|-----------|--------|
| I. Real data | ✅ ID normalisation is a spelling conversion, not a mapping table |
| II. MCP contract | ✅ No schema changes; output gains `detected`, `normalized_id` |
| III. Offline tests | ✅ Tool methods stubbed |
| IV. Fail soft | ✅ Per-source isolation |
| VI. Simplicity | ✅ |

## Complexity Tracking

None.
