# Feature Specification: Reliable gene-ID handling and federated search

**Feature Branch**: `005-gene-id-handling`
**Created**: 2026-12-16
**Status**: Implemented
**Input**: "Normalise common gene ID spellings; federated_search detects gene IDs and crops reliably and queries sources in parallel"

## Background

Observed with live calls:
- `lookup_gene("Glyma.06G202300")` took 25 s and answered "not found". Soybean IDs are
  usually written `Glyma.06G202300` (SoyBase, literature) but Ensembl Plants'
  soybean assembly uses `GLYMA_06G202300` for the same gene.
- `federated_search("ATP synthase")` treated the text as a gene ID because it
  starts with "AT" (also "OS…", "ZM…"), spending 27 s on two doomed lookups.
- Crop detection uses substrings (`'soy' in query`), and the crop word is left
  in the gene-search text, so "drought tolerance soybean" searches all plants
  for the literal word "soybean".
- Sources are queried one after another, so the slowest calls add up.
- `federated_search` has no tests.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Common soybean ID spellings work (Priority: P1)

**Acceptance Scenarios**:

1. **Given** `Glyma.06G202300`, **When** `lookup_gene` or `find_orthologs` is called, **Then** it is looked up as `GLYMA_06G202300` and the response notes the normalised ID.
2. **Given** an ID Ensembl doesn't know, **When** looked up, **Then** the message gives example ID formats.

### User Story 2 - Federated search does the right lookups (Priority: P1)

**Acceptance Scenarios**:

1. **Given** free text starting with "AT"/"Os"/"Zm" (e.g. "ATP synthase", "osmotic stress"), **When** searched, **Then** no gene-ID lookup or ortholog search is made.
2. **Given** a real gene ID (e.g. `AT1G65480`), **When** searched, **Then** Ensembl lookup and orthologs are included.
3. **Given** text naming a crop ("drought tolerance soybean"), **When** searched, **Then** genes are searched in that crop for the remaining words, and GRIN/EVA use that crop.
4. **Given** text with a crop-like substring inside another word (e.g. "cornea", "price"), **When** searched, **Then** no crop is detected.

### User Story 3 - Federated search is as fast as its slowest source (Priority: P2)

**Acceptance Scenarios**:

1. **Given** several sources, **When** searched, **Then** they are queried concurrently.
2. **Given** one source raises, **When** searched, **Then** the others' results are still returned and the failing one reports its error.

## Requirements *(mandatory)*

- **FR-001**: Soybean IDs `Glyma.NNGNNNNNN` MUST be normalised to `GLYMA_NNGNNNNNN` for Ensembl calls; responses include `normalized_id` when changed.
- **FR-002**: Gene-ID detection in `federated_search` MUST use the strict species ID patterns (spec 003), not prefix checks.
- **FR-003**: Crop detection MUST match whole words for: soybean/soy/glycine, maize/corn/zea, wheat/triticum, rice/oryza, sorghum, barley/hordeum, tomato, potato, arabidopsis.
- **FR-004**: When a crop is detected, gene search MUST be restricted to it and the crop words removed from the search text (if any words remain).
- **FR-005**: Federated sources MUST run concurrently; per-source failures MUST be isolated.
- **FR-006**: Output keys of `federated_search` keep their current shape (`query`, `databases`, optional `orthologs`), adding `detected` (gene ID / crop).
- **FR-007**: Offline tests cover detection, normalisation, concurrency and isolation.

## Success Criteria *(mandatory)*

- **SC-001**: `lookup_gene("Glyma.06G202300")` finds the gene (was not found).
- **SC-002**: `federated_search("ATP synthase")` makes 0 gene-ID lookups (was 2, 27 s).
- **SC-003**: `federated_search` wall time ≈ slowest single source, not the sum.

## Assumptions

- GRIN germplasm results are still unreliable (spec 006 addresses that); this feature only changes which crop is passed to it.
