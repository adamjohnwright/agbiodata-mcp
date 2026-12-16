# Feature Specification: Real ortholog lookup

**Feature Branch**: `003-real-orthologs`
**Created**: 2026-12-15
**Status**: Implemented
**Input**: "find_orthologs returns real orthologs from Ensembl Compara instead of a hard-coded table; FederatedExpression ortholog expansion uses them"

## Background

The `find_orthologs` MCP tool says it uses PANTHER, but it reads an in-memory
table seeded with a handful of invented mappings (a "DREB1_ORTHOGROUP" and
seven maize v5→v3 pairs). For essentially every real gene it answers
"No orthologs found … in PANTHER database", which is false: e.g. Arabidopsis
FT (`AT1G65480`) has 301 orthologs in Ensembl Compara. This violates
constitution principle I. `FederatedExpression(include_orthologs=True)`
silently does nothing for the same reason.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - A researcher finds orthologs of a real gene (Priority: P1)

A user asks "what are the rice and sorghum orthologs of maize gene
Zm00001eb001000?" and gets real orthologs with species, relationship type
and percent identity.

**Independent Test**: Call `find_orthologs` for real IDs from maize,
Arabidopsis, wheat, rice, soybean; results are non-empty and match Ensembl.

**Acceptance Scenarios**:

1. **Given** a real gene ID from a major crop, **When** `find_orthologs` is called, **Then** it returns orthologs from Ensembl Compara with species, type and percent identity, best matches first.
2. **Given** a target species (scientific or common name, e.g. "rice"), **When** called, **Then** only orthologs in that species are returned.
3. **Given** a gene with hundreds of orthologs, **When** called, **Then** a bounded list (default 20) is returned along with the total count and per-species counts.
4. **Given** an ID Ensembl doesn't know, **When** called, **Then** the result says it was not found in Ensembl Plants (not "PANTHER") and suggests the expected ID format.
5. **Given** Ensembl is unreachable, **When** called, **Then** a structured error is returned.

---

### User Story 2 - Answers come back quickly (Priority: P2)

For IDs whose species is evident from the ID (e.g. `AT…`, `Zm00001…`,
`TraesCS…`, `Os…`, `Glyma…`, `SORBI_…`, `HORVU…`), the tool does not need an
extra species lookup round-trip.

**Acceptance Scenarios**:

1. **Given** an ID with a recognised prefix, **When** called, **Then** only one upstream request is made.
2. **Given** the caller supplies `species`, **When** called, **Then** it is used directly.

---

### User Story 3 - Expression comparison can include orthologs (Priority: P3)

`FederatedExpression.compare(include_orthologs=True)` adds 1:1 orthologs
of the query genes.

**Acceptance Scenarios**:

1. **Given** `include_orthologs=True`, **When** compare runs, **Then** each database's gene list includes the genes' 1:1 orthologs (capped).
2. **Given** the default call, **When** compare runs, **Then** no ortholog lookups are made (default changes to `False`, matching today's effective behaviour).

### Edge Cases

- Gene IDs with version/transcript suffixes are passed as given; Ensembl resolves gene IDs.
- `federated_search` with a gene ID includes a short ortholog list (limit 10).
- The fabricated default mappings are removed from the ID mapper; mappings may still be registered explicitly.

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: `find_orthologs` MUST return orthologs from Ensembl Compara (plants), never from built-in invented data.
- **FR-002**: `find_orthologs` MUST accept optional `species`, `target_species` (scientific or common name) and `limit` arguments; `gene_id` remains the only required argument (additive, backwards-compatible schema change).
- **FR-003**: Results MUST include per-ortholog gene ID, species, relationship type and percent identity, sorted 1:1 first then by identity; plus total count and per-species counts.
- **FR-004**: The tool description MUST name Ensembl Compara as the source.
- **FR-005**: Species MUST be inferred from recognised ID prefixes without an extra request.
- **FR-006**: Unknown IDs → `found: false` with an accurate message; upstream failures → `success: false` with error.
- **FR-007**: The ID mapper MUST NOT ship invented default mappings.
- **FR-008**: `FederatedExpression` ortholog expansion MUST use real 1:1 orthologs when enabled and default to disabled.
- **FR-009**: All of the above MUST be covered by offline tests (HTTP mocked) and a live test.

## Success Criteria *(mandatory)*

- **SC-001**: `find_orthologs` returns ≥1 ortholog for real genes from Arabidopsis, maize, wheat, rice and sorghum (was 0 for all).
- **SC-002**: Typical response for a prefixed ID uses 1 upstream request (was 2, with the lookup taking up to 15s).
- **SC-003**: 0 invented mappings remain in shipped code.

## Assumptions

- Ensembl REST (`rest.ensembl.org`, `compara=plants`) is the ortholog source; PANTHER may be added later as a second source.
