# Feature Specification: Honest germplasm search

**Feature Branch**: `006-honest-germplasm`
**Created**: 2026-12-16
**Status**: Implemented
**Input**: "search_germplasm stops returning scraped junk and returns an honest unavailable result with GRIN links"

## Background

`search_germplasm("Zea", "mays", limit=3)` returned 49 "accessions" such as
`G 4`, `PI 5`, `W 05`, all with taxon "Unknown", and nearly the same list for
*Glycine*. The GRIN client regex-scrapes GRIN's search page, but that page is
an ASP.NET WebForms form whose results only appear after a stateful postback;
a plain request returns the empty form, and the regex matches ID-shaped
fragments of the page. These are not real search results, which violates
constitution principle I and could mislead researchers ordering germplasm.

No documented public machine-readable GRIN search API was found.
Genesys (which aggregates NPGS/GRIN accessions) has a BrAPI/JSON API but
requires registered OAuth client credentials (anonymous calls return 401).

## User Scenarios & Testing *(mandatory)*

### User Story 1 - No fabricated-looking results (Priority: P1)

**Acceptance Scenarios**:

1. **Given** any genus/species, **When** `search_germplasm` is called, **Then** it returns `success: false` with an explanation that automated GRIN search is unavailable, and no accession list.
2. **Given** a genus (and optionally species), **When** called, **Then** the result includes a working link to GRIN's taxonomy page for that taxon and to GRIN's search page, so a person can continue manually.
3. **Given** the call, **When** made, **Then** no network request is made (instant).

### User Story 2 - The model knows before calling (Priority: P2)

1. **Given** `tools/list`, **When** read, **Then** the `search_germplasm` description says it currently returns links only.

### User Story 3 - Status is accurate (Priority: P3)

1. **Given** `get_database_status`, **When** run, **Then** GRIN shows whether the site is up and that automated search is unavailable.

## Requirements *(mandatory)*

- **FR-001**: `search_germplasm` MUST NOT return accession lists derived from the HTML scraper.
- **FR-002**: It MUST return `success: false`, `available: false`, an `error` explanation, and `links` (taxonomy URL for the taxon, GRIN search URL).
- **FR-003**: Tool name and input schema MUST remain unchanged; description updated.
- **FR-004**: `federated_search` passes the result through unchanged (no network cost).
- **FR-005**: `get_database_status` reports `grin: {online, search_available: false}`.
- **FR-006**: README states the limitation and how it could be lifted (Genesys API credentials).

## Success Criteria *(mandatory)*

- **SC-001**: 0 junk accession IDs returned (was 49 per call).
- **SC-002**: `search_germplasm` responds in < 10 ms.

## Assumptions

- Re-enabling live germplasm search (e.g. via Genesys with credentials) is a separate feature needing a maintainer decision.
- The GRIN client in `src/adapters/` is left in place but no longer used by MCP tools.
