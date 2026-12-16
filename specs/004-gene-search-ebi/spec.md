# Feature Specification: Gene search and organism list that work

**Feature Branch**: `004-gene-search-ebi`
**Created**: 2026-12-16
**Status**: Implemented
**Input**: "search_genes and list_organisms use EBI Search and Ensembl Plants instead of SoyBase, which blocks automated clients"

## Background

`search_genes` and `list_organisms` query SoyBase's GlycineMine at
`mines.legumeinfo.org`. That whole host now serves a Cloudflare browser
challenge (`cf-mitigated: challenge`, HTTP 403) to every non-browser client,
so both tools fail on every call, and `federated_search` reports a SoyBase
error for every query. Working around a bot challenge is not acceptable.
`search_genes` was also soybean-only despite claiming to search
"agricultural databases".

EBI Search (`ensemblGenomes_gene` domain) indexes all Ensembl Plants genes
with free-text search over names, symbols and descriptions, filterable to
plants (`genomic_unit:plants`) or one species (`system_name:<species>`),
answering in ~1 s. Ensembl REST `info/species` lists the 267 plant genomes.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Find genes by name or keyword in any crop (Priority: P1)

A researcher asks "find DREB genes in soybean" or "starch synthase genes in
maize" and gets real Ensembl Plants gene IDs with names and descriptions,
which can be passed straight to `lookup_gene` and `find_orthologs`.

**Acceptance Scenarios**:

1. **Given** a symbol (e.g. DREB1), **When** searched with no organism, **Then** matching genes across plant species are returned.
2. **Given** an organism as common name, scientific name, Ensembl name or abbreviation ("soybean", "Glycine max", "glycine_max", "G. max"), **When** searched, **Then** only that species' genes are returned.
3. **Given** a keyword phrase (e.g. "flowering locus T"), **When** searched, **Then** genes whose name/description match are returned.
4. **Given** no matches, **When** searched, **Then** `count: 0` with a helpful message (not an error).
5. **Given** an organism that can't be resolved, **When** searched, **Then** a clear error says so.

### User Story 2 - See which species are available (Priority: P2)

**Acceptance Scenarios**:

1. **Given** no filter, **When** `list_organisms` runs, **Then** all Ensembl Plants genomes are listed (name, display name, common name, taxon ID, assembly).
2. **Given** a filter (e.g. "wheat"), **When** run, **Then** only matching genomes are listed.

### User Story 3 - Status reflects the sources actually used (Priority: P3)

`get_database_status` reports EBI Search instead of SoyBase.

### Edge Cases

- Characters with meaning in the search syntax (`:`, brackets, etc.) in user input must not cause errors.
- `limit` is bounded (1–100).
- `federated_search` uses the new gene search.

## Requirements *(mandatory)*

- **FR-001**: `search_genes` MUST use EBI Search over Ensembl Plants genes; no SoyBase dependency.
- **FR-002**: `organism` MUST be optional (default: all plants) and accept common, scientific, Ensembl and abbreviated names.
- **FR-003**: Each result MUST include gene ID, symbol (if any), description (source annotation stripped), species and Ensembl species name.
- **FR-004**: Results MUST include `total_hits` and `source`.
- **FR-005**: `list_organisms` MUST list Ensembl Plants genomes, with an optional text filter (additive schema change).
- **FR-006**: Tool descriptions MUST state the real sources.
- **FR-007**: `get_database_status` MUST check EBI Search instead of SoyBase.
- **FR-008**: Offline tests (HTTP mocked) and live tests cover the above.

## Success Criteria *(mandatory)*

- **SC-001**: `search_genes` and `list_organisms` succeed (were failing 100% of calls).
- **SC-002**: `search_genes("DREB1", organism="soybean")` returns GLYMA_14G084700.
- **SC-003**: Typical search answers in under 3 s.

## Assumptions

- `organism` default changes from soybean to all plants; the old default only "worked" when SoyBase was reachable, and all-plant search is the more useful default for the tool's stated purpose.
- The SoyBase InterMine client stays in `src/adapters/` (unused by the MCP tools) in case access is restored.
