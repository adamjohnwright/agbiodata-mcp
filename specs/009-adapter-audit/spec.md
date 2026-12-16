# Feature Specification: Adapter audit — switch off clients that can't return real data

**Feature Branch**: `009-adapter-audit`
**Created**: 2026-12-16
**Status**: Implemented

## Context

`src/adapters/` held 26 upstream clients (~100k lines), but only Ensembl, EVA
and GRIN were used by MCP tools. The rest are reachable through
`DatabaseAdapter` (used by the optional REST API and the expression/enrichment
tools). Project decision (2026-12-16): **use public APIs that need no
credentials**. Constitution I forbids presenting invented data as real.

A live audit (one or two calls per client through the client's own code,
2026-12-16) found:

| Verdict | Clients |
|---|---|
| Works, real data | uniprot, ncbi, livestock (Ensembl), planteome (term lookups) |
| Public API works, client parsing broken | faang, wheatis (FAIDARE), tripal (CottonGen), crop_ontology (search too heavy) |
| Needs login / API key | agroportal, pmn (BioCyc), brapi_client (Breedbase), t3 |
| Cloudflare bot check | intermine_client (SoyBase, MaizeMine), medicago |
| Endpoints gone / no API | agbase, animalqtldb, bar, graingenes, i5k, knowpulse, pulsedb, sgn |
| **Invents data** | phytozome (`get_gene` returns a stub record with no HTTP call) |

Generic adapters `intermine.py` and `brapi.py` (MPC-era) default to
**simulation mode** and nothing uses them.

## Decision

Maintainer, 2026-12-16: **don't throw out the work.** Clients that need a
login or are currently blocked may become usable later (credentials, a
changed endpoint, a bot-check allowance). So nothing is deleted; such
databases are *inactive*: kept in the repo and in `DatabaseAdapter`'s
routing, but switched off with a recorded reason.

## Requirements

- **FR-001**: `INACTIVE_DATABASES` in `database_adapter.py` lists each
  inactive database type with the audit's reason. Inactive databases are
  reported unsupported (`is_database_supported` false, absent from
  `get_supported_databases`) and return the existing "not supported" path
  (empty result, logged with the reason), never an exception.
- **FR-002**: `AGBIODATA_ENABLE` (comma-separated types) re-enables an
  inactive database, for use once credentials or a working endpoint exist.
- **FR-003**: No client may invent data: Phytozome `get_gene`, which returned
  a placeholder record without any HTTP call, now raises `PhytozomeAPIError`.
- **FR-004**: Docs (README, AGENTS.md) state what is active and inactive.
  The REST API's fallback database list no longer claims SoyBase works, and
  the SoyBase config entry is marked disabled.
- **FR-005**: Broken parsing in the still-active faang, wheatis, tripal and
  crop_ontology search clients is tracked in a follow-up spec (010).
- **FR-006**: Offline tests cover the inactive list, the override, that every
  client module is still importable, and the Phytozome change.

## Success Criteria

- **SC-001**: No routed code path returns Phytozome stubs; inactive databases
  say why instead of returning empty "no data" results.
- **SC-002**: Offline suite and live suite pass; MCP tool contract unchanged.
