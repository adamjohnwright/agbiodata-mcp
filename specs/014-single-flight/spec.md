# Spec 014: Single-flight upstream requests

**Status**: Implemented · **Origin**: periodic review 2026-12-16, finding #11

## Problem

Tools run in worker threads (`anyio.to_thread`), so an MCP client can have
several calls in progress at once. When identical requests arrive together
before anything is cached, each one goes to the upstream: the Ensembl species
list, the EVA study list (a large download), EBI Search and UniProt queries,
Ensembl lookups, and `get_database_status` (which probes every upstream).
EBI services are struggling with bot traffic (spec 007); duplicate requests
from us add to it for no benefit.

## Requirements

- **FR-1** Concurrent identical requests send one upstream request; every
  caller gets its result.
- **FR-2** If that request fails, every waiting caller gets the same error.
  Failures are not remembered by single-flight itself (existing failure
  handling, e.g. the species-list retry delay, is unchanged).
- **FR-3** Different requests do not wait for each other.
- **FR-4** Covered: the EBI Search and UniProt fetcher, cached GETs in the
  Ensembl and EVA clients (this covers the EVA study list and all Ensembl
  lookups), the Ensembl species list, and `get_database_status`.
- **FR-5** POSTs and GETs with caching off in the Ensembl/EVA clients keep
  their own requests (no behaviour change).
- **FR-6** No change to tool names, schemas or results.

## Out of scope

Single-flight across processes; the legacy adapters (switched off, spec 009).
