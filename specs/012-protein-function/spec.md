# Spec 012: Protein function for a gene (UniProtKB)

**Branch**: `012-protein-function` | **Status**: Implemented

## Why

Gene tools return IDs, locations and one-line descriptions. Researchers next ask
"what does this gene's protein do?". UniProtKB holds curated function text, GO
terms and keywords, has a public REST API with no credentials, and links its
entries to Ensembl Plants gene IDs.

## User stories

1. As an LLM user, given a plant gene ID (`AT1G01010`, `GLYMA_06G202300` or
   `Glyma.06G202300`, `Zm00001eb000010`, `TraesCS1A02G000100`, `Os01g0100100`,
   `Solyc01g005000.3`), I get the UniProtKB protein entries for that gene: name,
   whether reviewed (Swiss-Prot) or not (TrEMBL), function text, GO terms by
   aspect, keywords, organism, and a link to the entry.
2. When UniProt has no entry for the gene, I am told so plainly (not an error).
3. When UniProt is down, slow or rate-limits us, I get `success: false` with an
   error, not a crash and not "no results".

## Requirements

- **FR-1** Only return entries that UniProt itself links to the gene ID: the
  Ensembl Plants/Gramene `GeneId`, the gene name, synonyms, ordered locus names
  or ORF names must equal the ID (case-insensitive). Full-text hits that only
  mention the ID elsewhere are dropped (constitution I).
- **FR-2** Reviewed entries first, then by annotation score.
- **FR-3** Invalid IDs are rejected before any request; soybean dotted IDs are
  normalised as in `lookup_gene`.
- **FR-4** Politeness (spec 007): one request per call, a shared client with a
  24 h cache, request spacing, host back-off on 429, a timeout, restricted
  `fields` to keep responses small.
- **FR-5** `limit` 1–20, default 5.
- **FR-6** Unverified-but-returned hits are reported as a count, so an empty
  result is explainable.

## Out of scope

Protein sequences, UniProt free-text search by function, federated search
integration, a UniProt probe in `get_database_status` (each adds requests;
follow-ups if wanted).
