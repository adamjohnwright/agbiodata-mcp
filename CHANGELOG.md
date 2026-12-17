# Changelog

Changes to the MCP tools (names, arguments, descriptions, results) are a
public contract (constitution II) and are listed here. Internal changes are
summarised; see `specs/` and `docs/reviews/` for detail.

## Unreleased (0.2.0), changes since the initial import

### Tools
- **All tools**: descriptions rewritten to say what each tool really returns.
  Arguments are checked against the JSON schema; a bad argument or unknown
  tool gives an MCP error result (`isError: true`) with a plain-text message.
  Served through the official MCP Python SDK (spec 002).
- **Added `get_protein_function(gene_id, limit=5)`** (limit 1–20): protein
  name, function, GO terms and keywords from UniProtKB entries linked to the
  gene ID (spec 012).
- **`search_genes(query, organism, limit=10)`** (limit 1–100): EBI Search
  across all Ensembl Plants genomes (spec 004). **Breaking**: leaving out
  `organism` now searches all plants; it used to default to soybean
  (`"G. max"`).
- **`lookup_gene(gene_id)`**: results add `found` (`false` with a message
  for an unknown ID) and `normalized_id` when the ID was normalised; an
  invalid ID is `success: false` (spec 005).
- **`find_orthologs(gene_id, species, target_species, limit=20)`** (limit
  1–500): real Ensembl Compara orthologs; new optional `species`,
  `target_species` and `limit`; gene IDs normalised as in `lookup_gene`
  (specs 003, 005).
- **`search_germplasm(genus, species, limit=10)`** (limit 1–100): returns
  links to GRIN pages only; it no longer claims to list accessions (spec 006).
- **`search_variant_studies(species, limit=10)`** (limit 1–100): a crop name
  matches all of that crop's names, including the scientific one, as whole
  words; other queries are matched as given first (whole words, ignoring case
  and punctuation, against the recorded species, or the study name when EVA
  has none), falling back to the crop's names with a `note` only for
  same-crop qualifiers; an empty species is `success: false` (2026-12-16
  review fixes, spec 011).
- **`federated_search(query)`**: results report `success`, `sources_queried`,
  `sources_failed`, `sources_unavailable` and per-source `note`s; an empty
  query is rejected (spec 005, 2026-12-16 review fixes).
- **`get_database_status()`**: reports `ebi_search`, `ensembl_plants`, `eva`
  and `grin`; the result is cached for 5 minutes (specs 007, 011).
- **`list_organisms(filter)`**: lists Ensembl Plants genomes; optional
  `filter` (spec 004).

### Internal
- Quality gates harder to weaken: stricter warning filters and test checks,
  a warnings canary, coverage floors compared with `main`, read-only CI
  token (spec 017).
- Docker image runs the MCP server on stdio (`docker run -i --rm
  agbiodata-mcp`); no health check or restart loop polling upstreams. CI
  smoke-tests the installed package and the image (spec 016).
- REST API (`src/api/`) and web demo switched off, code kept: they start
  only with `AGBIODATA_ENABLE_UNSUPPORTED=1`; `/enrichment` and `/blast`
  answer 410 (spec 015).
- Concurrent identical upstream requests share one request (spec 014).
- Strict quality gates: ruff, `mypy --strict`, warnings as errors,
  `pip-audit`; shrink-only legacy baseline (spec 013).
- Test suite with coverage floors; periodic reviews in `docs/reviews/`
  (spec 011).
- Adapters for sources that need a login or no longer answer are switched
  off, code kept (spec 009).
- Polite upstream access: shared clients, long caches, host back-off on 429,
  one retry on gateway errors only (spec 007).
