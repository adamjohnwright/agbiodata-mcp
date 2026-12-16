# Plan: Spec 012

## Constitution check

- I Real data: entries verified against the gene ID (FR-1); no fallback data.
- II MCP contract: one new tool `get_protein_function`; no existing tool changes.
- III Offline tests: fake fetcher; live test marked `@pytest.mark.live`.
- IV Fail soft: `UpstreamBusy`, `requests.RequestException`, `ValueError` → `success: false`.
- V No secrets: UniProt REST is public.
- VI Simplicity: one module, no new dependency.

## Design

- `src/core/upstream.py`: `uniprot_fetcher()` — shared `PoliteFetcher`
  (24 h cache, 2 req/s, 30 s read timeout).
- `src/core/protein_function.py`: `get_protein_function(gene_id, limit)`.
  One GET to `https://rest.uniprot.org/uniprotkb/search` with
  `query="<id>"` (quoted: `:` is UniProt query syntax), `size=25`, `format=json`
  and a `fields` list (accession, id, reviewed, protein_name, gene_names,
  organism_name, organism_id, cc_function, go, keyword, xref_ensemblplants,
  xref_gramene, annotation_score, length). Verify, sort, trim, shape.
- `mcp_server.py`: tool schema + thin method; server instructions mention UniProt.
- README tool table.

## Why not `src/adapters/uniprot_client.py`

That 3.7k-line client (used by the optional REST API) has its own retry
strategy (retries on 429/5xx, read timeouts) that predates spec 007. The tool
uses the shared `PoliteFetcher` instead, like `search_genes`, so politeness
rules stay in one place. ~170 lines.
