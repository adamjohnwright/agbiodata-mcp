# AgBioData MCP Server

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

**Model Context Protocol (MCP) Server for Agricultural Biological Databases**

## Overview

AgBioData MCP Server provides AI assistants like Claude with tools to query agricultural and biological databases. This enables researchers to use natural language to search for genes, orthologs, variant studies, and other biological data across multiple databases simultaneously.

## Features

- **Federated Search** - Search across multiple agricultural databases with a single query
- **Gene Search** - Find genes by name, symbol, or keyword in any Ensembl Plants genome
- **Gene Lookup** - Get detailed information about specific genes from Ensembl Plants
- **Ortholog Mapping** - Find orthologs across plant species using Ensembl Compara (species, 1:1 vs 1:many, percent identity)
- **Germplasm Links** - Links to USDA GRIN for a taxon (automated germplasm search is not currently available; see below)
- **Variant Studies** - Find SNP and GWAS studies in the European Variation Archive (EVA)
- **Cross-Database ID Mapping** - Automatically resolve gene IDs across naming schemes

## Supported Databases

Sources the MCP tools query live:

| Source | Used for | Coverage |
|--------|----------|----------|
| EBI Search (Ensembl Plants genes) | `search_genes` | All 267 Ensembl Plants genomes |
| Ensembl Plants REST | `lookup_gene`, `list_organisms` | All Ensembl Plants genomes |
| Ensembl Compara | `find_orthologs` | Plant gene trees |
| UniProtKB REST | `get_protein_function` | Entries UniProt links to the gene ID (many crop genes: unreviewed only) |
| USDA GRIN | `search_germplasm` | Links only (see note) |
| EVA | `search_variant_studies` | Multiple species |

`src/adapters/` also has clients used by the REST API (`src/api`, switched
off; see below).
Active: UniProt, NCBI E-utilities, Planteome, Tripal sites (CottonGen etc.),
Crop Ontology, FAIDARE/WheatIS, FAANG and Ensembl livestock genomes.

**Inactive** (code kept, not routed to): sources that need a login (Breedbase
BrAPI, T3, BioCyc/PMN, AgroPortal), block automated clients (SoyBase/MaizeGDB/
LIS InterMine) or whose endpoints no longer answer (AgBase, AnimalQTLdb, BAR,
GrainGenes, i5k, KnowPulse, PulseDB, SGN, Phytozome). See
`INACTIVE_DATABASES` in `src/adapters/database_adapter.py` for the reason per
source and `specs/009-adapter-audit` for the audit. To try one again (e.g.
with credentials), set `AGBIODATA_ENABLE=t3,brapi,...`.

**Germplasm:** USDA GRIN-Global has no public machine-readable search (its
search page is an ASP.NET form), so `search_germplasm` returns links rather than
accessions. [Genesys](https://www.genesys-pgr.org/documentation/brapi), which
includes NPGS accessions, has a BrAPI JSON API that needs registered API
credentials; wiring it in would restore live germplasm search.

## Installation

```bash
# Clone the repository
git clone https://github.com/adamjohnwright/agbiodata-mcp.git
cd agbiodata-mcp

# Install (Python 3.10+)
pip install -e .            # MCP server only
pip install -e ".[api]"     # + the switched-off REST API and web demo
```

## Usage

### As an MCP Server (for Claude Desktop)

Add to your Claude Desktop configuration (`claude_desktop_config.json`):

```json
{
  "mcpServers": {
    "agbiodata": {
      "command": "python",
      "args": ["/path/to/agbiodata-mcp/mcp_server.py"]
    }
  }
}
```

The server is built on the official [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk)
and works with any MCP client (protocol versions 2024-11-05 through 2026-07-28). All tools are
read-only. For Claude Code: `claude mcp add agbiodata -- python /path/to/agbiodata-mcp/mcp_server.py`.

Then ask Claude questions like:
- "Search for DREB1 drought tolerance genes in soybean"
- "What do we know about gene Zm00001eb000010?"
- "What variant studies exist for wheat?"

### REST API and web demo (switched off)

The REST API (`src/api/`) and the browser demo (`web_test_interface.py`) are
**unsupported and switched off** (spec 015): the 2026-12-17 review found
invented enrichment statistics, a bypassable rate limit, BLAST polling NCBI
far too often, a demo that no longer matches the tools, and no tests. The code
is kept. They refuse to start unless `AGBIODATA_ENABLE_UNSUPPORTED=1` is set,
and even then `/enrichment` and `/blast` answer 410. Use the MCP server.

### Docker

The image runs the MCP server on stdio (it does not listen on a port):

```bash
docker build -t agbiodata-mcp .
docker run -i --rm agbiodata-mcp     # MCP client config: "command": "docker", "args": ["run", "-i", "--rm", "agbiodata-mcp"]
```

### Direct Python Usage

```python
from mcp_server import AgBioDataMCP

mcp = AgBioDataMCP()

# Search for genes
result = mcp.search_genes("DREB1", organism="G. max")
print(result)

# Find orthologs
orthologs = mcp.find_orthologs("Zm00001eb001000")
print(orthologs)

# Federated search across all databases
results = mcp.federated_search("drought tolerance soybean")
print(results)
```

## Available Tools

| Tool | Description |
|------|-------------|
| `search_genes` | Search genes by symbol/keyword in all plants or one organism (EBI Search) |
| `lookup_gene` | Look up gene details in Ensembl Plants |
| `get_protein_function` | Protein name, function, GO terms and keywords for a gene ID (UniProtKB) |
| `find_orthologs` | Find orthologs in other plant species (Ensembl Compara); optional `target_species` (e.g. "rice") and `limit` |
| `search_germplasm` | Links to GRIN taxonomy/search pages for a taxon (no accession list) |
| `search_variant_studies` | Find variant studies in EVA |
| `federated_search` | Search all databases with one query |
| `get_database_status` | Check which databases are online |
| `list_organisms` | List Ensembl Plants genomes; optional `filter` |

## Architecture

```
┌─────────────────────────────────────────────────────────────┐
│                     Claude / AI Assistant                    │
│                    (Natural Language Queries)                │
└─────────────────────────────┬───────────────────────────────┘
                              │ MCP Protocol
                              ▼
┌─────────────────────────────────────────────────────────────┐
│                    AgBioData MCP Server                      │
│                                                              │
│  ┌─────────────┐  ┌─────────────┐  ┌─────────────────────┐  │
│  │ Tool Router │  │ ID Mapper   │  │ Result Formatter    │  │
│  └─────────────┘  │ (Compara)   │  └─────────────────────┘  │
│                   └─────────────┘                            │
└─────────────────────────────┬───────────────────────────────┘
                              │
        ┌─────────────────────┼─────────────────────┐
        ▼                     ▼                     ▼
┌───────────────┐    ┌───────────────┐    ┌───────────────┐
│  EBI Search   │    │ Ensembl Plants│    │     GRIN      │
│ (gene search) │    │ REST+Compara  │    │ (links only)  │
└───────────────┘    └───────────────┘    └───────────────┘
                              │
                              ▼
                     ┌───────────────┐
                     │      EVA      │
                     │  (Variants)   │
                     └───────────────┘
```

## Example Queries

### Search for drought tolerance genes
```
User: "Find genes related to drought tolerance in soybean"

Claude uses: search_genes("drought tolerance", organism="G. max")

Result: List of DREB, LEA, and other drought-responsive genes
```

### Cross-species gene lookup
```
User: "What's known about maize gene Zm00001eb001000 and its orthologs?"

Claude uses:
  1. lookup_gene("Zm00001eb001000")
  2. find_orthologs("Zm00001eb001000")

Result: Gene location, function, and ortholog IDs in soybean, wheat, rice
```

### Integrated research query
```
User: "I'm studying flowering time in wheat. What resources are available?"

Claude uses: federated_search("flowering time wheat")

Result: Genes from Ensembl Plants, GRIN links, variant studies from EVA
```

## Development

Contributors (human or AI agent): read [AGENTS.md](AGENTS.md) first. Non-trivial
changes follow the [Spec Kit](https://github.com/github/spec-kit) workflow, with
specs in `specs/` and project rules in `.specify/memory/constitution.md`.

```bash
pip install -e ".[test]"

# Run tests (offline; network access is blocked unless a test is marked live)
pytest

# Run live tests against the real databases
pytest -m live

# Run the MCP server
python main.py          # MCP server on stdio
# (main.py api / web: switched off, see "REST API and web demo")
```

## License

MIT License - see [LICENSE](LICENSE) file.

## Acknowledgments

- AgBioData Consortium for database access
- Ensembl Compara for ortholog data
- Anthropic for the Model Context Protocol specification
