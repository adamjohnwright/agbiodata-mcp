#!/usr/bin/env python3
"""
AgBioData MCP Server

Model Context Protocol server that exposes agricultural database tools to LLMs.

This allows Claude and other MCP-compatible models to:
- Search for genes across multiple databases
- Find germplasm resources
- Look up variant studies
- Find orthologs across plant species (Ensembl Compara)
- Query federated agricultural databases

Run with:
    python mcp_server.py

Configure in Claude Desktop's claude_desktop_config.json:
    {
      "mcpServers": {
        "agbiodata": {
          "command": "python",
          "args": ["/path/to/agbiodata-mcp/mcp_server.py"]
        }
      }
    }
"""

import functools
import json
import logging
import os
import sys
import time
from typing import Any, ClassVar

import anyio
import jsonschema
import mcp_types as types
from mcp.server import Server
from mcp.server.stdio import stdio_server

__version__ = "0.2.0"

# Make the `src` package importable when run as a script from any directory
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from src.adapters._http_policy import SingleFlight

# Set up logging to stderr (stdout is for MCP protocol)
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    stream=sys.stderr,
)
logger = logging.getLogger(__name__)


class AgBioDataMCP:
    """MCP server for AgBioData federated queries."""

    def __init__(self) -> None:
        self.tools = self._define_tools()
        self._status_cache: tuple[float, dict[str, Any]] | None = None
        self._status_flight = SingleFlight()

    def _define_tools(self) -> list[dict[str, Any]]:
        """Define the tools exposed by this MCP server."""
        return [
            {
                "name": "search_genes",
                "description": "Search plant genes by symbol, name, or keyword across all Ensembl Plants genomes (via EBI Search), optionally restricted to one organism. Returns Ensembl Plants gene IDs (usable with lookup_gene and find_orthologs), symbols, descriptions, and species.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "query": {
                            "type": "string",
                            "description": "Gene name, symbol, or keyword to search for (e.g., 'DREB1', 'flowering time', 'drought tolerance')",
                        },
                        "organism": {
                            "type": "string",
                            "description": "Restrict to one organism: common name ('soybean'), scientific name ('Glycine max'), abbreviation ('G. max') or Ensembl name ('glycine_max'). Omit to search all plants.",
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of results to return (1-100)",
                            "default": 10,
                            "minimum": 1,
                            "maximum": 100,
                        },
                    },
                    "required": ["query"],
                },
            },
            {
                "name": "lookup_gene",
                "description": "Look up detailed information about a specific gene by its ID in Ensembl Plants. Returns genomic location, biotype, species, and description.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "gene_id": {
                            "type": "string",
                            "description": "Ensembl Plants gene ID (e.g., 'Zm00001eb000010' for maize, 'AT1G01010' for Arabidopsis, 'Glyma.06G202300' or 'GLYMA_06G202300' for soybean)",
                        }
                    },
                    "required": ["gene_id"],
                },
            },
            {
                "name": "get_protein_function",
                "description": "Get what a plant gene's protein does, from UniProtKB: protein name, curated function text, GO terms (molecular function, biological process, cellular component), keywords and a link to each entry. Needs a gene ID, not a gene symbol (use search_genes to find one) or a transcript ID. Only plant entries that UniProt links to that gene ID (locus name or Ensembl Plants gene ID) are returned; reviewed (Swiss-Prot) entries come first. Many crop genes have only unreviewed (TrEMBL) entries with little annotation.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "gene_id": {
                            "type": "string",
                            "description": "Plant gene ID (e.g. 'AT1G01010', 'GLYMA_06G202300' or 'Glyma.06G202300', 'Zm00001eb000010', 'Os01g0100100')",
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of protein entries to return (1-20)",
                            "default": 5,
                            "minimum": 1,
                            "maximum": 20,
                        },
                    },
                    "required": ["gene_id"],
                },
            },
            {
                "name": "find_orthologs",
                "description": "Find orthologous genes in other plant species using Ensembl Compara (Ensembl Plants). Given an Ensembl Plants gene ID (e.g. AT1G65480, Zm00001eb001000, TraesCS5A02G391700, Os01g0100100, Glyma.06G202300), returns orthologs with species, relationship type (1:1, 1:many, many:many) and percent identity, best matches first, plus the total count per species.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "gene_id": {
                            "type": "string",
                            "description": "Ensembl Plants gene ID to find orthologs for",
                        },
                        "species": {
                            "type": "string",
                            "description": "Species of the gene (e.g. 'zea_mays' or 'maize'). Optional; inferred from the ID for common crops.",
                        },
                        "target_species": {
                            "type": "string",
                            "description": "Only return orthologs in this species (e.g. 'oryza_sativa' or 'rice').",
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum orthologs to return (default 20)",
                            "default": 20,
                            "minimum": 1,
                            "maximum": 500,
                        },
                    },
                    "required": ["gene_id"],
                },
            },
            {
                "name": "search_germplasm",
                "description": "Germplasm (seed accession) search in USDA GRIN. CURRENTLY RETURNS LINKS ONLY: GRIN has no public machine-readable search, so this returns links to GRIN's taxonomy page and search page for the taxon, for the user to open in a browser. It does not return accession lists.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "genus": {
                            "type": "string",
                            "description": "Plant genus (e.g., 'Zea' for maize, 'Glycine' for soybean, 'Triticum' for wheat)",
                        },
                        "species": {
                            "type": "string",
                            "description": "Plant species (e.g., 'mays', 'max', 'aestivum')",
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Unused: live germplasm search is unavailable, so this tool returns GRIN links, not accessions. Kept for compatibility.",
                            "default": 10,
                            "minimum": 1,
                            "maximum": 100,
                        },
                    },
                    "required": ["genus"],
                },
            },
            {
                "name": "search_variant_studies",
                "description": "List European Variation Archive (EVA) variant studies (SNP, GWAS and other variation datasets) for a species, matched by species or study name. Accepts common names for major crops (maize, soybean, wheat, rice, sorghum, barley, tomato, potato, arabidopsis) or a scientific name.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "species": {
                            "type": "string",
                            "description": "Species to search for (e.g., 'maize', 'soybean', 'wheat', 'rice', or scientific name)",
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of studies to return (1-100)",
                            "default": 10,
                            "minimum": 1,
                            "maximum": 100,
                        },
                    },
                    "required": ["species"],
                },
            },
            {
                "name": "federated_search",
                "description": "Search across ALL agricultural databases with a single query. Combines gene search (EBI Search over Ensembl Plants), Ensembl gene lookup and orthologs, GRIN germplasm, and EVA variant studies. Best for exploring what information is available about a gene or trait.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "query": {
                            "type": "string",
                            "description": "Search query - can be a gene name, gene ID, trait keyword, or crop name (e.g., 'DREB1 soybean', 'drought tolerance maize', 'Zm00001eb000010')",
                        }
                    },
                    "required": ["query"],
                },
            },
            {
                "name": "get_database_status",
                "description": "Check the connectivity status of all agricultural databases. Returns which databases are online and accessible.",
                "inputSchema": {"type": "object", "properties": {}, "required": []},
            },
            {
                "name": "list_organisms",
                "description": "List the plant genomes available in Ensembl Plants (Ensembl species name, display name, common name, taxon ID, assembly). Use the names as the organism for search_genes.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "filter": {
                            "type": "string",
                            "description": "Only list genomes whose name or common name contains this text (e.g. 'wheat', 'oryza')",
                        }
                    },
                    "required": [],
                },
            },
        ]

    # ==================== Tool Implementations ====================

    def search_genes(
        self, query: str, organism: str | None = None, limit: int = 10
    ) -> dict[str, Any]:
        """Search Ensembl Plants genes via EBI Search."""
        from src.core.gene_search import search_genes

        try:
            return search_genes(query, organism=organism, limit=limit)
        except Exception as e:
            return {"success": False, "error": str(e)}

    def lookup_gene(self, gene_id: str) -> dict[str, Any]:
        """Look up a gene in Ensembl Plants."""
        from src.core.orthologs import invalid_gene_id, normalize_gene_id

        bad_id = invalid_gene_id(gene_id)
        if bad_id:
            return {"success": False, "error": bad_id}
        normalized = normalize_gene_id(gene_id)
        extra = {"normalized_id": normalized} if normalized != gene_id else {}
        not_found = {
            "success": True,
            "found": False,
            **extra,
            "message": (
                f"Gene {gene_id} not found in Ensembl Plants. Use an Ensembl Plants gene ID "
                "(e.g. AT1G65480, Zm00001eb001000, GLYMA_06G202300, TraesCS5A02G391700, "
                "Os01g0100100), or search_genes to find one by name."
            ),
        }
        try:
            from src.core.upstream import shared_ensembl_client

            gene = shared_ensembl_client().lookup_gene(normalized)
            if not gene:
                return not_found
            return {
                "success": True,
                "found": True,
                **extra,
                "gene": {
                    "id": gene.id,
                    "symbol": gene.display_name,
                    "species": gene.species,
                    "biotype": gene.biotype,
                    "chromosome": gene.seq_region_name,
                    "start": gene.start,
                    "end": gene.end,
                    "strand": gene.strand,
                    "description": gene.description,
                },
            }
        except Exception as e:
            if "not found" in str(e).lower():
                return not_found
            return {"success": False, **extra, "error": str(e)}

    def get_protein_function(self, gene_id: str, limit: int = 5) -> dict[str, Any]:
        """UniProtKB protein entries linked to a plant gene ID."""
        from src.core.protein_function import get_protein_function

        try:
            return get_protein_function(gene_id, limit=limit)
        except Exception as e:
            return {"success": False, "source": "UniProtKB", "error": str(e)}

    def find_orthologs(
        self,
        gene_id: str,
        species: str | None = None,
        target_species: str | None = None,
        limit: int = 20,
    ) -> dict[str, Any]:
        """Find orthologs for a gene using Ensembl Compara."""
        from src.core.orthologs import find_orthologs

        try:
            return find_orthologs(
                gene_id, species=species, target_species=target_species, limit=limit
            )
        except Exception as e:
            return {"success": False, "error": str(e)}

    def search_germplasm(
        self, genus: str, species: str | None = None, limit: int = 10
    ) -> dict[str, Any]:
        """Germplasm search is unavailable; return GRIN links (see src/core/germplasm.py)."""
        from src.core.germplasm import germplasm_unavailable

        return germplasm_unavailable(genus, species)

    EVA_SOURCE = "EVA (European Variation Archive)"

    @staticmethod
    def _norm_species(text: str | None) -> str:
        """Lower-case, '_'/punctuation -> spaces: "Zea mays subsp. mays" -> "zea mays subsp mays"."""
        import re

        return " ".join(re.sub(r"[^a-z0-9 ]", " ", (text or "").lower().replace("_", " ")).split())

    # Extra words that keep a crop query about the crop itself ("soybean
    # cultivars", "winter wheat"). Anything else - another epithet ("Glycine
    # soja", "Oryza glaberrima"), a pest or disease ("soybean aphid", "rice
    # blast"), "sweet potato" - may be a different organism, so no fallback.
    _SAME_CROP_WORDS: ClassVar[frozenset[str]] = frozenset({
        "cultivar", "cultivars", "variety", "varieties", "line", "lines",
        "accession", "accessions", "landrace", "landraces", "inbred", "elite",
        "germplasm", "population", "populations", "breeding", "winter", "spring",
        "l", "bread", "common", "cultivated",  # the crop-only qualifiers
    })  # fmt: skip
    # Maize types; "sweet" is only safe for maize (sweet potato is Ipomoea).
    _MAIZE_TYPES: ClassVar[frozenset[str]] = frozenset({"sweet", "dent", "flint", "field", "waxy"})

    @classmethod
    def _same_crop(cls, rest: str, crop: dict[str, Any]) -> bool:
        """True if the words left after removing the crop name keep it the same crop."""
        allowed = cls._SAME_CROP_WORDS | (
            cls._MAIZE_TYPES if crop["ensembl"] == "zea_mays" else set()
        )
        return set(rest.split()) <= allowed

    def _eva_error(self, message: str) -> dict[str, Any]:
        return {"success": False, "source": self.EVA_SOURCE, "error": message}

    def _eva_studies(self) -> list[Any] | dict[str, Any]:
        """EVA's full study list (one cached download serves every call, spec 007),
        or a structured error."""
        try:
            from src.core.upstream import shared_eva_client

            client = shared_eva_client()
            all_studies = client.get_all_studies()
        except Exception as e:
            return self._eva_error(str(e))
        if not all_studies:
            # Don't keep serving an empty list from the 6 h cache.
            cache = getattr(client, "cache", None)
            if cache is not None:
                cache.clear()
            return self._eva_error("EVA returned an empty study list; try again later.")
        return list(all_studies)

    @classmethod
    def _find_studies(
        cls, all_studies: list[Any], terms: list[str], limit: int
    ) -> list[dict[str, Any]]:
        """Studies whose species (or, if none, name) contains one of the terms."""
        import re

        pattern = re.compile(r"\b(" + "|".join(map(re.escape, terms)) + r")\b")
        found: list[dict[str, Any]] = []
        for study in all_studies:
            # The recorded species; the name only when EVA has no species
            # (names mention other organisms, e.g. "sweet potato").
            if pattern.search(cls._norm_species(study.species or study.name)):
                found.append({"study_id": study.id, "name": study.name, "species": study.species})
                if len(found) >= limit:
                    break
        return found

    def search_variant_studies(self, species: str, limit: int = 10) -> dict[str, Any]:
        """List EVA studies whose species (or, if none, name) matches ``species``."""
        from src.core.federated import _CROP_WORDS, detect_crop

        query = self._norm_species(species)
        if not query:
            return self._eva_error("species is empty (use the Latin or English name)")
        try:
            limit = max(1, min(int(limit), 100))
        except (TypeError, ValueError, OverflowError):
            return self._eva_error("limit must be an integer")

        crop, rest = detect_crop(query)
        # Every name for a detected crop (common + scientific); bare genus words
        # ("glycine") are left out because they also match related species.
        crop_terms = (
            [w for w in _CROP_WORDS[crop["ensembl"]] if w != crop["genus"].lower()] if crop else []
        )
        # Just the crop (plus a qualifier such as "bread" or the authority "L.")
        # -> search by the crop's names. Otherwise match the query literally
        # first (related species such as "Glycine soja" stay distinct), and fall
        # back to the crop's names only if that finds nothing.
        crop_only = crop and set(rest.split()) <= {"l", "bread", "common", "cultivated"}

        all_studies = self._eva_studies()
        if isinstance(all_studies, dict):
            return all_studies

        terms = crop_terms if crop_only else [query]
        matching = self._find_studies(all_studies, terms, limit)
        result: dict[str, Any] = {"success": True, "source": self.EVA_SOURCE}
        if not matching and crop and not crop_only and self._same_crop(rest, crop):
            terms = crop_terms
            matching = self._find_studies(all_studies, terms, limit)
            if matching:
                result["note"] = (
                    f"No EVA study is recorded for '{species}' itself; these are general "
                    f"{crop['genus']} {crop['species']} studies."
                )
        result.update({"count": len(matching), "matched_terms": terms, "studies": matching})
        return result

    def federated_search(self, query: str) -> dict[str, Any]:
        """Search across all sources concurrently."""
        from src.core.federated import federated_search

        return federated_search(self, query)

    STATUS_TTL = 300  # seconds; status checks touch every upstream, so reuse them

    def get_database_status(self) -> dict[str, Any]:
        """Check connectivity to all databases (result cached for STATUS_TTL seconds)."""
        cached = self._status_cache
        if cached and time.monotonic() - cached[0] < self.STATUS_TTL:
            return cached[1]
        # Concurrent checks share one round of probes (spec 014).
        return self._status_flight.do("status", self._fresh_status)

    def _fresh_status(self) -> dict[str, Any]:
        cached = self._status_cache  # a flight may have just finished
        if cached and time.monotonic() - cached[0] < self.STATUS_TTL:
            return cached[1]
        result = self._check_databases()
        self._status_cache = (time.monotonic(), result)
        return result

    def _check_databases(self) -> dict[str, Any]:
        status = {}

        # EBI Search (gene search)
        from src.core.gene_search import search_genes

        # Probe without an organism so this checks EBI Search alone (organism
        # resolution needs Ensembl REST, which is checked separately below).
        try:
            probe = search_genes("DREB1", limit=1)
        except Exception as e:
            probe = {"success": False, "error": str(e)}
        status["ebi_search"] = (
            {"online": True, "used_by": "search_genes"}
            if probe.get("success")
            else {"online": False, "error": str(probe.get("error"))[:80]}
        )

        # Ensembl Plants (species list is cached per process)
        try:
            from src.core.gene_search import plant_species

            status["ensembl_plants"] = {"online": True, "species": len(plant_species())}
        except Exception as e:
            status["ensembl_plants"] = {"online": False, "error": str(e)[:80]}

        # EVA (study list is cached by the shared client)
        try:
            from src.core.upstream import shared_eva_client

            studies = shared_eva_client().get_all_studies()
            status["eva"] = {"online": True, "studies": len(studies)}
        except Exception as e:
            status["eva"] = {"online": False, "error": str(e)[:80]}

        # GRIN
        try:
            from src.adapters.grin_client import get_grin_client

            with get_grin_client() as client:
                status["grin"] = {"online": client.ping(), "search_available": False}
        except Exception as e:
            status["grin"] = {"online": False, "search_available": False, "error": str(e)[:80]}

        return {"success": True, "databases": status}

    def list_organisms(self, filter: str | None = None) -> dict[str, Any]:
        """List Ensembl Plants genomes."""
        from src.core.gene_search import list_organisms

        try:
            return list_organisms(filter)
        except Exception as e:
            return {"success": False, "error": str(e)}

    # ==================== MCP Protocol Handling ====================


# =============================================================================
# MCP protocol layer (official MCP Python SDK)
# =============================================================================

TOOL_ANNOTATIONS = types.ToolAnnotations(
    read_only_hint=True,
    destructive_hint=False,
    open_world_hint=True,
)


def _tool_error(message: str) -> types.CallToolResult:
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=message)],
        is_error=True,
    )


def build_server(app: AgBioDataMCP | None = None) -> Server:
    """Build an MCP server exposing the AgBioDataMCP tools."""
    app = app or AgBioDataMCP()
    specs = {spec["name"]: spec for spec in app.tools}
    tools = [
        types.Tool(
            name=spec["name"],
            description=spec["description"],
            input_schema=spec["inputSchema"],
            annotations=TOOL_ANNOTATIONS,
        )
        for spec in app.tools
    ]

    async def list_tools(ctx: Any, params: Any) -> types.ListToolsResult:
        return types.ListToolsResult(tools=tools)

    async def call_tool(ctx: Any, params: types.CallToolRequestParams) -> types.CallToolResult:
        name = params.name
        arguments = dict(params.arguments or {})
        spec = specs.get(name)
        method = getattr(app, name, None) if spec else None
        if spec is None or method is None:
            return _tool_error(f"Unknown tool: {name}")

        try:
            jsonschema.validate(arguments, spec["inputSchema"])
        except jsonschema.ValidationError as e:
            return _tool_error(f"Invalid arguments for {name}: {e.message}")

        logger.info(f"Calling tool: {name} with args: {arguments}")
        try:
            # Tool methods make blocking HTTP calls; keep them off the event loop.
            result = await anyio.to_thread.run_sync(functools.partial(method, **arguments))
        except Exception as e:
            logger.exception(f"Tool {name} failed")
            return _tool_error(f"Tool error in {name}: {e}")

        return types.CallToolResult(
            content=[types.TextContent(type="text", text=json.dumps(result, indent=2))]
        )

    return Server(
        "agbiodata-mcp",
        version=__version__,
        instructions=(
            "Tools for querying agricultural biological databases (Ensembl Plants genes via "
            "EBI Search, Ensembl Compara orthologs, UniProtKB protein function, USDA GRIN, EVA). All tools are read-only and call public APIs."
        ),
        on_list_tools=list_tools,
        on_call_tool=call_tool,
    )


async def serve_stdio() -> None:
    """Run the MCP server over stdin/stdout."""
    server = build_server()
    logger.info("AgBioData MCP server starting...")
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


def main() -> None:
    """Main entry point."""
    anyio.run(serve_stdio)


if __name__ == "__main__":
    main()
