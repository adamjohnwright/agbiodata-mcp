#!/usr/bin/env python3
"""
AgBioData MCP Server

Model Context Protocol server that exposes agricultural database tools to LLMs.

This allows Claude and other MCP-compatible models to:
- Search for genes across multiple databases
- Find germplasm resources
- Look up variant studies
- Map gene IDs across species using PANTHER orthologs
- Query federated agricultural databases

Run with:
    python mcp_server.py

Configure in Claude Desktop's claude_desktop_config.json:
    {
      "mcpServers": {
        "agbiodata": {
          "command": "python",
          "args": ["/path/to/agbiodata-mpc/mcp_server.py"]
        }
      }
    }
"""

import sys
import os
import json
import logging
from typing import Any, Dict, List, Optional

# Add source paths
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'src', 'adapters'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'src', 'core'))

# Set up logging to stderr (stdout is for MCP protocol)
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    stream=sys.stderr
)
logger = logging.getLogger(__name__)


class AgBioDataMCP:
    """MCP server for AgBioData federated queries."""

    def __init__(self):
        self.tools = self._define_tools()

    def _define_tools(self) -> List[Dict[str, Any]]:
        """Define the tools exposed by this MCP server."""
        return [
            {
                "name": "search_genes",
                "description": "Search for genes across agricultural databases by name, symbol, or keyword. Searches SoyBase for soybean genes. Returns gene IDs, names, descriptions, and GO annotations.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "query": {
                            "type": "string",
                            "description": "Gene name, symbol, or keyword to search for (e.g., 'DREB1', 'flowering time', 'drought tolerance')"
                        },
                        "organism": {
                            "type": "string",
                            "description": "Organism to search in (default: 'G. max' for soybean)",
                            "default": "G. max"
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of results to return",
                            "default": 10
                        }
                    },
                    "required": ["query"]
                }
            },
            {
                "name": "lookup_gene",
                "description": "Look up detailed information about a specific gene by its ID in Ensembl Plants. Returns genomic location, biotype, species, and description.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "gene_id": {
                            "type": "string",
                            "description": "Gene identifier (e.g., 'Zm00001eb000010' for maize, 'AT1G01010' for Arabidopsis)"
                        }
                    },
                    "required": ["gene_id"]
                }
            },
            {
                "name": "find_orthologs",
                "description": "Find orthologous genes across species using PANTHER. Given a gene ID, returns equivalent genes in other crop species (maize, soybean, wheat, rice).",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "gene_id": {
                            "type": "string",
                            "description": "Gene identifier to find orthologs for"
                        }
                    },
                    "required": ["gene_id"]
                }
            },
            {
                "name": "search_germplasm",
                "description": "Search USDA GRIN database for germplasm (plant genetic resources). Find seed accessions available for research.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "genus": {
                            "type": "string",
                            "description": "Plant genus (e.g., 'Zea' for maize, 'Glycine' for soybean, 'Triticum' for wheat)"
                        },
                        "species": {
                            "type": "string",
                            "description": "Plant species (e.g., 'mays', 'max', 'aestivum')"
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of accessions to return",
                            "default": 10
                        }
                    },
                    "required": ["genus"]
                }
            },
            {
                "name": "search_variant_studies",
                "description": "Search the European Variation Archive (EVA) for genetic variant studies in crop species. Find SNP, GWAS, and genomic variation datasets.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "species": {
                            "type": "string",
                            "description": "Species to search for (e.g., 'maize', 'soybean', 'wheat', 'rice', or scientific name)"
                        },
                        "limit": {
                            "type": "integer",
                            "description": "Maximum number of studies to return",
                            "default": 10
                        }
                    },
                    "required": ["species"]
                }
            },
            {
                "name": "federated_search",
                "description": "Search across ALL agricultural databases with a single query. Combines results from SoyBase, Ensembl Plants, GRIN germplasm, and EVA variant studies. Best for exploring what information is available about a gene or trait.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "query": {
                            "type": "string",
                            "description": "Search query - can be a gene name, gene ID, trait keyword, or crop name (e.g., 'DREB1 soybean', 'drought tolerance maize', 'Zm00001eb000010')"
                        }
                    },
                    "required": ["query"]
                }
            },
            {
                "name": "get_database_status",
                "description": "Check the connectivity status of all agricultural databases. Returns which databases are online and accessible.",
                "inputSchema": {
                    "type": "object",
                    "properties": {},
                    "required": []
                }
            },
            {
                "name": "list_organisms",
                "description": "List all organisms available in SoyBase database.",
                "inputSchema": {
                    "type": "object",
                    "properties": {},
                    "required": []
                }
            }
        ]

    # ==================== Tool Implementations ====================

    def search_genes(self, query: str, organism: str = "G. max", limit: int = 10) -> Dict[str, Any]:
        """Search for genes in SoyBase."""
        try:
            from intermine_client import get_soybase_client

            with get_soybase_client() as client:
                # Try keyword search first
                genes = client.search_genes(query, organism=organism, limit=limit)

                # If no results, try name search (works better for gene family names)
                if not genes:
                    gene_results = client.search_genes_by_name(query, organism=organism, limit=limit)
                    return {
                        "success": True,
                        "count": len(gene_results),
                        "genes": [
                            {
                                "id": g.primary_id,
                                "symbol": g.symbol,
                                "name": g.name,
                                "description": g.description,
                                "organism": g.organism
                            }
                            for g in gene_results
                        ]
                    }

                return {
                    "success": True,
                    "count": len(genes),
                    "genes": [
                        {
                            "id": g.primary_id,
                            "description": g.description,
                            "organism": g.organism
                        }
                        for g in genes
                    ]
                }

        except Exception as e:
            return {"success": False, "error": str(e)}

    def lookup_gene(self, gene_id: str) -> Dict[str, Any]:
        """Look up a gene in Ensembl Plants."""
        try:
            from ensembl_client import get_ensembl_plants_client

            with get_ensembl_plants_client() as client:
                gene = client.lookup_gene(gene_id)
                if gene:
                    return {
                        "success": True,
                        "found": True,
                        "gene": {
                            "id": gene.id,
                            "species": gene.species,
                            "biotype": gene.biotype,
                            "chromosome": gene.seq_region_name,
                            "start": gene.start,
                            "end": gene.end,
                            "strand": gene.strand,
                            "description": gene.description
                        }
                    }
                else:
                    return {"success": True, "found": False, "message": f"Gene {gene_id} not found in Ensembl Plants"}

        except Exception as e:
            error_str = str(e).lower()
            if 'not found' in error_str:
                return {"success": True, "found": False, "message": f"Gene {gene_id} not found in Ensembl Plants"}
            return {"success": False, "error": str(e)}

    def find_orthologs(self, gene_id: str) -> Dict[str, Any]:
        """Find orthologs for a gene using PANTHER mappings."""
        try:
            from id_mapping import get_id_mapper

            mapper = get_id_mapper()
            canonical = mapper.get_canonical(gene_id)

            if canonical and canonical.equivalent_ids:
                orthologs = []
                for equiv_id in canonical.equivalent_ids:
                    species = 'Unknown'
                    if equiv_id.upper().startswith('ZM') or equiv_id.upper().startswith('GRMZM'):
                        species = 'Maize (Zea mays)'
                    elif equiv_id.upper().startswith('GLYMA'):
                        species = 'Soybean (Glycine max)'
                    elif equiv_id.upper().startswith('OS'):
                        species = 'Rice (Oryza sativa)'
                    elif equiv_id.upper().startswith('TRAES'):
                        species = 'Wheat (Triticum aestivum)'
                    elif equiv_id.upper().startswith('AT'):
                        species = 'Arabidopsis thaliana'

                    orthologs.append({
                        "gene_id": equiv_id,
                        "species": species
                    })

                return {
                    "success": True,
                    "found": True,
                    "query_gene": gene_id,
                    "orthogroup": canonical.canonical,
                    "orthologs": orthologs
                }
            else:
                return {
                    "success": True,
                    "found": False,
                    "message": f"No orthologs found for {gene_id} in PANTHER database"
                }

        except Exception as e:
            return {"success": False, "error": str(e)}

    def search_germplasm(self, genus: str, species: str = None, limit: int = 10) -> Dict[str, Any]:
        """Search GRIN for germplasm accessions."""
        try:
            from grin_client import get_grin_client

            with get_grin_client() as client:
                results = client.search_accessions(genus=genus, species=species, limit=limit)

                return {
                    "success": True,
                    "total_available": results.total_count,
                    "returned": len(results.results),
                    "accessions": [
                        {
                            "accession_id": a.accession_id,
                            "taxon": a.full_taxon,
                            "origin_country": a.origin_country
                        }
                        for a in results.results
                    ],
                    "note": "Request germplasm at https://npgsweb.ars-grin.gov/gringlobal/"
                }

        except Exception as e:
            return {"success": False, "error": str(e)}

    def search_variant_studies(self, species: str, limit: int = 10) -> Dict[str, Any]:
        """Search EVA for variant studies."""
        try:
            from eva_client import get_eva_client

            # Map common names to search terms
            species_keywords = []
            species_lower = species.lower()
            if 'maize' in species_lower or 'corn' in species_lower or 'zea' in species_lower:
                species_keywords = ['zea', 'maize']
            elif 'soy' in species_lower or 'glycine' in species_lower:
                species_keywords = ['glycine', 'soybean']
            elif 'wheat' in species_lower or 'triticum' in species_lower:
                species_keywords = ['triticum', 'wheat']
            elif 'rice' in species_lower or 'oryza' in species_lower:
                species_keywords = ['oryza', 'rice']
            else:
                species_keywords = [species_lower]

            with get_eva_client() as client:
                all_studies = client.get_all_studies()

                matching = []
                for study in all_studies:
                    study_species = (study.species or '').lower()
                    study_name = (study.name or '').lower()
                    if any(kw in study_species or kw in study_name for kw in species_keywords):
                        matching.append({
                            "study_id": study.id,
                            "name": study.name,
                            "species": study.species
                        })
                        if len(matching) >= limit:
                            break

                return {
                    "success": True,
                    "count": len(matching),
                    "studies": matching
                }

        except Exception as e:
            return {"success": False, "error": str(e)}

    def federated_search(self, query: str) -> Dict[str, Any]:
        """Search across all databases."""
        results = {"query": query, "databases": {}}

        # Determine if query looks like a gene ID
        q_upper = query.upper()
        is_gene_id = any([
            q_upper.startswith('ZM'),
            q_upper.startswith('GLYMA'),
            q_upper.startswith('GRMZM'),
            q_upper.startswith('OS'),
            q_upper.startswith('AT'),
            q_upper.startswith('TRAES'),
        ])

        # Search for orthologs if gene ID
        if is_gene_id:
            results["orthologs"] = self.find_orthologs(query)

        # Search SoyBase
        results["databases"]["soybase"] = self.search_genes(query, limit=5)

        # Lookup in Ensembl if gene ID
        if is_gene_id:
            results["databases"]["ensembl"] = self.lookup_gene(query)

        # Determine genus/species for GRIN/EVA
        q_lower = query.lower()
        genus, species, species_name = None, None, None
        if 'soy' in q_lower or 'glycine' in q_lower or q_upper.startswith('GLYMA'):
            genus, species, species_name = 'Glycine', 'max', 'soybean'
        elif 'maize' in q_lower or 'corn' in q_lower or 'zea' in q_lower or q_upper.startswith('ZM'):
            genus, species, species_name = 'Zea', 'mays', 'maize'
        elif 'wheat' in q_lower or 'triticum' in q_lower:
            genus, species, species_name = 'Triticum', 'aestivum', 'wheat'
        elif 'rice' in q_lower or 'oryza' in q_lower:
            genus, species, species_name = 'Oryza', 'sativa', 'rice'

        # Search GRIN
        if genus:
            results["databases"]["grin"] = self.search_germplasm(genus, species, limit=5)
        else:
            results["databases"]["grin"] = {"note": "Include a crop name to search germplasm"}

        # Search EVA
        if species_name:
            results["databases"]["eva"] = self.search_variant_studies(species_name, limit=5)
        else:
            results["databases"]["eva"] = {"note": "Include a crop name to search variant studies"}

        return results

    def get_database_status(self) -> Dict[str, Any]:
        """Check connectivity to all databases."""
        status = {}

        # SoyBase
        try:
            from intermine_client import get_soybase_client
            with get_soybase_client() as client:
                orgs = client.list_organisms()
                status["soybase"] = {"online": True, "organisms": len(orgs)}
        except Exception as e:
            status["soybase"] = {"online": False, "error": str(e)[:50]}

        # Ensembl Plants
        try:
            from ensembl_client import get_ensembl_plants_client
            with get_ensembl_plants_client() as client:
                species = client.get_available_plant_species()
                status["ensembl_plants"] = {"online": True, "species": len(species)}
        except Exception as e:
            status["ensembl_plants"] = {"online": False, "error": str(e)[:50]}

        # EVA
        try:
            from eva_client import get_eva_client
            with get_eva_client() as client:
                studies = client.get_all_studies()
                status["eva"] = {"online": True, "studies": len(studies)}
        except Exception as e:
            status["eva"] = {"online": False, "error": str(e)[:50]}

        # GRIN
        try:
            from grin_client import get_grin_client
            with get_grin_client() as client:
                status["grin"] = {"online": client.ping()}
        except Exception as e:
            status["grin"] = {"online": False, "error": str(e)[:50]}

        return {"success": True, "databases": status}

    def list_organisms(self) -> Dict[str, Any]:
        """List organisms in SoyBase."""
        try:
            from intermine_client import get_soybase_client
            with get_soybase_client() as client:
                organisms = client.list_organisms()
                return {
                    "success": True,
                    "count": len(organisms),
                    "organisms": organisms
                }
        except Exception as e:
            return {"success": False, "error": str(e)}

    # ==================== MCP Protocol Handling ====================

    def handle_request(self, request: Dict[str, Any]) -> Dict[str, Any]:
        """Handle an MCP JSON-RPC request."""
        method = request.get("method", "")
        params = request.get("params", {})
        request_id = request.get("id")

        logger.info(f"Handling request: {method}")

        try:
            if method == "initialize":
                return self._handle_initialize(request_id, params)
            elif method == "tools/list":
                return self._handle_tools_list(request_id)
            elif method == "tools/call":
                return self._handle_tools_call(request_id, params)
            elif method == "notifications/initialized":
                # Client notification - no response needed
                return None
            else:
                return self._error_response(request_id, -32601, f"Method not found: {method}")

        except Exception as e:
            logger.error(f"Error handling request: {e}")
            return self._error_response(request_id, -32603, str(e))

    def _handle_initialize(self, request_id: Any, params: Dict[str, Any]) -> Dict[str, Any]:
        """Handle initialize request."""
        return {
            "jsonrpc": "2.0",
            "id": request_id,
            "result": {
                "protocolVersion": "2024-11-05",
                "capabilities": {
                    "tools": {}
                },
                "serverInfo": {
                    "name": "agbiodata-mcp",
                    "version": "1.0.0"
                }
            }
        }

    def _handle_tools_list(self, request_id: Any) -> Dict[str, Any]:
        """Handle tools/list request."""
        return {
            "jsonrpc": "2.0",
            "id": request_id,
            "result": {
                "tools": self.tools
            }
        }

    def _handle_tools_call(self, request_id: Any, params: Dict[str, Any]) -> Dict[str, Any]:
        """Handle tools/call request."""
        tool_name = params.get("name")
        tool_args = params.get("arguments", {})

        logger.info(f"Calling tool: {tool_name} with args: {tool_args}")

        # Map tool names to methods
        tool_methods = {
            "search_genes": self.search_genes,
            "lookup_gene": self.lookup_gene,
            "find_orthologs": self.find_orthologs,
            "search_germplasm": self.search_germplasm,
            "search_variant_studies": self.search_variant_studies,
            "federated_search": self.federated_search,
            "get_database_status": self.get_database_status,
            "list_organisms": self.list_organisms,
        }

        if tool_name not in tool_methods:
            return self._error_response(request_id, -32602, f"Unknown tool: {tool_name}")

        try:
            result = tool_methods[tool_name](**tool_args)
            return {
                "jsonrpc": "2.0",
                "id": request_id,
                "result": {
                    "content": [
                        {
                            "type": "text",
                            "text": json.dumps(result, indent=2)
                        }
                    ]
                }
            }
        except TypeError as e:
            return self._error_response(request_id, -32602, f"Invalid arguments: {e}")
        except Exception as e:
            return self._error_response(request_id, -32603, f"Tool error: {e}")

    def _error_response(self, request_id: Any, code: int, message: str) -> Dict[str, Any]:
        """Create an error response."""
        return {
            "jsonrpc": "2.0",
            "id": request_id,
            "error": {
                "code": code,
                "message": message
            }
        }

    def run(self):
        """Run the MCP server, reading from stdin and writing to stdout."""
        logger.info("AgBioData MCP server starting...")

        while True:
            try:
                # Read a line from stdin
                line = sys.stdin.readline()
                if not line:
                    break

                line = line.strip()
                if not line:
                    continue

                # Parse JSON-RPC request
                try:
                    request = json.loads(line)
                except json.JSONDecodeError as e:
                    logger.error(f"Invalid JSON: {e}")
                    continue

                # Handle the request
                response = self.handle_request(request)

                # Send response if not a notification
                if response is not None:
                    response_json = json.dumps(response)
                    sys.stdout.write(response_json + "\n")
                    sys.stdout.flush()

            except KeyboardInterrupt:
                logger.info("Server shutting down...")
                break
            except Exception as e:
                logger.error(f"Server error: {e}")


def main():
    """Main entry point."""
    server = AgBioDataMCP()
    server.run()


if __name__ == "__main__":
    main()
