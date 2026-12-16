"""
Tool Registry for AgBioData MCP.

Maintains a catalog of analysis tools available at each database,
with their capabilities and access methods.

Covers all 44 AgBioData member databases.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Set
from enum import Enum
import logging

logger = logging.getLogger(__name__)


class ToolCategory(Enum):
    """Categories of analysis tools."""
    BLAST = "blast"                    # Sequence similarity search
    ENRICHMENT = "enrichment"          # GO/Pathway enrichment
    EXPRESSION = "expression"          # Gene expression analysis
    PATHWAY = "pathway"                # Metabolic pathway analysis
    VARIATION = "variation"            # SNP/variant analysis
    ORTHOLOG = "ortholog"              # Ortholog/homolog finding
    BROWSER = "browser"                # Genome browser
    PHENOTYPE = "phenotype"            # Phenotype analysis
    NETWORK = "network"                # Gene network analysis
    QTL = "qtl"                        # QTL/GWAS analysis
    BREEDING = "breeding"              # Breeding/genomic selection
    SYNTENY = "synteny"                # Synteny/comparative genomics
    MARKER = "marker"                  # Marker design/search
    ANNOTATION = "annotation"          # Sequence annotation


@dataclass
class ToolEndpoint:
    """Access information for a tool."""
    url: str
    method: str = "POST"  # HTTP method
    auth_required: bool = False
    rate_limit: int = 10  # requests per minute
    timeout_seconds: int = 300


@dataclass
class Tool:
    """
    A tool available at a database.

    Describes what the tool does, how to access it, and what
    inputs/outputs it expects.
    """
    tool_id: str
    name: str
    category: ToolCategory
    database: str
    description: str
    endpoint: Optional[ToolEndpoint] = None

    # Input/output specs
    input_types: List[str] = field(default_factory=list)  # e.g., ["gene_list", "sequence"]
    output_types: List[str] = field(default_factory=list)  # e.g., ["enrichment_results", "alignments"]

    # Capabilities
    organisms: List[str] = field(default_factory=list)  # Supported organisms
    max_input_size: int = 1000  # Max genes/sequences per request

    # Access control
    public: bool = True
    requires_account: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return {
            "tool_id": self.tool_id,
            "name": self.name,
            "category": self.category.value,
            "database": self.database,
            "description": self.description,
            "input_types": self.input_types,
            "output_types": self.output_types,
            "organisms": self.organisms,
        }


# ============================================================================
# KNOWN TOOLS AT ALL 44 AGBIODATA DATABASES
# ============================================================================

KNOWN_TOOLS: List[Tool] = [
    # =========================================================================
    # 1. MAIZEGDB - Maize Genetics and Genomics Database
    # =========================================================================
    Tool(
        tool_id="maizegdb_blast",
        name="MaizeGDB BLAST",
        category=ToolCategory.BLAST,
        database="MaizeGDB",
        description="BLAST against 21 maize genome assemblies and 46 annotations",
        endpoint=ToolEndpoint(url="https://www.maizegdb.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Zea mays"],
        max_input_size=10,
    ),
    Tool(
        tool_id="maizegdb_qteller",
        name="qTeller Expression",
        category=ToolCategory.EXPRESSION,
        database="MaizeGDB",
        description="Compare gene expression across tissues and conditions",
        endpoint=ToolEndpoint(url="https://qteller.maizegdb.org"),
        input_types=["gene_list"],
        output_types=["expression_matrix", "expression_plot"],
        organisms=["Zea mays"],
        max_input_size=100,
    ),
    Tool(
        tool_id="maizegdb_corncyc",
        name="CornCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="MaizeGDB",
        description="Explore maize metabolic pathways via CornCyc",
        endpoint=ToolEndpoint(url="https://corncyc.maizegdb.org"),
        input_types=["gene_list"],
        output_types=["pathway_list", "pathway_diagram"],
        organisms=["Zea mays"],
    ),
    Tool(
        tool_id="maizegdb_go_enrichment",
        name="MaizeGDB GO Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="MaizeGDB",
        description="Gene Ontology enrichment analysis for maize gene lists",
        endpoint=ToolEndpoint(url="https://www.maizegdb.org/gene_center/gene"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["Zea mays"],
    ),

    # =========================================================================
    # 2. SOYBASE - Soybean Genetics and Genomics Database
    # =========================================================================
    Tool(
        tool_id="soybase_blast",
        name="SoyBase BLAST",
        category=ToolCategory.BLAST,
        database="SoyBase",
        description="BLAST against Glycine max and G. soja genomes",
        endpoint=ToolEndpoint(url="https://www.soybase.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Glycine max", "Glycine soja"],
    ),
    Tool(
        tool_id="soybase_go_enrichment",
        name="GO Term Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="SoyBase",
        description="Gene Ontology enrichment analysis for soybean gene lists",
        endpoint=ToolEndpoint(url="https://www.soybase.org/tools/analysis/go.html"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["Glycine max"],
    ),
    Tool(
        tool_id="soybase_pathway_enrichment",
        name="Pathway Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="SoyBase",
        description="Metabolic pathway enrichment via SoyCyc",
        endpoint=ToolEndpoint(url="https://www.soybase.org/soycyc"),
        input_types=["gene_list"],
        output_types=["enrichment_results", "pathway_list"],
        organisms=["Glycine max"],
    ),
    Tool(
        tool_id="soybase_glycinemine",
        name="GlycineMine",
        category=ToolCategory.ENRICHMENT,
        database="SoyBase",
        description="InterMine-based analysis with GO, gene family, pathway enrichment",
        endpoint=ToolEndpoint(url="https://mines.legumeinfo.org/glycinemine"),
        input_types=["gene_list"],
        output_types=["enrichment_results", "gene_report"],
        organisms=["Glycine max", "Glycine soja"],
    ),
    Tool(
        tool_id="soybase_expression",
        name="SoyBase Expression Atlas",
        category=ToolCategory.EXPRESSION,
        database="SoyBase",
        description="Gene expression across soybean tissues and conditions",
        endpoint=ToolEndpoint(url="https://www.soybase.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Glycine max"],
    ),

    # =========================================================================
    # 3. GRAMENE - Comparative Plant Genomics
    # =========================================================================
    Tool(
        tool_id="gramene_plant_reactome",
        name="Plant Reactome",
        category=ToolCategory.PATHWAY,
        database="Gramene",
        description="320+ curated plant pathways with enrichment analysis",
        endpoint=ToolEndpoint(url="https://plantreactome.gramene.org"),
        input_types=["gene_list"],
        output_types=["pathway_enrichment", "pathway_diagram"],
        organisms=["multi"],  # 106 plant species
    ),
    Tool(
        tool_id="gramene_ensembl_blast",
        name="Gramene BLAST",
        category=ToolCategory.BLAST,
        database="Gramene",
        description="BLAST against multiple plant genomes via Ensembl",
        endpoint=ToolEndpoint(url="https://ensembl.gramene.org/Multi/Tools/Blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="gramene_biomart",
        name="Gramene BioMart",
        category=ToolCategory.ORTHOLOG,
        database="Gramene",
        description="Query orthologs, paralogs, and gene trees across plants",
        endpoint=ToolEndpoint(url="https://ensembl.gramene.org/biomart"),
        input_types=["gene_list"],
        output_types=["ortholog_list", "gene_tree"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="gramene_go_enrichment",
        name="Gramene GO Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="Gramene",
        description="Gene Ontology enrichment via Plant Reactome for 106 species",
        endpoint=ToolEndpoint(url="https://plantreactome.gramene.org/PathwayBrowser"),
        input_types=["gene_list"],
        output_types=["enrichment_results", "pathway_diagram"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 4. GRAINGENES - Small Grains (Wheat, Barley, Oat, Rye)
    # =========================================================================
    Tool(
        tool_id="graingenes_blast",
        name="GrainGenes BLAST",
        category=ToolCategory.BLAST,
        database="GrainGenes",
        description="BLAST against wheat, barley, oat, rye genomes",
        endpoint=ToolEndpoint(url="https://graingenes.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Triticum aestivum", "Hordeum vulgare", "Avena sativa", "Secale cereale"],
    ),
    Tool(
        tool_id="graingenes_wheatmine",
        name="WheatMine",
        category=ToolCategory.ENRICHMENT,
        database="GrainGenes",
        description="InterMine-based GO enrichment for wheat genes",
        endpoint=ToolEndpoint(url="https://urgi.versailles.inrae.fr/WheatMine"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["Triticum aestivum"],
    ),
    Tool(
        tool_id="graingenes_expression",
        name="Wheat Expression Browser",
        category=ToolCategory.EXPRESSION,
        database="GrainGenes",
        description="Wheat gene expression atlas across tissues and stress",
        endpoint=ToolEndpoint(url="http://www.wheat-expression.com"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Triticum aestivum"],
    ),

    # =========================================================================
    # 5. CASSAVABASE - Cassava Breeding Database
    # =========================================================================
    Tool(
        tool_id="cassavabase_blast",
        name="CassavaBase BLAST",
        category=ToolCategory.BLAST,
        database="CassavaBase",
        description="BLAST against cassava genome",
        endpoint=ToolEndpoint(url="https://cassavabase.org/tools/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Manihot esculenta"],
    ),
    Tool(
        tool_id="cassavabase_solgs",
        name="Genomic Selection",
        category=ToolCategory.BREEDING,
        database="CassavaBase",
        description="Genomic selection and breeding value prediction",
        endpoint=ToolEndpoint(url="https://cassavabase.org/solgs"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values", "prediction_accuracy"],
        organisms=["Manihot esculenta"],
    ),

    # =========================================================================
    # 6. ANIMAL QTLDB - Animal QTL Database
    # =========================================================================
    Tool(
        tool_id="animalqtldb_qtl_search",
        name="QTL Search",
        category=ToolCategory.QTL,
        database="AnimalQTLdb",
        description="Search QTL and association data for livestock",
        endpoint=ToolEndpoint(url="https://www.animalgenome.org/cgi-bin/QTLdb/index"),
        input_types=["gene_list", "trait_list", "region"],
        output_types=["qtl_list", "association_results"],
        organisms=["Bos taurus", "Sus scrofa", "Gallus gallus", "Ovis aries"],
    ),
    Tool(
        tool_id="animalqtldb_api",
        name="QTLdb REST API",
        category=ToolCategory.VARIATION,
        database="AnimalQTLdb",
        description="Programmatic access to QTL/GWAS data across livestock",
        endpoint=ToolEndpoint(url="https://www.animalgenome.org/QTLdb/api"),
        input_types=["region", "trait"],
        output_types=["qtl_list"],
        organisms=["Bos taurus", "Sus scrofa", "Gallus gallus", "Ovis aries", "Equus caballus"],
    ),

    # =========================================================================
    # 7. TAIR - The Arabidopsis Information Resource
    # =========================================================================
    Tool(
        tool_id="tair_blast",
        name="TAIR BLAST",
        category=ToolCategory.BLAST,
        database="TAIR",
        description="BLAST against Arabidopsis thaliana genome",
        endpoint=ToolEndpoint(url="https://www.arabidopsis.org/Blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Arabidopsis thaliana"],
    ),
    Tool(
        tool_id="tair_go_enrichment",
        name="GO Term Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="TAIR",
        description="GO enrichment analysis for Arabidopsis gene lists",
        endpoint=ToolEndpoint(url="https://www.arabidopsis.org/tools/bulk/go/index.jsp"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["Arabidopsis thaliana"],
    ),
    Tool(
        tool_id="tair_aracyc",
        name="AraCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="TAIR",
        description="Arabidopsis metabolic pathway database",
        endpoint=ToolEndpoint(url="https://www.arabidopsis.org/biocyc"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Arabidopsis thaliana"],
    ),
    Tool(
        tool_id="tair_expression",
        name="TAIR Expression Viewer",
        category=ToolCategory.EXPRESSION,
        database="TAIR",
        description="Gene expression data across tissues and conditions",
        endpoint=ToolEndpoint(url="https://www.arabidopsis.org/servlets/Search?type=expr"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Arabidopsis thaliana"],
    ),

    # =========================================================================
    # 8. COTTONGEN - Cotton Genomics Database
    # =========================================================================
    Tool(
        tool_id="cottongen_blast",
        name="CottonGen BLAST",
        category=ToolCategory.BLAST,
        database="CottonGen",
        description="BLAST against cotton genomes (G. hirsutum, G. barbadense)",
        endpoint=ToolEndpoint(url="https://www.cottongen.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Gossypium hirsutum", "Gossypium barbadense", "Gossypium raimondii"],
    ),
    Tool(
        tool_id="cottongen_cottoncyc",
        name="CottonCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="CottonGen",
        description="Cotton metabolic pathway database",
        endpoint=ToolEndpoint(url="https://www.cottongen.org/pathway"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Gossypium hirsutum"],
    ),
    Tool(
        tool_id="cottongen_expression",
        name="Cotton Expression Heatmap",
        category=ToolCategory.EXPRESSION,
        database="CottonGen",
        description="Gene expression visualization across cotton tissues",
        endpoint=ToolEndpoint(url="https://www.cottongen.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_heatmap"],
        organisms=["Gossypium hirsutum"],
    ),
    Tool(
        tool_id="cottongen_bims",
        name="Cotton BIMS",
        category=ToolCategory.BREEDING,
        database="CottonGen",
        description="Breeding Information Management System for cotton",
        endpoint=ToolEndpoint(url="https://www.cottongen.org/bims"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_analysis"],
        organisms=["Gossypium hirsutum"],
    ),

    # =========================================================================
    # 9. ROSACEAE GDB - Genome Database for Rosaceae
    # =========================================================================
    Tool(
        tool_id="gdr_blast",
        name="GDR BLAST",
        category=ToolCategory.BLAST,
        database="GDR",
        description="BLAST against apple, peach, strawberry, rose genomes",
        endpoint=ToolEndpoint(url="https://www.rosaceae.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Malus domestica", "Prunus persica", "Fragaria vesca", "Rosa chinensis"],
    ),
    Tool(
        tool_id="gdr_gdrcyc",
        name="GDRCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="GDR",
        description="Metabolic pathways for Rosaceae species",
        endpoint=ToolEndpoint(url="https://www.rosaceae.org/pathway"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Malus domestica", "Prunus persica"],
    ),
    Tool(
        tool_id="gdr_expression",
        name="GDR Expression Heatmap",
        category=ToolCategory.EXPRESSION,
        database="GDR",
        description="Gene expression across Rosaceae tissues",
        endpoint=ToolEndpoint(url="https://www.rosaceae.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_heatmap"],
        organisms=["Malus domestica", "Prunus persica", "Fragaria vesca"],
    ),
    Tool(
        tool_id="gdr_synteny",
        name="GDR Synteny Viewer",
        category=ToolCategory.SYNTENY,
        database="GDR",
        description="Compare genomic regions across Rosaceae species",
        endpoint=ToolEndpoint(url="https://www.rosaceae.org/synview"),
        input_types=["region"],
        output_types=["synteny_blocks"],
        organisms=["Malus domestica", "Prunus persica", "Fragaria vesca"],
    ),

    # =========================================================================
    # 10. SOL GENOMICS NETWORK - Solanaceae Database
    # =========================================================================
    Tool(
        tool_id="sgn_blast",
        name="SGN BLAST",
        category=ToolCategory.BLAST,
        database="SGN",
        description="BLAST against tomato, potato, pepper, eggplant genomes",
        endpoint=ToolEndpoint(url="https://solgenomics.net/tools/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Solanum lycopersicum", "Solanum tuberosum", "Capsicum annuum"],
    ),
    Tool(
        tool_id="sgn_tea",
        name="Tomato Expression Atlas",
        category=ToolCategory.EXPRESSION,
        database="SGN",
        description="Gene expression patterns in tomato",
        endpoint=ToolEndpoint(url="https://tea.solgenomics.net"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Solanum lycopersicum"],
    ),
    Tool(
        tool_id="sgn_solqtl",
        name="solQTL Mapping",
        category=ToolCategory.QTL,
        database="SGN",
        description="QTL analysis for Solanaceae species",
        endpoint=ToolEndpoint(url="https://solgenomics.net/qtl"),
        input_types=["phenotype_data", "genotype_data"],
        output_types=["qtl_results"],
        organisms=["Solanum lycopersicum", "Solanum tuberosum"],
    ),
    Tool(
        tool_id="sgn_solcyc",
        name="SolCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="SGN",
        description="Metabolic pathways for Solanaceae",
        endpoint=ToolEndpoint(url="https://solgenomics.net/pages/solcyc"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Solanum lycopersicum"],
    ),

    # =========================================================================
    # 11. LEGUME INFORMATION SYSTEM (LIS)
    # =========================================================================
    Tool(
        tool_id="lis_blast",
        name="LIS SequenceServer BLAST",
        category=ToolCategory.BLAST,
        database="LIS",
        description="BLAST across all legume genomes",
        endpoint=ToolEndpoint(url="https://legumeinfo.org/sequenceserver"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["multi"],  # Multiple legume species
    ),
    Tool(
        tool_id="lis_go_enrichment",
        name="LIS GO Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="LIS",
        description="GO enrichment via InterMine instances",
        endpoint=ToolEndpoint(url="https://mines.legumeinfo.org"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="lis_funnotate",
        name="Funnotate",
        category=ToolCategory.ANNOTATION,
        database="LIS",
        description="Functional annotation of legume sequences",
        endpoint=ToolEndpoint(url="https://funnotate.legumeinfo.org"),
        input_types=["sequence"],
        output_types=["annotation"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="lis_pangene",
        name="Pangene Lookup",
        category=ToolCategory.ORTHOLOG,
        database="LIS",
        description="Find orthologous genes across legume species",
        endpoint=ToolEndpoint(url="https://legumeinfo.org/tools/search/pangene"),
        input_types=["gene_list"],
        output_types=["ortholog_list"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 12. PEANUTBASE - Peanut Genomics Database
    # =========================================================================
    Tool(
        tool_id="peanutbase_blast",
        name="PeanutBase BLAST",
        category=ToolCategory.BLAST,
        database="PeanutBase",
        description="BLAST against peanut genomes",
        endpoint=ToolEndpoint(url="https://peanutbase.org/sequenceserver"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Arachis hypogaea", "Arachis duranensis", "Arachis ipaensis"],
    ),
    Tool(
        tool_id="peanutbase_arachismine",
        name="ArachisMine",
        category=ToolCategory.ENRICHMENT,
        database="PeanutBase",
        description="InterMine-based GO enrichment for peanut",
        endpoint=ToolEndpoint(url="https://mines.legumeinfo.org/arachismine"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["Arachis hypogaea"],
    ),
    Tool(
        tool_id="peanutbase_expression",
        name="Peanut Expression Resources",
        category=ToolCategory.EXPRESSION,
        database="PeanutBase",
        description="Peanut gene expression data",
        endpoint=ToolEndpoint(url="https://peanutbase.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Arachis hypogaea"],
    ),

    # =========================================================================
    # 13. SORGHUMBASE - Sorghum Genomics Database
    # =========================================================================
    Tool(
        tool_id="sorghumbase_blast",
        name="SorghumBase BLAST",
        category=ToolCategory.BLAST,
        database="SorghumBase",
        description="BLAST against sorghum genomes",
        endpoint=ToolEndpoint(url="https://sorghumbase.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Sorghum bicolor"],
    ),
    Tool(
        tool_id="sorghumbase_pathways",
        name="SorghumBase Plant Reactome",
        category=ToolCategory.PATHWAY,
        database="SorghumBase",
        description="Sorghum metabolic pathways via Plant Reactome",
        endpoint=ToolEndpoint(url="https://sorghumbase.org/pathways"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Sorghum bicolor"],
    ),
    Tool(
        tool_id="sorghumbase_expression",
        name="SorghumBase Expression",
        category=ToolCategory.EXPRESSION,
        database="SorghumBase",
        description="Sorghum gene expression atlas",
        endpoint=ToolEndpoint(url="https://sorghumbase.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Sorghum bicolor"],
    ),

    # =========================================================================
    # 14. CITRUS GENOME DATABASE
    # =========================================================================
    Tool(
        tool_id="citrusdb_blast",
        name="Citrus BLAST",
        category=ToolCategory.BLAST,
        database="CitrusGDB",
        description="BLAST against citrus genomes",
        endpoint=ToolEndpoint(url="https://www.citrusgenomedb.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Citrus sinensis", "Citrus clementina", "Citrus maxima"],
    ),
    Tool(
        tool_id="citrusdb_citruscyc",
        name="CitrusCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="CitrusGDB",
        description="Citrus metabolic pathway database",
        endpoint=ToolEndpoint(url="https://www.citrusgenomedb.org/pathway"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Citrus sinensis"],
    ),
    Tool(
        tool_id="citrusdb_expression",
        name="Citrus Expression Heatmap",
        category=ToolCategory.EXPRESSION,
        database="CitrusGDB",
        description="Gene expression in citrus tissues",
        endpoint=ToolEndpoint(url="https://www.citrusgenomedb.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_heatmap"],
        organisms=["Citrus sinensis"],
    ),

    # =========================================================================
    # 15. VACCINIUM GDB - Blueberry/Cranberry Database
    # =========================================================================
    Tool(
        tool_id="vaccinium_blast",
        name="Vaccinium BLAST",
        category=ToolCategory.BLAST,
        database="VacciniumGDB",
        description="BLAST against blueberry and cranberry genomes",
        endpoint=ToolEndpoint(url="https://www.vaccinium.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Vaccinium corymbosum", "Vaccinium macrocarpon"],
    ),
    Tool(
        tool_id="vaccinium_pathwaycyc",
        name="VacciniumCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="VacciniumGDB",
        description="Vaccinium metabolic pathways",
        endpoint=ToolEndpoint(url="https://www.vaccinium.org/pathway"),
        input_types=["gene_list"],
        output_types=["pathway_list"],
        organisms=["Vaccinium corymbosum"],
    ),
    Tool(
        tool_id="vaccinium_expression",
        name="Vaccinium Expression Heatmap",
        category=ToolCategory.EXPRESSION,
        database="VacciniumGDB",
        description="Gene expression across Vaccinium tissues",
        endpoint=ToolEndpoint(url="https://www.vaccinium.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_heatmap"],
        organisms=["Vaccinium corymbosum"],
    ),

    # =========================================================================
    # 16. TREEGENES - Forest Tree Genome Database
    # =========================================================================
    Tool(
        tool_id="treegenes_blast",
        name="TreeGenes BLAST",
        category=ToolCategory.BLAST,
        database="TreeGenes",
        description="BLAST against forest tree genomes",
        endpoint=ToolEndpoint(url="https://treegenesdb.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Populus trichocarpa", "Pinus taeda", "Eucalyptus grandis"],
    ),
    Tool(
        tool_id="treegenes_cartogratree",
        name="CartograTree",
        category=ToolCategory.VARIATION,
        database="TreeGenes",
        description="Geographic visualization of tree genetic variation",
        endpoint=ToolEndpoint(url="https://treegenesdb.org/cartogratree"),
        input_types=["region", "species"],
        output_types=["variation_map"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 17. MUSABASE - Banana/Plantain Database
    # =========================================================================
    Tool(
        tool_id="musabase_blast",
        name="MusaBase BLAST",
        category=ToolCategory.BLAST,
        database="MusaBase",
        description="BLAST against banana/plantain genomes",
        endpoint=ToolEndpoint(url="https://musabase.org/tools/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Musa acuminata", "Musa balbisiana"],
    ),
    Tool(
        tool_id="musabase_breeding",
        name="MusaBase Breeding Tools",
        category=ToolCategory.BREEDING,
        database="MusaBase",
        description="Banana breeding analysis and selection",
        endpoint=ToolEndpoint(url="https://musabase.org/breeders"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values"],
        organisms=["Musa acuminata"],
    ),

    # =========================================================================
    # 18. SWEETPOTATOBASE
    # =========================================================================
    Tool(
        tool_id="sweetpotatobase_blast",
        name="SweetPotatoBase BLAST",
        category=ToolCategory.BLAST,
        database="SweetPotatoBase",
        description="BLAST against sweet potato genome",
        endpoint=ToolEndpoint(url="https://sweetpotatobase.org/tools/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Ipomoea batatas"],
    ),
    Tool(
        tool_id="sweetpotatobase_breeding",
        name="SweetPotatoBase Breeding",
        category=ToolCategory.BREEDING,
        database="SweetPotatoBase",
        description="Sweet potato breeding tools and genomic selection",
        endpoint=ToolEndpoint(url="https://sweetpotatobase.org/breeders"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values"],
        organisms=["Ipomoea batatas"],
    ),

    # =========================================================================
    # 19. YAMBASE
    # =========================================================================
    Tool(
        tool_id="yambase_blast",
        name="YamBase BLAST",
        category=ToolCategory.BLAST,
        database="YamBase",
        description="BLAST against yam genomes",
        endpoint=ToolEndpoint(url="https://yambase.org/tools/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Dioscorea rotundata", "Dioscorea alata"],
    ),
    Tool(
        tool_id="yambase_breeding",
        name="YamBase Breeding",
        category=ToolCategory.BREEDING,
        database="YamBase",
        description="Yam breeding tools and selection",
        endpoint=ToolEndpoint(url="https://yambase.org/breeders"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values"],
        organisms=["Dioscorea rotundata"],
    ),

    # =========================================================================
    # 20. T3 - Triticeae Toolbox (Wheat, Barley, Oat)
    # =========================================================================
    Tool(
        tool_id="t3_blast",
        name="T3 BLAST",
        category=ToolCategory.BLAST,
        database="T3",
        description="BLAST against wheat, barley, oat genomes",
        endpoint=ToolEndpoint(url="https://triticeaetoolbox.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Triticum aestivum", "Hordeum vulgare", "Avena sativa"],
    ),
    Tool(
        tool_id="t3_gwas",
        name="T3 GWAS",
        category=ToolCategory.QTL,
        database="T3",
        description="Genome-wide association analysis for Triticeae",
        endpoint=ToolEndpoint(url="https://triticeaetoolbox.org/gwas"),
        input_types=["phenotype_data", "genotype_data"],
        output_types=["gwas_results"],
        organisms=["Triticum aestivum", "Hordeum vulgare", "Avena sativa"],
    ),
    Tool(
        tool_id="t3_genomic_selection",
        name="T3 Genomic Selection",
        category=ToolCategory.BREEDING,
        database="T3",
        description="Genomic selection and breeding value prediction",
        endpoint=ToolEndpoint(url="https://triticeaetoolbox.org/gs"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values"],
        organisms=["Triticum aestivum", "Hordeum vulgare"],
    ),

    # =========================================================================
    # 21. PLANTEOME - Plant Ontology Database
    # =========================================================================
    Tool(
        tool_id="planteome_enrichment",
        name="Planteome GO Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="Planteome",
        description="GO enrichment using plant-specific ontologies",
        endpoint=ToolEndpoint(url="https://planteome.org/amigo"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="planteome_annotation",
        name="Planteome Annotation",
        category=ToolCategory.ANNOTATION,
        database="Planteome",
        description="Plant ontology-based gene annotation",
        endpoint=ToolEndpoint(url="https://planteome.org"),
        input_types=["gene_list"],
        output_types=["annotation"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 22. PLANT METABOLIC PATHWAY DATABASES (PMN/PlantCyc)
    # =========================================================================
    Tool(
        tool_id="pmn_plantcyc",
        name="PlantCyc Pathways",
        category=ToolCategory.PATHWAY,
        database="PMN",
        description="Comprehensive plant metabolic pathways",
        endpoint=ToolEndpoint(url="https://plantcyc.org"),
        input_types=["gene_list"],
        output_types=["pathway_list", "pathway_diagram"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="pmn_enrichment",
        name="PMN Pathway Enrichment",
        category=ToolCategory.ENRICHMENT,
        database="PMN",
        description="Metabolic pathway enrichment analysis",
        endpoint=ToolEndpoint(url="https://plantcyc.org/tools"),
        input_types=["gene_list"],
        output_types=["enrichment_results"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 23. HYMENOPTERA GENOME DATABASE
    # =========================================================================
    Tool(
        tool_id="hymenoptera_blast",
        name="Hymenoptera BLAST",
        category=ToolCategory.BLAST,
        database="HymenopteraGDB",
        description="BLAST against bee, ant, wasp genomes",
        endpoint=ToolEndpoint(url="https://hymenopteragenome.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Apis mellifera", "Bombus terrestris", "Nasonia vitripennis"],
    ),
    Tool(
        tool_id="hymenoptera_expression",
        name="BeeBase Expression",
        category=ToolCategory.EXPRESSION,
        database="HymenopteraGDB",
        description="Honey bee gene expression data",
        endpoint=ToolEndpoint(url="https://hymenopteragenome.org/beebase/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Apis mellifera"],
    ),

    # =========================================================================
    # 24. i5K WORKSPACE - Arthropod Genomes
    # =========================================================================
    Tool(
        tool_id="i5k_blast",
        name="i5K BLAST",
        category=ToolCategory.BLAST,
        database="i5K",
        description="BLAST against arthropod genomes",
        endpoint=ToolEndpoint(url="https://i5k.nal.usda.gov/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["multi"],  # Many arthropod species
    ),
    Tool(
        tool_id="i5k_apollo",
        name="Apollo Annotation Editor",
        category=ToolCategory.ANNOTATION,
        database="i5K",
        description="Collaborative genome annotation",
        endpoint=ToolEndpoint(url="https://apollo.nal.usda.gov"),
        input_types=["sequence", "gene_model"],
        output_types=["annotation"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 25. AGBASE - Agricultural Gene Ontology
    # =========================================================================
    Tool(
        tool_id="agbase_goanna",
        name="GOanna",
        category=ToolCategory.ANNOTATION,
        database="AgBase",
        description="GO annotation based on sequence similarity",
        endpoint=ToolEndpoint(url="https://agbase.arizona.edu/goanna"),
        input_types=["sequence"],
        output_types=["go_annotation"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="agbase_goretriever",
        name="GORetriever",
        category=ToolCategory.ENRICHMENT,
        database="AgBase",
        description="Retrieve GO annotations for gene lists",
        endpoint=ToolEndpoint(url="https://agbase.arizona.edu/goretriever"),
        input_types=["gene_list"],
        output_types=["go_annotation"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 26. BOVINE GENOME DATABASE
    # =========================================================================
    Tool(
        tool_id="bovinegenome_blast",
        name="Bovine BLAST",
        category=ToolCategory.BLAST,
        database="BovineGDB",
        description="BLAST against cattle genome",
        endpoint=ToolEndpoint(url="https://bovinegenome.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Bos taurus"],
    ),
    Tool(
        tool_id="bovinegenome_expression",
        name="Bovine Expression Atlas",
        category=ToolCategory.EXPRESSION,
        database="BovineGDB",
        description="Cattle gene expression across tissues",
        endpoint=ToolEndpoint(url="https://bovinegenome.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Bos taurus"],
    ),

    # =========================================================================
    # 27. FAANG - Functional Annotation of Animal Genomes
    # =========================================================================
    Tool(
        tool_id="faang_data_portal",
        name="FAANG Data Portal",
        category=ToolCategory.EXPRESSION,
        database="FAANG",
        description="Functional genomics data for farm animals",
        endpoint=ToolEndpoint(url="https://data.faang.org"),
        input_types=["gene_list", "region"],
        output_types=["expression_data", "epigenome_data"],
        organisms=["Bos taurus", "Sus scrofa", "Gallus gallus", "Ovis aries"],
    ),

    # =========================================================================
    # 28. ENSEMBL PLANTS
    # =========================================================================
    Tool(
        tool_id="ensembl_plants_blast",
        name="Ensembl Plants BLAST",
        category=ToolCategory.BLAST,
        database="EnsemblPlants",
        description="BLAST against all Ensembl plant genomes",
        endpoint=ToolEndpoint(url="https://plants.ensembl.org/Multi/Tools/Blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="ensembl_plants_biomart",
        name="Ensembl Plants BioMart",
        category=ToolCategory.ORTHOLOG,
        database="EnsemblPlants",
        description="Query plant orthologs and gene information",
        endpoint=ToolEndpoint(url="https://plants.ensembl.org/biomart"),
        input_types=["gene_list"],
        output_types=["ortholog_list", "gene_info"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 29. GRIN - Germplasm Resources Information Network
    # =========================================================================
    Tool(
        tool_id="grin_germplasm_search",
        name="GRIN Germplasm Search",
        category=ToolCategory.PHENOTYPE,
        database="GRIN",
        description="Search USDA germplasm collections",
        endpoint=ToolEndpoint(url="https://npgsweb.ars-grin.gov/gringlobal/search"),
        input_types=["taxon", "trait"],
        output_types=["germplasm_list"],
        organisms=["multi"],
    ),
    Tool(
        tool_id="grin_eval_data",
        name="GRIN Evaluation Data",
        category=ToolCategory.PHENOTYPE,
        database="GRIN",
        description="Phenotypic evaluation data for germplasm",
        endpoint=ToolEndpoint(url="https://npgsweb.ars-grin.gov/gringlobal/descriptors"),
        input_types=["accession_list"],
        output_types=["phenotype_data"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 30. CROP ONTOLOGY
    # =========================================================================
    Tool(
        tool_id="crop_ontology_search",
        name="Crop Ontology Search",
        category=ToolCategory.ANNOTATION,
        database="CropOntology",
        description="Search crop trait ontology terms",
        endpoint=ToolEndpoint(url="https://cropontology.org/search"),
        input_types=["trait"],
        output_types=["ontology_terms"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 31. AGROPORTAL
    # =========================================================================
    Tool(
        tool_id="agroportal_annotator",
        name="AgroPortal Annotator",
        category=ToolCategory.ANNOTATION,
        database="AgroPortal",
        description="Annotate text with agricultural ontology terms",
        endpoint=ToolEndpoint(url="https://agroportal.lirmm.fr/annotator"),
        input_types=["text"],
        output_types=["annotation"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 32. CUCURBIT GENOMICS DATABASE
    # =========================================================================
    Tool(
        tool_id="cucurbit_blast",
        name="Cucurbit BLAST",
        category=ToolCategory.BLAST,
        database="CucurbitGDB",
        description="BLAST against cucumber, melon, watermelon genomes",
        endpoint=ToolEndpoint(url="http://cucurbitgenomics.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Cucumis sativus", "Cucumis melo", "Citrullus lanatus"],
    ),
    Tool(
        tool_id="cucurbit_expression",
        name="Cucurbit Expression Database",
        category=ToolCategory.EXPRESSION,
        database="CucurbitGDB",
        description="Gene expression in cucurbit species",
        endpoint=ToolEndpoint(url="http://cucurbitgenomics.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Cucumis sativus", "Cucumis melo"],
    ),

    # =========================================================================
    # 33. PULSE CROP DATABASE
    # =========================================================================
    Tool(
        tool_id="pulsedb_blast",
        name="PulseDB BLAST",
        category=ToolCategory.BLAST,
        database="PulseDB",
        description="BLAST against lentil, chickpea, common bean genomes",
        endpoint=ToolEndpoint(url="https://www.pulsedb.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Lens culinaris", "Cicer arietinum", "Phaseolus vulgaris"],
    ),

    # =========================================================================
    # 34. MEDICAGO ANALYSIS PORTAL
    # =========================================================================
    Tool(
        tool_id="medicago_blast",
        name="Medicago BLAST",
        category=ToolCategory.BLAST,
        database="MedicagoPortal",
        description="BLAST against Medicago truncatula genome",
        endpoint=ToolEndpoint(url="https://medicago.toulouse.inra.fr/MtrunA17r5.0-ANR/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Medicago truncatula"],
    ),
    Tool(
        tool_id="medicago_expression",
        name="Medicago Expression Atlas",
        category=ToolCategory.EXPRESSION,
        database="MedicagoPortal",
        description="Gene expression in Medicago tissues",
        endpoint=ToolEndpoint(url="https://medicago.toulouse.inra.fr/MtExpress"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Medicago truncatula"],
    ),

    # =========================================================================
    # 35. BAR - Bio-Analytic Resource for Plant Biology
    # =========================================================================
    Tool(
        tool_id="bar_efp",
        name="eFP Browser",
        category=ToolCategory.EXPRESSION,
        database="BAR",
        description="Electronic Fluorescent Pictograph for gene expression",
        endpoint=ToolEndpoint(url="https://bar.utoronto.ca/efp/cgi-bin/efpWeb.cgi"),
        input_types=["gene_list"],
        output_types=["expression_visualization"],
        organisms=["Arabidopsis thaliana", "Solanum lycopersicum", "Populus trichocarpa"],
    ),
    Tool(
        tool_id="bar_expressolog",
        name="Expressolog",
        category=ToolCategory.ORTHOLOG,
        database="BAR",
        description="Find orthologs with similar expression patterns",
        endpoint=ToolEndpoint(url="https://bar.utoronto.ca/expressolog"),
        input_types=["gene_list"],
        output_types=["ortholog_list"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 36. EUROPEAN VARIATION ARCHIVE (EVA)
    # =========================================================================
    Tool(
        tool_id="eva_variant_search",
        name="EVA Variant Search",
        category=ToolCategory.VARIATION,
        database="EVA",
        description="Search genetic variants across species",
        endpoint=ToolEndpoint(url="https://www.ebi.ac.uk/eva/?variant-browser"),
        input_types=["region", "gene"],
        output_types=["variant_list"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 37. WHEATIS - Wheat Information System
    # =========================================================================
    Tool(
        tool_id="wheatis_search",
        name="WheatIS Data Search",
        category=ToolCategory.ANNOTATION,
        database="WheatIS",
        description="Search wheat genomic resources across databases",
        endpoint=ToolEndpoint(url="https://urgi.versailles.inrae.fr/wheatis"),
        input_types=["gene", "trait"],
        output_types=["data_links"],
        organisms=["Triticum aestivum"],
    ),

    # =========================================================================
    # 38. CYVERSE - Computational Infrastructure
    # =========================================================================
    Tool(
        tool_id="cyverse_blast",
        name="CyVerse BLAST",
        category=ToolCategory.BLAST,
        database="CyVerse",
        description="BLAST via CyVerse Discovery Environment",
        endpoint=ToolEndpoint(url="https://de.cyverse.org"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 39. EBS - Enterprise Breeding System
    # =========================================================================
    Tool(
        tool_id="ebs_breeding",
        name="EBS Breeding Analysis",
        category=ToolCategory.BREEDING,
        database="EBS",
        description="Enterprise breeding management and analysis",
        endpoint=ToolEndpoint(url="https://ebs.excellenceinbreeding.org"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_values"],
        organisms=["multi"],
        requires_account=True,
    ),

    # =========================================================================
    # 40. BIMS - Breeding Information Management System
    # =========================================================================
    Tool(
        tool_id="bims_analysis",
        name="BIMS Breeding Analysis",
        category=ToolCategory.BREEDING,
        database="BIMS",
        description="Integrated breeding data management and analysis",
        endpoint=ToolEndpoint(url="https://breedwithbims.org"),
        input_types=["genotype_data", "phenotype_data"],
        output_types=["breeding_analysis"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 41. IBEETLE-BASE - Beetle Functional Genomics
    # =========================================================================
    Tool(
        tool_id="ibeetle_blast",
        name="iBeetle BLAST",
        category=ToolCategory.BLAST,
        database="iBeetleBase",
        description="BLAST against Tribolium castaneum genome",
        endpoint=ToolEndpoint(url="http://ibeetle-base.uni-goettingen.de/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Tribolium castaneum"],
    ),
    Tool(
        tool_id="ibeetle_rnai",
        name="iBeetle RNAi Phenotypes",
        category=ToolCategory.PHENOTYPE,
        database="iBeetleBase",
        description="RNAi phenotype data for beetle genes",
        endpoint=ToolEndpoint(url="http://ibeetle-base.uni-goettingen.de/search"),
        input_types=["gene_list"],
        output_types=["phenotype_data"],
        organisms=["Tribolium castaneum"],
    ),

    # =========================================================================
    # 42. CITRUS GREENING (HUANGLONGBING) DATABASE
    # =========================================================================
    Tool(
        tool_id="citrusgreening_blast",
        name="Citrus Greening BLAST",
        category=ToolCategory.BLAST,
        database="CitrusGreening",
        description="BLAST against citrus greening pathogens",
        endpoint=ToolEndpoint(url="https://citrusgreening.org/blast"),
        input_types=["sequence"],
        output_types=["blast_hits"],
        organisms=["Candidatus Liberibacter asiaticus", "Citrus sinensis"],
    ),
    Tool(
        tool_id="citrusgreening_expression",
        name="HLB Expression Data",
        category=ToolCategory.EXPRESSION,
        database="CitrusGreening",
        description="Gene expression in HLB-infected citrus",
        endpoint=ToolEndpoint(url="https://citrusgreening.org/expression"),
        input_types=["gene_list"],
        output_types=["expression_matrix"],
        organisms=["Citrus sinensis"],
    ),

    # =========================================================================
    # 43. MICROPUBLICATION
    # =========================================================================
    Tool(
        tool_id="micropub_search",
        name="microPublication Search",
        category=ToolCategory.ANNOTATION,
        database="microPublication",
        description="Search peer-reviewed brief scientific findings",
        endpoint=ToolEndpoint(url="https://www.micropublication.org/search"),
        input_types=["gene", "phenotype"],
        output_types=["publication_list"],
        organisms=["multi"],
    ),

    # =========================================================================
    # 44. NATIONAL ANIMAL DISEASE CENTER
    # =========================================================================
    Tool(
        tool_id="nadc_pathogen_db",
        name="NADC Pathogen Database",
        category=ToolCategory.VARIATION,
        database="NADC",
        description="Animal pathogen genomic data",
        endpoint=ToolEndpoint(url="https://www.ars.usda.gov/midwest-area/ames/nadc"),
        input_types=["pathogen"],
        output_types=["genome_data"],
        organisms=["multi"],
    ),
]


class ToolRegistry:
    """
    Registry of available tools across AgBioData databases.

    Usage:
        registry = ToolRegistry()

        # Find BLAST tools
        blast_tools = registry.find_tools(category=ToolCategory.BLAST)

        # Find tools for a specific database
        maize_tools = registry.find_tools(database="MaizeGDB")

        # Find enrichment tools for maize
        tools = registry.find_tools(
            category=ToolCategory.ENRICHMENT,
            organism="Zea mays"
        )
    """

    def __init__(self, load_defaults: bool = True):
        self._tools: Dict[str, Tool] = {}

        if load_defaults:
            for tool in KNOWN_TOOLS:
                self.register(tool)

    def register(self, tool: Tool) -> None:
        """Register a tool."""
        self._tools[tool.tool_id] = tool
        logger.debug(f"Registered tool: {tool.tool_id}")

    def get(self, tool_id: str) -> Optional[Tool]:
        """Get a tool by ID."""
        return self._tools.get(tool_id)

    def find_tools(
        self,
        category: Optional[ToolCategory] = None,
        database: Optional[str] = None,
        organism: Optional[str] = None,
        input_type: Optional[str] = None,
    ) -> List[Tool]:
        """
        Find tools matching criteria.

        Args:
            category: Filter by tool category
            database: Filter by database
            organism: Filter by supported organism
            input_type: Filter by input type (e.g., "gene_list")
        """
        results = []

        for tool in self._tools.values():
            if category and tool.category != category:
                continue
            if database and tool.database != database:
                continue
            if organism:
                if "multi" not in tool.organisms and organism not in tool.organisms:
                    continue
            if input_type and input_type not in tool.input_types:
                continue

            results.append(tool)

        return results

    def list_categories(self) -> List[str]:
        """List all tool categories with available tools."""
        categories = set()
        for tool in self._tools.values():
            categories.add(tool.category.value)
        return sorted(categories)

    def list_databases(self) -> List[str]:
        """List all databases with registered tools."""
        databases = set()
        for tool in self._tools.values():
            databases.add(tool.database)
        return sorted(databases)

    def get_tools_summary(self) -> Dict[str, Any]:
        """Get summary of registered tools."""
        by_category: Dict[str, int] = {}
        by_database: Dict[str, int] = {}

        for tool in self._tools.values():
            cat = tool.category.value
            by_category[cat] = by_category.get(cat, 0) + 1

            db = tool.database
            by_database[db] = by_database.get(db, 0) + 1

        return {
            "total_tools": len(self._tools),
            "by_category": by_category,
            "by_database": by_database,
        }
