"""
Sol Genomics Network (SGN) REST API Client.

This module provides a client for querying the Sol Genomics Network (SGN)
at https://solgenomics.net for Solanaceae genomic data.

Supported species:
- Tomato (Solanum lycopersicum)
- Potato (Solanum tuberosum)
- Pepper (Capsicum annuum)
- Eggplant (Solanum melongena)
- Tobacco (Nicotiana tabacum)
- Nicotiana benthamiana
- Petunia (Petunia hybrida)

Features:
- Search genes/loci by name or symbol
- Get gene/locus details and annotations
- Search phenotypes and traits
- Get QTL information
- Search markers
- BrAPI (Breeding API) v2 support for standardized data access
- Rate limiting (respectful of SGN server)
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation:
- SGN: https://solgenomics.net/help/index.pl
- BrAPI: https://brapi.org/specification

Example usage:
    # Create client
    client = SGNClient()

    # Search for a locus
    results = client.search_loci("SlERF")

    # Get locus details
    locus = client.get_locus(12345)

    # Search phenotypes
    phenotypes = client.search_phenotypes("fruit_color")

    # Get QTL information
    qtls = client.search_qtls("fw2.2")
"""

import hashlib
import json
import logging
import re
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union
from urllib.parse import quote, urljoin

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


# =============================================================================
# Configuration
# =============================================================================

SGN_BASE_URL = "https://solgenomics.net"
BRAPI_BASE_URL = "https://solgenomics.net/brapi/v2"

# Rate limiting - be respectful of SGN servers
DEFAULT_RATE_LIMIT = 2.0  # requests per second (conservative)
DEFAULT_CACHE_TTL = 300  # cache TTL in seconds (5 minutes)
DEFAULT_TIMEOUT = 60  # request timeout in seconds (BLAST can be slow)


class SGNSpecies(Enum):
    """Supported species in SGN."""

    TOMATO = "Solanum lycopersicum"
    POTATO = "Solanum tuberosum"
    PEPPER = "Capsicum annuum"
    EGGPLANT = "Solanum melongena"
    TOBACCO = "Nicotiana tabacum"
    N_BENTHAMIANA = "Nicotiana benthamiana"
    PETUNIA = "Petunia hybrida"


# Species name mapping for queries
SPECIES_ALIASES = {
    "tomato": SGNSpecies.TOMATO,
    "solanum lycopersicum": SGNSpecies.TOMATO,
    "s. lycopersicum": SGNSpecies.TOMATO,
    "potato": SGNSpecies.POTATO,
    "solanum tuberosum": SGNSpecies.POTATO,
    "s. tuberosum": SGNSpecies.POTATO,
    "pepper": SGNSpecies.PEPPER,
    "capsicum annuum": SGNSpecies.PEPPER,
    "c. annuum": SGNSpecies.PEPPER,
    "eggplant": SGNSpecies.EGGPLANT,
    "solanum melongena": SGNSpecies.EGGPLANT,
    "tobacco": SGNSpecies.TOBACCO,
    "nicotiana tabacum": SGNSpecies.TOBACCO,
    "n. tabacum": SGNSpecies.TOBACCO,
    "nicotiana benthamiana": SGNSpecies.N_BENTHAMIANA,
    "n. benthamiana": SGNSpecies.N_BENTHAMIANA,
    "petunia": SGNSpecies.PETUNIA,
    "petunia hybrida": SGNSpecies.PETUNIA,
}


# =============================================================================
# Solanaceae Domain-Specific Data
# =============================================================================

# Tomato chromosome information (Solanum lycopersicum SL4.0)
TOMATO_CHROMOSOMES = {
    "SL4.0ch01": {"length": 90863682, "name": "Chromosome 1", "centromere_approx": 45000000},
    "SL4.0ch02": {"length": 53473368, "name": "Chromosome 2", "centromere_approx": 26000000},
    "SL4.0ch03": {"length": 65298490, "name": "Chromosome 3", "centromere_approx": 32000000},
    "SL4.0ch04": {"length": 64459972, "name": "Chromosome 4", "centromere_approx": 32000000},
    "SL4.0ch05": {"length": 65269487, "name": "Chromosome 5", "centromere_approx": 32000000},
    "SL4.0ch06": {"length": 46041636, "name": "Chromosome 6", "centromere_approx": 23000000},
    "SL4.0ch07": {"length": 65869524, "name": "Chromosome 7", "centromere_approx": 33000000},
    "SL4.0ch08": {"length": 63032956, "name": "Chromosome 8", "centromere_approx": 31000000},
    "SL4.0ch09": {"length": 67662091, "name": "Chromosome 9", "centromere_approx": 34000000},
    "SL4.0ch10": {"length": 64834914, "name": "Chromosome 10", "centromere_approx": 32000000},
    "SL4.0ch11": {"length": 54379777, "name": "Chromosome 11", "centromere_approx": 27000000},
    "SL4.0ch12": {"length": 66688036, "name": "Chromosome 12", "centromere_approx": 33000000},
}

# Potato chromosome information (Solanum tuberosum DM v6.1)
POTATO_CHROMOSOMES = {
    "chr01": {"length": 88663952, "name": "Chromosome 1"},
    "chr02": {"length": 48614681, "name": "Chromosome 2"},
    "chr03": {"length": 62190286, "name": "Chromosome 3"},
    "chr04": {"length": 72208621, "name": "Chromosome 4"},
    "chr05": {"length": 52070158, "name": "Chromosome 5"},
    "chr06": {"length": 59532097, "name": "Chromosome 6"},
    "chr07": {"length": 56760843, "name": "Chromosome 7"},
    "chr08": {"length": 56938457, "name": "Chromosome 8"},
    "chr09": {"length": 61540751, "name": "Chromosome 9"},
    "chr10": {"length": 59756223, "name": "Chromosome 10"},
    "chr11": {"length": 45475667, "name": "Chromosome 11"},
    "chr12": {"length": 61165649, "name": "Chromosome 12"},
}

# Important tomato fruit quality genes
TOMATO_FRUIT_QUALITY_GENES = {
    # Fruit size genes
    "fw2.2": {"description": "FRUIT WEIGHT 2.2 - major fruit size QTL", "category": "fruit_size"},
    "fw3.2": {"description": "FRUIT WEIGHT 3.2 - fruit size QTL", "category": "fruit_size"},
    "fw11.3": {"description": "FRUIT WEIGHT 11.3 - fruit size QTL", "category": "fruit_size"},
    "CNR": {"description": "Cell Number Regulator - fruit size", "category": "fruit_size"},
    "SUN": {"description": "Fruit elongation gene", "category": "fruit_shape"},
    "OVATE": {"description": "Fruit shape regulator (pear-shaped)", "category": "fruit_shape"},
    "FASCIATED": {"description": "Locule number/fruit size", "category": "fruit_size"},
    "LOCULE_NUMBER": {"description": "Locule number regulator (lc)", "category": "fruit_size"},
    # Color genes
    "PSY1": {
        "description": "Phytoene synthase 1 - lycopene biosynthesis",
        "category": "fruit_color",
    },
    "PSY2": {
        "description": "Phytoene synthase 2 - chromoplast carotenoids",
        "category": "fruit_color",
    },
    "SGR1": {"description": "STAY-GREEN 1 - chlorophyll degradation", "category": "fruit_color"},
    "CYC-B": {"description": "Lycopene beta-cyclase - beta-carotene", "category": "fruit_color"},
    "ZISO": {"description": "Zeta-carotene isomerase", "category": "fruit_color"},
    "r": {"description": "Yellow flesh color", "category": "fruit_color"},
    "t": {"description": "Tangerine color", "category": "fruit_color"},
    "gh": {"description": "Green flesh", "category": "fruit_color"},
    "hp1": {"description": "High pigment 1 - increased carotenoids", "category": "fruit_color"},
    "hp2": {"description": "High pigment 2 - increased carotenoids", "category": "fruit_color"},
    "og": {
        "description": "Old gold (crimson) - beta-carotene accumulation",
        "category": "fruit_color",
    },
    # Ripening genes
    "RIN": {"description": "RIPENING INHIBITOR - MADS-box TF", "category": "ripening"},
    "NOR": {"description": "NON-RIPENING - NAC TF", "category": "ripening"},
    "CNR": {"description": "COLORLESS NON-RIPENING - SBP-box TF", "category": "ripening"},
    "ACS2": {"description": "ACC synthase 2 - ethylene biosynthesis", "category": "ripening"},
    "ACS4": {"description": "ACC synthase 4 - ethylene biosynthesis", "category": "ripening"},
    "ACO1": {"description": "ACC oxidase 1 - ethylene biosynthesis", "category": "ripening"},
    "ETR3": {"description": "Ethylene receptor 3 (NR)", "category": "ripening"},
    "Nr": {"description": "Never ripe - ethylene receptor mutant", "category": "ripening"},
    "rin": {"description": "Ripening inhibitor mutant", "category": "ripening"},
    "nor": {"description": "Non-ripening mutant", "category": "ripening"},
    # Flavor and quality
    "LIN5": {"description": "Cell wall invertase - sugar content", "category": "flavor"},
    "LIN6": {"description": "Cell wall invertase - Brix", "category": "flavor"},
    "LIN7": {"description": "Cell wall invertase - fruit set", "category": "flavor"},
    "AAT1": {"description": "Alcohol acyltransferase - aroma volatiles", "category": "flavor"},
    "TOMLOX": {"description": "Lipoxygenase - flavor volatiles", "category": "flavor"},
    "ADH2": {"description": "Alcohol dehydrogenase - flavor", "category": "flavor"},
    "CXES": {"description": "Carboxylesterase - flavor esters", "category": "flavor"},
    "PG": {"description": "Polygalacturonase - softening", "category": "texture"},
    "PME": {"description": "Pectin methylesterase - texture", "category": "texture"},
    "EXP1": {"description": "Expansin - cell wall loosening", "category": "texture"},
}

# Tomato disease resistance genes
TOMATO_DISEASE_RESISTANCE_GENES = {
    # Late blight resistance (Phytophthora infestans)
    "Ph-1": {
        "description": "Late blight resistance gene 1",
        "pathogen": "Phytophthora infestans",
        "chromosome": "7",
    },
    "Ph-2": {
        "description": "Late blight resistance gene 2",
        "pathogen": "Phytophthora infestans",
        "chromosome": "10",
    },
    "Ph-3": {
        "description": "Late blight resistance gene 3",
        "pathogen": "Phytophthora infestans",
        "chromosome": "9",
    },
    "Ph-4": {
        "description": "Late blight resistance gene 4",
        "pathogen": "Phytophthora infestans",
        "chromosome": "2",
    },
    "Ph-5": {
        "description": "Late blight resistance gene 5",
        "pathogen": "Phytophthora infestans",
        "chromosome": "1",
    },
    # Fusarium wilt resistance
    "I": {
        "description": "Fusarium wilt resistance (race 1)",
        "pathogen": "Fusarium oxysporum f.sp. lycopersici",
        "chromosome": "11",
    },
    "I-2": {
        "description": "Fusarium wilt resistance (race 2)",
        "pathogen": "Fusarium oxysporum f.sp. lycopersici",
        "chromosome": "11",
    },
    "I-3": {
        "description": "Fusarium wilt resistance (race 3)",
        "pathogen": "Fusarium oxysporum f.sp. lycopersici",
        "chromosome": "7",
    },
    "I-7": {
        "description": "Fusarium wilt resistance (race 1,2,3)",
        "pathogen": "Fusarium oxysporum f.sp. lycopersici",
        "chromosome": "8",
    },
    # Verticillium wilt resistance
    "Ve1": {
        "description": "Verticillium wilt resistance 1",
        "pathogen": "Verticillium dahliae",
        "chromosome": "9",
    },
    "Ve2": {
        "description": "Verticillium wilt resistance 2",
        "pathogen": "Verticillium dahliae",
        "chromosome": "9",
    },
    # Bacterial diseases
    "Pto": {
        "description": "Bacterial speck resistance",
        "pathogen": "Pseudomonas syringae pv. tomato",
        "chromosome": "5",
    },
    "Prf": {
        "description": "Required for Pto resistance",
        "pathogen": "Pseudomonas syringae pv. tomato",
        "chromosome": "5",
    },
    "Bs4": {
        "description": "Bacterial spot resistance",
        "pathogen": "Xanthomonas campestris",
        "chromosome": "5",
    },
    "Rx4": {
        "description": "Bacterial spot resistance (race T4)",
        "pathogen": "Xanthomonas perforans",
        "chromosome": "11",
    },
    # Viral diseases
    "Tm-1": {
        "description": "Tobacco mosaic virus resistance 1",
        "pathogen": "ToMV",
        "chromosome": "2",
    },
    "Tm-2": {
        "description": "Tobacco mosaic virus resistance 2",
        "pathogen": "ToMV",
        "chromosome": "9",
    },
    "Tm-2a": {"description": "TMV resistance allele 2a", "pathogen": "ToMV", "chromosome": "9"},
    "Sw-5": {
        "description": "Tomato spotted wilt virus resistance",
        "pathogen": "TSWV",
        "chromosome": "9",
    },
    "Ty-1": {
        "description": "Tomato yellow leaf curl virus resistance 1",
        "pathogen": "TYLCV",
        "chromosome": "6",
    },
    "Ty-2": {"description": "TYLCV resistance 2", "pathogen": "TYLCV", "chromosome": "11"},
    "Ty-3": {"description": "TYLCV resistance 3", "pathogen": "TYLCV", "chromosome": "6"},
    "Ty-4": {"description": "TYLCV resistance 4", "pathogen": "TYLCV", "chromosome": "3"},
    # Root-knot nematode resistance
    "Mi-1": {
        "description": "Root-knot nematode resistance",
        "pathogen": "Meloidogyne spp.",
        "chromosome": "6",
    },
    "Mi-3": {
        "description": "Nematode resistance (heat-stable)",
        "pathogen": "Meloidogyne spp.",
        "chromosome": "12",
    },
    "Mi-9": {
        "description": "Nematode resistance (heat-stable)",
        "pathogen": "Meloidogyne spp.",
        "chromosome": "6",
    },
    # Fungal diseases
    "Cf-2": {
        "description": "Leaf mold resistance (race 2)",
        "pathogen": "Cladosporium fulvum",
        "chromosome": "6",
    },
    "Cf-4": {
        "description": "Leaf mold resistance (race 4)",
        "pathogen": "Cladosporium fulvum",
        "chromosome": "1",
    },
    "Cf-5": {
        "description": "Leaf mold resistance (race 5)",
        "pathogen": "Cladosporium fulvum",
        "chromosome": "6",
    },
    "Cf-9": {
        "description": "Leaf mold resistance (race 9)",
        "pathogen": "Cladosporium fulvum",
        "chromosome": "1",
    },
    "Ol-1": {
        "description": "Powdery mildew resistance 1",
        "pathogen": "Oidium neolycopersici",
        "chromosome": "6",
    },
    "Ol-3": {
        "description": "Powdery mildew resistance 3",
        "pathogen": "Oidium neolycopersici",
        "chromosome": "6",
    },
}

# Potato disease resistance genes
POTATO_DISEASE_RESISTANCE_GENES = {
    # Late blight resistance
    "R1": {
        "description": "Late blight resistance from S. demissum",
        "pathogen": "Phytophthora infestans",
        "source": "S. demissum",
    },
    "R2": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. demissum",
    },
    "R3a": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. demissum",
    },
    "R3b": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. demissum",
    },
    "RB": {
        "description": "Broad-spectrum late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. bulbocastanum",
    },
    "Rpi-blb1": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. bulbocastanum",
    },
    "Rpi-blb2": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. bulbocastanum",
    },
    "Rpi-vnt1": {
        "description": "Late blight resistance",
        "pathogen": "Phytophthora infestans",
        "source": "S. venturii",
    },
    # Virus resistance
    "Rx1": {
        "description": "Potato virus X resistance",
        "pathogen": "PVX",
        "source": "S. tuberosum ssp. andigena",
    },
    "Rx2": {"description": "PVX resistance", "pathogen": "PVX", "source": "S. acaule"},
    "Ry_adg": {
        "description": "Extreme PVY resistance",
        "pathogen": "PVY",
        "source": "S. tuberosum ssp. andigena",
    },
    "Ry_sto": {"description": "PVY resistance", "pathogen": "PVY", "source": "S. stoloniferum"},
    # Nematode resistance
    "Gpa2": {
        "description": "Globodera pallida resistance",
        "pathogen": "PCN",
        "source": "S. tuberosum",
    },
    "Gro1-4": {
        "description": "Globodera rostochiensis resistance",
        "pathogen": "PCN",
        "source": "S. spegazzinii",
    },
    "H1": {
        "description": "PCN resistance from S. tuberosum ssp. andigena",
        "pathogen": "PCN",
        "source": "S. tuberosum ssp. andigena",
    },
}

# Important stress tolerance genes in Solanaceae
SOLANACEAE_STRESS_GENES = {
    # Heat stress
    "HsfA1": {"description": "Heat shock factor A1 - master regulator", "stress_type": "heat"},
    "HsfA2": {"description": "Heat shock factor A2 - thermotolerance", "stress_type": "heat"},
    "HSP70": {"description": "Heat shock protein 70", "stress_type": "heat"},
    "HSP90": {"description": "Heat shock protein 90", "stress_type": "heat"},
    "sHSP": {"description": "Small heat shock proteins", "stress_type": "heat"},
    # Drought stress
    "DREB1": {"description": "Dehydration-responsive element binding 1", "stress_type": "drought"},
    "DREB2": {"description": "Dehydration-responsive element binding 2", "stress_type": "drought"},
    "NCED1": {
        "description": "9-cis-epoxycarotenoid dioxygenase - ABA synthesis",
        "stress_type": "drought",
    },
    "P5CS": {"description": "Pyrroline-5-carboxylate synthase - proline", "stress_type": "drought"},
    "LEA": {"description": "Late embryogenesis abundant proteins", "stress_type": "drought"},
    # Salt stress
    "SOS1": {"description": "Salt Overly Sensitive 1 - Na+/H+ antiporter", "stress_type": "salt"},
    "SOS2": {"description": "Salt Overly Sensitive 2 - kinase", "stress_type": "salt"},
    "SOS3": {"description": "Salt Overly Sensitive 3 - calcium sensor", "stress_type": "salt"},
    "HKT1": {"description": "High-affinity K+ transporter - Na+ exclusion", "stress_type": "salt"},
    "NHX1": {"description": "Na+/H+ antiporter - vacuolar sequestration", "stress_type": "salt"},
    # Cold stress
    "CBF1": {"description": "C-repeat binding factor 1", "stress_type": "cold"},
    "CBF2": {"description": "C-repeat binding factor 2", "stress_type": "cold"},
    "CBF3": {"description": "C-repeat binding factor 3", "stress_type": "cold"},
    "COR15a": {"description": "Cold-regulated 15a", "stress_type": "cold"},
    "ICE1": {"description": "Inducer of CBF expression 1", "stress_type": "cold"},
}

# Tomato transcription factor families important for fruit development
TOMATO_FRUIT_TF_FAMILIES = {
    "MADS-box": {
        "description": "Floral organ identity and fruit development",
        "key_genes": ["RIN", "TAG1", "TAGL1", "TM29", "TM5", "TM4", "FUL1", "FUL2"],
    },
    "NAC": {
        "description": "Senescence and fruit ripening",
        "key_genes": ["NOR", "NAC-NOR", "SlNAC1", "SlNAC4"],
    },
    "SBP-box": {
        "description": "Fruit development and ripening",
        "key_genes": ["CNR", "SlSBP3", "SlSBP15"],
    },
    "AP2/ERF": {
        "description": "Ethylene signaling and stress response",
        "key_genes": ["SlERF6", "SlERF.B3", "SlERF.E1", "SlAP2a"],
    },
    "bHLH": {
        "description": "Fruit pigmentation and development",
        "key_genes": ["SlMYC1", "SlMYC2", "SlGL3"],
    },
    "MYB": {
        "description": "Flavonoid biosynthesis and development",
        "key_genes": ["ANT1", "ANT2", "SlMYB12", "SlMYB75"],
    },
    "HD-Zip": {
        "description": "Fruit cell expansion and differentiation",
        "key_genes": ["LeHB-1", "SlHB15", "SlHB1"],
    },
}

# Solanaceae trait categories
SOLANACEAE_TRAIT_CATEGORIES = {
    "fruit_quality": {
        "description": "Traits related to fruit quality",
        "traits": [
            "fruit_weight",
            "fruit_shape",
            "brix",
            "firmness",
            "shelf_life",
            "color",
            "lycopene",
            "beta_carotene",
        ],
    },
    "disease_resistance": {
        "description": "Disease and pest resistance traits",
        "traits": [
            "late_blight",
            "early_blight",
            "fusarium_wilt",
            "verticillium_wilt",
            "bacterial_wilt",
            "virus_resistance",
            "nematode_resistance",
        ],
    },
    "yield_components": {
        "description": "Yield-related traits",
        "traits": [
            "fruit_number",
            "plant_height",
            "harvest_index",
            "days_to_maturity",
            "inflorescence_type",
        ],
    },
    "abiotic_stress": {
        "description": "Abiotic stress tolerance",
        "traits": [
            "heat_tolerance",
            "drought_tolerance",
            "salt_tolerance",
            "cold_tolerance",
            "flooding_tolerance",
        ],
    },
    "morphology": {
        "description": "Plant morphology traits",
        "traits": [
            "plant_architecture",
            "leaf_shape",
            "internode_length",
            "determinacy",
            "jointless",
        ],
    },
}

# Important tomato populations for QTL mapping
TOMATO_MAPPING_POPULATIONS = {
    "Heinz_1706_x_S_pimpinellifolium": {
        "description": "Introgression line population for wild allele discovery",
        "parent1": "Heinz 1706",
        "parent2": "S. pimpinellifolium LA1589",
        "type": "IL",
    },
    "E6203_x_LA1777": {
        "description": "RIL population for drought tolerance QTLs",
        "parent1": "E6203",
        "parent2": "S. habrochaites LA1777",
        "type": "RIL",
    },
    "M82_x_S_pennellii": {
        "description": "Introgression lines for yield and metabolite QTLs",
        "parent1": "M82",
        "parent2": "S. pennellii LA0716",
        "type": "IL",
    },
    "MAGIC_population": {
        "description": "Multi-parent Advanced Generation Inter-Cross",
        "parents": "8 diverse founders",
        "type": "MAGIC",
    },
}


@dataclass
class SGNConfig:
    """Configuration for SGN client."""

    base_url: str = SGN_BASE_URL
    brapi_url: str = BRAPI_BASE_URL
    rate_limit: float = DEFAULT_RATE_LIMIT
    cache_ttl: int = DEFAULT_CACHE_TTL
    timeout: int = DEFAULT_TIMEOUT
    max_retries: int = 3
    retry_backoff: float = 0.5


# =============================================================================
# Data Classes for Results
# =============================================================================


@dataclass
class LocusInfo:
    """Locus/gene information from SGN."""

    locus_id: int
    locus_name: Optional[str] = None
    locus_symbol: Optional[str] = None
    description: Optional[str] = None
    chromosome: Optional[str] = None
    arm: Optional[str] = None
    organism: Optional[str] = None
    genome_locus: Optional[str] = None
    linkage_group: Optional[str] = None
    common_name: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    gene_activity: Optional[str] = None
    alleles: List[Dict[str, Any]] = field(default_factory=list)
    unigenes: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "locus_id": self.locus_id,
            "locus_name": self.locus_name,
            "locus_symbol": self.locus_symbol,
            "description": self.description,
            "chromosome": self.chromosome,
            "arm": self.arm,
            "organism": self.organism,
            "genome_locus": self.genome_locus,
            "linkage_group": self.linkage_group,
            "common_name": self.common_name,
            "synonyms": self.synonyms,
            "gene_activity": self.gene_activity,
            "alleles": self.alleles,
            "unigenes": self.unigenes,
        }


@dataclass
class PhenotypeInfo:
    """Phenotype/trait information from SGN."""

    phenotype_id: int
    observable: Optional[str] = None
    attribute: Optional[str] = None
    value: Optional[str] = None
    unit: Optional[str] = None
    individual_name: Optional[str] = None
    individual_id: Optional[int] = None
    accession_name: Optional[str] = None
    accession_id: Optional[int] = None
    population_name: Optional[str] = None
    project_name: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "phenotype_id": self.phenotype_id,
            "observable": self.observable,
            "attribute": self.attribute,
            "value": self.value,
            "unit": self.unit,
            "individual_name": self.individual_name,
            "individual_id": self.individual_id,
            "accession_name": self.accession_name,
            "accession_id": self.accession_id,
            "population_name": self.population_name,
            "project_name": self.project_name,
        }


@dataclass
class QTLInfo:
    """QTL information from SGN."""

    qtl_id: int
    qtl_symbol: Optional[str] = None
    qtl_name: Optional[str] = None
    trait_name: Optional[str] = None
    trait_id: Optional[int] = None
    chromosome: Optional[str] = None
    linkage_group: Optional[str] = None
    peak_marker: Optional[str] = None
    peak_position: Optional[float] = None
    start_position: Optional[float] = None
    end_position: Optional[float] = None
    lod_score: Optional[float] = None
    r2_value: Optional[float] = None
    confidence_interval: Optional[str] = None
    population_name: Optional[str] = None
    species: Optional[str] = None
    publication: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "qtl_id": self.qtl_id,
            "qtl_symbol": self.qtl_symbol,
            "qtl_name": self.qtl_name,
            "trait_name": self.trait_name,
            "trait_id": self.trait_id,
            "chromosome": self.chromosome,
            "linkage_group": self.linkage_group,
            "peak_marker": self.peak_marker,
            "peak_position": self.peak_position,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "lod_score": self.lod_score,
            "r2_value": self.r2_value,
            "confidence_interval": self.confidence_interval,
            "population_name": self.population_name,
            "species": self.species,
            "publication": self.publication,
        }


@dataclass
class MarkerInfo:
    """Marker information from SGN."""

    marker_id: int
    marker_name: Optional[str] = None
    marker_type: Optional[str] = None  # SSR, SNP, CAPS, etc.
    chromosome: Optional[str] = None
    position: Optional[float] = None
    linkage_group: Optional[str] = None
    species: Optional[str] = None
    protocols: List[str] = field(default_factory=list)
    forward_primer: Optional[str] = None
    reverse_primer: Optional[str] = None
    sequence: Optional[str] = None
    map_name: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker_id": self.marker_id,
            "marker_name": self.marker_name,
            "marker_type": self.marker_type,
            "chromosome": self.chromosome,
            "position": self.position,
            "linkage_group": self.linkage_group,
            "species": self.species,
            "protocols": self.protocols,
            "forward_primer": self.forward_primer,
            "reverse_primer": self.reverse_primer,
            "sequence": self.sequence,
            "map_name": self.map_name,
        }


@dataclass
class GOAnnotation:
    """Gene Ontology annotation from SGN."""

    go_id: str
    term_name: str
    namespace: Optional[str] = None  # biological_process, molecular_function, cellular_component
    evidence_code: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "go_id": self.go_id,
            "term_name": self.term_name,
            "namespace": self.namespace,
            "evidence_code": self.evidence_code,
        }


@dataclass
class TraitInfo:
    """Trait/ontology term information from SGN."""

    trait_id: int
    trait_name: Optional[str] = None
    definition: Optional[str] = None
    ontology: Optional[str] = None  # SP (Solanaceae Phenotype), CO, TO, etc.
    cv_name: Optional[str] = None
    db_name: Optional[str] = None
    accession: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait_id": self.trait_id,
            "trait_name": self.trait_name,
            "definition": self.definition,
            "ontology": self.ontology,
            "cv_name": self.cv_name,
            "db_name": self.db_name,
            "accession": self.accession,
            "synonyms": self.synonyms,
        }


@dataclass
class GermplasmInfo:
    """Germplasm/accession information from SGN (via BrAPI)."""

    germplasm_id: str
    germplasm_name: Optional[str] = None
    accession_number: Optional[str] = None
    species: Optional[str] = None
    genus: Optional[str] = None
    pedigree: Optional[str] = None
    seed_source: Optional[str] = None
    institute_code: Optional[str] = None
    institute_name: Optional[str] = None
    biological_status: Optional[str] = None
    country_of_origin: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_id": self.germplasm_id,
            "germplasm_name": self.germplasm_name,
            "accession_number": self.accession_number,
            "species": self.species,
            "genus": self.genus,
            "pedigree": self.pedigree,
            "seed_source": self.seed_source,
            "institute_code": self.institute_code,
            "institute_name": self.institute_name,
            "biological_status": self.biological_status,
            "country_of_origin": self.country_of_origin,
            "synonyms": self.synonyms,
        }


@dataclass
class BatchResult:
    """Result from a batch query operation with detailed tracking."""

    successful: List[Any] = field(default_factory=list)
    failed: List[Dict[str, Any]] = field(default_factory=list)
    total_requested: int = 0
    processing_time_seconds: float = 0.0
    errors_by_type: Dict[str, int] = field(default_factory=dict)

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
        if self.total_requested == 0:
            return 0.0
        return (len(self.successful) / self.total_requested) * 100

    def to_dict(self) -> Dict[str, Any]:
        return {
            "successful_count": len(self.successful),
            "failed_count": len(self.failed),
            "total_requested": self.total_requested,
            "success_rate": self.success_rate,
            "processing_time_seconds": self.processing_time_seconds,
            "errors_by_type": self.errors_by_type,
            "failed_items": self.failed,
        }


@dataclass
class FruitQualityProfile:
    """Comprehensive fruit quality profile for Solanaceae."""

    locus_id: int
    locus_name: Optional[str] = None
    species: Optional[str] = None
    # Size and shape
    fruit_weight_qtls: List[Dict[str, Any]] = field(default_factory=list)
    fruit_shape_genes: List[str] = field(default_factory=list)
    locule_number: Optional[int] = None
    # Color traits
    lycopene_genes: List[str] = field(default_factory=list)
    beta_carotene_genes: List[str] = field(default_factory=list)
    color_mutations: List[str] = field(default_factory=list)
    # Ripening
    ripening_genes: List[str] = field(default_factory=list)
    ethylene_pathway_genes: List[str] = field(default_factory=list)
    # Flavor and texture
    sugar_content_genes: List[str] = field(default_factory=list)
    aroma_volatiles_genes: List[str] = field(default_factory=list)
    texture_genes: List[str] = field(default_factory=list)
    # Associated phenotypes
    phenotypes: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "locus_id": self.locus_id,
            "locus_name": self.locus_name,
            "species": self.species,
            "fruit_weight_qtls": self.fruit_weight_qtls,
            "fruit_shape_genes": self.fruit_shape_genes,
            "locule_number": self.locule_number,
            "lycopene_genes": self.lycopene_genes,
            "beta_carotene_genes": self.beta_carotene_genes,
            "color_mutations": self.color_mutations,
            "ripening_genes": self.ripening_genes,
            "ethylene_pathway_genes": self.ethylene_pathway_genes,
            "sugar_content_genes": self.sugar_content_genes,
            "aroma_volatiles_genes": self.aroma_volatiles_genes,
            "texture_genes": self.texture_genes,
            "phenotypes": self.phenotypes,
        }


@dataclass
class DiseaseResistanceProfile:
    """Disease resistance profile for Solanaceae."""

    locus_id: int
    locus_name: Optional[str] = None
    species: Optional[str] = None
    # Resistance genes
    resistance_genes: List[Dict[str, Any]] = field(default_factory=list)
    r_gene_class: Optional[str] = None  # NBS-LRR, RLK, etc.
    pathogen_targets: List[str] = field(default_factory=list)
    # QTL information
    resistance_qtls: List[Dict[str, Any]] = field(default_factory=list)
    # Allele information
    resistance_alleles: List[Dict[str, Any]] = field(default_factory=list)
    susceptible_alleles: List[Dict[str, Any]] = field(default_factory=list)
    # Wild species sources
    wild_sources: List[str] = field(default_factory=list)
    # Associated markers
    linked_markers: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "locus_id": self.locus_id,
            "locus_name": self.locus_name,
            "species": self.species,
            "resistance_genes": self.resistance_genes,
            "r_gene_class": self.r_gene_class,
            "pathogen_targets": self.pathogen_targets,
            "resistance_qtls": self.resistance_qtls,
            "resistance_alleles": self.resistance_alleles,
            "susceptible_alleles": self.susceptible_alleles,
            "wild_sources": self.wild_sources,
            "linked_markers": self.linked_markers,
        }


@dataclass
class RipeningProfile:
    """Ripening characterization profile for tomato."""

    locus_id: int
    locus_name: Optional[str] = None
    # Ripening genes and mutants
    ripening_regulators: List[str] = field(default_factory=list)
    ethylene_biosynthesis_genes: List[str] = field(default_factory=list)
    ethylene_receptor_genes: List[str] = field(default_factory=list)
    ethylene_signaling_genes: List[str] = field(default_factory=list)
    # Expression patterns
    expression_during_ripening: List[Dict[str, Any]] = field(default_factory=list)
    # Mutant phenotypes
    ripening_mutants: List[Dict[str, Any]] = field(default_factory=list)
    # Downstream targets
    target_genes: List[str] = field(default_factory=list)
    # Regulatory network
    upstream_regulators: List[str] = field(default_factory=list)
    downstream_targets: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "locus_id": self.locus_id,
            "locus_name": self.locus_name,
            "ripening_regulators": self.ripening_regulators,
            "ethylene_biosynthesis_genes": self.ethylene_biosynthesis_genes,
            "ethylene_receptor_genes": self.ethylene_receptor_genes,
            "ethylene_signaling_genes": self.ethylene_signaling_genes,
            "expression_during_ripening": self.expression_during_ripening,
            "ripening_mutants": self.ripening_mutants,
            "upstream_regulators": self.upstream_regulators,
            "downstream_targets": self.downstream_targets,
        }


@dataclass
class IntrogressionLine:
    """Introgression line information."""

    line_id: str
    donor_species: Optional[str] = None
    donor_accession: Optional[str] = None
    recurrent_parent: Optional[str] = None
    chromosome: Optional[str] = None
    introgression_start: Optional[int] = None
    introgression_end: Optional[int] = None
    bin_number: Optional[str] = None
    phenotypes: List[Dict[str, Any]] = field(default_factory=list)
    qtls_detected: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "line_id": self.line_id,
            "donor_species": self.donor_species,
            "donor_accession": self.donor_accession,
            "recurrent_parent": self.recurrent_parent,
            "chromosome": self.chromosome,
            "introgression_start": self.introgression_start,
            "introgression_end": self.introgression_end,
            "bin_number": self.bin_number,
            "phenotypes": self.phenotypes,
            "qtls_detected": self.qtls_detected,
        }


@dataclass
class SpeciesComparison:
    """Comparison between Solanaceae species."""

    gene_id: str
    gene_name: Optional[str] = None
    tomato_ortholog: Optional[Dict[str, Any]] = None
    potato_ortholog: Optional[Dict[str, Any]] = None
    pepper_ortholog: Optional[Dict[str, Any]] = None
    eggplant_ortholog: Optional[Dict[str, Any]] = None
    tobacco_ortholog: Optional[Dict[str, Any]] = None
    synteny_blocks: List[Dict[str, Any]] = field(default_factory=list)
    conservation_score: Optional[float] = None
    functional_differences: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "tomato_ortholog": self.tomato_ortholog,
            "potato_ortholog": self.potato_ortholog,
            "pepper_ortholog": self.pepper_ortholog,
            "eggplant_ortholog": self.eggplant_ortholog,
            "tobacco_ortholog": self.tobacco_ortholog,
            "synteny_blocks": self.synteny_blocks,
            "conservation_score": self.conservation_score,
            "functional_differences": self.functional_differences,
        }


@dataclass
class MetaboliteProfile:
    """Metabolite profile associated with genes/QTLs."""

    gene_id: str
    gene_name: Optional[str] = None
    # Primary metabolites
    sugars: List[Dict[str, Any]] = field(default_factory=list)
    organic_acids: List[Dict[str, Any]] = field(default_factory=list)
    amino_acids: List[Dict[str, Any]] = field(default_factory=list)
    # Secondary metabolites
    carotenoids: List[Dict[str, Any]] = field(default_factory=list)
    flavonoids: List[Dict[str, Any]] = field(default_factory=list)
    alkaloids: List[Dict[str, Any]] = field(default_factory=list)
    volatiles: List[Dict[str, Any]] = field(default_factory=list)
    # QTLs
    metabolite_qtls: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "sugars": self.sugars,
            "organic_acids": self.organic_acids,
            "amino_acids": self.amino_acids,
            "carotenoids": self.carotenoids,
            "flavonoids": self.flavonoids,
            "alkaloids": self.alkaloids,
            "volatiles": self.volatiles,
            "metabolite_qtls": self.metabolite_qtls,
        }


@dataclass
class CrossReference:
    """Cross-reference to external databases."""

    sgn_id: str
    database: str
    external_id: str
    external_url: Optional[str] = None
    description: Optional[str] = None
    confidence: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sgn_id": self.sgn_id,
            "database": self.database,
            "external_id": self.external_id,
            "external_url": self.external_url,
            "description": self.description,
            "confidence": self.confidence,
        }


# =============================================================================
# Exceptions
# =============================================================================


class SGNError(Exception):
    """Base exception for SGN client errors."""

    pass


class SGNConnectionError(SGNError):
    """Connection error to SGN servers."""

    pass


class SGNAPIError(SGNError):
    """API error from SGN server."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


class SGNNotFoundError(SGNError):
    """Resource not found error."""

    pass


class SGNRateLimitError(SGNError):
    """Rate limit exceeded error."""

    pass


class SGNParseError(SGNError):
    """Error parsing SGN response."""

    pass


# =============================================================================
# Rate Limiter and Cache
# =============================================================================


class RateLimiter:
    """Thread-safe rate limiter for API requests."""

    def __init__(self, requests_per_second: float):
        self.min_interval = 1.0 / requests_per_second
        self.last_request_time = 0.0
        self.lock = Lock()

    def wait(self):
        """Wait if necessary to respect rate limit."""
        with self.lock:
            now = time.time()
            elapsed = now - self.last_request_time
            if elapsed < self.min_interval:
                sleep_time = self.min_interval - elapsed
                time.sleep(sleep_time)
            self.last_request_time = time.time()


class ResponseCache:
    """Simple in-memory cache for API responses with TTL."""

    def __init__(self, ttl: int = 300):
        self.ttl = ttl
        self.cache: Dict[str, Tuple[Any, datetime]] = {}
        self.lock = Lock()

    def make_key(self, *args, **kwargs) -> str:
        """Create a cache key from arguments."""
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True)
        return hashlib.md5(key_data.encode()).hexdigest()

    def get(self, key: str) -> Optional[Any]:
        """Get a value from cache if not expired."""
        with self.lock:
            if key in self.cache:
                value, timestamp = self.cache[key]
                if datetime.now() - timestamp < timedelta(seconds=self.ttl):
                    return value
                else:
                    del self.cache[key]
        return None

    def set(self, key: str, value: Any):
        """Store a value in cache."""
        with self.lock:
            self.cache[key] = (value, datetime.now())

    def clear(self):
        """Clear all cached values."""
        with self.lock:
            self.cache.clear()

    def stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        with self.lock:
            return {"size": len(self.cache)}


# =============================================================================
# SGN Client
# =============================================================================


class SGNClient:
    """
    Sol Genomics Network (SGN) REST API client.

    Provides access to Solanaceae genomic data including:
    - Gene/locus search and details
    - Phenotype and trait data
    - QTL information
    - Marker data
    - Germplasm data (via BrAPI)

    The client uses both SGN's custom web services and the BrAPI
    (Breeding API) standard endpoints where available.

    Example usage:
        # Create client
        client = SGNClient()

        # Search for loci
        loci = client.search_loci("ethylene response factor")

        # Get locus details
        locus = client.get_locus(12345)

        # Search phenotypes
        phenotypes = client.search_phenotypes("fruit_color")

        # Get QTL information
        qtls = client.search_qtls("fw2.2")

        # Search markers
        markers = client.search_markers("TG123")
    """

    def __init__(
        self,
        config: Optional[SGNConfig] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize SGN client.

        Args:
            config: Optional custom configuration
            enable_cache: Whether to enable response caching
        """
        self.config = config or SGNConfig()

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=["GET", "POST"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "User-Agent": "AgBioData-MCP-SGNClient/1.0",
                "Accept": "application/json",
            }
        )

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized SGN client for {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        method: str = "GET",
        data: Optional[Dict[str, Any]] = None,
        base_url: Optional[str] = None,
        parse_json: bool = True,
    ) -> Any:
        """
        Make an HTTP request to SGN.

        Args:
            endpoint: API endpoint (relative to base URL)
            params: Query parameters
            method: HTTP method (GET or POST)
            data: Request body for POST requests
            base_url: Override base URL (for BrAPI endpoints)
            parse_json: Whether to parse response as JSON

        Returns:
            Parsed JSON response or raw text

        Raises:
            SGNConnectionError: On connection failure
            SGNAPIError: On API error
            SGNNotFoundError: When resource not found
            SGNRateLimitError: When rate limited
        """
        url_base = base_url or self.config.base_url
        url = urljoin(url_base + "/", endpoint.lstrip("/"))

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET":
            cache_key = self.cache.make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            else:
                response = self.session.post(
                    url,
                    params=params,
                    json=data if data else None,
                    timeout=self.config.timeout,
                )

            # Handle specific status codes
            if response.status_code == 404:
                raise SGNNotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                raise SGNRateLimitError("Rate limit exceeded")
            elif response.status_code == 400:
                raise SGNAPIError(f"Bad request: {response.text}", status_code=400)

            response.raise_for_status()

            # Parse response
            if parse_json:
                try:
                    result = response.json()
                except json.JSONDecodeError as e:
                    # Some SGN endpoints return HTML or plain text
                    logger.warning(f"JSON decode error for {url}: {e}")
                    result = response.text
            else:
                result = response.text

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise SGNConnectionError(f"Failed to connect to SGN: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise SGNConnectionError(f"Request timeout: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            raise SGNAPIError(
                f"HTTP error: {e}", status_code=e.response.status_code if e.response else None
            )

    # =========================================================================
    # Locus/Gene Search and Retrieval
    # =========================================================================

    def search_loci(
        self,
        query: str,
        species: Optional[str] = None,
        match_type: str = "contains",
        limit: int = 50,
    ) -> List[LocusInfo]:
        """
        Search for loci/genes by name, symbol, or description.

        Args:
            query: Search query (locus name, symbol, or keyword)
            species: Optional species filter
            match_type: Match type - "contains", "starts_with", "ends_with", "exactly"
            limit: Maximum number of results

        Returns:
            List of LocusInfo objects
        """
        logger.debug(f"Searching loci: {query}")

        # SGN uses a web endpoint for locus search
        # Format: /search/locus with form parameters
        params = {
            "locus_name": query,
            "match_type": match_type,
        }

        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                params["common_name"] = species_obj.value

        try:
            # Try AJAX endpoint first
            result = self._make_request(
                "/ajax/locus/search",
                params=params,
            )

            if isinstance(result, dict) and "loci" in result:
                loci_data = result["loci"]
            elif isinstance(result, list):
                loci_data = result
            else:
                loci_data = []

            loci = []
            for item in loci_data[:limit]:
                locus = self._parse_locus_data(item)
                if locus:
                    loci.append(locus)

            return loci

        except (SGNAPIError, SGNNotFoundError) as e:
            logger.warning(f"AJAX locus search failed, trying alternate endpoint: {e}")
            # Fall back to alternative search
            return self._search_loci_fallback(query, species, limit)

    def _search_loci_fallback(
        self,
        query: str,
        species: Optional[str] = None,
        limit: int = 50,
    ) -> List[LocusInfo]:
        """Fallback locus search using different endpoint."""
        try:
            # Try BrAPI genes endpoint
            params = {
                "commonCropName": species if species else "tomato",
                "germplasmName": query,
            }
            result = self._make_request(
                "/brapi/v2/search/germplasm",
                params=params,
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                data = result.get("result", {}).get("data", [])
                loci = []
                for item in data[:limit]:
                    locus = LocusInfo(
                        locus_id=int(item.get("germplasmDbId", 0)),
                        locus_name=item.get("germplasmName"),
                        organism=item.get("species"),
                        description=item.get("seedSource"),
                    )
                    loci.append(locus)
                return loci
        except Exception as e:
            logger.debug(f"Fallback search also failed: {e}")

        return []

    def get_locus(self, locus_id: int) -> Optional[LocusInfo]:
        """
        Get detailed information for a specific locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            LocusInfo object or None if not found
        """
        logger.debug(f"Fetching locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/details")

            if isinstance(result, dict):
                return self._parse_locus_data(result)

            return None

        except SGNNotFoundError:
            return None
        except SGNError as e:
            logger.warning(f"Error fetching locus {locus_id}: {e}")
            return None

    def _parse_locus_data(self, data: Dict[str, Any]) -> Optional[LocusInfo]:
        """Parse locus data from SGN response."""
        if not data:
            return None

        try:
            locus_id = data.get("locus_id") or data.get("id")
            if not locus_id:
                return None

            return LocusInfo(
                locus_id=int(locus_id),
                locus_name=data.get("locus_name"),
                locus_symbol=data.get("locus_symbol") or data.get("symbol"),
                description=data.get("description") or data.get("locus_description"),
                chromosome=data.get("chromosome") or data.get("lg_name"),
                arm=data.get("arm"),
                organism=data.get("common_name") or data.get("organism"),
                genome_locus=data.get("genome_locus"),
                linkage_group=data.get("linkage_group") or data.get("lg_name"),
                common_name=data.get("common_name"),
                synonyms=data.get("synonyms", []) if isinstance(data.get("synonyms"), list) else [],
                gene_activity=data.get("gene_activity"),
                alleles=data.get("alleles", []) if isinstance(data.get("alleles"), list) else [],
                unigenes=data.get("unigenes", []) if isinstance(data.get("unigenes"), list) else [],
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing locus data: {e}")
            return None

    def get_locus_annotations(self, locus_id: int) -> List[GOAnnotation]:
        """
        Get GO annotations for a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            List of GOAnnotation objects
        """
        logger.debug(f"Fetching GO annotations for locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/ontology")

            annotations = []
            if isinstance(result, dict):
                go_data = result.get("go_annotations", [])
                for item in go_data:
                    annotations.append(
                        GOAnnotation(
                            go_id=item.get("go_accession", ""),
                            term_name=item.get("go_term", ""),
                            namespace=item.get("aspect"),
                            evidence_code=item.get("evidence_code"),
                        )
                    )

            return annotations

        except SGNError as e:
            logger.warning(f"Error fetching GO annotations: {e}")
            return []

    # =========================================================================
    # Phenotype Search and Retrieval
    # =========================================================================

    def search_phenotypes(
        self,
        query: str,
        trait_name: Optional[str] = None,
        accession_name: Optional[str] = None,
        limit: int = 100,
    ) -> List[PhenotypeInfo]:
        """
        Search for phenotype data.

        Args:
            query: Search query (trait, observable, or value)
            trait_name: Optional trait name filter
            accession_name: Optional accession name filter
            limit: Maximum number of results

        Returns:
            List of PhenotypeInfo objects
        """
        logger.debug(f"Searching phenotypes: {query}")

        params = {
            "search_string": query,
        }
        if trait_name:
            params["trait"] = trait_name
        if accession_name:
            params["accession_name"] = accession_name

        try:
            result = self._make_request(
                "/ajax/phenotypes/search",
                params=params,
            )

            phenotypes = []
            if isinstance(result, dict):
                data = result.get("data", []) or result.get("phenotypes", [])
            elif isinstance(result, list):
                data = result
            else:
                data = []

            for item in data[:limit]:
                phenotype = self._parse_phenotype_data(item)
                if phenotype:
                    phenotypes.append(phenotype)

            return phenotypes

        except SGNError as e:
            logger.warning(f"Error searching phenotypes: {e}")
            return []

    def _parse_phenotype_data(self, data: Dict[str, Any]) -> Optional[PhenotypeInfo]:
        """Parse phenotype data from SGN response."""
        if not data:
            return None

        try:
            phenotype_id = data.get("phenotype_id") or data.get("id")
            if not phenotype_id:
                return None

            return PhenotypeInfo(
                phenotype_id=int(phenotype_id),
                observable=data.get("observable") or data.get("trait"),
                attribute=data.get("attribute"),
                value=str(data.get("value")) if data.get("value") is not None else None,
                unit=data.get("unit"),
                individual_name=data.get("individual_name") or data.get("stock_name"),
                individual_id=int(data.get("individual_id")) if data.get("individual_id") else None,
                accession_name=data.get("accession_name") or data.get("germplasm_name"),
                accession_id=int(data.get("accession_id")) if data.get("accession_id") else None,
                population_name=data.get("population_name") or data.get("trial_name"),
                project_name=data.get("project_name") or data.get("project"),
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing phenotype data: {e}")
            return None

    # =========================================================================
    # Trait/Ontology Search
    # =========================================================================

    def search_traits(
        self,
        query: str,
        ontology: Optional[str] = None,
        limit: int = 50,
    ) -> List[TraitInfo]:
        """
        Search for traits/ontology terms.

        Args:
            query: Search query (trait name or description)
            ontology: Optional ontology filter (SP, CO, TO)
            limit: Maximum number of results

        Returns:
            List of TraitInfo objects
        """
        logger.debug(f"Searching traits: {query}")

        params = {
            "term": query,
        }
        if ontology:
            params["db_name"] = ontology

        try:
            result = self._make_request(
                "/ajax/onto/search",
                params=params,
            )

            traits = []
            if isinstance(result, dict):
                data = result.get("data", []) or result.get("results", [])
            elif isinstance(result, list):
                data = result
            else:
                data = []

            for item in data[:limit]:
                trait = self._parse_trait_data(item)
                if trait:
                    traits.append(trait)

            return traits

        except SGNError as e:
            logger.warning(f"Error searching traits: {e}")
            return []

    def _parse_trait_data(self, data: Dict[str, Any]) -> Optional[TraitInfo]:
        """Parse trait data from SGN response."""
        if not data:
            return None

        try:
            trait_id = data.get("cvterm_id") or data.get("id") or data.get("trait_id")
            if not trait_id:
                return None

            return TraitInfo(
                trait_id=int(trait_id),
                trait_name=data.get("cvterm_name") or data.get("name") or data.get("trait_name"),
                definition=data.get("definition") or data.get("description"),
                ontology=data.get("db_name") or data.get("ontology"),
                cv_name=data.get("cv_name"),
                db_name=data.get("db_name"),
                accession=data.get("accession") or data.get("dbxref"),
                synonyms=data.get("synonyms", []) if isinstance(data.get("synonyms"), list) else [],
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing trait data: {e}")
            return None

    # =========================================================================
    # QTL Search and Retrieval
    # =========================================================================

    def search_qtls(
        self,
        query: str,
        trait_name: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 50,
    ) -> List[QTLInfo]:
        """
        Search for QTLs.

        Args:
            query: Search query (QTL name or symbol)
            trait_name: Optional trait name filter
            chromosome: Optional chromosome filter
            limit: Maximum number of results

        Returns:
            List of QTLInfo objects
        """
        logger.debug(f"Searching QTLs: {query}")

        params = {
            "qtl_symbol": query,
        }
        if trait_name:
            params["trait_name"] = trait_name
        if chromosome:
            params["chromosome"] = chromosome

        try:
            result = self._make_request(
                "/ajax/qtl/search",
                params=params,
            )

            qtls = []
            if isinstance(result, dict):
                data = result.get("data", []) or result.get("qtls", [])
            elif isinstance(result, list):
                data = result
            else:
                data = []

            for item in data[:limit]:
                qtl = self._parse_qtl_data(item)
                if qtl:
                    qtls.append(qtl)

            return qtls

        except SGNError as e:
            logger.warning(f"Error searching QTLs: {e}")
            return []

    def get_qtl(self, qtl_id: int) -> Optional[QTLInfo]:
        """
        Get detailed information for a specific QTL.

        Args:
            qtl_id: SGN QTL ID

        Returns:
            QTLInfo object or None if not found
        """
        logger.debug(f"Fetching QTL: {qtl_id}")

        try:
            result = self._make_request(f"/ajax/qtl/{qtl_id}")

            if isinstance(result, dict):
                return self._parse_qtl_data(result)

            return None

        except SGNNotFoundError:
            return None
        except SGNError as e:
            logger.warning(f"Error fetching QTL {qtl_id}: {e}")
            return None

    def _parse_qtl_data(self, data: Dict[str, Any]) -> Optional[QTLInfo]:
        """Parse QTL data from SGN response."""
        if not data:
            return None

        try:
            qtl_id = data.get("qtl_id") or data.get("id")
            if not qtl_id:
                return None

            return QTLInfo(
                qtl_id=int(qtl_id),
                qtl_symbol=data.get("qtl_symbol") or data.get("symbol"),
                qtl_name=data.get("qtl_name") or data.get("name"),
                trait_name=data.get("trait_name") or data.get("trait"),
                trait_id=int(data.get("trait_id")) if data.get("trait_id") else None,
                chromosome=data.get("chromosome") or data.get("lg_name"),
                linkage_group=data.get("linkage_group") or data.get("lg_name"),
                peak_marker=data.get("peak_marker"),
                peak_position=(
                    float(data.get("peak_position")) if data.get("peak_position") else None
                ),
                start_position=(
                    float(data.get("start_position")) if data.get("start_position") else None
                ),
                end_position=float(data.get("end_position")) if data.get("end_position") else None,
                lod_score=float(data.get("lod")) if data.get("lod") else None,
                r2_value=float(data.get("r2")) if data.get("r2") else None,
                confidence_interval=data.get("confidence_interval"),
                population_name=data.get("population_name") or data.get("population"),
                species=data.get("species") or data.get("organism"),
                publication=data.get("publication") or data.get("reference"),
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing QTL data: {e}")
            return None

    # =========================================================================
    # Marker Search and Retrieval
    # =========================================================================

    def search_markers(
        self,
        query: str,
        marker_type: Optional[str] = None,
        chromosome: Optional[str] = None,
        limit: int = 50,
    ) -> List[MarkerInfo]:
        """
        Search for markers.

        Args:
            query: Search query (marker name)
            marker_type: Optional marker type filter (SSR, SNP, CAPS, etc.)
            chromosome: Optional chromosome filter
            limit: Maximum number of results

        Returns:
            List of MarkerInfo objects
        """
        logger.debug(f"Searching markers: {query}")

        params = {
            "marker_name": query,
        }
        if marker_type:
            params["marker_type"] = marker_type
        if chromosome:
            params["chromosome"] = chromosome

        try:
            result = self._make_request(
                "/ajax/markers/search",
                params=params,
            )

            markers = []
            if isinstance(result, dict):
                data = result.get("data", []) or result.get("markers", [])
            elif isinstance(result, list):
                data = result
            else:
                data = []

            for item in data[:limit]:
                marker = self._parse_marker_data(item)
                if marker:
                    markers.append(marker)

            return markers

        except SGNError as e:
            logger.warning(f"Error searching markers: {e}")
            return []

    def get_marker(self, marker_id: int) -> Optional[MarkerInfo]:
        """
        Get detailed information for a specific marker.

        Args:
            marker_id: SGN marker ID

        Returns:
            MarkerInfo object or None if not found
        """
        logger.debug(f"Fetching marker: {marker_id}")

        try:
            result = self._make_request(f"/ajax/marker/{marker_id}")

            if isinstance(result, dict):
                return self._parse_marker_data(result)

            return None

        except SGNNotFoundError:
            return None
        except SGNError as e:
            logger.warning(f"Error fetching marker {marker_id}: {e}")
            return None

    def _parse_marker_data(self, data: Dict[str, Any]) -> Optional[MarkerInfo]:
        """Parse marker data from SGN response."""
        if not data:
            return None

        try:
            marker_id = data.get("marker_id") or data.get("id")
            if not marker_id:
                return None

            protocols = data.get("protocols", [])
            if isinstance(protocols, str):
                protocols = [protocols]

            return MarkerInfo(
                marker_id=int(marker_id),
                marker_name=data.get("marker_name") or data.get("name"),
                marker_type=data.get("marker_type") or data.get("type"),
                chromosome=data.get("chromosome") or data.get("lg_name"),
                position=float(data.get("position")) if data.get("position") else None,
                linkage_group=data.get("linkage_group") or data.get("lg_name"),
                species=data.get("species") or data.get("organism"),
                protocols=protocols,
                forward_primer=data.get("forward_primer") or data.get("fwd_primer"),
                reverse_primer=data.get("reverse_primer") or data.get("rev_primer"),
                sequence=data.get("sequence"),
                map_name=data.get("map_name") or data.get("map"),
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing marker data: {e}")
            return None

    # =========================================================================
    # BrAPI Endpoints - Germplasm and Studies
    # =========================================================================

    def search_germplasm(
        self,
        query: Optional[str] = None,
        species: Optional[str] = None,
        limit: int = 50,
    ) -> List[GermplasmInfo]:
        """
        Search for germplasm/accessions using BrAPI.

        Args:
            query: Optional search query (germplasm name)
            species: Optional species filter
            limit: Maximum number of results

        Returns:
            List of GermplasmInfo objects
        """
        logger.debug(f"Searching germplasm: {query}")

        params = {
            "pageSize": limit,
        }
        if query:
            params["germplasmName"] = query
        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                params["species"] = species_obj.value

        try:
            result = self._make_request(
                "/brapi/v2/germplasm",
                params=params,
                base_url=self.config.base_url,
            )

            germplasm_list = []
            if isinstance(result, dict) and "result" in result:
                data = result.get("result", {}).get("data", [])
                for item in data[:limit]:
                    germplasm = self._parse_germplasm_data(item)
                    if germplasm:
                        germplasm_list.append(germplasm)

            return germplasm_list

        except SGNError as e:
            logger.warning(f"Error searching germplasm: {e}")
            return []

    def get_germplasm(self, germplasm_id: str) -> Optional[GermplasmInfo]:
        """
        Get detailed information for a specific germplasm.

        Args:
            germplasm_id: BrAPI germplasm ID

        Returns:
            GermplasmInfo object or None if not found
        """
        logger.debug(f"Fetching germplasm: {germplasm_id}")

        try:
            result = self._make_request(
                f"/brapi/v2/germplasm/{germplasm_id}",
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return self._parse_germplasm_data(result["result"])

            return None

        except SGNNotFoundError:
            return None
        except SGNError as e:
            logger.warning(f"Error fetching germplasm {germplasm_id}: {e}")
            return None

    def _parse_germplasm_data(self, data: Dict[str, Any]) -> Optional[GermplasmInfo]:
        """Parse germplasm data from BrAPI response."""
        if not data:
            return None

        try:
            germplasm_id = data.get("germplasmDbId") or data.get("id")
            if not germplasm_id:
                return None

            synonyms = data.get("synonyms", [])
            if isinstance(synonyms, list):
                synonyms = [s.get("synonym") if isinstance(s, dict) else s for s in synonyms]

            return GermplasmInfo(
                germplasm_id=str(germplasm_id),
                germplasm_name=data.get("germplasmName") or data.get("defaultDisplayName"),
                accession_number=data.get("accessionNumber"),
                species=data.get("species"),
                genus=data.get("genus"),
                pedigree=data.get("pedigree"),
                seed_source=data.get("seedSource"),
                institute_code=data.get("instituteCode"),
                institute_name=data.get("instituteName"),
                biological_status=data.get("biologicalStatusOfAccessionCode"),
                country_of_origin=data.get("countryOfOriginCode"),
                synonyms=synonyms,
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Error parsing germplasm data: {e}")
            return None

    # =========================================================================
    # BrAPI Endpoints - Observations/Phenotypes
    # =========================================================================

    def get_observations(
        self,
        study_db_id: Optional[str] = None,
        germplasm_db_id: Optional[str] = None,
        observation_variable_db_id: Optional[str] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Get observations (phenotype data) using BrAPI.

        Args:
            study_db_id: Optional study ID filter
            germplasm_db_id: Optional germplasm ID filter
            observation_variable_db_id: Optional trait ID filter
            limit: Maximum number of results

        Returns:
            List of observation data dictionaries
        """
        logger.debug("Fetching observations via BrAPI")

        params = {
            "pageSize": limit,
        }
        if study_db_id:
            params["studyDbId"] = study_db_id
        if germplasm_db_id:
            params["germplasmDbId"] = germplasm_db_id
        if observation_variable_db_id:
            params["observationVariableDbId"] = observation_variable_db_id

        try:
            result = self._make_request(
                "/brapi/v2/observations",
                params=params,
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return result.get("result", {}).get("data", [])

            return []

        except SGNError as e:
            logger.warning(f"Error fetching observations: {e}")
            return []

    # =========================================================================
    # Sequence Methods
    # =========================================================================

    def get_locus_sequence(
        self,
        locus_id: int,
        sequence_type: str = "genomic",
    ) -> Dict[str, Any]:
        """
        Get sequence for a locus.

        Args:
            locus_id: SGN locus ID
            sequence_type: Type of sequence (genomic, cds, protein)

        Returns:
            Dict with sequence data
        """
        logger.debug(f"Getting {sequence_type} sequence for locus: {locus_id}")

        try:
            result = self._make_request(
                f"/ajax/locus/{locus_id}/sequence", params={"type": sequence_type}
            )

            if isinstance(result, dict):
                return {
                    "locus_id": locus_id,
                    "sequence_type": sequence_type,
                    "sequence": result.get("sequence", ""),
                    "length": result.get("length", len(result.get("sequence", ""))),
                }

            return {"locus_id": locus_id, "sequence": ""}

        except SGNError as e:
            logger.warning(f"Error getting sequence: {e}")
            return {"locus_id": locus_id, "sequence": "", "error": str(e)}

    def get_unigene_sequence(
        self,
        unigene_id: str,
    ) -> Dict[str, Any]:
        """
        Get sequence for a unigene.

        Args:
            unigene_id: SGN unigene ID

        Returns:
            Dict with sequence data
        """
        logger.debug(f"Getting sequence for unigene: {unigene_id}")

        try:
            result = self._make_request(f"/ajax/unigene/{unigene_id}/sequence")

            if isinstance(result, dict):
                return {
                    "unigene_id": unigene_id,
                    "sequence": result.get("sequence", ""),
                    "length": result.get("length"),
                }

            return {"unigene_id": unigene_id, "sequence": ""}

        except SGNError as e:
            logger.warning(f"Error getting unigene sequence: {e}")
            return {"unigene_id": unigene_id, "sequence": "", "error": str(e)}

    # =========================================================================
    # BLAST Search Methods
    # =========================================================================

    def submit_blast(
        self,
        sequence: str,
        program: str = "blastn",
        database: str = "genome",
        species: Optional[str] = None,
        evalue: float = 1e-5,
    ) -> Dict[str, Any]:
        """
        Submit a BLAST search.

        Args:
            sequence: Query sequence (nucleotide or protein)
            program: BLAST program (blastn, blastp, blastx, tblastn, tblastx)
            database: Target database (genome, cds, proteins, unigene)
            species: Optional species filter
            evalue: E-value threshold

        Returns:
            Dict with job ID or results
        """
        logger.debug(f"Submitting {program} BLAST search")

        data = {
            "sequence": sequence,
            "program": program,
            "database": database,
            "evalue": evalue,
        }

        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                data["species"] = species_obj.value

        try:
            result = self._make_request(
                "/tools/blast/submit",
                method="POST",
                data=data,
            )

            return result

        except SGNError as e:
            logger.error(f"BLAST submission failed: {e}")
            return {"error": str(e)}

    def get_blast_results(
        self,
        job_id: str,
    ) -> Dict[str, Any]:
        """
        Get BLAST results for a submitted job.

        Args:
            job_id: BLAST job ID

        Returns:
            Dict with BLAST results
        """
        logger.debug(f"Getting BLAST results for job: {job_id}")

        try:
            result = self._make_request(f"/tools/blast/results/{job_id}")
            return result
        except SGNError as e:
            logger.warning(f"Error getting BLAST results: {e}")
            return {"job_id": job_id, "error": str(e)}

    # =========================================================================
    # Expression Data Methods
    # =========================================================================

    def get_locus_expression(
        self,
        locus_id: int,
    ) -> Dict[str, Any]:
        """
        Get expression data for a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            Dict with expression data
        """
        logger.debug(f"Getting expression data for locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/expression")

            if isinstance(result, dict):
                return {
                    "locus_id": locus_id,
                    "expression_data": result.get("expression", []),
                    "experiments": result.get("experiments", []),
                }

            return {"locus_id": locus_id, "expression_data": []}

        except SGNError as e:
            logger.warning(f"Error getting expression data: {e}")
            return {"locus_id": locus_id, "error": str(e)}

    def search_expression_experiments(
        self,
        query: Optional[str] = None,
        species: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for expression experiments.

        Args:
            query: Search query (experiment name or description)
            species: Optional species filter
            limit: Maximum number of results

        Returns:
            List of experiment dictionaries
        """
        logger.debug(f"Searching expression experiments: {query}")

        params = {"limit": limit}
        if query:
            params["q"] = query
        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                params["species"] = species_obj.value

        try:
            result = self._make_request("/ajax/expression/experiments", params=params)

            if isinstance(result, dict):
                return result.get("experiments", result.get("data", []))
            elif isinstance(result, list):
                return result[:limit]

            return []

        except SGNError as e:
            logger.warning(f"Error searching experiments: {e}")
            return []

    # =========================================================================
    # Map and Linkage Group Methods
    # =========================================================================

    def get_maps(
        self,
        species: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Get available genetic maps.

        Args:
            species: Optional species filter

        Returns:
            List of map dictionaries
        """
        logger.debug("Getting genetic maps")

        params = {}
        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                params["species"] = species_obj.value

        try:
            result = self._make_request("/ajax/maps", params=params)

            if isinstance(result, dict):
                return result.get("maps", result.get("data", []))
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting maps: {e}")
            return []

    def get_map_details(
        self,
        map_id: int,
    ) -> Dict[str, Any]:
        """
        Get detailed information for a genetic map.

        Args:
            map_id: Map ID

        Returns:
            Dict with map details
        """
        logger.debug(f"Getting map details: {map_id}")

        try:
            result = self._make_request(f"/ajax/map/{map_id}")

            if isinstance(result, dict):
                return result

            return {"map_id": map_id}

        except SGNError as e:
            logger.warning(f"Error getting map details: {e}")
            return {"map_id": map_id, "error": str(e)}

    def get_linkage_groups(
        self,
        map_id: int,
    ) -> List[Dict[str, Any]]:
        """
        Get linkage groups for a map.

        Args:
            map_id: Map ID

        Returns:
            List of linkage group dictionaries
        """
        logger.debug(f"Getting linkage groups for map: {map_id}")

        try:
            result = self._make_request(f"/ajax/map/{map_id}/linkage_groups")

            if isinstance(result, dict):
                return result.get("linkage_groups", result.get("data", []))
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting linkage groups: {e}")
            return []

    # =========================================================================
    # Population and Trial Methods
    # =========================================================================

    def search_populations(
        self,
        query: Optional[str] = None,
        species: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for populations/mapping populations.

        Args:
            query: Search query (population name)
            species: Optional species filter
            limit: Maximum number of results

        Returns:
            List of population dictionaries
        """
        logger.debug(f"Searching populations: {query}")

        params = {"limit": limit}
        if query:
            params["q"] = query
        if species:
            species_obj = self._normalize_species(species)
            if species_obj:
                params["species"] = species_obj.value

        try:
            result = self._make_request("/ajax/populations/search", params=params)

            if isinstance(result, dict):
                return result.get("populations", result.get("data", []))
            elif isinstance(result, list):
                return result[:limit]

            return []

        except SGNError as e:
            logger.warning(f"Error searching populations: {e}")
            return []

    def get_population_details(
        self,
        population_id: int,
    ) -> Dict[str, Any]:
        """
        Get detailed information for a population.

        Args:
            population_id: Population ID

        Returns:
            Dict with population details
        """
        logger.debug(f"Getting population details: {population_id}")

        try:
            result = self._make_request(f"/ajax/population/{population_id}")

            if isinstance(result, dict):
                return result

            return {"population_id": population_id}

        except SGNError as e:
            logger.warning(f"Error getting population details: {e}")
            return {"population_id": population_id, "error": str(e)}

    def search_trials(
        self,
        query: Optional[str] = None,
        year: Optional[int] = None,
        location: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for field trials (via BrAPI).

        Args:
            query: Search query (trial name)
            year: Optional year filter
            location: Optional location filter
            limit: Maximum number of results

        Returns:
            List of trial dictionaries
        """
        logger.debug(f"Searching trials: {query}")

        params = {"pageSize": limit}
        if query:
            params["trialName"] = query
        if year:
            params["seasonDbId"] = str(year)
        if location:
            params["locationDbId"] = location

        try:
            result = self._make_request(
                "/brapi/v2/trials",
                params=params,
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return result.get("result", {}).get("data", [])

            return []

        except SGNError as e:
            logger.warning(f"Error searching trials: {e}")
            return []

    # =========================================================================
    # Image Methods
    # =========================================================================

    def get_locus_images(
        self,
        locus_id: int,
    ) -> List[Dict[str, Any]]:
        """
        Get images associated with a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            List of image dictionaries
        """
        logger.debug(f"Getting images for locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/images")

            if isinstance(result, dict):
                return result.get("images", [])
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting locus images: {e}")
            return []

    def get_phenotype_images(
        self,
        trait_id: int,
    ) -> List[Dict[str, Any]]:
        """
        Get images associated with a phenotype/trait.

        Args:
            trait_id: Trait ID

        Returns:
            List of image dictionaries
        """
        logger.debug(f"Getting images for trait: {trait_id}")

        try:
            result = self._make_request(f"/ajax/trait/{trait_id}/images")

            if isinstance(result, dict):
                return result.get("images", [])
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting trait images: {e}")
            return []

    # =========================================================================
    # Cross and Pedigree Methods
    # =========================================================================

    def get_germplasm_pedigree(
        self,
        germplasm_id: str,
    ) -> Dict[str, Any]:
        """
        Get pedigree information for a germplasm.

        Args:
            germplasm_id: BrAPI germplasm ID

        Returns:
            Dict with pedigree information
        """
        logger.debug(f"Getting pedigree for germplasm: {germplasm_id}")

        try:
            result = self._make_request(
                f"/brapi/v2/germplasm/{germplasm_id}/pedigree",
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return result["result"]

            return {"germplasm_id": germplasm_id}

        except SGNError as e:
            logger.warning(f"Error getting pedigree: {e}")
            return {"germplasm_id": germplasm_id, "error": str(e)}

    def get_germplasm_progeny(
        self,
        germplasm_id: str,
    ) -> List[Dict[str, Any]]:
        """
        Get progeny of a germplasm.

        Args:
            germplasm_id: BrAPI germplasm ID

        Returns:
            List of progeny dictionaries
        """
        logger.debug(f"Getting progeny for germplasm: {germplasm_id}")

        try:
            result = self._make_request(
                f"/brapi/v2/germplasm/{germplasm_id}/progeny",
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return result.get("result", {}).get("data", [])

            return []

        except SGNError as e:
            logger.warning(f"Error getting progeny: {e}")
            return []

    # =========================================================================
    # Allele and Variant Methods
    # =========================================================================

    def get_locus_alleles(
        self,
        locus_id: int,
    ) -> List[Dict[str, Any]]:
        """
        Get alleles for a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            List of allele dictionaries
        """
        logger.debug(f"Getting alleles for locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/alleles")

            if isinstance(result, dict):
                return result.get("alleles", [])
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting alleles: {e}")
            return []

    def search_variants(
        self,
        query: Optional[str] = None,
        chromosome: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        limit: int = 100,
    ) -> List[Dict[str, Any]]:
        """
        Search for genetic variants (via BrAPI).

        Args:
            query: Search query (variant name)
            chromosome: Filter by chromosome
            start: Filter by start position
            end: Filter by end position
            limit: Maximum number of results

        Returns:
            List of variant dictionaries
        """
        logger.debug(f"Searching variants: {query}")

        params = {"pageSize": limit}
        if chromosome:
            params["referenceName"] = chromosome
        if start is not None:
            params["start"] = start
        if end is not None:
            params["end"] = end

        try:
            result = self._make_request(
                "/brapi/v2/variants",
                params=params,
                base_url=self.config.base_url,
            )

            if isinstance(result, dict) and "result" in result:
                return result.get("result", {}).get("data", [])

            return []

        except SGNError as e:
            logger.warning(f"Error searching variants: {e}")
            return []

    # =========================================================================
    # Publication Methods
    # =========================================================================

    def get_locus_publications(
        self,
        locus_id: int,
    ) -> List[Dict[str, Any]]:
        """
        Get publications associated with a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            List of publication dictionaries
        """
        logger.debug(f"Getting publications for locus: {locus_id}")

        try:
            result = self._make_request(f"/ajax/locus/{locus_id}/publications")

            if isinstance(result, dict):
                return result.get("publications", [])
            elif isinstance(result, list):
                return result

            return []

        except SGNError as e:
            logger.warning(f"Error getting publications: {e}")
            return []

    def search_publications(
        self,
        query: str,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for publications.

        Args:
            query: Search query (title, author, or keyword)
            limit: Maximum number of results

        Returns:
            List of publication dictionaries
        """
        logger.debug(f"Searching publications: {query}")

        try:
            result = self._make_request(
                "/ajax/publications/search", params={"q": query, "limit": limit}
            )

            if isinstance(result, dict):
                return result.get("publications", result.get("data", []))
            elif isinstance(result, list):
                return result[:limit]

            return []

        except SGNError as e:
            logger.warning(f"Error searching publications: {e}")
            return []

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def _normalize_species(self, species: str) -> Optional[SGNSpecies]:
        """Normalize a species name to SGNSpecies enum."""
        species_lower = species.lower().strip()
        return SPECIES_ALIASES.get(species_lower)

    def get_supported_species(self) -> List[str]:
        """Get list of supported species names."""
        return [s.value for s in SGNSpecies]

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_loci(
        self,
        locus_ids: List[int],
        include_annotations: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple loci by their IDs with detailed error tracking.

        Args:
            locus_ids: List of SGN locus IDs
            include_annotations: Whether to include GO annotations

        Returns:
            BatchResult with successful loci and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(locus_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for locus_id in locus_ids:
            try:
                locus = self.get_locus(locus_id)
                if locus:
                    locus_data = locus.to_dict()
                    if include_annotations:
                        annotations = self.get_locus_annotations(locus_id)
                        locus_data["go_annotations"] = [a.to_dict() for a in annotations]
                    result.successful.append(locus_data)
                else:
                    result.failed.append(
                        {"locus_id": locus_id, "error": "Not found", "error_type": "NotFoundError"}
                    )
                    errors_by_type["NotFoundError"] += 1
            except SGNNotFoundError:
                result.failed.append(
                    {
                        "locus_id": locus_id,
                        "error": "Locus not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except SGNAPIError as e:
                result.failed.append(
                    {"locus_id": locus_id, "error": str(e), "error_type": "APIError"}
                )
                errors_by_type["APIError"] += 1
            except Exception as e:
                result.failed.append(
                    {"locus_id": locus_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_search_loci(
        self,
        queries: List[str],
        species: Optional[str] = None,
        limit_per_query: int = 20,
    ) -> BatchResult:
        """
        Execute multiple locus searches with error tracking.

        Args:
            queries: List of search queries
            species: Optional species filter for all queries
            limit_per_query: Maximum results per query

        Returns:
            BatchResult with search results and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(queries))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for query in queries:
            try:
                loci = self.search_loci(query, species=species, limit=limit_per_query)
                result.successful.append(
                    {
                        "query": query,
                        "results": [locus.to_dict() for locus in loci],
                        "count": len(loci),
                    }
                )
            except SGNError as e:
                result.failed.append(
                    {"query": query, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1
            except Exception as e:
                result.failed.append(
                    {"query": query, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_get_markers(
        self,
        marker_ids: List[int],
    ) -> BatchResult:
        """
        Retrieve multiple markers by their IDs with detailed error tracking.

        Args:
            marker_ids: List of SGN marker IDs

        Returns:
            BatchResult with successful markers and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(marker_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for marker_id in marker_ids:
            try:
                marker = self.get_marker(marker_id)
                if marker:
                    result.successful.append(marker.to_dict())
                else:
                    result.failed.append(
                        {
                            "marker_id": marker_id,
                            "error": "Not found",
                            "error_type": "NotFoundError",
                        }
                    )
                    errors_by_type["NotFoundError"] += 1
            except SGNNotFoundError:
                result.failed.append(
                    {
                        "marker_id": marker_id,
                        "error": "Marker not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except SGNAPIError as e:
                result.failed.append(
                    {"marker_id": marker_id, "error": str(e), "error_type": "APIError"}
                )
                errors_by_type["APIError"] += 1
            except Exception as e:
                result.failed.append(
                    {"marker_id": marker_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_get_qtls(
        self,
        qtl_ids: List[int],
    ) -> BatchResult:
        """
        Retrieve multiple QTLs by their IDs with detailed error tracking.

        Args:
            qtl_ids: List of SGN QTL IDs

        Returns:
            BatchResult with successful QTLs and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(qtl_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for qtl_id in qtl_ids:
            try:
                qtl = self.get_qtl(qtl_id)
                if qtl:
                    result.successful.append(qtl.to_dict())
                else:
                    result.failed.append(
                        {"qtl_id": qtl_id, "error": "Not found", "error_type": "NotFoundError"}
                    )
                    errors_by_type["NotFoundError"] += 1
            except SGNNotFoundError:
                result.failed.append(
                    {"qtl_id": qtl_id, "error": "QTL not found", "error_type": "NotFoundError"}
                )
                errors_by_type["NotFoundError"] += 1
            except SGNAPIError as e:
                result.failed.append({"qtl_id": qtl_id, "error": str(e), "error_type": "APIError"})
                errors_by_type["APIError"] += 1
            except Exception as e:
                result.failed.append(
                    {"qtl_id": qtl_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    def batch_get_germplasm(
        self,
        germplasm_ids: List[str],
        include_pedigree: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple germplasm entries by their IDs with detailed error tracking.

        Args:
            germplasm_ids: List of BrAPI germplasm IDs
            include_pedigree: Whether to include pedigree information

        Returns:
            BatchResult with successful germplasm entries and error details
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(germplasm_ids))
        errors_by_type: Dict[str, int] = defaultdict(int)

        for germ_id in germplasm_ids:
            try:
                germplasm = self.get_germplasm(germ_id)
                if germplasm:
                    germ_data = germplasm.to_dict()
                    if include_pedigree:
                        pedigree = self.get_germplasm_pedigree(germ_id)
                        germ_data["pedigree_info"] = pedigree
                    result.successful.append(germ_data)
                else:
                    result.failed.append(
                        {
                            "germplasm_id": germ_id,
                            "error": "Not found",
                            "error_type": "NotFoundError",
                        }
                    )
                    errors_by_type["NotFoundError"] += 1
            except SGNNotFoundError:
                result.failed.append(
                    {
                        "germplasm_id": germ_id,
                        "error": "Germplasm not found",
                        "error_type": "NotFoundError",
                    }
                )
                errors_by_type["NotFoundError"] += 1
            except SGNAPIError as e:
                result.failed.append(
                    {"germplasm_id": germ_id, "error": str(e), "error_type": "APIError"}
                )
                errors_by_type["APIError"] += 1
            except Exception as e:
                result.failed.append(
                    {"germplasm_id": germ_id, "error": str(e), "error_type": type(e).__name__}
                )
                errors_by_type[type(e).__name__] += 1

        result.errors_by_type = dict(errors_by_type)
        result.processing_time_seconds = time.time() - start_time
        return result

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_loci_to_gff3(
        self,
        loci: List[LocusInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export loci to GFF3 format.

        Args:
            loci: List of LocusInfo objects
            include_header: Whether to include GFF3 header

        Returns:
            GFF3 formatted string
        """
        lines = []

        if include_header:
            lines.append("##gff-version 3")
            lines.append(f"##date {datetime.now().strftime('%Y-%m-%d')}")
            lines.append("##source SGN-MCP-Client")

        for locus in loci:
            if not locus.chromosome:
                continue

            # Determine coordinates (placeholder if not available)
            start = 1
            end = 1000

            attributes = [f"ID=SGN_locus_{locus.locus_id}"]
            if locus.locus_name:
                attributes.append(f"Name={locus.locus_name}")
            if locus.locus_symbol:
                attributes.append(f"symbol={locus.locus_symbol}")
            if locus.description:
                desc_clean = locus.description.replace(";", ",").replace("=", "-")
                attributes.append(f"description={desc_clean}")
            if locus.organism:
                attributes.append(f"organism={locus.organism}")

            line = "\t".join(
                [
                    locus.chromosome,
                    "SGN",
                    "gene",
                    str(start),
                    str(end),
                    ".",
                    ".",
                    ".",
                    ";".join(attributes),
                ]
            )
            lines.append(line)

        return "\n".join(lines)

    def export_loci_to_tsv(
        self,
        loci: List[LocusInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export loci to TSV format.

        Args:
            loci: List of LocusInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "locus_id",
                "locus_name",
                "locus_symbol",
                "description",
                "chromosome",
                "organism",
                "genome_locus",
                "linkage_group",
                "synonyms",
                "gene_activity",
            ]
            lines.append("\t".join(headers))

        for locus in loci:
            row = [
                str(locus.locus_id),
                locus.locus_name or "",
                locus.locus_symbol or "",
                locus.description or "",
                locus.chromosome or "",
                locus.organism or "",
                locus.genome_locus or "",
                locus.linkage_group or "",
                "|".join(locus.synonyms) if locus.synonyms else "",
                locus.gene_activity or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_loci_to_json(
        self,
        loci: List[LocusInfo],
        include_metadata: bool = True,
    ) -> str:
        """
        Export loci to JSON format.

        Args:
            loci: List of LocusInfo objects
            include_metadata: Whether to include export metadata

        Returns:
            JSON formatted string
        """
        data = {
            "loci": [locus.to_dict() for locus in loci],
        }

        if include_metadata:
            data["metadata"] = {
                "source": "Sol Genomics Network (SGN)",
                "export_date": datetime.now().isoformat(),
                "total_loci": len(loci),
                "client_version": "AgBioData-MCP-SGNClient/1.0",
            }

        return json.dumps(data, indent=2)

    def export_qtls_to_tsv(
        self,
        qtls: List[QTLInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export QTLs to TSV format.

        Args:
            qtls: List of QTLInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "qtl_id",
                "qtl_symbol",
                "qtl_name",
                "trait_name",
                "chromosome",
                "peak_marker",
                "peak_position",
                "start_position",
                "end_position",
                "lod_score",
                "r2_value",
                "confidence_interval",
                "population_name",
                "species",
                "publication",
            ]
            lines.append("\t".join(headers))

        for qtl in qtls:
            row = [
                str(qtl.qtl_id),
                qtl.qtl_symbol or "",
                qtl.qtl_name or "",
                qtl.trait_name or "",
                qtl.chromosome or "",
                qtl.peak_marker or "",
                str(qtl.peak_position) if qtl.peak_position else "",
                str(qtl.start_position) if qtl.start_position else "",
                str(qtl.end_position) if qtl.end_position else "",
                str(qtl.lod_score) if qtl.lod_score else "",
                str(qtl.r2_value) if qtl.r2_value else "",
                qtl.confidence_interval or "",
                qtl.population_name or "",
                qtl.species or "",
                qtl.publication or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_markers_to_tsv(
        self,
        markers: List[MarkerInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export markers to TSV format.

        Args:
            markers: List of MarkerInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "marker_id",
                "marker_name",
                "marker_type",
                "chromosome",
                "position",
                "linkage_group",
                "species",
                "map_name",
                "forward_primer",
                "reverse_primer",
                "sequence",
            ]
            lines.append("\t".join(headers))

        for marker in markers:
            row = [
                str(marker.marker_id),
                marker.marker_name or "",
                marker.marker_type or "",
                marker.chromosome or "",
                str(marker.position) if marker.position else "",
                marker.linkage_group or "",
                marker.species or "",
                marker.map_name or "",
                marker.forward_primer or "",
                marker.reverse_primer or "",
                marker.sequence or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_markers_to_fasta(
        self,
        markers: List[MarkerInfo],
        sequence_type: str = "sequence",
    ) -> str:
        """
        Export marker sequences to FASTA format.

        Args:
            markers: List of MarkerInfo objects
            sequence_type: Type of sequence - "sequence", "forward_primer", "reverse_primer"

        Returns:
            FASTA formatted string
        """
        lines = []

        for marker in markers:
            seq = None
            if sequence_type == "sequence":
                seq = marker.sequence
            elif sequence_type == "forward_primer":
                seq = marker.forward_primer
            elif sequence_type == "reverse_primer":
                seq = marker.reverse_primer

            if seq:
                header = f">SGN_marker_{marker.marker_id}"
                if marker.marker_name:
                    header += f"|{marker.marker_name}"
                if marker.marker_type:
                    header += f"|{marker.marker_type}"
                if marker.chromosome:
                    header += f"|chr{marker.chromosome}"

                lines.append(header)
                # Wrap sequence at 60 characters
                for i in range(0, len(seq), 60):
                    lines.append(seq[i : i + 60])

        return "\n".join(lines)

    def export_germplasm_to_tsv(
        self,
        germplasm_list: List[GermplasmInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export germplasm to TSV format.

        Args:
            germplasm_list: List of GermplasmInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "germplasm_id",
                "germplasm_name",
                "accession_number",
                "species",
                "genus",
                "pedigree",
                "seed_source",
                "institute_code",
                "institute_name",
                "biological_status",
                "country_of_origin",
                "synonyms",
            ]
            lines.append("\t".join(headers))

        for germ in germplasm_list:
            row = [
                germ.germplasm_id,
                germ.germplasm_name or "",
                germ.accession_number or "",
                germ.species or "",
                germ.genus or "",
                germ.pedigree or "",
                germ.seed_source or "",
                germ.institute_code or "",
                germ.institute_name or "",
                germ.biological_status or "",
                germ.country_of_origin or "",
                "|".join(germ.synonyms) if germ.synonyms else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_phenotypes_to_tsv(
        self,
        phenotypes: List[PhenotypeInfo],
        include_header: bool = True,
    ) -> str:
        """
        Export phenotypes to TSV format.

        Args:
            phenotypes: List of PhenotypeInfo objects
            include_header: Whether to include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "phenotype_id",
                "observable",
                "attribute",
                "value",
                "unit",
                "individual_name",
                "accession_name",
                "population_name",
                "project_name",
            ]
            lines.append("\t".join(headers))

        for pheno in phenotypes:
            row = [
                str(pheno.phenotype_id),
                pheno.observable or "",
                pheno.attribute or "",
                pheno.value or "",
                pheno.unit or "",
                pheno.individual_name or "",
                pheno.accession_name or "",
                pheno.population_name or "",
                pheno.project_name or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    # =========================================================================
    # Solanaceae-Specific Analysis Methods
    # =========================================================================

    def search_fruit_quality_genes(
        self,
        category: Optional[str] = None,
        species: str = "tomato",
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for fruit quality genes in tomato.

        Args:
            category: Filter by category (fruit_size, fruit_shape, fruit_color, ripening, flavor, texture)
            species: Species to search in
            limit: Maximum results

        Returns:
            List of gene information dictionaries
        """
        genes = []
        gene_dict = TOMATO_FRUIT_QUALITY_GENES

        for gene_name, gene_info in gene_dict.items():
            if category and gene_info.get("category") != category:
                continue

            try:
                loci = self.search_loci(gene_name, species=species, limit=5)
                gene_data = {
                    "gene_name": gene_name,
                    "description": gene_info["description"],
                    "category": gene_info["category"],
                    "sgn_loci": [locus.to_dict() for locus in loci],
                    "found_in_sgn": len(loci) > 0,
                }
                genes.append(gene_data)

                if len(genes) >= limit:
                    break
            except SGNError:
                genes.append(
                    {
                        "gene_name": gene_name,
                        "description": gene_info["description"],
                        "category": gene_info["category"],
                        "sgn_loci": [],
                        "found_in_sgn": False,
                    }
                )

        return genes

    def search_disease_resistance_genes(
        self,
        pathogen: Optional[str] = None,
        species: str = "tomato",
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for disease resistance genes.

        Args:
            pathogen: Filter by pathogen (e.g., "Phytophthora", "Fusarium", "ToMV")
            species: Species to search in
            limit: Maximum results

        Returns:
            List of resistance gene information
        """
        genes = []

        gene_dict = (
            TOMATO_DISEASE_RESISTANCE_GENES
            if species.lower() == "tomato"
            else (
                POTATO_DISEASE_RESISTANCE_GENES
                if species.lower() == "potato"
                else TOMATO_DISEASE_RESISTANCE_GENES
            )
        )

        for gene_name, gene_info in gene_dict.items():
            if pathogen:
                pathogen_lower = pathogen.lower()
                gene_pathogen = gene_info.get("pathogen", "").lower()
                if pathogen_lower not in gene_pathogen:
                    continue

            try:
                loci = self.search_loci(gene_name, species=species, limit=5)
                gene_data = {
                    "gene_name": gene_name,
                    "description": gene_info["description"],
                    "pathogen": gene_info.get("pathogen"),
                    "chromosome": gene_info.get("chromosome"),
                    "source": gene_info.get("source"),
                    "sgn_loci": [locus.to_dict() for locus in loci],
                    "found_in_sgn": len(loci) > 0,
                }
                genes.append(gene_data)

                if len(genes) >= limit:
                    break
            except SGNError:
                genes.append(
                    {
                        "gene_name": gene_name,
                        "description": gene_info["description"],
                        "pathogen": gene_info.get("pathogen"),
                        "sgn_loci": [],
                        "found_in_sgn": False,
                    }
                )

        return genes

    def search_stress_tolerance_genes(
        self,
        stress_type: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for abiotic stress tolerance genes in Solanaceae.

        Args:
            stress_type: Filter by stress type (heat, drought, salt, cold)
            limit: Maximum results

        Returns:
            List of stress tolerance gene information
        """
        genes = []

        for gene_name, gene_info in SOLANACEAE_STRESS_GENES.items():
            if stress_type and gene_info.get("stress_type") != stress_type:
                continue

            try:
                loci = self.search_loci(gene_name, limit=5)
                gene_data = {
                    "gene_name": gene_name,
                    "description": gene_info["description"],
                    "stress_type": gene_info["stress_type"],
                    "sgn_loci": [locus.to_dict() for locus in loci],
                    "found_in_sgn": len(loci) > 0,
                }
                genes.append(gene_data)

                if len(genes) >= limit:
                    break
            except SGNError:
                genes.append(
                    {
                        "gene_name": gene_name,
                        "description": gene_info["description"],
                        "stress_type": gene_info["stress_type"],
                        "sgn_loci": [],
                        "found_in_sgn": False,
                    }
                )

        return genes

    def get_fruit_quality_profile(
        self,
        locus_id: int,
        species: str = "tomato",
    ) -> FruitQualityProfile:
        """
        Build a comprehensive fruit quality profile for a locus.

        Args:
            locus_id: SGN locus ID
            species: Species name

        Returns:
            FruitQualityProfile with quality-related information
        """
        profile = FruitQualityProfile(
            locus_id=locus_id,
            species=species,
        )

        # Get basic locus information
        try:
            locus = self.get_locus(locus_id)
            if locus:
                profile.locus_name = locus.locus_name or locus.locus_symbol

                # Check if locus is related to known fruit quality genes
                locus_name_lower = (profile.locus_name or "").lower()

                for gene_name, gene_info in TOMATO_FRUIT_QUALITY_GENES.items():
                    if gene_name.lower() in locus_name_lower:
                        category = gene_info["category"]
                        if category == "fruit_color":
                            if "lycopene" in gene_info["description"].lower():
                                profile.lycopene_genes.append(gene_name)
                            elif "carotene" in gene_info["description"].lower():
                                profile.beta_carotene_genes.append(gene_name)
                            else:
                                profile.color_mutations.append(gene_name)
                        elif category == "ripening":
                            if "ethylene" in gene_info["description"].lower():
                                profile.ethylene_pathway_genes.append(gene_name)
                            else:
                                profile.ripening_genes.append(gene_name)
                        elif category == "flavor":
                            if (
                                "sugar" in gene_info["description"].lower()
                                or "Brix" in gene_info["description"]
                            ):
                                profile.sugar_content_genes.append(gene_name)
                            elif (
                                "aroma" in gene_info["description"].lower()
                                or "volatile" in gene_info["description"].lower()
                            ):
                                profile.aroma_volatiles_genes.append(gene_name)
                        elif category == "texture":
                            profile.texture_genes.append(gene_name)
                        elif category in ["fruit_size", "fruit_shape"]:
                            profile.fruit_shape_genes.append(gene_name)
        except SGNError as e:
            logger.warning(f"Error getting locus {locus_id}: {e}")

        # Search for associated QTLs
        try:
            if profile.locus_name:
                qtls = self.search_qtls(profile.locus_name, limit=10)
                for qtl in qtls:
                    trait_lower = (qtl.trait_name or "").lower()
                    if any(kw in trait_lower for kw in ["weight", "size", "fruit"]):
                        profile.fruit_weight_qtls.append(qtl.to_dict())
        except SGNError:
            pass

        # Search for associated phenotypes
        try:
            if profile.locus_name:
                phenotypes = self.search_phenotypes(profile.locus_name, limit=20)
                profile.phenotypes = [p.to_dict() for p in phenotypes]
        except SGNError:
            pass

        return profile

    def get_disease_resistance_profile(
        self,
        locus_id: int,
        species: str = "tomato",
    ) -> DiseaseResistanceProfile:
        """
        Build a disease resistance profile for a locus.

        Args:
            locus_id: SGN locus ID
            species: Species name

        Returns:
            DiseaseResistanceProfile with resistance information
        """
        profile = DiseaseResistanceProfile(
            locus_id=locus_id,
            species=species,
        )

        # Get basic locus information
        try:
            locus = self.get_locus(locus_id)
            if locus:
                profile.locus_name = locus.locus_name or locus.locus_symbol

                # Check if locus matches known resistance genes
                locus_name = profile.locus_name or ""

                gene_dict = (
                    TOMATO_DISEASE_RESISTANCE_GENES
                    if species.lower() == "tomato"
                    else (
                        POTATO_DISEASE_RESISTANCE_GENES
                        if species.lower() == "potato"
                        else TOMATO_DISEASE_RESISTANCE_GENES
                    )
                )

                for gene_name, gene_info in gene_dict.items():
                    if gene_name.lower() in locus_name.lower():
                        profile.resistance_genes.append(
                            {
                                "gene_name": gene_name,
                                "description": gene_info["description"],
                                "pathogen": gene_info.get("pathogen"),
                                "chromosome": gene_info.get("chromosome"),
                            }
                        )
                        if gene_info.get("pathogen"):
                            profile.pathogen_targets.append(gene_info["pathogen"])
                        if gene_info.get("source"):
                            profile.wild_sources.append(gene_info["source"])
        except SGNError as e:
            logger.warning(f"Error getting locus {locus_id}: {e}")

        # Search for associated QTLs
        try:
            if profile.locus_name:
                qtls = self.search_qtls(profile.locus_name, limit=10)
                for qtl in qtls:
                    trait_lower = (qtl.trait_name or "").lower()
                    if any(kw in trait_lower for kw in ["resistance", "disease", "blight", "wilt"]):
                        profile.resistance_qtls.append(qtl.to_dict())
        except SGNError:
            pass

        # Search for linked markers
        try:
            if profile.locus_name:
                markers = self.search_markers(profile.locus_name, limit=10)
                profile.linked_markers = [m.to_dict() for m in markers]
        except SGNError:
            pass

        # Get allele information
        try:
            alleles = self.get_locus_alleles(locus_id)
            for allele in alleles:
                allele_name = allele.get("allele_name", "").lower()
                if "resistant" in allele_name or allele_name.startswith("r"):
                    profile.resistance_alleles.append(allele)
                elif "susceptible" in allele_name or allele_name.startswith("s"):
                    profile.susceptible_alleles.append(allele)
        except SGNError:
            pass

        return profile

    def get_ripening_profile(
        self,
        locus_id: int,
    ) -> RipeningProfile:
        """
        Build a ripening profile for a tomato locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            RipeningProfile with ripening-related information
        """
        profile = RipeningProfile(locus_id=locus_id)

        # Get basic locus information
        try:
            locus = self.get_locus(locus_id)
            if locus:
                profile.locus_name = locus.locus_name or locus.locus_symbol
                locus_name_lower = (profile.locus_name or "").lower()

                # Check against known ripening genes
                ripening_genes = ["RIN", "NOR", "CNR"]
                ethylene_biosynthesis = ["ACS2", "ACS4", "ACO1"]
                ethylene_receptors = ["ETR3", "Nr"]
                ethylene_signaling = ["EIN2", "EIN3", "CTR1"]

                for gene in ripening_genes:
                    if gene.lower() in locus_name_lower:
                        profile.ripening_regulators.append(gene)

                for gene in ethylene_biosynthesis:
                    if gene.lower() in locus_name_lower:
                        profile.ethylene_biosynthesis_genes.append(gene)

                for gene in ethylene_receptors:
                    if gene.lower() in locus_name_lower:
                        profile.ethylene_receptor_genes.append(gene)

                for gene in ethylene_signaling:
                    if gene.lower() in locus_name_lower:
                        profile.ethylene_signaling_genes.append(gene)
        except SGNError as e:
            logger.warning(f"Error getting locus {locus_id}: {e}")

        # Get expression data
        try:
            expression = self.get_locus_expression(locus_id)
            if expression.get("expression_data"):
                profile.expression_during_ripening = expression["expression_data"]
        except SGNError:
            pass

        return profile

    def search_introgression_lines(
        self,
        donor_species: Optional[str] = None,
        chromosome: Optional[str] = None,
        trait: Optional[str] = None,
        limit: int = 50,
    ) -> List[Dict[str, Any]]:
        """
        Search for introgression lines.

        Args:
            donor_species: Filter by donor species (e.g., "S. pennellii", "S. habrochaites")
            chromosome: Filter by chromosome
            trait: Filter by associated trait
            limit: Maximum results

        Returns:
            List of introgression line information
        """
        logger.debug(f"Searching introgression lines: donor={donor_species}, chr={chromosome}")

        results = []

        # Search germplasm with introgression line keywords
        search_terms = ["IL", "introgression", "BIL"]
        if donor_species:
            search_terms.append(donor_species)

        for term in search_terms[:2]:  # Limit to avoid too many queries
            try:
                germplasm = self.search_germplasm(term, limit=limit // len(search_terms))
                for germ in germplasm:
                    il_data = {
                        "germplasm_id": germ.germplasm_id,
                        "name": germ.germplasm_name,
                        "species": germ.species,
                        "pedigree": germ.pedigree,
                        "institute": germ.institute_name,
                    }

                    # Filter by chromosome if specified
                    if chromosome:
                        if germ.pedigree and chromosome not in germ.pedigree:
                            continue

                    results.append(il_data)

                    if len(results) >= limit:
                        break
            except SGNError:
                continue

            if len(results) >= limit:
                break

        return results

    def find_qtl_overlaps(
        self,
        qtls: List[QTLInfo],
        tolerance_cm: float = 5.0,
    ) -> List[Dict[str, Any]]:
        """
        Find overlapping QTLs that may represent the same locus.

        Args:
            qtls: List of QTLInfo objects to analyze
            tolerance_cm: Position tolerance in cM for considering overlap

        Returns:
            List of QTL overlap clusters
        """
        # Group QTLs by chromosome/linkage group
        chr_groups: Dict[str, List[QTLInfo]] = defaultdict(list)
        for qtl in qtls:
            chr_key = qtl.chromosome or qtl.linkage_group or "unknown"
            chr_groups[chr_key].append(qtl)

        overlaps = []

        for chr_name, chr_qtls in chr_groups.items():
            # Sort by position
            sorted_qtls = sorted(
                [q for q in chr_qtls if q.peak_position is not None], key=lambda x: x.peak_position
            )

            # Find overlapping clusters
            i = 0
            while i < len(sorted_qtls):
                cluster = [sorted_qtls[i]]
                j = i + 1

                while j < len(sorted_qtls):
                    if sorted_qtls[j].peak_position - cluster[-1].peak_position <= tolerance_cm:
                        cluster.append(sorted_qtls[j])
                        j += 1
                    else:
                        break

                if len(cluster) > 1:
                    overlaps.append(
                        {
                            "chromosome": chr_name,
                            "qtls": [q.to_dict() for q in cluster],
                            "qtl_count": len(cluster),
                            "position_range": {
                                "start": cluster[0].peak_position,
                                "end": cluster[-1].peak_position,
                            },
                            "traits": list(set(q.trait_name for q in cluster if q.trait_name)),
                        }
                    )

                i = j

        return overlaps

    def compare_species_orthologs(
        self,
        gene_name: str,
        include_species: Optional[List[str]] = None,
    ) -> SpeciesComparison:
        """
        Compare orthologs across Solanaceae species.

        Args:
            gene_name: Gene name to search for
            include_species: List of species to include (default: all supported)

        Returns:
            SpeciesComparison with ortholog information
        """
        if include_species is None:
            include_species = ["tomato", "potato", "pepper", "eggplant", "tobacco"]

        comparison = SpeciesComparison(
            gene_id=gene_name,
            gene_name=gene_name,
        )

        for species in include_species:
            try:
                loci = self.search_loci(gene_name, species=species, limit=5)
                if loci:
                    ortholog_data = {
                        "locus_id": loci[0].locus_id,
                        "locus_name": loci[0].locus_name,
                        "locus_symbol": loci[0].locus_symbol,
                        "description": loci[0].description,
                        "chromosome": loci[0].chromosome,
                    }

                    if species == "tomato":
                        comparison.tomato_ortholog = ortholog_data
                    elif species == "potato":
                        comparison.potato_ortholog = ortholog_data
                    elif species == "pepper":
                        comparison.pepper_ortholog = ortholog_data
                    elif species == "eggplant":
                        comparison.eggplant_ortholog = ortholog_data
                    elif species == "tobacco":
                        comparison.tobacco_ortholog = ortholog_data
            except SGNError:
                continue

        # Count how many species have orthologs
        ortholog_count = sum(
            1
            for x in [
                comparison.tomato_ortholog,
                comparison.potato_ortholog,
                comparison.pepper_ortholog,
                comparison.eggplant_ortholog,
                comparison.tobacco_ortholog,
            ]
            if x is not None
        )

        comparison.conservation_score = (
            ortholog_count / len(include_species) if include_species else 0.0
        )

        return comparison

    def get_chromosome_summary(
        self,
        species: str = "tomato",
    ) -> Dict[str, Any]:
        """
        Get summary information for chromosomes.

        Args:
            species: Species name

        Returns:
            Dictionary with chromosome information
        """
        if species.lower() == "tomato":
            chr_data = TOMATO_CHROMOSOMES
        elif species.lower() == "potato":
            chr_data = POTATO_CHROMOSOMES
        else:
            chr_data = TOMATO_CHROMOSOMES

        total_length = sum(c["length"] for c in chr_data.values())

        return {
            "species": species,
            "chromosome_count": len(chr_data),
            "total_genome_length": total_length,
            "chromosomes": [
                {
                    "id": chr_id,
                    "name": info["name"],
                    "length": info["length"],
                    "length_mb": round(info["length"] / 1_000_000, 2),
                }
                for chr_id, info in chr_data.items()
            ],
        }

    def get_trait_categories(self) -> Dict[str, Any]:
        """
        Get available trait categories for Solanaceae.

        Returns:
            Dictionary of trait categories with descriptions
        """
        return SOLANACEAE_TRAIT_CATEGORIES

    def get_transcription_factor_families(self) -> Dict[str, Any]:
        """
        Get important transcription factor families for fruit development.

        Returns:
            Dictionary of TF families with key genes
        """
        return TOMATO_FRUIT_TF_FAMILIES

    def get_mapping_populations(self) -> Dict[str, Any]:
        """
        Get information about important mapping populations.

        Returns:
            Dictionary of mapping population information
        """
        return TOMATO_MAPPING_POPULATIONS

    # =========================================================================
    # Summary and Statistics Methods
    # =========================================================================

    def get_database_summary(self) -> Dict[str, Any]:
        """
        Get a summary of SGN database contents.

        Returns:
            Dictionary with database statistics
        """
        summary = {
            "database": "Sol Genomics Network (SGN)",
            "url": self.config.base_url,
            "supported_species": self.get_supported_species(),
            "species_count": len(SGNSpecies),
            "fruit_quality_genes": len(TOMATO_FRUIT_QUALITY_GENES),
            "tomato_resistance_genes": len(TOMATO_DISEASE_RESISTANCE_GENES),
            "potato_resistance_genes": len(POTATO_DISEASE_RESISTANCE_GENES),
            "stress_tolerance_genes": len(SOLANACEAE_STRESS_GENES),
            "trait_categories": list(SOLANACEAE_TRAIT_CATEGORIES.keys()),
            "tf_families": list(TOMATO_FRUIT_TF_FAMILIES.keys()),
            "mapping_populations": list(TOMATO_MAPPING_POPULATIONS.keys()),
        }

        # Try to get some actual counts from the database
        try:
            # Test search to verify connectivity
            test_loci = self.search_loci("Sl", limit=1)
            summary["connectivity"] = "available"
        except SGNError:
            summary["connectivity"] = "unavailable"

        return summary

    def get_search_summary(
        self,
        loci: List[LocusInfo],
        qtls: Optional[List[QTLInfo]] = None,
        markers: Optional[List[MarkerInfo]] = None,
    ) -> Dict[str, Any]:
        """
        Generate a summary of search results.

        Args:
            loci: List of LocusInfo objects
            qtls: Optional list of QTLInfo objects
            markers: Optional list of MarkerInfo objects

        Returns:
            Dictionary with search result summary
        """
        summary = {
            "locus_count": len(loci),
            "species_distribution": defaultdict(int),
            "chromosome_distribution": defaultdict(int),
        }

        for locus in loci:
            if locus.organism:
                summary["species_distribution"][locus.organism] += 1
            if locus.chromosome:
                summary["chromosome_distribution"][locus.chromosome] += 1

        summary["species_distribution"] = dict(summary["species_distribution"])
        summary["chromosome_distribution"] = dict(summary["chromosome_distribution"])

        if qtls:
            summary["qtl_count"] = len(qtls)
            qtl_traits = defaultdict(int)
            for qtl in qtls:
                if qtl.trait_name:
                    qtl_traits[qtl.trait_name] += 1
            summary["qtl_trait_distribution"] = dict(qtl_traits)

        if markers:
            summary["marker_count"] = len(markers)
            marker_types = defaultdict(int)
            for marker in markers:
                if marker.marker_type:
                    marker_types[marker.marker_type] += 1
            summary["marker_type_distribution"] = dict(marker_types)

        return summary

    # =========================================================================
    # Cross-Reference Methods
    # =========================================================================

    def get_external_references(
        self,
        locus_id: int,
    ) -> List[CrossReference]:
        """
        Get external database references for a locus.

        Args:
            locus_id: SGN locus ID

        Returns:
            List of CrossReference objects
        """
        references = []

        try:
            locus = self.get_locus(locus_id)
            if locus:
                # Add NCBI reference if genome locus available
                if locus.genome_locus:
                    references.append(
                        CrossReference(
                            sgn_id=str(locus_id),
                            database="NCBI Gene",
                            external_id=locus.genome_locus,
                            external_url=f"https://www.ncbi.nlm.nih.gov/gene/?term={locus.genome_locus}",
                            description="NCBI Gene reference",
                        )
                    )

                # Add GO references
                annotations = self.get_locus_annotations(locus_id)
                for go in annotations:
                    references.append(
                        CrossReference(
                            sgn_id=str(locus_id),
                            database="Gene Ontology",
                            external_id=go.go_id,
                            external_url=f"http://amigo.geneontology.org/amigo/term/{go.go_id}",
                            description=go.term_name,
                        )
                    )

        except SGNError as e:
            logger.warning(f"Error getting external references for locus {locus_id}: {e}")

        return references

    def find_related_databases(
        self,
        gene_name: str,
    ) -> Dict[str, List[str]]:
        """
        Find related entries in other databases for a gene.

        Args:
            gene_name: Gene name to search

        Returns:
            Dictionary mapping database names to potential IDs
        """
        related = {
            "sgn_loci": [],
            "suggested_uniprot": [],
            "suggested_ensembl": [],
            "suggested_ncbi": [],
        }

        try:
            loci = self.search_loci(gene_name, limit=10)
            for locus in loci:
                related["sgn_loci"].append(str(locus.locus_id))

                # Generate suggested external IDs
                if locus.organism:
                    if "lycopersicum" in locus.organism.lower():
                        related["suggested_ensembl"].append(f"Solyc_search:{gene_name}")
                    elif "tuberosum" in locus.organism.lower():
                        related["suggested_ensembl"].append(f"PGSC_search:{gene_name}")

                if locus.locus_symbol:
                    related["suggested_uniprot"].append(f"gene:{locus.locus_symbol}")
                    related["suggested_ncbi"].append(f"gene:{locus.locus_symbol}")

        except SGNError:
            pass

        return related

    def ping(self) -> bool:
        """
        Check if SGN is available.

        Returns:
            True if SGN is reachable, False otherwise
        """
        try:
            self._make_request("/", parse_json=False)
            return True
        except SGNError:
            return False

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info("SGN client closed")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions for Database Adapter Integration
# =============================================================================


def get_sgn_client(**kwargs) -> SGNClient:
    """
    Get a pre-configured SGN client.

    Returns:
        Configured SGNClient instance
    """
    return SGNClient(**kwargs)


def locus_to_gene_result(locus: LocusInfo, go_terms: Optional[List[GOAnnotation]] = None):
    """
    Convert a LocusInfo to a GeneResult compatible format.

    This function enables integration with the database_adapter.py
    GeneResult class.

    Args:
        locus: LocusInfo object from SGN
        go_terms: Optional list of GO annotations

    Returns:
        Dictionary compatible with GeneResult constructor
    """
    from typing import TYPE_CHECKING

    go_term_dicts = []
    if go_terms:
        for go in go_terms:
            go_term_dicts.append(
                {
                    "go_id": go.go_id,
                    "term_name": go.term_name,
                    "namespace": go.namespace,
                    "evidence_code": go.evidence_code,
                    "source_database": "sgn",
                }
            )

    return {
        "gene_id": str(locus.locus_id),
        "symbol": locus.locus_symbol,
        "name": locus.locus_name,
        "description": locus.description,
        "organism": locus.organism,
        "chromosome": locus.chromosome or locus.linkage_group,
        "start": None,
        "end": None,
        "go_terms": go_term_dicts,
        "source_database": "sgn",
    }


def go_annotation_to_go_term_result(go: GOAnnotation):
    """
    Convert a GOAnnotation to a GOTermResult compatible format.

    This function enables integration with the database_adapter.py
    GOTermResult class.

    Args:
        go: GOAnnotation object from SGN

    Returns:
        Dictionary compatible with GOTermResult constructor
    """
    return {
        "go_id": go.go_id,
        "term_name": go.term_name,
        "namespace": go.namespace,
        "evidence_code": go.evidence_code,
        "source_database": "sgn",
    }


# =============================================================================
# Additional Convenience Functions
# =============================================================================


def search_tomato_genes(query: str, limit: int = 50) -> List[LocusInfo]:
    """
    Convenience function to search for tomato genes.

    Args:
        query: Search query
        limit: Maximum results

    Returns:
        List of LocusInfo objects
    """
    with get_sgn_client() as client:
        return client.search_loci(query, species="tomato", limit=limit)


def search_potato_genes(query: str, limit: int = 50) -> List[LocusInfo]:
    """
    Convenience function to search for potato genes.

    Args:
        query: Search query
        limit: Maximum results

    Returns:
        List of LocusInfo objects
    """
    with get_sgn_client() as client:
        return client.search_loci(query, species="potato", limit=limit)


def search_pepper_genes(query: str, limit: int = 50) -> List[LocusInfo]:
    """
    Convenience function to search for pepper genes.

    Args:
        query: Search query
        limit: Maximum results

    Returns:
        List of LocusInfo objects
    """
    with get_sgn_client() as client:
        return client.search_loci(query, species="pepper", limit=limit)


def get_fruit_quality_genes(category: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    Get fruit quality genes from the knowledge base.

    Args:
        category: Optional category filter (fruit_size, fruit_shape, fruit_color, ripening, flavor, texture)

    Returns:
        List of gene information dictionaries
    """
    genes = []
    for gene_name, gene_info in TOMATO_FRUIT_QUALITY_GENES.items():
        if category and gene_info.get("category") != category:
            continue
        genes.append(
            {
                "gene_name": gene_name,
                "description": gene_info["description"],
                "category": gene_info["category"],
            }
        )
    return genes


def get_disease_resistance_genes(
    species: str = "tomato",
    pathogen: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Get disease resistance genes from the knowledge base.

    Args:
        species: Species (tomato or potato)
        pathogen: Optional pathogen filter

    Returns:
        List of gene information dictionaries
    """
    gene_dict = (
        TOMATO_DISEASE_RESISTANCE_GENES
        if species.lower() == "tomato"
        else (
            POTATO_DISEASE_RESISTANCE_GENES
            if species.lower() == "potato"
            else TOMATO_DISEASE_RESISTANCE_GENES
        )
    )

    genes = []
    for gene_name, gene_info in gene_dict.items():
        if pathogen:
            pathogen_lower = pathogen.lower()
            gene_pathogen = gene_info.get("pathogen", "").lower()
            if pathogen_lower not in gene_pathogen:
                continue
        genes.append(
            {
                "gene_name": gene_name,
                "description": gene_info["description"],
                "pathogen": gene_info.get("pathogen"),
                "chromosome": gene_info.get("chromosome"),
                "source": gene_info.get("source"),
            }
        )
    return genes


def get_stress_tolerance_genes(stress_type: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    Get stress tolerance genes from the knowledge base.

    Args:
        stress_type: Optional filter (heat, drought, salt, cold)

    Returns:
        List of gene information dictionaries
    """
    genes = []
    for gene_name, gene_info in SOLANACEAE_STRESS_GENES.items():
        if stress_type and gene_info.get("stress_type") != stress_type:
            continue
        genes.append(
            {
                "gene_name": gene_name,
                "description": gene_info["description"],
                "stress_type": gene_info["stress_type"],
            }
        )
    return genes


def search_late_blight_resistance_genes(species: str = "tomato") -> List[Dict[str, Any]]:
    """
    Search for late blight resistance genes.

    Args:
        species: Species (tomato or potato)

    Returns:
        List of resistance gene information
    """
    return get_disease_resistance_genes(species, pathogen="Phytophthora")


def search_virus_resistance_genes(species: str = "tomato") -> List[Dict[str, Any]]:
    """
    Search for virus resistance genes.

    Args:
        species: Species (tomato or potato)

    Returns:
        List of resistance gene information
    """
    gene_dict = (
        TOMATO_DISEASE_RESISTANCE_GENES
        if species.lower() == "tomato"
        else (
            POTATO_DISEASE_RESISTANCE_GENES
            if species.lower() == "potato"
            else TOMATO_DISEASE_RESISTANCE_GENES
        )
    )

    genes = []
    for gene_name, gene_info in gene_dict.items():
        pathogen = gene_info.get("pathogen", "").lower()
        if any(v in pathogen for v in ["virus", "tomv", "pvx", "pvy", "tswv", "tylcv"]):
            genes.append(
                {
                    "gene_name": gene_name,
                    "description": gene_info["description"],
                    "pathogen": gene_info.get("pathogen"),
                    "chromosome": gene_info.get("chromosome"),
                }
            )
    return genes


def search_ripening_genes() -> List[Dict[str, Any]]:
    """
    Search for fruit ripening genes.

    Returns:
        List of ripening gene information
    """
    return get_fruit_quality_genes(category="ripening")


def search_fruit_color_genes() -> List[Dict[str, Any]]:
    """
    Search for fruit color genes.

    Returns:
        List of fruit color gene information
    """
    return get_fruit_quality_genes(category="fruit_color")


def search_fruit_size_genes() -> List[Dict[str, Any]]:
    """
    Search for fruit size genes.

    Returns:
        List of fruit size gene information
    """
    return get_fruit_quality_genes(category="fruit_size")


def search_drought_tolerance_genes() -> List[Dict[str, Any]]:
    """
    Search for drought tolerance genes.

    Returns:
        List of drought tolerance gene information
    """
    return get_stress_tolerance_genes(stress_type="drought")


def search_heat_tolerance_genes() -> List[Dict[str, Any]]:
    """
    Search for heat tolerance genes.

    Returns:
        List of heat tolerance gene information
    """
    return get_stress_tolerance_genes(stress_type="heat")


def search_salt_tolerance_genes() -> List[Dict[str, Any]]:
    """
    Search for salt tolerance genes.

    Returns:
        List of salt tolerance gene information
    """
    return get_stress_tolerance_genes(stress_type="salt")


def analyze_fruit_quality(locus_id: int) -> FruitQualityProfile:
    """
    Analyze fruit quality associations for a locus.

    Args:
        locus_id: SGN locus ID

    Returns:
        FruitQualityProfile with quality information
    """
    with get_sgn_client() as client:
        return client.get_fruit_quality_profile(locus_id)


def analyze_disease_resistance(locus_id: int, species: str = "tomato") -> DiseaseResistanceProfile:
    """
    Analyze disease resistance for a locus.

    Args:
        locus_id: SGN locus ID
        species: Species name

    Returns:
        DiseaseResistanceProfile with resistance information
    """
    with get_sgn_client() as client:
        return client.get_disease_resistance_profile(locus_id, species)


def compare_solanaceae_orthologs(gene_name: str) -> SpeciesComparison:
    """
    Compare orthologs across Solanaceae species.

    Args:
        gene_name: Gene name to search

    Returns:
        SpeciesComparison with ortholog information
    """
    with get_sgn_client() as client:
        return client.compare_species_orthologs(gene_name)


def get_tomato_chromosome_info() -> Dict[str, Any]:
    """
    Get tomato chromosome information.

    Returns:
        Dictionary with chromosome summary
    """
    with get_sgn_client() as client:
        return client.get_chromosome_summary("tomato")


def get_potato_chromosome_info() -> Dict[str, Any]:
    """
    Get potato chromosome information.

    Returns:
        Dictionary with chromosome summary
    """
    with get_sgn_client() as client:
        return client.get_chromosome_summary("potato")


def batch_search_genes(
    queries: List[str],
    species: str = "tomato",
) -> BatchResult:
    """
    Perform batch gene searches.

    Args:
        queries: List of search queries
        species: Species to search in

    Returns:
        BatchResult with search results
    """
    with get_sgn_client() as client:
        return client.batch_search_loci(queries, species=species)


def export_loci_gff3(loci: List[LocusInfo]) -> str:
    """
    Export loci to GFF3 format.

    Args:
        loci: List of LocusInfo objects

    Returns:
        GFF3 formatted string
    """
    with get_sgn_client() as client:
        return client.export_loci_to_gff3(loci)


def export_markers_fasta(markers: List[MarkerInfo]) -> str:
    """
    Export marker sequences to FASTA format.

    Args:
        markers: List of MarkerInfo objects

    Returns:
        FASTA formatted string
    """
    with get_sgn_client() as client:
        return client.export_markers_to_fasta(markers)


def get_sgn_database_summary() -> Dict[str, Any]:
    """
    Get SGN database summary information.

    Returns:
        Dictionary with database summary
    """
    with get_sgn_client() as client:
        return client.get_database_summary()


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("Sol Genomics Network (SGN) Client - Quick Test")
    print("=" * 70)

    with get_sgn_client() as client:
        # Test connectivity
        print("\n1. Testing SGN connectivity...")
        if client.ping():
            print("   SGN is available!")
        else:
            print("   SGN is not available. Tests may fail.")

        # Test locus search
        print("\n2. Searching for 'SlERF' loci...")
        try:
            loci = client.search_loci("SlERF", species="tomato", limit=5)
            print(f"   Found {len(loci)} loci:")
            for locus in loci[:3]:
                print(f"   - {locus.locus_id}: {locus.locus_name or locus.locus_symbol}")
                if locus.description:
                    print(f"     {locus.description[:60]}...")
        except SGNError as e:
            print(f"   Error: {e}")

        # Test trait search
        print("\n3. Searching for 'fruit' traits...")
        try:
            traits = client.search_traits("fruit", limit=5)
            print(f"   Found {len(traits)} traits:")
            for trait in traits[:3]:
                print(f"   - {trait.trait_name}")
                if trait.definition:
                    print(f"     {trait.definition[:60]}...")
        except SGNError as e:
            print(f"   Error: {e}")

        # Test marker search
        print("\n4. Searching for 'TG' markers...")
        try:
            markers = client.search_markers("TG", limit=5)
            print(f"   Found {len(markers)} markers:")
            for marker in markers[:3]:
                print(f"   - {marker.marker_name} ({marker.marker_type})")
        except SGNError as e:
            print(f"   Error: {e}")

        # Test BrAPI germplasm search
        print("\n5. Searching for germplasm 'Micro-Tom'...")
        try:
            germplasm = client.search_germplasm("Micro-Tom", limit=5)
            print(f"   Found {len(germplasm)} germplasm entries:")
            for gp in germplasm[:3]:
                print(f"   - {gp.germplasm_name} ({gp.species})")
        except SGNError as e:
            print(f"   Error: {e}")

        # Test supported species
        print("\n6. Supported species:")
        for species in client.get_supported_species():
            print(f"   - {species}")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
