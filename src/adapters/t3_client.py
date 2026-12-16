"""
T3 - The Triticeae Toolbox REST API Client.

This module provides a production-ready client for querying T3 (The Triticeae Toolbox),
a comprehensive database for wheat, barley, and oat breeding data.

T3 Website: https://triticeaetoolbox.org

T3 provides separate instances for each crop:
- Wheat: https://wheat.triticeaetoolbox.org
- Barley: https://barley.triticeaetoolbox.org
- Oat: https://oat.triticeaetoolbox.org

T3 implements the BrAPI (Breeding API) standard and provides:
- Germplasm/breeding line data
- Marker and genotype data (SNP arrays, GBS)
- Phenotype and trial data
- Pedigree information
- Genomic selection data

Features:
- BrAPI v2.0 endpoint support (extends base BrAPI client patterns)
- Crop-specific instances (wheat, barley, oat)
- Germplasm search and retrieval
- Genotype data access (markers, calls, variant sets)
- Phenotype observations and trial data
- Pedigree information
- Rate limiting to respect server limits
- Response caching with TTL
- Automatic retries with exponential backoff

API Documentation:
- BrAPI specification: https://brapi.org/specification
- T3 BrAPI endpoints: https://{crop}.triticeaetoolbox.org/brapi/v2

Example usage:
    # Create client for wheat T3
    client = T3Client(T3Crop.WHEAT)

    # Search for germplasm
    results = client.search_germplasm(germplasmNames=["Pioneer"])

    # Get genotype data
    calls = client.get_genotype_calls(germplasmDbId="12345")

    # Get phenotype data for a study
    observations = client.get_observations(studyDbId="trial123")

    # Get pedigree information
    pedigree = client.get_pedigree(germplasmDbId="12345")
"""

import hashlib
import json
import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from threading import Lock
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)


class T3Crop(Enum):
    """Supported T3 crop instances."""

    WHEAT = "wheat"
    BARLEY = "barley"
    OAT = "oat"


@dataclass
class T3Config:
    """Configuration for T3 client."""

    crop: T3Crop
    base_url: str
    name: str
    rate_limit: float = 3.0  # requests per second (conservative for T3 servers)
    cache_ttl: int = 300  # cache TTL in seconds (5 minutes)
    timeout: int = 60  # request timeout in seconds
    max_retries: int = 3
    retry_backoff: float = 1.0
    auth_token: Optional[str] = None
    api_version: str = "v2"


# Pre-configured T3 server instances
T3_SERVER_CONFIGS = {
    T3Crop.WHEAT: T3Config(
        crop=T3Crop.WHEAT,
        base_url="https://wheat.triticeaetoolbox.org/brapi/v2",
        name="T3/Wheat",
        rate_limit=3.0,
    ),
    T3Crop.BARLEY: T3Config(
        crop=T3Crop.BARLEY,
        base_url="https://barley.triticeaetoolbox.org/brapi/v2",
        name="T3/Barley",
        rate_limit=3.0,
    ),
    T3Crop.OAT: T3Config(
        crop=T3Crop.OAT,
        base_url="https://oat.triticeaetoolbox.org/brapi/v2",
        name="T3/Oat",
        rate_limit=3.0,
    ),
}


# Crop-specific chromosome configurations
CROP_CHROMOSOMES = {
    T3Crop.WHEAT: [
        "1A",
        "1B",
        "1D",
        "2A",
        "2B",
        "2D",
        "3A",
        "3B",
        "3D",
        "4A",
        "4B",
        "4D",
        "5A",
        "5B",
        "5D",
        "6A",
        "6B",
        "6D",
        "7A",
        "7B",
        "7D",
    ],
    T3Crop.BARLEY: ["1H", "2H", "3H", "4H", "5H", "6H", "7H"],
    T3Crop.OAT: [
        "1A",
        "1C",
        "1D",
        "2A",
        "2C",
        "2D",
        "3A",
        "3C",
        "3D",
        "4A",
        "4C",
        "4D",
        "5A",
        "5C",
        "5D",
        "6A",
        "6C",
        "6D",
        "7A",
        "7C",
        "7D",
    ],
}


# =============================================================================
# Crop-Specific Trait Dictionaries
# =============================================================================

# Major wheat traits and their standard abbreviations
WHEAT_TRAITS = {
    # Yield components
    "GY": {"name": "Grain Yield", "unit": "kg/ha", "category": "yield"},
    "TKW": {"name": "Thousand Kernel Weight", "unit": "g", "category": "yield"},
    "HI": {"name": "Harvest Index", "unit": "%", "category": "yield"},
    "SPM": {"name": "Spikes Per Meter", "unit": "count/m", "category": "yield"},
    "GPS": {"name": "Grains Per Spike", "unit": "count", "category": "yield"},
    "SPS": {"name": "Spikelets Per Spike", "unit": "count", "category": "yield"},
    "BIOMASS": {"name": "Above Ground Biomass", "unit": "kg/ha", "category": "yield"},
    # Quality traits
    "PROT": {"name": "Grain Protein Content", "unit": "%", "category": "quality"},
    "SDS": {"name": "SDS Sedimentation Volume", "unit": "mL", "category": "quality"},
    "MIXO": {"name": "Mixograph Score", "unit": "score", "category": "quality"},
    "TW": {"name": "Test Weight", "unit": "kg/hL", "category": "quality"},
    "FY": {"name": "Flour Yield", "unit": "%", "category": "quality"},
    "HARD": {"name": "Grain Hardness", "unit": "PSI", "category": "quality"},
    "STARCH": {"name": "Starch Content", "unit": "%", "category": "quality"},
    "GLUTEN": {"name": "Wet Gluten Content", "unit": "%", "category": "quality"},
    "LOAF_VOL": {"name": "Loaf Volume", "unit": "cc", "category": "quality"},
    # Agronomic traits
    "HD": {"name": "Heading Date", "unit": "days", "category": "phenology"},
    "FD": {"name": "Flowering Date", "unit": "days", "category": "phenology"},
    "MAT": {"name": "Maturity Date", "unit": "days", "category": "phenology"},
    "PH": {"name": "Plant Height", "unit": "cm", "category": "morphology"},
    "LODG": {"name": "Lodging Score", "unit": "score 1-9", "category": "agronomic"},
    "COLD": {"name": "Cold Tolerance", "unit": "score 1-9", "category": "stress"},
    "WINTER": {"name": "Winter Hardiness", "unit": "score 1-9", "category": "stress"},
    "DROUGHT": {"name": "Drought Tolerance", "unit": "score 1-9", "category": "stress"},
    "HEAT": {"name": "Heat Tolerance", "unit": "score 1-9", "category": "stress"},
    # Disease resistance
    "SR": {"name": "Stem Rust Resistance", "unit": "score", "category": "disease"},
    "YR": {"name": "Stripe Rust Resistance", "unit": "score", "category": "disease"},
    "LR": {"name": "Leaf Rust Resistance", "unit": "score", "category": "disease"},
    "PM": {"name": "Powdery Mildew Resistance", "unit": "score", "category": "disease"},
    "FHB": {"name": "Fusarium Head Blight Resistance", "unit": "score", "category": "disease"},
    "SEP": {"name": "Septoria Resistance", "unit": "score", "category": "disease"},
    "TAN": {"name": "Tan Spot Resistance", "unit": "score", "category": "disease"},
    "SB": {"name": "Spot Blotch Resistance", "unit": "score", "category": "disease"},
    "BYD": {"name": "Barley Yellow Dwarf Resistance", "unit": "score", "category": "disease"},
    "BUNT": {"name": "Common Bunt Resistance", "unit": "score", "category": "disease"},
    # Root traits
    "RL": {"name": "Root Length", "unit": "cm", "category": "root"},
    "RDW": {"name": "Root Dry Weight", "unit": "g", "category": "root"},
    "RSA": {"name": "Root Surface Area", "unit": "cm2", "category": "root"},
}

# Major barley traits
BARLEY_TRAITS = {
    # Yield components
    "GY": {"name": "Grain Yield", "unit": "kg/ha", "category": "yield"},
    "TKW": {"name": "Thousand Kernel Weight", "unit": "g", "category": "yield"},
    "HI": {"name": "Harvest Index", "unit": "%", "category": "yield"},
    "KPS": {"name": "Kernels Per Spike", "unit": "count", "category": "yield"},
    "TPM": {"name": "Tillers Per Meter", "unit": "count/m", "category": "yield"},
    # Malting quality
    "MALT": {"name": "Malting Quality", "unit": "score", "category": "quality"},
    "ME": {"name": "Malt Extract", "unit": "%", "category": "quality"},
    "DP": {"name": "Diastatic Power", "unit": "degrees Lintner", "category": "quality"},
    "AA": {"name": "Alpha Amylase", "unit": "DU", "category": "quality"},
    "PROT": {"name": "Grain Protein Content", "unit": "%", "category": "quality"},
    "TW": {"name": "Test Weight", "unit": "kg/hL", "category": "quality"},
    "PLUMP": {"name": "Plump Kernels", "unit": "%", "category": "quality"},
    "THIN": {"name": "Thin Kernels", "unit": "%", "category": "quality"},
    "BGN": {"name": "Beta-Glucan Content", "unit": "%", "category": "quality"},
    "FAN": {"name": "Free Amino Nitrogen", "unit": "mg/L", "category": "quality"},
    "S/T": {"name": "Soluble/Total Protein Ratio", "unit": "ratio", "category": "quality"},
    # Feed quality
    "FEED": {"name": "Feed Quality", "unit": "score", "category": "quality"},
    "NDF": {"name": "Neutral Detergent Fiber", "unit": "%", "category": "quality"},
    "ADF": {"name": "Acid Detergent Fiber", "unit": "%", "category": "quality"},
    # Agronomic traits
    "HD": {"name": "Heading Date", "unit": "days", "category": "phenology"},
    "MAT": {"name": "Maturity Date", "unit": "days", "category": "phenology"},
    "PH": {"name": "Plant Height", "unit": "cm", "category": "morphology"},
    "LODG": {"name": "Lodging Score", "unit": "score 1-9", "category": "agronomic"},
    "COLD": {"name": "Cold Tolerance", "unit": "score 1-9", "category": "stress"},
    "DROUGHT": {"name": "Drought Tolerance", "unit": "score 1-9", "category": "stress"},
    # Disease resistance
    "NB": {"name": "Net Blotch Resistance", "unit": "score", "category": "disease"},
    "SB": {"name": "Spot Blotch Resistance", "unit": "score", "category": "disease"},
    "SCALD": {"name": "Scald Resistance", "unit": "score", "category": "disease"},
    "PM": {"name": "Powdery Mildew Resistance", "unit": "score", "category": "disease"},
    "SR": {"name": "Stem Rust Resistance", "unit": "score", "category": "disease"},
    "BYD": {"name": "Barley Yellow Dwarf Resistance", "unit": "score", "category": "disease"},
    "SMUT": {"name": "Loose Smut Resistance", "unit": "score", "category": "disease"},
    "FHB": {"name": "Fusarium Head Blight Resistance", "unit": "score", "category": "disease"},
}

# Major oat traits
OAT_TRAITS = {
    # Yield components
    "GY": {"name": "Grain Yield", "unit": "kg/ha", "category": "yield"},
    "TKW": {"name": "Thousand Kernel Weight", "unit": "g", "category": "yield"},
    "HI": {"name": "Harvest Index", "unit": "%", "category": "yield"},
    "PPM": {"name": "Panicles Per Meter", "unit": "count/m", "category": "yield"},
    # Quality traits - Feed/Food
    "PROT": {"name": "Grain Protein Content", "unit": "%", "category": "quality"},
    "OIL": {"name": "Oil Content", "unit": "%", "category": "quality"},
    "BGLUCAN": {"name": "Beta-Glucan Content", "unit": "%", "category": "quality"},
    "TW": {"name": "Test Weight", "unit": "kg/hL", "category": "quality"},
    "GI": {"name": "Groat Index", "unit": "%", "category": "quality"},
    "HULL": {"name": "Hull Content", "unit": "%", "category": "quality"},
    "PLUMP": {"name": "Plump Kernels", "unit": "%", "category": "quality"},
    # Agronomic traits
    "HD": {"name": "Heading Date", "unit": "days", "category": "phenology"},
    "MAT": {"name": "Maturity Date", "unit": "days", "category": "phenology"},
    "PH": {"name": "Plant Height", "unit": "cm", "category": "morphology"},
    "LODG": {"name": "Lodging Score", "unit": "score 1-9", "category": "agronomic"},
    "COLD": {"name": "Cold Tolerance", "unit": "score 1-9", "category": "stress"},
    # Disease resistance
    "CR": {"name": "Crown Rust Resistance", "unit": "score", "category": "disease"},
    "SR": {"name": "Stem Rust Resistance", "unit": "score", "category": "disease"},
    "SMUT": {"name": "Smut Resistance", "unit": "score", "category": "disease"},
    "BYD": {"name": "Barley Yellow Dwarf Resistance", "unit": "score", "category": "disease"},
    "SEPT": {"name": "Septoria Resistance", "unit": "score", "category": "disease"},
    "FHB": {"name": "Fusarium Head Blight Resistance", "unit": "score", "category": "disease"},
}

# Crop-specific trait dictionary mapping
CROP_TRAITS = {
    T3Crop.WHEAT: WHEAT_TRAITS,
    T3Crop.BARLEY: BARLEY_TRAITS,
    T3Crop.OAT: OAT_TRAITS,
}

# Major disease resistance genes by crop
DISEASE_RESISTANCE_GENES = {
    T3Crop.WHEAT: {
        # Stem rust (Sr genes)
        "Sr31": {
            "disease": "Stem Rust",
            "chromosome": "1BL",
            "source": "Petkus rye",
            "effective": True,
        },
        "Sr38": {
            "disease": "Stem Rust",
            "chromosome": "2AS",
            "source": "Triticum ventricosum",
            "effective": True,
        },
        "Sr24": {
            "disease": "Stem Rust",
            "chromosome": "3DL",
            "source": "Thinopyrum ponticum",
            "effective": True,
        },
        "Sr26": {
            "disease": "Stem Rust",
            "chromosome": "6AL",
            "source": "Thinopyrum ponticum",
            "effective": True,
        },
        "Sr36": {
            "disease": "Stem Rust",
            "chromosome": "2BS",
            "source": "Triticum timopheevii",
            "effective": True,
        },
        "Sr50": {
            "disease": "Stem Rust",
            "chromosome": "1DL",
            "source": "Imperial rye",
            "effective": True,
        },
        # Leaf rust (Lr genes)
        "Lr34": {
            "disease": "Leaf Rust",
            "chromosome": "7DS",
            "source": "Chinese Spring",
            "effective": True,
            "adult_plant": True,
        },
        "Lr46": {
            "disease": "Leaf Rust",
            "chromosome": "1BL",
            "source": "Pavon 76",
            "effective": True,
            "adult_plant": True,
        },
        "Lr67": {
            "disease": "Leaf Rust",
            "chromosome": "4DL",
            "source": "PI 250413",
            "effective": True,
            "adult_plant": True,
        },
        "Lr21": {
            "disease": "Leaf Rust",
            "chromosome": "1DL",
            "source": "Ae. tauschii",
            "effective": True,
        },
        "Lr37": {
            "disease": "Leaf Rust",
            "chromosome": "2AS",
            "source": "T. ventricosum",
            "effective": True,
        },
        # Stripe/Yellow rust (Yr genes)
        "Yr5": {
            "disease": "Stripe Rust",
            "chromosome": "2BL",
            "source": "T. spelta",
            "effective": True,
        },
        "Yr15": {
            "disease": "Stripe Rust",
            "chromosome": "1BS",
            "source": "T. dicoccoides",
            "effective": True,
        },
        "Yr18": {
            "disease": "Stripe Rust",
            "chromosome": "7DS",
            "source": "Chinese Spring",
            "effective": True,
            "adult_plant": True,
        },
        "Yr36": {
            "disease": "Stripe Rust",
            "chromosome": "6BS",
            "source": "T. dicoccoides",
            "effective": True,
            "high_temp": True,
        },
        "Yr46": {
            "disease": "Stripe Rust",
            "chromosome": "4DL",
            "source": "PI 250413",
            "effective": True,
            "adult_plant": True,
        },
        # Powdery mildew (Pm genes)
        "Pm3a": {
            "disease": "Powdery Mildew",
            "chromosome": "1AS",
            "source": "Asosan",
            "effective": True,
        },
        "Pm8": {
            "disease": "Powdery Mildew",
            "chromosome": "1BL",
            "source": "Petkus rye",
            "effective": False,
        },
        "Pm21": {
            "disease": "Powdery Mildew",
            "chromosome": "6VS",
            "source": "Haynaldia villosa",
            "effective": True,
        },
        # Fusarium head blight (Fhb genes)
        "Fhb1": {
            "disease": "Fusarium Head Blight",
            "chromosome": "3BS",
            "source": "Sumai 3",
            "effective": True,
            "qgene": True,
        },
        "Fhb2": {
            "disease": "Fusarium Head Blight",
            "chromosome": "6BS",
            "source": "Sumai 3",
            "effective": True,
            "qgene": True,
        },
        "Fhb5": {
            "disease": "Fusarium Head Blight",
            "chromosome": "5AS",
            "source": "Wangshuibai",
            "effective": True,
            "qgene": True,
        },
    },
    T3Crop.BARLEY: {
        # Powdery mildew (Mla genes)
        "Mla1": {
            "disease": "Powdery Mildew",
            "chromosome": "1HS",
            "source": "Various",
            "effective": True,
        },
        "Mla6": {
            "disease": "Powdery Mildew",
            "chromosome": "1HS",
            "source": "Various",
            "effective": True,
        },
        "Mla13": {
            "disease": "Powdery Mildew",
            "chromosome": "1HS",
            "source": "Various",
            "effective": True,
        },
        "mlo": {
            "disease": "Powdery Mildew",
            "chromosome": "4HL",
            "source": "Ethiopian landrace",
            "effective": True,
            "broad_spectrum": True,
        },
        # Scald (Rrs genes)
        "Rrs1": {"disease": "Scald", "chromosome": "3HS", "source": "Atlas", "effective": True},
        "Rrs2": {"disease": "Scald", "chromosome": "7H", "source": "Various", "effective": True},
        # Net blotch (Rpt genes)
        "Rpt4": {
            "disease": "Net Blotch",
            "chromosome": "7HL",
            "source": "Galleon",
            "effective": True,
        },
        "Rpt5": {
            "disease": "Net Blotch",
            "chromosome": "6HS",
            "source": "CIho 2291",
            "effective": True,
        },
        # Stem rust
        "Rpg1": {
            "disease": "Stem Rust",
            "chromosome": "7HL",
            "source": "Peatland",
            "effective": True,
        },
        "rpg4": {
            "disease": "Stem Rust",
            "chromosome": "5HL",
            "source": "Q21861",
            "effective": True,
        },
    },
    T3Crop.OAT: {
        # Crown rust (Pc genes)
        "Pc38": {
            "disease": "Crown Rust",
            "chromosome": "5A",
            "source": "Various",
            "effective": True,
        },
        "Pc39": {
            "disease": "Crown Rust",
            "chromosome": "7A",
            "source": "Various",
            "effective": True,
        },
        "Pc48": {
            "disease": "Crown Rust",
            "chromosome": "3C",
            "source": "Various",
            "effective": True,
        },
        "Pc68": {
            "disease": "Crown Rust",
            "chromosome": "Unknown",
            "source": "A. sterilis",
            "effective": True,
        },
        "Pc91": {
            "disease": "Crown Rust",
            "chromosome": "Unknown",
            "source": "A. magna",
            "effective": True,
        },
        "Pc94": {
            "disease": "Crown Rust",
            "chromosome": "Unknown",
            "source": "Leggett",
            "effective": True,
        },
        # Stem rust (Pg genes)
        "Pg2": {
            "disease": "Stem Rust",
            "chromosome": "Unknown",
            "source": "Various",
            "effective": True,
        },
        "Pg9": {
            "disease": "Stem Rust",
            "chromosome": "Unknown",
            "source": "Various",
            "effective": True,
        },
        "Pg13": {
            "disease": "Stem Rust",
            "chromosome": "Unknown",
            "source": "Various",
            "effective": True,
        },
    },
}

# Standard genotyping platforms/marker arrays
GENOTYPING_PLATFORMS = {
    T3Crop.WHEAT: {
        "90K_SNP": {
            "name": "90K iSelect SNP Array",
            "markers": 81587,
            "technology": "Illumina Infinium",
        },
        "820K_SNP": {
            "name": "Axiom 820K SNP Array",
            "markers": 819571,
            "technology": "Affymetrix Axiom",
        },
        "660K_SNP": {
            "name": "Axiom 660K SNP Array",
            "markers": 630517,
            "technology": "Affymetrix Axiom",
        },
        "35K_SNP": {
            "name": "Axiom 35K Breeders Array",
            "markers": 35143,
            "technology": "Affymetrix Axiom",
        },
        "GBS": {"name": "Genotyping-by-Sequencing", "markers": "variable", "technology": "GBS"},
        "KASP": {"name": "KASP Markers", "markers": "variable", "technology": "LGC KASP"},
    },
    T3Crop.BARLEY: {
        "50K_SNP": {
            "name": "50K iSelect SNP Array",
            "markers": 44040,
            "technology": "Illumina Infinium",
        },
        "9K_SNP": {
            "name": "9K iSelect SNP Array",
            "markers": 7864,
            "technology": "Illumina Infinium",
        },
        "GBS": {"name": "Genotyping-by-Sequencing", "markers": "variable", "technology": "GBS"},
    },
    T3Crop.OAT: {
        "6K_SNP": {
            "name": "6K Infinium SNP Array",
            "markers": 6000,
            "technology": "Illumina Infinium",
        },
        "GBS": {"name": "Genotyping-by-Sequencing", "markers": "variable", "technology": "GBS"},
    },
}

# Market classes by crop
MARKET_CLASSES = {
    T3Crop.WHEAT: {
        "HRW": {"name": "Hard Red Winter", "region": "Great Plains", "use": "bread"},
        "HRS": {"name": "Hard Red Spring", "region": "Northern Plains", "use": "bread"},
        "SRW": {"name": "Soft Red Winter", "region": "Eastern US", "use": "pastry/cookies"},
        "SW": {"name": "Soft White", "region": "Pacific Northwest", "use": "pastry/noodles"},
        "HW": {"name": "Hard White", "region": "Various", "use": "bread/noodles"},
        "DUR": {"name": "Durum", "region": "Northern Plains", "use": "pasta"},
    },
    T3Crop.BARLEY: {
        "2ROW_MALT": {"name": "Two-Row Malting", "use": "malting/brewing"},
        "6ROW_MALT": {"name": "Six-Row Malting", "use": "malting/brewing"},
        "2ROW_FEED": {"name": "Two-Row Feed", "use": "feed"},
        "6ROW_FEED": {"name": "Six-Row Feed", "use": "feed"},
        "FOOD": {"name": "Food Barley", "use": "human food"},
        "HULLESS": {"name": "Hulless Barley", "use": "food/feed"},
    },
    T3Crop.OAT: {
        "MILLING": {"name": "Milling Oat", "use": "human food"},
        "FEED": {"name": "Feed Oat", "use": "livestock feed"},
        "FORAGE": {"name": "Forage Oat", "use": "hay/silage"},
        "HULLESS": {"name": "Hulless Oat", "use": "food/feed"},
    },
}

# Major breeding programs/institutions
BREEDING_INSTITUTIONS = {
    T3Crop.WHEAT: {
        "KSU": {"name": "Kansas State University", "country": "USA", "focus": ["HRW"]},
        "NDSU": {
            "name": "North Dakota State University",
            "country": "USA",
            "focus": ["HRS", "DUR"],
        },
        "OSU": {"name": "Oklahoma State University", "country": "USA", "focus": ["HRW"]},
        "TAMU": {"name": "Texas A&M University", "country": "USA", "focus": ["HRW"]},
        "WSU": {"name": "Washington State University", "country": "USA", "focus": ["SW", "HW"]},
        "UMN": {"name": "University of Minnesota", "country": "USA", "focus": ["HRS"]},
        "CIMMYT": {"name": "CIMMYT", "country": "Mexico", "focus": ["bread", "durum"]},
        "SDSU": {
            "name": "South Dakota State University",
            "country": "USA",
            "focus": ["HRS", "HRW"],
        },
        "CORNELL": {"name": "Cornell University", "country": "USA", "focus": ["SRW"]},
        "PURDUE": {"name": "Purdue University", "country": "USA", "focus": ["SRW"]},
        "UIUC": {"name": "University of Illinois", "country": "USA", "focus": ["SRW"]},
    },
    T3Crop.BARLEY: {
        "OSU": {"name": "Oregon State University", "country": "USA", "focus": ["malting", "food"]},
        "UMN": {"name": "University of Minnesota", "country": "USA", "focus": ["malting"]},
        "NDSU": {
            "name": "North Dakota State University",
            "country": "USA",
            "focus": ["malting", "feed"],
        },
        "UCD": {"name": "University of California Davis", "country": "USA", "focus": ["malting"]},
        "VATECH": {"name": "Virginia Tech", "country": "USA", "focus": ["malting", "feed"]},
        "AMBA": {
            "name": "American Malting Barley Association",
            "country": "USA",
            "focus": ["malting"],
        },
    },
    T3Crop.OAT: {
        "SDSU": {"name": "South Dakota State University", "country": "USA", "focus": ["milling"]},
        "UMN": {"name": "University of Minnesota", "country": "USA", "focus": ["milling"]},
        "UWIS": {
            "name": "University of Wisconsin",
            "country": "USA",
            "focus": ["milling", "forage"],
        },
        "CORNELL": {"name": "Cornell University", "country": "USA", "focus": ["milling"]},
        "USDA_ARS": {"name": "USDA-ARS Aberdeen", "country": "USA", "focus": ["milling"]},
    },
}

# Standard trial/study types
STUDY_TYPES = {
    "YT": {"name": "Yield Trial", "description": "Multi-location yield performance evaluation"},
    "PYT": {"name": "Preliminary Yield Trial", "description": "Early-stage yield evaluation"},
    "AYT": {"name": "Advanced Yield Trial", "description": "Advanced-stage yield evaluation"},
    "UNT": {"name": "Uniform Nursery Trial", "description": "Regional uniform variety evaluation"},
    "NUR": {"name": "Nursery", "description": "Line development and selection nursery"},
    "DIS": {"name": "Disease Nursery", "description": "Disease resistance screening"},
    "QUA": {"name": "Quality Trial", "description": "End-use quality evaluation"},
    "GS": {"name": "Genomic Selection Training", "description": "Training population for GS"},
    "GWAS": {"name": "GWAS Panel", "description": "Association mapping panel"},
    "RIL": {"name": "RIL Population", "description": "Recombinant inbred line population"},
    "DH": {"name": "Doubled Haploid Population", "description": "DH mapping/breeding population"},
    "NAM": {"name": "Nested Association Mapping", "description": "NAM population"},
}

# Trait categories for grouping
TRAIT_CATEGORIES = {
    "yield": {"name": "Yield Components", "description": "Grain yield and yield-related traits"},
    "quality": {
        "name": "End-Use Quality",
        "description": "Milling, baking, malting quality traits",
    },
    "phenology": {"name": "Phenology", "description": "Heading, flowering, maturity dates"},
    "morphology": {"name": "Morphology", "description": "Plant height, spike characteristics"},
    "agronomic": {
        "name": "Agronomic",
        "description": "Lodging, standability, agronomic adaptation",
    },
    "disease": {
        "name": "Disease Resistance",
        "description": "Resistance to fungal, viral, bacterial diseases",
    },
    "stress": {
        "name": "Abiotic Stress",
        "description": "Tolerance to cold, heat, drought, salinity",
    },
    "root": {"name": "Root Traits", "description": "Root architecture and function"},
}

# Biological status codes (MCPD standard)
BIOLOGICAL_STATUS_CODES = {
    "100": "Wild",
    "110": "Natural wild",
    "120": "Semi-natural/wild",
    "200": "Weedy",
    "300": "Traditional cultivar/landrace",
    "400": "Breeding/research material",
    "410": "Breeder's line",
    "411": "Synthetic population",
    "412": "Hybrid",
    "413": "Founder stock/base population",
    "414": "Inbred line",
    "415": "Segregating population",
    "416": "Clonal selection",
    "420": "Genetic stock",
    "421": "Mutant",
    "422": "Cytogenetic stock",
    "423": "Other genetic stock",
    "500": "Advanced/improved cultivar",
    "600": "GMO",
    "999": "Other",
}


# =============================================================================
# Data Classes for T3 Responses
# =============================================================================


@dataclass
class Germplasm:
    """Germplasm/breeding line information from T3."""

    germplasmDbId: str
    germplasmName: Optional[str] = None
    accessionNumber: Optional[str] = None
    germplasmPUI: Optional[str] = None
    pedigree: Optional[str] = None
    seedSource: Optional[str] = None
    seedSourceDescription: Optional[str] = None
    genus: Optional[str] = None
    species: Optional[str] = None
    subtaxa: Optional[str] = None
    commonCropName: Optional[str] = None
    instituteCode: Optional[str] = None
    instituteName: Optional[str] = None
    biologicalStatusOfAccessionCode: Optional[str] = None
    countryOfOriginCode: Optional[str] = None
    defaultDisplayName: Optional[str] = None
    documentationURL: Optional[str] = None
    breedingMethodDbId: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    taxonIds: List[Dict[str, str]] = field(default_factory=list)
    donors: List[Dict[str, Any]] = field(default_factory=list)
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "accessionNumber": self.accessionNumber,
            "germplasmPUI": self.germplasmPUI,
            "pedigree": self.pedigree,
            "seedSource": self.seedSource,
            "genus": self.genus,
            "species": self.species,
            "subtaxa": self.subtaxa,
            "commonCropName": self.commonCropName,
            "instituteCode": self.instituteCode,
            "instituteName": self.instituteName,
            "biologicalStatusOfAccessionCode": self.biologicalStatusOfAccessionCode,
            "countryOfOriginCode": self.countryOfOriginCode,
            "defaultDisplayName": self.defaultDisplayName,
            "breedingMethodDbId": self.breedingMethodDbId,
            "synonyms": self.synonyms,
            "taxonIds": self.taxonIds,
            "donors": self.donors,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def display_name(self) -> str:
        """Return best available display name."""
        return (
            self.defaultDisplayName
            or self.germplasmName
            or self.accessionNumber
            or self.germplasmDbId
        )


@dataclass
class Pedigree:
    """Pedigree information from T3."""

    germplasmDbId: str
    germplasmName: Optional[str] = None
    pedigree: Optional[str] = None
    crossingPlan: Optional[str] = None
    crossingYear: Optional[int] = None
    familyCode: Optional[str] = None
    parent1DbId: Optional[str] = None
    parent1Name: Optional[str] = None
    parent1Type: Optional[str] = None  # MALE, FEMALE, SELF, POPULATION
    parent2DbId: Optional[str] = None
    parent2Name: Optional[str] = None
    parent2Type: Optional[str] = None
    siblings: List[Dict[str, Any]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "pedigree": self.pedigree,
            "crossingPlan": self.crossingPlan,
            "crossingYear": self.crossingYear,
            "familyCode": self.familyCode,
            "parent1DbId": self.parent1DbId,
            "parent1Name": self.parent1Name,
            "parent1Type": self.parent1Type,
            "parent2DbId": self.parent2DbId,
            "parent2Name": self.parent2Name,
            "parent2Type": self.parent2Type,
            "siblings": self.siblings,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Marker:
    """Genetic marker from T3."""

    markerDbId: str
    markerName: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    markerType: Optional[str] = None  # SNP, SSR, DArT, etc.
    chromosome: Optional[str] = None
    position: Optional[float] = None  # genetic position (cM)
    physicalPosition: Optional[int] = None  # physical position (bp)
    referenceAllele: Optional[str] = None
    alternateAlleles: List[str] = field(default_factory=list)
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "markerDbId": self.markerDbId,
            "markerName": self.markerName,
            "synonyms": self.synonyms,
            "markerType": self.markerType,
            "chromosome": self.chromosome,
            "position": self.position,
            "physicalPosition": self.physicalPosition,
            "referenceAllele": self.referenceAllele,
            "alternateAlleles": self.alternateAlleles,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.chromosome and self.position is not None:
            return f"{self.chromosome}:{self.position:.2f}cM"
        elif self.chromosome and self.physicalPosition is not None:
            return f"{self.chromosome}:{self.physicalPosition}bp"
        return self.chromosome


@dataclass
class Variant:
    """Genetic variant from T3 (BrAPI genotyping module)."""

    variantDbId: str
    variantNames: List[str] = field(default_factory=list)
    variantType: Optional[str] = None
    variantSetDbId: List[str] = field(default_factory=list)
    referenceName: Optional[str] = None  # chromosome
    referenceDbId: Optional[str] = None
    referenceBases: Optional[str] = None
    alternateBases: List[str] = field(default_factory=list)
    start: Optional[int] = None
    end: Optional[int] = None
    created: Optional[str] = None
    updated: Optional[str] = None
    filtersApplied: Optional[bool] = None
    filtersFailed: List[str] = field(default_factory=list)
    filtersPassed: Optional[bool] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variantDbId": self.variantDbId,
            "variantNames": self.variantNames,
            "variantType": self.variantType,
            "variantSetDbId": self.variantSetDbId,
            "referenceName": self.referenceName,
            "referenceDbId": self.referenceDbId,
            "referenceBases": self.referenceBases,
            "alternateBases": self.alternateBases,
            "start": self.start,
            "end": self.end,
            "created": self.created,
            "updated": self.updated,
            "filtersApplied": self.filtersApplied,
            "filtersFailed": self.filtersFailed,
            "filtersPassed": self.filtersPassed,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }

    @property
    def location(self) -> Optional[str]:
        """Return formatted location string."""
        if self.referenceName and self.start is not None:
            end_str = f"-{self.end}" if self.end else ""
            return f"{self.referenceName}:{self.start}{end_str}"
        return None


@dataclass
class VariantSet:
    """Variant set (genotyping dataset) from T3."""

    variantSetDbId: str
    variantSetName: Optional[str] = None
    studyDbId: Optional[str] = None
    variantCount: Optional[int] = None
    callSetCount: Optional[int] = None
    referenceSetDbId: Optional[str] = None
    analysis: List[Dict[str, Any]] = field(default_factory=list)
    availableFormats: List[Dict[str, Any]] = field(default_factory=list)
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variantSetDbId": self.variantSetDbId,
            "variantSetName": self.variantSetName,
            "studyDbId": self.studyDbId,
            "variantCount": self.variantCount,
            "callSetCount": self.callSetCount,
            "referenceSetDbId": self.referenceSetDbId,
            "analysis": self.analysis,
            "availableFormats": self.availableFormats,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class CallSet:
    """Call set (sample in genotyping context) from T3."""

    callSetDbId: str
    callSetName: Optional[str] = None
    sampleDbId: Optional[str] = None
    germplasmDbId: Optional[str] = None
    variantSetDbIds: List[str] = field(default_factory=list)
    created: Optional[str] = None
    updated: Optional[str] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "callSetDbId": self.callSetDbId,
            "callSetName": self.callSetName,
            "sampleDbId": self.sampleDbId,
            "germplasmDbId": self.germplasmDbId,
            "variantSetDbIds": self.variantSetDbIds,
            "created": self.created,
            "updated": self.updated,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class GenotypeCall:
    """Genotype call from T3."""

    callSetDbId: str
    callSetName: Optional[str] = None
    variantDbId: Optional[str] = None
    variantName: Optional[str] = None
    variantSetDbId: Optional[str] = None
    genotype: Optional[Dict[str, Any]] = None
    genotypeValue: Optional[str] = None
    genotypeMetadata: List[Dict[str, Any]] = field(default_factory=list)
    phaseSet: Optional[str] = None
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "callSetDbId": self.callSetDbId,
            "callSetName": self.callSetName,
            "variantDbId": self.variantDbId,
            "variantName": self.variantName,
            "variantSetDbId": self.variantSetDbId,
            "genotype": self.genotype,
            "genotypeValue": self.genotypeValue,
            "genotypeMetadata": self.genotypeMetadata,
            "phaseSet": self.phaseSet,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Study:
    """Study/trial information from T3."""

    studyDbId: str
    studyName: Optional[str] = None
    studyCode: Optional[str] = None
    studyDescription: Optional[str] = None
    studyType: Optional[str] = None
    startDate: Optional[str] = None
    endDate: Optional[str] = None
    active: Optional[bool] = None
    trialDbId: Optional[str] = None
    trialName: Optional[str] = None
    programDbId: Optional[str] = None
    programName: Optional[str] = None
    locationDbId: Optional[str] = None
    locationName: Optional[str] = None
    commonCropName: Optional[str] = None
    seasons: List[str] = field(default_factory=list)
    contacts: List[Dict[str, Any]] = field(default_factory=list)
    dataLinks: List[Dict[str, Any]] = field(default_factory=list)
    environmentParameters: List[Dict[str, Any]] = field(default_factory=list)
    experimentalDesign: Optional[Dict[str, Any]] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "studyDbId": self.studyDbId,
            "studyName": self.studyName,
            "studyCode": self.studyCode,
            "studyDescription": self.studyDescription,
            "studyType": self.studyType,
            "startDate": self.startDate,
            "endDate": self.endDate,
            "active": self.active,
            "trialDbId": self.trialDbId,
            "trialName": self.trialName,
            "programDbId": self.programDbId,
            "programName": self.programName,
            "locationDbId": self.locationDbId,
            "locationName": self.locationName,
            "commonCropName": self.commonCropName,
            "seasons": self.seasons,
            "contacts": self.contacts,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class Observation:
    """Phenotype observation from T3."""

    observationDbId: str
    observationUnitDbId: Optional[str] = None
    observationUnitName: Optional[str] = None
    germplasmDbId: Optional[str] = None
    germplasmName: Optional[str] = None
    studyDbId: Optional[str] = None
    observationVariableDbId: Optional[str] = None
    observationVariableName: Optional[str] = None
    value: Optional[str] = None
    observationTimeStamp: Optional[str] = None
    collector: Optional[str] = None
    season: Optional[Dict[str, Any]] = None
    geoCoordinates: Optional[Dict[str, Any]] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "observationDbId": self.observationDbId,
            "observationUnitDbId": self.observationUnitDbId,
            "observationUnitName": self.observationUnitName,
            "germplasmDbId": self.germplasmDbId,
            "germplasmName": self.germplasmName,
            "studyDbId": self.studyDbId,
            "observationVariableDbId": self.observationVariableDbId,
            "observationVariableName": self.observationVariableName,
            "value": self.value,
            "observationTimeStamp": self.observationTimeStamp,
            "collector": self.collector,
            "season": self.season,
            "geoCoordinates": self.geoCoordinates,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class ObservationVariable:
    """Observation variable (trait) definition from T3."""

    observationVariableDbId: str
    observationVariableName: Optional[str] = None
    observationVariablePUI: Optional[str] = None
    synonyms: List[str] = field(default_factory=list)
    trait: Optional[Dict[str, Any]] = None
    method: Optional[Dict[str, Any]] = None
    scale: Optional[Dict[str, Any]] = None
    ontologyReference: Optional[Dict[str, Any]] = None
    commonCropName: Optional[str] = None
    language: Optional[str] = None
    defaultValue: Optional[str] = None
    documentationURL: Optional[str] = None
    externalReferences: List[Dict[str, str]] = field(default_factory=list)
    additionalInfo: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "observationVariableDbId": self.observationVariableDbId,
            "observationVariableName": self.observationVariableName,
            "observationVariablePUI": self.observationVariablePUI,
            "synonyms": self.synonyms,
            "trait": self.trait,
            "method": self.method,
            "scale": self.scale,
            "ontologyReference": self.ontologyReference,
            "commonCropName": self.commonCropName,
            "defaultValue": self.defaultValue,
            "documentationURL": self.documentationURL,
            "externalReferences": self.externalReferences,
            "additionalInfo": self.additionalInfo,
        }


@dataclass
class ServerInfo:
    """T3 BrAPI server information."""

    serverName: Optional[str] = None
    serverDescription: Optional[str] = None
    organizationName: Optional[str] = None
    organizationURL: Optional[str] = None
    contactEmail: Optional[str] = None
    documentationURL: Optional[str] = None
    location: Optional[str] = None
    calls: List[Dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "serverName": self.serverName,
            "serverDescription": self.serverDescription,
            "organizationName": self.organizationName,
            "organizationURL": self.organizationURL,
            "contactEmail": self.contactEmail,
            "documentationURL": self.documentationURL,
            "location": self.location,
            "calls": self.calls,
        }


@dataclass
class BatchResult:
    """Result of a batch operation with detailed tracking."""

    successful: List[Any] = field(default_factory=list)
    failed: List[Dict[str, Any]] = field(default_factory=list)
    total_requested: int = 0
    total_successful: int = 0
    total_failed: int = 0
    errors: Dict[str, str] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    processing_time: float = 0.0

    def add_success(self, item: Any):
        """Add a successful result."""
        self.successful.append(item)
        self.total_successful += 1

    def add_failure(self, identifier: str, error: str, item: Optional[Any] = None):
        """Add a failed result with error details."""
        self.failed.append({"identifier": identifier, "error": error, "item": item})
        self.errors[identifier] = error
        self.total_failed += 1

    def add_warning(self, message: str):
        """Add a warning message."""
        self.warnings.append(message)

    @property
    def success_rate(self) -> float:
        """Calculate success rate as percentage."""
        if self.total_requested == 0:
            return 0.0
        return (self.total_successful / self.total_requested) * 100

    def to_dict(self) -> Dict[str, Any]:
        return {
            "total_requested": self.total_requested,
            "total_successful": self.total_successful,
            "total_failed": self.total_failed,
            "success_rate": f"{self.success_rate:.1f}%",
            "errors": self.errors,
            "warnings": self.warnings,
            "processing_time": f"{self.processing_time:.2f}s",
        }


@dataclass
class GermplasmProfile:
    """Comprehensive germplasm profile with phenotype and genotype data."""

    germplasm: Germplasm
    pedigree: Optional[Pedigree] = None
    phenotypes: Dict[str, List[Observation]] = field(default_factory=dict)
    genotype_summary: Dict[str, Any] = field(default_factory=dict)
    studies: List[Study] = field(default_factory=list)
    resistance_genes: List[str] = field(default_factory=list)
    market_class: Optional[str] = None
    breeding_program: Optional[str] = None
    release_year: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm": self.germplasm.to_dict(),
            "pedigree": self.pedigree.to_dict() if self.pedigree else None,
            "phenotypes": {k: [o.to_dict() for o in v] for k, v in self.phenotypes.items()},
            "genotype_summary": self.genotype_summary,
            "studies": [s.to_dict() for s in self.studies],
            "resistance_genes": self.resistance_genes,
            "market_class": self.market_class,
            "breeding_program": self.breeding_program,
            "release_year": self.release_year,
        }


@dataclass
class StudyAnalysis:
    """Analysis results for a study/trial."""

    study: Study
    germplasm_count: int = 0
    trait_count: int = 0
    observation_count: int = 0
    locations: List[str] = field(default_factory=list)
    years: List[int] = field(default_factory=list)
    traits_measured: List[str] = field(default_factory=list)
    trait_statistics: Dict[str, Dict[str, float]] = field(default_factory=dict)
    top_performers: Dict[str, List[Dict[str, Any]]] = field(default_factory=dict)
    heritability_estimates: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "study": self.study.to_dict(),
            "germplasm_count": self.germplasm_count,
            "trait_count": self.trait_count,
            "observation_count": self.observation_count,
            "locations": self.locations,
            "years": self.years,
            "traits_measured": self.traits_measured,
            "trait_statistics": self.trait_statistics,
            "top_performers": self.top_performers,
            "heritability_estimates": self.heritability_estimates,
        }


@dataclass
class PedigreeTree:
    """Pedigree tree structure for ancestry analysis."""

    root_germplasm: Germplasm
    ancestors: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    descendants: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    depth: int = 0
    total_ancestors: int = 0
    total_descendants: int = 0
    common_ancestors: List[str] = field(default_factory=list)
    inbreeding_coefficient: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "root_germplasm": self.root_germplasm.to_dict(),
            "ancestors": self.ancestors,
            "descendants": self.descendants,
            "depth": self.depth,
            "total_ancestors": self.total_ancestors,
            "total_descendants": self.total_descendants,
            "common_ancestors": self.common_ancestors,
            "inbreeding_coefficient": self.inbreeding_coefficient,
        }


@dataclass
class MarkerAnalysis:
    """Analysis of marker data for a germplasm set."""

    germplasm_ids: List[str] = field(default_factory=list)
    variant_set_id: Optional[str] = None
    total_markers: int = 0
    polymorphic_markers: int = 0
    monomorphic_markers: int = 0
    missing_rate: float = 0.0
    heterozygosity: float = 0.0
    markers_per_chromosome: Dict[str, int] = field(default_factory=dict)
    maf_distribution: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "germplasm_ids": self.germplasm_ids,
            "variant_set_id": self.variant_set_id,
            "total_markers": self.total_markers,
            "polymorphic_markers": self.polymorphic_markers,
            "monomorphic_markers": self.monomorphic_markers,
            "missing_rate": f"{self.missing_rate:.2f}%",
            "heterozygosity": f"{self.heterozygosity:.4f}",
            "markers_per_chromosome": self.markers_per_chromosome,
            "maf_distribution": self.maf_distribution,
        }


@dataclass
class TraitCorrelation:
    """Trait correlation analysis results."""

    trait1: str
    trait2: str
    correlation: float
    p_value: Optional[float] = None
    n_observations: int = 0
    study_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "trait1": self.trait1,
            "trait2": self.trait2,
            "correlation": round(self.correlation, 4),
            "p_value": round(self.p_value, 6) if self.p_value else None,
            "n_observations": self.n_observations,
            "study_id": self.study_id,
        }


@dataclass
class QTLRegion:
    """QTL region identified in genetic studies."""

    chromosome: str
    start_position: float
    end_position: float
    peak_position: Optional[float] = None
    trait: Optional[str] = None
    lod_score: Optional[float] = None
    pve: Optional[float] = None  # Phenotypic variance explained
    additive_effect: Optional[float] = None
    flanking_markers: List[str] = field(default_factory=list)
    candidate_genes: List[str] = field(default_factory=list)
    source_study: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chromosome": self.chromosome,
            "start_position": self.start_position,
            "end_position": self.end_position,
            "peak_position": self.peak_position,
            "trait": self.trait,
            "lod_score": self.lod_score,
            "pve": f"{self.pve:.1f}%" if self.pve else None,
            "additive_effect": self.additive_effect,
            "flanking_markers": self.flanking_markers,
            "candidate_genes": self.candidate_genes,
            "source_study": self.source_study,
        }


@dataclass
class SelectionIndex:
    """Selection index for multi-trait selection."""

    name: str
    traits: List[str] = field(default_factory=list)
    weights: Dict[str, float] = field(default_factory=dict)
    rankings: List[Dict[str, Any]] = field(default_factory=list)
    selection_intensity: float = 0.0
    expected_gain: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "traits": self.traits,
            "weights": self.weights,
            "rankings": self.rankings[:20],  # Top 20
            "selection_intensity": self.selection_intensity,
            "expected_gain": self.expected_gain,
        }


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

    def _make_key(self, *args, **kwargs) -> str:
        """Create a cache key from arguments."""
        key_data = json.dumps({"args": args, "kwargs": kwargs}, sort_keys=True, default=str)
        return hashlib.md5(key_data.encode(), usedforsecurity=False).hexdigest()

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
# Exception Classes
# =============================================================================


class T3Error(Exception):
    """Base exception for T3 client errors."""

    pass


class T3ConnectionError(T3Error):
    """Connection error to T3 server."""

    pass


class T3AuthenticationError(T3Error):
    """Authentication error with T3 server."""

    pass


class T3NotFoundError(T3Error):
    """Resource not found error."""

    pass


class T3ValidationError(T3Error):
    """Request validation error."""

    pass


class T3RateLimitError(T3Error):
    """Rate limit exceeded error."""

    pass


class T3ServerError(T3Error):
    """Server-side error."""

    def __init__(self, message: str, status_code: Optional[int] = None):
        super().__init__(message)
        self.status_code = status_code


# =============================================================================
# T3 Client
# =============================================================================


class T3Client:
    """
    T3 - The Triticeae Toolbox REST API client.

    Provides access to wheat, barley, and oat breeding data through
    the BrAPI-compliant T3 interface.

    Features:
    - Germplasm/line search and retrieval
    - Pedigree information
    - Genotype data (markers, variants, calls)
    - Phenotype observations and trials
    - Rate limiting (configurable per server)
    - Response caching
    - Automatic retries with exponential backoff

    Example usage:
        # Create client for wheat
        client = T3Client(T3Crop.WHEAT)

        # Check server info
        info = client.get_server_info()
        print(f"Connected to: {info.serverName}")

        # Search germplasm
        germplasm = client.search_germplasm(germplasmNames=["Pioneer"])
        for g in germplasm:
            print(f"  {g.germplasmDbId}: {g.germplasmName}")

        # Get pedigree
        pedigree = client.get_pedigree("germ123")

        # Get genotype calls
        calls = client.get_genotype_calls(germplasmDbId="germ123")
    """

    def __init__(
        self,
        crop: Union[T3Crop, str] = T3Crop.WHEAT,
        config: Optional[T3Config] = None,
        base_url: Optional[str] = None,
        auth_token: Optional[str] = None,
        enable_cache: bool = True,
    ):
        """
        Initialize T3 client.

        Args:
            crop: The T3 crop instance to connect to (enum or string name)
            config: Optional custom configuration (overrides crop defaults)
            base_url: Optional base URL (for custom servers)
            auth_token: Optional authentication token
            enable_cache: Whether to enable response caching
        """
        # Handle string crop names
        if isinstance(crop, str):
            try:
                crop = T3Crop(crop.lower())
            except ValueError:
                raise ValueError(f"Unknown crop: {crop}. Must be one of: wheat, barley, oat")

        self.crop = crop

        # Use provided config or get from defaults
        if config:
            self.config = config
        else:
            self.config = T3_SERVER_CONFIGS[crop]

        # Override with provided values
        if base_url:
            self.config = T3Config(
                crop=self.config.crop,
                base_url=base_url,
                name=self.config.name,
                rate_limit=self.config.rate_limit,
                cache_ttl=self.config.cache_ttl,
                timeout=self.config.timeout,
                max_retries=self.config.max_retries,
                retry_backoff=self.config.retry_backoff,
                auth_token=auth_token or self.config.auth_token,
            )
        elif auth_token:
            self.config.auth_token = auth_token

        # Set up HTTP session with retry logic
        self.session = requests.Session()
        retry_strategy = Retry(
            total=self.config.max_retries,
            backoff_factor=self.config.retry_backoff,
            status_forcelist=[500, 502, 503, 504],
            allowed_methods=["GET", "POST", "PUT", "DELETE"],
        )
        adapter = HTTPAdapter(max_retries=retry_strategy)
        self.session.mount("http://", adapter)
        self.session.mount("https://", adapter)

        # Set default headers
        self.session.headers.update(
            {
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "AgBioData-MCP-T3Client/1.0",
            }
        )

        # Add auth token if provided
        if self.config.auth_token:
            self.session.headers["Authorization"] = f"Bearer {self.config.auth_token}"

        # Rate limiter
        self.rate_limiter = RateLimiter(self.config.rate_limit)

        # Cache
        self.cache = ResponseCache(self.config.cache_ttl) if enable_cache else None

        logger.info(f"Initialized T3 client for {self.config.name} at {self.config.base_url}")

    def _make_request(
        self,
        endpoint: str,
        method: str = "GET",
        params: Optional[Dict[str, Any]] = None,
        data: Optional[Dict[str, Any]] = None,
        use_cache: bool = True,
    ) -> Dict[str, Any]:
        """
        Make an HTTP request to the T3 server.

        Args:
            endpoint: API endpoint (relative to base URL)
            method: HTTP method (GET, POST, PUT, DELETE)
            params: Query parameters
            data: Request body for POST/PUT requests
            use_cache: Whether to use caching for this request

        Returns:
            Parsed JSON response

        Raises:
            T3ConnectionError: On connection failure
            T3AuthenticationError: On authentication failure
            T3NotFoundError: When resource not found
            T3RateLimitError: When rate limited
            T3ServerError: On server error
        """
        # Normalize endpoint
        endpoint = endpoint.lstrip("/")
        url = f"{self.config.base_url}/{endpoint}"

        # Clean up params - remove None values
        if params:
            params = {k: v for k, v in params.items() if v is not None}

        # Check cache for GET requests
        cache_key = None
        if self.cache and method == "GET" and use_cache:
            cache_key = self.cache._make_key(url, params)
            cached = self.cache.get(cache_key)
            if cached is not None:
                logger.debug(f"Cache hit for {endpoint}")
                return cached

        # Respect rate limit
        self.rate_limiter.wait()

        try:
            logger.debug(f"T3 request: {method} {url}")

            if method == "GET":
                response = self.session.get(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            elif method == "POST":
                response = self.session.post(
                    url,
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )
            elif method == "PUT":
                response = self.session.put(
                    url,
                    params=params,
                    json=data,
                    timeout=self.config.timeout,
                )
            elif method == "DELETE":
                response = self.session.delete(
                    url,
                    params=params,
                    timeout=self.config.timeout,
                )
            else:
                raise ValueError(f"Unsupported HTTP method: {method}")

            # Handle specific status codes
            if response.status_code == 401:
                raise T3AuthenticationError("Authentication failed. Check your auth token.")
            elif response.status_code == 403:
                raise T3AuthenticationError("Access forbidden. Insufficient permissions.")
            elif response.status_code == 404:
                raise T3NotFoundError(f"Resource not found: {endpoint}")
            elif response.status_code == 429:
                retry_after = response.headers.get("Retry-After", "60")
                raise T3RateLimitError(f"Rate limit exceeded. Retry after {retry_after} seconds.")
            elif response.status_code == 400:
                try:
                    error_data = response.json()
                    metadata = error_data.get("metadata", {})
                    status = metadata.get("status", [])
                    error_msg = "; ".join(
                        [s.get("message", "") for s in status if s.get("messageType") == "ERROR"]
                    )
                    if not error_msg:
                        error_msg = str(response.text)
                except Exception:
                    error_msg = response.text
                raise T3ValidationError(f"Validation error: {error_msg}")

            response.raise_for_status()

            # Parse JSON response
            result = response.json()

            # Cache successful responses
            if self.cache and cache_key:
                self.cache.set(cache_key, result)

            return result

        except requests.exceptions.ConnectionError as e:
            logger.error(f"Connection error to {url}: {e}")
            raise T3ConnectionError(f"Failed to connect to {self.config.name}: {e}")
        except requests.exceptions.Timeout as e:
            logger.error(f"Timeout for {url}: {e}")
            raise T3ConnectionError(f"Request timeout for {self.config.name}: {e}")
        except requests.exceptions.HTTPError as e:
            logger.error(f"HTTP error for {url}: {e}")
            status_code = e.response.status_code if e.response else None
            raise T3ServerError(f"HTTP error: {e}", status_code=status_code)
        except json.JSONDecodeError as e:
            logger.error(f"JSON decode error for {url}: {e}")
            raise T3ServerError(f"Invalid JSON response: {e}")

    def _extract_data(self, response: Dict[str, Any]) -> List[Dict[str, Any]]:
        """
        Extract data array from BrAPI response.

        BrAPI responses have format:
        {
            "metadata": {...},
            "result": {
                "data": [...]
            }
        }
        """
        result = response.get("result", {})
        if isinstance(result, dict):
            return result.get("data", [])
        return []

    def _extract_single(self, response: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        """
        Extract single item from BrAPI response.

        For single-item endpoints, the response is:
        {
            "metadata": {...},
            "result": {...}
        }
        """
        return response.get("result")

    def _get_pagination(self, response: Dict[str, Any]) -> Dict[str, Any]:
        """Extract pagination info from BrAPI response."""
        metadata = response.get("metadata", {})
        pagination = metadata.get("pagination", {})
        return {
            "currentPage": pagination.get("currentPage", 0),
            "pageSize": pagination.get("pageSize", 1000),
            "totalCount": pagination.get("totalCount", 0),
            "totalPages": pagination.get("totalPages", 1),
        }

    def _paginate_request(
        self,
        endpoint: str,
        params: Optional[Dict[str, Any]] = None,
        page_size: int = 1000,
        max_results: Optional[int] = None,
    ) -> List[Dict[str, Any]]:
        """
        Make paginated requests to retrieve all results.

        Args:
            endpoint: API endpoint
            params: Query parameters
            page_size: Number of results per page
            max_results: Maximum total results to retrieve

        Returns:
            Combined list of all results
        """
        all_results = []
        page = 0
        params = params or {}

        while True:
            params["page"] = page
            params["pageSize"] = page_size

            response = self._make_request(endpoint, params=params)
            data = self._extract_data(response)

            if not data:
                break

            all_results.extend(data)

            # Check if we've reached max results
            if max_results and len(all_results) >= max_results:
                all_results = all_results[:max_results]
                break

            # Check pagination
            pagination = self._get_pagination(response)
            if page >= pagination.get("totalPages", 1) - 1:
                break

            page += 1

        return all_results

    # =========================================================================
    # Server Information
    # =========================================================================

    def get_server_info(self) -> ServerInfo:
        """
        Get T3 BrAPI server information.

        Returns:
            ServerInfo object with server details
        """
        response = self._make_request("serverinfo")
        result = self._extract_single(response) or {}

        return ServerInfo(
            serverName=result.get("serverName"),
            serverDescription=result.get("serverDescription"),
            organizationName=result.get("organizationName"),
            organizationURL=result.get("organizationURL"),
            contactEmail=result.get("contactEmail"),
            documentationURL=result.get("documentationURL"),
            location=result.get("location"),
            calls=result.get("calls", []),
        )

    def ping(self) -> bool:
        """
        Check if the T3 server is available.

        Returns:
            True if server is available, False otherwise
        """
        try:
            self.get_server_info()
            return True
        except T3Error:
            return False

    # =========================================================================
    # Germplasm Endpoints
    # =========================================================================

    def get_germplasm(self, germplasmDbId: str) -> Germplasm:
        """
        Get germplasm details by ID.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            Germplasm object

        Raises:
            T3NotFoundError: If germplasm not found
        """
        response = self._make_request(f"germplasm/{germplasmDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Germplasm not found: {germplasmDbId}")

        return self._parse_germplasm(result)

    def search_germplasm(
        self,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        germplasmPUIs: Optional[List[str]] = None,
        accessionNumbers: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        externalReferenceIds: Optional[List[str]] = None,
        externalReferenceSources: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Germplasm]:
        """
        Search for germplasm/breeding lines.

        Args:
            germplasmDbIds: List of germplasm database IDs
            germplasmNames: List of germplasm names to search
            germplasmPUIs: List of germplasm persistent unique identifiers
            accessionNumbers: List of accession numbers
            commonCropNames: List of common crop names
            programDbIds: List of breeding program IDs
            trialDbIds: List of trial IDs
            studyDbIds: List of study IDs
            externalReferenceIds: List of external reference IDs
            externalReferenceSources: List of external reference sources
            page: Page number (0-indexed)
            pageSize: Results per page

        Returns:
            List of Germplasm objects
        """
        # Build search request body
        search_body = {}
        if germplasmDbIds:
            search_body["germplasmDbIds"] = germplasmDbIds
        if germplasmNames:
            search_body["germplasmNames"] = germplasmNames
        if germplasmPUIs:
            search_body["germplasmPUIs"] = germplasmPUIs
        if accessionNumbers:
            search_body["accessionNumbers"] = accessionNumbers
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if externalReferenceIds:
            search_body["externalReferenceIds"] = externalReferenceIds
        if externalReferenceSources:
            search_body["externalReferenceSources"] = externalReferenceSources

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        # Use POST search endpoint
        response = self._make_request(
            "search/germplasm",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_germplasm(item) for item in data]

    def list_germplasm(
        self,
        commonCropName: Optional[str] = None,
        germplasmName: Optional[str] = None,
        studyDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Germplasm]:
        """
        List germplasm with optional filters (GET endpoint).

        Args:
            commonCropName: Filter by crop name
            germplasmName: Filter by germplasm name (partial match)
            studyDbId: Filter by study ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of Germplasm objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if commonCropName:
            params["commonCropName"] = commonCropName
        if germplasmName:
            params["germplasmName"] = germplasmName
        if studyDbId:
            params["studyDbId"] = studyDbId

        response = self._make_request("germplasm", params=params)
        data = self._extract_data(response)
        return [self._parse_germplasm(item) for item in data]

    def _parse_germplasm(self, data: Dict[str, Any]) -> Germplasm:
        """Parse germplasm data into Germplasm object."""
        return Germplasm(
            germplasmDbId=data.get("germplasmDbId", ""),
            germplasmName=data.get("germplasmName"),
            accessionNumber=data.get("accessionNumber"),
            germplasmPUI=data.get("germplasmPUI"),
            pedigree=data.get("pedigree"),
            seedSource=data.get("seedSource"),
            seedSourceDescription=data.get("seedSourceDescription"),
            genus=data.get("genus"),
            species=data.get("species"),
            subtaxa=data.get("subtaxa"),
            commonCropName=data.get("commonCropName"),
            instituteCode=data.get("instituteCode"),
            instituteName=data.get("instituteName"),
            biologicalStatusOfAccessionCode=data.get("biologicalStatusOfAccessionCode"),
            countryOfOriginCode=data.get("countryOfOriginCode"),
            defaultDisplayName=data.get("defaultDisplayName"),
            documentationURL=data.get("documentationURL"),
            breedingMethodDbId=data.get("breedingMethodDbId"),
            synonyms=data.get("synonyms", []),
            taxonIds=data.get("taxonIds", []),
            donors=data.get("donors", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Pedigree Endpoints
    # =========================================================================

    def get_pedigree(self, germplasmDbId: str) -> Pedigree:
        """
        Get pedigree information for a germplasm.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            Pedigree object with parent information

        Raises:
            T3NotFoundError: If germplasm not found
        """
        response = self._make_request(f"germplasm/{germplasmDbId}/pedigree")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Pedigree not found for germplasm: {germplasmDbId}")

        return self._parse_pedigree(result)

    def get_progeny(self, germplasmDbId: str) -> List[Dict[str, Any]]:
        """
        Get progeny information for a germplasm.

        Args:
            germplasmDbId: Germplasm database ID

        Returns:
            List of progeny information
        """
        response = self._make_request(f"germplasm/{germplasmDbId}/progeny")
        result = self._extract_single(response) or {}
        return result.get("progeny", [])

    def search_pedigree(
        self,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        accessionNumbers: Optional[List[str]] = None,
        includeParents: bool = True,
        includeSiblings: bool = False,
        includeProgeny: bool = False,
        pedigreeDepth: int = 1,
        progenyDepth: int = 1,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Pedigree]:
        """
        Search pedigree information.

        Args:
            germplasmDbIds: List of germplasm IDs
            germplasmNames: List of germplasm names
            accessionNumbers: List of accession numbers
            includeParents: Include parent information
            includeSiblings: Include sibling information
            includeProgeny: Include progeny information
            pedigreeDepth: Depth of parent ancestry to retrieve
            progenyDepth: Depth of progeny to retrieve
            page: Page number
            pageSize: Results per page

        Returns:
            List of Pedigree objects
        """
        search_body = {}
        if germplasmDbIds:
            search_body["germplasmDbIds"] = germplasmDbIds
        if germplasmNames:
            search_body["germplasmNames"] = germplasmNames
        if accessionNumbers:
            search_body["accessionNumbers"] = accessionNumbers

        search_body["includeParents"] = includeParents
        search_body["includeSiblings"] = includeSiblings
        search_body["includeProgeny"] = includeProgeny
        search_body["pedigreeDepth"] = pedigreeDepth
        search_body["progenyDepth"] = progenyDepth
        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/pedigree",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_pedigree(item) for item in data]
        except T3NotFoundError:
            return []

    def _parse_pedigree(self, data: Dict[str, Any]) -> Pedigree:
        """Parse pedigree data into Pedigree object."""
        # Extract parent information
        parents = data.get("parents", [])
        parent1 = parents[0] if len(parents) > 0 else {}
        parent2 = parents[1] if len(parents) > 1 else {}

        return Pedigree(
            germplasmDbId=data.get("germplasmDbId", ""),
            germplasmName=data.get("germplasmName"),
            pedigree=data.get("pedigree"),
            crossingPlan=data.get("crossingPlan"),
            crossingYear=data.get("crossingYear"),
            familyCode=data.get("familyCode"),
            parent1DbId=parent1.get("germplasmDbId") or data.get("parent1DbId"),
            parent1Name=parent1.get("germplasmName") or data.get("parent1Name"),
            parent1Type=parent1.get("parentType") or data.get("parent1Type"),
            parent2DbId=parent2.get("germplasmDbId") or data.get("parent2DbId"),
            parent2Name=parent2.get("germplasmName") or data.get("parent2Name"),
            parent2Type=parent2.get("parentType") or data.get("parent2Type"),
            siblings=data.get("siblings", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Marker Endpoints
    # =========================================================================

    def search_markers(
        self,
        markerDbIds: Optional[List[str]] = None,
        markerNames: Optional[List[str]] = None,
        types: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Marker]:
        """
        Search for genetic markers.

        Note: T3 primarily uses variants endpoint for SNP data.
        This endpoint provides access to legacy marker data.

        Args:
            markerDbIds: List of marker IDs
            markerNames: List of marker names
            types: List of marker types (SNP, SSR, etc.)
            page: Page number
            pageSize: Results per page

        Returns:
            List of Marker objects
        """
        search_body = {}
        if markerDbIds:
            search_body["markerDbIds"] = markerDbIds
        if markerNames:
            search_body["markerNames"] = markerNames
        if types:
            search_body["types"] = types

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/markers",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_marker(item) for item in data]
        except T3NotFoundError:
            logger.warning("Markers endpoint not available, try using variants endpoint")
            return []

    def list_markers(
        self,
        markerDbId: Optional[str] = None,
        markerName: Optional[str] = None,
        type: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Marker]:
        """
        List markers with optional filters (GET endpoint).

        Args:
            markerDbId: Filter by marker ID
            markerName: Filter by marker name
            type: Filter by marker type
            page: Page number
            pageSize: Results per page

        Returns:
            List of Marker objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if markerDbId:
            params["markerDbId"] = markerDbId
        if markerName:
            params["markerName"] = markerName
        if type:
            params["type"] = type

        try:
            response = self._make_request("markers", params=params)
            data = self._extract_data(response)
            return [self._parse_marker(item) for item in data]
        except T3NotFoundError:
            logger.warning("Markers endpoint not available")
            return []

    def _parse_marker(self, data: Dict[str, Any]) -> Marker:
        """Parse marker data into Marker object."""
        return Marker(
            markerDbId=data.get("markerDbId", ""),
            markerName=data.get("markerName"),
            synonyms=data.get("synonyms", []),
            markerType=data.get("type") or data.get("markerType"),
            chromosome=data.get("chromosome") or data.get("referenceName"),
            position=data.get("position"),
            physicalPosition=data.get("physicalPosition") or data.get("start"),
            referenceAllele=data.get("referenceAllele") or data.get("referenceBases"),
            alternateAlleles=data.get("alternateAlleles") or data.get("alternateBases", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Variant/Genotype Endpoints
    # =========================================================================

    def get_variant(self, variantDbId: str) -> Variant:
        """
        Get variant details by ID.

        Args:
            variantDbId: Variant database ID

        Returns:
            Variant object

        Raises:
            T3NotFoundError: If variant not found
        """
        response = self._make_request(f"variants/{variantDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Variant not found: {variantDbId}")

        return self._parse_variant(result)

    def search_variants(
        self,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        referenceDbIds: Optional[List[str]] = None,
        referenceNames: Optional[List[str]] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Variant]:
        """
        Search for variants (SNPs, indels, etc.).

        Args:
            variantDbIds: List of variant IDs
            variantSetDbIds: List of variant set IDs
            referenceDbIds: List of reference IDs
            referenceNames: List of reference names (chromosomes)
            start: Start position
            end: End position
            page: Page number
            pageSize: Results per page

        Returns:
            List of Variant objects
        """
        search_body = {}
        if variantDbIds:
            search_body["variantDbIds"] = variantDbIds
        if variantSetDbIds:
            search_body["variantSetDbIds"] = variantSetDbIds
        if referenceDbIds:
            search_body["referenceDbIds"] = referenceDbIds
        if referenceNames:
            search_body["referenceNames"] = referenceNames
        if start is not None:
            search_body["start"] = start
        if end is not None:
            search_body["end"] = end

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/variants",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_variant(item) for item in data]

    def list_variants(
        self,
        variantSetDbId: Optional[str] = None,
        referenceDbId: Optional[str] = None,
        referenceName: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Variant]:
        """
        List variants with optional filters.

        Args:
            variantSetDbId: Filter by variant set ID
            referenceDbId: Filter by reference ID
            referenceName: Filter by reference name (chromosome)
            start: Start position
            end: End position
            page: Page number
            pageSize: Results per page

        Returns:
            List of Variant objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId
        if referenceDbId:
            params["referenceDbId"] = referenceDbId
        if referenceName:
            params["referenceName"] = referenceName
        if start is not None:
            params["start"] = start
        if end is not None:
            params["end"] = end

        response = self._make_request("variants", params=params)
        data = self._extract_data(response)
        return [self._parse_variant(item) for item in data]

    def _parse_variant(self, data: Dict[str, Any]) -> Variant:
        """Parse variant data into Variant object."""
        return Variant(
            variantDbId=data.get("variantDbId", ""),
            variantNames=data.get("variantNames", []),
            variantType=data.get("variantType"),
            variantSetDbId=data.get("variantSetDbId", []),
            referenceName=data.get("referenceName"),
            referenceDbId=data.get("referenceDbId"),
            referenceBases=data.get("referenceBases"),
            alternateBases=data.get("alternateBases", []),
            start=data.get("start"),
            end=data.get("end"),
            created=data.get("created"),
            updated=data.get("updated"),
            filtersApplied=data.get("filtersApplied"),
            filtersFailed=data.get("filtersFailed", []),
            filtersPassed=data.get("filtersPassed"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Variant Set Endpoints
    # =========================================================================

    def get_variant_set(self, variantSetDbId: str) -> VariantSet:
        """
        Get variant set (genotyping dataset) details.

        Args:
            variantSetDbId: Variant set database ID

        Returns:
            VariantSet object

        Raises:
            T3NotFoundError: If variant set not found
        """
        response = self._make_request(f"variantsets/{variantSetDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Variant set not found: {variantSetDbId}")

        return self._parse_variant_set(result)

    def list_variant_sets(
        self,
        studyDbId: Optional[str] = None,
        variantSetDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[VariantSet]:
        """
        List variant sets (genotyping datasets).

        Args:
            studyDbId: Filter by study ID
            variantSetDbId: Filter by variant set ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of VariantSet objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if studyDbId:
            params["studyDbId"] = studyDbId
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId

        response = self._make_request("variantsets", params=params)
        data = self._extract_data(response)
        return [self._parse_variant_set(item) for item in data]

    def _parse_variant_set(self, data: Dict[str, Any]) -> VariantSet:
        """Parse variant set data into VariantSet object."""
        return VariantSet(
            variantSetDbId=data.get("variantSetDbId", ""),
            variantSetName=data.get("variantSetName"),
            studyDbId=data.get("studyDbId"),
            variantCount=data.get("variantCount"),
            callSetCount=data.get("callSetCount"),
            referenceSetDbId=data.get("referenceSetDbId"),
            analysis=data.get("analysis", []),
            availableFormats=data.get("availableFormats", []),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Call Set Endpoints
    # =========================================================================

    def get_call_set(self, callSetDbId: str) -> CallSet:
        """
        Get call set (sample) details.

        Args:
            callSetDbId: Call set database ID

        Returns:
            CallSet object

        Raises:
            T3NotFoundError: If call set not found
        """
        response = self._make_request(f"callsets/{callSetDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Call set not found: {callSetDbId}")

        return self._parse_call_set(result)

    def list_call_sets(
        self,
        germplasmDbId: Optional[str] = None,
        variantSetDbId: Optional[str] = None,
        callSetDbId: Optional[str] = None,
        callSetName: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[CallSet]:
        """
        List call sets (samples with genotype data).

        Args:
            germplasmDbId: Filter by germplasm ID
            variantSetDbId: Filter by variant set ID
            callSetDbId: Filter by call set ID
            callSetName: Filter by call set name
            page: Page number
            pageSize: Results per page

        Returns:
            List of CallSet objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if germplasmDbId:
            params["germplasmDbId"] = germplasmDbId
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId
        if callSetDbId:
            params["callSetDbId"] = callSetDbId
        if callSetName:
            params["callSetName"] = callSetName

        response = self._make_request("callsets", params=params)
        data = self._extract_data(response)
        return [self._parse_call_set(item) for item in data]

    def _parse_call_set(self, data: Dict[str, Any]) -> CallSet:
        """Parse call set data into CallSet object."""
        return CallSet(
            callSetDbId=data.get("callSetDbId", ""),
            callSetName=data.get("callSetName"),
            sampleDbId=data.get("sampleDbId"),
            germplasmDbId=data.get("germplasmDbId"),
            variantSetDbIds=data.get("variantSetDbIds", []),
            created=data.get("created"),
            updated=data.get("updated"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Genotype Calls Endpoints
    # =========================================================================

    def get_genotype_calls(
        self,
        callSetDbId: Optional[str] = None,
        variantDbId: Optional[str] = None,
        variantSetDbId: Optional[str] = None,
        germplasmDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[GenotypeCall]:
        """
        Get genotype calls (allele calls for samples at variants).

        Args:
            callSetDbId: Filter by call set ID
            variantDbId: Filter by variant ID
            variantSetDbId: Filter by variant set ID
            germplasmDbId: Filter by germplasm ID (convenience filter)
            page: Page number
            pageSize: Results per page

        Returns:
            List of GenotypeCall objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if callSetDbId:
            params["callSetDbId"] = callSetDbId
        if variantDbId:
            params["variantDbId"] = variantDbId
        if variantSetDbId:
            params["variantSetDbId"] = variantSetDbId

        # If germplasmDbId provided, first get call sets for this germplasm
        if germplasmDbId and not callSetDbId:
            call_sets = self.list_call_sets(germplasmDbId=germplasmDbId)
            if call_sets:
                params["callSetDbId"] = call_sets[0].callSetDbId

        try:
            response = self._make_request("calls", params=params)
            data = self._extract_data(response)
            return [self._parse_genotype_call(item) for item in data]
        except T3NotFoundError:
            return []

    def search_genotype_calls(
        self,
        callSetDbIds: Optional[List[str]] = None,
        variantDbIds: Optional[List[str]] = None,
        variantSetDbIds: Optional[List[str]] = None,
        expandHomozygotes: Optional[bool] = None,
        sepPhased: Optional[str] = None,
        sepUnphased: Optional[str] = None,
        unknownString: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[GenotypeCall]:
        """
        Search genotype calls with comprehensive filters.

        Args:
            callSetDbIds: List of call set IDs
            variantDbIds: List of variant IDs
            variantSetDbIds: List of variant set IDs
            expandHomozygotes: Expand homozygotes (e.g., "A" -> "A/A")
            sepPhased: Separator for phased genotypes (default: "|")
            sepUnphased: Separator for unphased genotypes (default: "/")
            unknownString: String for unknown calls (default: ".")
            page: Page number
            pageSize: Results per page

        Returns:
            List of GenotypeCall objects
        """
        search_body = {}
        if callSetDbIds:
            search_body["callSetDbIds"] = callSetDbIds
        if variantDbIds:
            search_body["variantDbIds"] = variantDbIds
        if variantSetDbIds:
            search_body["variantSetDbIds"] = variantSetDbIds
        if expandHomozygotes is not None:
            search_body["expandHomozygotes"] = expandHomozygotes
        if sepPhased:
            search_body["sepPhased"] = sepPhased
        if sepUnphased:
            search_body["sepUnphased"] = sepUnphased
        if unknownString:
            search_body["unknownString"] = unknownString

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        try:
            response = self._make_request(
                "search/calls",
                method="POST",
                data=search_body,
                use_cache=False,
            )
            data = self._extract_data(response)
            return [self._parse_genotype_call(item) for item in data]
        except T3NotFoundError:
            return []

    def _parse_genotype_call(self, data: Dict[str, Any]) -> GenotypeCall:
        """Parse genotype call data into GenotypeCall object."""
        return GenotypeCall(
            callSetDbId=data.get("callSetDbId", ""),
            callSetName=data.get("callSetName"),
            variantDbId=data.get("variantDbId"),
            variantName=data.get("variantName"),
            variantSetDbId=data.get("variantSetDbId"),
            genotype=data.get("genotype"),
            genotypeValue=data.get("genotypeValue"),
            genotypeMetadata=data.get("genotypeMetadata", []),
            phaseSet=data.get("phaseSet"),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Study Endpoints
    # =========================================================================

    def get_study(self, studyDbId: str) -> Study:
        """
        Get study/trial details by ID.

        Args:
            studyDbId: Study database ID

        Returns:
            Study object

        Raises:
            T3NotFoundError: If study not found
        """
        response = self._make_request(f"studies/{studyDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Study not found: {studyDbId}")

        return self._parse_study(result)

    def search_studies(
        self,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        studyTypes: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        programNames: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        trialNames: Optional[List[str]] = None,
        locationDbIds: Optional[List[str]] = None,
        locationNames: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        active: Optional[bool] = None,
        sortBy: Optional[str] = None,
        sortOrder: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        Search for studies/trials.

        Args:
            studyDbIds: List of study database IDs
            studyNames: List of study names
            studyTypes: List of study types
            commonCropNames: List of crop names
            programDbIds: List of program IDs
            programNames: List of program names
            trialDbIds: List of trial IDs
            trialNames: List of trial names
            locationDbIds: List of location IDs
            locationNames: List of location names
            seasonDbIds: List of season IDs
            active: Filter by active status
            sortBy: Field to sort by
            sortOrder: Sort order (asc/desc)
            page: Page number
            pageSize: Results per page

        Returns:
            List of Study objects
        """
        search_body = {}
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if studyNames:
            search_body["studyNames"] = studyNames
        if studyTypes:
            search_body["studyTypes"] = studyTypes
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if programNames:
            search_body["programNames"] = programNames
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if trialNames:
            search_body["trialNames"] = trialNames
        if locationDbIds:
            search_body["locationDbIds"] = locationDbIds
        if locationNames:
            search_body["locationNames"] = locationNames
        if seasonDbIds:
            search_body["seasonDbIds"] = seasonDbIds
        if active is not None:
            search_body["active"] = active
        if sortBy:
            search_body["sortBy"] = sortBy
        if sortOrder:
            search_body["sortOrder"] = sortOrder

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/studies",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_study(item) for item in data]

    def list_studies(
        self,
        commonCropName: Optional[str] = None,
        studyType: Optional[str] = None,
        programDbId: Optional[str] = None,
        locationDbId: Optional[str] = None,
        seasonDbId: Optional[str] = None,
        trialDbId: Optional[str] = None,
        active: Optional[bool] = None,
        sortBy: Optional[str] = None,
        sortOrder: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Study]:
        """
        List studies with optional filters (GET endpoint).

        Args:
            commonCropName: Filter by crop name
            studyType: Filter by study type
            programDbId: Filter by program ID
            locationDbId: Filter by location ID
            seasonDbId: Filter by season ID
            trialDbId: Filter by trial ID
            active: Filter by active status
            sortBy: Field to sort by
            sortOrder: Sort order
            page: Page number
            pageSize: Results per page

        Returns:
            List of Study objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if commonCropName:
            params["commonCropName"] = commonCropName
        if studyType:
            params["studyType"] = studyType
        if programDbId:
            params["programDbId"] = programDbId
        if locationDbId:
            params["locationDbId"] = locationDbId
        if seasonDbId:
            params["seasonDbId"] = seasonDbId
        if trialDbId:
            params["trialDbId"] = trialDbId
        if active is not None:
            params["active"] = str(active).lower()
        if sortBy:
            params["sortBy"] = sortBy
        if sortOrder:
            params["sortOrder"] = sortOrder

        response = self._make_request("studies", params=params)
        data = self._extract_data(response)
        return [self._parse_study(item) for item in data]

    def _parse_study(self, data: Dict[str, Any]) -> Study:
        """Parse study data into Study object."""
        return Study(
            studyDbId=data.get("studyDbId", ""),
            studyName=data.get("studyName"),
            studyCode=data.get("studyCode"),
            studyDescription=data.get("studyDescription"),
            studyType=data.get("studyType"),
            startDate=data.get("startDate"),
            endDate=data.get("endDate"),
            active=data.get("active"),
            trialDbId=data.get("trialDbId"),
            trialName=data.get("trialName"),
            programDbId=data.get("programDbId"),
            programName=data.get("programName"),
            locationDbId=data.get("locationDbId"),
            locationName=data.get("locationName"),
            commonCropName=data.get("commonCropName"),
            seasons=data.get("seasons", []),
            contacts=data.get("contacts", []),
            dataLinks=data.get("dataLinks", []),
            environmentParameters=data.get("environmentParameters", []),
            experimentalDesign=data.get("experimentalDesign"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Observation/Phenotype Endpoints
    # =========================================================================

    def get_observations(
        self,
        observationDbIds: Optional[List[str]] = None,
        observationUnitDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        observationVariableDbIds: Optional[List[str]] = None,
        observationTimeStampRangeStart: Optional[str] = None,
        observationTimeStampRangeEnd: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Observation]:
        """
        Get phenotype observations with optional filters.

        Args:
            observationDbIds: List of observation IDs
            observationUnitDbIds: List of observation unit IDs
            germplasmDbIds: List of germplasm IDs
            studyDbIds: List of study IDs
            observationVariableDbIds: List of observation variable IDs
            observationTimeStampRangeStart: Start of time range (ISO 8601)
            observationTimeStampRangeEnd: End of time range (ISO 8601)
            page: Page number
            pageSize: Results per page

        Returns:
            List of Observation objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if observationDbIds:
            params["observationDbId"] = observationDbIds
        if observationUnitDbIds:
            params["observationUnitDbId"] = observationUnitDbIds
        if germplasmDbIds:
            params["germplasmDbId"] = germplasmDbIds
        if studyDbIds:
            params["studyDbId"] = studyDbIds
        if observationVariableDbIds:
            params["observationVariableDbId"] = observationVariableDbIds
        if observationTimeStampRangeStart:
            params["observationTimeStampRangeStart"] = observationTimeStampRangeStart
        if observationTimeStampRangeEnd:
            params["observationTimeStampRangeEnd"] = observationTimeStampRangeEnd

        response = self._make_request("observations", params=params)
        data = self._extract_data(response)
        return [self._parse_observation(item) for item in data]

    def search_observations(
        self,
        observationDbIds: Optional[List[str]] = None,
        observationUnitDbIds: Optional[List[str]] = None,
        germplasmDbIds: Optional[List[str]] = None,
        germplasmNames: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        studyNames: Optional[List[str]] = None,
        locationDbIds: Optional[List[str]] = None,
        trialDbIds: Optional[List[str]] = None,
        programDbIds: Optional[List[str]] = None,
        seasonDbIds: Optional[List[str]] = None,
        observationVariableDbIds: Optional[List[str]] = None,
        observationVariableNames: Optional[List[str]] = None,
        observationLevelRelationships: Optional[List[Dict[str, str]]] = None,
        observationLevels: Optional[List[Dict[str, str]]] = None,
        observationTimeStampRangeStart: Optional[str] = None,
        observationTimeStampRangeEnd: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[Observation]:
        """
        Search phenotype observations with comprehensive filters.

        Args:
            observationDbIds: List of observation IDs
            observationUnitDbIds: List of observation unit IDs
            germplasmDbIds: List of germplasm IDs
            germplasmNames: List of germplasm names
            studyDbIds: List of study IDs
            studyNames: List of study names
            locationDbIds: List of location IDs
            trialDbIds: List of trial IDs
            programDbIds: List of program IDs
            seasonDbIds: List of season IDs
            observationVariableDbIds: List of variable IDs
            observationVariableNames: List of variable names
            observationLevelRelationships: List of level relationships
            observationLevels: List of observation levels
            observationTimeStampRangeStart: Start of time range
            observationTimeStampRangeEnd: End of time range
            page: Page number
            pageSize: Results per page

        Returns:
            List of Observation objects
        """
        search_body = {}
        if observationDbIds:
            search_body["observationDbIds"] = observationDbIds
        if observationUnitDbIds:
            search_body["observationUnitDbIds"] = observationUnitDbIds
        if germplasmDbIds:
            search_body["germplasmDbIds"] = germplasmDbIds
        if germplasmNames:
            search_body["germplasmNames"] = germplasmNames
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds
        if studyNames:
            search_body["studyNames"] = studyNames
        if locationDbIds:
            search_body["locationDbIds"] = locationDbIds
        if trialDbIds:
            search_body["trialDbIds"] = trialDbIds
        if programDbIds:
            search_body["programDbIds"] = programDbIds
        if seasonDbIds:
            search_body["seasonDbIds"] = seasonDbIds
        if observationVariableDbIds:
            search_body["observationVariableDbIds"] = observationVariableDbIds
        if observationVariableNames:
            search_body["observationVariableNames"] = observationVariableNames
        if observationLevelRelationships:
            search_body["observationLevelRelationships"] = observationLevelRelationships
        if observationLevels:
            search_body["observationLevels"] = observationLevels
        if observationTimeStampRangeStart:
            search_body["observationTimeStampRangeStart"] = observationTimeStampRangeStart
        if observationTimeStampRangeEnd:
            search_body["observationTimeStampRangeEnd"] = observationTimeStampRangeEnd

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/observations",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_observation(item) for item in data]

    def _parse_observation(self, data: Dict[str, Any]) -> Observation:
        """Parse observation data into Observation object."""
        return Observation(
            observationDbId=data.get("observationDbId", ""),
            observationUnitDbId=data.get("observationUnitDbId"),
            observationUnitName=data.get("observationUnitName"),
            germplasmDbId=data.get("germplasmDbId"),
            germplasmName=data.get("germplasmName"),
            studyDbId=data.get("studyDbId"),
            observationVariableDbId=data.get("observationVariableDbId"),
            observationVariableName=data.get("observationVariableName"),
            value=data.get("value"),
            observationTimeStamp=data.get("observationTimeStamp"),
            collector=data.get("collector"),
            season=data.get("season"),
            geoCoordinates=data.get("geoCoordinates"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Observation Variable (Trait) Endpoints
    # =========================================================================

    def get_observation_variable(self, observationVariableDbId: str) -> ObservationVariable:
        """
        Get observation variable (trait) details by ID.

        Args:
            observationVariableDbId: Observation variable database ID

        Returns:
            ObservationVariable object

        Raises:
            T3NotFoundError: If variable not found
        """
        response = self._make_request(f"variables/{observationVariableDbId}")
        result = self._extract_single(response)

        if not result:
            raise T3NotFoundError(f"Observation variable not found: {observationVariableDbId}")

        return self._parse_observation_variable(result)

    def list_observation_variables(
        self,
        observationVariableDbId: Optional[str] = None,
        observationVariableName: Optional[str] = None,
        traitClass: Optional[str] = None,
        studyDbId: Optional[str] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[ObservationVariable]:
        """
        List observation variables (traits) with optional filters.

        Args:
            observationVariableDbId: Filter by variable ID
            observationVariableName: Filter by variable name
            traitClass: Filter by trait class
            studyDbId: Filter by study ID
            page: Page number
            pageSize: Results per page

        Returns:
            List of ObservationVariable objects
        """
        params = {
            "page": page,
            "pageSize": pageSize,
        }
        if observationVariableDbId:
            params["observationVariableDbId"] = observationVariableDbId
        if observationVariableName:
            params["observationVariableName"] = observationVariableName
        if traitClass:
            params["traitClass"] = traitClass
        if studyDbId:
            params["studyDbId"] = studyDbId

        response = self._make_request("variables", params=params)
        data = self._extract_data(response)
        return [self._parse_observation_variable(item) for item in data]

    def search_observation_variables(
        self,
        observationVariableDbIds: Optional[List[str]] = None,
        observationVariableNames: Optional[List[str]] = None,
        traitClasses: Optional[List[str]] = None,
        methodDbIds: Optional[List[str]] = None,
        scaleDbIds: Optional[List[str]] = None,
        ontologyDbIds: Optional[List[str]] = None,
        commonCropNames: Optional[List[str]] = None,
        studyDbIds: Optional[List[str]] = None,
        page: int = 0,
        pageSize: int = 1000,
    ) -> List[ObservationVariable]:
        """
        Search observation variables with comprehensive filters.

        Args:
            observationVariableDbIds: List of variable IDs
            observationVariableNames: List of variable names
            traitClasses: List of trait classes
            methodDbIds: List of method IDs
            scaleDbIds: List of scale IDs
            ontologyDbIds: List of ontology IDs
            commonCropNames: List of crop names
            studyDbIds: List of study IDs
            page: Page number
            pageSize: Results per page

        Returns:
            List of ObservationVariable objects
        """
        search_body = {}
        if observationVariableDbIds:
            search_body["observationVariableDbIds"] = observationVariableDbIds
        if observationVariableNames:
            search_body["observationVariableNames"] = observationVariableNames
        if traitClasses:
            search_body["traitClasses"] = traitClasses
        if methodDbIds:
            search_body["methodDbIds"] = methodDbIds
        if scaleDbIds:
            search_body["scaleDbIds"] = scaleDbIds
        if ontologyDbIds:
            search_body["ontologyDbIds"] = ontologyDbIds
        if commonCropNames:
            search_body["commonCropNames"] = commonCropNames
        if studyDbIds:
            search_body["studyDbIds"] = studyDbIds

        search_body["page"] = page
        search_body["pageSize"] = pageSize

        response = self._make_request(
            "search/variables",
            method="POST",
            data=search_body,
            use_cache=False,
        )

        data = self._extract_data(response)
        return [self._parse_observation_variable(item) for item in data]

    def _parse_observation_variable(self, data: Dict[str, Any]) -> ObservationVariable:
        """Parse observation variable data into ObservationVariable object."""
        return ObservationVariable(
            observationVariableDbId=data.get("observationVariableDbId", ""),
            observationVariableName=data.get("observationVariableName"),
            observationVariablePUI=data.get("observationVariablePUI"),
            synonyms=data.get("synonyms", []),
            trait=data.get("trait"),
            method=data.get("method"),
            scale=data.get("scale"),
            ontologyReference=data.get("ontologyReference"),
            commonCropName=data.get("commonCropName"),
            language=data.get("language"),
            defaultValue=data.get("defaultValue"),
            documentationURL=data.get("documentationURL"),
            externalReferences=data.get("externalReferences", []),
            additionalInfo=data.get("additionalInfo", {}),
        )

    # =========================================================================
    # Batch Operations
    # =========================================================================

    def batch_get_germplasm(
        self,
        germplasm_ids: List[str],
        include_pedigree: bool = False,
        include_phenotypes: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple germplasm entries with optional related data.

        Args:
            germplasm_ids: List of germplasm database IDs
            include_pedigree: Include pedigree information
            include_phenotypes: Include phenotype observations

        Returns:
            BatchResult with successful Germplasm objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(germplasm_ids))

        for germ_id in germplasm_ids:
            try:
                germplasm = self.get_germplasm(germ_id)

                if include_pedigree or include_phenotypes:
                    profile = GermplasmProfile(germplasm=germplasm)

                    if include_pedigree:
                        try:
                            profile.pedigree = self.get_pedigree(germ_id)
                        except T3NotFoundError:
                            pass

                    if include_phenotypes:
                        try:
                            observations = self.get_observations(germplasmDbIds=[germ_id])
                            for obs in observations:
                                trait_name = (
                                    obs.observationVariableName or obs.observationVariableDbId
                                )
                                if trait_name not in profile.phenotypes:
                                    profile.phenotypes[trait_name] = []
                                profile.phenotypes[trait_name].append(obs)
                        except T3Error:
                            pass

                    result.add_success(profile)
                else:
                    result.add_success(germplasm)

            except T3NotFoundError as e:
                result.add_failure(germ_id, f"Not found: {e}")
            except T3Error as e:
                result.add_failure(germ_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_get_studies(
        self,
        study_ids: List[str],
        include_observations: bool = False,
        include_germplasm: bool = False,
    ) -> BatchResult:
        """
        Retrieve multiple studies with optional related data.

        Args:
            study_ids: List of study database IDs
            include_observations: Include phenotype observations
            include_germplasm: Include germplasm list

        Returns:
            BatchResult with successful Study objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(study_ids))

        for study_id in study_ids:
            try:
                study = self.get_study(study_id)

                if include_observations or include_germplasm:
                    analysis = StudyAnalysis(study=study)

                    if include_observations:
                        try:
                            observations = self.get_observations(studyDbIds=[study_id])
                            analysis.observation_count = len(observations)

                            # Count unique traits and germplasm
                            traits = set()
                            germplasm_set = set()
                            for obs in observations:
                                if obs.observationVariableName:
                                    traits.add(obs.observationVariableName)
                                if obs.germplasmDbId:
                                    germplasm_set.add(obs.germplasmDbId)

                            analysis.traits_measured = list(traits)
                            analysis.trait_count = len(traits)
                            analysis.germplasm_count = len(germplasm_set)
                        except T3Error:
                            pass

                    result.add_success(analysis)
                else:
                    result.add_success(study)

            except T3NotFoundError as e:
                result.add_failure(study_id, f"Not found: {e}")
            except T3Error as e:
                result.add_failure(study_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_get_markers(
        self,
        marker_ids: List[str],
    ) -> BatchResult:
        """
        Retrieve multiple markers by ID.

        Args:
            marker_ids: List of marker database IDs

        Returns:
            BatchResult with successful Marker objects and errors
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(marker_ids))

        for marker_id in marker_ids:
            try:
                marker = self.get_marker(marker_id)
                result.add_success(marker)
            except T3NotFoundError as e:
                result.add_failure(marker_id, f"Not found: {e}")
            except T3Error as e:
                result.add_failure(marker_id, str(e))

        result.processing_time = time.time() - start_time
        return result

    def batch_search_germplasm_by_names(
        self,
        names: List[str],
    ) -> BatchResult:
        """
        Search for multiple germplasm entries by name.

        Args:
            names: List of germplasm names to search

        Returns:
            BatchResult with matched Germplasm objects
        """
        start_time = time.time()
        result = BatchResult(total_requested=len(names))

        for name in names:
            try:
                matches = self.search_germplasm(germplasmNames=[name])
                if matches:
                    for match in matches:
                        result.add_success(match)
                else:
                    result.add_failure(name, "No matches found")
            except T3Error as e:
                result.add_failure(name, str(e))

        result.processing_time = time.time() - start_time
        return result

    # =========================================================================
    # Export Methods
    # =========================================================================

    def export_germplasm_to_tsv(
        self,
        germplasm_list: List[Germplasm],
        include_header: bool = True,
    ) -> str:
        """
        Export germplasm data to TSV format.

        Args:
            germplasm_list: List of Germplasm objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "germplasmDbId",
                "germplasmName",
                "accessionNumber",
                "pedigree",
                "genus",
                "species",
                "subtaxa",
                "commonCropName",
                "instituteCode",
                "instituteName",
                "biologicalStatusOfAccessionCode",
                "countryOfOriginCode",
                "synonyms",
            ]
            lines.append("\t".join(headers))

        for g in germplasm_list:
            row = [
                g.germplasmDbId,
                g.germplasmName or "",
                g.accessionNumber or "",
                g.pedigree or "",
                g.genus or "",
                g.species or "",
                g.subtaxa or "",
                g.commonCropName or "",
                g.instituteCode or "",
                g.instituteName or "",
                g.biologicalStatusOfAccessionCode or "",
                g.countryOfOriginCode or "",
                ";".join(g.synonyms) if g.synonyms else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_observations_to_tsv(
        self,
        observations: List[Observation],
        include_header: bool = True,
    ) -> str:
        """
        Export phenotype observations to TSV format.

        Args:
            observations: List of Observation objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "observationDbId",
                "germplasmDbId",
                "germplasmName",
                "studyDbId",
                "observationUnitDbId",
                "observationUnitName",
                "observationVariableDbId",
                "observationVariableName",
                "value",
                "observationTimeStamp",
                "collector",
            ]
            lines.append("\t".join(headers))

        for obs in observations:
            row = [
                obs.observationDbId,
                obs.germplasmDbId or "",
                obs.germplasmName or "",
                obs.studyDbId or "",
                obs.observationUnitDbId or "",
                obs.observationUnitName or "",
                obs.observationVariableDbId or "",
                obs.observationVariableName or "",
                obs.value or "",
                obs.observationTimeStamp or "",
                obs.collector or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_to_phenotype_matrix(
        self,
        observations: List[Observation],
    ) -> str:
        """
        Export observations as a phenotype matrix (germplasm x traits).

        Args:
            observations: List of Observation objects

        Returns:
            TSV formatted matrix with germplasm as rows, traits as columns
        """
        # Organize by germplasm and trait
        matrix: Dict[str, Dict[str, str]] = defaultdict(dict)
        germplasm_names: Dict[str, str] = {}
        traits: Set[str] = set()

        for obs in observations:
            germ_id = obs.germplasmDbId or "unknown"
            trait = obs.observationVariableName or obs.observationVariableDbId or "unknown"

            if obs.germplasmName:
                germplasm_names[germ_id] = obs.germplasmName

            traits.add(trait)

            # Store value (if multiple observations, use the last one)
            if obs.value:
                matrix[germ_id][trait] = obs.value

        # Sort traits alphabetically
        sorted_traits = sorted(traits)

        # Build output
        lines = []

        # Header row
        header = ["germplasmDbId", "germplasmName"] + sorted_traits
        lines.append("\t".join(header))

        # Data rows
        for germ_id in sorted(matrix.keys()):
            row = [
                germ_id,
                germplasm_names.get(germ_id, ""),
            ]
            for trait in sorted_traits:
                row.append(matrix[germ_id].get(trait, ""))
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_markers_to_tsv(
        self,
        markers: List[Marker],
        include_header: bool = True,
    ) -> str:
        """
        Export marker data to TSV format.

        Args:
            markers: List of Marker objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "markerDbId",
                "markerName",
                "markerType",
                "chromosome",
                "position_cM",
                "position_bp",
                "referenceAllele",
                "alternateAlleles",
                "synonyms",
            ]
            lines.append("\t".join(headers))

        for m in markers:
            row = [
                m.markerDbId,
                m.markerName or "",
                m.markerType or "",
                m.chromosome or "",
                str(m.position) if m.position is not None else "",
                str(m.physicalPosition) if m.physicalPosition is not None else "",
                m.referenceAllele or "",
                ",".join(m.alternateAlleles) if m.alternateAlleles else "",
                ";".join(m.synonyms) if m.synonyms else "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_pedigree_to_tsv(
        self,
        pedigrees: List[Pedigree],
        include_header: bool = True,
    ) -> str:
        """
        Export pedigree data to TSV format.

        Args:
            pedigrees: List of Pedigree objects
            include_header: Include header row

        Returns:
            TSV formatted string
        """
        lines = []

        if include_header:
            headers = [
                "germplasmDbId",
                "germplasmName",
                "pedigree",
                "parent1DbId",
                "parent1Name",
                "parent1Type",
                "parent2DbId",
                "parent2Name",
                "parent2Type",
                "crossingYear",
                "familyCode",
            ]
            lines.append("\t".join(headers))

        for p in pedigrees:
            row = [
                p.germplasmDbId,
                p.germplasmName or "",
                p.pedigree or "",
                p.parent1DbId or "",
                p.parent1Name or "",
                p.parent1Type or "",
                p.parent2DbId or "",
                p.parent2Name or "",
                p.parent2Type or "",
                str(p.crossingYear) if p.crossingYear else "",
                p.familyCode or "",
            ]
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_genotype_calls_to_vcf(
        self,
        calls: List[GenotypeCall],
        variant_info: Optional[Dict[str, Variant]] = None,
    ) -> str:
        """
        Export genotype calls to simplified VCF format.

        Args:
            calls: List of GenotypeCall objects
            variant_info: Optional dict of variantDbId -> Variant for additional info

        Returns:
            VCF formatted string
        """
        lines = []

        # VCF header
        lines.append("##fileformat=VCFv4.2")
        lines.append(f"##source=T3Client_{self.crop.value}")
        lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')

        # Group calls by variant
        calls_by_variant: Dict[str, List[GenotypeCall]] = defaultdict(list)
        samples: Set[str] = set()

        for call in calls:
            var_id = call.variantDbId or "unknown"
            calls_by_variant[var_id].append(call)
            samples.add(call.callSetName or call.callSetDbId)

        sorted_samples = sorted(samples)

        # Column header
        header_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
        header_cols.extend(sorted_samples)
        lines.append("\t".join(header_cols))

        # Data lines
        for var_id, var_calls in calls_by_variant.items():
            # Get variant info
            chrom = "."
            pos = "."
            ref = "."
            alt = "."

            if variant_info and var_id in variant_info:
                v = variant_info[var_id]
                chrom = v.referenceName or "."
                pos = str(v.start) if v.start else "."
                ref = v.referenceBases or "."
                alt = ",".join(v.alternateBases) if v.alternateBases else "."

            # Build genotype columns
            sample_gts = {
                call.callSetName or call.callSetDbId: call.genotypeValue or "./."
                for call in var_calls
            }
            gt_cols = [sample_gts.get(s, "./.") for s in sorted_samples]

            row = [chrom, pos, var_id, ref, alt, ".", "PASS", ".", "GT"] + gt_cols
            lines.append("\t".join(row))

        return "\n".join(lines)

    def export_to_json(
        self,
        data: Union[List[Any], Any],
        pretty: bool = True,
    ) -> str:
        """
        Export data to JSON format.

        Args:
            data: Data to export (list or single object with to_dict method)
            pretty: Pretty print with indentation

        Returns:
            JSON formatted string
        """
        if isinstance(data, list):
            json_data = [item.to_dict() if hasattr(item, "to_dict") else item for item in data]
        elif hasattr(data, "to_dict"):
            json_data = data.to_dict()
        else:
            json_data = data

        if pretty:
            return json.dumps(json_data, indent=2, default=str)
        return json.dumps(json_data, default=str)

    # =========================================================================
    # Specialized Analysis Methods
    # =========================================================================

    def build_pedigree_tree(
        self,
        germplasm_id: str,
        depth: int = 3,
    ) -> PedigreeTree:
        """
        Build a pedigree tree for a germplasm entry.

        Args:
            germplasm_id: Starting germplasm database ID
            depth: How many generations to trace back

        Returns:
            PedigreeTree with ancestor information
        """
        germplasm = self.get_germplasm(germplasm_id)
        tree = PedigreeTree(
            root_germplasm=germplasm,
            depth=depth,
        )

        # Track visited to avoid cycles
        visited: Set[str] = {germplasm_id}

        def trace_ancestors(germ_id: str, current_depth: int, path: List[str]):
            if current_depth >= depth:
                return

            try:
                pedigree = self.get_pedigree(germ_id)

                parents = []
                if pedigree.parent1DbId and pedigree.parent1DbId not in visited:
                    parents.append(
                        (pedigree.parent1DbId, pedigree.parent1Name, pedigree.parent1Type)
                    )
                    visited.add(pedigree.parent1DbId)

                if pedigree.parent2DbId and pedigree.parent2DbId not in visited:
                    parents.append(
                        (pedigree.parent2DbId, pedigree.parent2Name, pedigree.parent2Type)
                    )
                    visited.add(pedigree.parent2DbId)

                for parent_id, parent_name, parent_type in parents:
                    tree.ancestors[parent_id] = {
                        "name": parent_name,
                        "type": parent_type,
                        "generation": current_depth + 1,
                        "path_from_root": path + [parent_id],
                    }
                    tree.total_ancestors += 1

                    # Recurse
                    trace_ancestors(parent_id, current_depth + 1, path + [parent_id])

            except (T3NotFoundError, T3Error):
                pass

        trace_ancestors(germplasm_id, 0, [germplasm_id])

        return tree

    def analyze_study_phenotypes(
        self,
        study_id: str,
        traits: Optional[List[str]] = None,
    ) -> StudyAnalysis:
        """
        Analyze phenotype data for a study.

        Args:
            study_id: Study database ID
            traits: Optional list of trait names to analyze (all if None)

        Returns:
            StudyAnalysis with statistics and summaries
        """
        study = self.get_study(study_id)
        analysis = StudyAnalysis(study=study)

        # Get all observations for the study
        observations = self.get_observations(studyDbIds=[study_id], pageSize=10000)
        analysis.observation_count = len(observations)

        # Organize data
        trait_values: Dict[str, List[float]] = defaultdict(list)
        germplasm_set: Set[str] = set()
        years: Set[int] = set()
        locations: Set[str] = set()

        for obs in observations:
            # Track germplasm
            if obs.germplasmDbId:
                germplasm_set.add(obs.germplasmDbId)

            # Track trait
            trait_name = obs.observationVariableName or obs.observationVariableDbId
            if trait_name and (traits is None or trait_name in traits):
                # Try to parse numeric value
                if obs.value:
                    try:
                        val = float(obs.value)
                        trait_values[trait_name].append(val)
                    except ValueError:
                        pass

            # Track year from timestamp
            if obs.observationTimeStamp:
                try:
                    year = int(obs.observationTimeStamp[:4])
                    years.add(year)
                except (ValueError, IndexError):
                    pass

        # Get location from study
        if study.locationName:
            locations.add(study.locationName)

        analysis.germplasm_count = len(germplasm_set)
        analysis.trait_count = len(trait_values)
        analysis.traits_measured = list(trait_values.keys())
        analysis.years = sorted(years)
        analysis.locations = sorted(locations)

        # Calculate statistics for each trait
        for trait_name, values in trait_values.items():
            if len(values) > 0:
                sorted_values = sorted(values)
                n = len(values)
                mean_val = sum(values) / n

                # Variance and std dev
                variance = sum((x - mean_val) ** 2 for x in values) / n if n > 1 else 0
                std_dev = variance**0.5

                # Median
                if n % 2 == 0:
                    median = (sorted_values[n // 2 - 1] + sorted_values[n // 2]) / 2
                else:
                    median = sorted_values[n // 2]

                analysis.trait_statistics[trait_name] = {
                    "n": n,
                    "mean": round(mean_val, 4),
                    "std_dev": round(std_dev, 4),
                    "min": round(min(values), 4),
                    "max": round(max(values), 4),
                    "median": round(median, 4),
                    "cv": round((std_dev / mean_val) * 100, 2) if mean_val != 0 else 0,
                }

        return analysis

    def find_top_performers(
        self,
        study_id: str,
        trait_name: str,
        n_top: int = 10,
        higher_is_better: bool = True,
    ) -> List[Dict[str, Any]]:
        """
        Find top performing germplasm for a trait in a study.

        Args:
            study_id: Study database ID
            trait_name: Name of the trait to rank
            n_top: Number of top performers to return
            higher_is_better: True if higher values are better

        Returns:
            List of dicts with germplasm info and trait values
        """
        # Get observations for the trait
        observations = self.get_observations(studyDbIds=[study_id], pageSize=10000)

        # Aggregate values by germplasm
        germplasm_values: Dict[str, List[float]] = defaultdict(list)
        germplasm_names: Dict[str, str] = {}

        for obs in observations:
            if (
                obs.observationVariableName == trait_name
                or obs.observationVariableDbId == trait_name
            ):
                if obs.germplasmDbId and obs.value:
                    try:
                        val = float(obs.value)
                        germplasm_values[obs.germplasmDbId].append(val)
                        if obs.germplasmName:
                            germplasm_names[obs.germplasmDbId] = obs.germplasmName
                    except ValueError:
                        pass

        # Calculate means and rank
        rankings = []
        for germ_id, values in germplasm_values.items():
            mean_val = sum(values) / len(values)
            rankings.append(
                {
                    "germplasmDbId": germ_id,
                    "germplasmName": germplasm_names.get(germ_id, ""),
                    "mean_value": round(mean_val, 4),
                    "n_observations": len(values),
                    "min_value": round(min(values), 4),
                    "max_value": round(max(values), 4),
                }
            )

        # Sort and return top N
        rankings.sort(key=lambda x: x["mean_value"], reverse=higher_is_better)
        return rankings[:n_top]

    def calculate_trait_correlations(
        self,
        study_id: str,
        trait1: str,
        trait2: str,
    ) -> Optional[TraitCorrelation]:
        """
        Calculate Pearson correlation between two traits.

        Args:
            study_id: Study database ID
            trait1: First trait name
            trait2: Second trait name

        Returns:
            TraitCorrelation or None if insufficient data
        """
        # Get observations
        observations = self.get_observations(studyDbIds=[study_id], pageSize=10000)

        # Organize by germplasm
        trait1_values: Dict[str, float] = {}
        trait2_values: Dict[str, float] = {}

        for obs in observations:
            if not obs.germplasmDbId or not obs.value:
                continue

            try:
                val = float(obs.value)
                trait_name = obs.observationVariableName or obs.observationVariableDbId

                if trait_name == trait1:
                    trait1_values[obs.germplasmDbId] = val
                elif trait_name == trait2:
                    trait2_values[obs.germplasmDbId] = val
            except ValueError:
                pass

        # Get paired values
        paired_germ = set(trait1_values.keys()) & set(trait2_values.keys())
        if len(paired_germ) < 3:
            return None

        x = [trait1_values[g] for g in paired_germ]
        y = [trait2_values[g] for g in paired_germ]
        n = len(x)

        # Calculate Pearson correlation
        mean_x = sum(x) / n
        mean_y = sum(y) / n

        numerator = sum((x[i] - mean_x) * (y[i] - mean_y) for i in range(n))
        denom_x = sum((xi - mean_x) ** 2 for xi in x) ** 0.5
        denom_y = sum((yi - mean_y) ** 2 for yi in y) ** 0.5

        if denom_x == 0 or denom_y == 0:
            return None

        correlation = numerator / (denom_x * denom_y)

        return TraitCorrelation(
            trait1=trait1,
            trait2=trait2,
            correlation=correlation,
            n_observations=n,
            study_id=study_id,
        )

    def analyze_marker_distribution(
        self,
        variant_set_id: str,
        page_size: int = 1000,
    ) -> MarkerAnalysis:
        """
        Analyze marker distribution across chromosomes.

        Args:
            variant_set_id: Variant set database ID
            page_size: Number of variants to analyze per page

        Returns:
            MarkerAnalysis with distribution statistics
        """
        analysis = MarkerAnalysis(variant_set_id=variant_set_id)

        # Get variants
        variants = self.list_variants(variantSetDbId=variant_set_id, pageSize=page_size)
        analysis.total_markers = len(variants)

        # Analyze distribution
        for variant in variants:
            chrom = variant.referenceName or "Unknown"
            if chrom not in analysis.markers_per_chromosome:
                analysis.markers_per_chromosome[chrom] = 0
            analysis.markers_per_chromosome[chrom] += 1

        return analysis

    def compare_germplasm_phenotypes(
        self,
        germplasm_ids: List[str],
        trait_names: Optional[List[str]] = None,
        study_id: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Compare phenotype profiles across multiple germplasm entries.

        Args:
            germplasm_ids: List of germplasm IDs to compare
            trait_names: Optional list of traits to compare
            study_id: Optional study ID to restrict observations

        Returns:
            Comparison data with trait means per germplasm
        """
        comparison = {
            "germplasm_ids": germplasm_ids,
            "traits": {},
            "germplasm_names": {},
        }

        # Get observations for each germplasm
        for germ_id in germplasm_ids:
            kwargs = {"germplasmDbIds": [germ_id], "pageSize": 5000}
            if study_id:
                kwargs["studyDbIds"] = [study_id]

            observations = self.get_observations(**kwargs)

            # Get germplasm name
            try:
                germplasm = self.get_germplasm(germ_id)
                comparison["germplasm_names"][germ_id] = germplasm.display_name
            except T3Error:
                comparison["germplasm_names"][germ_id] = germ_id

            # Aggregate trait values
            trait_values: Dict[str, List[float]] = defaultdict(list)
            for obs in observations:
                trait_name = obs.observationVariableName or obs.observationVariableDbId
                if trait_name and (trait_names is None or trait_name in trait_names):
                    if obs.value:
                        try:
                            val = float(obs.value)
                            trait_values[trait_name].append(val)
                        except ValueError:
                            pass

            # Calculate means
            for trait_name, values in trait_values.items():
                if trait_name not in comparison["traits"]:
                    comparison["traits"][trait_name] = {}

                if values:
                    comparison["traits"][trait_name][germ_id] = {
                        "mean": round(sum(values) / len(values), 4),
                        "n": len(values),
                    }

        return comparison

    def get_resistance_gene_info(self, gene_name: str) -> Optional[Dict[str, Any]]:
        """
        Get information about a known resistance gene.

        Args:
            gene_name: Gene name (e.g., "Sr31", "Lr34")

        Returns:
            Gene information dict or None if not found
        """
        genes = DISEASE_RESISTANCE_GENES.get(self.crop, {})
        return genes.get(gene_name)

    def list_resistance_genes_for_disease(self, disease: str) -> List[Dict[str, Any]]:
        """
        List all known resistance genes for a disease.

        Args:
            disease: Disease name (e.g., "Stem Rust", "Powdery Mildew")

        Returns:
            List of gene information dicts
        """
        genes = DISEASE_RESISTANCE_GENES.get(self.crop, {})
        results = []

        for gene_name, info in genes.items():
            if info.get("disease", "").lower() == disease.lower():
                results.append({"gene": gene_name, **info})

        return results

    def get_trait_info(self, trait_code: str) -> Optional[Dict[str, Any]]:
        """
        Get information about a standard trait code.

        Args:
            trait_code: Trait abbreviation (e.g., "GY", "PROT", "HD")

        Returns:
            Trait information dict or None if not found
        """
        traits = CROP_TRAITS.get(self.crop, {})
        return traits.get(trait_code)

    def list_traits_by_category(self, category: str) -> List[Dict[str, Any]]:
        """
        List all traits in a category.

        Args:
            category: Trait category (yield, quality, disease, etc.)

        Returns:
            List of trait information dicts
        """
        traits = CROP_TRAITS.get(self.crop, {})
        results = []

        for code, info in traits.items():
            if info.get("category") == category:
                results.append({"code": code, **info})

        return results

    def get_genotyping_platform_info(self, platform_code: str) -> Optional[Dict[str, Any]]:
        """
        Get information about a genotyping platform.

        Args:
            platform_code: Platform code (e.g., "90K_SNP", "GBS")

        Returns:
            Platform information dict or None if not found
        """
        platforms = GENOTYPING_PLATFORMS.get(self.crop, {})
        return platforms.get(platform_code)

    def get_market_class_info(self, class_code: str) -> Optional[Dict[str, Any]]:
        """
        Get information about a market class.

        Args:
            class_code: Market class code (e.g., "HRW", "2ROW_MALT")

        Returns:
            Market class information dict or None if not found
        """
        classes = MARKET_CLASSES.get(self.crop, {})
        return classes.get(class_code)

    def get_breeding_institution_info(self, code: str) -> Optional[Dict[str, Any]]:
        """
        Get information about a breeding institution.

        Args:
            code: Institution code (e.g., "KSU", "CIMMYT")

        Returns:
            Institution information dict or None if not found
        """
        institutions = BREEDING_INSTITUTIONS.get(self.crop, {})
        return institutions.get(code)

    def build_selection_index(
        self,
        study_id: str,
        trait_weights: Dict[str, float],
        higher_is_better: Optional[Dict[str, bool]] = None,
    ) -> SelectionIndex:
        """
        Build a selection index for multi-trait selection.

        Args:
            study_id: Study database ID
            trait_weights: Dict of trait names to weights
            higher_is_better: Dict of trait names to direction (default: all True)

        Returns:
            SelectionIndex with ranked germplasm
        """
        if higher_is_better is None:
            higher_is_better = {t: True for t in trait_weights}

        index = SelectionIndex(
            name=f"Selection Index - Study {study_id}",
            traits=list(trait_weights.keys()),
            weights=trait_weights,
        )

        # Get observations
        observations = self.get_observations(studyDbIds=[study_id], pageSize=10000)

        # Organize by germplasm and trait
        germplasm_traits: Dict[str, Dict[str, List[float]]] = defaultdict(lambda: defaultdict(list))
        germplasm_names: Dict[str, str] = {}

        for obs in observations:
            if not obs.germplasmDbId:
                continue

            trait_name = obs.observationVariableName or obs.observationVariableDbId
            if trait_name in trait_weights and obs.value:
                try:
                    val = float(obs.value)
                    germplasm_traits[obs.germplasmDbId][trait_name].append(val)
                    if obs.germplasmName:
                        germplasm_names[obs.germplasmDbId] = obs.germplasmName
                except ValueError:
                    pass

        # Calculate means for each germplasm
        germplasm_means: Dict[str, Dict[str, float]] = {}
        for germ_id, traits in germplasm_traits.items():
            means = {}
            for trait_name, values in traits.items():
                if values:
                    means[trait_name] = sum(values) / len(values)
            germplasm_means[germ_id] = means

        # Standardize values for each trait
        trait_stats: Dict[str, Tuple[float, float]] = {}  # mean, std
        for trait_name in trait_weights:
            all_values = []
            for means in germplasm_means.values():
                if trait_name in means:
                    all_values.append(means[trait_name])

            if len(all_values) > 1:
                mean_val = sum(all_values) / len(all_values)
                std_val = (sum((x - mean_val) ** 2 for x in all_values) / len(all_values)) ** 0.5
                trait_stats[trait_name] = (mean_val, std_val if std_val > 0 else 1.0)
            else:
                trait_stats[trait_name] = (0.0, 1.0)

        # Calculate index values
        rankings = []
        for germ_id, means in germplasm_means.items():
            index_value = 0.0
            trait_contributions = {}

            for trait_name, weight in trait_weights.items():
                if trait_name in means:
                    mean, std = trait_stats[trait_name]
                    standardized = (means[trait_name] - mean) / std

                    # Flip sign if lower is better
                    if not higher_is_better.get(trait_name, True):
                        standardized = -standardized

                    contribution = standardized * weight
                    index_value += contribution
                    trait_contributions[trait_name] = round(contribution, 4)

            rankings.append(
                {
                    "germplasmDbId": germ_id,
                    "germplasmName": germplasm_names.get(germ_id, ""),
                    "index_value": round(index_value, 4),
                    "trait_contributions": trait_contributions,
                    "trait_means": {k: round(v, 4) for k, v in means.items()},
                }
            )

        # Sort by index value
        rankings.sort(key=lambda x: x["index_value"], reverse=True)
        index.rankings = rankings

        return index

    # =========================================================================
    # Utility Methods
    # =========================================================================

    def get_crop_chromosomes(self) -> List[str]:
        """
        Get list of chromosome names for the current crop.

        Returns:
            List of chromosome names
        """
        return CROP_CHROMOSOMES.get(self.crop, [])

    def get_crop_name(self) -> str:
        """
        Get the common crop name.

        Returns:
            Crop name (wheat, barley, or oat)
        """
        return self.crop.value

    def clear_cache(self):
        """Clear the response cache."""
        if self.cache:
            self.cache.clear()
            logger.info("Cache cleared")

    def get_cache_stats(self) -> Dict[str, int]:
        """Get cache statistics."""
        if self.cache:
            return self.cache.stats()
        return {"size": 0}

    def close(self):
        """Close the HTTP session."""
        self.session.close()
        logger.info(f"Closed T3 client for {self.config.name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False


# =============================================================================
# Convenience Functions
# =============================================================================


def get_wheat_client(**kwargs) -> T3Client:
    """Get a pre-configured T3 client for wheat."""
    return T3Client(T3Crop.WHEAT, **kwargs)


def get_barley_client(**kwargs) -> T3Client:
    """Get a pre-configured T3 client for barley."""
    return T3Client(T3Crop.BARLEY, **kwargs)


def get_oat_client(**kwargs) -> T3Client:
    """Get a pre-configured T3 client for oat."""
    return T3Client(T3Crop.OAT, **kwargs)


def get_t3_client(crop: Union[T3Crop, str], **kwargs) -> T3Client:
    """
    Get a T3 client for the specified crop.

    Args:
        crop: Crop name or T3Crop enum (wheat, barley, oat)
        **kwargs: Additional arguments passed to T3Client

    Returns:
        Configured T3Client instance
    """
    return T3Client(crop, **kwargs)


# Trait lookup functions
def get_wheat_trait_info(trait_code: str) -> Optional[Dict[str, Any]]:
    """Get information about a wheat trait code."""
    return WHEAT_TRAITS.get(trait_code)


def get_barley_trait_info(trait_code: str) -> Optional[Dict[str, Any]]:
    """Get information about a barley trait code."""
    return BARLEY_TRAITS.get(trait_code)


def get_oat_trait_info(trait_code: str) -> Optional[Dict[str, Any]]:
    """Get information about an oat trait code."""
    return OAT_TRAITS.get(trait_code)


def list_wheat_traits(category: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    List wheat traits, optionally filtered by category.

    Args:
        category: Optional category filter (yield, quality, disease, etc.)

    Returns:
        List of trait information dicts
    """
    results = []
    for code, info in WHEAT_TRAITS.items():
        if category is None or info.get("category") == category:
            results.append({"code": code, **info})
    return results


def list_barley_traits(category: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    List barley traits, optionally filtered by category.

    Args:
        category: Optional category filter

    Returns:
        List of trait information dicts
    """
    results = []
    for code, info in BARLEY_TRAITS.items():
        if category is None or info.get("category") == category:
            results.append({"code": code, **info})
    return results


def list_oat_traits(category: Optional[str] = None) -> List[Dict[str, Any]]:
    """
    List oat traits, optionally filtered by category.

    Args:
        category: Optional category filter

    Returns:
        List of trait information dicts
    """
    results = []
    for code, info in OAT_TRAITS.items():
        if category is None or info.get("category") == category:
            results.append({"code": code, **info})
    return results


# Resistance gene lookup functions
def get_wheat_resistance_gene(gene_name: str) -> Optional[Dict[str, Any]]:
    """Get information about a wheat resistance gene."""
    return DISEASE_RESISTANCE_GENES.get(T3Crop.WHEAT, {}).get(gene_name)


def get_barley_resistance_gene(gene_name: str) -> Optional[Dict[str, Any]]:
    """Get information about a barley resistance gene."""
    return DISEASE_RESISTANCE_GENES.get(T3Crop.BARLEY, {}).get(gene_name)


def get_oat_resistance_gene(gene_name: str) -> Optional[Dict[str, Any]]:
    """Get information about an oat resistance gene."""
    return DISEASE_RESISTANCE_GENES.get(T3Crop.OAT, {}).get(gene_name)


def list_resistance_genes_for_crop(
    crop: Union[T3Crop, str],
    disease: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    List resistance genes for a crop.

    Args:
        crop: Crop enum or name
        disease: Optional disease to filter by

    Returns:
        List of gene information dicts
    """
    if isinstance(crop, str):
        crop = T3Crop(crop.lower())

    genes = DISEASE_RESISTANCE_GENES.get(crop, {})
    results = []

    for gene_name, info in genes.items():
        if disease is None or info.get("disease", "").lower() == disease.lower():
            results.append({"gene": gene_name, **info})

    return results


# Market class functions
def get_wheat_market_classes() -> Dict[str, Dict[str, Any]]:
    """Get all wheat market classes."""
    return MARKET_CLASSES.get(T3Crop.WHEAT, {})


def get_barley_market_classes() -> Dict[str, Dict[str, Any]]:
    """Get all barley market classes."""
    return MARKET_CLASSES.get(T3Crop.BARLEY, {})


def get_oat_market_classes() -> Dict[str, Dict[str, Any]]:
    """Get all oat market classes."""
    return MARKET_CLASSES.get(T3Crop.OAT, {})


# Genotyping platform functions
def get_genotyping_platforms_for_crop(crop: Union[T3Crop, str]) -> Dict[str, Dict[str, Any]]:
    """
    Get available genotyping platforms for a crop.

    Args:
        crop: Crop enum or name

    Returns:
        Dict of platform codes to information
    """
    if isinstance(crop, str):
        crop = T3Crop(crop.lower())
    return GENOTYPING_PLATFORMS.get(crop, {})


# Breeding institution functions
def get_breeding_institutions_for_crop(crop: Union[T3Crop, str]) -> Dict[str, Dict[str, Any]]:
    """
    Get breeding institutions for a crop.

    Args:
        crop: Crop enum or name

    Returns:
        Dict of institution codes to information
    """
    if isinstance(crop, str):
        crop = T3Crop(crop.lower())
    return BREEDING_INSTITUTIONS.get(crop, {})


# Chromosome functions
def get_wheat_chromosomes() -> List[str]:
    """Get list of wheat chromosome names."""
    return CROP_CHROMOSOMES[T3Crop.WHEAT]


def get_barley_chromosomes() -> List[str]:
    """Get list of barley chromosome names."""
    return CROP_CHROMOSOMES[T3Crop.BARLEY]


def get_oat_chromosomes() -> List[str]:
    """Get list of oat chromosome names."""
    return CROP_CHROMOSOMES[T3Crop.OAT]


# Study type functions
def get_study_type_info(study_type: str) -> Optional[Dict[str, Any]]:
    """Get information about a study type code."""
    return STUDY_TYPES.get(study_type)


def list_study_types() -> Dict[str, Dict[str, Any]]:
    """Get all standard study types."""
    return STUDY_TYPES


# Trait category functions
def get_trait_categories() -> Dict[str, Dict[str, Any]]:
    """Get all trait categories with descriptions."""
    return TRAIT_CATEGORIES


# Biological status code functions
def get_biological_status_description(code: str) -> Optional[str]:
    """Get description for a biological status code."""
    return BIOLOGICAL_STATUS_CODES.get(code)


def list_biological_status_codes() -> Dict[str, str]:
    """Get all biological status codes with descriptions."""
    return BIOLOGICAL_STATUS_CODES


# Batch helper functions
def batch_search_germplasm_across_crops(
    names: List[str],
    crops: Optional[List[T3Crop]] = None,
) -> Dict[str, BatchResult]:
    """
    Search for germplasm across multiple T3 crop databases.

    Args:
        names: List of germplasm names to search
        crops: List of crops to search (default: all)

    Returns:
        Dict of crop name to BatchResult
    """
    if crops is None:
        crops = [T3Crop.WHEAT, T3Crop.BARLEY, T3Crop.OAT]

    results = {}
    for crop in crops:
        with T3Client(crop) as client:
            results[crop.value] = client.batch_search_germplasm_by_names(names)

    return results


def compare_germplasm_across_crops(
    name: str,
) -> Dict[str, List[Germplasm]]:
    """
    Search for a germplasm name across all T3 crops.

    Args:
        name: Germplasm name to search

    Returns:
        Dict of crop name to list of matching Germplasm objects
    """
    results = {}
    for crop in [T3Crop.WHEAT, T3Crop.BARLEY, T3Crop.OAT]:
        try:
            with T3Client(crop) as client:
                matches = client.search_germplasm(germplasmNames=[name])
                if matches:
                    results[crop.value] = matches
        except T3Error:
            pass

    return results


# =============================================================================
# Example Usage
# =============================================================================

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    print("=" * 70)
    print("T3 - The Triticeae Toolbox Client - Quick Test")
    print("=" * 70)

    # Test with wheat T3
    print("\nTesting T3/Wheat...")
    with get_wheat_client() as client:
        # Test server info
        print("\n1. Getting server info...")
        try:
            info = client.get_server_info()
            print(f"   Server: {info.serverName}")
            print(f"   Organization: {info.organizationName}")
            print(f"   Available calls: {len(info.calls)}")
        except T3Error as e:
            print(f"   Error: {e}")

        # Test germplasm listing
        print("\n2. Listing germplasm (first 5)...")
        try:
            germplasm = client.list_germplasm(pageSize=5)
            print(f"   Found {len(germplasm)} germplasm entries:")
            for g in germplasm[:5]:
                print(f"   - {g.germplasmDbId}: {g.display_name}")
        except T3Error as e:
            print(f"   Error: {e}")

        # Test studies listing
        print("\n3. Listing studies (first 5)...")
        try:
            studies = client.list_studies(pageSize=5)
            print(f"   Found {len(studies)} studies:")
            for s in studies[:5]:
                print(f"   - {s.studyDbId}: {s.studyName}")
        except T3Error as e:
            print(f"   Error: {e}")

        # Test observation variables
        print("\n4. Listing observation variables (traits, first 5)...")
        try:
            variables = client.list_observation_variables(pageSize=5)
            print(f"   Found {len(variables)} variables:")
            for v in variables[:5]:
                print(f"   - {v.observationVariableDbId}: {v.observationVariableName}")
        except T3Error as e:
            print(f"   Error: {e}")

        # Test variant sets
        print("\n5. Listing variant sets (genotyping datasets, first 5)...")
        try:
            variant_sets = client.list_variant_sets(pageSize=5)
            print(f"   Found {len(variant_sets)} variant sets:")
            for vs in variant_sets[:5]:
                print(f"   - {vs.variantSetDbId}: {vs.variantSetName}")
        except T3Error as e:
            print(f"   Error: {e}")

        # Test chromosome list
        print("\n6. Getting wheat chromosomes...")
        chromosomes = client.get_crop_chromosomes()
        print(f"   {len(chromosomes)} chromosomes: {', '.join(chromosomes[:7])}...")

    print("\n" + "=" * 70)
    print("Test complete!")
    print("=" * 70)
