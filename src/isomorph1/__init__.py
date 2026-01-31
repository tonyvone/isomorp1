"""
Isomorph-1: Autonomous discovery of high-impact regulatory variants.

A CLI tool that performs autonomous discovery of high-impact regulatory variants
using the AlphaGenome API and public genomic datasets.
"""

__version__ = "1.0.0"
__author__ = "Isomorph-1 Team"

from .models import Variant, ScoredVariant, DiscoveryResult
from .gwas_client import GWASCatalogClient
from .ensembl_client import EnsemblLDClient
from .alphagenome_scorer import AlphaGenomeScorer
from .clinvar_client import ClinVarClient
from .discovery_report import DiscoveryReportGenerator

__all__ = [
    "Variant",
    "ScoredVariant",
    "DiscoveryResult",
    "GWASCatalogClient",
    "EnsemblLDClient",
    "AlphaGenomeScorer",
    "ClinVarClient",
    "DiscoveryReportGenerator",
]
