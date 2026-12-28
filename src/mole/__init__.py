"""MOLE: transparent molecular descriptor analysis and rule-based screening."""

from rdkit import rdBase

from .engine import DEFAULT_CONFIG, ScreeningConfig, analyze_smiles, screen_records
from .models import MoleculeResult
from .similarity import (
    SimilarityHit,
    SimilaritySearchReport,
    rank_similar_molecules,
    tanimoto_similarity,
)

__all__ = [
    "DEFAULT_CONFIG",
    "MoleculeResult",
    "ScreeningConfig",
    "SimilarityHit",
    "SimilaritySearchReport",
    "rank_similar_molecules",
    "tanimoto_similarity",
    "analyze_smiles",
    "screen_records",
]

__version__ = "0.1.0"
RDKIT_VERSION = rdBase.rdkitVersion
