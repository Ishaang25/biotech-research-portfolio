"""
Project 12: Antibody Developability Prediction
================================================

Structure-aware multi-property predictor for antibody developability
liabilities: aggregation, stability, and solubility.

Design (based on novelty_audit.md):
  - Input: antibody CDR + framework sequence (+ optional AlphaFold-Multimer
    structure features when available)
  - Outputs: per-liability risk scores in [0, 1]
  - Baseline comparison: TANGO (aggregation), SOLart (solubility)

Feature groups (from literature audit):
  - Sequence features: CDR length, hydrophobic patch score, charged
    residue density, disulfide mismatch, potential deamidation sites
  - Structural features: solvent-accessible hydrophobic surface (SAH),
    loop disorder, CDR-H3 length (developability red-flag when >12)
"""

import logging
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# 20 standard amino acids
AA20 = "ACDEFGHIKLMNPQRSTVWY"
HYDROPHOBIC = set("ILVMAFWCY")
CHARGED_POS = set("KR")
CHARGED_NEG = set("DE")
DEAMIDATION = set("NQ")


@dataclass
class DevelopabilityFeatures:
    """Feature vector for a single antibody variable domain."""
    sequence: str
    # sequence features
    cdr_length: int
    cdr_h3_length: int
    hydrophobic_fraction: float
    charged_residue_density: float
    n_disulfide_mismatches: int
    n_deamidation_sites: float
    cys_count: int
    # structural features (0 when structure unavailable)
    sah_hydrophobic: float
    loop_disorder: float
    has_structure: bool = False

    def to_vector(self) -> np.ndarray:
        return np.array([
            self.cdr_length, self.cdr_h3_length,
            self.hydrophobic_fraction, self.charged_residue_density,
            self.n_disulfide_mismatches, self.n_deamidation_sites,
            self.cys_count,
            self.sah_hydrophobic, self.loop_disorder,
        ])


def sequence_features(seq: str, cdr_h3_length: int = 0) -> Dict[str, float]:
    """Extract sequence-level features from an antibody variable-domain sequence."""
    aa = [c for c in seq if c in AA20]
    n = len(aa)
    hydro = sum(1 for c in aa if c in HYDROPHOBIC)
    pos = sum(1 for c in aa if c in CHARGED_POS)
    neg = sum(1 for c in aa if c in CHARGED_NEG)
    deamid = sum(1 for c in aa if c in DEAMIDATION)
    cys = sum(1 for c in aa if c == "C")
    return {
        "cdr_length": n,
        "cdr_h3_length": cdr_h3_length,
        "hydrophobic_fraction": hydro / n if n else 0.0,
        "charged_residue_density": (pos + neg) / n if n else 0.0,
        "n_disulfide_mismatches": 0,  # needs paired-DSS context; placeholder
        "n_deamidation_sites": deamid / n if n else 0.0,
        "cys_count": cys,
        "sah_hydrophobic": 0.0,
        "loop_disorder": 0.0,
    }


def aggregate_features(features_df: pd.DataFrame,
                      weights: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Combine the 9 feature columns into 3 liability scores in [0, 1]
    via weighted logistic sums.

    weights : (9, 3) matrix mapping features -> (aggregation, stability, solubility).
    When None, uses a heuristic prior (documented in methodology.md).
    """
    cols = ["cdr_length", "cdr_h3_length", "hydrophobic_fraction",
            "charged_residue_density", "n_disulfide_mismatches",
            "n_deamidation_sites", "cys_count", "sah_hydrophobic", "loop_disorder"]
    X = features_df[cols].values.astype(float)

    if weights is None:
        # Heuristic prior (placeholder, documented in methodology.md; real
        # weights are fitted to experimental SAbDab / ADI data in Phase B):
        #   aggregation_risk up with hydrophobic fraction + CDR-H3 length
        #   stability_risk   up with deamidation sites + charged density
        #   solubility_risk  DOWN with hydrophobic fraction (hydrophobic -> insoluble)
        # Solubility risk is therefore anti-correlated with hydrophobicity, so
        # a "less developable" (more hydrophobic) antibody scores high on
        # aggregation AND solubility risk simultaneously.
        weights = np.zeros((9, 3))
        weights[2, 0] = 1.5   # hydrophobic fraction -> aggregation
        weights[1, 0] = 0.5   # CDR H3 length -> aggregation
        weights[5, 1] = 1.0   # deamidation sites -> stability
        weights[3, 1] = 0.5   # charged density -> stability
        weights[2, 2] = 1.5   # hydrophobic fraction -> solubility risk (inverse of solubility)

    # Standardize features per column so scales don't dominate
    Xs = (X - X.mean(axis=0)) / (X.std(axis=0) + 1e-9)
    z = Xs @ weights
    scores = 1.0 / (1.0 + np.exp(-z))  # sigmoid -> [0, 1]
    return scores  # (N, 3): [aggregation, stability, solubility] risk


def build_dataset(df: pd.DataFrame, seq_col: str = "sequence",
                  cdr_h3_col: Optional[str] = None) -> pd.DataFrame:
    """Compute feature table from a raw antibody sequence DataFrame."""
    rows = []
    for _, row in df.iterrows():
        f = sequence_features(row[seq_col],
                              int(row[cdr_h3_col]) if cdr_h3_col else 0)
        f["sequence"] = row[seq_col]
        rows.append(f)
    out = pd.DataFrame(rows)
    risks = aggregate_features(out)
    out["aggregation_risk"] = risks[:, 0]
    out["stability_risk"] = risks[:, 1]
    out["solubility_risk"] = risks[:, 2]
    out["developability_score"] = 1.0 - np.mean(risks, axis=1)
    return out
