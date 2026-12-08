"""
Project 08: ecDNA Feature Extraction
======================================

Extracts genomic features for extrachromosomal DNA (ecDNA) detection
from copy-number profiles, break-point density, and read-depth signals.

Feature categories (following Shalev et al. 2025 eDyNAmiC and
Koche et al. 2024 AmpliconClassifier methodology):

1. Copy-number features
2. Structural features
3. Expression features
4. Chromatin features
"""

import logging
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


@dataclass
class AmpliconFeatures:
    """Feature vector for a single amplicon call."""
    sample_id: str
    amplicon_id: str
    chrom: str
    start: int
    end: int
    mean_log2_ratio: float
    cnv_entropy: float
    size_bp: int
    breakpoint_density: float
    n_bfb_signatures: int
    circularity_score: float
    max_oncogene_rna_dna_ratio: float
    atac_signal: float
    h3k9ac_signal: float
    is_ecdna: Optional[bool] = None
    is_fish_validated: bool = False

    def to_vector(self) -> np.ndarray:
        return np.array([
            self.mean_log2_ratio, self.cnv_entropy,
            np.log10(self.size_bp + 1),
            self.breakpoint_density, self.n_bfb_signatures,
            self.circularity_score, self.max_oncogene_rna_dna_ratio,
            self.atac_signal, self.h3k9ac_signal,
        ])


def compute_cnv_entropy(cn_segments: List[tuple]) -> float:
    """Shannon entropy of copy-number distribution across an amplicon."""
    valid = [s for s in cn_segments if len(s) == 4]
    total = sum(end - start for _, start, end, _ in valid)
    if total == 0:
        return 0.0
    ent = 0.0
    for _, start, end, log2r in valid:
        p = (end - start) / total
        if p > 0:
            ent -= p * np.log2(p + 1e-12)
    return ent


def compute_breakpoint_density(bps: List[int], region_start: int, region_end: int) -> float:
    """Break-points per megabase within an amplicon region."""
    size_mbp = max((region_end - region_start) / 1e6, 1e-3)
    return len(bps) / size_mbp


def build_feature_table(features: List[AmpliconFeatures]) -> pd.DataFrame:
    """Convert a list of AmpliconFeatures into a DataFrame."""
    rows = [asdict(f) for f in features]
    df = pd.DataFrame(rows)
    if len(df) > 0:
        df["feature_vector"] = df.apply(
            lambda r: np.array([
                r["mean_log2_ratio"], r["cnv_entropy"],
                np.log10(r["size_bp"] + 1),
                r["breakpoint_density"], r["n_bfb_signatures"],
                r["circularity_score"], r["max_oncogene_rna_dna_ratio"],
                r["atac_signal"], r["h3k9ac_signal"],
            ]), axis=1
        )
    return df


def train_baseline_logreg(df: pd.DataFrame, test_frac: float = 0.2,
                          seed: int = 42) -> Dict[str, float]:
    """Train a logistic regression baseline on the feature table."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import roc_auc_score, accuracy_score, f1_score

    df = df[df["is_ecdna"].notna()].copy()
    X = np.vstack(df["feature_vector"].values).astype(float)
    y = df["is_ecdna"].astype(int).values

    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=test_frac, random_state=seed, stratify=y
    )
    clf = LogisticRegression(max_iter=1000)
    clf.fit(X_tr, y_tr)
    y_prob = clf.predict_proba(X_te)[:, 1]

    return {
        "auroc": float(roc_auc_score(y_te, y_prob)),
        "accuracy": float(accuracy_score(y_te, clf.predict(X_te))),
        "f1": float(f1_score(y_te, clf.predict(X_te), zero_division=0)),
        "n_train": len(X_tr),
        "n_test": len(X_te),
    }
