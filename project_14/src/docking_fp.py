"""
Project 14: Molecular Docking False-Positive Prediction
========================================================

ML classifier that predicts whether a docking result is a false positive
(true-bound vs pose artifact) from pose-level features.

Feature groups (from novelty_audit.md):
  1. Pose features: docking score, steric complementarity, H-bond count
  2. Protein features: pocket size, hydrophobicity, flexibility (SASA)
  3. Ligand features: MW, logP, HBA/HBD counts, tautomer states
  4. Context: program used (Vina/GNINA), target class, decoy vs hit

Evaluation design (leave-program-out / leave-target-class-out to prevent
target leakage per scientific validation section of directive).
"""

import logging
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


@dataclass
class PoseFeatures:
    """Features for a single docking pose."""
    protein_pdb: str
    ligand_id: str
    program: str
    target_class: str
    # pose
    docking_score: float
    num_hbonds: int
    steric_complementarity: float  # [0,1]
    # protein
    pocket_volume: float
    pocket_sasa: float
    # ligand
    mw: float
    logp: float
    n_hba: int
    n_hbd: int
    # label
    is_true_binder: Optional[bool] = None  # 1 = experimentally validated binder

    FEATURE_COLS = [
        "docking_score", "num_hbonds", "steric_complementarity",
        "pocket_volume", "pocket_sasa",
        "mw", "logp", "n_hba", "n_hbd",
    ]

    def to_vector(self) -> np.ndarray:
        return np.array([getattr(self, c) for c in self.FEATURE_COLS])


def build_pose_dataset(poses: List[PoseFeatures]) -> pd.DataFrame:
    rows = [asdict(p) for p in poses]
    df = pd.DataFrame(rows)
    df["feature_vector"] = [p.to_vector() for p in poses]
    return df


def leave_program_out_cv(df: pd.DataFrame, n_programs: int = 2,
                         seed: int = 42) -> Dict[str, float]:
    """
    Leave-program-out evaluation to prevent program-specific leakage.

    Parameters
    ----------
    df : pose dataset with 'program' and 'is_true_binder' columns
    n_programs : number of programs to hold out per fold (default 2)

    Returns
    -------
    metrics over all held-out programs pooled
    """
    from sklearn.ensemble import GradientBoostingClassifier
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import roc_auc_score, f1_score

    df = df[df["is_true_binder"].notna()].copy()
    programs = sorted(df["program"].unique())
    if len(programs) < 3:
        logger.warning("Need >= 3 programs for leave-program-out; "
                       "falling back to group K-fold")

    gkf = GroupKFold(n_splits=min(len(programs), n_programs + 1))
    aucs, f1s = [], []
    for tr_idx, te_idx in gkf.split(df, groups=df["program"]):
        X_tr = np.vstack(df.iloc[tr_idx]["feature_vector"].values).astype(float)
        y_tr = df.iloc[tr_idx]["is_true_binder"].astype(int).values
        X_te = np.vstack(df.iloc[te_idx]["feature_vector"].values).astype(float)
        y_te = df.iloc[te_idx]["is_true_binder"].astype(int).values
        clf = GradientBoostingClassifier(n_estimators=100, random_state=seed)
        clf.fit(X_tr, y_tr)
        prob = clf.predict_proba(X_te)[:, 1]
        aucs.append(roc_auc_score(y_te, prob))
        f1s.append(f1_score(y_te, clf.predict(X_te), zero_division=0))

    return {"auroc": float(np.mean(aucs)), "f1": float(np.mean(f1s)),
            "n_folds": len(aucs)}


def calibration_curve_scores(y_true: np.ndarray, y_prob: np.ndarray,
                              n_bins: int = 10) -> Dict[str, float]:
    """
    Reliability metrics (ECE, Brier) for false-positive prediction.

    A well-calibrated FP detector has LOW ECE and LOW Brier (both are error
    quantities).

    ECE (standard, frequency-weighted):
        ECE = (1/N) * sum_b n_b * |meanconf_b - fracpos_b|
    where bin b partitions predicted probabilities over [0, 1], n_b is the
    number of samples in the bin, meanconf_b the mean predicted probability
    in the bin, and fracpos_b the observed positive fraction in the bin.

    We bin manually (rather than relying on sklearn's calibration_curve,
    which does not return per-bin sample counts) so the ECE is correctly
    weighted by bin mass.
    """
    y_true = np.asarray(y_true, dtype=int)
    y_prob = np.asarray(y_prob, dtype=float)
    n = len(y_prob)
    if n == 0:
        return {"ece": float("nan"), "brier": float("nan")}

    binned = np.clip(np.digitize(y_prob, np.linspace(0.0, 1.0, n_bins + 1)[1:]) - 1,
                     0, n_bins - 1)
    ece = 0.0
    for b in range(n_bins):
        sel = binned == b
        n_b = int(sel.sum())
        if n_b == 0:
            continue
        fracpos = float(y_true[sel].mean())
        meanconf = float(y_prob[sel].mean())
        ece += (n_b / n) * abs(meanconf - fracpos)
    brier = float(np.mean((y_prob - y_true) ** 2))
    return {"ece": float(ece), "brier": brier}
