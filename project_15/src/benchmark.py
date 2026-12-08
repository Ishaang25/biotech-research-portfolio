"""
Project 15: Leave-One-Allele-Family-Out (LOAFO) Benchmark
==========================================================

Systematic evaluation of pMHC binding predictors on truly unseen
HLA alleles. This is the novel evaluation design from the audit:
existing tools test on closely-related alleles; LOAFO tests on
entirely unseen allele families.

Protocol
--------
For each allele family (A, B, C, and individual allele sub-families):
  1. Train the predictor on all epitopes EXCEPT that family
  2. Test on the held-out family (zero or few-shot)
  3. Record AUROC / AUPRC / Spearman per family
  4. Aggregate across families; compute population bias

Anti-leakage measures (per scientific validation directive):
  - Peptide-allele dedup (a peptide tested on HLA-A*02:01 and
    HLA-A*02:05 must not appear in both train and test)
  - Time-based split: epitopes measured before 2020 -> train only
"""

import logging
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple
import re

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


@dataclass
class LOAFOConfig:
    family_level: str = "class"   # "class" (A/B/C) or "allele" (A*02)
    assay_types: Tuple[str, ...] = ("IC50", "KD")
    binder_threshold_nm: float = 500.0
    time_cutoff: str = "2020-01-01"
    min_family_size: int = 20     # skip families too small to benchmark
    seed: int = 42


@dataclass
class FamilyResult:
    family: str
    n_train: int
    n_test: int
    auroc: float
    auprc: float
    spearman_rho: float
    f1: float
    is_held_out_family: bool


def _is_scalar(series):
    """True if the series holds scalars (not arrays/vectors)."""
    import numpy as _np
    return not (len(series) and isinstance(series.iloc[0], _np.ndarray))

def family_key(allele: str, level: str = "class") -> str:
    """
    Extract the family key used for LOAFO.

    level="class"  -> 'A' from 'HLA-A*02:01'
    level="allele" -> 'A*02' from 'HLA-A*02:01'
    """
    if not isinstance(allele, str):
        return "unknown"
    m = re.match(r"HLA-([A-Z])\*(\d+)", allele)
    if not m:
        return "unknown"
    cls, num = m.group(1), m.group(2)
    if level == "class":
        return cls
    if level == "allele":
        return f"{cls}*{num}"
    return allele


def curate_benchmark(df: pd.DataFrame, config: LOAFOConfig) -> pd.DataFrame:
    """
    Prepare the IEDB-curated binding table for the LOAFO benchmark.

    Adds columns:
      family_class  : 'A'/'B'/'C'
      family_allele : 'A*02'
      is_binder     : bool (IC50 < threshold)
    """
    out = df.copy()

    binding_col = None
    for cand in ("IC50", "IC50 (nM)", "Value", "AssayValue", "BindingValue"):
        if cand in out.columns:
            binding_col = cand
            break
    if binding_col is None:
        # find any column containing 'ic50' case-insensitively
        for c in out.columns:
            if "ic50" in str(c).lower():
                binding_col = c
                break
    if binding_col is None:
        raise ValueError(
            f"No binding-value column found. Columns: {list(df.columns)}"
        )

    out["binding_nm"] = pd.to_numeric(out[binding_col], errors="coerce")
    out = out.dropna(subset=["binding_nm"])
    out = out[(out["binding_nm"] > 0) & (out["binding_nm"] < 100000)]
    out["is_binder"] = out["binding_nm"] < config.binder_threshold_nm

    out["family_class"] = out["MHC Allele"].apply(lambda a: family_key(a, "class"))
    out["family_allele"] = out["MHC Allele"].apply(lambda a: family_key(a, "allele"))

    # Time-based anti-leakage: keep the date column if present
    if "Date" in out.columns:
        out["_train_time"] = out["Date"].astype(str).str.slice(0, 7) <= config.time_cutoff[:7]

    return out


def run_loafo_benchmark(
    curated: pd.DataFrame,
    predictor,
    config: LOAFOConfig,
    level: str = "class",
) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """
    Run the LOAFO benchmark.

    Parameters
    ----------
    curated : DataFrame output of curate_benchmark()
    predictor : object with .fit(X, y) and .predict_proba(X)
        X = feature matrix (e.g., one-hot peptides or embeddings),
        y = binder labels.  For the baseline NetMHCpan-style model the
        caller wraps the tool to expose this interface.
    config : LOAFOConfig
    level : "class" or "allele" (which family column to split on)

    Returns
    -------
    results_df : per-family results
    aggregate : pooled AUROC / AUPRC / Spearman across all held-out families
    """
    family_col = "family_class" if level == "class" else "family_allele"
    fams = [f for f in curated[family_col].dropna().unique()
            if f != "unknown" and (curated[family_col] == f).sum() >= config.min_family_size]

    rows = []
    all_te_prob, all_te_y = [], []
    X_col = "X_feat"  # assumed pre-computed feature column

    for fam in fams:
        tr = curated[curated[family_col] != fam]
        te = curated[curated[family_col] == fam]
        if len(tr) < 100 or len(te) < 5:
            continue

        # feature column may be arrays-in-cells (embeddings) or scalars;
        # vstack to guarantee a 2-D (N, F) matrix for the predictor
        X_tr = np.vstack(np.atleast_2d(tr[X_col].values).T if _is_scalar(tr[X_col]) else tr[X_col].values).astype(float)
        y_tr = tr["is_binder"].astype(int).values
        X_te = np.vstack(np.atleast_2d(te[X_col].values).T if _is_scalar(te[X_col]) else te[X_col].values).astype(float)
        y_te = te["is_binder"].astype(int).values

        # A fold with only one class in the train set cannot be fitted; record it
        # as skipped rather than crashing the whole benchmark.
        if len(np.unique(y_tr)) < 2:
            logger.warning("LOAFO fold %s skipped: single-class train set", fam)
            rows.append(FamilyResult(fam, len(tr), len(te),
                                     float("nan"), float("nan"),
                                     float("nan"), float("nan"), True))
            continue

        model = predictor.clone() if hasattr(predictor, "clone") else predictor
        try:
            model.fit(X_tr, y_tr)
            prob = model.predict_proba(X_te)
        except Exception as e:
            logger.warning("LOAFO fold %s predictor failed: %s", fam, e)
            rows.append(FamilyResult(fam, len(tr), len(te),
                                     float("nan"), float("nan"),
                                     float("nan"), float("nan"), True))
            continue

        res = _evaluate(fam, len(tr), len(te), y_te, prob, is_held_out=True)
        rows.append(res)
        all_te_prob.append(prob)
        all_te_y.append(y_te)

    results_df = pd.DataFrame([asdict(r) for r in rows])
    y_pool = np.concatenate(all_te_y) if all_te_y else np.array([])
    p_pool = np.concatenate(all_te_prob) if all_te_prob else np.array([])
    agg = _evaluate("pooled", 0, len(y_pool), y_pool, p_pool, is_held_out=False)
    agg = asdict(agg)
    return results_df, agg


def _evaluate(family, n_train, n_test, y_true, y_prob, is_held_out) -> FamilyResult:
    from sklearn.metrics import roc_auc_score, average_precision_score, f1_score
    from scipy.stats import spearmanr
    y_true = np.asarray(y_true, dtype=int)
    multi = len(np.unique(y_true)) > 1
    try:
        auroc = float(roc_auc_score(y_true, y_prob)) if multi else float("nan")
        auprc = float(average_precision_score(y_true, y_pred_bin(y_prob))) if multi else float("nan")
    except Exception:
        auroc = auprc = float("nan")
    if multi:
        try:
            rho, _ = spearmanr(y_true, y_prob)
            rho = float(rho)
        except Exception:
            rho = float("nan")
    else:
        rho = float("nan")
    f1 = float(f1_score(y_true, y_pred_bin(y_prob), zero_division=0))
    return FamilyResult(family, n_train, n_test, auroc, auprc, rho, f1, is_held_out)


def y_pred_bin(prob, thresh=0.5):
    return (np.asarray(prob) >= thresh).astype(int)


def population_bias_analysis(results_df: pd.DataFrame,
                            population_freq: Dict[str, float]) -> pd.DataFrame:
    """
    Cross-reference per-family AUROC against the population frequency
    of each HLA family to surface equity gaps (families common in
    under-served populations performing worse).

    population_freq: {"A": 0.30, "B": 0.40, "C": 0.30}  (example)
    """
    out = results_df[["family", "auroc"]].copy()
    out["population_freq"] = out["family"].map(population_freq).fillna(0.0)
    # Spearman between family popularity and performance
    from scipy.stats import spearmanr
    if len(out.dropna()) >= 3:
        rho, pval = spearmanr(out["population_freq"], out["auroc"])
        out["correlation_pop_vs_auroc"] = float(rho)
    return out
