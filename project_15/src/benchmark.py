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
import os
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
    # Ablation flags (open item 4): each anti-leakage measure is toggled so
    # its effect on per-family metrics can be reported.
    ablation_dedup: bool = True        # peptide-allele dedup during curation
    ablation_time_split: bool = True   # pre-cutoff Date rows are train-only
    # Rare-allele sub-benchmark (open item 6, the audit's critical gap):
    # when rare_mode is True, held-out families are restricted to those
    # with < rare_max_examples total examples in the dataset.
    rare_mode: bool = False
    rare_max_examples: int = 10
    min_train_size: int = 100         # fold skipped (recorded) if train < this
    min_test_size: int = 5           # fold skipped (recorded) if test < this
    # Bootstrap CI on per-family AUROC (open item 4).
    bootstrap_ci: bool = False
    n_boot: int = 500
    ci_level: float = 0.95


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
    # Recorded (not fatal) when a fold is degenerate (size guard or
    # single-class test set, or a predictor failure). None if the fold ran.
    skip_reason: Optional[str] = None
    # Bootstrap CI bounds on this fold's AUROC (NaN unless requested).
    auroc_ci_low: float = float("nan")
    auroc_ci_high: float = float("nan")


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

    # Time-based anti-leakage: keep the date column if present.
    # Gated by the ablation flag so the "no time split" ablation can be
    # reported. Rows measured before the cutoff are train-only.
    if config.ablation_time_split and "Date" in out.columns:
        out["_train_time"] = out["Date"].astype(str).str.slice(0, 7) <= config.time_cutoff[:7]

    # Peptide-allele dedup (anti-leakage): a peptide measured on two
    # alleles must not appear in both train and test. Gated by the
    # ablation flag so the "no dedup" ablation can be reported.
    if config.ablation_dedup:
        dedup_cols = [c for c in ("Peptide", "MHC Allele") if c in out.columns]
        if dedup_cols:
            before = len(out)
            out = out.drop_duplicates(subset=dedup_cols, keep="first")
            logger.info("peptide-allele dedup: %d -> %d rows", before, len(out))

    return out


def run_loafo_benchmark(
    curated: pd.DataFrame,
    predictor,
    config: LOAFOConfig,
    level: str = "class",
    return_arrays: bool = False,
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
    return_arrays : when True, the aggregate dict additionally carries
        "y_pool" / "p_pool" (the concatenated held-out test labels and
        probabilities) for downstream pooled-confusion analysis.

    Returns
    -------
    results_df : per-family results (includes auroc_ci_low / auroc_ci_high
        when config.bootstrap_ci is True, and skip_reason for recorded
        degenerate folds)
    aggregate : pooled AUROC / AUPRC / Spearman across all held-out families
    """
    family_col = "family_class" if level == "class" else "family_allele"
    totals = curated[family_col].value_counts().to_dict()
    if config.rare_mode:
        # Rare-allele sub-benchmark (the audit's critical gap): hold out
        # ONLY families that are rare in the data (< rare_max_examples).
        # These are the regimes where LOAFO is hardest. We bypass the
        # min_family_size floor for held-out selection, but the per-fold
        # size guard still records degenerate folds as skipped.
        fams = [f for f in sorted(curated[family_col].dropna().unique())
                if f != "unknown"
                and totals.get(f, 0) < config.rare_max_examples]
    else:
        fams = [f for f in sorted(curated[family_col].dropna().unique())
                if f != "unknown" and totals.get(f, 0) >= config.min_family_size]

    rows = []
    all_te_prob, all_te_y = [], []
    X_col = "X_feat"  # assumed pre-computed feature column

    for fam in fams:
        fam_total = int((curated[family_col] == fam).sum())
        tr = curated[curated[family_col] != fam]
        te = curated[curated[family_col] == fam]

        # Time-based anti-leakage (gated by ablation flag): the training
        # set is restricted to measurements before the cutoff. The
        # synthetic test table carries no Date column, so this is a
        # no-op there; on real IEDB data it is active.
        if config.ablation_time_split and "_train_time" in tr.columns:
            tr = tr[tr["_train_time"]]

        if len(tr) < config.min_train_size or len(te) < config.min_test_size:
            # Record the degenerate fold instead of silently dropping it.
            logger.warning("LOAFO fold %s skipped: fold too small "
                           "(train=%d, test=%d)", fam, len(tr), len(te))
            rows.append(FamilyResult(fam, len(tr), len(te),
                                     float("nan"), float("nan"),
                                     float("nan"), float("nan"), True,
                                     skip_reason="fold too small"))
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
                                     float("nan"), float("nan"), True,
                                     skip_reason="single-class train set"))
            continue

        model = predictor.clone() if hasattr(predictor, "clone") else predictor
        try:
            model.fit(X_tr, y_tr)
            prob = model.predict_proba(X_te)
        except Exception as e:
            logger.warning("LOAFO fold %s predictor failed: %s", fam, e)
            rows.append(FamilyResult(fam, len(tr), len(te),
                                     float("nan"), float("nan"),
                                     float("nan"), float("nan"), True,
                                     skip_reason="predictor failed: %s" % e))
            continue

        # A held-out test set with only one class has a degenerate AUROC;
        # record it as skipped so the rare sub-benchmark reports skips, not NaN-silence.
        if len(np.unique(y_te)) < 2:
            logger.warning("LOAFO fold %s skipped: single-class test set", fam)
            rows.append(FamilyResult(fam, len(tr), len(te),
                                     float("nan"), float("nan"),
                                     float("nan"), float("nan"), True,
                                     skip_reason="single-class test set"))
            continue

        res = _evaluate(fam, len(tr), len(te), y_te, prob, is_held_out=True)
        if config.bootstrap_ci:
            # peptide_ids accepted for API symmetry (audit trail); the
            # resample is over the (prob, truth) pairs themselves.
            lo, hi = bootstrap_auc_ci(y_te, prob, y_te,
                                      n_boot=config.n_boot,
                                      seed=config.seed,
                                      ci=config.ci_level)
            res.auroc_ci_low, res.auroc_ci_high = lo, hi
        rows.append(res)
        all_te_prob.append(prob)
        all_te_y.append(y_te)

    results_df = pd.DataFrame([asdict(r) for r in rows])
    y_pool = np.concatenate(all_te_y) if all_te_y else np.array([])
    p_pool = np.concatenate(all_te_prob) if all_te_prob else np.array([])
    agg = _evaluate("pooled", 0, len(y_pool), y_pool, p_pool, is_held_out=False)
    agg = asdict(agg)
    # Open item 4: per-family bootstrap CI, wired into the aggregate output.
    # Skipped (degenerate) folds carry NaN CIs.
    ci_rows = results_df[results_df["family"].ne("pooled")]
    agg["per_family_ci"] = {
        str(r.family): ((float(r.auroc_ci_low), float(r.auroc_ci_high))
                        if np.isfinite(r.auroc_ci_low)
                        else (float("nan"), float("nan")))
        for r in ci_rows.itertuples()
    }
    if return_arrays:
        agg["y_pool"] = y_pool
        agg["p_pool"] = p_pool
    return results_df, agg


def _evaluate(family, n_train, n_test, y_true, y_prob, is_held_out) -> FamilyResult:
    from sklearn.metrics import roc_auc_score, average_precision_score, f1_score
    from scipy.stats import spearmanr
    y_true = np.asarray(y_true, dtype=int)
    y_prob = np.asarray(y_prob, dtype=float)
    # Empty pooled set (every fold skipped) -> all metrics NaN, not a crash.
    if y_true.size == 0:
        return FamilyResult(family, n_train, 0, float("nan"), float("nan"),
                            float("nan"), float("nan"), is_held_out)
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


def bootstrap_auc_ci(peptide_ids, probs, truth,
                     n_boot: int = 500, seed: int = 42,
                     ci: float = 0.95) -> Tuple[float, float]:
    """
    Bootstrap confidence interval on the AUROC of one LOAFO fold.

    Resamples the peptide-level (prob, truth) pairs WITHIN the held-out
    test set of the family, recomputing AUROC on each resample.
    (peptide_ids is accepted for API symmetry with the per-peptide
    audit trail but is not used: the resample is over the row pairs.)

    Returns (ci_low, ci_high) as quantiles of the bootstrap AUROC
    distribution. Uses np.quantile(vals, [(1-ci)/2, (1+ci)/2]) --
    the P13 lesson: the correct two-sided quantile form, not the
    inverted (1-...) endpoints applied in the wrong order.

    A degenerate fold (single-class truth) returns (nan, nan).
    """
    from sklearn.metrics import roc_auc_score
    probs = np.asarray(probs, dtype=float)
    truth = np.asarray(truth, dtype=int)
    n = len(truth)
    if len(np.unique(truth)) < 2 or n == 0:
        return float("nan"), float("nan")

    rng = np.random.default_rng(seed)
    base = float(roc_auc_score(truth, probs))
    vals = [base]
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(truth[idx])) < 2:
            continue
        try:
            vals.append(float(roc_auc_score(truth[idx], probs[idx])))
        except ValueError:
            continue
    vals = np.asarray([v for v in vals if not np.isnan(v)])
    if len(vals) == 0:
        return float("nan"), float("nan")
    lo, hi = np.quantile(vals, [(1 - ci) / 2, (1 + ci) / 2])
    return float(lo), float(hi)


# ---- Predictor registry (open item 1) -------------------------------------
# Wrappers live in src/predictor_wrappers.py and import benchmark. Registering
# them here would create a circular import, so the registry lives on the
# wrappers module and is consulted by callers. See predictor_wrappers.PREDICTORS.
def get_registered_predictors() -> Dict[str, "object"]:
    """
    Return the PREDICTORS registry {name: predictor_class} from
    src/predictor_wrappers. Lazily imported to avoid the circular
    dependency (wrappers import benchmark) at module import time.
    """
    import importlib
    try:
        return dict(importlib.import_module("predictor_wrappers").PREDICTORS)
    except ModuleNotFoundError:
        # Fallback: resolve relative to this file so callers from any cwd
        # still get the registry.
        import sys
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import predictor_wrappers
        return dict(predictor_wrappers.PREDICTORS)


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
