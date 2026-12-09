"""
Project 10 -- state-landscape validation + bootstrap uncertainty.

Pure, testable functions (no data loading) that support two P10 open items:

  1. *5-state validation.* Does KMeans with 5 clusters sit at the right
     scale for the CCLE expression landscape? Two standard diagnostics:
       - silhouette curve over k (higher = tighter/better-separated)
       - gap statistic (Tibshirani & Hastie 2001) over k
     Neither "proves" the 5-state choice (the choice is also driven by the
     biology of the regulator ranking), but they report where the data's
     own geometry prefers a k, so the 5 is either confirmed or honestly
     flagged.

  2. *Bootstrap uncertainty on the state-separation ranking.* The main P10
     finding is a ranking of RPPA regulators by one-vs-rest state
     separation. That ranking is only as stable as the cell-line sample.
     `bootstrap_rank_stability` resamples cell lines, refits the states,
     reranks, and reports each regulator's rank CI + top-k inclusion
     frequency.

All functions are deterministic for a fixed seed and take plain
ndarrays / DataFrames, so they unit-test on synthetic data without the
CCLE files.
"""

from __future__ import annotations

import logging
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

logger = logging.getLogger(__name__)


def _kmeans_labels(X: np.ndarray, k: int, seed: int = 42) -> np.ndarray:
    km = KMeans(n_clusters=k, n_init=10, random_state=seed)
    return km.fit_predict(X)


def kmeans_silhouette_curve(
    X: np.ndarray,
    k_range: Sequence[int],
    seed: int = 42,
) -> Dict[int, float]:
    """Mean KMeans silhouette per k, computed on the (scaled) input space."""
    sc = StandardScaler().fit(X)
    Z = sc.transform(X)
    out: Dict[int, float] = {}
    for k in k_range:
        if k < 2:
            continue
        if k >= len(Z):
            continue
        labels = _kmeans_labels(Z, k, seed)
        if len(np.unique(labels)) < 2:
            out[int(k)] = float("nan")
            continue
        out[int(k)] = float(silhouette_score(Z, labels))
    return out


def _mean_within_cluster_sqdist(X: np.ndarray, labels: np.ndarray,
                                centers: np.ndarray) -> float:
    d2 = ((X[:, None, :] - centers[None, :, :]) ** 2).sum(axis=2)
    return float(d2[np.arange(len(X)), labels].mean())


def gap_statistic(
    X: np.ndarray,
    k_range: Sequence[int],
    n_ref: int = 20,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Tibshirani & Hastie gap statistic on the (scaled) input.

    Returns a dict with:
      "gap": {k: gap}, "se_ref": {k: std of the reference D},
      "d_data": {k: mean within-cluster sq dist on the data},
      "recommended_k": the smallest k with gap[k] < gap[k+1] - se[k+1]
                      (falls back to the largest-gap k if none qualify).
    """
    rng = np.random.default_rng(seed)
    sc = StandardScaler().fit(X)
    Z = sc.transform(X)
    n = len(Z)

    lo = Z.min(axis=0)
    hi = Z.max(axis=0)

    gap: Dict[int, float] = {}
    se: Dict[int, float] = {}
    d_data: Dict[int, float] = {}
    for k in k_range:
        if k < 2 or k >= n:
            continue
        km = KMeans(n_clusters=k, n_init=10, random_state=seed)
        labels = km.fit_predict(Z)
        d_data[int(k)] = _mean_within_cluster_sqdist(Z, labels, km.cluster_centers_)

        ref_ds = []
        for _ in range(n_ref):
            # uniform reference over the per-coordinate data range
            Zr = rng.uniform(lo, hi, size=(n, Z.shape[1]))
            kmr = KMeans(n_clusters=k, n_init=10,
                         random_state=int(rng.integers(0, 10_000_000)))
            lr = kmr.fit_predict(Zr)
            ref_ds.append(_mean_within_cluster_sqdist(Zr, lr, kmr.cluster_centers_))
        mean_ref = float(np.mean(ref_ds))
        se_ref = float(np.std(ref_ds))
        # gap = log(mean_ref) - log(D_data)
        gap[int(k)] = float(np.log(max(mean_ref, 1e-12)) - np.log(max(d_data[int(k)], 1e-12)))
        se[int(k)] = se_ref

    ks = sorted(gap.keys())
    recommended = None
    for i in range(len(ks) - 1):
        k, kn = ks[i], ks[i + 1]
        if gap[k] < gap[kn] - se.get(kn, 0.0):
            recommended = k
            break
    if recommended is None:
        # fallback: k with the largest gap
        recommended = max(ks, key=lambda k: gap[k])

    return {"gap": gap, "se_ref": se, "d_data": d_data,
            "recommended_k": int(recommended)}


def _regulator_pmin(reg: pd.DataFrame, labels: np.ndarray,
                    n_states: int) -> Dict[str, float]:
    """Per-regulator one-vs-rest minimum Mann-Whitney p (mirrors the
    landscape runner's ranking criterion)."""
    from scipy import stats

    out: Dict[str, float] = {}
    for col in reg.columns:
        x = reg[col]
        if x.nunique() <= 1:
            out[col] = 1.0
            continue
        mask = ~x.isna().values
        if mask.sum() < 10:
            out[col] = 1.0
            continue
        vals = x.values[mask]
        lab = labels[mask]
        p = 1.0
        for s in range(n_states):
            a = vals[lab == s]
            b = vals[lab != s]
            if len(a) < 3 or len(b) < 3:
                continue
            try:
                _, pv = stats.mannwhitneyu(a, b)
                p = min(p, float(pv))
            except ValueError:
                continue
        out[col] = p
    return out


def bootstrap_rank_stability(
    expr: np.ndarray,
    reg: pd.DataFrame,
    n_states: int,
    n_boot: int = 200,
    seed: int = 42,
) -> pd.DataFrame:
    """
    Bootstrap the regulator state-separation ranking.

    `expr` is (N_cell, G_gene); `reg` is (N_cell, R_regulator) aligned row-
    to-row with expr. Each bootstrap resamples the N rows with replacement,
    refits `n_states` KMeans states on the resampled expression, computes the
    one-vs-rest Mann-Whitney p-value per regulator, and records each
    regulator's *rank* (0 = most separating). Returns a DataFrame indexed by
    regulator with:
      rank_med, rank_lo, rank_hi   (median + 2.5/97.5 percentile bootstrap ranks)
      top5_freq                    (fraction of bootstraps where the regulator
                                    is in the top 5)
      n_valid                        (number of bootstraps it was ranked in)
    """
    n = len(expr)
    rng = np.random.default_rng(seed)
    expr_scaled = StandardScaler().fit_transform(expr)

    ranks: Dict[str, List[int]] = {c: [] for c in reg.columns}
    top5_hits: Dict[str, int] = {c: 0 for c in reg.columns}

    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        e = expr_scaled[idx]
        labels = _kmeans_labels(e, n_states, seed=42)
        r = reg.iloc[idx].reset_index(drop=True)

        pmin = _regulator_pmin(r, labels, n_states)
        order = sorted(pmin, key=pmin.get)
        top5 = set(order[:5])
        for rk, col in enumerate(order):
            ranks[col].append(rk)
            if col in top5:
                top5_hits[col] += 1

    rows = []
    for col in reg.columns:
        r = np.array(ranks[col], dtype=float)
        valid = ~np.isnan(r)
        rows.append({
            "regulator": col,
            "rank_med": float(np.median(r[valid])) if valid.any() else np.nan,
            "rank_lo": float(np.quantile(r[valid], 0.025)) if valid.any() else np.nan,
            "rank_hi": float(np.quantile(r[valid], 0.975)) if valid.any() else np.nan,
            "top5_freq": float(top5_hits[col] / n_boot),
            "n_valid": int(valid.sum()),
        })
    out = pd.DataFrame(rows).sort_values("rank_med").reset_index(drop=True)
    return out


def silhouette_bootstrap(
    X: np.ndarray,
    k: int,
    n_boot: int = 200,
    seed: int = 42,
) -> Dict[str, float]:
    """
    Bootstrap CI on the mean silhouette of a fixed-k KMeans landscape.

    Resamples rows with replacement, refits k states on the resample, and
    records the mean silhouette. Returns point estimate + 95% CI.
    """
    rng = np.random.default_rng(seed)
    n = len(X)
    sc = StandardScaler().fit(X)
    Z = sc.transform(X)
    labels0 = _kmeans_labels(Z, k, seed)
    point = float(silhouette_score(Z, labels0))

    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        Zb = Z[idx]
        lb = _kmeans_labels(Zb, k, seed)
        if len(np.unique(lb)) < 2:
            continue
        vals.append(silhouette_score(Zb, lb))
    lo, hi = np.quantile(vals, [0.025, 0.975]) if vals else (np.nan, np.nan)
    return {"point": point, "ci_lo": float(lo), "ci_hi": float(hi),
            "n_boot": n_boot, "k": int(k)}
