"""
Project 15 — Leave-One-Allele-Family-Out (LOAFO) benchmark tests.

Two scenarios:
  1. Realistic: every HLA class (A/B/C) has binders -> per-family + pooled
     AUROC/AUPRC/F1, and population-bias analysis all run.
  2. Degenerate: one class has no binders -> that fold is recorded as skipped
     (NaN metrics), the benchmark does not crash.

No IEDB data needed: a synthetic IEDB-like table exercises the harness.
"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from benchmark import curate_benchmark, LOAFOConfig, run_loafo_benchmark, population_bias_analysis


class LinPredictor:
    """Smallest predictor exposing the .fit(X,y)/.predict_proba(X) interface."""

    def __init__(self):
        self.m = LogisticRegression(max_iter=1000)

    def clone(self):
        return LinPredictor()

    def fit(self, X, y):
        self.m.fit(X, y)
        return self

    def predict_proba(self, X):
        return self.m.predict_proba(X)[:, 1]


def make_table(n_per_family=120, seed=0, all_families_binds=True):
    rng = np.random.default_rng(seed)
    fams = ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*04:01"]
    rows = []
    for fam in fams:
        feat = rng.normal(0, 1, n_per_family)
        p = 1 / (1 + np.exp(-1.5 * (feat + 0.1)))
        if not all_families_binds and fam == "HLA-C*04:01":
            # No binders in this class -> single-class fold when held out
            p = np.zeros_like(p)
        ic50 = np.where(rng.random(n_per_family) < p,
                        50 + rng.random(n_per_family) * 300,
                        800 + rng.random(n_per_family) * 1200)
        for i, (f, v) in enumerate(zip(feat, ic50)):
            rows.append({"MHC Allele": fam, "IC50 (nM)": v,
                         "Peptide": f"{fam.split('*')[1]}_PEP{i}", "X_feat": np.array([f])})
    return pd.DataFrame(rows)


def _scenario1_realistic():
    """All three HLA classes have binders -> per-family + pooled metrics."""
    df = make_table(all_families_binds=True)
    cfg = LOAFOConfig(min_family_size=5)
    cur = curate_benchmark(df, cfg)
    res, agg = run_loafo_benchmark(cur, LinPredictor(), cfg, level="class")

    assert len(res) == 3, f"expected 3 class folds, got {len(res)}"
    assert res["auroc"].notna().all(), "all folds should have an AUROC"
    assert (res["auroc"] > 0.5).all(), f"per-family AUROC should beat chance: {res['auroc'].tolist()}"
    assert agg["auroc"] > 0.5, f"pooled AUROC should beat chance: {agg['auroc']}"
    bias = population_bias_analysis(res, {"A": 0.30, "B": 0.40, "C": 0.30})
    assert "correlation_pop_vs_auroc" in bias.columns or bias["population_freq"].notna().any()
    return res, agg


def _scenario2_degenerate():
    """One class has no binders -> that fold is skipped (NaN), not fatal."""
    df2 = make_table(all_families_binds=False, seed=1)
    cfg = LOAFOConfig(min_family_size=5)
    cur2 = curate_benchmark(df2, cfg)
    res2, agg2 = run_loafo_benchmark(cur2, LinPredictor(), cfg, level="class")
    skipped = res2[res2["auroc"].isna()]
    assert len(skipped) >= 1, "the no-binder class fold should be skipped (NaN)"
    return skipped


def test_loafo_realistic():
    _scenario1_realistic()


def test_loafo_degenerate_fold_skipped():
    _scenario2_degenerate()


def main():
    res, agg = _scenario1_realistic()
    print("Scenario 1 (realistic) PASS:")
    print(res[["family", "n_train", "n_test", "auroc", "auprc", "f1"]].round(3).to_string(index=False))
    print(f"  pooled AUROC = {agg['auroc']:.3f}\n")

    skipped = _scenario2_degenerate()
    print(f"Scenario 2 (degenerate) PASS: {len(skipped)} fold(s) skipped as expected, "
          f"benchmark did not crash.")

    print("\nALL P15 LOAFO BENCHMARK TESTS PASS")


if __name__ == "__main__":
    main()
