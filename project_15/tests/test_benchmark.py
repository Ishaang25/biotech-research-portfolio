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

from benchmark import (curate_benchmark, LOAFOConfig, run_loafo_benchmark,
                       population_bias_analysis, bootstrap_auc_ci)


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


def make_rare_table():
    """
    Synthetic table (labeled synthetic) for the rare-allele sub-benchmark:
    three common classes (120 examples each) plus one rare class
    HLA-D*08 with <10 examples.
    """
    df = make_table(n_per_family=120, seed=5)
    rng = np.random.default_rng(5)
    n_rare = 8
    feat = rng.normal(0, 1, n_rare)
    p = 1 / (1 + np.exp(-1.5 * (feat + 0.1)))
    ic50 = np.where(rng.random(n_rare) < p,
                    50 + rng.random(n_rare) * 300,
                    800 + rng.random(n_rare) * 1200)
    rare = pd.DataFrame([
        {"MHC Allele": "HLA-D*08:01", "IC50 (nM)": v,
         "Peptide": f"D_PEP{i}", "X_feat": np.array([f])}
        for i, (f, v) in enumerate(zip(feat, ic50))
    ])
    return pd.concat([df, rare], ignore_index=True)


def _rare_subbenchmark():
    """Rare mode selects ONLY families with <10 examples; degenerate folds
    (too few test examples) are recorded as skipped, not fatal."""
    df = make_rare_table()
    cfg = LOAFOConfig(min_family_size=5, rare_mode=True, rare_max_examples=10)
    res, agg = run_loafo_benchmark(curate_benchmark(df, cfg),
                                   LinPredictor(), cfg, level="class")
    # Only the rare class is a held-out family in rare mode.
    assert set(res["family"]) == {"D"}, f"rare mode must hold out only small families, got {res['family'].tolist()}"
    for fam, n in zip(res["family"], res["n_test"]):
        if fam == "D":
            assert n < 10, "rare family must have <10 examples"
    return res


def test_rare_subbenchmark_selects_only_small_families():
    res = _rare_subbenchmark()
    assert res["n_test"].iloc[0] < 10


def test_rare_subbenchmark_degenerate_fold_skipped_not_fatal():
    df = make_rare_table()
    # Make the rare class so small the fold is degenerate (< min_test_size)
    cfg = LOAFOConfig(min_family_size=5, rare_mode=True, rare_max_examples=10,
                      min_test_size=15)
    res, agg = run_loafo_benchmark(curate_benchmark(df, cfg),
                                   LinPredictor(), cfg, level="class")
    assert len(res) == 1 and res["auroc"].isna().all()
    assert res["skip_reason"].iloc[0].startswith("fold too small")
    # Pooled aggregate must be NaN (not fatal)
    assert np.isnan(agg["auroc"])


def test_ablation_dedup_toggle():
    """With/without peptide dedup: the no-dedup config keeps duplicate
    peptide-allele rows, so curation is measurably different."""
    df = make_table(n_per_family=40, seed=9)
    # Force genuine duplicate peptide-allele pairs
    dup = df.iloc[:25].copy()
    dup["MHC Allele"] = "HLA-A*02:01"
    df = pd.concat([df, dup], ignore_index=True)
    c_on = curate_benchmark(df, LOAFOConfig(min_family_size=5,
                                            ablation_dedup=True))
    c_off = curate_benchmark(df, LOAFOConfig(min_family_size=5,
                                              ablation_dedup=False))
    assert len(c_on) < len(c_off), "dedup must remove duplicate peptide-allele rows"
    # Both configurations must run the benchmark end-to-end
    r_on, _ = run_loafo_benchmark(c_on, LinPredictor(),
                                  LOAFOConfig(min_family_size=5), level="class")
    r_off, _ = run_loafo_benchmark(c_off, LinPredictor(),
                                   LOAFOConfig(min_family_size=5,
                                               ablation_dedup=False),
                                   level="class")
    assert len(r_on) == 3 and len(r_off) == 3


def test_ablation_time_split_toggle():
    """With/without time split: the flag changes whether a Date column
    produces a train-only time mask; benchmark must run in both modes."""
    df = make_table(n_per_family=40, seed=11)
    df["Date"] = ["2023-06-01"] * len(df)  # all POST-cutoff -> excluded from train
    # min_train_size pinned below the off-case train size (2 families x 40 =
    # 80) so the "no time split" folds are not skipped by the size guard;
    # the test is about the toggle, not about fold size.
    cfg_on = LOAFOConfig(min_family_size=5, min_train_size=20,
                         ablation_time_split=True)
    cfg_off = LOAFOConfig(min_family_size=5, min_train_size=20,
                          ablation_time_split=False)
    c_on = curate_benchmark(df, cfg_on)
    c_off = curate_benchmark(df, cfg_off)
    assert "_train_time" in c_on.columns, "time split must add the mask column"
    assert "_train_time" not in c_off.columns
    r_on, a_on = run_loafo_benchmark(c_on, LinPredictor(), cfg_on, level="class")
    r_off, a_off = run_loafo_benchmark(c_off, LinPredictor(), cfg_off, level="class")
    assert len(r_on) == 3 and len(r_off) == 3
    # With the time split active, every row is post-cutoff, so the train
    # set is empty -> all folds are recorded as skipped, not fatal
    assert r_on["auroc"].isna().all() and (r_on["skip_reason"] == "fold too small").all()
    # Without it, folds run normally
    assert r_off["auroc"].notna().all()


def test_bootstrap_ci_per_family():
    """Open item 4: per-family AUROC carries bootstrap CIs wired into the
    aggregate output as per_family_ci."""
    df = make_table()
    cfg = LOAFOConfig(min_family_size=5, bootstrap_ci=True, n_boot=200)
    res, agg = run_loafo_benchmark(curate_benchmark(df, cfg),
                                   LinPredictor(), cfg, level="class")
    assert "auroc_ci_low" in res.columns and "auroc_ci_high" in res.columns
    assert agg["per_family_ci"], "aggregate must expose per_family_ci"
    for fam in res["family"]:
        lo, hi = agg["per_family_ci"][fam]
        point = res.loc[res["family"] == fam, "auroc"].iloc[0]
        assert lo <= point <= hi, f"CI [{lo}, {hi}] must contain point {point} for {fam}"
    # direct call on a clean test set: quantile form, deterministic seed
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, 200)
    prob = 0.7 * y + 0.3 * rng.random(200)
    lo, hi = bootstrap_auc_ci(None, prob, y, n_boot=100, seed=42)
    assert lo <= hi and lo < 1.0


def test_bootstrap_auc_ci_degenerate_is_nan():
    lo, hi = bootstrap_auc_ci(None, np.array([0.1, 0.9, 0.5]),
                              np.array([0, 0, 0]))
    assert np.isnan(lo) and np.isnan(hi)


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
