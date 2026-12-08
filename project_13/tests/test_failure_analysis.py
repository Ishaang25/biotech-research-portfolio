"""
Project 13 — OOD splits, failure taxonomy, failure-predictability tests.

All synthetic / dependency-free (no ESM-2 weights, no MMseqs2 binary).
"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np
import pandas as pd

from failure_analysis import (
    sequence_similarity, cluster_sequences_by_identity, create_ood_splits,
    build_failure_taxonomy, failure_predictability, redundancy_frac,
)


# --- 1. identity & clustering ------------------------------------------------

def test_identity_proxy():
    s1 = "MKTLLVAFGILVVLVLMNFKTQVHVLKGEV"
    s2 = s1  # identical
    s3 = "AAAABBBBCCCCDDDDEEEEFFFFGGGGHHHH"  # unrelated
    assert sequence_similarity(s1, s2) == 1.0
    assert sequence_similarity(s1, s3) < 0.3
    print("PASS: k-mer identity proxy (identical=1.0, unrelated<0.3)")


def test_clustering_groups_near_duplicates():
    base = "MKTVLQFASV" * 4
    seqs = {
        "dup_a": base,
        "dup_b": base + "A",            # near-identical
        "distinct": "GGGRRR" * 10,     # unrelated
    }
    clusters = cluster_sequences_by_identity(seqs, 0.5)
    flat = {sid: c for c, mems in clusters.items() for sid in mems}
    assert flat["dup_a"] == flat["dup_b"], "near-duplicates must share a cluster"
    assert flat["distinct"] != flat["dup_a"], "distinct protein in its own cluster"
    print("PASS: clustering groups near-duplicates, isolates distinct")


def test_ood_split_guarantee():
    # Two clear groups: 10 near-duplicate copies of A, 10 of B.
    fa = "MKLIFVASSV" * 5
    fb = "GQRTLPDWNK" * 5
    seqs = {f"A{i}": fa + "K" for i in range(10)}
    seqs.update({f"B{i}": fb + "D" for i in range(10)})
    train, test = create_ood_splits(seqs, ood_identity_cutoff=0.5,
                                    cluster_identity_cutoff=0.8, k=5,
                                    max_frac_test=0.5)
    assert len(train) and len(test), "both sides non-empty"
    assert not (set(train) & set(test)), "disjoint"
    # OOD guarantee: no test id similar (>= 0.5) to any train id
    worst = max(sequence_similarity(seqs[t], seqs[s], k=5)
                for t in test for s in train)
    assert worst < 0.5, f"OOD violated: max test-train similarity = {worst:.3f}"
    print(f"PASS: OOD split ({len(train)} train / {len(test)} test), "
          f"max test-train sim = {worst:.3f} < 0.5")


# --- 2. taxonomy ---------------------------------------------------------------

def test_taxonomy_categories():
    recs = pd.DataFrame({
        "sequence": [
            "MKT" + "GGG" * 20,                  # low complexity
            "MKA" * 100,                          # long-ish, not redundant
            "MKTLLVAFGILVVLVLMNFKTQVHVLKGEV",    # generic
            "MKTLLVAFGILVVLVLMNFKTQVHVLKGEV",    # near-dup of train
        ],
        "sequence_length": [63, 300, 27, 27],
        "gc_content": [0.0] * 4,
        "sequence_identity_to_train": [0.10, 0.10, 0.10, 0.95],
        "disorder_fraction": [0.1, 0.1, 0.1, 0.1],
        "error_metric": [0.1, 0.2, 0.3, 0.4],
    })
    out = build_failure_taxonomy(recs)
    cats = out["error_category"].tolist()
    assert cats[0] == "low_complexity", cats
    assert cats[3] == "leakage_risk", cats
    assert "ood" in cats, cats
    print(f"PASS: taxonomy assigns {set(cats)}")


# --- 3. failure predictability --------------------------------------------------

def test_predictability_finds_signal():
    rng = np.random.default_rng(7)
    n = 120
    length = rng.integers(100, 800, n)
    # Ground truth: long proteins fail (high error_metric)
    fails = length > 500
    metric = np.where(fails, 0.8 + 0.2 * rng.random(n), 0.05 + 0.1 * rng.random(n))
    recs = pd.DataFrame({
        "sequence": [("A" * 30 + "G" * 30) for _ in range(n)],
        "sequence_length": length,
        "disorder_fraction": rng.random(n) * 0.2,
        "gc_content": np.full(n, 0.4),
        "sequence_identity_to_train": rng.uniform(0.1, 0.4, n),
        "error_metric": metric,
    })
    out = failure_predictability(recs, failure_threshold=0.5, seed=0)
    assert out["auroc"] > 0.9, f"predictor should find the length signal: {out}"
    assert out["top_features"][0] == "sequence_length", out["top_features"]
    assert out["base_rate"] == float(fails.mean())
    print(f"PASS: failure-predictability AUROC={out['auroc']:.2f}, "
          f"top feature = {out['top_features'][0]}")


def test_predictability_no_signal():
    rng = np.random.default_rng(1)
    n = 120
    recs = pd.DataFrame({
        "sequence": [("A" * 30 + "G" * 30) for _ in range(n)],
        "sequence_length": rng.integers(200, 300, n),
        "disorder_fraction": rng.random(n) * 0.2,
        "gc_content": np.full(n, 0.4),
        "sequence_identity_to_train": rng.uniform(0.1, 0.4, n),
        # error unrelated to features -> predictor ~0.5 AUROC at best
        "error_metric": np.where(rng.random(n) < 0.5, 0.9, 0.1),
    })
    out = failure_predictability(recs, failure_threshold=0.5, seed=0)
    assert 0.3 <= out["auroc"] <= 0.7, f"no signal -> AUROC near 0.5, got {out['auroc']}"
    print(f"PASS: no-signal case AUROC={out['auroc']:.2f} (near chance, as expected)")


def main():
    test_identity_proxy()
    test_clustering_groups_near_duplicates()
    test_ood_split_guarantee()
    test_taxonomy_categories()
    test_predictability_finds_signal()
    test_predictability_no_signal()
    print("\nALL P13 FAILURE-ANALYSIS TESTS PASS")


if __name__ == "__main__":
    main()
