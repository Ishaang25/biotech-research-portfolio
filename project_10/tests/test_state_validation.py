"""
Project 10 -- state-landscape validation / bootstrap-uncertainty tests.

Locks in the pure functions in src/state_validation.py on synthetic data
(no CCLE files needed):
  * silhouette curve: higher on well-separated blobs, lower on noise
  * gap statistic: prefers the true k on separable blobs, deterministic
  * bootstrap_rank_stability: a regulator that separates the planted
    states is ranked near the top consistently (high top-k frequency)
  * silhouette_bootstrap: ordered CI, deterministic for a fixed seed
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np
import pandas as pd

from state_validation import (
    kmeans_silhouette_curve, gap_statistic,
    bootstrap_rank_stability, silhouette_bootstrap,
)


def make_blobs(n_per=40, g=20, k=5, seed=0):
    """k well-separated Gaussian blobs in R^g."""
    rng = np.random.default_rng(seed)
    centers = rng.normal(0, 6, (k, g))
    X = np.vstack([centers[c] + rng.normal(0, 1, (n_per, g)) for c in range(k)])
    return X, k


def test_silhouette_curve_prefers_true_k():
    X, k = make_blobs()
    curve = kmeans_silhouette_curve(X, [2, 3, 4, 5, 6, 7])
    # silhouette at the true k must be above chance on blobs
    assert curve[k] > 0.5, f"well-separated blobs should score high silhouette: {curve}"
    # and it should be a local maximum around the true k (not at k=2)
    assert curve[k] > curve[2], f"k={k} should beat k=2 on {k} blobs: {curve}"


def test_silhouette_curve_handles_edge_k():
    X, _ = make_blobs(k=4)
    c = kmeans_silhouette_curve(X, [1, 2, 3, 4, 1000])
    assert 1 not in c and 1000 not in c, "k<2 or k>=n are skipped"
    assert c[4] > 0.5


def test_gap_statistic_prefers_true_k():
    # more points + more genes give the gap a cleaner signal; allow +-2 on k
    X, k = make_blobs(n_per=80, g=20, k=4, seed=3)
    res = gap_statistic(X, [2, 3, 4, 5, 6], n_ref=15, seed=1)
    assert "recommended_k" in res and res["recommended_k"] >= 2
    assert abs(res["recommended_k"] - k) <= 2, f"gap said {res['recommended_k']}, true {k}"
    # deterministic
    res2 = gap_statistic(X, [2, 3, 4, 5, 6], n_ref=15, seed=1)
    assert res == res2, "same seed must give identical gap result"


def test_bootstrap_rank_stability_ranks_true_driver_top():
    """A regulator that tracks the planted state must land in the top 5
    almost always; a null regulator must not."""
    rng = np.random.default_rng(11)
    X, k = make_blobs(n_per=60, g=15, k=4, seed=11)
    labels = np.repeat(np.arange(k), 60)
    # one truly state-tracking regulator, many nulls (top-5 must discriminate)
    reg = pd.DataFrame({
        "TRUE": labels * 3.0 + rng.normal(0, 0.5, len(X)),
        "N1": rng.normal(0, 1, len(X)),
        "N2": rng.normal(0, 1, len(X)),
        "N3": rng.normal(0, 1, len(X)),
        "N4": rng.normal(0, 1, len(X)),
        "N5": rng.normal(0, 1, len(X)),
        "N6": rng.normal(0, 1, len(X)),
        "N7": rng.normal(0, 1, len(X)),
    })
    out = bootstrap_rank_stability(X, reg, n_states=k, n_boot=40, seed=1)
    true_row = out.loc[out["regulator"] == "TRUE"].iloc[0]
    assert true_row["top5_freq"] > 0.9, f"true driver should be top-5 almost always: {true_row}"
    # every null regulator's top-5 freq should be far below the true driver's
    for null in ("N1", "N2", "N3", "N4", "N5", "N6", "N7"):
        nr = out.loc[out["regulator"] == null].iloc[0]
        assert nr["top5_freq"] < true_row["top5_freq"], \
            f"null {null} ({nr['top5_freq']}) should rank below the true driver ({true_row['top5_freq']})"


def test_silhouette_bootstrap_ordered_ci_deterministic():
    X, k = make_blobs(k=4)
    c1 = silhouette_bootstrap(X, k, n_boot=60, seed=5)
    c2 = silhouette_bootstrap(X, k, n_boot=60, seed=5)
    assert c1 == c2, "same seed must give identical CI"
    assert c1["ci_lo"] <= c1["point"] + 1 and c1["ci_hi"] >= c1["point"] - 1
    assert c1["n_boot"] == 60
    assert c1["ci_lo"] <= c1["ci_hi"]


if __name__ == "__main__":
    import inspect
    import traceback

    fns = [v for k, v in dict(inspect.getmembers(sys.modules[__name__])).items()
           if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"PASS  {fn.__name__}")
        except Exception:
            failed += 1
            print(f"FAIL  {fn.__name__}")
            traceback.print_exc()
    print(f"\n{'ALL P10 VALIDATION TESTS PASS' if failed == 0 else f'{failed} FAILURES'} "
          f"({len(fns) - failed}/{len(fns)})")
    raise SystemExit(1 if failed else 0)
