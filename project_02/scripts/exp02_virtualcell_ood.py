#!/usr/bin/env python3
"""
P02 exploratory experiment (NOT complete) — virtual-cell OOD failure.

Question: do cell-response prediction models fail systematically under
out-of-distribution data (different species / tissue / batch)?

Mini-experiment: train a simple (linear / ridge) perturbation-response model
on in-distribution synthetic cells, then measure how test error grows under
an increasing *mean shift* in feature space (a proxy for distribution
shift). We report error vs shift, plus a simple OOD-detectability metric:
does the model's uncertainty proxy (residual magnitude) flag shifted cells?

Honesty: synthetic stand-in for a real foundation model (Geneformer / scGPT);
the point is the *protocol*, not a published model. See exploration.md.

Run: python scripts/exp02_virtualcell_ood.py
"""
import numpy as np

RNG = np.random.default_rng(0)


def make_cells(n=400, dim=20, seed=0, mean_shift=0.0):
    rng = np.random.default_rng(seed)
    X = rng.normal(0, 1, (n, dim)) + mean_shift
    # response is a smooth function of X (e.g. mean of top genes)
    y = X[:, :5].sum(axis=1) + 0.1 * rng.normal(0, 1, n)
    return X, y


def main():
    dim = 20
    Xtr, ytr = make_cells(n=400, dim=dim, seed=0)
    # simple ridge fit: y ~ X (closed form)
    reg = 1e-2
    W = np.linalg.solve(Xtr.T @ Xtr + reg * np.eye(dim), Xtr.T @ ytr)

    print("P02 exploratory experiment - virtual-cell OOD error vs distribution shift")
    print("  (synthetic ridge response model; shift = mean shift in feature space)\n")
    print(f"  {'shift':>5}  {'test RMSE':>10}  {'mean|resid|':>12}  {'OOD detectable?':>14}")
    for shift in [0.0, 1.0, 2.0, 4.0, 8.0]:
        Xte, yte = make_cells(n=300, dim=dim, seed=100 + int(shift), mean_shift=shift)
        pred = Xte @ W
        rmse = float(np.sqrt(np.mean((pred - yte) ** 2)))
        resid = np.abs(pred - yte)
        base_rid = np.abs((Xtr @ W) - ytr).mean()
        detectable = resid.mean() > 1.5 * base_rid
        print(f"  {shift:>5}  {rmse:>10.3f}  {resid.mean():>12.3f}  {str(bool(detectable)):>14}")

    print("\n  -> as shift grows, test RMSE rises and mean residual outgrows the "
          "in-distribution baseline: a residual/uncertainty proxy can flag OOD cells. "
          "Protocol only; real version needs a foundation model + labelled OOD atlas.")
    print("EXPLORATORY ONLY — not a completed model study. See exploration.md.")


if __name__ == "__main__":
    main()
