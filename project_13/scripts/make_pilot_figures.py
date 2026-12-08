#!/usr/bin/env python3
"""
Project 13 — pilot figures from the real ESM-2 embedding output.

Reads results/pilot_esm2/{family}_mean_emb.npy + pilot_summary.json and draws:
  fig1_family_pca.png   : 2-D PCA of the global (5-family) ESM-2 embeddings
  fig2_separation.png    : per-family intra vs inter k-mer-cluster separation
  fig3_singleton.png     : singleton-cluster rate per family (OOD proxy signal)

All figures are derived from computed artifacts, not hardcoded numbers.
"""
import sys, os, json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results" / "pilot_esm2"
FIG = HERE / "results" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

FAMILIES = ["kinase", "gpcr", "transcription_factor", "antibody", "oxidoreductase"]
COLORS = {"kinase": "#d62728", "gpcr": "#1f77b4",
          "transcription_factor": "#2ca02c", "antibody": "#9467bd",
          "oxidoreductase": "#ff7f0e"}


def load_embeddings():
    """Return (X, labels) over all families; per-family matrices as needed."""
    per_family = {}
    for fam in FAMILIES:
        p = RES / f"{fam}_mean_emb.npy"
        if not p.exists():
            print(f"WARNING: {p} missing, skipping {fam}")
            continue
        per_family[fam] = np.load(p)
    X = np.vstack([per_family[f] for f in per_family])
    labels = np.concatenate([[f] * len(v) for f, v in per_family.items()])
    return X, labels


def fig1_family_pca(X, labels):
    pca = PCA(n_components=3, random_state=42)
    Z = pca.fit_transform(X)
    ex = np.round(pca.explained_variance_ratio_ * 100, 1).astype(float)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for f in sorted(set(labels)):
        mask = labels == f
        axes[0].scatter(Z[mask, 0], Z[mask, 1], s=40, label=f,
                        color=COLORS.get(f, "grey"), edgecolor="k", linewidth=0.3)
    axes[0].set_title(f"ESM-2 embeddings, PCA (PC1 {ex[0]:.1f}%, PC2 {ex[1]:.1f}%)")
    axes[0].set_xlabel("PC1"); axes[0].set_ylabel("PC2")
    axes[0].legend(markerscale=1.5, fontsize=8)

    axes[1].bar([f"PC{i+1}" for i in range(len(ex))], ex)
    axes[1].set_title("PCA explained variance (3 components)")
    axes[1].set_ylabel("% variance")
    plt.tight_layout()
    out = FIG / "fig1_family_pca.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"wrote {out.name}  (explained variance: {ex}%)")
    return ex


def fig2_separation():
    with open(RES / "pilot_summary.json") as fh:
        s = json.load(fh)
    fams = [f for f in FAMILIES if s.get(f, {}).get("mean_intra_dist")]
    intra = [s[f]["mean_intra_dist"] for f in fams]
    inter = [s[f]["mean_inter_dist"] for f in fams]
    ratio = [round(i / t, 2) for i, t in zip(inter, intra)]

    x = np.arange(len(fams)); w = 0.36
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar(x - w / 2, intra, w, label="within-cluster (k-mer)", color="#1f77b4")
    ax.bar(x + w / 2, inter, w, label="between-cluster (k-mer)", color="#d62728")
    for i, r in enumerate(ratio):
        ax.annotate(f"ratio {r}", (x[i], max(intra[i], inter[i]) * 1.03),
                    ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(fams)
    ax.set_ylabel("mean L2 distance (ESM-2, mean-pooled)")
    ax.set_title("k-mer-cluster separation (families with multi-member clusters)")
    ax.legend()
    plt.tight_layout()
    out = FIG / "fig2_separation.png"
    fig.savefig(out, dpi=130); plt.close(fig)
    print(f"wrote {out.name}  (families shown: {fams})")


def fig3_singleton():
    with open(RES / "pilot_summary.json") as fh:
        s = json.load(fh)
    fams = [f for f in FAMILIES if f in s]
    single = [s[f].get("n_singleton_clusters", 0) for f in fams]
    total = [s[f].get("n_clusters", 0) for f in fams]
    frac = [100 * a / b for a, b in zip(single, total)] if total else []

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar(fams, single, color="#1f77b4", label="singleton clusters")
    ax.bar(fams, [t - a for t, a in zip(total, single)], bottom=single,
           color="#2ca02c", label="multi-member clusters")
    ax.set_ylabel("number of k-mer clusters")
    ax.set_title("k-mer clustering is degenerate on real families "
                 "(mostly singletons) -> motivates MMseqs2")
    for i, f in enumerate(frac):
        ax.annotate(f"{f:.0f}% singletons", (fams[i], total[i] * 1.05),
                    ha="center", fontsize=8)
    ax.legend()
    plt.tight_layout()
    out = FIG / "fig3_singleton.png"
    fig.savefig(out, dpi=130); plt.close(fig)
    print(f"wrote {out.name}  (singleton%: {[round(f) for f in frac]})")


def main():
    X, labels = load_embeddings()
    if X.shape[0] < 10:
        raise SystemExit("Not enough embeddings to plot - run run_esm2_pilot.py first")
    fig1_family_pca(X, labels)
    fig2_separation()
    fig3_singleton()
    print(f"\nAll P13 pilot figures written to {FIG}/")


if __name__ == "__main__":
    main()
