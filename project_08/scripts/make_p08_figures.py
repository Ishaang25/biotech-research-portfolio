#!/usr/bin/env python3
"""
Project 08 — ecDNA feature-separation figures from the synthetic baseline
(real-data figures are not yet available; see report/p08_report.md).
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "src"))
from ecdna_pipeline import make_synthetic_amplicons

OUT = HERE / "results" / "cc08_figs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    df = make_synthetic_amplicons(seed=42)
    pos = df[df["is_ecdna"]].dropna()
    neg = df[~df["is_ecdna"]].dropna()
    feats = ["cnv_entropy", "breakpoint_density", "n_bfb_signatures",
             "circularity_score", "mean_log2_ratio"]
    labels = ["CNV entropy", "Breakpoint density (/Mbp)", "BFB signatures",
              "Circularity", "mean log2 ratio"]

    fig, axes = plt.subplots(1, len(feats), figsize=(2.1 * len(feats), 4.2))
    for ax, f, lab in zip(axes, feats, labels):
        ax.hist(pos[f], bins=20, alpha=0.6, label="ecDNA", color="#d62728")
        ax.hist(neg[f], bins=20, alpha=0.6, label="linear amp", color="#1f77b4")
        ax.set_title(lab, fontsize=9)
        ax.set_xlabel("")
        axes[0].set_ylabel("count")
        ax.tick_params(labelsize=8)
        ax.legend(fontsize=7)
    fig.suptitle("Synthetic ecDNA vs linear-amplification feature separation "
                 "(training data - NOT a real dataset)", y=1.02)
    plt.tight_layout()
    out = OUT / "fig1_feature_sep.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")
    print("NOTE: synthetic data - replace with GDC/TCGA segments once available")


if __name__ == "__main__":
    main()
