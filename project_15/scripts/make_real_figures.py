"""
Project 15 — REAL-data LOAFO figures.

Reads results/loafo_real/loafo_real_summary.json (produced by
scripts/run_loafo_real.py, which cross-predicts the NetMHCpan-4.0
eluted-ligand HLA set with MHCflurry) and emits:

  results/loafo_real/fig_family_auroc_ladder.png
      per-family AUROC bars, rare families flagged
  results/loafo_real/fig_family_auroc_by_size.png
      family AUROC vs #examples in family (generalisation curve)

Every figure is labeled "MHCflurry 2.5.37 real-data cross-prediction".
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "results" / "loafo_real" / "loafo_real_summary.json"
OUT = ROOT / "results" / "loafo_real"
LABEL = "MHCflurry 2.5.37 real-data cross-prediction (NetMHCpan-4.0 eluted-ligand)"


def main():
    d = json.loads(SUMMARY.read_text())
    fam_rows = [r for r in d["per_family"] if r.get("auroc") is not None]
    fams = [r["family"] for r in fam_rows]
    aurocs = [r["auroc"] for r in fam_rows]
    ns = [r["n_test"] for r in fam_rows]
    rares = [r.get("rare", False) for r in fam_rows]
    pooled = d.get("pooled_auroc")

    order = np.argsort(aurocs)  # ascending AUROC -> left-to-right ladder
    fig, ax = plt.subplots(figsize=(11, 5))
    xs = np.arange(len(fams))
    colors = ["#c44e52" if rares[i] else "#4c72b0" for i in order]
    ax.bar(xs, [aurocs[i] for i in order], color=colors, width=0.6)
    ax.axhline(0.5, color="#cccccc", ls="--", lw=1, label="chance = 0.5")
    if pooled is not None:
        ax.axhline(pooled, color="#2ca02c", ls=":", lw=1.5,
                   label="pooled AUROC = %.4f" % pooled)
    ax.set_xticks(xs)
    ax.set_xticklabels([fams[i].replace("HLA-", "") for i in order],
                       fontsize=8, rotation=90)
    ax.set_ylim(0.5, 1.01)
    ax.set_ylabel("Per-family AUROC (MHCflurry vs NetMHCpan eluted ligand)")
    ax.set_xlabel("Specific-allele family (held out)")
    ax.set_title("Real-data LOAFO per-family AUROC ladder — " + LABEL,
                 fontsize=10)
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    p1 = OUT / "fig_family_auroc_ladder.png"
    fig.savefig(p1, dpi=150)
    plt.close(fig)

    fig2, ax2 = plt.subplots(figsize=(6.5, 4.5))
    ax2.scatter(ns, aurocs, s=60, color="#4c72b0", zorder=3)
    for i in range(len(fams)):
        if rares[i]:
            ax2.scatter(ns[i], aurocs[i], s=80, facecolor="none",
                        edgecolor="#c44e52", zorder=4, label="rare (<50)")
    if pooled is not None:
        ax2.axhline(pooled, color="#2ca02c", ls=":", lw=1.5,
                    label="pooled = %.4f" % pooled)
    ax2.set_xlabel("#examples in family (NetMHCpan-4.0 eluted ligand)")
    ax2.set_ylabel("Per-family AUROC")
    ax2.set_title("AUROC vs family size — " + LABEL, fontsize=10)
    ax2.grid(alpha=0.3)
    ax2.legend(loc="lower right", fontsize=9)
    fig2.tight_layout()
    p2 = OUT / "fig_family_auroc_by_size.png"
    fig2.savefig(p2, dpi=150)
    plt.close(fig2)

    manifest = {
        "model": "MHCflurry %s" % d.get("model", "unknown"),
        "label": "real-data cross-prediction (MHCflurry vs NetMHCpan-4.0 eluted ligand)",
        "n_families_benchmarked": len(fam_rows),
        "n_families_skipped": len(d["per_family"]) - len(fam_rows),
        "pooled_auroc": pooled,
        "common_vs_rare": d.get("common_vs_rare"),
        "figures": {
            "fig_family_auroc_ladder.png": "per-family AUROC ladder, rare families red",
            "fig_family_auroc_by_size.png": "AUROC vs family size",
        },
    }
    (OUT / "real_figures_manifest.json").write_text(json.dumps(manifest, indent=2))
    print("WROTE", p1.name, p2.name)
    print("pooled auroc:", pooled)


if __name__ == "__main__":
    main()
