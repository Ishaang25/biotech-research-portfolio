"""
Project 15 — LOAFO figure generation (open item 5).

Generates three figures from the SYNTHETIC LOAFO benchmark run (the
LinPredictor stand-in on the synthetic IEDB-like table). Every figure and
its manifest explicitly say "synthetic stand-in, not a real-data result".

Figures
-------
  results/figures/fig_loafo_auroc_ladder.png  per-family AUROC bars + bootstrap CIs
  results/figures/fig_pooled_confusion.png    pooled confusion matrix
  results/figures/fig_pop_bias.png            family AUROC vs (toy) population frequency,
                                              Spearman annotated

Run:  PYTHONIOENCODING=utf-8 python scripts/make_figures.py
"""
import os
import sys
import json
import datetime

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, os.path.join(HERE, "tests"))

from benchmark import (curate_benchmark, LOAFOConfig, run_loafo_benchmark,
                       population_bias_analysis)
from test_benchmark import make_table, LinPredictor

FIG_DIR = os.path.join(HERE, "results", "figures")
SYNTHETIC_LABEL = "synthetic stand-in, not a real-data result"
POP_FREQ = {"A": 0.30, "B": 0.40, "C": 0.30}  # toy population frequencies


def _run_synthetic(n_boot=500):
    df = make_table()
    cfg = LOAFOConfig(min_family_size=5, bootstrap_ci=True,
                      n_boot=n_boot, ci_level=0.95)
    res, agg = run_loafo_benchmark(curate_benchmark(df, cfg),
                                   LinPredictor(), cfg, level="class",
                                   return_arrays=True)
    return res, agg


def fig_ladder(res, agg, out_path):
    """Per-family AUROC ladder with bootstrap CIs."""
    fams = [f for f in res["family"] if f != "pooled"]
    auroc = [res.loc[res["family"] == f, "auroc"].iloc[0] for f in fams]
    lo = [agg["per_family_ci"].get(f, (np.nan, np.nan))[0] for f in fams]
    hi = [agg["per_family_ci"].get(f, (np.nan, np.nan))[1] for f in fams]
    errs = np.vstack([np.array(auroc) - np.array(lo),
                      np.array(hi) - np.array(auroc)])

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    x = np.arange(len(fams))
    ax.bar(x, auroc, yerr=errs, capsize=6, color="#4c72b0",
           error_kw={"ecolor": "#1f2d3d", "lw": 1.2},
           label="AUROC (95% boot CI)", width=0.55)
    ax.axhline(0.5, color="#cccccc", ls="--", lw=1, label="chance = 0.5")
    ax.set_xticks(x)
    ax.set_xticklabels([f"HLA-{f}" for f in fams], fontsize=11)
    for xi, a in zip(x, auroc):
        ax.text(xi, a + 0.005, f"{a:.3f}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Per-family LOAFO AUROC")
    ax.set_xlabel("HLA class (held out)")
    ax.set_title("LOAFO per-family AUROC ladder — " + SYNTHETIC_LABEL,
                 fontsize=10)
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return {"family_auroc": dict(zip(fams, [round(float(a), 4) for a in auroc])),
            "pooled_auroc": round(float(agg["auroc"]), 4),
            "bootstrap_ci_95": {f: [round(lo[i], 4), round(hi[i], 4)]
                                for i, f in enumerate(fams)},
            "label": SYNTHETIC_LABEL}


def _confusion(y, prob, thresh=0.5):
    pred = (prob >= thresh).astype(int)
    y = (np.asarray(y, dtype=int) >= 1)
    tp = int(np.sum((pred == 1) & (y == 1)))
    fp = int(np.sum((pred == 1) & (y == 0)))
    tn = int(np.sum((pred == 0) & (y == 0)))
    fn = int(np.sum((pred == 0) & (y == 1)))
    return [[tn, fp], [fn, tp]]


def fig_confusion(res, agg, out_path):
    """Pooled confusion matrix over all held-out test folds."""
    y_pool = np.asarray(agg.get("y_pool", np.array([])), dtype=int)
    p_pool = np.asarray(agg.get("p_pool", np.array([])), dtype=float)
    if y_pool.size == 0:
        raise RuntimeError("No pooled predictions available for confusion matrix")
    cm = _confusion(y_pool, p_pool)
    tn, fp, fn, tp = cm[0][0], cm[0][1], cm[1][0], cm[1][1]

    fig, ax = plt.subplots(figsize=(5, 4.5))
    cm_arr = np.array([[tn, fp], [fn, tp]])
    im = ax.imshow(cm_arr, cmap="Blues", aspect="auto")
    ax.set_xticks([0, 1], ["Pred non-binder", "Pred binder"])
    ax.set_yticks([0, 1], ["True non-binder", "True binder"])
    ax.grid(False)
    for i in range(2):
        for j in range(2):
            ax.text(j, i, str(cm_arr[i, j]), ha="center", va="center",
                    color="white" if cm_arr[i, j] > max(cm_arr.max(), 1) / 2 else "#1f2d3d",
                    fontsize=14, fontweight="bold")
    ax.set_title("Pooled LOAFO confusion matrix (threshold P>=0.5) — "
                 + SYNTHETIC_LABEL, fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return {"confusion_matrix": {"TN": tn, "FP": fp, "FN": fn, "TP": tp},
            "n": int(y_pool.size), "threshold": 0.5, "label": SYNTHETIC_LABEL}


def fig_pop_bias(res, out_path):
    """Family AUROC vs toy population frequency, Spearman annotated."""
    bias = population_bias_analysis(res, POP_FREQ)
    bias = bias.dropna()
    x = bias["population_freq"].values
    y = bias["auroc"].values
    rho = bias.get("correlation_pop_vs_auroc", float("nan"))

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    ax.scatter(x, y, s=90, color="#c44e52", zorder=3)
    for xi, yi, f in zip(x, y, bias["family"]):
        ax.annotate(f"HLA-{f}", (xi, yi), textcoords="offset points",
                    xytext=(6, 4), fontsize=10)
    if np.isfinite(rho):
        fit = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 50)
        ax.plot(xs, np.polyval(fit, xs), color="#4c72b0", lw=1.5,
                ls=":", label=f"fit")
        ax.text(0.03, 0.95, f"Spearman rho = {rho:.3f} (toy freq)",
                transform=ax.transAxes, va="top", fontsize=10,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff3cd",
                          ec="#e0b34b"))
    ax.set_xlabel("HLA family population frequency (toy input)")
    ax.set_ylabel("Per-family LOAFO AUROC")
    ax.set_title("Population-bias scan — " + SYNTHETIC_LABEL, fontsize=10)
    ax.legend(loc="best", fontsize=9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return {"spearman_rho_pop_vs_auroc": round(float(rho), 4)
            if np.isfinite(rho) else None,
            "population_freq_used": POP_FREQ,
            "note": "toy population frequencies; association, not causation",
            "label": SYNTHETIC_LABEL}


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    res, agg = _run_synthetic()
    ladder = fig_ladder(res, agg, os.path.join(FIG_DIR, "fig_loafo_auroc_ladder.png"))
    confusion = fig_confusion(res, agg, os.path.join(FIG_DIR, "fig_pooled_confusion.png"))
    popbias = fig_pop_bias(res, os.path.join(FIG_DIR, "fig_pop_bias.png"))

    manifest = {
        "generated": str(datetime.date.today()),
        "synthetic": True,
        "label": SYNTHETIC_LABEL,
        "note": "All figures derived from the synthetic LOAFO benchmark run "
                "(LinPredictor stand-in on a synthetic IEDB-like table). "
                "Not a real-data result.",
        "figures": {
            "fig_loafo_auroc_ladder.png": ladder,
            "fig_pooled_confusion.png": confusion,
            "fig_pop_bias.png": popbias,
        },
    }
    with open(os.path.join(FIG_DIR, "figures_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)

    print("Wrote figures to", FIG_DIR)
    print(json.dumps({k: manifest["figures"][k].get("label")
                      for k in manifest["figures"]}, indent=2))
    print("pooled AUROC:", round(agg["auroc"], 4))


if __name__ == "__main__":
    main()
