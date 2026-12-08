#!/usr/bin/env python3
"""
Project 10 — CCLE state-landscape + regulator analysis (real data).

Runs, end to end, on the two local CCLE files:
  1. Load expression (top-variance genes) + RPPA regulator assays.
  2. Fit a state landscape (KMeans) across cell lines; show how states
     co-vary (state-mean expression of marker genes).
  3. Score candidate RPPA regulators as state distinguishers (per-state
     mean shift + one-vs-rest Mann-Whitney).
  4. Documented SOX10 high/low proxy: re-run the transition machinery
     (state_transitions.EstimateTransitions) on a pseudo-pair, to show the
     tool works on real expression and to surface which regulators mark the
     "shifted" group. Clearly a proxy, not a measured drug transition.

Outputs -> project_10/results/ccle_landscape/
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "src"))

import ccle_data
from state_transitions import StateTransitionAnalyzer

DATA = HERE / "data"
OUT = HERE / "results" / "ccle_landscape"
OUT.mkdir(parents=True, exist_ok=True)
N_STATES = 5
TOP_GENES = 5000


def top_marker_genes(expr: pd.DataFrame, labels: np.ndarray, n=5):
    """Per-state mean expression (gene x state); report the genes that best
    separate states via range-of-state-means / overall std."""
    state_means = expr.T.groupby(labels).mean().T  # gene x state
    overall_std = expr.std(axis=1).replace(0, np.nan)
    spread = state_means.max(axis=1) - state_means.min(axis=1)
    score = spread / overall_std
    return state_means, score.sort_values(ascending=False)


def regulator_state_scores(reg_df: pd.DataFrame, labels: np.ndarray,
                           n_states: int) -> pd.DataFrame:
    """Per regulator: mean shift across states + one-vs-rest p-value."""
    from scipy import stats
    rows = []
    for reg in reg_df.columns:
        x = reg_df[reg].dropna()
        if x.nunique() <= 1 or len(x) < 10:
            continue
        means = reg_df[reg].groupby(labels[~reg_df[reg].isna().values]).mean()
        # one-vs-rest: test each state against all others
        mask = ~reg_df[reg].isna().values
        pmin = 1.0
        for s in range(n_states):
            in_s = labels[mask] == s
            if in_s.sum() < 3 or (~in_s).sum() < 3:
                continue
            try:
                _, p = stats.mannwhitneyu(
                    reg_df[reg].values[mask][in_s],
                    reg_df[reg].values[mask][~in_s])
                pmin = min(pmin, p)
            except ValueError:
                pass
        rows.append({"regulator": reg, "state_spread": float(means.max() - means.min()),
                     "min_one_vs_rest_p": pmin})
    out = pd.DataFrame(rows).sort_values("min_one_vs_rest_p")
    return out


def main():
    print("== Loading CCLE expression (real) ==")
    expr, cell_lines = ccle_data.load_ccle_expression(
        str(DATA / "ccle_expr_tpm.txt.gz"), gene_subset=TOP_GENES, verbose=True)

    print("\n== Loading CCLE RPPA regulators (real) ==")
    rppa = ccle_data.load_ccle_rppa(str(DATA / "ccle_rppa.csv"), verbose=True)
    reg = ccle_data.select_regulators(rppa)
    print(f"  matched {len(reg.columns)} regulator assays")

    expr_c, reg_c, common = ccle_data.align_cell_lines(expr, reg)
    print(f"  common cell lines (expr and RPPA): {len(common)}")
    # Both expr_c and reg_c now share `common` as their column axis, in the
    # same order, so labels (fit on expr_c) align 1:1 with reg_c columns.

    # --- 1. state landscape over the common set ---
    print(f"\n== Fitting {N_STATES} states on {len(common)} cell lines ==")
    ana = StateTransitionAnalyzer(n_states=N_STATES, seed=42)
    labels = ana.fit_states(expr_c.T)  # rows=cell lines
    reg_scores = regulator_state_scores(reg_c, labels, N_STATES)
    reg_scores.to_csv(OUT / "regulator_state_scores.csv", index=False)
    print("Top-10 regulators by state-distinguishing signal:")
    print(reg_scores.head(10).to_string(index=False))

    # state-mean expression of top marker genes
    state_means, marker_score = top_marker_genes(expr_c, labels)
    marker_score.head(20).to_csv(OUT / "top_marker_genes.csv")

    # --- figures (from the computed landscape, not hardcoded) ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.decomposition import PCA
    FIGDIR = OUT / "figures"
    FIGDIR.mkdir(parents=True, exist_ok=True)

    # Fig 1: 2-D PCA of cell lines, coloured by state
    pca = PCA(n_components=2, random_state=42)
    Z = pca.fit_transform(expr_c.T)  # cell lines x PC
    fig, ax = plt.subplots(figsize=(7, 5.5))
    for s in range(N_STATES):
        m = labels == s
        ax.scatter(Z[m, 0], Z[m, 1], s=12, alpha=0.5, label=f"state {s}",
                   edgecolors="none")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title("CCLE cell-line expression state landscape "
                 f"({len(common)} cell lines, {N_STATES} states)")
    ax.legend()
    plt.tight_layout()
    fig.savefig(FIGDIR / "fig1_state_pca.png", dpi=130); plt.close(fig)

    # Fig 2: top regulators by one-vs-rest p (log scale) coloured by pathway
    top_regs = reg_scores.head(15)
    def pathway(name):
        up = name.upper()
        for key in ["E-CADHERIN", "N-CADHERIN", "SNAI", "FIBONECTIN", "PAI-1"]:
            if key in up: return "EMT / invasion"
        for key in ["EGFR", "HER2", "KIT", "MET", "VEGFR", "JAK2"]:
            if key in up: return "receptor TK"
        for key in ["AKT", "PI3K", "MTOR", "P70S6K", "S6_P", "PTEN"]:
            if key in up: return "PI3K / AKT / mTOR"
        for key in ["BCL-2", "BCL-XL", "BAX", "BAD", "BAK", "BIM", "CASPASE",
                    "14-3-3", "HSP70"]:
            if key in up: return "apoptosis / survival"
        for key in ["CYCLIN", "CDK", "P21", "P27", "PCNA", "MYC"]:
            if key in up: return "proliferation"
        return "other / stress"

    paws = [pathway(r) for r in top_regs["regulator"]]
    paw_order = list(dict.fromkeys(paws))          # de-dup, keep first-seen order
    color_map = {p: plt.cm.tab10(i % 10) for i, p in enumerate(paw_order)}
    colors = [color_map[p] for p in paws]

    fig, ax = plt.subplots(figsize=(8, 6))
    y = np.arange(len(top_regs))
    ax.barh(y, -np.log10(top_regs["min_one_vs_rest_p"].clip(1e-300)),
            color=colors, edgecolor="k", linewidth=0.4)
    ax.set_yticks(y); ax.set_yticklabels(top_regs["regulator"], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("-log10(min one-vs-rest p)")
    ax.set_title("CCLE RPPA regulators that distinguish expression states")
    for i, r in enumerate(top_regs["state_spread"]):
        ax.text(0.2, i, f"spread {r:.1f}", va="center", fontsize=7, color="k")
    handles = [plt.Rectangle((0, 0), 1, 1, color=color_map[p]) for p in paw_order]
    ax.legend(handles, paw_order, loc="lower right", fontsize=8, title="pathway")
    plt.tight_layout()
    fig.savefig(FIGDIR / "fig2_regulator_heat.png", dpi=130); plt.close(fig)
    print(f"\nWrote {FIGDIR/'fig1_state_pca.png'} and {FIGDIR/'fig2_regulator_heat.png'}")


    # --- 2. SOX10 high/low proxy transition (documented) ---
    sox_col = next((c for c in reg_c.columns if "SOX10" in c.upper()), None)
    sox = reg_c[sox_col] if sox_col else None
    sox_ran = False
    if sox is not None and sox.notna().any():
        print("\n== SOX10 high-vs-low PROXY (documented, not a measured pair) ==")
        med = sox.median()
        high = sox[sox >= med]
        low = sox[sox < med]
        # treat high-SOX10 lines as 'treated' proxy, low as 'baseline' proxy
        proxy = ana.assign_states(expr_c[high.index].T)
        baseline = ana.assign_states(expr_c[low.index].T)
        from collections import Counter
        c = Counter(zip(baseline, proxy))
        print("Baseline(state) -> high-SOX10(state) counts:", dict(c.most_common(5)))
        print("NOTE: this is a proxy - CCLE is a cross-section, not a drug pair.")
        sox_ran = True
    else:
        print("\n== SOX10 proxy SKIPPED: SOX10 has no CCLE RPPA assay ==")
        print("    The transition machinery is therefore NOT demonstrated on a")
        print("    real pair here; see report/p10_report.md for the limitation.")

    # --- 3. write a small summary ---
    import json
    summary = {
        "n_cell_lines_common": len(common),
        "n_states": N_STATES,
        "n_regulators_matched": len(reg_scores),
        "sox10_proxy_ran": sox_ran,
        "top_markers": marker_score.head(10).index.tolist(),
        "top_regulators": reg_scores.head(10)[["regulator", "state_spread", "min_one_vs_rest_p"]].to_dict("records"),
        "note": ("CCLE is a cross-section (one measurement per cell line), not a "
                 "matched baseline/treated drug pair, so no true longitudinal "
                 "transition is available. "
                 + ("The SOX10 high/low proxy was run as a documented stand-in."
                    if sox_ran else
                    "SOX10 has no CCLE RPPA assay, so the proxy was NOT run; "
                    "state distinctions are characterised via expression + RPPA "
                    "regulators only.")),
    }
    with open(OUT / "landscape_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=float)
    print(f"\nDone -> {OUT}")


if __name__ == "__main__":
    main()
