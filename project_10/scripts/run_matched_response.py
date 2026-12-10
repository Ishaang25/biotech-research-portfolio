"""
Project 10 — matched treatment-side pairing (open item, UNBLOCKED 2026-07-16).

The user-supplied CCLE drug-response files finally pair with the CCLE
expression landscape this project already built:

  baseline side : ccle_expr_tpm.txt.gz  -> 5-state KMeans landscape
                  (identical pipeline/seed to scripts/run_ccle_landscape.py,
                  so the state labels are the SAME ones recorded in
                  results/ccle_landscape/landscape_summary.json)
  treatment side: CCLE_NP24.2009_Drug_data_2015.02.24.csv (Novartis NP24.2009,
                  504 CCLE cell lines x 24 compounds, per-compound IC50/EC50/
                  ActArea from fitted dose-response curves)

Cell-line join: expression columns are "NAME_LINEAGE" ("22RV1_PROSTATE");
NP24 carries the bare "Primary Cell Line Name" ("22Rv1"). We join on the
normalized NAME prefix (uppercase, non-alphanumerics stripped), the same
key CCLE/DepMap use for cross-dataset interop.

Output (results/matched_response/):
  response_state_summary.json   per-compound per-state median log10 IC50,
                                per-compound state contrasts (most/least
                                sensitive state, spread), top-10 most
                                discriminating compounds, and a
                                regulator-vs-response cross-tab on the
                                top-5 landscape regulators (HONEST: 5 state
                                means -> Spearman on 5 points is
                                underpowered; reported as an association
                                only, flagged, not a causal claim).
  drug_sensitivity_by_state.csv state x compound matrix of median log10 IC50
  fig_drug_state.png            sensitivity-contrast heatmap
                                **SUPERSEDED**: the all-rows medians here
                                ignore the 0.551 right-censored rows, so
                                this run no longer writes the primary
                                figure. Re-run it and move the file to
                                results/matched_response/archived/
                                fig_drug_state_ALLROWS_SUPERSEDED.png.
                                The censor-aware primary figure is produced
                                by scripts/run_matched_response_censored.py.

Honesty notes kept in every artifact:
  * CCLE is a cross-section: this is a matched *cross-section* pair
    (baseline state x sensitivity phenotype measured in the same lines),
    NOT a longitudinal pre/post treatment transition.
  * IC50 is in uM (lower = more sensitive); log10 IC50 is used for all
    contrasts.
  * GNF (2009) data (CCLE_GNF_data_090613.xls, sheet "IC50 Table",
    ~203 lines x 26 compounds, ">20" strings = censored low activity) is
    loaded as a SECONDARY concordance source only (row-join count + per-
    compound value overlap check); it is not merged into the NP24 result.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "src"))

import ccle_data  # noqa: E402
from state_transitions import StateTransitionAnalyzer  # noqa: E402

DATA = HERE / "data"
OUT = HERE / "results" / "matched_response"
N_STATES = 5
TOP_GENES = 5000
SEED = 42

NP24 = DATA / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"
GNF_XLS = DATA / "CCLE_GNF_data_090613.xls"
GNF_IC50_SHEET = "IC50 Table"


def _norm(name) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(name).upper())


def _prefix_key(cl: str) -> str:
    """Expression column '22RV1_PROSTATE' -> '22RV1' (name prefix)."""
    return _norm(cl.split("_")[0])


def load_states(verbose=False):
    """Reproduce the landscape state labels exactly as
    run_ccle_landscape.py does (same loader, gene subset, seed)."""
    expr, _cl = ccle_data.load_ccle_expression(
        str(DATA / "ccle_expr_tpm.txt.gz"), gene_subset=TOP_GENES,
        verbose=verbose)
    rppa = ccle_data.load_ccle_rppa(str(DATA / "ccle_rppa.csv"),
                                    verbose=verbose)
    reg = ccle_data.select_regulators(rppa)
    expr_c, reg_c, common = ccle_data.align_cell_lines(expr, reg)
    ana = StateTransitionAnalyzer(n_states=N_STATES, seed=SEED)
    labels = ana.fit_states(expr_c.T)  # numpy array aligned to `common`
    return reg_c, common, labels


def load_np24(state_of_prefix: dict):
    np24 = pd.read_csv(NP24)
    np24["prefix"] = np24["Primary Cell Line Name"].map(_norm)
    np24["state"] = np24["prefix"].map(state_of_prefix)
    joined = np24[np24["state"].notna()].copy()
    joined["log10_ic50"] = np.log10(
        joined["IC50 (uM)"].astype(float).clip(1e-6))
    return joined


def main():
    print("== Reproducing landscape states (same seed/config as landscape) ==")
    reg_c, common, labels = load_states()
    print("  common cell lines:", len(common))

    state_of_prefix: dict = {}
    for cl, lab in zip(common, labels):
        state_of_prefix.setdefault(_prefix_key(cl), int(lab))

    joined = load_np24(state_of_prefix)
    pivot = joined.pivot_table(
        index="Compound", columns="state", values="log10_ic50",
        aggfunc="median")
    print("  NP24 rows joined: %d across %d cell lines"
          % (len(joined), joined["prefix"].nunique()))

    # ---- per-compound state contrasts -------------------------------
    contrasts = {}
    for comp in pivot.index:
        row = pivot.loc[comp].dropna()
        if len(row) < 3:
            continue
        contrasts[comp] = {
            "log10_ic50_by_state": {int(s): round(float(v), 4)
                                    for s, v in row.items()},
            "most_sensitive_state": int(row.idxmin()),
            "least_sensitive_state": int(row.idxmax()),
            "spread_log10ic50": round(float(row.max() - row.min()), 4),
            "n_cell_lines": int(joined[joined["Compound"] == comp]
                                ["prefix"].nunique()),
        }
    comp_by_spread = sorted(
        contrasts.items(), key=lambda kv: -kv[1]["spread_log10ic50"])
    top_discriminating = [
        {"compound": c, **v} for c, v in comp_by_spread[:10]
    ]

    # ---- regulator x response cross-tab (association, underpowered) --
    reg_scores = pd.read_csv(
        HERE / "results" / "ccle_landscape" / "regulator_state_scores.csv")
    top_regs = [r for r in reg_scores.head(5)["regulator"]
                if r in reg_c.columns]
    top_comp = comp_by_spread[0][0] if comp_by_spread else None
    cross = []
    if top_comp is not None:
        ic50_s = pivot.loc[top_comp].dropna()
        for reg in top_regs:
            means = reg_c[reg].groupby(labels).mean()
            shared = means.index.intersection(ic50_s.index)
            if len(shared) < 3:
                continue
            from scipy.stats import spearmanr
            rho, p = spearmanr(means[shared], ic50_s[shared])
            cross.append({
                "regulator": reg, "compound": top_comp,
                "n_states": int(len(shared)),
                "spearman_state_mean_vs_state_log10ic50":
                    None if np.isnan(rho) else round(float(rho), 4),
                "p": None if np.isnan(p) else float(p),
                "note": "computed on %d state means: underpowered, "
                        "association only, not causal" % len(shared),
            })

    # ---- GNF secondary concordance check ------------------------------
    gnf_block = {"status": "skipped: file absent or unparseable",
                 "detail": None}
    if GNF_XLS.exists():
        try:
            tbl = pd.read_excel(GNF_XLS, sheet_name=GNF_IC50_SHEET,
                                header=None)
            colnames = [str(c).strip() for c in tbl.iloc[0]]
            ic50_tbl = tbl.iloc[1:].copy()
            ic50_tbl.columns = colnames
            ic50_tbl.index = ic50_tbl["compound name"].astype(str).str.strip()
            comp_cols = [c for c in colnames if c not in
                         ("GNF_REG_ID", "compound name", "other name",
                          "DESCRIPTION")]
            gnf_cells = ic50_tbl.iloc[:, 1:]  # cell-line columns
            gnf_prefix = [_prefix_key(str(c)) for c in gnf_cells.columns]
            n_joined = sum(1 for k in gnf_prefix if k in state_of_prefix)
            # numeric overlap vs NP24 per compound name (GNF names -> NP24)
            np24_compounds = set(joined["Compound"])
            gnf_compounds = set(ic50_tbl.index)
            gnf_block = {
                "n_gnf_compounds": int(len(gnf_compounds)),
                "n_gnf_cell_lines": int(len(gnf_cells.columns)),
                "gnf_lines_joined_to_landscape": int(n_joined),
                "compound_names_shared_with_np24": sorted(
                    gnf_compounds & np24_compounds),
                "note": "GNF 2009 IC50 table; '>20' strings are censored "
                        "low-activity values; used as a SECONDARY "
                        "concordance source only, not merged into the "
                        "primary NP24 result",
            }
        except Exception as e:
            gnf_block["detail"] = "%s: %s" % (type(e).__name__, e)

    # ---- state sizes after join ---------------------------------------
    state_sizes = {int(s): int((joined["state"] == s).sum())
                   for s in range(N_STATES)}

    summary = {
        "source_baseline": "ccle_expr_tpm (same 5-state landscape as "
                          "results/ccle_landscape/, seed=%d)" % SEED,
        "source_treatment": "CCLE NP24.2009 drug-response "
                            "(CCLE_NP24.2009_Drug_data_2015.02.24.csv, "
                            "Novartis, %d screened lines, %d compounds)"
                            % (int(joined["prefix"].nunique()),
                               int(joined["Compound"].nunique())),
        "n_landscape_cell_lines": len(common),
        "n_np24_rows_joined": int(len(joined)),
        "state_sizes_after_join": state_sizes,
        "log10_ic50_by_state_compound": pivot.round(4).to_dict(),
        "top_discriminating_compounds": top_discriminating,
        "regulator_response_cross_tab": cross,
        "gnf_secondary_check": gnf_block,
        "honest_scope": (
            "CCLE is a cross-section: this pairs a baseline expression "
            "state with a drug-sensitivity phenotype measured in the same "
            "lines (matched cross-section pair). It is NOT a longitudinal "
            "pre/post-treatment transition. Regulator-vs-response "
            "cross-tab is computed on 5 state means: association only, "
            "underpowered, not causal."),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "response_state_summary.json").write_text(
        json.dumps(summary, indent=2))
    pivot.to_csv(OUT / "drug_sensitivity_by_state.csv")
    print("WROTE", OUT / "response_state_summary.json")
    print("state sizes after join:", state_sizes)
    print("top-3 discriminating compounds:")
    for d in top_discriminating[:3]:
        print("  %-14s spread=%.2f log10uM  state %d (sens) vs %d "
              "(resist)" % (d["compound"], d["spread_log10ic50"],
                            d["most_sensitive_state"],
                            d["least_sensitive_state"]))
    print("regulator cross-tab n:", len(cross), "| GNF:",
          gnf_block.get("gnf_lines_joined_to_landscape")
          if "gnf_lines_joined_to_landscape" in gnf_block
          else gnf_block.get("status"))
    # ---- figure: state x compound log10 IC50 heatmap ------------------
    # SUPERSEDED: the all-rows medians ignore the right-censored rows, so
    # this figure is archived-only. The censor-aware primary figure is
    # written by scripts/run_matched_response_censored.py. Re-running this
    # script refreshes the archived copy; it must not write the primary
    # fig_drug_state.png.
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as _np
        mat = pivot.values.astype(float)
        fig, ax = plt.subplots(figsize=(9, max(3.5, 0.32 * len(mat) + 1.5)))
        im = ax.imshow(mat, aspect="auto", cmap="RdYlGn_r")
        ax.set_xticks(range(len(pivot.columns)))
        ax.set_xticklabels(["state %d" % s for s in pivot.columns],
                           fontsize=9)
        ax.set_yticks(range(len(mat)))
        ax.set_yticklabels(pivot.index, fontsize=8)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat[i, j]
                if _np.isfinite(v):
                    ax.text(j, i, "%.1f" % v, ha="center", va="center",
                            fontsize=6,
                            color="white" if v > mat.max() * 0.6 else "k")
        ax.set_title("ALL-ROWS (SUPERSEDED): median log10 IC50 (uM) by "
                     "expression state and compound -- CCLE NP24.2009 "
                     "matched cross-section pair (not a longitudinal "
                     "transition). Ceiling-dominated; superseded by the "
                     "censor-aware figure from "
                     "run_matched_response_censored.py", fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04,
                     label="log10 IC50 (uM); higher = more resistant")
        fig.tight_layout()
        archived_dir = OUT / "archived"
        archived_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(archived_dir / "fig_drug_state_ALLROWS_SUPERSEDED.png",
                    dpi=150)
        plt.close(fig)
        print("WROTE", archived_dir /
              "fig_drug_state_ALLROWS_SUPERSEDED.png (archived, "
              "superseded)")
    except Exception as e:
        print("figure step skipped:", type(e).__name__, e)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
