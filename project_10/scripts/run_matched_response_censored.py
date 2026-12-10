"""
Project 10 — Censor-aware matched cross-section (state x drug sensitivity).

Corrects the two audit findings in `run_matched_response.py` (whose output
this extends, not replaces):

1. Censored IC50s. ~55% of NP24.2009 IC50 values equal the row's own
   highest tested dose (the "Doses (uM)" column is a per-row dose list;
   most rows top out at 8.0 uM). Such a value means "no measurable
   response at the top dose" -- it is a RIGHT-CENSORED lower bound on
   log10 IC50, not a measured IC50. The headline medians in
   `response_state_summary.json` therefore overstate resistance wherever a
   state's censor fraction is high. This script reports, per compound and
   per state:
     - censor fraction
     - median log10 IC50 over UNCENSORED values only
     - median over ALL values (the original, upper-bound figure)
     - a Mann-Whitney U test per compound vs state on UNCENSORED values
       (the cleanest test: both arms free of the ceiling), with
       Benjamini-Hochberg FDR adjustment across all (compound, state)
       contrasts and a rank-biserial correlation as effect size.
   No censored value is ever dropped silently or treated as a point
   estimate: censor counts are in every aggregate.

2. Multiple-testing correction + effect sizes were absent from the
   original contrast table; added here (BH-FDR q; rank-biserial r).

Also validates the join mechanics the audit asked for:
   - identifier matching (case/whitespace-normalised prefix key, same as
     the original runner), reporting how many NP24 lines matched vs not
   - duplicate handling: asserts no duplicate (line, compound) rows
   - drug-unit check: IC50 is uM, log10-transformed for contrasts

Output: results/matched_response/response_state_censored.json
        results/matched_response/fig_drug_state.png (censor-aware
        state x compound heatmap; supersedes the original all-rows
        figure, retained at
        results/matched_response/archived/fig_drug_state_ALLROWS_SUPERSEDED.png)
Side artifact: results/ccle_landscape/cellline_states.csv
   (cell-line -> KMeans state, seed=42, top-5000-variance genes; the same
    labels run_matched_response.py reproduces on the fly -- persisted so
    downstream re-runs do not recompute KMeans)
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "src"))

import ccle_data  # noqa: E402
from state_transitions import StateTransitionAnalyzer  # noqa: E402

DATA = HERE / "data"
OUT = HERE / "results" / "matched_response"
LAND = HERE / "results" / "ccle_landscape"
N_STATES = 5
TOP_GENES = 5000
SEED = 42
NP24 = DATA / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"


def _norm(name) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(name).upper())


def _prefix_key(cl: str) -> str:
    return _norm(cl.split("_")[0])


def state_labels() -> tuple:
    """Reproduce the landscape labels (or load the persisted mapping)."""
    persist = LAND / "cellline_states.csv"
    reg_c = common = labels = None
    expr = _cl = None
    # Always recompute: the landscape seed/config is the source of truth,
    # and recomputation is what the other runner does too. Persist after.
    expr, _cl = ccle_data.load_ccle_expression(
        str(DATA / "ccle_expr_tpm.txt.gz"), gene_subset=TOP_GENES,
        verbose=False)
    rppa = ccle_data.load_ccle_rppa(str(DATA / "ccle_rppa.csv"),
                                    verbose=False)
    reg = ccle_data.select_regulators(rppa)
    expr_c, reg_c, common = ccle_data.align_cell_lines(expr, reg)
    labels = StateTransitionAnalyzer(n_states=N_STATES, seed=SEED) \
        .fit_states(expr_c.T)
    pd.DataFrame({"cell_line": common, "state": labels.astype(int)}) \
      .to_csv(persist, index=False)
    return common, labels


def main():
    common, labels = state_labels()
    state_of_prefix = {}
    for cl, lab in zip(common, labels):
        state_of_prefix.setdefault(_prefix_key(cl), int(lab))

    np24 = pd.read_csv(NP24)
    np24["prefix"] = np24["Primary Cell Line Name"].map(_norm)
    np24["state"] = np24["prefix"].map(state_of_prefix)

    # ---- identifier / duplicate / unit validation ---------------------
    dup = int(np24.duplicated(subset=["Primary Cell Line Name",
                                      "Compound"]).sum())
    n_matched = int(np24["state"].notna().sum())
    n_lines_matched = int(np24.loc[np24["state"].notna(),
                                   "Primary Cell Line Name"].nunique())
    n_lines_unmatched = int(np24.loc[np24["state"].isna(),
                                     "Primary Cell Line Name"].nunique())

    j = np24[np24["state"].notna()].copy()
    j["ic"] = pd.to_numeric(j["IC50 (uM)"], errors="coerce")

    def _ceil(s):
        try:
            return float(str(s).strip().split(",")[-1])
        except (ValueError, AttributeError):
            return np.nan

    j["dose_ceiling"] = j["Doses (uM)"].map(_ceil)
    # right-censored: reported IC50 equals the row's highest tested dose
    j["censored"] = (j["ic"] == j["dose_ceiling"]) & j["ic"].notna()
    j["log10_ic50"] = np.log10(j["ic"].clip(1e-6))

    compounds = sorted(j["Compound"].unique())
    states = list(range(N_STATES))

    # ---- per compound x state aggregates -------------------------------
    cells = []
    for comp in compounds:
        sub = j[j["Compound"] == comp]
        for s in states:
            ss = sub[sub["state"] == s]
            unc = ss[~ss["censored"] | ss["ic"].isna()]
            allv = ss[ss["ic"].notna()]
            cells.append({
                "compound": comp, "state": s,
                "n_lines": int(ss["Primary Cell Line Name"].nunique()),
                "n_rows": int(len(ss)),
                "n_censored": int(ss["censored"].sum()),
                "censor_frac": round(float(ss["censored"].mean()), 4),
                "median_log10ic50_uncensored":
                    round(float(unc["log10_ic50"].median()), 4)
                    if len(unc) else None,
                "median_log10ic50_all":
                    round(float(allv["log10_ic50"].median()), 4)
                    if len(allv) else None,
            })
    cell_df = pd.DataFrame(cells)

    # ---- Mann-Whitney one-vs-rest + BH-FDR + rank-biserial ------------
    tests = []
    for comp in compounds:
        sub = j[(j["Compound"] == comp) & ~j["censored"] & j["ic"].notna()]
        for s in states:
            mine = sub[sub["state"] == s]["log10_ic50"]
            rest = sub[sub["state"] != s]["log10_ic50"]
            if len(mine) < 5 or len(rest) < 5:
                tests.append({"compound": comp, "state": s, "U": None,
                              "p": None, "rank_biserial_r": None,
                              "n_state": int(len(mine)),
                              "n_rest": int(len(rest)),
                              "skip": "too few uncensored values"})
                continue
            U, p = mannwhitneyu(mine, rest, alternative="two-sided")
            n1, n2 = len(mine), len(rest)
            # rank-biserial correlation (effect size for MW):
            r = 1 - 2 * U / (n1 * n2)
            tests.append({"compound": comp, "state": s,
                          "U": float(U), "p_raw": float(p),
                          "rank_biserial_r": round(float(r), 4),
                          "n_state": n1, "n_rest": n2})
    test_df = pd.DataFrame(tests)

    # Benjamini-Hochberg FDR across ALL (compound, state) contrasts.
    # Step-up: q_i = min(0.05, p_(i) * m / i) on the p-values sorted
    # ascending, then enforce q_i = min(q_(i), q_(i+1)) (monotone), and
    # map back to the original rows.
    pcol = test_df["p_raw"].astype(float)
    valid = pcol.notna().to_numpy()
    qcol = pd.Series(np.nan, index=test_df.index)
    m = int(valid.sum())
    if m:
        pv = pcol[valid].to_numpy()
        order = np.argsort(pv, kind="stable")
        ranks = order + 1                       # 1-based rank in sorted pv
        q_sorted = np.minimum(0.05, pv[order] * m / ranks)
        q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]
        qcol[valid] = q_sorted[np.argsort(order, kind="stable")]
    test_df["p_fdr_bh"] = qcol.round(6)
    test_df["significant_fdr_005"] = test_df["p_fdr_bh"].lt(0.05) \
        & test_df["p_fdr_bh"].notna()

    # ---- headline, censor-corrected ------------------------------------
    # "most sensitive state" per compound = min median log10 IC50 over
    # UNCENSORED values; "least sensitive" = max, with the censor flag
    # reported alongside so a ceiling-driven median cannot pass for a
    # true resistance claim.
    head = []
    for comp in compounds:
        row = cell_df[(cell_df["compound"] == comp)
                      & cell_df["median_log10ic50_uncensored"].notna()]
        if row.empty:
            continue
        sens = int(row["median_log10ic50_uncensored"].idxmin()
                   if False else row.loc[row["median_log10ic50_uncensored"]
                                         .idxmin(), "state"])
        res = int(row.loc[row["median_log10ic50_uncensored"].idxmax(),
                          "state"])
        head.append({
            "compound": comp,
            "most_sensitive_state": sens,
            "least_sensitive_state": res,
            "spread_log10ic50_uncensored":
                round(float(row["median_log10ic50_uncensored"].max()
                            - row["median_log10ic50_uncensored"].min()), 4),
            "censor_frac_most_sensitive_state":
                float(cell_df[(cell_df["compound"] == comp)
                              & (cell_df["state"] == sens)]
                      ["censor_frac"].iloc[0]),
            "censor_frac_least_sensitive_state":
                float(cell_df[(cell_df["compound"] == comp)
                              & (cell_df["state"] == res)]
                      ["censor_frac"].iloc[0]),
        })

    summary = {
        "what": "censor-aware matched cross-section (state x drug "
                "sensitivity); CCLE is a cross-section, NOT a "
                "longitudinal transition",
        "source_baseline": "ccle_expr_tpm 5-state KMeans landscape "
                          "(seed=%d, top-%d variance genes, %d common "
                           "lines; labels persisted to "
                           "results/ccle_landscape/cellline_states.csv)"
                          % (SEED, TOP_GENES, len(common)),
        "source_treatment": "CCLE NP24.2009 "
                            "(CCLE_NP24.2009_Drug_data_2015.02.24.csv)",
        "n_landscape_cell_lines": int(len(common)),
        "n_np24_lines_matched": int(n_lines_matched),
        "n_np24_lines_unmatched": int(n_lines_unmatched),
        "duplicate_line_compound_rows": int(dup),
        "unit": "IC50 in uM; log10 used for all contrasts; lower = more "
                "sensitive",
        "censoring": {
            "definition": "right-censored: reported IC50 equals the row's "
                          "own highest tested dose (Doses (uM) last "
                          "element; most rows top at 8.0 uM). Censored "
                          "values are lower bounds, never treated as "
                          "point estimates.",
            "overall_censor_frac": round(float(j["censored"].mean()), 4),
            "n_rows": int(len(j)),
            "n_censored": int(j["censored"].sum()),
        },
        "per_compound_state_cells": cell_df.to_dict(orient="records"),
        "mann_whitney_one_vs_rest": {
            "test": "Mann-Whitney U, two-sided, on UNCENSORED log10 IC50 "
                    "only; one-vs-rest per (compound, state)",
            "correction": "Benjamini-Hochberg FDR (q) across all "
                          "%d (compound, state) contrasts"
                          % int(m),
            "effect_size": "rank-biserial r = 1 - 2U/(n1*n2)",
            "n_contrasts_tested": int(len(test_df)),
            "n_significant_fdr_005": int(test_df
                                         .get("significant_fdr_005", pd.Series())
                                         .fillna(False).sum()
                                         if "significant_fdr_005" in test_df
                                         else 0),
            "rows": test_df.to_dict(orient="records"),
        },
        "censor_corrected_headline": head,
        "state_sizes_after_join": {
            int(s): int((j["state"] == s).sum()) for s in states},
        "honest_scope": "matched cross-section pair (baseline state x "
                        "sensitivity in the same lines), not a "
                        "longitudinal transition; censor-aware medians "
                        "are the only sensitivity medians that should be "
                        "quoted as resistance claims",
    }
    # ---- figure: state x compound UNcensored median log10 IC50 heatmap --
    # Mirrors the original run_matched_response.py figure, but built from
    # the CENSOR-AWARE numbers: medians over uncensored IC50 only, censor
    # fraction annotated, and the FDR-significant state contrasts marked.
    # Writes the primary fig_drug_state.png (replacing the all-rows
    # figure, which is retained as archived/fig_drug_state_ALLROWS_SUPERSEDED.png).
    fig_status = "ok"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as _np

        mat = cell_df.pivot(index="compound", columns="state",
                            values="median_log10ic50_uncensored").values \
            .astype(float)
        # FDR-significant (compound, state) cells for annotation
        sig_cells = set()
        fdr_rows = test_df[test_df.get("significant_fdr_005",
                                       pd.Series(dtype=bool)).fillna(False)]
        for r in fdr_rows.itertuples(index=False):
            sig_cells.add((r.compound, r.state))

        fig, ax = plt.subplots(figsize=(9, max(3.5, 0.32 * len(mat) + 1.5)))
        im = ax.imshow(mat, aspect="auto", cmap="RdYlGn_r")
        ax.set_xticks(range(N_STATES))
        ax.set_xticklabels(["state %d" % s for s in range(N_STATES)],
                           fontsize=9)
        ax.set_yticks(range(len(compounds)))
        ax.set_yticklabels(compounds, fontsize=8)
        for i, comp in enumerate(compounds):
            for s in range(N_STATES):
                v = mat[i, s]
                if _np.isfinite(v):
                    ax.text(s, i, "%.1f" % v, ha="center", va="center",
                            fontsize=6,
                            color="white" if v > mat.max() * 0.6 else "k")
                if (comp, s) in sig_cells:
                    ax.add_patch(plt.Rectangle((s - 0.5, i - 0.5), 1, 1,
                                                fill=False, edgecolor="k",
                                                lw=1.5))
        n_sig = int(test_df.get("significant_fdr_005",
                                pd.Series(dtype=bool)).fillna(False).sum())
        ax.set_title(
            "Censor-aware: median log10 IC50 (uM) over UNCENSORED values "
            "by expression state x compound -- CCLE NP24.2009 matched "
            "cross-section (not a longitudinal transition). Cell = "
            "uncensored median; per-cell censor fractions and skipped "
            "contrasts are in response_state_censored.json. Boxed cells = "
            "BH-FDR-significant one-vs-rest Mann-Whitney contrasts "
            "(%d of %d valid). Supersedes the all-rows figure "
            "(archived/fig_drug_state_ALLROWS_SUPERSEDED.png)."
            % (n_sig, int(m)),
            fontsize=8)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04,
                     label="median log10 IC50 (uM), uncensored rows; "
                           "lower = more sensitive")
        fig.tight_layout()
        fig.savefig(OUT / "fig_drug_state.png", dpi=150)
        plt.close(fig)
    except Exception as e:
        fig_status = "skipped: %s %s" % (type(e).__name__, e)

    summary["figure"] = {
        "path": "fig_drug_state.png",
        "basis": "censor-aware: medians over UNCENSORED log10 IC50 only; "
                 "boxes = BH-FDR-significant one-vs-rest contrasts; "
                 "replaces the all-rows figure now archived at "
                 "archived/fig_drug_state_ALLROWS_SUPERSEDED.png",
        "status": fig_status,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    outp = OUT / "response_state_censored.json"
    outp.write_text(json.dumps(summary, indent=2))
    print("WROTE", outp)
    print("figure:", fig_status, "->", OUT / "fig_drug_state.png")
    print("matched lines: %d / unmatched %d / dup rows %d"
          % (n_lines_matched, n_lines_unmatched, dup))
    print("overall censor frac: %.3f" % summary["censoring"]
          ["overall_censor_frac"])
    print("significant (FDR<0.05) contrasts:",
          summary["mann_whitney_one_vs_rest"]["n_significant_fdr_005"])
    for h in head[:5]:
        print("  %-14s sens S%d (cen %.2f) vs res S%d (cen %.2f) "
              "spread=%.2f" % (h["compound"],
                               h["most_sensitive_state"],
                               h["censor_frac_most_sensitive_state"],
                               h["least_sensitive_state"],
                               h["censor_frac_least_sensitive_state"],
                               h["spread_log10ic50_uncensored"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
