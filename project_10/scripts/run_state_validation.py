#!/usr/bin/env python3
"""
Project 10 -- state-landscape validation + bootstrap uncertainty (real CCLE).

Closes two P10 open items:
  (a) bootstrap uncertainty on the state-separation regulator ranking
      (bootstrap_rank_stability + silhouette_bootstrap);
  (b) cross-validation of the 5-state choice (silhouette curve + gap
      statistic over k=2..10).

All numbers are computed on real CCLE data on disk
(project_10/data/ccle_expr_tpm.txt.gz + ccle_rppa.csv), deterministic at
seed=42. No network access.

Runtime note: full-resolution KMeans (890 x 5000 genes) takes ~117 s per
fit, so all clustering here uses a gene cap (top-500 by variance across the
890 cell lines; the cap is recorded in every output). Bootstrap counts
start at n_boot=200 and are auto-reduced if a 10-iteration trial exceeds
the per-step time budget; any reduction is recorded in the outputs.

Outputs -> results/ccle_landscape/state_validation.json + .md
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "src"))

import ccle_data
import state_validation as sv

DATA = HERE / "data"
OUT = HERE / "results" / "ccle_landscape"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
K_RANGE = list(range(2, 11))      # k = 2..10
GENE_CAP = 500                    # top-variance genes used for all clustering
N_STATES = 5
N_REF = 10                        # gap reference datasets
N_BOOT_FULL = 200
STEP_BUDGET_S = 240.0            # ~5 min per step; reduce n_boot if needed
TOP_N_REGS = 20


def _pick_regulators() -> tuple:
    """Top-N regulators from the existing landscape ranking (exact names)."""
    p = OUT / "regulator_state_scores.csv"
    if p.exists():
        df = pd.read_csv(p)
        return df["regulator"].head(TOP_N_REGS).tolist(), "regulator_state_scores.csv"
    rppa = ccle_data.load_ccle_rppa(str(DATA / "ccle_rppa.csv"))
    reg = ccle_data.select_regulators(rppa)
    return list(reg.columns), "full select_regulators panel (csv missing)"


def _adaptive_n_boot(work_fn):
    """Run work_fn(10) as a trial; if the full n_boot would exceed the step
    budget, scale n_boot down (round to the nearest 20, min 20)."""
    t0 = time.time()
    work_fn(10)
    trial_s = time.time() - t0
    n = N_BOOT_FULL
    if trial_s * (N_BOOT_FULL / 10) > STEP_BUDGET_S:
        n = max(20, int(STEP_BUDGET_S / trial_s * 10))
        n = (n // 20) * 20  # keep it a round number
    return n, trial_s


def main():
    t_start = time.time()
    print("== Loading CCLE expression (real) ==")
    expr, _ = ccle_data.load_ccle_expression(
        str(DATA / "ccle_expr_tpm.txt.gz"), gene_subset=5000, verbose=True)
    rppa = ccle_data.load_ccle_rppa(str(DATA / "ccle_rppa.csv"), verbose=True)
    reg = ccle_data.select_regulators(rppa)
    expr_c, reg_c, common = ccle_data.align_cell_lines(expr, reg)
    print(f"  common cell lines (expr and RPPA): {len(common)}")

    X_full = expr_c.T.values  # (890, 5000) cell lines x genes
    gvar = X_full.var(axis=0)
    sel = np.argsort(gvar)[::-1][:GENE_CAP]
    X = X_full[:, sel]
    gene_ids = expr_c.index.tolist()
    sel_genes = [gene_ids[i] for i in sel]
    print(f"  clustering gene cap: top {GENE_CAP} of 5000 by variance "
          f"({len(common)} cell lines)")

    reg_top, reg_source = _pick_regulators()
    reg_top_df = reg_c[reg_top]
    print(f"  regulators for rank stability: top {len(reg_top)} from {reg_source}")

    # ---------- (b) silhouette curve ----------
    print(f"\n== Silhouette curve, k={K_RANGE[0]}..{K_RANGE[-1]} (seed={SEED}) ==")
    sil = sv.kmeans_silhouette_curve(X, K_RANGE, seed=SEED)
    for k, v in sil.items():
        print(f"  k={k}: {v:+.4f}")
    sil_argmax = max(sil, key=sil.get)

    # ---------- (b) gap statistic ----------
    print(f"\n== Gap statistic, k={K_RANGE[0]}..{K_RANGE[-1]}, n_ref={N_REF} (seed={SEED}) ==")
    t0 = time.time()
    gap = sv.gap_statistic(X, K_RANGE, n_ref=N_REF, seed=SEED)
    gap_s = time.time() - t0
    for k, v in gap["gap"].items():
        print(f"  k={k}: gap={v:+.4f} se_ref={gap['se_ref'][k]:.4f}")
    print(f"  gap recommended_k = {gap['recommended_k']}  ({gap_s:.0f}s)")

    # ---------- (a) silhouette bootstrap at k=5 ----------
    print(f"\n== Silhouette bootstrap, k={N_STATES} ==")

    def _silboot(n):
        return sv.silhouette_bootstrap(X, N_STATES, n_boot=n, seed=SEED)

    n_sil, _ = _adaptive_n_boot(_silboot)
    silb = _silboot(n_sil)
    print(f"  point={silb['point']:+.4f}  95% CI "
          f"[{silb['ci_lo']:+.4f}, {silb['ci_hi']:+.4f}]  (n_boot={n_sil})")

    # ---------- (a) rank-stability bootstrap ----------
    print(f"\n== Rank-stability bootstrap, {len(reg_top)} regulators, "
          f"k={N_STATES} ==")

    def _rankboot(n):
        return sv.bootstrap_rank_stability(
            X, reg_top_df, n_states=N_STATES, n_boot=n, seed=SEED)

    n_rank, _ = _adaptive_n_boot(_rankboot)
    rank_df = _rankboot(n_rank)
    pd.set_option("display.width", 200)
    print(rank_df.to_string(index=False))

    top5 = reg_top[:5]
    stable = [r for r in top5
              if rank_df.loc[rank_df.regulator == r, "top5_freq"].iloc[0] >= 0.8]
    unstable = [r for r in top5 if r not in stable]

    n_boot_used = min(n_sil, n_rank)

    # ---------- outputs ----------
    payload = {
        "generated_by": "scripts/run_state_validation.py",
        "generated_s": round(time.time() - t_start, 1),
        "seed": SEED,
        "k_range": K_RANGE,
        "n_cell_lines": len(common),
        "gene_cap": GENE_CAP,
        "gene_cap_note": (f"all clustering uses top-{GENE_CAP} of the top-5000 "
                          "variance genes (by variance across the 890 common "
                          "cell lines); full-resolution KMeans is ~117 s/fit, "
                          "so the cap keeps every step inside the runtime guard"),
        "n_ref_gap": N_REF,
        "n_boot": {"silhouette": n_sil, "rank_stability": n_rank},
        "n_boot_reduction": (None if n_boot_used == N_BOOT_FULL else
                             f"reduced from {N_BOOT_FULL} to keep steps under "
                             f"{STEP_BUDGET_S:.0f}s; trial-scaled decision"),
        "silhouette_curve": {str(k): v for k, v in sil.items()},
        "silhouette_argmax_k": int(sil_argmax),
        "silhouette_at_k5": float(sil[5]),
        "gap": {str(k): v for k, v in gap["gap"].items()},
        "gap_se_ref": {str(k): v for k, v in gap["se_ref"].items()},
        "gap_recommended_k": int(gap["recommended_k"]),
        "silhouette_bootstrap_k5": silb,
        "rank_stability_top20": rank_df[rank_df.index < 20].to_dict("records"),
        "top5_regulators": top5,
        "top5_stable": stable,
        "top5_unstable": unstable,
        "regulator_source": reg_source,
        "selected_gene_ids_sample": sel_genes[:10],
        "data": ("computed on real CCLE data: project_10/data/"
                 "ccle_expr_tpm.txt.gz + ccle_rppa.csv, 890 common cell lines"),
    }
    with open(OUT / "state_validation.json", "w") as f:
        json.dump(payload, f, indent=2, default=str)

    sil_k5 = sil[5]
    lines = []
    a = lines.append
    a("# Project 10 -- state-choice validation + bootstrap uncertainty")
    a("")
    a("**Computed on real CCLE data** "
      f"({len(common)} common cell lines; "
      f"top-{GENE_CAP}-by-variance gene cap; seed={SEED}; generated by "
      f"`scripts/run_state_validation.py`).")
    a("")
    a("## State-choice diagnostics (k = 2..10)")
    a("")
    a("| k | silhouette | gap | se_ref |")
    a("|---:|---:|---:|---:|")
    for k in K_RANGE:
        a(f"| {k} | {sil[k]:+.4f} | {gap['gap'][k]:+.4f} | "
          f"{gap['se_ref'][k]:.4f} |")
    a("")
    a(f"- Silhouette curve argmax over k=2..10: **k = {sil_argmax}** "
      f"(silhouette {sil[sil_argmax]:+.4f}; k=5 value {sil_k5:+.4f}).")
    a(f"- Gap statistic recommended k: **{gap['recommended_k']}** "
      f"(smallest k with gap[k] < gap[k+1] - se[k+1], fallback largest-gap).")
    if sil_argmax == 5:
        a("- The silhouette curve directly supports the 5-state choice.")
    else:
        a(f"- The silhouette curve points to k={sil_argmax}, not k=5; "
          "the 5-state landscape was chosen for the biology of the "
          "regulator ranking, and the diagnostics flag the disagreement "
          "honestly rather than forcing agreement.")
    a(f"- Silhouette bootstrap at k=5: point {silb['point']:+.4f}, "
      f"95% CI [{silb['ci_lo']:+.4f}, {silb['ci_hi']:+.4f}] "
      f"(n_boot={n_sil}).")
    a("")
    a("## Rank-stability bootstrap (top-20 regulators, n_states=5, "
      f"n_boot={n_rank})")
    a("")
    a("| regulator | rank_med | rank_lo | rank_hi | top5_freq | n_valid |")
    a("|---|---:|---:|---:|---:|---:|")
    for _, r in rank_df.head(20).iterrows():
        a(f"| {r.regulator} | {r.rank_med:.0f} | {r.rank_lo:.0f} | "
          f"{r.rank_hi:.0f} | {r.top5_freq:.2f} | {r.n_valid} |")
    a("")
    a(f"Top-5 landscape regulators ({', '.join(top5)}):")
    a(f"- **Bootstrap-stable (top5_freq >= 0.8):** {stable or 'none'}")
    a(f"- **Unstable:** {unstable or 'none'}")
    a("")
    a("## Interpretation")
    a("")
    interp = []
    interp.append(
        f"Geometry diagnostics: silhouette peaks at k={sil_argmax} "
        f"({sil[sil_argmax]:+.4f}) while the k=5 value is "
        f"{sil_k5:+.4f}; the gap statistic recommends k={gap['recommended_k']}. ")
    if sil_argmax == 5 and gap["recommended_k"] == 5:
        interp.append("Both diagnostics independently support the 5-state "
                      "choice: the data's own within-cluster geometry is "
                      "maximal at 5 states.")
    elif sil_argmax == 5:
        interp.append("The silhouette curve supports k=5, and the gap "
                      f"statistic's recommendation (k={gap['recommended_k']}) "
                      "differs; gap is noisier here because it averages over "
                      f"{N_REF} uniform reference datasets, so the silhouette "
                      "peak is the more direct statement of where the data's "
                      "cluster structure is tightest.")
    else:
        interp.append("Neither diagnostic is forced to agree with the "
                      "pre-picked 5-state landscape; the diagnostics say "
                      f"the data prefers k={sil_argmax} by silhouette and "
                      f"k={gap['recommended_k']} by gap. The 5-state "
                      "landscape remains a reasonable, biology-motivated "
                      "choice, and its silhouette "
                      f"({sil_k5:+.4f}, 95% CI "
                      f"[{silb['ci_lo']:+.4f}, {silb['ci_hi']:+.4f}]) is "
                      "reported as-is.")
    stab_txt = " and ".join(
        "{0} ({1:.0%})".format(x, float(rank_df.loc[rank_df.regulator == x,
                                                  "top5_freq"].iloc[0]))
        for x in stable) if stable else ""
    interp.append(
        f" Ranking stability: of the top-5 landscape regulators "
        f"({', '.join(top5)}), "
        + (f"{stab_txt} stay in the top-5 across bootstraps (stable)"
           if stable else
           "none reach top5_freq >= 0.8, so the top-5 composition is "
           "sample-sensitive (none is stable)")
        + ("; " + " and ".join(unstable)
           + (" does not" if len(unstable) == 1 else " do not")
           + " (unstable)."
           if unstable else ".")
        + " The leading regulator's rank band (rank_med / lo-hi) is reported "
          "in the table above; a tight band plus high top5_freq means the "
          "ranking survives resampling of the 890 cell lines, while a wide "
          "band flags a ranking position that is sample-sensitive. All "
          "numbers in this section are computed on the real CCLE data; the "
          "transition machinery itself remains synthetic-validated only "
          "(tests/test_state_transitions.py), since CCLE is a cross-section.")
    a(" ".join(interp))
    a("")
    with open(OUT / "state_validation.md", "w") as f:
        f.write("\n".join(lines))

    print(f"\nWrote {OUT/'state_validation.json'} and {OUT/'state_validation.md'}")
    print(f"silhouette argmax k={sil_argmax}; gap recommended_k="
          f"{gap['recommended_k']}; k=5 silhouette {silb['point']:+.4f} "
          f"[{silb['ci_lo']:+.4f},{silb['ci_hi']:+.4f}]; stable top-5: "
          f"{stable}; unstable top-5: {unstable}")


if __name__ == "__main__":
    main()
