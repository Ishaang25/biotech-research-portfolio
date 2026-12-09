"""
Project 15 — population-bias analysis on the REAL-data LOAFO result.

Closes the last P15 open item: family AUROC vs HLA population frequency.
Inputs:
  * results/loafo_real/loafo_real_summary.json  (MHCflurry vs NetMHCpan-4.0
    eluted-ligand HLA set; per-family AUROCs)
  * data/hla_frequencies/HLA-{A,B,C}.csv  (IGMM AF-database allele
    frequencies, one column per population: AFR, EAS, EUR, SAS, AMR)

Family "HLA-A02" (our specific-allele family key, no asterisk) is mapped to
AF-database rows "HLA-A*02:xx" by regex HLA-XNN -> HLA-X*NN, aggregated
across all sub-alleles; the family frequency is the mean over the 5
populations (per-population frequencies are also recorded so a population-
stratified Spearman can be recomputed from the JSON alone).

Output (results/loafo_real/):
  population_bias.json    Spearman(family freq, family AUROC) over the
                         benchmarked families + per-family freq/auroc table
  family_freq_auroc.csv
  fig_pop_bias_real.png   scatter + fit line

Association only (n families is small; a frequency-association is NOT a
causal claim that under-represented populations drive the AUROC drop).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "results" / "loafo_real" / "loafo_real_summary.json"
FREQ_DIR = ROOT / "data" / "hla_frequencies"
OUT = ROOT / "results" / "loafo_real"

POPULATIONS = ["AFR", "EAS", "EUR", "SAS", "AMR"]
FAM_RE = re.compile(r"^HLA-([ABC])(\d+)$")


def family_from_allele(allele: str):
    """'HLA-A*02:01' -> 'HLA-A02' (our LOAFO family key form); None else."""
    m = re.match(r"^HLA-([ABC])\*(\d+)", str(allele))
    if not m:
        return None
    return "HLA-%s%s" % (m.group(1), m.group(2))


def load_family_frequencies() -> dict:
    """family key -> {population: freq, 'mean': mean over populations}.

    A family's frequency is the sum over its sub-alleles (all *XX:YY rows
    with the same class+number), averaged over the 5 populations.
    """
    fam_freq: dict = {}
    for cls in "ABC":
        fp = FREQ_DIR / f"HLA-{cls}.csv"
        if not fp.exists():
            continue
        df = pd.read_csv(fp)
        fams = df["Allele"].map(family_from_allele)
        sub = df.loc[fams.notna(), POPULATIONS]
        sub = sub.assign(fam=fams[fams.notna()])
        for fam, grp in sub.groupby("fam"):
            s = grp.sum()
            rec = {p: float(s[p]) for p in POPULATIONS}
            rec["mean"] = float(np.mean([rec[p] for p in POPULATIONS]))
            fam_freq[fam] = rec
    return fam_freq


def main():
    d = json.loads(SUMMARY.read_text())
    fam_rows = [r for r in d["per_family"] if r.get("auroc") is not None]
    by_fam = {r["family"]: r["auroc"] for r in fam_rows}

    fam_freq = load_family_frequencies()
    tbl_rows, missing = [], []
    for fam, auroc in by_fam.items():
        if not FAM_RE.match(fam):
            missing.append(fam)
            continue
        fr = fam_freq.get(fam)
        if fr is None:
            missing.append(fam)
            continue
        rec = {"family": fam, "auroc": auroc, "freq_mean": fr["mean"]}
        rec.update({p: fr[p] for p in POPULATIONS})
        tbl_rows.append(rec)
    tbl = pd.DataFrame(tbl_rows)

    from scipy.stats import spearmanr
    out = {
        "n_families_with_freq_and_auroc": int(len(tbl)),
        "families_missing_from_af_db": missing,
    }
    if len(tbl) >= 3:
        rho, pval = spearmanr(tbl["freq_mean"], tbl["auroc"])
        out["spearman_freq_mean_vs_auroc"] = {
            "rho": round(float(rho), 4), "p": float(pval), "n": int(len(tbl))}
        per_pop = {}
        for pop in POPULATIONS:
            r2, p2 = spearmanr(tbl[pop], tbl["auroc"])
            per_pop[pop] = {"rho": round(float(r2), 4), "p": float(p2)}
        out["spearman_per_population"] = per_pop

    out["most_frequent_families"] = tbl.sort_values(
        "freq_mean", ascending=False).head(5) \
        [["family", "freq_mean", "auroc"]].to_dict("records")
    out["least_frequent_families"] = tbl.sort_values(
        "freq_mean").head(5)[["family", "freq_mean", "auroc"]].to_dict("records")
    out["interpretation"] = (
        "Spearman between family-level mean HLA frequency (IGMM AF database,"
        " 5 populations, averaged) and MHCflurry per-family AUROC on the"
        " NetMHCpan-4.0 eluted-ligand set. Association only: a significant"
        " rho would mean AUROC tracks family popularity; it is NOT evidence"
        " that under-represented populations cause the drop. n=%d"
        " families." % int(len(tbl)))

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "population_bias.json").write_text(json.dumps(out, indent=2))
    tbl.to_csv(OUT / "family_freq_auroc.csv", index=False)

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.scatter(tbl["freq_mean"], tbl["auroc"], s=50, color="#4c72b0")
    if "spearman_freq_mean_vs_auroc" in out:
        fit = np.polyfit(tbl["freq_mean"], tbl["auroc"], 1)
        xs = np.linspace(tbl["freq_mean"].min(), tbl["freq_mean"].max(), 50)
        ax.plot(xs, np.polyval(fit, xs), color="#c44e52", lw=1.5, label="fit")
        ax.text(
            0.03, 0.95,
            "Spearman rho = %.3f, p = %.3f (n=%d)" % (
                out["spearman_freq_mean_vs_auroc"]["rho"],
                out["spearman_freq_mean_vs_auroc"]["p"],
                out["spearman_freq_mean_vs_auroc"]["n"]),
            transform=ax.transAxes, va="top", fontsize=10,
            bbox=dict(boxstyle="round,pad=0.3", fc="#fff3cd", ec="#e0b34b"))
    ax.set_xlabel("Mean HLA family frequency (5 populations, IGMM AF db)")
    ax.set_ylabel("MHCflurry per-family AUROC "
                  "(NetMHCpan-4.0 eluted ligand)")
    ax.set_title("Population-bias scan — MHCflurry 2.5.37 real-data LOAFO",
                 fontsize=10)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig_pop_bias_real.png", dpi=150)
    plt.close(fig)

    print(json.dumps(out, indent=2))
    print("WROTE", OUT / "population_bias.json",
          OUT / "family_freq_auroc.csv", OUT / "fig_pop_bias_real.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
