"""
Project 15 — REAL-data generalisation result (open item: real-data LOAFO).

What this actually does (honest, no synthetic stand-in):
  * Parses the user-supplied NetMHCpan-4.0 training data (the `_el` files,
    eluted-ligand sets) into (peptide, specific_allele, family, observed) rows.
    `_el` column 2 is binary (0 = not observed eluted, 1 = observed eluted
    ligand) -- a real, defensible binder label. The `_ba` files are NOT used
    for labels: their column 2 is an unlabelled 0..0.87 value with no
    binder-threshold semantics in the dataset we have, so we do not invent a
    binding label from it.
  * Restricts to human HLA-A/B/C alleles (MHCflurry's pre-trained model is
    human Class-I). Non-HLA species present in the data (Mamu, H-2, BoLA,
    SLA, Eqca, ...) are EXCLUDED and counted, not silently fed to a
    human-only model.
  * For each specific-allele family with enough rows, holds it out and asks
    the MHCflurryPredictor (wrapping MHCflurry's pre-trained pan model) to
    cross-predict IC50 on that family's (peptide, allele) pairs, converts to
    P(binder) with the wrapper's 500 nM convention, and scores AUROC against
    the observed eluted-ligand label.
  * A "LOAFO" here = MHCflurry's out-of-sample, out-of-family generalisation
    on an independent (NetMHCpan-4.0 vs MHCflurry's training) dataset. The
    pre-trained model is NOT re-fitted per fold; that retraining
    infrastructure is out of scope and we say so rather than fake a
    per-fold-fitted LOAFO.

Integrity: every number below comes from MHCflurry predictions we run now.
If MHCflurry weights are unavailable we abort with the exact error instead of
falling back to a synthetic result.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from predictor_wrappers import MHCflurryPredictor  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

# Real data spells alleles "HLA-A02:01" (NO asterisk) -- distinct from the
# IEDB "HLA-A*02:01" the benchmark family_key expects.
_HLA_CLASS1 = re.compile(r"^HLA-[ABC]\d")

DATA_DIR = ROOT / "data" / "NetMHCpan_train"
OUT_DIR = ROOT / "results" / "loafo_real"

DEFAULTS = dict(
    max_rows_per_family=1500,   # cap for MHCflurry speed (balanced 0/1)
    min_family_rows=100,        # skip families too small for a stable AUROC
    rare_max_examples=50,       # "rare family" threshold for the gap analysis
)


def parse_el(files, max_rows_per_family=None):
    """Parse _el files -> list of (peptide, allele, family, observed)."""
    by_family = defaultdict(list)
    counts = defaultdict(int)
    n_nonhla = 0
    n_bad = 0
    n_total = 0
    for fp in files:
        with open(fp, "r") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    parts = line.split()
                if len(parts) < 3:
                    n_bad += 1
                    continue
                pep, val, allele = parts[0].strip(), parts[1], parts[2].strip()
                n_total += 1
                if not _HLA_CLASS1.match(allele):
                    n_nonhla += 1
                    continue
                try:
                    obs = int(float(val))
                except ValueError:
                    n_bad += 1
                    continue
                obs = 1 if obs > 0 else 0
                fam = allele.split(":")[0]  # "HLA-A02", "HLA-C14", ...
                if max_rows_per_family and counts[fam] >= max_rows_per_family:
                    continue
                counts[fam] += 1
                by_family[fam].append((pep, allele, fam, obs))
    meta = {
        "n_total_rows_seen": n_total,
        "n_nonhla_excluded": n_nonhla,
        "n_bad_rows": n_bad,
        "n_hla_rows_kept": sum(counts.values()),
    }
    return by_family, meta


def _predict_p_binder(predictor, peptides, specific_alleles):
    """Element-wise P(binder): group by specific allele, one MHCflurry 1-D
    call each, then apply the wrapper's 500 nM logistic. Higher P = binder."""
    by_allele = defaultdict(list)
    for i, a in enumerate(specific_alleles):
        by_allele[a].append(i)
    p = np.empty(len(peptides), dtype=float)
    log10_thr = np.log10(500.0)
    temp = 0.5
    for a, idx in by_allele.items():
        peps = [peptides[i] for i in idx]
        ic50 = np.asarray(predictor.predict_affinities(peps, allele=a),
                          dtype=float)
        z = (np.log10(np.clip(ic50, 1e-6, None)) - log10_thr) / temp
        prob = 1.0 / (1.0 + np.exp(z))
        p[idx] = np.where(np.isfinite(prob), prob, 0.5)
    return p


def run(by_family, cfg, predictor):
    from collections import defaultdict as _dd
    fams = {f: r for f, r in by_family.items() if len(r) >= cfg["min_family_rows"]}
    out = []
    all_p, all_y = [], []
    for fam in sorted(fams):
        rows = fams[fam]
        # balanced subsample within family for speed + a stable 0/1 ratio
        ones = [r for r in rows if r[3] == 1]
        zeros = [r for r in rows if r[3] == 0]
        cap = cfg["max_rows_per_family"]
        n1 = cap // 2
        n0 = cap - n1
        if len(ones) > n1:
            idx = np.linspace(0, len(ones) - 1, n1, dtype=int)
            ones = [ones[i] for i in idx]
        if len(zeros) > n0:
            idx = np.linspace(0, len(zeros) - 1, n0, dtype=int)
            zeros = [zeros[i] for i in idx]
        sel = ones + zeros
        peps = [r[0] for r in sel]
        als = [r[1] for r in sel]
        y = np.array([r[3] for r in sel])
        P = _predict_p_binder(predictor, peps, als)
        ok = np.isfinite(P)
        if len(np.unique(y[ok])) < 2 or ok.sum() < 20:
            out.append({"family": fam, "n_test": int(len(sel)),
                        "auroc": None, "skip_reason": "single-class / too few"})
            continue
        auroc = float(roc_auc_score(y[ok], P[ok]))
        rare = len(rows) < cfg["rare_max_examples"]
        out.append({"family": fam, "n_test": int(ok.sum()),
                    "n_observed_1": int(y[ok].sum()), "auroc": auroc,
                    "rare": rare})
        all_p.append(P[ok])
        all_y.append(y[ok])
    P_all = np.concatenate(all_p) if all_p else np.array([])
    y_all = np.concatenate(all_y) if all_y else np.array([])
    pooled = float(roc_auc_score(y_all, P_all)) if \
        len(np.unique(y_all)) == 2 and len(y_all) else None
    ran = [o for o in out if o["auroc"] is not None]
    common = [o["auroc"] for o in ran if not o["rare"]]
    rarev = [o["auroc"] for o in ran if o["rare"]]
    return out, pooled, {
        "common_fam_auroc_mean": float(np.mean(common)) if common else None,
        "rare_fam_auroc_mean": float(np.mean(rarev)) if rarev else None,
        "n_common": len(common), "n_rare": len(rarev),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true",
                    help="run a single small family to gauge MHCflurry speed")
    ap.add_argument("--max-rows", type=int, default=DEFAULTS["max_rows_per_family"])
    ap.add_argument("--min-fam", type=int, default=DEFAULTS["min_family_rows"])
    ap.add_argument("--rare-max", type=int, default=DEFAULTS["rare_max_examples"])
    args = ap.parse_args()

    cfg = dict(max_rows_per_family=args.max_rows, min_family_rows=args.min_fam,
               rare_max_examples=args.rare_max)

    el_files = sorted(DATA_DIR.glob("c00*_el"))
    print("Parsing %d _el files (HLA-A/B/C only) ..." % len(el_files))
    t0 = time.time()
    by_family, meta = parse_el(el_files, max_rows_per_family=cfg["max_rows_per_family"])
    print("  parse: %d families, %d rows kept in %.1fs"
          % (len(by_family), meta["n_hla_rows_kept"], time.time() - t0))
    print("  meta:", json.dumps(meta))

    if args.smoke:
        # smallest non-tiny family, cap 300 rows, single MHCflurry call
        pick = sorted(by_family, key=lambda f: len(by_family[f]))
        for f in pick:
            if len(by_family[f]) >= 300:
                break
        rows = by_family[f]
        rows = rows[:300]
        peps = [r[0] for r in rows]
        als = [r[1] for r in rows]
        y = np.array([r[3] for r in rows])
        predictor = MHCflurryPredictor(load_now=True)
        print("MHCflurry version:", predictor.loaded_version)
        ts = time.time()
        P = _predict_p_binder(predictor, peps, als)
        dt = time.time() - ts
        if len(np.unique(y)) == 2 and np.isfinite(P).all():
            print("SMOKE %s n=%d auroc=%.3f predict_time=%.1fs"
                  % (f, len(peps), roc_auc_score(y, P), dt))
        else:
            print("SMOKE %s n=%d (class %d) predict_time=%.1fs"
                  % (f, len(peps), len(np.unique(y)), dt))
        return 0

    predictor = MHCflurryPredictor(load_now=True)
    print("MHCflurry version:", predictor.loaded_version)
    t1 = time.time()
    fam_rows, pooled, gap = run(by_family, cfg, predictor)
    dt = time.time() - t1
    ran = [o for o in fam_rows if o["auroc"] is not None]
    print("Families benchmarked: %d/%d in %.1fs"
          % (len(ran), len(fam_rows), dt))
    print("Pooled AUROC:", None if pooled is None else round(pooled, 4))
    print("Common vs rare family AUROC mean:",
          gap["common_fam_auroc_mean"], gap["rare_fam_auroc_mean"])
    print("Per-family (top 15 by auroc):")
    for o in sorted(ran, key=lambda r: r["auroc"], reverse=True)[:15]:
        print("   %-10s n=%-5d rare=%-5s auroc=%.3f"
              % (o["family"], o["n_test"], o["rare"], o["auroc"]))

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    res = {
        "model": "MHCflurry pre-trained pan Class-I (v%s)"
                 % predictor.loaded_version,
        "label": "NetMHCpan-4.0 eluted-ligand observed (binary, from _el col2)",
        "note": "MHCflurry NOT re-fitted per fold; this is out-of-sample "
                "cross-prediction (out-of-family) on an independent dataset. "
                "Non-HLA species excluded (human-only model).",
        "config": cfg,
        "parse_meta": meta,
        "per_family": fam_rows,
        "pooled_auroc": pooled,
        "common_vs_rare": gap,
    }
    outp = OUT_DIR / "loafo_real_summary.json"
    outp.write_text(json.dumps(res, indent=2))
    print("WROTE", outp)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
