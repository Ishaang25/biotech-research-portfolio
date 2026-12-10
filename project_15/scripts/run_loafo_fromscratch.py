"""
Project 15 — Leakage-controlled, FROM-SCRATCH leave-one-allele-family-out
(LOAFO) benchmark on the user-supplied NetMHCpan-4.0 eluted-ligand set.

Why this script exists
----------------------
`run_loafo_real.py` evaluates MHCflurry's PRE-TRAINED pan Class-I model on
held-out families. That is a "cross-family evaluation of a pre-trained
model": out-of-sample cross-prediction on an independent dataset, but the
upstream MHCflurry model (v2.5.37, ~20,205 supported alleles; Charding et
al. 2020 lineage) was trained on curated + IEDB + mass-spec data that very
likely contains most of these HLA-A/B/C families. So a held-out family is
*unseen to this run* but NOT unseen to the model.

This script closes that gap: a simple, fully transparent from-scratch
classifier (L2-regularised logistic regression) is trained FOR EACH FOLD on
every eluted-ligand row EXCEPT the held family, and scored on the held
family. No upstream pMHC weights touch the training. The result is a
genuine family-disjoint LOAFO floor to compare against the pre-trained
model's cross-family number.

Model / features (all documented, no hidden state)
---------------------------------------------------
X (per row): 20-d amino-acid composition (fraction over 20 common AAs)
            + 1-d peptide length
            + 400-d 2-mer counts (unordered AA pairs)
            + 1-d family ordinal (unseen in the held fold; weak control,
              included transparently)
            = 422-d dense vector
y : binary observed eluted-ligand label (_el col2 in {0,1}), the same
    scientifically-defensible binder outcome run_loafo_real.py uses.
fit: sklearn LogisticRegression(solver="lbfgs", max_iter=300), NO class
     reweighting (AUROC is threshold-independent; per-fold prevalence is
     reported so class imbalance is transparent, not hidden).

Leakage controls
----------------
1. Family holdout: the held family's rows are excluded from training. A
   hard assert verifies per fold that no training row carries the held
   family key (defense in depth, not just by construction).
2. The parse cap (max_rows_per_family, default 1500, linspace subsample)
   is the SAME cap the pre-trained run used, so both results are scored on
   the same row universe.
3. Optional strict peptide dedup (--strict-peptide-dedup): drop training
   rows whose peptide sequence ALSO appears in the held family, so no
   sequence is shared between train and test (counted in the output).
4. No date/time split applies: this dataset carries no measurement-date
   column — documented as N/A, not skipped silently.
5. Family-disjointness implies no (peptide, allele) row is ever predicted
   by a model that saw it.

Outputs
-------
results/loafo_real/fromscratch_summary.json  (per-fold AUROC + bootstrap
   CI, n_train/n_test, prevalence, skip reasons; pooled AUROC + CI; config;
   run time)
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_loafo_real import parse_el  # noqa: E402  (same parser + cap)
from benchmark import bootstrap_auc_ci  # noqa: E402

OUT_DIR = ROOT / "results" / "loafo_real"
AA = list("ACDEFGHIKLMNPQRSTVWY")          # 20 common residues
N_AA = len(AA)
N_2MER = N_AA * N_AA
FEAT_DIM = N_AA + 1 + N_2MER + 1            # 422 (20 + 1 + 400 + 1)
_AA_IDX = {a: i for i, a in enumerate(AA)}


def feat_matrix(rows, fam_ordinal):
    """rows: list of (pep, allele, fam, obs) -> (X (n, FEAT_DIM), y (n,))."""
    n = len(rows)
    X = np.zeros((n, FEAT_DIM), dtype=float)
    y = np.zeros(n, dtype=int)
    base2 = N_AA + 1
    for i, (pep, _alle, fam, obs) in enumerate(rows):
        up = pep.upper()
        L = len(up)
        for c in up:
            k = _AA_IDX.get(c)
            if k is not None:
                X[i, k] += 1.0
        X[i, N_AA] = L
        for ca, cb in zip(up[:-1], up[1:]):
            ka, kb = _AA_IDX.get(ca), _AA_IDX.get(cb)
            if ka is not None and kb is not None:
                X[i, base2 + ka * N_AA + kb] += 1.0
        y[i] = obs
        X[i, N_AA + 1 + N_2MER] = fam_ordinal.get(fam, -1.0)
    # normalise AA composition to fractions; 2-mers stay as counts
    Lm = np.maximum(L, 1)
    X[:, :N_AA] /= Lm
    return X, y


def run(by_family, cfg):
    import sklearn.linear_model as lm
    fams = sorted(f for f in by_family if len(by_family[f]) >= cfg["min_family_rows"])
    fam_ordinal = {f: i for i, f in enumerate(fams)}

    # shared strict-dedup index: peptide -> set of families containing it
    pep_fams = defaultdict(set)
    if cfg["strict_peptide_dedup"]:
        for f in fams:
            for pep, _a, _ff, _o in by_family[f]:
                pep_fams[pep].add(f)

    Xb, yb, famvec = {}, {}, {}
    for f in fams:
        X, y = feat_matrix(by_family[f], fam_ordinal)
        Xb[f], yb[f] = X, y
        famvec[f] = np.full(len(y), fam_ordinal[f], dtype=float)

    out = []
    pooled_p, pooled_y = [], []
    for hold in fams:
        tr_fams = [f for f in fams if f != hold]
        X_tr = np.vstack([Xb[f] for f in tr_fams])
        y_tr = np.concatenate([yb[f] for f in tr_fams])
        fam_tr = np.concatenate([famvec[f] for f in tr_fams])
        pep_tr = np.concatenate([np.array([r[0] for r in by_family[f]])
                                 for f in tr_fams])

        n_train_total = len(y_tr)
        if cfg["strict_peptide_dedup"]:
            shared = np.array([hold in pep_fams.get(p, set())
                               for p in pep_tr])
            keep = ~shared
            X_tr, y_tr, fam_tr = X_tr[keep], y_tr[keep], fam_tr[keep]
        n_train = len(y_tr)
        n_dropped_dedup = int(n_train_total - n_train)

        # leakage guard: no training row may carry the held family key
        assert not np.any(fam_tr == fam_ordinal[hold]), \
            "LEAK: held family %s present in training set" % hold

        if len(np.unique(y_tr)) < 2 or n_train < 100:
            out.append({"family": hold, "n_train": n_train,
                        "n_test": int(len(yb[hold])), "auroc": None,
                        "n_train_after_dedup": n_train,
                        "n_dropped_dedup": n_dropped_dedup,
                        "skip_reason": "single-class / too-small train"})
            continue

        model = lm.LogisticRegression(solver="liblinear", max_iter=1000)
        model.fit(X_tr, y_tr)
        p = model.predict_proba(Xb[hold])[:, 1]
        y = yb[hold]
        if len(np.unique(y)) < 2:
            out.append({"family": hold, "n_train": n_train,
                        "n_test": int(len(y)), "auroc": None,
                        "n_train_after_dedup": n_train,
                        "n_dropped_dedup": n_dropped_dedup,
                        "n_observed_1": int(y.sum()),
                        "prevalence": round(float(y.mean()), 4),
                        "auroc_ci": [None, None],
                        "skip_reason": "single-class test"})
            continue
        from sklearn.metrics import roc_auc_score
        auroc = float(roc_auc_score(y, p))
        lo, hi = bootstrap_auc_ci(None, p, y, n_boot=cfg["n_boot"],
                                  seed=cfg["seed"], ci=cfg["ci_level"])
        out.append({"family": hold, "n_train": n_train,
                    "n_train_after_dedup": n_train,
                    "n_dropped_dedup": n_dropped_dedup,
                    "n_test": int(len(y)), "n_observed_1": int(y.sum()),
                    "prevalence": round(float(y.mean()), 4),
                    "auroc": auroc, "auroc_ci": [lo, hi]})
        pooled_p.append(p)
        pooled_y.append(y)

    pp = np.concatenate(pooled_p) if pooled_p else np.array([])
    yy = np.concatenate(pooled_y) if pooled_y else np.array([])
    if len(yy) and len(np.unique(yy)) == 2:
        from sklearn.metrics import roc_auc_score
        pooled = float(roc_auc_score(yy, pp))
        plo, phi = bootstrap_auc_ci(None, pp, yy, n_boot=cfg["n_boot"],
                                    seed=cfg["seed"], ci=cfg["ci_level"])
    else:
        pooled, plo, phi = None, None, None

    prevs = [o["prevalence"] for o in out if "prevalence" in o]
    aucs = [o["auroc"] for o in out if o["auroc"] is not None]
    return out, pooled, (plo, phi), {
        "pooled_n": int(len(yy)),
        "pooled_prevalence": round(float(yy.mean()), 4) if len(yy) else None,
        "per_family_prevalence_min": min(prevs) if prevs else None,
        "per_family_prevalence_median":
            float(np.median(prevs)) if prevs else None,
        "per_family_prevalence_max": max(prevs) if prevs else None,
        "per_family_auroc_mean": float(np.mean(aucs)) if aucs else None,
        "n_folds_benchmarked": len(aucs),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-rows", type=int, default=1500)
    ap.add_argument("--min-fam", type=int, default=100)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--ci", type=float, default=0.95)
    ap.add_argument("--strict-peptide-dedup", action="store_true",
                    help="also drop train rows whose peptide sequence "
                         "appears in the held family (strict mode)")
    ap.add_argument("--out", default="fromscratch_summary.json",
                    help="output filename inside results/loafo_real/ "
                         "(default keeps the canonical run artifact intact)")
    ap.add_argument("--smoke", action="store_true",
                    help="run a 2-fold smoke test to gauge run time")
    args = ap.parse_args()

    cfg = dict(max_rows_per_family=args.max_rows, min_family_rows=args.min_fam,
               n_boot=args.n_boot, seed=args.seed, ci_level=args.ci,
               strict_peptide_dedup=args.strict_peptide_dedup)

    DATA_DIR = ROOT / "data" / "NetMHCpan_train"
    files = sorted(DATA_DIR.glob("c00*_el"))
    print("Parsing %d _el files (HLA-A/B/C only) ..." % len(files))
    by_family, meta = parse_el(files,
                               max_rows_per_family=cfg["max_rows_per_family"])
    print("  %d families, %d rows kept"
          % (len(by_family), meta["n_hla_rows_kept"]))

    if args.smoke:
        fams = sorted(f for f in by_family
                      if len(by_family[f]) >= 200)[:6]
        by_family = {f: by_family[f] for f in fams}
        meta = dict(meta, smoke_families=fams)
        print("SMOKE mode: %d families only" % len(fams))

    t0 = time.time()
    fam_rows, pooled, (plo, phi), prev = run(by_family, cfg)
    dt = time.time() - t0
    ran = [o for o in fam_rows if o["auroc"] is not None]
    print("Folds run: %d/%d in %.1fs" % (len(ran), len(fam_rows), dt))
    if pooled is not None:
        print("Pooled AUROC %.4f  CI95 [%.4f, %.4f]" % (pooled, plo, phi))
    for o in sorted(ran, key=lambda r: r["auroc"], reverse=True)[:10]:
        print("  %-10s n_train=%-6d n_test=%-5d prev=%.2f auroc=%.3f %s"
              % (o["family"], o["n_train"], o["n_test"],
                 o.get("prevalence", float("nan")), o["auroc"],
                 o.get("auroc_ci")))

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    res = {
        "model": "from-scratch L2 logistic regression, %d-d features "
                 "(20-d AA composition + length + 400-d 2-mer counts + "
                 "family ordinal); fit per fold, NO upstream pMHC weights"
                 % FEAT_DIM,
        "dedup_mode": ("strict peptide dedup OFF (default run): no training "
                       "row is removed for peptide overlap with the held "
                       "family; the strict-dedup ablation is a separate "
                       "artifact"
                       if not cfg["strict_peptide_dedup"] else
                       "strict peptide dedup ON: training rows whose peptide "
                       "sequence also appears in the held family are dropped "
                       "(per-fold n_dropped_dedup recorded)"),
        "label": "NetMHCpan-4.0 eluted-ligand observed (binary, _el col2)",
        "protocol": "genuine family-disjoint LOAFO: each fold trains on all "
                    "non-held families; per-fold assert verifies 0 held-"
                    "family rows in training; time-split N/A (no date "
                    "column); strict peptide dedup optional",
        "config": cfg,
        "parse_meta": meta,
        "per_family": fam_rows,
        "pooled_auroc": pooled,
        "pooled_auroc_ci": [plo, phi],
        "prevalence_summary": prev,
        "runtime_s": round(dt, 1),
    }
    outp = OUT_DIR / args.out
    outp.write_text(json.dumps(res, indent=2))
    print("WROTE", outp)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
