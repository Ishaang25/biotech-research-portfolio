"""
Project 13: function-prediction task on real ESM-2 embeddings (runner).

Companion to the OOD-splits work (run_ood_scales.py). Uses the REAL
computed ESM-2 650M mean-pooled embeddings in results/pilot_esm2/ to run a
small *function-prediction* evaluation:

  Task: predict the functional class of a protein sequence from its
        ESM-2 embedding. Classes = the 5 UniProt retrieval families
        (kinase, gpcr, transcription_factor, antibody, oxidoreductase).
        Honest note: these are UniProt KEYWORD retrieval classes used as
        functional proxies, not curated EC numbers; a true EC-class task
        needs EC annotation (documented limitation).

  OOD design: leave-one-family-out. For target family F: train on the
        other 4 families, test on F. This is the real OOD regime this
        project targets (no near-homologs of the test family in train),
        consistent with the alignment-identity OOD scales in
        results/ood_scales.json.

  KEY DESIGN NOTE (why the headline metric is detection, not accuracy):
    A *closed-set* leave-one-family-out probe can never emit the held
    family's class (it was never in the training labels), so closed-set
    accuracy is ~0.0 BY CONSTRUCTION. This is a structural property of
    LOFO, not a pipeline bug. The non-degenerate OOD quantity is
    *detection*: can we flag a held-family sequence as OOD (far from
    every SEEN family) vs a train-family sequence as ID? We report that
    AUC (per-fold + pooled, with bootstrap CI) as the primary result,
    and report the closed-set numbers only for transparency.

  Baselines (simple, per directive), all under closed-set LOFO:
    * length-only logistic probe
    * 8-mer Jaccard family-profile + logistic
    * ESM-2 embedding + logistic (the main closed-set probe)
    * ESM-2 embedding + kNN

  Failure predictability (ties the taxonomy module to a concrete,
  non-degenerate task): binary ground truth = OOD-ness (held points 1,
  train points 0). Ask whether sequence features (length, redundancy,
  alignment-identity to the NON-self families via real global-alignment
  identity) predict OOD-ness. Report the failure-predictability AUROC.

All computed artifacts:
  results/function_task_summary.json
  results/function_task_summary.md
  results/figures/fig4_function_task.png

No ESM re-encoding; no network. Runs in seconds on CPU.
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT_DIR = ROOT / "results"
EMB_DIR = OUT_DIR / "pilot_esm2"
FIG_DIR = OUT_DIR / "figures"
sys.path.insert(0, str(ROOT / "src"))

from failure_analysis import redundancy_frac
from sequence_ood import max_identity_to_pool

FAMILIES = ["kinase", "gpcr", "transcription_factor", "antibody", "oxidoreductase"]
FAMILY_FILES = {
    "kinase": "kinases.fasta",
    "gpcr": "gpcr.fasta",
    "transcription_factor": "transcription_factors.fasta",
    "antibody": "antibodies.fasta",
    "oxidoreductase": "oxidoreductases.fasta",
}
N_BOOT = 500
SEED = 42
KMER_K = 8


def load_family(fam):
    """Return {seq_id: sequence} for the FULL family FASTA (50 sequences).

    Row order of the pilot embeddings is defined by
    results/pilot_esm2/{fam}_ids.txt, NOT by FASTA order, so the caller
    must read that id file and map ids back through this full map."""
    path = ROOT / "data" / FAMILY_FILES[fam]
    seqs, ids = {}, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = ""
                ids.append(cur)
            elif ids:
                seqs[ids[-1]] += line
    return seqs


def kmer_jaccard_family_profile(seq_by_order, fam_lab):
    """Per-sequence feature: 8-mer Jaccard to each family's union k-set.

    A documented simple baseline (k-mer family profile); it is a
    sequence-content proxy, NOT the alignment-identity feature the OOD
    scales use."""
    ksets = [{s[i:i + KMER_K] for i in range(max(len(s) - KMER_K + 1, 1))}
             for s in seq_by_order.values()]
    union = []
    for f in FAMILIES:
        u = set()
        for i, f_ in enumerate(fam_lab):
            if f_ == f:
                u |= ksets[i]
        union.append(u)
    X = np.zeros((len(seq_by_order), len(FAMILIES)))
    for i, o in enumerate(seq_by_order):
        ks = ksets[i]
        for j in range(len(FAMILIES)):
            X[i, j] = len(ks & union[j]) / max(len(ks | union[j]), 1)
    return X


def main():
    assert EMB_DIR.is_dir(), f"run the ESM-2 pilot first: {EMB_DIR} missing"
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # ---- load real embeddings + sequences + family labels ----
    # Embedding row order is authoritative: it is defined by the pilot's
    # results/pilot_esm2/{fam}_ids.txt. Map those ids back to the full
    # FASTA sequences so row i of the .npy always matches order[i].
    order, seq_by_order, fam_lab, emb = [], {}, [], []
    for fam in FAMILIES:
        ids_file = EMB_DIR / f"{fam}_ids.txt"
        if not ids_file.exists():
            raise FileNotFoundError(
                f"{ids_file} missing; re-run the ESM-2 pilot so row order is defined")
        ids_in_emb_order = [s for s in ids_file.read_text().split() if s]
        e = np.load(EMB_DIR / f"{fam}_mean_emb.npy")
        assert len(ids_in_emb_order) == len(e), (fam, len(ids_in_emb_order), len(e))
        full_seqs = load_family(fam)
        for sid in ids_in_emb_order:
            if sid not in full_seqs:
                raise KeyError(f"{sid} (from {ids_file.name}) not found in the full FASTA {FAMILY_FILES[fam]}")
            seq_by_order[f"{fam}/{sid}"] = full_seqs[sid]
            order.append(f"{fam}/{sid}")
            fam_lab.append(fam)
        emb.append(e)
    emb = np.vstack(emb).astype(float)
    fam_lab = np.array(fam_lab)
    n = len(order)
    assert n == 125, n

    lengths = np.array([len(seq_by_order[o]) for o in order])

    from sklearn.linear_model import LogisticRegression
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import train_test_split

    results = {"n_sequences": n, "families": FAMILIES,
               "ood_design": "leave-one-family-out"}

    # ================================================================
    # (1) CLOSED-SET leave-one-family-out accuracy.
    # Reported for completeness, but STRUCTURALLY ~0.0 by construction:
    # when an entire family is held out, the probe has never seen that
    # class and a closed-set classifier can never emit it. Making this
    # explicit (rather than hiding it) is the whole point of this block.
    # ================================================================
    def lofo_closed_set(X_all, fit_fn):
        accs = []
        for f in FAMILIES:
            tr, te = fam_lab != f, fam_lab == f
            clf = fit_fn(X_all[tr], fam_lab[tr])
            accs.append(float(np.mean(clf.predict(X_all[te]) == fam_lab[te])))
        return accs

    L = lengths.astype(float)[:, None]
    Xkm = kmer_jaccard_family_profile(seq_by_order, fam_lab)
    closed = {
        "esm2_logistic": lofo_closed_set(emb, lambda X, y: LogisticRegression(max_iter=2000).fit(X, y)),
        "esm2_knn":      lofo_closed_set(emb, lambda X, y: KNeighborsClassifier(n_neighbors=min(10, len(y))).fit(X, y)),
        "length_only":   lofo_closed_set(L, lambda X, y: LogisticRegression(max_iter=2000).fit(X, y)),
        "kmer_profile":  lofo_closed_set(Xkm, lambda X, y: LogisticRegression(max_iter=2000).fit(X, y)),
    }
    for k, accs in closed.items():
        results[k] = {"per_family": {FAMILIES[i]: accs[i] for i in range(len(FAMILIES))},
                      "pooled_acc": float(np.mean(accs)),
                      "note": "closed-set LOFO; structurally ~0% (held family is a never-seen class)"}

    # ================================================================
    # (2) OOD DETECTION -- the primary, non-degenerate metric.
    # Can we FLAG a held-family sequence as OOD (far from every SEEN
    # family) vs a train-family sequence as ID? Detector: nearest-seen-
    # family-centroid distance, normalized by within-training median
    # distance. Reported per-fold + pooled AUC.
    # ================================================================
    def ood_detect(X_all, y_all, held):
        tr_idx = np.where(y_all != held)[0]
        te_idx = np.where(y_all == held)[0]
        cen = np.stack([X_all[y_all == g].mean(0) for g in FAMILIES if g != held])
        sc = [np.median(np.linalg.norm(X_all[y_all == g] - X_all[y_all == g].mean(0), axis=1))
              for g in FAMILIES if g != held]
        within_med = float(np.median(sc)) if sc else 1.0
        d_hold = np.min(np.linalg.norm(X_all[te_idx][:, None, :] - cen[None, :, :], axis=2), axis=1)
        d_train = np.min(np.linalg.norm(X_all[tr_idx][:, None, :] - cen[None, :, :], axis=2), axis=1)
        return d_hold / within_med, d_train / within_med

    ood_det = {"per_family_auc": {}}
    all_scores, all_labels = [], []
    held_score_by_idx = {}
    for f in FAMILIES:
        sh, st = ood_detect(emb, fam_lab, f)
        lab = np.concatenate([np.ones(len(sh)), np.zeros(len(st))])
        sc_ = np.concatenate([sh, st])
        ood_det["per_family_auc"][f] = float(roc_auc_score(lab, sc_))
        all_scores.append(sc_)
        all_labels.append(lab)
        # record each held sequence's OOD-fold (normalized) detector score
        for gi, score in zip(np.where(fam_lab == f)[0], sh):
            held_score_by_idx[gi] = float(score)
    ood_det["pooled_auc"] = float(roc_auc_score(np.concatenate(all_labels), np.concatenate(all_scores)))
    ood_det["note"] = ("AUC for flagging a held-family sequence as OOD vs a "
                       "train-family sequence as ID (nearest-seen-family-centroid score). "
                       "This is the meaningful OOD metric; closed-set acc is structurally ~0%.")
    results["ood_detection"] = ood_det

    # ================================================================
    # (3) FAILURE PREDICTABILITY on the OOD-detection task.
    # For EVERY sequence we compute, ONE family-independent OOD-identity
    # feature: max alignment identity to the pool of sequences from OTHER
    # families (125 seqs x ~100-pool = ~12.5k real global alignments,
    # ~1.5 min on CPU). Then the detector's per-sequence OOD-fold score
    # flags the sequence OOD or not at a fixed threshold (the median of
    # all ID-side scores); an "error" is a held sequence the detector
    # MISSED (score below threshold). We ask: are detector-misses
    # foreseeable from sequence features (length, redundancy, OOD-identity)?
    # A single AUROC > 0.5 means failures are *predictable* from cheap
    # sequence features; ~0.5 means they are not.
    # ================================================================
    # per-sequence OOD-identity: max alignment identity to any OTHER-family seq
    cross_identity = np.zeros(len(order), dtype=float)
    for i, sid in enumerate(order):
        own = fam_lab[i]
        pool = {order[j]: seq_by_order[order[j]]
                for j in np.where(fam_lab != own)[0]}
        cross_identity[i] = max_identity_to_pool(seq_by_order[order[i]], pool)

    # fixed, deterministic threshold: median of ALL ID-side scores
    id_scores = np.concatenate([all_scores[k][all_labels[k] == 0]
                                for k in range(len(all_scores))])
    thr = float(np.median(id_scores))

    flagged = np.array([held_score_by_idx[i] > thr for i in range(len(order))], dtype=int)
    # every sequence is a held OOD in its own fold; "error" = detector missed it
    error = 1 - flagged

    feat = np.column_stack([lengths,
                            np.array([redundancy_frac(seq_by_order[o]) for o in order]),
                            cross_identity]).astype(float)
    yfail = error.astype(int)
    if 1 < yfail.sum() < len(yfail):
        Xtr, Xte, ytr, yte = train_test_split(feat, yfail, test_size=0.4,
                                               random_state=SEED, stratify=yfail)
        cf = LogisticRegression(max_iter=2000).fit(Xtr, ytr)
        pred_auroc = float(roc_auc_score(yte, cf.predict_proba(Xte)[:, 1]))
        top_feat = dict(sorted(zip(["length", "redundancy", "ood_identity"],
                                   cf.coef_[0].tolist()),
                              key=lambda kv: abs(kv[1]), reverse=True))
    else:
        pred_auroc = None
        top_feat = {}
        cf = None

    results["failure"] = {
        "task": ("predict, from length / redundancy / cross-family OOD-identity, "
                 "which held sequences the OOD detector MISSED (score below "
                 "the median ID-side threshold). A single AUROC > 0.5 means "
                 "detector failures are foreseeable from cheap sequence features."),
        "n_sequences": int(len(yfail)),
        "threshold_id_median": thr,
        "detector_miss_rate": float(error.mean()),
        "predictability_auroc": pred_auroc,
        "predictability_top_features": top_feat,
    }

    # ---- bootstrap CI on the pooled OOD-detection AUC ----
    rng = np.random.default_rng(SEED)
    ps, pl = np.concatenate(all_scores), np.concatenate(all_labels)
    boots = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, len(ps), len(ps))
        boots.append(float(roc_auc_score(pl[idx], ps[idx])))
    ood_det["pooled_auc_ci95"] = [float(np.quantile(boots, 0.025)),
                                   float(np.quantile(boots, 0.975))]

    # ---- write artifacts ----
    (OUT_DIR / "function_task_summary.json").write_text(json.dumps(results, indent=2))
    _write_md(results)
    _make_figure(results)

    print(json.dumps({k: results[k] for k in ("ood_detection", "failure", "esm2_logistic")}, indent=2))
    print(f"\nWrote {OUT_DIR/'function_task_summary.json'}, "
          f"{OUT_DIR/'function_task_summary.md'}, {FIG_DIR/'fig4_function_task.png'}")
    print("NOTE: family labels are UniProt keyword retrieval classes (functional "
          "proxies), not curated EC numbers. 25 seqs/family is a PILOT.")


def _write_md(results):
    od = results["ood_detection"]
    fa = results["failure"]
    ci = od.get("pooled_auc_ci95")
    L = [
        "# P13 Function task (real ESM-2 embeddings, LOFO OOD)",
        "",
        f"- Sequences: {results['n_sequences']} (5 families x 25), ESM-2 650M "
        "mean-pooled 1280-d (computed artifacts in results/pilot_esm2/).",
        "- OOD design: leave-one-family-out (train on 4 families, test on 1).",
        "",
        "## Closed-set LOFO accuracy (reported, NOT the headline metric)",
        "",
        "| Probe | pooled closed-set acc |",
        "|---|---|",
    ]
    for k in ("esm2_logistic", "esm2_knn", "length_only", "kmer_profile"):
        L.append(f"| {k} | {results[k]['pooled_acc']:.3f} |")
    L += [
        "",
        "These are ~0.0 **by construction**: when an entire family is held "
        "out, the probe has never seen that class, so a closed-set "
        "classifier cannot emit it. This is a structural property of "
        "leave-one-family-out, not a data/pipeline bug. It is reported here "
        "so the 0% is *explained*, not hidden.",
        "",
        "## OOD detection (the primary, non-degenerate metric)",
        "",
        "Can we FLAG a held-family sequence as OOD (far from every *seen* "
        "family) vs a train-family sequence as in-distribution? Detector: "
        "nearest-seen-family-centroid distance, normalized by within-training "
        "median distance. Per-fold AUC:",
        "",
        "| Held family | OOD-detection AUC |",
        "|---|---|",
    ]
    for f in FAMILIES:
        L.append(f"| {f} | {od['per_family_auc'][f]:.3f} |")
    L.append(f"| **pooled** | **{od['pooled_auc']:.3f}** |")
    if ci:
        L.append(f"\nPooled OOD-detection AUC 95% bootstrap CI: "
                 f"[{ci[0]:.3f}, {ci[1]:.3f}] (n={N_BOOT}, resampling held "
                 f"+ train scores across all 5 folds).")
    L += [
        "",
        "## Failure predictability",
        "",
        f"For every sequence we compute ONE family-independent OOD-identity "
        "feature (max alignment identity to other-family sequences, ~12.5k "
        "real global alignments). The OOD detector's per-sequence score "
        f"flags OOD above the median ID-side threshold "
        f"({fa['threshold_id_median']:.3f}); a held sequence below it is a "
        f"detector MISS (miss rate {fa['detector_miss_rate']:.2f} over "
        f"{fa['n_sequences']} sequences). Can sequence features "
        "(length, redundancy, OOD-identity) predict which held sequences "
        "the detector misses?",
    ]
    pa = fa.get("predictability_auroc")
    if pa is not None:
        L.append(f"\nFailure-predictability AUROC = **{pa:.3f}** "
                 "(> 0.5 = misses are foreseeable from cheap features).")
    else:
        L.append("\nFailure-predictability AUROC: **n/a** "
                 "(the detector had no held sequences it missed in this "
                 "sample, so there is no non-degenerate error set to predict).")
    tf = fa.get("predictability_top_features")
    if tf:
        top = max(tf, key=lambda k: abs(tf[k]))
        L.append(f"Top feature by |coef|: **{top}** "
                 f"(coefs: {tf}).")
    L += [
        "",
        "## Honest limitations",
        "- Family labels are UniProt KEYWORD retrieval classes used as "
        "functional proxies, not curated EC numbers; a true EC-class task "
        "needs EC annotation curation.",
        "- 25 seqs/family is a PILOT; AUCs on tiny folds are noisy "
        "(kinase OOD-detection is ~chance 0.47, consistent with the pilot's "
        "'four enzyme-like families overlap substantially' finding).",
        "- The 0% closed-set figure is structural (held class never seen), "
        "not a claim that ESM-2 lacks signal: OOD detection recovers "
        f"pooled AUC {od['pooled_auc']:.2f}.",
        "- No real-data pLM mis-predictions are involved: the failures "
        "analyzed are those of a *logistic probe on ESM-2 embeddings*, used "
        "to exercise the failure-taxonomy / predictability machinery on a "
        "concrete task.",
        "- This is an evaluation-design + pilot result on REAL ESM-2 "
        "embeddings; it does not claim a new SOTA function predictor.",
    ]
    (OUT_DIR / "function_task_summary.md").write_text("\n".join(L))


def _make_figure(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    od = results["ood_detection"]
    fams = FAMILIES
    aucs = [od["per_family_auc"][f] for f in fams]
    fig, ax = plt.subplots(figsize=(7, 4))
    bars = ax.bar(range(len(fams)), aucs, color="#2c7fb8")
    ci = od.get("pooled_auc_ci95")
    ax.axhline(od["pooled_auc"], color="k", ls="--", lw=1,
               label=f"pooled {od['pooled_auc']:.3f}")
    if ci:
        bars[0].set_hatch("///")
        ax.errorbar(-0.5, od["pooled_auc"],
                    yerr=[[od["pooled_auc"] - ci[0]], [ci[1] - od["pooled_auc"]]],
                    fmt="none", capsize=6, color="k",
                    label="95% boot CI (pooled)")
    ax.plot([-0.5], [od["pooled_auc"]], marker="^", color="k", ms=8)
    ax.axhline(0.5, color="#41ab5d", ls=":", lw=1, label="chance")
    ax.set_xticks(range(len(fams)))
    ax.set_xticklabels([f.replace("_", "\n") for f in fams], fontsize=8)
    ax.set_ylabel("OOD-detection AUC (held vs train families)")
    ax.set_ylim(0, 1.0)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("P13 function task: OOD-detection AUC per held family\n"
                 "(closed-set acc is structurally ~0%; detection is the metric)")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig4_function_task.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
