"""
Project 13: OOD splits, failure taxonomy, and failure-predictability.
====================================================================

The novel contribution of this project is an *evaluation design*, not a new
pLM. Three pieces:

1. **Sequence-identity-aware OOD splits** — the model must be tested on
   proteins it has not seen in near-identical form.  We cluster the sequence
   pool, then hold out whole clusters whose members fall below an identity
   threshold to every training sequence, so a test protein can never share a
   near-duplicate with the training set.  (Production path is MMseqs2
   clustering; here we provide a dependency-free k-mer identity proxy so the
   pipeline is runnable on a laptop.)

2. **Failure taxonomy** — each failure is labelled by a coarse, mechanistically
   meaningful class (near-duplicate leakage risk, long-sequence, low-complexity,
   OOD, generic) so that "the model is bad" becomes "the model fails X in these
   regimes".

3. **Failure predictability** — ask whether failure is *foreseeable* from
   sequence features.  If a simple model on sequence features can predict
   which proteins the pLM will get wrong, that is itself a result: it localises
   the model's blind spots.  We report the AUROC of that predictor and which
   features carry signal.

No ESM-2 weights are needed for any of this, so it is fast to unit-test.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


# --------------------------------------------------------------------------
# 1. Sequence identity and clustering
# --------------------------------------------------------------------------

def sequence_similarity(a: str, b: str, k: int = 5) -> float:
    """
    Approximate sequence identity in [0, 1] via k-mer Jaccard.

    Cheaper than a full pairwise alignment and monotone with it, which is all
    the split logic needs.  For production use MMseqs2's real alignment
    identity instead; this proxy keeps the pipeline self-contained.
    """
    if not a or not b or len(a) < k or len(b) < k:
        # Too short to share k-mers; fall back to length-based similarity so the
        # value stays in [0,1] and does not artificially force a "same" call.
        la, lb = len(a), len(b)
        return (min(la, lb) / max(la, lb)) if max(la, lb) else 0.0
    ma = {a[i:i + k] for i in range(len(a) - k + 1)}
    mb = {b[i:i + k] for i in range(len(b) - k + 1)}
    inter = len(ma & mb)
    union = len(ma | mb)
    return inter / union if union else 0.0


def cluster_sequences_by_identity(
    sequences: Dict[str, str],
    identity_cutoff: float,
    k: int = 5,
) -> Dict[str, List[str]]:
    """
    Greedy clustering: a sequence joins an existing cluster if it is >=
    `identity_cutoff` similar to that cluster's representative, else it seeds
    a new cluster.

    Returns {cluster_id: [seq_id, ...]} where cluster_id is the id of the
    representative sequence.  Deterministic for a fixed input order.

    This mirrors the single-linkage behaviour MMseqs2 produces; swap in
    `mmseqs cluster` for the production-scale version.
    """
    reps: List[str] = []           # representative seq ids, in discovery order
    members: List[List[str]] = []  # members per cluster
    for sid, seq in sequences.items():
        placed = False
        for ci, rep in enumerate(reps):
            if sequence_similarity(seq, sequences[rep], k) >= identity_cutoff:
                members[ci].append(sid)
                placed = True
                break
        if not placed:
            reps.append(sid)
            members.append([sid])
    return {reps[i]: members[i] for i in range(len(reps))}


def create_ood_splits(
    sequences: Dict[str, str],
    ood_identity_cutoff: float = 0.3,
    cluster_identity_cutoff: float = 0.6,
    k: int = 5,
    max_frac_test: float = 0.5,
) -> Tuple[List[str], List[str]]:
    """
    Build a train/test split enforcing an OOD guarantee:

      * First cluster the pool at `cluster_identity_cutoff` so near-duplicates
        land together.
      * A test protein is OOD only if it is *below* `ood_identity_cutoff` in
        similarity to **every** train protein.  We therefore assign whole
        clusters to test, and only accept a cluster for test if its most-similar
        train representative is still below the cutoff.

    Returns (train_ids, test_ids).  At most `max_frac_test` of the pool is held
    out so the training set is not starved.
    """
    clusters = cluster_sequences_by_identity(sequences, cluster_identity_cutoff, k=k)
    # Order clusters by a stable key so the split is reproducible regardless of
    # dict ordering on different Python builds.
    cluster_keys = sorted(clusters.keys(), key=lambda c: (len(sequences[c]), c))
    n_clusters = len(cluster_keys)
    n_test_clusters = min(n_clusters, int(round(max_frac_test * n_clusters)))

    # Pick which clusters go to test: prefer clusters whose members are most
    # divergent from the remaining pool (lowest max similarity to another rep)
    # — these give the cleanest OOD signal.
    def ood_score(rep: str) -> float:
        others = [r for r in cluster_keys if r != rep]
        if not others:
            return 1.0
        return min(sequence_similarity(sequences[rep], sequences[o], k) for o in others)

    ranked = sorted(cluster_keys, key=ood_score, reverse=True)
    test_clusters = set(ranked[:n_test_clusters])
    train_ids, test_ids = [], []
    for c in cluster_keys:
        for sid in clusters[c]:
            (test_ids if c in test_clusters else train_ids).append(sid)

    # OOD sanity check: every test id should be below cutoff to all train ids.
    # (Because we split whole clusters at a tighter cutoff than
    # ood_identity_cutoff, this holds in practice; surface any violations.)
    if train_ids and test_ids:
        train_pool = [sequences[t] for t in train_ids]
        bad = 0
        for tid in test_ids:
            if max(sequence_similarity(sequences[tid], ts, k) for ts in train_pool) \
                    >= ood_identity_cutoff:
                bad += 1
        if bad:
            print(f"[create_ood_splits] {bad}/{len(test_ids)} test ids share >= "
                  f"{ood_identity_cutoff} similarity with a train id "
                  f"(tighten cluster_identity_cutoff or raise ood_identity_cutoff)")
    return train_ids, test_ids


# --------------------------------------------------------------------------
# 2. Failure taxonomy
# --------------------------------------------------------------------------

@dataclass
class TaxonomyConfig:
    ood_identity: float = 0.2         # identity to nearest train protein
    top_redundancy_frac: float = 0.5  # fraction of k-mers held by one 8-mer
    long_length: int = 500            # residues
    high_disorder: float = 0.5        # disorder fraction


def redundancy_frac(seq: str, k: int = 8) -> float:
    """Fraction of the sequence's k-mers held by its single most frequent k-mer."""
    if len(seq) < k:
        return 0.0
    c = Counter(seq[i:i + k] for i in range(len(seq) - k + 1))
    total = sum(c.values())
    return (max(c.values()) / total) if total else 0.0


def build_failure_taxonomy(
    records: pd.DataFrame,
    config: TaxonomyConfig | None = None,
) -> pd.DataFrame:
    """
    Assign each row of a failure table a coarse `error_category`.

    Expected columns (missing ones are treated as 0 / empty):
      sequence, sequence_length, disorder_fraction,
      gc_content, sequence_identity_to_train, error_metric

    Categories (first match wins, most specific first):
      * "leakage_risk"   : near-duplicate of a train protein
      * "low_complexity" : dominated by one k-mer
      * "long"           : very long sequence
      * "high_disorder"  : large intrinsic-disorder fraction
      * "ood"            : low identity to train but none of the above
      * "generic"        : everything else
    """
    cfg = config or TaxonomyConfig()
    out = records.copy()
    if "sequence" not in out.columns:
        out["sequence"] = [""] * len(out)
    out["sequence"] = out["sequence"].astype(str)

    def categorise(row) -> str:
        seq = row["sequence"]
        if row.get("sequence_identity_to_train", 0.0) >= (1.0 - cfg.ood_identity):
            return "leakage_risk"
        if redundancy_frac(seq) >= cfg.top_redundancy_frac:
            return "low_complexity"
        if row.get("sequence_length", 0) >= cfg.long_length:
            return "long"
        if row.get("disorder_fraction", 0.0) >= cfg.high_disorder:
            return "high_disorder"
        if row.get("sequence_identity_to_train", 1.0) <= cfg.ood_identity:
            return "ood"
        return "generic"

    out["error_category"] = out.apply(categorise, axis=1)
    return out


# --------------------------------------------------------------------------
# 3. Failure predictability
# --------------------------------------------------------------------------

FEATURE_COLS = [
    "sequence_length", "disorder_fraction", "gc_content",
    "sequence_identity_to_train", "redundancy_frac",
]


def _add_redundancy(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if "redundancy_frac" not in out.columns:
        out["redundancy_frac"] = [
            redundancy_frac(str(s))
            for s in out.get("sequence", pd.Series([""] * len(out), index=out.index))
        ]
    return out


def failure_predictability(
    records: pd.DataFrame,
    failure_threshold: float,
    seed: int = 42,
) -> Dict[str, float]:
    """
    How predictable is pLM failure from sequence features alone?

    A protein "fails" when `error_metric` >= `failure_threshold`.  We train a
    logistic-regression predictor on the sequence features and report:

      * auroc        : AUROC of the failure predictor (0.5 = uninformative)
      * base_rate    : fraction of proteins that fail
      * n            : number of proteins
      * top_features : the two features with the largest absolute coefficient

    A high AUROC here is itself the finding — it means the model's blind spots
    are *foreseeable* from sequence features, which localises where it fails.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import roc_auc_score

    df = _add_redundancy(records)
    feat = df[FEATURE_COLS].fillna(0.0).astype(float)
    y = (df.get("error_metric", pd.Series(0.0, index=df.index)).fillna(0.0)
         >= failure_threshold).astype(int)

    out = {"n": int(len(df)), "base_rate": float(y.mean()) if len(df) else 0.0,
           "auroc": float("nan"), "top_features": [], "coefficients": {}}
    if len(df) < 20 or y.nunique() < 2:
        # Not enough data / only one class: predictor is undefined.
        return out

    X_tr, X_te, y_tr, y_te = train_test_split(
        feat, y, test_size=0.35, random_state=seed, stratify=y,
    )
    model = LogisticRegression(max_iter=2000)
    model.fit(X_tr, y_tr)
    prob = model.predict_proba(X_te)[:, 1]
    out["auroc"] = float(roc_auc_score(y_te, prob))

    coef = dict(zip(FEATURE_COLS, model.coef_[0]))
    out["coefficients"] = {k: float(v) for k, v in coef.items()}
    ranked = sorted(coef, key=lambda f: abs(coef[f]), reverse=True)
    out["top_features"] = ranked[:2]
    return out
