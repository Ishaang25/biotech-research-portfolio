"""
Project 08 -- ecDNA pipeline tests.

Synthetic-only, no network. Locks in:
  * CNV entropy / breakpoint-density feature math
  * .seg parsing and amplicon-candidate rules (log2 >= 1.0 AND size >= 100 kb)
  * the integrity invariant: seg-derived features carry NO label
    (is_ecdna=None until FISH-validated) and zero structural features
    (SV data not invented)
  * the synthetic baseline (AUROC ~ 0.993, pipeline sanity check only --
    NOT a real-ecDNA result)
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np
import pandas as pd

from ecdna_features import (
    AmpliconFeatures, compute_cnv_entropy, compute_breakpoint_density,
    build_feature_table,
)
from ecdna_pipeline import (
    parse_seg_lines, segments_to_amplicon_features,
    make_synthetic_amplicons, feature_table_from_synthetic,
)


# ---------------------------------------------------------------- features

def test_cnv_entropy_constant_profile_is_low():
    # one flat segment -> probability mass p=1 -> entropy ~ 0
    ent = compute_cnv_entropy([("1", 0, 100, 1.0)])
    assert ent < 0.05, f"constant profile should have near-zero entropy: {ent}"


def test_cnv_entropy_heterogeneous_profile_is_higher():
    # 4 equal 25% segments -> entropy = log2(4) = 2
    segs = [("1", 0, 25, 0.0), ("1", 25, 50, 0.5),
            ("1", 50, 75, 1.0), ("1", 75, 100, 1.5)]
    ent = compute_cnv_entropy(segs)
    assert 1.5 < ent < 2.5, f"4-way uniform profile should have entropy ~2: {ent}"


def test_cnv_entropy_empty_is_zero():
    assert compute_cnv_entropy([]) == 0.0


def test_breakpoint_density_known_value():
    # 5 breakpoints over a 2 Mbp region -> 2.5 / Mbp
    bpd = compute_breakpoint_density([0, 100_000, 500_000, 900_000, 2_000_000],
                                     0, 2_000_000)
    assert abs(bpd - 2.5) < 1e-9


# ---------------------------------------------------------------- .seg path

def test_parse_seg_lines_valid_and_malformed():
    text = ("chromosome start end value\n"
            "1 1000000 2000000 1.4\n"
            "2 500000 1500000 0.1\n"
            "garbage line here\n")
    df = parse_seg_lines(text)
    assert len(df) == 2
    assert df.iloc[0]["log2_ratio"] == 1.4
    assert df.iloc[1]["chrom"] == "2"


def test_seg_amplicon_candidates_need_amplified_and_big():
    segs = pd.DataFrame([
        {"chrom": "1", "start": 0, "end": 500_000, "log2_ratio": 2.0},   # amp, big -> in
        {"chrom": "2", "start": 0, "end": 500_000, "log2_ratio": 0.4},   # low CN -> out
        {"chrom": "3", "start": 0, "end": 10_000, "log2_ratio": 3.0},    # tiny -> out
    ])
    feat = segments_to_amplicon_features(segs)
    assert len(feat) == 1, f"only the amplified + >=100kb segment should qualify: {len(feat)}"
    f = feat[0]
    assert f.chrom == "1"


def test_seg_features_never_invent_labels_or_structural():
    segs = pd.DataFrame([
        {"chrom": "1", "start": 0, "end": 500_000, "log2_ratio": 2.0},
    ])
    feat = segments_to_amplicon_features(segs)
    f = feat[0]
    # integrity invariants:
    assert f.is_ecdna is None, "no label until FISH-validated (never invented)"
    assert f.is_fish_validated is False
    assert f.n_bfb_signatures == 0
    assert f.circularity_score == 0.0
    assert f.breakpoint_density >= 0.0  # filled from the segment alone, not from SV


# ---------------------------------------------------------------- synthetic baseline

def test_synthetic_baseline_high_auroc_and_labelled_sanity_only():
    raw = make_synthetic_amplicons(n_ecdna=60, n_linear=60)
    assert (raw["is_ecdna"].sum() == 60) and ((~raw["is_ecdna"]).sum() == 60)

    tbl = feature_table_from_synthetic(raw)
    assert "feature_vector" in tbl.columns

    # run the baseline directly (mirrors the pipeline's runner)
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import roc_auc_score
    X = np.vstack(tbl["feature_vector"].values).astype(float)
    y = tbl["is_ecdna"].astype(int).values
    X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.2,
                                              random_state=42, stratify=y)
    clf = LogisticRegression(max_iter=1000).fit(X_tr, y_tr)
    auroc = float(roc_auc_score(y_te, clf.predict_proba(X_te)[:, 1]))
    assert auroc > 0.95, f"planted separable signature should give AUROC ~0.99: {auroc}"


def test_feature_table_roundtrip():
    f = AmpliconFeatures(
        sample_id="s1", amplicon_id="a1", chrom="1", start=0, end=1000,
        mean_log2_ratio=1.5, cnv_entropy=0.5, size_bp=1000,
        breakpoint_density=2.0, n_bfb_signatures=3, circularity_score=0.8,
        max_oncogene_rna_dna_ratio=1.2, atac_signal=0.3, h3k9ac_signal=0.4,
        is_ecdna=True,
    )
    tbl = build_feature_table([f])
    assert len(tbl) == 1
    vec = tbl.iloc[0]["feature_vector"]
    assert vec.shape == (9,)
    assert abs(vec[0] - 1.5) < 1e-9 and abs(vec[8] - 0.4) < 1e-9


if __name__ == "__main__":
    import inspect
    import traceback

    fns = [v for k, v in dict(inspect.getmembers(sys.modules[__name__])).items()
           if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"PASS  {fn.__name__}")
        except Exception:
            failed += 1
            print(f"FAIL  {fn.__name__}")
            traceback.print_exc()
    print(f"\n{'ALL P08 TESTS PASS' if failed == 0 else f'{failed} FAILURES'} "
          f"({len(fns) - failed}/{len(fns)})")
    raise SystemExit(1 if failed else 0)
