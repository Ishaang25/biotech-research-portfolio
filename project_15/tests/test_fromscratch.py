"""
Project 15 -- unit tests for the leakage-controlled from-scratch LOAFO
runner (scripts/run_loafo_fromscratch.py). No MHCflurry and no real data:
the fold loop is exercised on small synthetic family tables.

Covers:
  * feat_matrix: feature dimension (422), AA-composition normalisation,
    peptide-length slot, family-ordinal placement.
  * run(): per-fold leakage guard, single-class / too-small-train skip
    recording, the scored-fold structure (AUROC + bootstrap CI +
    prevalence), and the strict-peptide-dedup drop count.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np  # noqa: E402

from run_loafo_fromscratch import FEAT_DIM, feat_matrix, run  # noqa: E402

_AA = list("ACDEFGHIKLMNPQRSTVWY")


def _rows(fam, n, observed_pattern, peptide_prefix="PEP"):
    """n rows for `fam`; observed label cycles through observed_pattern."""
    rows = []
    for i in range(n):
        obs = observed_pattern[i % len(observed_pattern)]
        rows.append(("%s%03d" % (peptide_prefix, i),
                    "HLA-X01:0%d" % (i % 7), fam, obs))
    return rows


def test_feat_dim_is_422():
    assert FEAT_DIM == 422
    X, y = feat_matrix(_rows("FA", 1, [1]), {"FA": 0})
    assert X.shape == (1, 422), X.shape
    x0 = X[0]
    # "PEP000": P,E,P,0,0,0 -> 2P + 1E of length 6
    aa_idx = {a: i for i, a in enumerate(_AA)}
    assert x0[aa_idx["P"]] == 2.0 / 6
    assert x0[aa_idx["E"]] == 1.0 / 6
    assert x0[20] == 6.0, "peptide length at slot 20"
    assert x0[FEAT_DIM - 1] == 0.0, "family ordinal in last slot"


def test_run_scores_two_class_folds_and_records_single_class():
    # 4 families, 50 rows each -> 150-row training set (>= 100 floor).
    # FA/FB/FC: mixed labels (scored when held out).
    # FD: all-observed -> single-class test fold (recorded as skipped).
    by = {
        "FA": _rows("FA", 50, [1, 0]),
        "FB": _rows("FB", 50, [1, 1, 0]),
        "FC": _rows("FC", 50, [0, 1]),
        "FD": _rows("FD", 50, [1]),
    }
    cfg = dict(max_rows_per_family=None, min_family_rows=1,
               n_boot=20, seed=1, ci_level=0.95,
               strict_peptide_dedup=False)
    fam_rows, pooled, (plo, phi), prev = run(by, cfg)
    ran = [o for o in fam_rows if o["auroc"] is not None]
    skipped = [o for o in fam_rows if o["auroc"] is None]
    assert [o["family"] for o in ran] == ["FA", "FB", "FC"]
    assert [o["family"] for o in skipped] == ["FD"]
    assert skipped[0]["skip_reason"] == "single-class test"
    for o in ran:
        assert o["auroc_ci"][0] is not None
        assert o["auroc_ci"][0] <= o["auroc"] <= o["auroc_ci"][1]
        assert 0.0 <= o["prevalence"] <= 1.0
    assert prev["n_folds_benchmarked"] == 3
    assert prev["pooled_prevalence"] is not None
    assert pooled is not None


def test_run_too_small_train_is_recorded_not_fatal():
    # 3 rows/family -> 6-row training set (< 100 floor) -> every fold
    # recorded as "single-class / too-small train", run still returns.
    by = {
        "FA": _rows("FA", 3, [1, 0]),
        "FB": _rows("FB", 3, [0, 1]),
    }
    cfg = dict(max_rows_per_family=None, min_family_rows=1,
               n_boot=5, seed=1, ci_level=0.95,
               strict_peptide_dedup=False)
    fam_rows, pooled, (plo, phi), prev = run(by, cfg)
    assert len(fam_rows) == 2
    assert all(o["auroc"] is None for o in fam_rows)
    assert all(o["skip_reason"] == "single-class / too-small train"
               for o in fam_rows)
    assert prev["n_folds_benchmarked"] == 0
    assert pooled is None


def test_strict_dedup_drops_shared_peptides():
    by = {
        "FA": _rows("FA", 50, [1, 0]),
        "FB": _rows("FB", 50, [1, 1, 0]),
    }
    # share the peptide "SHARED" between FA and FB
    by["FA"][0] = ("SHARED", "HLA-X01:00", "FA", 1)
    by["FB"][0] = ("SHARED", "HLA-X01:00", "FB", 1)
    cfg = dict(max_rows_per_family=None, min_family_rows=1,
               n_boot=5, seed=1, ci_level=0.95,
               strict_peptide_dedup=True)
    fam_rows, _, _, _ = run(by, cfg)
    fb = [o for o in fam_rows if o["family"] == "FB"][0]
    assert fb["n_dropped_dedup"] >= 1, \
        "strict dedup should drop the shared 'SHARED' training peptide"
