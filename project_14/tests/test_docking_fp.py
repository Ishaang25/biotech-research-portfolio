"""P14 tests: docking false-positive pipeline (all synthetic).

Verifies dataset construction, leave-program-out CV on a recoverable
synthetic pattern, and calibration metrics. No real DUD-E/PDBbind docking
runs yet (those are available in DATASET_REGISTER; see report/p14_report.md).
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd
from docking_fp import (
    PoseFeatures, build_pose_dataset, leave_program_out_cv,
    calibration_curve_scores,
)


def _pose(prog, i, **kw):
    base = dict(protein_pdb=f"P{i%5:02d}", ligand_id=f"L{i:03d}", program=prog,
                target_class="kinase", docking_score=-5.0, num_hbonds=2,
                steric_complementarity=0.5, pocket_volume=500.0,
                pocket_sasa=1000.0, mw=300.0, logp=2.0, n_hba=4, n_hbd=2,
                is_true_binder=None)
    base.update(kw)
    return PoseFeatures(**base)


def test_build_pose_dataset_columns():
    poses = [_pose("Vina", 0, is_true_binder=True), _pose("GNINA", 1, is_true_binder=False)]
    df = build_pose_dataset(poses)
    for c in ["program", "is_true_binder", "feature_vector"] + PoseFeatures.FEATURE_COLS:
        assert c in df.columns, c
    assert df["feature_vector"].values[0].shape == (9,)
    assert df["feature_vector"].values[0].tolist() == [
        poses[0].to_vector().tolist()[k] for k in range(9)]


def _synthetic_cv_dataset(n_per_prog=30, seed=0, bias_program=None):
    """
    Build a synthetic pose dataset across 4 programs where 'true binder' is
    recoverable from docking_score + h-bonds (a planted signal). If
    `bias_program` is given, that program's labels are randomised (systematic
    miscalibration), so leaving it out should still work, and leaving a
    *biased* program into test degrades signal.
    """
    rng = np.random.default_rng(seed)
    progs = ["Vina", "GNINA", "AutoDock", "Glide"]
    poses = []
    for pi, prog in enumerate(progs):
        for i in range(n_per_prog):
            # planted signal: good (low) docking score + more H-bonds -> binder
            good_score = -12.0 + rng.normal(0, 1.5)
            n_hb = 5 + int(rng.integers(0, 3))
            if bias_program == prog:
                # miscalibrated program: labels uncorrelated with the signal
                label = bool(rng.random() < 0.5)
            else:
                label = (good_score < -10.0) and (n_hb >= 5)
            poses.append(_pose(prog, pi * n_per_prog + i,
                               docking_score=good_score, num_hbonds=n_hb,
                               is_true_binder=label))
    return build_pose_dataset(poses)


def test_lopo_cv_recovers_signal():
    df = _synthetic_cv_dataset()
    res = leave_program_out_cv(df, n_programs=2)
    assert res["auroc"] > 0.85, f"planted signal should be recoverable: {res}"
    assert res["n_folds"] >= 2
    print(f"   LOPO AUROC={res['auroc']:.3f} (unbiased programs)")


def test_calibration_miscalibrated_beats_calibrated():
    rng = np.random.default_rng(0)
    n = 400
    y = (rng.random(n) < 0.5).astype(int)  # ~50% base rate
    # calibrated: predicted prob tracks the class (0.9 / 0.1) with tiny noise
    p_cal = np.clip(0.9 * y + 0.1 * (1 - y) + rng.normal(0, 0.02, n), 0.0, 1.0)
    # miscalibrated: systematically overconfident -- high prob for BOTH classes
    p_mis = np.clip(0.85 + 0.05 * rng.random(n), 0.0, 1.0)

    e_cal = calibration_curve_scores(y, p_cal)
    e_mis = calibration_curve_scores(y, p_mis)
    for d in (e_cal, e_mis):
        assert np.isfinite(d["ece"]) and np.isfinite(d["brier"]), d
    assert e_mis["ece"] > e_cal["ece"], (e_cal, e_mis)   # overconfident is worse
    print(f"   ECE cal={e_cal['ece']:.3f} < mis={e_mis['ece']:.3f}; "
          f"Brier cal={e_cal['brier']:.3f} vs mis={e_mis['brier']:.3f}")


def test_single_class_does_not_crash():
    # a program whose test fold is one class -> f1 with zero_division=0, AUROC nan-safe
    df = _synthetic_cv_dataset(n_per_prog=10)
    # force one program to be all-binders (degenerate fold)
    df.loc[df["program"] == "Glide", "is_true_binder"] = True
    res = leave_program_out_cv(df, n_programs=2)
    assert "auroc" in res and "n_folds" in res


def main():
    for t in [test_build_pose_dataset_columns, test_lopo_cv_recovers_signal,
              test_calibration_miscalibrated_beats_calibrated,
              test_single_class_does_not_crash]:
        t(); print(f"PASS: {t.__name__}")
    print("\nALL P14 TESTS PASS")


if __name__ == "__main__":
    main()
