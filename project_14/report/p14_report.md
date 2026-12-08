# Project 14 — Molecular Docking False-Positive Prediction (supporting)

**Scope:** supporting project. A leave-program-out classifier + calibration
diagnostics, validated on synthetic pose data. No real DUD-E / PDBbind
docking runs yet (those are available in DATASET_REGISTER).

## What was built
`src/docking_fp.py`:
- `PoseFeatures` / `build_pose_dataset` — 9 pose-level features per docking
  result + a binder label.
- `leave_program_out_cv` — GroupKFold over docking program so a model can't
  memorise program-specific score biases (target-leakage guard per directive).
  Trains a `GradientBoostingClassifier`, reports pooled AUROC + F1.
- `calibration_curve_scores` — **frequency-weighted ECE** + Brier for
  false-positive confidence.

## Verification result
**4 tests pass** (synthetic).
- A planted "good score + H-bonds → true binder" signal is recoverable under
  leave-program-out: **AUROC ≈ 0.90** across unbiased programs.
- Calibration: an overconfident predictor (prob ≈ 0.85 for both classes)
  gives **ECE 0.418** vs a class-tracking predictor's **0.099** — the
  miscalibrated detector is clearly penalised.
- A single-class held-out fold does not crash the pipeline.

## A real bug found and fixed
The original `calibration_curve_scores` computed ECE as an **unweighted** mean
over bins (`np.mean(|avg−frq|)`), which over-weights sparse bins and does not
match the standard ECE. It was corrected to a **mass-weighted** sum
`(1/N)·Σ n_b·|meanconf_b − fracpos_b|` (manual binning, since sklearn's
`calibration_curve` does not return bin counts). The test caught this.

## One limitation
Everything here is synthetic. A real-data version needs actual docking runs
(DUD-E / PDBbind across ≥3 programs: Vina, GNINA, AutoDock, Glide) with
experimental binder labels, plus a per-program base-rate audit before the
leave-program-out AUROC is meaningful.

## Reproduce
```
cd project_14 && python -m pytest tests/ -q
```
