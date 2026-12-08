# Project 04 — Confidently-Incorrect Annotations (supporting)

**Scope:** supporting project. A core computation + synthetic validation.
All data is **synthetic**; no real annotation benchmark is wired in yet.

## What was built
`src/core.py`:
- `AnnotationRecord` — one (prediction, confidence, ground-truth) decision.
- `confident_wrong_mask` / `flag_confidently_incorrect` — flag records that are
  high-confidence **and** wrong; optional top-k cap for a human review queue.
- `confident_incorrect_rate` (CIR) — share of *all* records that are
  confidently wrong, at a confidence threshold.
- `expected_calibration_error` (ECE) — confidence-quality diagnostic; the CIR
  and ECE are complementary: CIR says *how much* damage, ECE says *why*
  (miscalibration).
- `make_miscalibrated_synthetic` — a deliberately overconfident 4-label set
  (rare types misannotated as common types at high confidence).

## Synthetic result (seed-42, n=400)
- overall accuracy ≈ 0.80, yet
- **CIR @ conf≥0.9 ≈ 0.145** and **ECE ≈ 0.173** — i.e. a fifth of decisions
  in the top-confidence slice are confidently wrong, concentrated in the
  high-confidence bins. This is exactly the failure mode P04 targets: the tool
  looks calibrated on the surface but is badly overconfident where it matters.
- Tests (all synthetic): flagging selects only confident-wrong records; CIR is
  the correct fraction; top-k ranks by confidence; miscalibrated set shows
  elevated CIR/ECE; ECE stays in [0,1]. **6 tests pass.**

## One limitation
The diagnostic is defined but not yet validated against a *real* annotation
tool's outputs (e.g. cell-type / protein-function classifiers). CIR/ECE are
well-behaved on the synthetic set, but a real-data version needs a genuine
ground-truth-labeled benchmark and a confidence source (softmax /
posterior / conformal bound).

## What a real-data version needs
A labeled annotation dataset (cells or sequences), a calibrated confidence
score per call, and per-label prevalence to test whether CIR concentrates on
rare labels (the classic miscalibration signature).

## Reproduce
```
cd project_04 && python -m pytest tests/ -q
python -c "import sys; sys.path.insert(0,'src'); core=__import__('core'); core.demo()"
```
