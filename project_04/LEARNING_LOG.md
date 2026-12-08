# Learning Log - Project 04: Confidently Incorrect Cell-Type Annotations

**Scope note:** The implemented core (`src/core.py`) and its tests run on
synthetic data only. All numbers quoted here come from the seeded
synthetic miscalibrated set (n = 400, seed 42), not from any real
annotation benchmark. A real-data version would need a
ground-truth-labeled annotation set and a calibrated confidence source
(softmax, posterior, or conformal bound) per call.

## 1. What "Confidence" Is Supposed to Mean: Calibration

### Biological motivation
Cell-type annotation tools (SingleR, scANVI, scBERT) return a label plus
a confidence score. Biologists sort their review queue by confidence, on
the implicit promise that "confidence 0.95" means "wrong about 5% of
the time". When that promise is broken - when a tool stamps rare cell
types as common types at 0.97 - the annotation is not just wrong, it is
*confidently* wrong, and nobody will review it. That is the failure mode
this project targets.

### Mathematical intuition
A scorer f(x) in [0,1] for the correct class is **calibrated** when the
confidence equals the realized accuracy in each confidence region:

    P(y = f(x) | f(x) = c) = c     for all c

Intuition: if I say "90% confident", across all such calls I should be
right 90% of the time. Miscalibration is the systematic gap between
stated confidence and realized accuracy; **overconfidence** (the
familiar case for annotation tools) means stated > realized, usually in
the high-confidence slice.

## 2. Two Complementary Diagnostics: ECE and CIR

### Expected Calibration Error (ECE) - why it happens
Split predictions into n_bins confidence bins b = [lo, hi):
    ECE = sum_b (n_b / N) * | acc_b - conf_b |
where acc_b is realized accuracy in the bin and conf_b is the mean
confidence in it. ECE is a weighted average gap - it localizes the
miscalibration to the bins that carry the most predictions. A tool with
high ECE in the 0.9-1.0 bin is overconfident exactly where users trust
it most.

### Confident-Incorrect Rate (CIR) - how much damage
CIR at threshold t measures the share of *all* records that are both
confident and wrong:
    CIR(t) = |{i : conf_i >= t and pred_i != truth_i}| / N
ECE and CIR are complementary: ECE diagnoses *why* the damage happens
(miscalibration), CIR quantifies *how much* of the annotation set is in
the high-confidence-wrong zone that a human review queue built on
confidence would miss. In the synthetic set, overall accuracy is ~0.80
yet CIR at conf >= 0.9 is ~0.145 with ECE ~0.173: the tool looks decent
on the surface and is badly overconfident where it matters.

### How we build it
- `confident_wrong_mask`: `(conf >= t) & (pred != truth)` - the
  confidently-wrong zone, thresholdable for review queues.
- `flag_confidently_incorrect`: the mask plus an optional top-k cap,
  ranked by descending confidence - the "human-in-the-loop" queue.
- `make_miscalibrated_synthetic`: a constructed 4-label set with
  60/20/10/10 prevalence, high stated confidence, and a "rare type
  misannotated as common type" bias - the classic miscalibration
  signature.

## 3. Fixing It: Temperature Scaling and Conformal Prediction

### Temperature scaling
Post-hoc calibration of a model with logits z: replace the softmax with
    P_i = softmax(z / T)_i
and fit a single scalar T on a held-out set by minimizing the
cross-entropy of the confidences. It rescales the sharpness of the
whole score without touching the argmax - accuracy is essentially
unchanged, calibration improves. This is the cheapest first fix in any
annotation pipeline.

### Conformal prediction
A distribution-free guarantee instead of a learned one: with a
calibration set of size n, a conformal set has coverage 1 - alpha -
i.e. the true label falls inside the returned label set with at least
that probability, for *any* base model. The cost is set size: a
miscalibrated overconfident model returns large sets on exactly the
hard, rare-label cells, which is itself a useful "I don't know" signal
that can drive the review queue.

## 4. How We Evaluate This Work

### Success criteria
1. Calibration benchmark of 4-5 annotation tools across 3-4 labeled
   datasets (PBMC 3k/68k, HCA subsets), with reliability diagrams and
   ECE/Brier per tool.
2. Post-hoc fixes (temperature scaling, conformal sets) that improve
   ECE at unchanged accuracy.
3. A working review-queue artifact: top-k CIR flags that concentrate on
   rare-label misannotations.

### Discussion questions
1. Is CIR at 0.9 a fair threshold, or should it be set per-label where
   prevalence differs 10-fold?
2. Should a rare cell type's misannotation count more in the metric
   (label-weighted CIR) even though it is a small fraction of records?
3. When a tool is calibrated but *wrong* (low ECE, bad accuracy), does
   CIR catch it - and should we report ECE and CIR side by side always?
