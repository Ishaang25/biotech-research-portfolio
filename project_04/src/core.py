"""Core computations for P04: "Confidently Incorrect Annotations".

P04 research question (see novelty_audit.md / scoring.md):
    Given (prediction, confidence, ground_truth) records from a
    cell-type/sequence annotation tool, detect records that are
    *confidently wrong* (high confidence AND wrong label), quantify
    their rate (CIR), and diagnose confidence quality (ECE).

Scope note: this is a minimal, runnable supporting-project core.
All data used anywhere in this project is synthetic. No network I/O,
no external data files.

Core definitions
----------------
- wrong(record)       : prediction != ground_truth
- confident(record)    : confidence >= threshold
- confidently wrong    : wrong AND confident
- CIR (confident-incorrect rate), threshold t:
        |{i: conf_i >= t and pred_i != truth_i}| / N
  i.e. the share of ALL records that are confidently wrong.
- ECE (expected calibration error), n bins:
        sum_b (n_b / N) * | acc_b - mean_conf_b |
  where bins are formed on the confidence score. High ECE means the
  model's stated confidence does not match its realized accuracy
  (i.e. it is miscalibrated, which is what produces confidently
  wrong records).
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

import numpy as np

__all__ = [
    "AnnotationRecord",
    "records_to_array",
    "confident_wrong_mask",
    "flag_confidently_incorrect",
    "confident_incorrect_rate",
    "confidence_conditioned_accuracy",
    "expected_calibration_error",
    "make_miscalibrated_synthetic",
    "demo",
]


@dataclass(frozen=True)
class AnnotationRecord:
    """One annotation decision: a predicted label, a confidence in [0, 1],
    and the true label.

    prediction / ground_truth may be strings or ints, but must be
    comparable within one dataset.
    """

    prediction: object
    confidence: float
    ground_truth: object

    def __post_init__(self) -> None:
        if not 0.0 <= self.confidence <= 1.0:
            raise ValueError(
                f"confidence must be in [0, 1], got {self.confidence}"
            )
        if self.prediction == self.ground_truth:
            # not an error, but callers sometimes want it; keep records
            # of both correct and incorrect annotations
            pass

    @property
    def correct(self) -> bool:
        return self.prediction == self.ground_truth


def records_to_array(records):
    """Convert an iterable of AnnotationRecord to numpy views.

    Returns (predictions, confidences, truths, correctness) where
    predictions/confidences/truths are object/float arrays and
    correctness is a bool array.
    """
    if len(records) == 0:
        empty = np.array([], dtype=np.float64)
        obj = np.array([], dtype=object)
        return obj, empty, obj, np.array([], dtype=bool)
    arrs = [dataclasses.astuple(r) for r in records]
    predictions = np.array([a[0] for a in arrs], dtype=object)
    confidences = np.array([a[1] for a in arrs], dtype=np.float64)
    truths = np.array([a[2] for a in arrs], dtype=object)
    correctness = predictions == truths
    return predictions, confidences, truths, correctness


def confident_wrong_mask(records, threshold: float = 0.9) -> np.ndarray:
    """Boolean mask over records: high confidence AND wrong label."""
    _pred, conf, _truth, correct = records_to_array(records)
    if not 0.0 < threshold <= 1.0:
        raise ValueError(f"threshold must be in (0, 1], got {threshold}")
    return (conf >= threshold) & (~correct)


def flag_confidently_incorrect(
    records, threshold: float = 0.9, top_k: int | None = None
):
    """Return the records that are confidently wrong, optionally keeping
    only the top-k most confident of them (ties broken stably by index).

    A top_k cap is the natural first step of a human-in-the-loop
    review queue: flag the annotations a biologist should re-check.
    """
    mask = confident_wrong_mask(records, threshold)
    _pred, conf, _truth, _correct = records_to_array(records)
    order = np.where(mask)[0]
    if top_k is not None:
        # sort the flagged ones by descending confidence
        ranked = order[np.argsort(-conf[order], kind="stable")]
        order = ranked[:top_k]
    return [records[i] for i in order]


def confident_incorrect_rate(records, threshold: float = 0.9) -> float:
    """CIR: fraction of ALL records that are confident-wrong.

    For a perfectly calibrated model with accuracy a, CIR at t is
    roughly (1 - a_high_conf) * share_high_conf; a miscalibrated,
    overconfident model shows a much larger CIR than its ECE alone
    would suggest at the top of the confidence range.
    """
    mask = confident_wrong_mask(records, threshold)
    n = len(records)
    return float(mask.sum()) / n if n else 0.0


def confidence_conditioned_accuracy(
    records, threshold: float = 0.9
) -> float:
    """Accuracy restricted to the confident subset (conf >= threshold).

    CIR + this value together describe the flag population: CIR says
    how big it is relative to everything; this says how wrong the
    confident calls are among confident calls. Undefined (0.0) when no
    record meets the threshold.
    """
    _pred, conf, _truth, correct = records_to_array(records)
    sel = conf >= threshold
    return float(correct[sel].mean()) if sel.any() else 0.0


def expected_calibration_error(
    records, n_bins: int = 10, confidence: np.ndarray | None = None
) -> float:
    """ECE over the confidence scores, binned into n_bins buckets.

    ECE = sum_b (n_b / N) * |acc_b - mean_conf_b|. A calibrated model
    has small ECE; a systematically overconfident model (high
    confidence, mediocre accuracy) has large ECE concentrated in the
    high-confidence bins.
    """
    if confidence is None:
        _pred, confidence, _truth, _correct = records_to_array(records)
    else:
        _pred, _, _truth, _correct = records_to_array(records)
    n = len(confidence)
    if n == 0:
        return 0.0
    if n_bins < 1:
        raise ValueError("n_bins must be >= 1")
    ece = 0.0
    for b in range(n_bins):
        lo, hi = b / n_bins, (b + 1) / n_bins
        if b == n_bins - 1:
            sel = (confidence >= lo) & (confidence <= hi)
        else:
            sel = (confidence >= lo) & (confidence < hi)
        if sel.any():
            acc = float(_correct[sel].mean())
            mean_conf = float(confidence[sel].mean())
            ece += sel.sum() / n * abs(acc - mean_conf)
    return float(ece)


def make_miscalibrated_synthetic(n: int = 400, seed: int = 42) -> list[AnnotationRecord]:
    """Generate a synthetic, deliberately miscalibrated annotation set.

    Construction (fully synthetic, no real data):
      - 4 cell-type labels, 60/20/10/10 prevalence.
      - For common types the tool is fairly good (true accuracy 0.85)
        but overconfident: ~80% of records get confidence 0.9-0.99.
      - For rare types the tool mostly predicts the common label with
        similar high confidence, but with true accuracy only 0.30.
    Result: overall accuracy looks decent, yet the high-confidence
    slice is badly miscalibrated -> elevated CIR and ECE.
    """
    rng = np.random.default_rng(seed)
    labels = ["T-cell", "B-cell", "NK-cell", "DC"]
    prevalence = [0.60, 0.20, 0.10, 0.10]
    acc_by_type = {"T-cell": 0.85, "B-cell": 0.85, "NK-cell": 0.30, "DC": 0.30}
    records: list[AnnotationRecord] = []
    for _ in range(n):
        truth = rng.choice(labels, p=prevalence)
        correct = rng.random() < acc_by_type[truth]
        if correct:
            pred = truth
        else:
            # wrong calls land on the most common type (the classic
            # "rare type misannotated as common type" failure mode)
            pred = rng.choice(["T-cell", "B-cell"])
        # overconfident: most records sit at 0.9-0.99 regardless of correctness
        conf = 0.90 + 0.09 * rng.random() if rng.random() < 0.8 else rng.random()
        records.append(AnnotationRecord(pred, round(float(conf), 3), truth))
    return records


def demo() -> None:
    """Run the synthetic miscalibrated example and print headline numbers."""
    records = make_miscalibrated_synthetic(n=400, seed=42)
    n = len(records)
    acc = confidence_conditioned_accuracy(records, 1.0)  # plain accuracy
    cir = confident_incorrect_rate(records, 0.9)
    ece = expected_calibration_error(records, n_bins=10)
    flagged = flag_confidently_incorrect(records, 0.9, top_k=5)
    print(f"[synthetic] n = {n} records, 4 labels")
    print(f"[synthetic] overall accuracy          = {acc:.3f}")
    print(f"[synthetic] CIR @ conf>=0.9           = {cir:.3f}")
    print(f"[synthetic] accuracy within conf>=0.9 = {confidence_conditioned_accuracy(records, 0.9):.3f}")
    print(f"[synthetic] ECE (10 bins)             = {ece:.3f}")
    print("[synthetic] top-5 flagged confidently-wrong records:")
    for r in flagged:
        print(
            f"    pred={r.prediction:<7s} truth={r.ground_truth:<7s} conf={r.confidence:.3f}"
        )


if __name__ == "__main__":
    demo()
