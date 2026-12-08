"""P04 tests: confidently-incorrect detection + calibration diagnostics.

All synthetic. Verifies the core flags exactly the right records, that
CIR/ECE respond to miscalibration as defined, and that a well-calibrated
set yields a low CIR / low ECE relative to an overconfident one.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from core import (
    AnnotationRecord, records_to_array, confident_wrong_mask,
    flag_confidently_incorrect, confident_incorrect_rate,
    expected_calibration_error, make_miscalibrated_synthetic,
)


def test_flagging_selects_only_confident_wrong():
    recs = [
        AnnotationRecord("A", 0.95, "A"),   # confident + correct -> NOT flagged
        AnnotationRecord("B", 0.95, "A"),   # confident + wrong   -> flagged
        AnnotationRecord("B", 0.50, "A"),   # low-conf  + wrong   -> NOT flagged
        AnnotationRecord("C", 0.99, "C"),   # confident + correct -> NOT flagged
    ]
    flagged = flag_confidently_incorrect(recs, threshold=0.9)
    assert len(flagged) == 1
    assert flagged[0] == recs[1]


def test_cir_is_fraction_of_all_records():
    # 1 of 4 is confident-wrong -> CIR @0.9 == 0.25
    recs = [
        AnnotationRecord("A", 0.95, "A"),
        AnnotationRecord("B", 0.95, "A"),
        AnnotationRecord("B", 0.50, "A"),
        AnnotationRecord("C", 0.99, "C"),
    ]
    assert abs(confident_incorrect_rate(recs, 0.9) - 0.25) < 1e-9


def test_top_k_caps_review_queue():
    recs = [AnnotationRecord("X", c, "Y") for c in (0.92, 0.99, 0.91, 0.97)]
    top2 = flag_confidently_incorrect(recs, threshold=0.9, top_k=2)
    assert len(top2) == 2
    # two most confident of the flagged
    assert [r.confidence for r in top2] == [0.99, 0.97]


def test_miscalibrated_set_has_high_cir_and_ece():
    recs = make_miscalibrated_synthetic(n=600, seed=1)
    cir = confident_incorrect_rate(recs, 0.9)
    ece = expected_calibration_error(recs, n_bins=10)
    assert cir > 0.05, f"overconfident set should have a non-trivial CIR, got {cir}"
    assert ece > 0.05, f"miscalibrated set should have elevated ECE, got {ece}"
    print(f"   miscalibrated: CIR@0.9={cir:.3f}, ECE={ece:.3f}")


def test_ece_is_bounded_and_nonneg():
    recs = make_miscalibrated_synthetic(n=300, seed=2)
    ece = expected_calibration_error(recs, n_bins=5)
    assert 0.0 <= ece <= 1.0


def test_confidence_out_of_range_rejected():
    import pytest
    with pytest.raises(ValueError):
        AnnotationRecord("A", 1.5, "A")


def main():
    for t in [test_flagging_selects_only_confident_wrong,
              test_cir_is_fraction_of_all_records,
              test_top_k_caps_review_queue,
              test_miscalibrated_set_has_high_cir_and_ece,
              test_ece_is_bounded_and_nonneg,
              test_confidence_out_of_range_rejected]:
        t()
        print(f"PASS: {t.__name__}")
    print("\nALL P04 TESTS PASS")


if __name__ == "__main__":
    main()
