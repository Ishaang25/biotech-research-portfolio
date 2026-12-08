"""P09 tests: immune-exclusion fraction + linear predictor (all synthetic)."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from core import (
    CompartmentProfile, immune_exclusion_fraction,
    train_exclusion_predictor, predict_exclusion, make_synthetic_dataset,
)


def test_fully_infiltrated_is_zero_exclusion():
    p = CompartmentProfile({"CD8": 100.0}, {"CD8": 0.0}, {"CD8": 0.0})
    assert abs(immune_exclusion_fraction(p) - 0.0) < 1e-9


def test_fully_excluded_is_one():
    p = CompartmentProfile({"CD8": 0.0}, {"CD8": 50.0}, {"CD8": 50.0})
    assert abs(immune_exclusion_fraction(p) - 1.0) < 1e-9


def test_intermediate_split():
    # 25 interstitium, 75 stroma, 0 normal -> 1 - 25/100 = 0.75
    p = CompartmentProfile({"CD8": 25.0}, {"CD8": 75.0}, {"CD8": 0.0})
    assert abs(immune_exclusion_fraction(p) - 0.75) < 1e-9


def test_zero_total_sentinel():
    p = CompartmentProfile({}, {}, {})
    assert immune_exclusion_fraction(p) == 0.0


def test_predictor_recovers_planted_fibroblast_relationship():
    profiles, X, y = make_synthetic_dataset(n=600, seed=0)
    model, r2 = train_exclusion_predictor(X, y)
    assert r2 > 0.6, f"planted relationship should be recoverable, R2={r2:.2f}"
    # fibroblast density is column 0; its coefficient must be positive
    coefs = model.coef_
    assert coefs[0] > 0, f"fibroblast coefficient should be positive, got {coefs[0]:.3f}"
    print(f"   predictor R2={r2:.3f}, fibro coef={coefs[0]:.3f}")


def test_predict_exclusion_shape():
    _, X, _ = make_synthetic_dataset(n=200, seed=1)
    model, _ = train_exclusion_predictor(X, make_synthetic_dataset(n=200, seed=1)[2])
    preds = predict_exclusion(model, X)
    assert preds.shape == (200,)


def main():
    for t in [test_fully_infiltrated_is_zero_exclusion, test_fully_excluded_is_one,
              test_intermediate_split, test_zero_total_sentinel,
              test_predictor_recovers_planted_fibroblast_relationship,
              test_predict_exclusion_shape]:
        t(); print(f"PASS: {t.__name__}")
    print("\nALL P09 TESTS PASS")


if __name__ == "__main__":
    main()
