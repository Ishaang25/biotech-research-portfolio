"""Smoke test for Project 10 state transition module with synthetic data."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np
from state_transitions import StateTransitionAnalyzer


def make_synthetic(n=300, g=50, s=3, rng_seed=0):
    rng = np.random.default_rng(rng_seed)
    centers = rng.normal(0, 2, (s, g))
    labels = rng.integers(0, s, n)
    baseline = centers[labels] + rng.normal(0, 1, (n, g))

    treated = baseline.copy()
    shifted = rng.random(n) < 0.4
    new_states = (labels[shifted] + 1 + rng.integers(0, 2, int(shifted.sum()))) % s
    treated[shifted] = centers[new_states] + rng.normal(0, 1.5, (int(shifted.sum()), g))
    return baseline, treated, shifted


def test_tf_a_ranked_above_tf_b():
    """The true driver (TF_A, upregulated in shifted cells) must score higher
    than the null TF_B under one-vs-rest regulator scoring."""
    baseline, treated, shifted = make_synthetic()
    ana = StateTransitionAnalyzer(n_states=3, seed=42)
    tf_expr = np.random.default_rng(1).normal(0, 1, (len(baseline), 2))
    tf_expr[shifted, 0] += 2.0
    scores = ana.score_regulators(tf_expr, ["TF_A", "TF_B"], baseline, treated)
    assert scores["TF_A"] > scores["TF_B"], "TF_A should score higher"


def main():
    baseline, treated, shifted = make_synthetic()
    ana = StateTransitionAnalyzer(n_states=3, seed=42)
    res = ana.estimate_transitions(baseline, treated)
    print("Transition matrix:")
    print(res.to_frame().round(2))
    print(f"Drug effect strength: {res.drug_effect_strength:.3f}")
    print(f"Dominant transitions: {res.dominant_transitions}")

    # Regulator scoring: TF_A upregulated in shifted cells
    tf_expr = np.random.default_rng(1).normal(0, 1, (len(baseline), 2))
    tf_expr[shifted, 0] += 2.0
    scores = ana.score_regulators(tf_expr, ["TF_A", "TF_B"], baseline, treated)
    print(f"Regulator scores: {scores}")
    assert scores["TF_A"] > scores["TF_B"], "TF_A should score higher"
    print("\nPASS: TF_A (true driver) correctly ranked above TF_B")


if __name__ == "__main__":
    main()
