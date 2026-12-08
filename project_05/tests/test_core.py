"""Tests for src.core: active-learning acquisition scoring for perturbation selection."""

import numpy as np
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from src.core import (
    acquisition_score,
    expected_information_gain,
    make_synthetic_candidates,
    rank_candidates,
    ucb_score,
)


def test_high_uncertainty_high_impact_beats_safe_candidate():
    # Two candidates: "risky" has high predicted impact AND high uncertainty;
    # "safe" has near-zero impact and low uncertainty (low information gain).
    candidates = {
        "gene": ["risky", "safe"],
        "predicted_impact": [3.0, 0.05],
        "uncertainty": [2.0, 0.05],
        "cost": [1.0, 1.0],
    }
    shortlist = rank_candidates(candidates, top_k=2)
    assert shortlist[0]["gene"] == "risky"
    assert shortlist[1]["gene"] == "safe"
    assert shortlist[0]["score"] > shortlist[1]["score"]


def test_ranking_is_deterministic_under_seed():
    a = rank_candidates(make_synthetic_candidates(n=40, seed=7), top_k=5)
    b = rank_candidates(make_synthetic_candidates(n=40, seed=7), top_k=5)
    assert [r["gene"] for r in a] == [r["gene"] for r in b]
    assert np.allclose([r["score"] for r in a], [r["score"] for r in b])


def test_different_seeds_give_different_pools():
    a = make_synthetic_candidates(n=20, seed=1)
    b = make_synthetic_candidates(n=20, seed=2)
    assert not np.allclose(a["predicted_impact"], b["predicted_impact"])


def test_cost_penalty_low_ranks_expensive_candidate():
    # Equal impact and uncertainty; only cost differs. With a positive
    # cost weight, the cheaper candidate must rank higher.
    candidates = {
        "gene": ["cheap", "expensive"],
        "predicted_impact": [1.0, 1.0],
        "uncertainty": [1.0, 1.0],
        "cost": [0.5, 3.0],
    }
    shortlist = rank_candidates(candidates, top_k=2, cost_weight=0.5)
    assert shortlist[0]["gene"] == "cheap"
    assert shortlist[1]["gene"] == "expensive"


def test_expected_information_gain_monotone_in_uncertainty():
    unc = np.array([0.1, 0.5, 1.0, 2.0, 5.0])
    eig = expected_information_gain(unc)
    assert np.all(np.diff(eig) > 0)
    # EIG is bounded above by 0.5 * obs_noise (in nats) as uncertainty -> inf
    assert expected_information_gain(np.array([1e6]))[0] < 0.5001


def test_shortlist_length_and_fields():
    cands = make_synthetic_candidates(n=30, seed=3)
    shortlist = rank_candidates(cands, top_k=4)
    assert len(shortlist) == 4
    for row in shortlist:
        assert set(row) >= {"rank", "gene", "score", "predicted_impact", "uncertainty"}
    assert [r["rank"] for r in shortlist] == [1, 2, 3, 4]
    # Scores sorted descending
    assert all(
        shortlist[i]["score"] >= shortlist[i + 1]["score"] for i in range(len(shortlist) - 1)
    )


def test_ucb_score_formula():
    impact = np.array([1.0, 2.0])
    unc = np.array([0.5, 0.1])
    got = ucb_score(impact, unc, kappa=2.0)
    assert np.allclose(got, impact + 2.0 * unc)


def test_top_k_larger_than_pool_returns_all_sorted():
    cands = make_synthetic_candidates(n=3, seed=5)
    shortlist = rank_candidates(cands, top_k=10)
    assert len(shortlist) == 3
    assert all(
        shortlist[i]["score"] >= shortlist[i + 1]["score"] for i in range(len(shortlist) - 1)
    )
