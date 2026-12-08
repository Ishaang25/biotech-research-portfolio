"""P11 tests: exact hypervolume indicator + knee-point heuristic.

All synthetic. The NSGA-II runner (nsga2_run) needs pymoo; when it is
absent the test records that explicitly rather than asserting a real run.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from pareto_optimization import (
    hypervolume_indicator, find_knee_points, nsga2_run, ParetoResult,
)


def test_hv_single_point_analytic():
    # one point (0.5,0.5,0.5) vs ref (1,1,1): box volume = 0.5^3 = 0.125
    hv = hypervolume_indicator(np.array([[0.5, 0.5, 0.5]]), np.array([1, 1, 1]))
    assert abs(hv - 0.125) < 1e-9, hv


def test_hv_two_points_union_analytic():
    # union of boxes [0.2,0.2,0.8] and [0.5,0.5,0.5] vs ref (1,1,1) = 0.137
    hv = hypervolume_indicator(
        np.array([[0.5, 0.5, 0.5], [0.2, 0.2, 0.8]]), np.array([1, 1, 1])
    )
    assert abs(hv - 0.137) < 1e-9, hv


def test_hv_zero_when_ref_not_dominating():
    # point strictly >= reference on some axis -> excluded -> HV 0
    assert hypervolume_indicator(np.array([[2.0, 2.0, 2.0]]),
                                 np.array([1, 1, 1])) == 0.0


def test_hv_dominated_point_does_not_inflate():
    # a point dominated by another in the set adds no volume
    a = np.array([[0.2, 0.2, 0.2], [0.5, 0.5, 0.5]])  # second is dominated-ish
    hv = hypervolume_indicator(a, np.array([1, 1, 1]))
    # dominated point must not increase HV beyond the dominating one's box
    assert hv <= 0.5 ** 3 + 1e-9


def test_knee_points_convex_front():
    # middle point (0.2,0.5) is the elbow -> index 1
    front = np.array([[0.0, 1.0], [0.2, 0.5], [1.0, 0.0]])
    knees = find_knee_points(front, n_knees=1)
    assert knees[0] == 1


def test_knee_short_front_falls_back():
    # < 3 points -> module returns a single valid index (its middle fallback)
    front = np.array([[0.0, 1.0], [1.0, 0.0]])
    knees = find_knee_points(front, n_knees=1)
    assert isinstance(knees, list) and len(knees) == 1
    assert 0 <= knees[0] < len(front)


def test_nsga2_graceful_without_pymoo():
    # pymoo is optional; when absent the function must raise ImportError
    # (not some obscure error), and callers can detect it.
    def obj_fns(seq):
        return {"stability": lambda s: 0.5,
                "activity": lambda s: 0.5,
                "binding": lambda s: 0.5}
    try:
        import pymoo  # noqa: F401
        have = True
    except ImportError:
        have = False
    if have:
        # If pymoo IS present, run a tiny optimisation and check the result type.
        res = nsga2_run(
            objective_fns=obj_fns("S0"),
            initial_sequences=["S0", "S1", "S2", "S3"],
            mutate_fn=lambda s: s + "X",
            n_gen=2, pop_size=6, seed=0,
        )
        assert isinstance(res, ParetoResult)
        print(f"   (pymoo present) nsga2_run -> hypervolume={res.hypervolume:.4f}")
    else:
        import pytest
        with pytest.raises(ImportError):
            nsga2_run(
                objective_fns=obj_fns("S0"),
                initial_sequences=["S0", "S1"],
                mutate_fn=lambda s: s + "X",
            )
        print("   (pymoo absent) nsga2_run raises ImportError as documented")


def main():
    for t in [test_hv_single_point_analytic, test_hv_two_points_union_analytic,
              test_hv_zero_when_ref_not_dominating,
              test_hv_dominated_point_does_not_inflate,
              test_knee_points_convex_front, test_knee_short_front_falls_back,
              test_nsga2_graceful_without_pymoo]:
        t(); print(f"PASS: {t.__name__}")
    print("\nALL P11 TESTS PASS")


if __name__ == "__main__":
    main()
