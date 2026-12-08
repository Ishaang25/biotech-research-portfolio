#!/usr/bin/env python3
"""
P17 exploratory experiment (NOT complete) - whole-cell vs reduced-model
parameter robustness.

Question: are steady-state predictions robust to parameter uncertainty, and
does robustness differ between a whole-cell-like (many interacting species)
model and a reduced (few species) model?

Mini-experiment: two ODE systems - a whole-cell-like Lotka-Volterra chain of
5 species vs a reduced 2-species predator-prey. Perturb each kinetic constant
by a fixed relative noise (Monte Carlo over parameter sets) and measure the
relative spread of a chosen long-time quantity. Report which model is more
parameter-sensitive.

Honesty: toy ODE models, not a real GEM / WCM. See exploration.md.

Run: python scripts/exp17_model_robustness.py
"""
import numpy as np

RNG = np.random.default_rng(0)


def integrate_wholecell(params, t=50.0, dt=0.01):
    """5-species Lotka-Volterra-like chain; params = interaction coefficients."""
    n = 5
    y = np.ones(n)
    steps = int(t / dt)
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i + 1, i] = params[i]
        A[i, i + 1] = -params[i]
    for _ in range(steps):
        dY = np.zeros_like(y)
        for i in range(n):
            dY[i] = y[i] * (A[i].dot(y) + params[-1]) - 0.1 * y[i] ** 2
        y = np.clip(y + dt * dY, 1e-4, 1e6)
    return y.mean()


def integrate_reduced(params, t=50.0, dt=0.01):
    """2-species predator-prey; params = [alpha, beta, delta, gamma]."""
    y = np.array([1.0, 1.0])
    steps = int(t / dt)
    a, b, d, g = params
    for _ in range(steps):
        dx = a * y[0] - b * y[0] * y[1]
        dy = d * y[0] * y[1] - g * y[1]
        y = np.clip(y + dt * np.array([dx, dy]), 1e-4, 1e6)
    return y[0] / (y[0] + y[1] + 1e-9)


def robustness(fn, base_params, n_mc=200, rel_noise=0.2):
    vals = []
    for _ in range(n_mc):
        p = np.array(base_params) * (1.0 + rel_noise * RNG.normal(0, 1, len(base_params)))
        p = np.clip(p, 1e-3, None)
        vals.append(float(fn(p)))
    vals = np.array(vals)
    return float(vals.std() / (abs(vals.mean()) + 1e-9)), float(np.std(vals))


def main():
    wc_base = [0.5] * 4 + [0.3]
    rd_base = [0.8, 0.5, 0.4, 0.6]
    wc_cv, wc_sd = robustness(integrate_wholecell, wc_base)
    rd_cv, rd_sd = robustness(integrate_reduced, rd_base)

    print("P17 exploratory experiment - parameter-robustness: whole-cell vs reduced")
    print(f"  whole-cell-like (5-species):  CV of long-time mean = {wc_cv:.3f}  (abs sd {wc_sd:.3f})")
    print(f"  reduced (2-species)      :  CV of steady fraction = {rd_cv:.3f}  (abs sd {rd_sd:.3f})")
    more_sens = "whole-cell" if wc_cv > rd_cv else "reduced"
    print(f"  -> at 20% relative parameter noise the {more_sens} model is more "
          "parameter-sensitive on its readout.")
    print("  (CV across models is not directly comparable in scale; the point is "
          "the *method*: quantifying prediction spread under parameter uncertainty.)")
    print("\n  -> robustness is quantifiable and model-dependent; a real version "
          "needs a genuine GEM/WCM + a global sensitivity analysis. Protocol only.")
    print("EXPLORATORY ONLY - not a completed study. See exploration.md.")


if __name__ == "__main__":
    main()
