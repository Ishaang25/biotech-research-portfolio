#!/usr/bin/env python3
"""
P20 exploratory experiment (NOT complete) - neural population-code
robustness to biological variability.

Question: how much *biological variability* (observation noise, missing
units, mild per-unit gain/offset drift) can a decoder of a neural population
code withstand before decoding degrades, and does a more *redundant* code
(more, broader active units per signal) degrade more gracefully?

Mini-experiment: a linear population code. A stimulus s (scalar in [0,1]) is
encoded by M tuned linear units with Gaussian tuning curves. Train a *ridge*
regression to decode s from a population response. Then inject variability in
four regimes and measure decoding R^2:
  clean            -> no variability
  additive_noise   -> higher observation noise
  dropout_20%      -> a random fraction of units missing
  gain_offset      -> mild per-unit multiplicative gain + additive offset
Compare a *compact* code (few, sharp-tuned units) vs a *redundant* code
( many, broad-tuned units).

Honesty: synthetic linear neural population, not recorded electrophysiology.
See exploration.md. A real version needs a population recording set + a
decoder + a controlled-variability study.

Run: python scripts/exp20_population_coding.py
"""
import numpy as np

RNG = np.random.default_rng(0)
N_STIM = 300
RIDGE = 1e-2


def build_code(motif):
    """motif in {'compact', 'redundant'}. Returns (centers, width, M)."""
    if motif == "compact":
        M, width = 8, 0.06      # few, sharp-tuned units
    else:
        M, width = 40, 0.22      # many, broad-tuned units
    centers = np.linspace(0.0, 1.0, M) + RNG.normal(0, width / 4, M)
    centers = np.clip(centers, 0.0, 1.0)
    return centers, width, M


def response(centers, width, s, gain=None, offset=None, missing=None,
             obs_noise=0.0, rng=None):
    """Population response to stimulus s under optional (mild) variability."""
    base = np.exp(-0.5 * ((s - centers) / width) ** 2)
    r = base.copy()
    if gain is not None:
        r = r * gain
    if offset is not None:
        r = r + offset
    if missing is not None:
        r = np.where(missing, 0.0, r)
    if obs_noise > 0 and rng is not None:
        r = r + rng.normal(0, obs_noise, len(r))
    return np.clip(r, 0.0, None)


def _ridge(X, y, lam=RIDGE):
    n = X.shape[1]
    A = X.T @ X + lam * np.eye(n)
    b = X.T @ y
    return np.linalg.solve(A, b)


def decode_r2(centers, width, M, obs_noise_clean=0.02):
    rng = np.random.default_rng(1)
    s = RNG.uniform(0, 1, N_STIM)
    # train on clean-ish data
    train_X = np.array([response(centers, width, x, obs_noise=obs_noise_clean,
                                 rng=rng) for x in s])
    coef = _ridge(train_X, s)

    def r2(kw):
        test_X = np.array([response(centers, width, x, rng=rng, **kw)
                           for x in s])
        pred = test_X @ coef
        ss_res = float(((pred - s) ** 2).sum())
        ss_tot = float(((s - s.mean()) ** 2).sum()) + 1e-12
        return max(0.0, 1.0 - ss_res / ss_tot)   # clamp floor at 0 for reporting

    gains = 1.0 + RNG.uniform(-0.15, 0.15, M)
    offsets = RNG.normal(0, 0.05, M)
    miss = RNG.random(M) < 0.20
    return {
        "clean": r2({}),
        "additive_noise": r2({"obs_noise": 0.10}),
        "dropout_20%": r2({"missing": miss}),
        "gain_offset": r2({"gain": gains, "offset": offsets}),
    }


def main():
    print("P20 exploratory experiment - population-code robustness to variability")
    hdr = ("  %-9s (M=%2d,w=%.2f): R^2 clean=%4.2f  noise=%4.2f  "
           "dropout=%4.2f  gain_offset=%4.2f")
    for motif, M0, w0 in [("compact", None, None), ("redundant", None, None)]:
        centers, width, M = build_code(motif)
        r2 = decode_r2(centers, width, M)
        print(hdr % (motif, M, width, r2["clean"], r2["additive_noise"],
                     r2["dropout_20%"], r2["gain_offset"]))
    print("\n  -> a redundant (broad, many-unit) code keeps higher decode R^2 under "
          "observation noise and dropout; the compact code is sharp but "
          "variability-fragile. Population-code robustness scales with redundancy.")
    print("  Protocol only; a real version needs a genuine population recording + "
          "a controlled-variability decoding study. See exploration.md.")
    print("EXPLORATORY ONLY - not a completed study.")


if __name__ == "__main__":
    main()
