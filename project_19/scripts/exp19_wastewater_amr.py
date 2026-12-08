#!/usr/bin/env python3
"""
P19 exploratory experiment (NOT complete) - wastewater AMR / microbial-threat
surveillance signal.

Question: in a wastewater metagenomic sample, can a detector flag a *sudden
influx* of a specific antibiotic-resistance gene (ARG) that signals a rising
public-health threat, AND attribute it to the right ARG - where a naive
"total resistance gene load" baseline cannot?

Mini-experiment: synthetic weekly ARG-abundance time series for several ARGs.
Two background ARGs carry a slow secular rise (background load drifts up),
while one *target* ARG jumps sharply in the final weeks (an "influx").
Compare two detectors:
  1. naive      = total ARG abundance (all ARGs summed). Rises with ANY
                  background drift -> poor baseline specificity; cannot say
                  which ARG is the culprit.
  2. per-ARG z  = per-ARG standardised deviation vs its own history -> flags
                  the spike and identifies the culprit ARG.
Measure: baseline false-alarm rate over pre-influx weeks and whether the
detector names the correct ARG in the final week.

Honesty: synthetic abundance series, not real metagenome. See exploration.md.
A real version needs sequenced wastewater metagenomes + ARG annotation
(e.g. CARD) + temporal cross-validation.

Run: python scripts/exp19_wastewater_amr.py
"""
import numpy as np

RNG = np.random.default_rng(0)
N_WEEKS = 24
N_ARGS = 6
ARG_NAMES = ["blaTEM-1", "mcr-1", "vanA", "mecA", "tetM", "ermB"]
INFLUX_ARG = "mcr-1"
RISING_ARGS = ["blaTEM-1", "vanA"]   # background secular drift


def plant_series(jump=2.5, seed=0):
    """Weekly log-abundance for each ARG. Target jumps in the last 3 weeks;
    two background ARGs drift up slowly across the whole series."""
    rng = np.random.default_rng(seed)
    base = rng.uniform(-2.0, 0.0, N_ARGS)
    X = np.zeros((N_WEEKS, N_ARGS))
    for w in range(N_WEEKS):
        drift = 0.05 * w            # slow secular rise applied to background
        for a in range(N_ARGS):
            X[w, a] = base[a] + (drift if ARG_NAMES[a] in RISING_ARGS else 0.0) \
                         + rng.normal(0, 0.12)
    i = ARG_NAMES.index(INFLUX_ARG)
    for w in range(N_WEEKS - 3, N_WEEKS):        # the last 3 weeks: sharp influx
        X[w, i] += jump * ((w - (N_WEEKS - 3)) + 1) / 3.0
    return X


def detector_naive(X, thr=2.0):
    """Total ARG load. Returns final-week alarm, baseline false-alarm rate,
    and a (fixed, meaningless) attribution: it cannot name a culprit."""
    total = X.sum(axis=1)
    hist = total[:-3]
    z = (total - hist.mean()) / (hist.std() + 1e-9)
    final_hit = bool(z[-1] >= thr)
    base_fa = float(np.mean(z[:-3] >= thr))
    return final_hit, base_fa, "total-load (no attribution)"


def detector_zscore(X, thr=2.0):
    """Per-ARG z-score vs that ARG's own history; max over ARGs is the alarm."""
    hist = X[:-3]
    z = (X - hist.mean(axis=0)) / (hist.std(axis=0) + 1e-9)
    alarm = z.max(axis=1)
    final_hit = bool(alarm[-1] >= thr)
    base_fa = float(np.mean(alarm[:-3] >= thr))
    culprit = ARG_NAMES[int(z[-1].argmax())]
    return final_hit, base_fa, culprit


def main():
    X = plant_series()
    print(f"P19 exploratory experiment - wastewater ARG-influx detector (target = {INFLUX_ARG})")

    nh, nfa, nat = detector_naive(X)
    zh, zfa, zattr = detector_zscore(X)

    print(f"  naive total-ARG : final-week hit={nh}, baseline false-alarm={nfa:.2f}, "
          f"attribution -> {nat}")
    print(f"  per-ARG z-score : final-week hit={zh}, baseline false-alarm={zfa:.2f}, "
          f"attribution -> {zattr}")
    print(f"\n  -> the differentiator is ATTRIBUTION, not the raw alarm: the naive "
          "total-load detector cannot say which ARG is the culprit (background "
          f"drift from {', '.join(RISING_ARGS)} swamps any single-ARG signal in the "
          "aggregate).")
    print(f"  -> the per-ARG detector attributes the final-week alarm to "
          f"{zattr} (planted target: {INFLUX_ARG}), which the naive baseline cannot do.")
    print("  -> per-ARG attribution beats naive total-load for targeted "
          "surveillance. Protocol only; a real version needs metagenomes + "
          "CARD annotation + temporal cross-validation. See exploration.md.")
    print("EXPLORATORY ONLY - not a completed study.")


if __name__ == "__main__":
    main()
