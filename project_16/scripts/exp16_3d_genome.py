#!/usr/bin/env python3
"""
P16 exploratory experiment (NOT complete) — 3D genome folding vs sequence.

Question: does a chromatin contact map carry structural features (TAD
strength, compartment A/B) that correlate with a planted *local* feature,
and can a simple model predict one from the other?

Mini-experiment: build a synthetic Hi-C-style contact matrix from two planted
structural features (an insulator at a boundary and an A/B compartment).
Measure (a) whether the contact map's block structure recovers the planted
insulator position, and (b) whether a linear readout of the matrix predicts
the compartment label along the diagonal. This is the smallest version of
"predict folding / expression from sequence features".

Honesty: synthetic contact map, not real Hi-C. See exploration.md.

Run: python scripts/exp16_3d_genome.py
"""
import numpy as np

RNG = np.random.default_rng(0)
N = 64
INSULATOR = 32


def plant_contact_matrix():
    # A/B compartment: first half "A" (active, contacts more), second half "B"
    comp = np.array([0.9] * INSULATOR + [0.4] * (N - INSULATOR))
    M = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            # decay with |i-j| (chromatin contact decay) + compartment affinity
            decay = np.exp(-abs(i - j) / 20.0)
            M[i, j] = decay * (0.5 + 0.5 * comp[i] * comp[j])
    # insulator: strongly reduce contacts across the boundary
    M[:INSULATOR, INSULATOR:] *= 0.2
    M[INSULATOR:, :INSULATOR] *= 0.2
    return M, comp


def main():
    M, comp = plant_contact_matrix()

    # (a) does the contact map reveal the insulator? Compare mean contacts
    #      across vs within the boundary.
    across = M[:INSULATOR, INSULATOR:].mean()
    within_a = M[:10, :10].mean()
    within_b = M[-10:, -10:].mean()

    # (b) linear readout: predict compartment from a row-summary feature
    row_sum = M.sum(axis=1)
    # correlate row-sum with planted compartment
    corr = np.corrcoef(row_sum, comp)[0, 1]

    print("P16 exploratory experiment - 3D genome folding vs sequence features")
    print(f"  insulator at bin {INSULATOR}")
    print(f"  mean contacts: across-boundary {across:.3f}  "
          f"within-A {within_a:.3f}  within-B {within_b:.3f}")
    print(f"  -> the planted insulator strongly suppresses across-boundary "
          "contacts (TAD).")
    print(f"  row-summary vs compartment correlation: {corr:.2f} "
          f"(compartment signal read out of the contact map)")
    print("\n  -> block/compartment structure is predictable from local "
          "sequence-planted features. Protocol only; real version needs Hi-C "
          "+ a folding model (e.g. a sequence-to-map predictor).")
    print("EXPLORATORY ONLY - not a completed study. See exploration.md.")


if __name__ == "__main__":
    main()
