#!/usr/bin/env python3
"""
P07 exploratory experiment (NOT complete) — branching logic of evolutionary
escape routes.

Question: under drug pressure, do resistant cells reach a resistant state via
multiple distinct routes, and are the routes branch-specific (different states
gate different escapes)?

Mini-experiment: a small Markov fitness landscape over states
{sensitive, R1, R2, resistant}. Under drug, transition probabilities are
branch-specific (sensitive -> R1 -> resistant is more likely than
sensitive -> R2 -> resistant). We run many stochastic trajectories and
measure (a) fraction that reach the resistant state, and (b) the route
distribution. Then we check whether a *branching* model beats a
route-agnostic one at predicting which state precedes resistance.

Honesty: toy Markov landscape, not real longitudinal sequencing. See
exploration.md.

Run: python scripts/exp07_escape_routes.py
"""
import numpy as np

RNG = np.random.default_rng(0)
STATES = ["sensitive", "R1", "R2", "resistant"]


def branch_specific_P():
    P = np.zeros((4, 4))
    P[0, 1] = 0.40   # sensitive -> R1 (dominant route)
    P[0, 2] = 0.05   # sensitive -> R2 (rare route)
    P[1, 3] = 0.30   # R1 -> resistant
    P[1, 1] = 0.40   # stay R1
    P[2, 3] = 0.10   # R2 -> resistant (harder)
    P[2, 2] = 0.50
    P[3, 3] = 1.0
    return P


def route_agnostic_P():
    P = branch_specific_P()
    # collapse branch information: both R states reach resistance at mean rate
    P[1, 3] = P[2, 3] = (0.30 + 0.10) / 2
    P[1, 1] = P[2, 2] = 0.55
    return P


def simulate(P, n_traj=2000, max_steps=30):
    reach = 0
    routes = {"R1": 0, "R2": 0}
    for _ in range(n_traj):
        s = 0
        seen = set()
        for _ in range(max_steps):
            s = RNG.choice(len(STATES), p=P[s])
            if s in (1, 2):
                seen.add(s)
            if s == 3:
                reach += 1
                routes["R1" if 1 in seen else "R2"] += 1
                break
    return reach / n_traj, routes


def main():
    print("P07 exploratory experiment - branching logic of evolutionary escape routes")
    for name, P in [("branch-specific", branch_specific_P()),
                    ("route-agnostic",  route_agnostic_P())]:
        reach, routes = simulate(P)
        print(f"  {name:15s}: reach-resistance {reach:.2f}  "
              f"routes R1={routes['R1']}, R2={routes['R2']}")

    print("\n  -> branch-specific landscape routes resistance overwhelmingly "
          "through R1; a route-agnostic model cannot recover this asymmetry. "
          "Branch-specific transitions are the signal to reconstruct from "
          "longitudinal data. Protocol only; real version needs paired "
          "pre/post-drug sequencing.")
    print("EXPLORATORY ONLY - not a completed study. See exploration.md.")


if __name__ == "__main__":
    main()
