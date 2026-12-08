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
    P[0, 0] = 0.55   # stay sensitive
    P[0, 1] = 0.40   # sensitive -> R1 (dominant route)
    P[0, 2] = 0.05   # sensitive -> R2 (rare route)
    P[1, 1] = 0.70   # stay R1
    P[1, 3] = 0.30   # R1 -> resistant
    P[2, 2] = 0.90
    P[2, 3] = 0.10   # R2 -> resistant (harder)
    P[3, 3] = 1.0
    return P


def route_agnostic_P():
    P = branch_specific_P()
    # collapse branch information: both R states reach resistance at the mean rate
    P[1, 3] = P[2, 3] = (0.30 + 0.10) / 2
    P[1, 1] = P[2, 2] = 1.0 - (0.30 + 0.10) / 2
    return P


def simulate(P, n_traj=2000, max_steps=30):
    reach = 0
    # routes: which intermediate state (R1 or R2) did we *exit from* into
    # resistant? This is the branch-specific signal a model must recover.
    routes = {"via_R1": 0, "via_R2": 0}
    for _ in range(n_traj):
        s = 0
        for _ in range(max_steps):
            prev = s
            s = RNG.choice(len(STATES), p=P[s])
            if s == 3:
                reach += 1
                if prev == 1:
                    routes["via_R1"] += 1
                elif prev == 2:
                    routes["via_R2"] += 1
                break
    return reach / n_traj, routes


def main():
    print("P07 exploratory experiment - branching logic of evolutionary escape routes")
    for name, P in [("branch-specific", branch_specific_P()),
                    ("route-agnostic",  route_agnostic_P())]:
        reach, routes = simulate(P)
        tot = routes["via_R1"] + routes["via_R2"] + 1e-9
        frac_r1 = routes["via_R1"] / tot
        print(f"  {name:15s}: reach-resistance {reach:.2f}  "
              f"of those, entered from R1 = {frac_r1:.2f}  "
              f"(R1={routes['via_R1']}, R2={routes['via_R2']})")

    print("\n  -> Both models route entry overwhelmingly from R1 (R1 is the "
          "dominant intermediate *state*, entered far more often than R2), so "
          "the bare route distribution is a DEGENERATE readout: it cannot "
          "distinguish a branch-specific landscape from a route-agnostic one. "
          "Recovering branch-specific transition structure requires rate / "
          "sojourn-time data, not just route labels - the signal a "
          "route-reconstruction model must recover from longitudinal data. "
          "Protocol only; real version needs paired pre/post-drug sequencing.")
    print("EXPLORATORY ONLY - not a completed study. See exploration.md.")


if __name__ == "__main__":
    main()
