# P18 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Does a community's *interaction architecture* determine how much total mass
it sustains / how many species coexist (a resilience readout), so that
resilience is estimable from the network alone?

## What exists
- `scripts/exp18_community_stability.py` — two 5-species competition
  Lotka-Volterra communities that differ only in interaction architecture
  (balanced: moderate competition + one mutualism pair vs hypercompetitive:
  strong symmetric competition). Integrates each to equilibrium and reports
  (a) surviving total mass, (b) species richness, (c) mass retained after a
  10% environmental push, plus net interaction strength as the tracked
  network property.

## Honest status
- **Toy ODE community only.** No real consortia time-series, no measured
  collapse metric.
- Demonstrates the *resilience readout-from-architecture protocol*, not a
  biological finding.
- A real version needs: time-series of a real microbial consortia + a
  collapse / resilience metric + estimation of interaction strengths from
  data (e.g. Granger / regression on abundance dynamics).

## Do not
- Do not present the mass / resilience numbers as a real community's result.
- Do not label this complete.
