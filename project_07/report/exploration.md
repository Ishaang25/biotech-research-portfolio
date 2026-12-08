# P07 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Under drug pressure, do resistant cells reach a resistant state via multiple
distinct routes, and are those routes *branch-specific* (different
intermediate states gate different escapes)?

## What exists
- `scripts/exp07_escape_routes.py` — a toy Markov fitness landscape over
  {sensitive, R1, R2, resistant} with branch-specific transition
  probabilities. Runs many stochastic trajectories and measures (a) the
  fraction that reach the resistant state and (b) the route distribution;
  then shows a branch-specific model recovers the asymmetry that a
  route-agnostic model (collapsed intermediate rates) cannot.

## Honest status
- **Toy Markov landscape only.** No real longitudinal sequencing, no real
  escape trajectories.
- Demonstrates the *route-reconstruction protocol* (branch-specific
  transitions as the recoverable signal), not a real evolutionary-escape
  finding.
- A real version needs: paired pre/post-drug (longitudinal) sequencing of
  a treated population, variant/lineage reconstruction, and route-level
  transition estimates with statistical uncertainty.

## Do not
- Do not present the route distribution as a real experiment's result.
- Do not label this complete.
