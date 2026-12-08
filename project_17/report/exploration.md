# P17 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Are steady-state predictions of a whole-cell / reduced metabolic model
robust to parameter uncertainty, and does robustness differ between a
whole-cell-like (many interacting species) model and a reduced (few species)
model?

## What exists
- `scripts/exp17_model_robustness.py` — two ODE systems (a whole-cell-like
  5-species Lotka-Volterra chain vs a reduced 2-species predator-prey).
  Each kinetic constant is perturbed by a fixed relative noise (Monte Carlo
  over parameter sets) and the relative spread of a long-time readout is
  measured. Reports which model is more parameter-sensitive.

## Honest status
- **Toy ODE models only.** No real GEM / whole-cell model, no global
  sensitivity analysis on a genuine model.
- Demonstrates the *parameter-robustness quantification protocol*
  (prediction spread under parameter uncertainty), not a finding on a real
  metabolic model.
- A real version needs: a genuine GEM / whole-cell model + a global
  sensitivity analysis (e.g. Sobol) + a mechanistic readout.

## Do not
- Do not present the CV spread as a real model's robustness result.
- Do not label this complete.
