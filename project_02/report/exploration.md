# P02 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
How does a virtual-cell model's prediction degrade out-of-distribution (OOD),
e.g. for a perturbation or cell type it was not trained on, compared to
in-distribution?

## What exists
- `scripts/exp02_virtualcell_ood.py` — a synthetic experiment that trains a
  simple model on an in-distribution cell-state manifold and measures the gap
  between in-distribution and OOD predictive performance / error.

## Honest status
- **Synthetic manifold only.** No VirtualCell, no real single-cell data.
- Demonstrates the *OOD-evaluation protocol* for mechanistic/virtual-cell
  models, not a finding on a real model.
- A real version needs: a genuine single-cell dataset + a trained virtual-cell
  model + a held-out OOD cell type or perturbation, with OOD diagnostics
  (feature/predictive shift, k-NN to training manifold).

## Do not
- Do not present the in-vs-OOD gap as a real model's behaviour.
- Do not label this complete.
