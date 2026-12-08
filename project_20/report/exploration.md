# P20 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
How much *biological variability* (observation noise, missing units, mild
per-unit gain/offset drift) can a decoder of a neural population code
withstand before decoding degrades, and does a more *redundant* code (more,
broader active units per signal) degrade more gracefully?

## What exists
- `scripts/exp20_population_coding.py` — a linear population code: a stimulus
  s in [0,1] is encoded by M Gaussian-tuned units. A ridge regression decodes
  s from the population response. Variability is injected in four regimes
  (clean / additive noise / 20% dropout / mild gain+offset) and decoding R^2
  is measured for a compact (few, sharp) code vs a redundant (many, broad)
  code. R^2 is floored at 0 for reporting.

## Honest status
- **Synthetic linear neural population only.** No recorded
  electrophysiology, no real population-code dataset.
- Demonstrates the *redundancy -> robustness protocol* (code robustness
  scales with redundancy), not a finding on a real neural population.
- A real version needs: a genuine population recording set (e.g. retinal /
  cortical) + a decoder + a controlled-variability study with real units.

## Do not
- Do not present the R^2 values as a real recording's result.
- Do not label this complete.
