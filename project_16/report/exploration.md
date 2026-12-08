# P16 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Does a chromatin contact map (Hi-C) carry structural features — TAD strength,
compartment A/B, insulator position — that correlate with local sequence
features, and can a simple model predict one from the other?

## What exists
- `scripts/exp16_3d_genome.py` — a synthetic contact-matrix mini-experiment.
  Two structural features are planted (an insulator at a boundary, an A/B
  compartment). Measures (a) whether the contact map's block structure
  recovers the planted insulator position, and (b) whether a linear readout
  of the matrix predicts the compartment label along the diagonal.

## Honest status
- **Synthetic contact map only.** No real Hi-C, no real folding model.
- Demonstrates the *block/compartment readout protocol* (predict folding /
  expression features from local sequence-planted features), not a finding on
  a real genome.
- A real version needs: genuine Hi-C (or 4C/Micro-C) contact maps + a
  sequence-to-map / folding predictor + a held-out validation across
  chromosomes.

## Do not
- Do not present the insulator/compartment recovery as a real Hi-C result.
- Do not label this complete.
