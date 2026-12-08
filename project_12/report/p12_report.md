# Project 12 — Antibody Developability Prediction (supporting)

**Scope:** supporting project. Feature extraction + a *documented heuristic*
aggregation prior, validated on controlled inputs. No real developability
dataset is wired in yet.

## What was built
`src/developability.py`:
- `DevelopabilityFeatures` — 9-feature vector (sequence + structural).
- `sequence_features` — hydrophobic fraction, charged-residue density,
  deamidation-site density, Cys count, CDR lengths; empty-sequence safe.
- `aggregate_features` — maps 9 features → (aggregation, stability,
  solubility) risk in [0,1] via a **documented placeholder prior** (column
  standardisation then weighted sigmoid).
- `build_dataset` — per-antibody `developability_score = 1 − mean(risk)`.

## Verification result
**5 tests pass.**
- `sequence_features` reproduces exact expected values on a fixed synthetic
  sequence.
- **Monotonicity (the key sanity check):** with only hydrophobic fraction
  (and CDR-H3 length) varied 0.1 → 0.5 → 0.9, aggregation risk rises
  **0.079 → 0.5 → 0.921** and solubility-risk rises **0.137 → 0.5 → 0.863**,
  matching the documented prior.
- A more polar/charged sequence scores **higher developability** than a
  hydrophobic one (0.606 vs 0.394).

## One limitation
The aggregation/stability/solubility weights are a **heuristic placeholder**,
not fitted to experimental data (the SAbDab / ADI developability set from the
DATASET_REGISTER is not yet ingested). So the scores are a coherent,
internally-consistent ranking heuristic, **not** a validated predictability
result. The structural features (SAH, loop disorder) are 0.0 until an
AlphaFold-Multimer structure is available.

## What a real-data version needs
Fit the weight matrix to SAbDab/ADI (and optionally TANGO/SOLart baselines),
add real structure features, and report AUROC against held-out experimental
developability calls vs the TANGO/SOLart baselines.

## Reproduce
```
cd project_12 && python -m pytest tests/ -q
```
