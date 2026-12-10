# Project 09 — Tumour Immune-Exclusion Fraction (Supporting, 82/100)

**Domain**: tumor immunology · **Tier**: supporting — synthetic-validated,
passing tests; **not** a spatial-omics result.

## What was built
`src/core.py`:
- `immune_exclusion_fraction` — `1 − interstitium/total` over three
  compartments (interstitium / stroma / normal); 0 = fully infiltrated,
  1 = fully excluded, sentinel 0 when total marker count is 0.
- `train_exclusion_predictor` — a small `LinearRegression` of exclusion on
  a few covariates; returns the model + training R².
- `make_synthetic_dataset` — a set with a *planted* positive fibroblast
  relationship.

## Synthetic result
The predictor **recovers the planted relationship**: R² ≈ 0.975 and a clear
positive fibroblast coefficient (≈ 0.64); unrelated covariates do not steal
the signal. **6 tests pass.** The driver is planted, so the R² is a test of
the predictor, not a biological claim.

## Honest status
- **Synthetic compartment data only.** Real spatial data needs the
  compartment *boundaries* called correctly and a marker panel that
  distinguishes anti-tumour from non-specific T cells.

## Reproduce
```bash
cd project_09 && pip install -r requirements.txt
python -m pytest tests/ -q        # 6 tests
```

## Read first
`report/p09_report.md`, `novelty_audit.md`, `scoring.md`.
