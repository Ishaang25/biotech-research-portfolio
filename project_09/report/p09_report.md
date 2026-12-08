# Project 09 — Tumour Immune Exclusion (supporting)

**Scope:** supporting project. Metric + small predictor, all on **synthetic**
compartment data. Not a clinical or spatial-omics result.

## What was built
`src/core.py`:
- `CompartmentProfile` — three compartments (interstitium = tumour, stroma,
  normal) keyed by immune-cell marker.
- `immune_exclusion_fraction` — `1 − interstitium/total` over the three
  compartments; 0 = fully infiltrated, 1 = fully excluded, sentinel 0 when the
  total marker count is 0.
- `train_exclusion_predictor` — a small `LinearRegression` of exclusion on a
  few covariates (`fibroblast_density`, `stroma_area_fraction`,
  `normal_tissue_cd8`); returns the model + training R².
- `make_synthetic_dataset` — a synthetic set with a *planted* positive
  relationship: fibroblast density drives interstitium CD8 down and stroma CD8
  up, so exclusion rises with fibroblasts.

## Synthetic result
The linear predictor **recovers the planted relationship**: R² ≈ 0.975 and a
clearly positive fibroblast coefficient (≈ 0.64) on the seeded synthetic set;
the unrelated covariates (stroma fraction, normal-tissue CD8) do not steal the
signal. **6 tests pass** (endpoint checks: fully-infiltrated=0,
fully-excluded=1, intermediate=0.75, zero-total sentinel, planted-relationship
recovery, prediction shape).

## One limitation
The exclusion metric treats the three compartments as a fixed partition and
uses raw counts/densities; real spatial data needs the compartment
*boundaries* called correctly and a marker panel that actually distinguishes
anti-tumour from non-specific T cells. The "fibroblast density" driver is
planted, so the R² is a test of the predictor, not a biological claim.

## What a real-data version needs
A spatial-omics or compartment-resolved atlas (e.g. CODEX / IMC / scRNA-seq
+ stromal markers) where interstitium vs stroma vs normal can be delineated
per tissue, plus ground-truth tumour-infiltrating-vs-excluded annotation, to
validate both the metric and any predictor.

## Reproduce
```
cd project_09 && python -m pytest tests/ -q
```
