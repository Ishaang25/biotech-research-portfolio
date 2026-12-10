# Project 10 — Cancer Cell-State Landscape + Matched Drug-Response (Flagship, 85/100)

**Domain**: cancer cell-state heterogeneity · **Tier**: flagship
**Data**: real Broad CCLE (1,019 expression + 899 RPPA, 890 common; no-auth,
gitignored) + user-supplied CCLE NP24.2009 drug-response + GNF 2009
(concordance) + DepMap 26Q3 omics (alternative source).

## What was executed
- **5-state KMeans landscape** (seed=42) on 890 CCLE cell lines; states
  distinguished by regulators recovering known EMT/Hippo/apoptosis axes
  (E-Cadherin min one-vs-rest p ≈ 2e-77) — an *internal-consistency check*,
  not a new circuit claim.
- **Matched cross-sectional drug-response join** (NP24.2009 on the cell-line
  prefix): 458/504 lines, 10,605 rows, 0 duplicate rows. **Censor-aware
  analysis** (right-censored when IC50 equals the row's own dose ceiling;
  5,842/10,605 rows censored): Mann-Whitney one-vs-rest on uncensored log10
  IC50 + Benjamini-Hochberg FDR + rank-biserial → 120 contrasts tested, 14
  skipped, **46/106 valid contrasts FDR-significant**. Primary figure
  `results/matched_response/fig_drug_state.png` is the **censor-aware**
  heatmap (uncensored medians; FDR-significant cells boxed); the original
  all-rows figure is retained only at
  `archived/fig_drug_state_ALLROWS_SUPERSEDED.png`.
- **State-choice validation**: silhouette argmax k=2, gap stat k=10 → the
  k=5 landscape is **biology-motivated (regulator ranking), not
  geometry-selected**; bootstrap rank-stability on the top-5 regulators.

## Honest scope (do not overclaim)
- This is a **matched cross-sectional** cell-state × sensitivity
  association — **NOT** a longitudinal treatment-state transition analysis
  (stated in every artifact). No causal/regulatory claims beyond
  cross-sectional evidence.
- SOX10 proxy honestly skipped (no CCLE RPPA assay, 0/214).
- Marker genes are ENSG-keyed; gene-symbol mapping left open (no GTF /
  gene-symbol source on disk — the precise data requirement is written in
  `report/p10_report.md`).

## Reproduce
```bash
cd project_10
python -m pytest tests/ -q                       # 10 tests
python scripts/run_ccle_landscape.py              # -> results/ccle_landscape/
python scripts/run_matched_response.py            # -> all-rows summary CSV/JSON
                                                  #   (primary figure superseded;
                                                  #   refreshes the archived copy)
python scripts/run_matched_response_censored.py   # -> censor-aware JSON + primary
                                                  #    fig_drug_state.png + FDR effect sizes
python scripts/run_state_validation.py            # -> state_validation.{json,md}
```
(needs numpy, pandas, scipy, scikit-learn, matplotlib; real-data runs need
`data/` on disk.)

## Read first
`report/p10_report.md` (full report incl. the 2026-07-16 matched pairing +
2026-12-09 censor-aware section), `novelty_audit_full.md`, `scoring.md`.
