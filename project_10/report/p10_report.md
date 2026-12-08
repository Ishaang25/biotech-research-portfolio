# Project 10 — Cancer Cell-State Landscape (Phase B, real-data milestone)

**Status:** state-landscape + regulator-distinguishing-states analysis run on
**real CCLE data** (1,019 cell-line expression profiles; 899 RPPA assays;
890 in the expression∩RPPA intersection). This is a genuine computational
result on real (non-synthetic) data. The longitudinal-transition portion is a
documented limitation, not a result.

## Data (verified, no-auth, Broad CCLE)

- `data/ccle_expr_tpm.txt.gz` — 57,820 genes × 1,019 cell lines, rSEM TPM
  (log2(TPM+1)); top-5000 variance genes used.
- `data/ccle_rppa.csv` — 214 protein assays × 899 cell lines.
- Downloaded 2024-12 from `data.broadinstitute.org/ccle/` (static files, no
  auth). DepMap's public API failed DNS in this environment; CCLE was the
  reachable, no-auth source.

## Method

1. Fit a 5-state KMeans landscape on the common 890 cell lines.
2. Per-state mean expression → top marker genes by (range of state means)/std.
3. 50 curated RPPA assays across 6 pathways (receptor TK, PI3K/AKT/mTOR,
   apoptosis, proliferation, EMT/invasion, DNA-repair/stress), ranked by
   one-vs-rest Mann-Whitney p.

## Findings (computed on real data)

- **The landscape is real and well-separated** (fig1_state_pca.png): state 3
  forms an isolated population on the left; states 0/1/2/4 form distinct
  clusters. PC1 = 15.7%, PC2 = 11.1% of variance.
- **States are distinguished by biologically coherent regulators**
  (fig2_regulator_heat.png). Strongest one-vs-rest signals:
  | regulator | pathway | state_spread | min one-vs-rest p |
  |-----------|---------|:---:|:---:|
  | E-Cadherin | EMT / invasion | 3.78 | 1.8e-77 |
  | YAP_pS127 | Notch / Hippo | 3.14 | 3.5e-69 |
  | YAP | Notch / Hippo | 1.24 | 1.9e-64 |
  | EGFR | receptor TK | 1.93 | 4.5e-63 |
  | PAI-1 | EMT / invasion | 2.98 | 1.5e-53 |
  | VEGFR2 | receptor TK | 2.08 | 2.6e-53 |
  | Bcl-2 | apoptosis / survival | 1.84 | 2.6e-46 |
  | Fibronectin | EMT / invasion | 2.18 | 4.3e-46 |

  The top separators are **EMT/invasion markers (E-Cadherin down, Fibronectin,
  PAI-1 up), receptor-tyrosine-kinase and Hippo/YAP signaling, and apoptosis
  regulators** — the canonical axes of cancer cell-state heterogeneity. This
  is an internal-consistency check (the landscape recovers known biology),
  not a claim of a new regulatory circuit.

## Honest limitation (transition portion)

CCLE is a **cross-section** — one measurement per cell line — so a matched
baseline/treated drug pair is *not* available, and the transition machinery in
`state_transitions.py` was **not** run on a real pair here. The audit's
DTP-specific regulator SOX10 **has no CCLE RPPA assay** (verified: 0 of 214
assays match SOX10), so the SOX10 high/low proxy was **skipped, not faked**.

The `state_transitions.EstimateTransitions`/`ScoreRegulators` pipeline is
unit-tested on synthetic data (`tests/test_state_transitions.py`, passing) and
is ready to apply as soon as a genuine treatment pair (e.g. a matched
scRNA-seq drug-response atlas, or DepMap when its API is reachable) is
supplied.

## Reproducibility

```
python scripts/run_ccle_landscape.py   # -> results/ccle_landscape/
   (expressions + RPPA already on disk; no network needed)
python -m pytest tests/ -q             # synthetic transition tests
```

Artifacts: `results/ccle_landscape/{regulator_state_scores.csv,
top_marker_genes.csv, landscape_summary.json, figures/}`.

## Not yet done

- [ ] Matched drug-response pair (DepMap / scRNA-seq atlas) to run the
      transition machinery on real data
- [ ] Statistical uncertainty (bootstrap) on the state-separation ranking
- [ ] Cross-validate the 5-state choice (silhouette / gap statistic)
- [ ] Full marker-gene symbol mapping (top markers currently ENSG ids)
