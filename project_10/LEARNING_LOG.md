# Learning Log - Project 10: Cancer Cell-State Landscape and Transition Regulators

**Data note (stated plainly):** This is the portfolio project that ran
on **real data** - Broad CCLE (Cancer Cell Line Encyclopedia), the
public no-auth release at data.broadinstitute.org/ccle: 1,019 cell
lines of rSEM gene expression (log2(TPM+1)) and 214 RPPA protein
assays across 899 lines (890 in the expression/RPPA intersection). The
state-landscape and regulator-distinguishing-states results in
`report/p10_report.md` are genuine computed results on that data. The
longitudinal-transition part is *not*: CCLE is a cross-section (one
measurement per cell line), so no matched baseline/treated pair
exists, and the transition machinery in `src/state_transitions.py` was
kept on synthetic unit tests only. The audit's DTP-specific regulator
SOX10 has no CCLE RPPA assay, so that proxy was skipped, not faked.

## 1. Cell-State Landscapes: Clustering Expression Profiles into States

### Biological motivation
Cancer cells are not a population of one. They occupy distinct
transcriptional **states** (proliferating, quiescent, epithelial,
mesenchymal, drug-tolerant persister) that determine how they respond
to therapy. A "landscape" is the picture of where a set of lines or
cells sits in expression space, and which states are present.

### Mathematical intuition
The landscape step is clustering: standardize the expression matrix
(z-score per gene), then fit KMeans with k states. Two properties make
the result *interpretable* rather than just partitioned:
- **Variance-based gene selection**: run clustering on the top ~5000
  genes by variance, because low-variance genes are mostly noise and
  do not separate states.
- **Separation quality**: project the data onto the top principal
  components and check that the k states occupy distinct regions
  (the report shows PC1 = 15.7%, PC2 = 11.1% of variance with state 3
  isolated on the left - the "well-separated" check). The choice of k
  itself is the open step; the report flags silhouette / gap-statistic
  cross-validation as not yet done.

### Marker genes
A state's signature is the set of genes whose per-state means spread
widely relative to their overall variability:
    marker_score(g) = (max_s mean_s(g) - min_s mean_s(g)) / std(g)
This range-over-std ratio is a robust "which genes distinguish the
states" score (a one-way ANOVA per gene would be the parametric
analog).

## 2. Transition Matrices: The (Not-Yet-Run-on-Real-Data) Machinery

### Definition
Given paired baseline and treated expression, a **transition matrix**
T[i, j] = P(state j | drug, started in state i) describes how
treatment reshuffles the population between states. Construction in
`state_transitions.py`: fit KMeans on the *baseline* condition (states
live there), assign *treated* cells to the nearest baseline state
centre, count the (i, j) pairs, and row-normalize:
    T[i, j] = count(i -> j) / sum_j count(i -> j)

### Aggregate readouts
- **Dominant transitions**: per starting state, the argmax j of row i -
  "from state i, treatment most often lands in j".
- **Drug effect strength**: mean over cells of |T[i, j] - 1/S|, the
  mean deviation from the uniform transition - how much treatment
  reshuffled the population at all.

### Why this is only synthetic here
The estimator needs a *pair* of measurements from the same system.
CCLE gives one snapshot per line, so the matrix is computed on
unit-test synthetic data; a real run needs a matched
baseline/treated atlas (DepMap drug-response scRNA-seq or a paired
longitudinal set). The documented SOX10 high-vs-low split was a
*proxy* that also had to be skipped because no RPPA assay for SOX10
exists.

## 3. Regulator Scoring: Distinguishing States with Protein Measurements

### The question
Which molecular regulators *distinguish* the states? The project uses
the CCLE RPPA protein assays (the measured protein layer, not just
mRNA), curated into a ~50-assay panel over six pathway families
(receptor TKs, PI3K/AKT/mTOR, apoptosis, proliferation, EMT/invasion,
DNA-repair/stress; plus Hippo/YAP).

### How the score is built
For each regulator r:
- **State spread**: max_s mean_s(r) - min_s mean_s(r) - how much the
  regulator's protein level varies across states.
- **One-vs-rest Mann-Whitney U test**, run per state s against all
  other states, taking the minimum p. Mann-Whitney (Wilcoxon rank-sum)
  is the right test here: it is a *rank* test, so it does not assume
  the regulator's distribution is normal or equal-variance across
  states - important for protein-quantified, skewed data. A very small
  min p with a large state spread means the regulator reliably
  separates one state from all others.

### Interpretation discipline
The report's top separators (E-Cadherin, YAP, EGFR, PAI-1, Bcl-2,
Fibronectin - the canonical EMT, RTK, and apoptosis axes) are an
**internal-consistency check**: the landscape recovers known biology,
so the states are not an artifact. It is explicitly *not* a claim of a
new regulatory circuit.

## 4. How We Evaluate This Work

### Success criteria
1. A well-separated state landscape on real CCLE data (done; PCA
   figure + state means).
2. Regulator state scores that recover coherent, known pathway
   structure (done; the EMT/RTK/apoptosis result).
3. The remaining steps listed in the report: a real matched
   baseline/treated pair to run the transition matrix, bootstrap
   uncertainty on the separation rankings, and a k choice validated by
   silhouette / gap statistic.

### Discussion questions
1. Is 5 states the right k - what does the gap statistic say, and does
   the regulator readout change with k?
2. Does a regulator that *distinguishes* states (this project's
   one-vs-rest test) also *drive* transitions (the causal question)?
   What would upgrade a correlational marker to a candidate driver?
3. If the landscape were built on single-cell data instead of bulk
   cell lines, which steps change (clustering scale, dropout, state
   assignment noise)?

## 5. Execution log - matched CCLE cross-section pair (2026-07-16)

- User-supplied CCLE drug files (`data/`, gitignored): NP24.2009
  dose-response CSV, GNF 2009 IC50 xls (needs xlrd; ">20" strings are
  censored - treated as upper bounds, secondary concordance only),
  plus the DepMap omics batch used for the landscape itself.
- The pairing is a matched CROSS-SECTION on the same CCLE catalog:
  the 5-state landscape (TOP_GENES=5000, K=5, seed=42, 890 common
  lines) joined to NP24 on the cell-line NAME prefix. Two traps:
  expression column names look like `22RV1_PROSTATE` -> the usable
  key is the prefix `22RV1`, and NP24 stores `22Rv1` (different
  case) - so both sides must be normalized before the join. IC50 is
  capped at 1e-6 uM before log10 to keep censored rows finite.
- Result: 10,605 rows / 458 lines joined. State sizes
  {0:3889, 1:791, 2:3835, 3:1518, 4:572}. Most state-discriminating
  compounds are MEK inhibitors: PD-0325901 median log10 IC50 spread
  1.798 across states (state 4 more sensitive than state 0, n=458),
  AZD6244 1.030, Topotecan 0.958, 17-AAG 0.818, Irinotecan 0.776.
  **These all-rows medians are SUPERSEDED (2026-12-09):** ~55% of the
  IC50 rows sit at the per-row dose ceiling (right-censored), so they are
  ceiling-dominated. The censor-aware medians and the primary figure are
  in §6 below; the all-rows figure now lives only at
  `results/matched_response/archived/fig_drug_state_ALLROWS_SUPERSEDED.png`.
- Regulator cross-tab vs the PD-0325901 state contrast for the top-5
  landscape regulators: n=5, E-Cadherin rho=-0.71 p=0.18. Flagged
  explicitly as an underpowered ASSOCIATION on 5 state means - not
  causal, and not a longitudinal pre/post-transition (CCLE is a
  cross-section; that limit is stated in the summary JSON's
  honest_scope field, not claimed away).
- Test suite: 10/10 green.

## 6. Execution log - censor-aware matched-response analysis (2026-12-09, audit-driven)

- `scripts/run_matched_response_censored.py` -> `results/matched_response/response_state_censored.json`.
  The key trap from §5 (IC50 capped at 1e-6 so censored rows stay
  finite in log10) turned out to matter a lot more than the 2026-07-16
  read: **5,842 of 10,605 rows (0.551) equal the row's own dose ceiling**
  (last element of `Doses (uM)`; most rows top out at 8.0 µM), so they
  are RIGHT-CENSORED lower bounds, not measured IC50s. The §5 all-rows
  medians (incl. the PD-0325901 spread 1.798) are therefore ceiling-
  dominated and are superseded.
- Censor-aware contrasts: Mann-Whitney one-vs-rest on **uncensored**
  log10 IC50 only, per compound x state; 120 contrasts, 14 skipped
  (too few uncensored values - listed in the JSON), Benjamini-Hochberg
  FDR over the 106 valid -> **46/106 FDR-significant**; rank-biserial r
  as the effect size. PD-0325901 uncensored state medians S0 -0.33, S1
  +0.09, S2 -0.62, S3 -1.13, S4 -1.32; censor-corrected spread 1.41
  (S4 vs S1) vs the ceiling-dominated 1.80 all-rows spread. Join
  validated: 458/504 lines matched, 46 unmatched, 0 duplicate
  compound x line x dose rows. Framing unchanged: matched cross-section,
  NOT a longitudinal transition.
- **Figure superseded on purpose (2026-12-09 QC pass).** The primary
  `results/matched_response/fig_drug_state.png` is now written by
  `run_matched_response_censored.py`: same 26-compound x 5-state
  heatmap, cells = UNCENSORED medians, FDR-significant cells boxed. The
  original all-rows figure is retained only at
  `archived/fig_drug_state_ALLROWS_SUPERSEDED.png`; re-running
  `run_matched_response.py` refreshes that archived copy and no longer
  writes the primary figure.
- Marker-gene symbol mapping left honestly open with a precise data
  requirement (versioned pinned Ensembl/GENCODE ENSG->symbol table; see
  p10_report.md "Not yet done").
- Test suite: 10/10 green (P10 suite unchanged; the censored runner's
  outputs are exercised by the whole-repo test log).
