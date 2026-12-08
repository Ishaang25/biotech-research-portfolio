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
