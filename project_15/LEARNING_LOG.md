# Learning Log - Project 15: pMHC Binding Generalisation to Unseen HLA Alleles

## 1. Peptide-MHC binding and why unseen alleles matter

### Biological motivation
T cells see their own peptides presented on MHC (HLA) molecules. Neoantigen
therapy and vaccine design depend on predicting which peptides a patient's
specific HLA allele will bind. HLA is the most polymorphic gene in humans:
thousands of alleles, and IEDB binding measurements are heavily skewed to a
few well-studied alleles (HLA-A*02:01 is dramatically overrepresented). The
clinical gap is the **rare allele** - a patient whose allele has fewer than
ten measured binders, or none at all in the training data. Pan-allele
predictors (NetMHCpan, MHCflurry) handle this with pseudo-sequence encoding
or nearest-supertype fallback, but how well they truly generalise to unseen
alleles is the open question this project targets.

### Mathematical intuition
A pMHC predictor maps (peptide sequence, allele) -> binding affinity
(IC50 in nM; lower binds tighter). Binder = IC50 below a threshold
(commonly 500 nM). Generalisation to an unseen allele means the model must
transfer its learned peptide-grammar knowledge to an allele whose binding
motif it has never directly observed.

## 2. Leave-one-allele-family-out (LOAFO) benchmarking

### Why it matters
Most "leave-one-allele-out" benchmarks hold out alleles closely related to
training alleles, so performance measures interpolation, not true OOD
transfer. LOAFO holds out an **entire family** (class level: all HLA-A,
HLA-B, or HLA-C; allele level: all A*02) so the test set contains alleles
the model genuinely has not seen.

### How we build it
For each family f with at least `min_family_size` measurements:
1. Train the predictor on everything except family f.
2. Test on family f; record per-family metrics.
3. Pool all held-out families for a headline number.

Anti-leakage measures (beyond the family split):
- **Peptide-allele dedup**: a peptide measured on two alleles of the same
  family must not appear in both train and test.
- **Time-based split**: measurements before the configured cutoff are
  train-only, mimicking prospective use.
- **Fold isolation**: a single-class train set or a failed fold is recorded
  as NaN, never crashes the benchmark.

### Data status (stated plainly)
This project currently runs on **synthetic IEDB-like data** with a
logistic-regression stand-in predictor. The real-data path - IEDB
download plus NetMHCpan/MHCflurry wrappers exposing `.fit/.predict_proba` -
is designed in `src/benchmark.py` but not yet executed: IEDB's programmatic
download returned HTTP 403 in this environment, so no real predictor or
real population-frequency table has been run. The passing tests validate
the *protocol and its robustness*, not pMHC science.

## 3. The metrics: AUROC, AUPRC, Spearman

### Definitions
- **AUROC** (area under the ROC curve): probability that a random binder
  is ranked above a random non-binder. Measures rank quality for
  binder/non-binder classification.
- **AUPRC** (area under the precision-recall curve): same ranking idea but
  weighted toward the high-precision region. Matters here because binders
  are the *minority* class - a trivial all-non-binder classifier gets
  decent AUROC but near-zero AUPRC.
- **Spearman rho**: rank correlation between predicted scores and
  experimental IC50. The binder label throws away affinity magnitude;
  Spearman tests whether the model's ranking tracks true binding strength.

Reporting all three covers three different claims: classification skill,
classification skill under class imbalance, and affinity ranking.

## 4. Population bias analysis

### Idea
Equity gap: families common in under-represented populations (African, East
Asian, Indigenous cohorts) are exactly the rare families with the sparsest
training data. `population_bias_analysis` joins per-family AUROC to a
family-frequency table (1000 Genomes HLA or similar, not yet wired up) and
computes the Spearman correlation between family popularity and
performance. A strong negative correlation is the signature of
training-data bias - reported as an association, not a causal claim.

## 5. How we evaluate this work

### Success criteria
1. LOAFO protocol runs over class- and allele-level folds without leakage.
2. Per-fold failures (single-class, predictor exceptions) degrade to NaN,
   not pipeline crashes.
3. Real-data execution: NetMHCpan and MHCflurry wrapped, benchmark on IEDB
   or precomputed pMHC data, population-frequency table attached.

### Discussion questions
1. Does a pseudo-sequence (nearest-allele) model or an attention-based
   model generalise better to a truly unseen family, and which family sizes
   flip the answer?
2. At what training-set size per allele does OOD performance become
   unreliable (the audit's <5 / <10 example threshold)?
3. If family AUROC correlates with population frequency, is that evidence
   for data collection, or for algorithmic reweighting?

## 6. Execution log - real-data LOAFO + population bias (2026-07-16)

- NetMHCpan-4.0 training data (`data/NetMHCpan_train/c00X_ba`/`_el`),
  user-supplied: `PEPTIDE  value  ALLELE` TAB. Two traps: (a) the
  `_el` value column is the observed eluted ligand - a binary 0/1 that
  is a usable binder label; the `_ba` value is a continuous 0-0.87
  unlabelled score and is NOT a binder scale - mixing the two up
  would silently corrupt every label. (b) allele spellings are
  `HLA-A02:01` (no asterisk), which breaks the IEDB-style
  `HLA-[A-Z]\*NN` regex, and the file also carries ~9.19M/12.87M
  non-HLA rows (Mamu, H-2, BoLA, ...) that a human-only MHCflurry
  model must exclude.
- LOAFO was run with MHCflurry 2.5.37's pre-trained pan Class-I model
  as the out-of-sample cross-predictor - explicitly NOT refit per
  fold. IC50 -> P(binder) via a logistic at 500 nM, temperature 0.5,
  grouped by specific allele. Result: 45/52 families (>=100 rows),
  pooled AUROC 0.9871 over 71,510 HLA eluted-ligand rows. The rare
  set (<50 examples) was empty by construction - documented, not
  papered over.
- Population bias closed on the AF-database HLA-A/B/C frequency CSVs
  (family freq = mean over 5 populations of summed sub-allele freqs):
  Spearman family freq vs per-family LOAFO AUROC rho = -0.21,
  p = 0.16 (n.s., n=45). Honest negative result - the "rarer family
  generalises worse" hypothesis is not supported by this data at this
  sample size; EAS (-0.26, p=0.086) and SAS (-0.26, p=0.087) are the
  most negative per-population signals.
- NetMHCpan's own REST endpoint remains intentionally not executed
  (TLS-blocked) - one test skipped by design.
- Test suite: 20 passed, 1 skipped.
