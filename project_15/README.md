# Project 15: Peptide-MHC Binding Generalisation to Unseen HLA Alleles

**Domain**: Computational immunology / immunotherapy
**Status**: Research audit complete — **FLAGSHIP (89/100)**

## Research Question
How reliably do pMHC binding predictors generalise to truly unseen HLA alleles, and what explains performance differences across populations?

## Results (real data, user-supplied NetMHCpan-4.0 eluted-ligand set)
1. **Cross-family evaluation of a pre-trained model**: MHCflurry 2.5.37
   (pre-trained pan Class-I, *not* refit; its upstream weights likely saw
   most of the held-out families) cross-predicts on held-out HLA-A/B/C
   families → **pooled AUROC 0.9871**. Labeled accordingly: out-of-sample
   cross-prediction on an independent dataset, **not** strict
   leave-one-family-out generalisation.
2. **Leakage-controlled from-scratch LOAFO**: per-fold L2 logistic
   regression trained only on non-held families (no upstream pMHC weights)
   → **pooled AUROC 0.8819 [0.8791, 0.8847]**, per-fold bootstrap CIs,
   per-family prevalence reported. The 0.987→0.882 gap quantifies the
   pre-trained model's family exposure.
3. **Population bias (kept negative)**: Spearman(family HLA frequency,
   per-family AUROC) = −0.21, p = 0.16, n = 45 — an association, not a
   causal claim.
4. **Strict peptide-dedup ablation (executed 2026-12-09)**: dropping
   training rows whose peptide sequence also appears in the held family
   → pooled AUROC **0.8754 [0.8724, 0.8783]** vs 0.8819 default
   (cross-family peptide overlap costs ≈0.007; conclusion unchanged).
   Time split documented as infeasible from this metadata (no date
   column; not simulated); <10-example rare-allele regime closed as a
   dataset limitation. The leakage-controlled result is a **family-
   disjoint logistic baseline, not equivalent to a modern pan-allele
   model** (a generalisation floor, not a SOTA claim).

## Key Papers
- NetMHCpan (2024 updates), MHCflurry, TransformerMHC, BigMHC (2024)
- Boehm et al. (bioRxiv 2024) — pLM failures

## Datasets
- IEDB (>1M measurements; 403-blocked here — documented stand-in: the
  user-supplied NetMHCpan-4.0 eluted-ligand set, on disk)
- NetMHCpan-4.0 eluted-ligand training set (user-supplied, ~88 MB,
  gitignored at `data/NetMHCpan_train/`)
- IGMM AF-database HLA-A/B/C population-frequency CSVs (user-supplied,
  `data/hla_frequencies/`; the source actually used for the population-
  bias check, not 1000 Genomes)

## Tools
- NetMHCpan, MHCflurry 2.5.37, scikit-learn

## Lab Alignment
- Bax (WEHI/Melbourne), Harari (WashU St. Louis), Schneck (Johns Hopkins)

## Reproduce
See `report/p15_report.md` §8. Key: `python scripts/run_loafo_real.py`
(pre-trained model), `python scripts/run_loafo_fromscratch.py`
(leakage-controlled, from scratch), `python scripts/run_loafo_fromscratch.py
--strict-peptide-dedup --out fromscratch_strict_dedup_summary.json`
(strict-dedup ablation), `python scripts/run_population_bias.py`.
