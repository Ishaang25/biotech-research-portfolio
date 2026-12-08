# MASTER_PLAN.md — Computational Biology Research Portfolio

## Phase A: COMPLETE (20/20 audited and scored)

See NOVELTY_OVERVIEW.md for full ranking and rationale.

### Selected Flagships (4)
1. P13 — pLM Failure Analysis (91/100)
2. P15 — pMHC HLA Generalisation (89/100)
3. P10 — Cancer Cell-State Transitions (85/100)
4. P08 — ecDNA Oncogene Amplification (83/100)

### Supporting (6): P04, P05, P12, P09, P11, P14
### Exploratory (10): P01, P02, P03, P06, P07, P16, P17, P18, P19, P20

## Phase B Progress

### P13 — pLM Failure Analysis
- [x] Literature audit + scoring
- [x] Core module (tm_score, contact_precision, OOD splits, ExperimentLogger)
- [x] Unit tests (core 6/6 + failure-analysis 6/6 passing, 12 total)
- [x] Data pipeline: UniProt REST verified, 5 families x 25 seqs fetched
- [x] ESM-2 pilot: embeddings computed on CPU (1280-d mean-pooled), real artifacts in results/pilot_esm2/
- [x] OOD-split + failure-taxonomy + failure-predictability module (src/failure_analysis.py, tested)
- [x] Pilot figures from real embeddings (results/figures/fig1-3.png)
- [x] Pilot report (report/pilot_report.md) — incl. honest negative result (k-mer OOD proxy degenerate)
- [ ] MMseqs2-based OOD splits at production identity cutoffs
- [ ] Function-prediction task (EC classification) + simple baseline
- [ ] Apply failure taxonomy to real pLM mis-predictions
- [ ] Failure-predictability AUROC on real task errors
- [ ] Bootstrap uncertainty on geometry ratios; final report

### P15 — pMHC HLA Generalisation
- [x] Literature audit + scoring
- [x] Core module (metrics, allele_family, IEDB curation)
- [x] IEDB download script (blocked 403 -> NetMHCpan fallback documented)
- [x] Leave-one-allele-family-out benchmark (harness + synthetic tests PASS; single-class folds handled)
- [x] Population bias analysis (Spearman vs population frequency; tested)
- [ ] NetMHCpan/MHCflurry real-tool integration (wrap as .fit/.predict_proba)
- [ ] Figures + report

### P10 — Cancer Cell-State Transitions
- [x] Literature audit + scoring
- [x] Real data: CCLE (Broad, no-auth) — 1019 expr + 899 RPPA on disk
- [x] State landscape (5 states) + 50-regulator distinguishing-states (real-data finding)
- [x] SOX10 proxy honestly SKIPPED (no CCLE RPPA assay)
- [x] Figures + report (report/p10_report.md)
- [ ] Matched drug-response pair (DepMap/scRNA-seq) to run transition machinery on real data
- [ ] Bootstrap uncertainty + 5-state validation (silhouette/gap)

### P08 — ecDNA Oncogene Amplification
- [x] Literature audit + scoring
- [x] Feature module (ecdna_features.py, synthetic-tested)
- [x] Pipeline (ecdna_pipeline.py): GDC loader (logged) + synthetic baseline AUROC 0.993
- [x] Data-access finding documented: GDC filtered API 400/500 + controlled access; cBioPortal CNV 404 -> no reachable real TCGA CN + FISH labels; NOT faked
- [x] Figures (results/cc08_figs/) + report (report/p08_report.md)
- [ ] Real TCGA .seg pull once GDC/open mirror reachable; FISH-validated labels (manual curation)

## Resource Budget
- Python 3.14, PyTorch 2.13 (CPU), fair-esm installed
- No cloud compute without approval
- Datasets stored outside Git
