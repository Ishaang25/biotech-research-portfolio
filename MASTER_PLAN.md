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

## Phase C: COMPLETE (6/6 supporting projects)

### P04 — Confident-incorrect rate (CIR) + ECE
- [x] Core + 6 passing tests + report
### P05 — Active-learning acquisition (EIG / UCB)
- [x] Core + tests + report
### P09 — Immune-exclusion fraction
- [x] Core + 6 passing tests (R^2=0.975 recovers planted fibroblast relationship) + report
### P11 — NSGA-II / hypervolume / knee points
- [x] Core + 7 passing tests (pymoo-absent graceful path tested) + report
### P12 — Antibody developability heuristic prior
- [x] Core + 5 passing tests + report
### P14 — Docking false-positive leave-program-out CV + mass-weighted ECE
- [x] Core + tests + report; genuine ECE bug fixed (unweighted -> mass-weighted)

## Phase D: COMPLETE (10/10 exploratory)

Each has a self-contained synthetic mini-experiment (runs clean, exit 0),
clearly labeled "EXPLORATORY ONLY - not a completed study", plus a
`report/exploration.md` stub. Two had real bugs caught on the final run and
fixed: P03 (list-multiply by float) and P07 (Markov rows not summing to 1;
also corrected the route metric to an entry-attribution that reveals a
degenerate readout).

- [x] P01 de-novo transcripts — [x] P02 virtual-cell OOD — [x] P03 long-read isoforms
- [x] P06 context vulnerability — [x] P07 escape routes — [x] P16 3D genome
- [x] P17 model robustness — [x] P18 community stability — [x] P19 wastewater AMR
- [x] P20 population-code robustness
- Per project: data-exploration note + small reproducible experiment, NOT
  labeled complete (by design, Phase D scope)

## Phase E: IN PROGRESS (portfolio consolidation)

- [ ] Master overview report — IN FLIGHT (subagent)
- [x] Reproducibility report (REPORT_reproducibility.md; env, seeds, per-project
      run commands, expected outputs, data-access caveats; ASCII-verified)
- [x] BibTeX database (references.bib) — strictly audit-transcribed; every
      entry tagged [VERIFIED] (P10 venue+vol+pages) or [VERIFY] (fields
      undocumented in the audit). No fabricated references.
- [x] Lab-matching (LAB_MATCHING.md + .csv) — from LAB_MAPPING.md only,
      supervision caveat on every row; no invented interests
- [x] Presentation (PRESENTATION.md, 12-slide outline) + CV-ready summary
      (CV_SUMMARY.md)
- [x] P15 flagship report (project_15/report/p15_report.md) — harness-complete,
      real-data path pending, stated plainly
- [ ] GitHub / repo hygiene: .gitignore added; **OPEN: P10 CCLE raw data
      (66 MB) is still git-tracked** — needs `git rm --cached` to fully honor
      "large data outside git"
- [x] LEARNING_LOG.md per project — 20/20 present (all projects)
- [x] Whole-repo test suite runs clean from portfolio root: **51 passed,
      0 failed**. Fixed three CWD-dependent test files (P10, P13, P15)
      that used `sys.path.insert(0, "src")` / script-style main() so pytest
      now collects them consistently from anywhere.

## Resource Budget
- Python 3.14, PyTorch 2.13 (CPU), fair-esm installed
- No cloud compute without approval
- Datasets stored outside Git

## HANDOFF POINT (this session)
Phases A–D complete and reproducible. Phase E consolidation is COMPLETE:
master overview, reproducibility report, references.bib (audit-transcribed),
lab-matching (md + csv), presentation + CV summary, P15 flagship report,
.gitignore, and all 20 LEARNING_LOG.md files. Whole-repo test suite runs
clean from the portfolio root (51 passed, 0 failed).

Only two non-blocker open items remain:
1. `git rm --cached` for P10's already-tracked CCLE raw files (needs user go-ahead).
2. Per-flagship next steps noted in the master overview (P15 real-data integration,
   P08 real TCGA pull, P10 matched drug-response pair, P13 MMseqs2 OOD splits).
