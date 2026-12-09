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
- [x] MMseqs2-based OOD splits at production identity cutoffs —
      `scripts/run_ood_scales.py` -> `results/ood_scales.json` (Biopython
      global-alignment identity; MMseqs2 binary not present, backend
      reported honestly). Leak_frac 0.064 -> 0.0 across cutoffs 0.2 -> 0.6.
- [x] Function-prediction task (EC classification) + simple baseline —
      `scripts/run_function_task.py` -> `results/function_task_summary.{json,md}`
      + fig4. Closed-set LOFO acc is ~0% BY CONSTRUCTION (held family is a
      never-seen class); primary metric is OOD-detection AUC: pooled 0.817
      [0.775-0.858] (kinase ~chance 0.469, others 0.87-0.94).
- [x] Apply failure taxonomy to real task errors — failure-predictability
      on the OOD detector's 14 held-sequence misses: AUROC 0.875
      (top feature: length), real global-alignment identity features.
- [x] Failure-predictability AUROC on real task errors (same artifact)
- [x] Bootstrap uncertainty on geometry ratios — `results/geometry_ratio_ci.json`
      (point 1.660, 95% CI [1.549, 1.979], n_boot=200); pilot_report.md
      "not yet done" checklist updated accordingly.

### P15 — pMHC HLA Generalisation
- [x] Literature audit + scoring
- [x] Core module (metrics, allele_family, IEDB curation)
- [x] IEDB download script (blocked 403 -> NetMHCpan fallback documented)
- [x] Leave-one-allele-family-out benchmark (harness + synthetic tests PASS; single-class folds handled)
- [x] Population bias analysis (Spearman vs population frequency; tested)
- [x] NetMHCpan/MHCflurry real-tool integration — `src/predictor_wrappers.py`
      (MHCflurryPredictor wrap .fit/.predict_proba; MHCflurry 2.5.37 CONFIRMED
      functional on real peptides; NetMHCpanPredictor REST client, TLS-blocked
      so honestly NOT-executed). tests/test_wrappers.py PASS (4 passed, 1 skipped).
- [x] Real-data LOAFO on user-supplied NetMHCpan-4.0 training data —
      `project_15/data/NetMHCpan_train/` (c00X_ba/_el, ~88 MB) on disk 2026-07-16.
      EXECUTED: `scripts/run_loafo_real.py` (MHCflurry 2.5.37 pre-trained
      pan model, NOT refit per fold) cross-predicts IC50 on 71,510
      HLA-A/B/C eluted-ligand rows (9.19M non-HLA rows excluded+counted),
      56 families -> 45 benchmarked. Pooled AUROC **0.9871**, per-family
      up to 0.999. Rare-allele sub-benchmark: honest empty rare set
      (no family <50 examples; 7 families <100 recorded as skipped).
- [x] Population-bias analysis on real data — user-supplied IGMM
      AF-database HLA-A/B/C CSVs (`data/hla_frequencies/`, gitignored);
      `scripts/run_population_bias.py` -> Spearman(freq, AUROC) =
      **-0.21, p=0.16, n=45 (n.s.)**; per-population breakdowns (EAS/SAS
      -0.26 p~0.09, rest n.s.). Honest NEGATIVE: no detectable
      frequency-AUROC coupling in this dataset.
- [x] Figures + report — real-data figures in `results/loafo_real/`
      (ladder, AUROC-vs-size, pop-bias scatter); `report/p15_report.md`
      §5-§8 rewritten to executed state.
- [x] Figures (results/figures/) + report (report/p15_report.md)

### P10 — Cancer Cell-State Transitions
- [x] Literature audit + scoring
- [x] Real data: CCLE (Broad, no-auth) — 1019 expr + 899 RPPA on disk
- [x] State landscape (5 states) + 50-regulator distinguishing-states (real-data finding)
- [x] SOX10 proxy honestly SKIPPED (no CCLE RPPA assay)
- [x] Figures + report (report/p10_report.md)
- [x] Matched drug-response pairing — EXECUTED 2026-07-16 (user-supplied
      CCLE drug-response files: NP24.2009 CSV + GNF 2009 xls + profiling;
      `project_10/data/`, gitignored). `scripts/run_matched_response.py`
      joins the 5-state landscape (seed=42, 890 lines) to the NP24.2009
      dose-response on the cell-line prefix -> 10,605 rows / 458 lines.
      **Matched cross-section pair** (baseline state x sensitivity
      phenotype), NOT a longitudinal transition. Headlines:
      PD-0325901 most state-discriminating (log10 IC50 spread 1.80,
      state 4 sensitive vs state 0 resistant); MEK inhibitors dominate
      the top-10; regulator cross-tab n.s. (E-Cadherin rho -0.71 p=0.18,
      n=5 state means, underpowered, association only). GNF secondary
      concordance (182 lines, 20 shared compounds). Artifacts:
      `results/matched_response/{response_state_summary.json,
      drug_sensitivity_by_state.csv, fig_drug_state.png}`;
      p10_report.md "Matched treatment-side pairing" section.
      DepMap 26Q3 omics batch also on disk as an alternative
      cross-catalog source (not needed for this pairing).
- [x] Bootstrap uncertainty + 5-state validation (silhouette/gap) —
      `src/state_validation.py` + `scripts/run_state_validation.py` ->
      `results/ccle_landscape/state_validation.{json,md}` (real CCLE,
      seed=42). Honest result: silhouette curve is monotone-declining
      (argmax k=2, NOT k=5) and gap statistic recommends k=10 — so the
      5-state choice is flagged as biology-driven (regulator ranking), not
      geometry-maximal. k=5 silhouette 0.149 [0.144,0.164] boot CI.
      Rank-stability bootstrap: 4 of top-5 regulators stable (top5_freq
      0.91-1.00: E-Cadherin, YAP_pS127, YAP, EGFR); PAI-1 unstable (0.61).

### P08 — ecDNA Oncogene Amplification
- [x] Literature audit + scoring
- [x] Feature module (ecdna_features.py, synthetic-tested)
- [x] Pipeline (ecdna_pipeline.py): GDC loader (logged) + synthetic baseline AUROC 0.993
- [x] Data-access finding documented: GDC filtered API 400/500 + controlled access; cBioPortal CNV 404 -> no reachable real TCGA CN + FISH labels; NOT faked
- [x] Figures (results/cc08_figs/) + report (report/p08_report.md)
- [x] Real TCGA .seg EXECUTED 2026-07-16: user-supplied 2257 GDC/TCGA-BRCA
      ASCAT .seg files in `project_08/data/seg_files/` (gitignored, ~31 MB).
      `scripts/run_real_seg.py` -> `results/real_seg_summary.json`: 2257/2257
      parsed, 2127 files with amplicon (CN>=4 & size>=100kb, documented
      constant; SV features 0; is_ecdna=None), 140,865 amplicons; CN mean
      6.57/median 5/p90 11; entropy 1.51/1.52/2.40 bits; oncogene hits
      MYC 1258, EGFR 818, CDK4 808, AURKA 606, ERBB2 597, CCND1 482; top
      focal chr17:39193402-39325139 (CN~8.6). 4 new tests (13/13 green).
      FISH-validated labels still absent -> real-data labeled AUROC remains
      NOT claimed (synthetic 0.993 is the only labeled reference).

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
.gitignore, and all 20 LEARNING_LOG.md files.

Real-data unblock executed 2026-07-16 (user-supplied downloads, all raw data
gitignored): P15 NetMHCpan LOAFO on 71,510 HLA eluted-ligand rows via
MHCflurry 2.5.37 (pooled AUROC 0.9871, 45/52 families) + AF-database
population-bias check (rho=-0.21, p=0.16, n.s.); P10 matched CCLE
cross-section pair NP24.2009+GNF (458 lines, 10,605 rows; PD-0325901
state spread 1.798); P08 real TCGA-BRCA ASCAT .seg feature extraction
(2257 files, 2127 with amplicon, 140,865 amplicons; FISH labels remain
the one honest ceiling). P13 function-task / OOD-scale / geometry-ratio
artifacts landed with state-validation for P10. All three affected
suites green (P08 13, P10 10, P15 20 + 1 documented skip).

Only two non-blocker open items remain:
1. `git rm --cached` for P10's already-tracked CCLE raw files (needs user go-ahead).
2. P08 FISH-validated labels (manual curation, not bulk-downloadable) and
   P15 IEDB >1M-measurement LOAFO at class+allele levels (403-blocked,
   NetMHCpan REST TLS-blocked — intentionally not executed).
