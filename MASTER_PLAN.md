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
- [x] Unit tests (core 6/6 + failure-analysis 6/6 passing; + sequence-OOD
      8 tests -> 20 total in `tests/`)
- [x] Data pipeline: UniProt REST verified, 5 families x 25 seqs fetched
- [x] ESM-2 pilot: embeddings computed on CPU (1280-d mean-pooled), real artifacts in results/pilot_esm2/
- [x] OOD-split + failure-taxonomy + failure-predictability module (src/failure_analysis.py, tested)
- [x] Pilot figures from real embeddings (results/figures/fig1-3.png)
- [x] Pilot report (report/pilot_report.md) — incl. honest negative result (k-mer OOD proxy degenerate)
- [x] "Why not scaled" note — added to pilot_report.md: CPU-only per-seq
      ESM-2 (no GPU path), Biopython global-alignment identity (MMseqs2
      binary absent; OOD-split modules accept MMseqs2 output but it was not
      run), no 650M vs 3B ablation, 125 sequences is a smoke sample. P13
      finalized as a real-data pilot with explicit limits; every
      AUROC/CI regenerable from on-disk artifacts.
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
- [x] Leave-one-allele-family-out harness (synthetic tests PASS;
      single-class folds recorded as skipped, not fatal)
- [x] Population bias analysis (Spearman vs population frequency; tested)
- [x] NetMHCpan/MHCflurry real-tool integration — `src/predictor_wrappers.py`
      (MHCflurryPredictor wrap .fit/.predict_proba; MHCflurry 2.5.37 CONFIRMED
      functional on real peptides; NetMHCpanPredictor REST client, TLS-blocked
      so honestly NOT-executed). tests/test_wrappers.py PASS (4 passed, 1 skipped).
- [x] Real-data **cross-family evaluation of the pre-trained model** on
      user-supplied NetMHCpan-4.0 training data —
      `project_15/data/NetMHCpan_train/` (c00X_ba/_el, ~88 MB) on disk 2026-07-16.
      EXECUTED: `scripts/run_loafo_real.py` (MHCflurry 2.5.37 pre-trained
      pan model, NOT refit per fold) cross-predicts IC50 on 71,510
      HLA-A/B/C eluted-ligand rows (9.19M non-HLA rows excluded+counted),
      56 families -> 45 benchmarked. Pooled AUROC **0.9871**, per-family
      up to 0.999. Rare-allele sub-benchmark: honest empty rare set
      (no family <50 examples; 7 families <100 recorded as skipped).
      Labeled as cross-family evaluation of a pre-trained model (its
      upstream weights likely saw these families), NOT strict
      leave-one-family-out generalisation.
- [x] **Leakage-controlled from-scratch LOAFO** — EXECUTED 2026-12-09:
      `scripts/run_loafo_fromscratch.py` (L2 logistic regression, 422-d
      features, trained per fold on all NON-held families only; no
      upstream pMHC weights; per-fold bootstrap CIs + prevalence).
      Pooled AUROC **0.8819 [0.8791, 0.8847]** on 45/52 families
      (7 single-class test folds recorded as skipped). Artifact:
      `results/loafo_real/fromscratch_summary.json`. tests/test_fromscratch.py
      (4 new tests) PASS. The 0.987 -> 0.882 gap quantifies the value of
      the pre-trained model's family exposure.
- [x] **Strict peptide-dedup ablation** — EXECUTED 2026-12-09 (QC pass):
      `run_loafo_fromscratch.py --strict-peptide-dedup --out
      fromscratch_strict_dedup_summary.json` -> pooled AUROC 0.8754
      [0.8724, 0.8783] vs 0.8819 default (cross-family peptide overlap
      costs ~0.007; per-fold n_dropped_dedup max 528, sum 10,307); the
      default-run artifact stays intact. Time-split ablation documented as
      infeasible from metadata (no date column in c00X_el/_ba,
      MHC_pseudo.dat, allelelist; not simulated). Rare-allele (<10) regime
      closed as a dataset limitation (min held-family n_test = 130). Final
      claim kept precise: a family-disjoint logistic baseline is not
      equivalent to a modern pan-allele model.
- [x] Population-bias analysis on real data — user-supplied IGMM
      AF-database HLA-A/B/C CSVs (`data/hla_frequencies/`, gitignored);
      `scripts/run_population_bias.py` -> Spearman(freq, AUROC) =
      **-0.21, p=0.16, n=45 (n.s.)**; per-population breakdowns (EAS/SAS
      -0.26 p~0.09, rest n.s.). Honest NEGATIVE: no detectable
      frequency-AUROC coupling in this dataset.
- [x] Figures + report — real-data figures in `results/loafo_real/`
      (ladder, AUROC-vs-size, pop-bias scatter); `report/p15_report.md`
      §5-§8 rewritten to executed state.

### P10 — Cancer Cell-State Landscape (cross-sectional)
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
      phenotype), NOT a longitudinal transition. Headlines AT THAT
      RUN (all-rows medians, since superseded by the censor-aware
      numbers in the 2026-12-09 bullet below -- quote those instead):
      PD-0325901 most state-discriminating (log10 IC50 spread 1.80,
      state 4 sensitive vs state 0 resistant); MEK inhibitors dominate
      the top-10; regulator cross-tab n.s. (E-Cadherin rho -0.71 p=0.18,
      n=5 state means, underpowered, association only). GNF secondary
      concordance (182 lines, 20 shared compounds). Artifacts:
      `results/matched_response/{response_state_summary.json,
      drug_sensitivity_by_state.csv}`; the all-rows figure from this run
      is now archived as
      `archived/fig_drug_state_ALLROWS_SUPERSEDED.png` (the primary
      `fig_drug_state.png` is produced by the censor-aware runner below).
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
- [x] Censor-aware matched-response analysis — EXECUTED 2026-12-09
      (audit-driven). `scripts/run_matched_response_censored.py` ->
      `results/matched_response/response_state_censored.json` + persisted
      `results/ccle_landscape/cellline_states.csv`. IC50s log10(µM); a
      response is right-censored when it equals the row's own dose ceiling
      (`Doses (uM)` last element); 5,842/10,605 rows (0.551) censored.
      The original "PD-0325901 spread 1.798" headline is ceiling-dominated
      and is SUPERSEDED: on uncensored IC50s, Mann-Whitney one-vs-rest per
      compound x state + rank-biserial effect sizes; 120 contrasts tested,
      14 skipped (too few uncensored, listed in JSON), BH-FDR on the 106
      valid -> **46 of 106 FDR-significant**; PD-0325901 uncensored state
      medians S0 -0.33, S1 +0.09, S2 -0.62, S3 -1.13, S4 -1.32;
      censor-corrected spread 1.41 (vs ceiling-dominated 1.80 all-rows). Join validated: 458/504
      lines join, 46 unmatched, 0 duplicate compound x line x dose rows.
      The runner now writes the primary
      `results/matched_response/fig_drug_state.png` (censor-aware
      heatmap: uncensored medians, FDR-significant cells boxed); the
      original all-rows figure is retained only at
      `archived/fig_drug_state_ALLROWS_SUPERSEDED.png` (2026-12-09 QC
      pass; `run_matched_response.py` no longer writes the primary
      figure). Framing unchanged: matched cross-sectional state x
      sensitivity, NOT a longitudinal transition. Marker-gene symbol
      mapping still open (no GTF/gene-symbol source on disk; expression
      artifacts are ENSG-keyed; precise versioned-source data requirement
      written in p10_report.md) -- left honestly open.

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
- [x] Sample-level dedup + assembly resolution + label-access protocol —
      EXECUTED 2026-12-09 (audit-driven). `scripts/run_real_seg_sample.py`
      -> `results/real_seg_sample_summary.json`: 2257 files grouped by
      embedded GDC aliquot UUID = **1,214 samples** (1,043 two-file
      ascat2+ascat3 pairs, 171 single-file); per-sample merge + dedup ->
      **1,188/1,214 samples (97.9%) with >=1 candidate amplicon**, 138,420
      sample-level amplicons (file-level 140,865 kept for audit). Assembly
      **resolved from the data as GRCh38** (per-chrom max End fits GRCh38,
      exceeds GRCh37; 0 out-of-GRCh38-range rows) — the audit's "chr13 >52M
      impossible" flag was a **false positive, retracted**; the GRCh38
      ONCOGENES list is a same-assembly, valid reference. CN-scale verified:
      `Copy_Number == Major + Minor` on 342,778/342,778 rows. FISH-label
      data-access protocol written (UUID-keyed stratified sample-level
      split, AUROC + bootstrap CI, SV features only when present). P08
      finalized as **real-data feature extraction + labeled data-access
      gap**; no real-data ecDNA-detection claim.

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

## Phase E: COMPLETE (portfolio consolidation)

- [x] Master overview report (`REPORT_master_overview.md` — consolidated
      20-project overview; reconciled to the 2026-12-09 state)
- [x] Reproducibility report (REPORT_reproducibility.md; env, seeds, per-project
      run commands, expected outputs, data-access caveats; ASCII-verified)
- [x] BibTeX database (references.bib) — strictly audit-transcribed; every
      entry tagged [VERIFIED] (P10 venue+vol+pages) or [VERIFY] (fields
      undocumented in the audit). No fabricated references.
- [x] Lab-matching (LAB_MATCHING.md + .csv) — from LAB_MAPPING.md only,
      supervision caveat on every row; no invented interests
- [x] Presentation (PRESENTATION.md, 12-slide outline) + CV-ready summary
      (CV_SUMMARY.md)
- [x] P15 flagship report (project_15/report/p15_report.md) — real-data
      cross-family eval (0.9871) + leakage-controlled from-scratch LOAFO
      (0.8819) sections added 2026-12-09; population-bias negative
      result kept
- [x] GitHub / repo hygiene: .gitignore present and comprehensive
      (P10 CCLE + DepMap omics, P10 drug-response, P08 .seg, P15
      NetMHCpan all excluded). **RESOLVED 2026-07-16:** the P10 CCLE raw
      files are NOT git-tracked (verified via `git ls-files`); no `git rm
      --cached` needed.
- [x] LEARNING_LOG.md per project — 20/20 present (all projects)
- [x] Whole-repo test suite runs clean from portfolio root: current
      snapshot **2026-12-10** (`results/test_suite_20261210_113259.log`,
      re-run after the P15 strict-dedup ablation + P10 censor-aware
      figure): 20 projects -> 10 passed, 10 exploratory skipped (no
      test suites by design), 0 failed; 103 tests passed + 1 documented
      skip (NetMHCpan REST TLS-blocked). Earlier snapshots: 2026-12-09
      (`results/test_suite_20261209_221626.log`) and
      2026-12-10 11:01 (`results/test_suite_20261210_110107.log`),
      identical totals; even earlier pre-unblock "51 passed",
      unblock-day 2026-07-16 "P08 13, P10 10, P15 20+1 skip".
- [x] FINAL_PORTFOLIO_STATUS.md — one-page status record for all 20
      projects (flagship/supporting/exploratory tiers kept; every number
      maps to an on-disk artifact; open items + the single pending user
      decision listed).
- [x] Top-level docs reconciled to the 2026-12-09 state: README.md,
      REPORT_master_overview.md, REPORT_reproducibility.md, CV_SUMMARY.md,
      PRESENTATION.md all updated off the pre-unblock "blocked/pending"
      wording (original unblock reconcile was 2026-07-16); FINAL_QC_AUDIT.md
      carries the line-referenced defect inventory, and
      WORK_COMPLETION_AUDIT.md carries the correction log.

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
cross-section pair NP24.2009+GNF (458 lines, 10,605 rows); P08 real
TCGA-BRCA ASCAT .seg feature extraction (2257 files). P13 function-task /
OOD-scale / geometry-ratio artifacts landed.

Audit-driven completion executed 2026-12-09 (WORK_COMPLETION_AUDIT.md
written FIRST, before any change; correction log in the same file):
P15 leakage-controlled from-scratch LOAFO (0.8819 [0.8791, 0.8847],
45/52 folds) + "cross-family evaluation of a pre-trained model"
reframing; P10 censor-aware matched-response analysis (46/106 valid
FDR-significant contrasts; ceiling-dominated 1.798 headline
superseded) + validated join (458/46/0 dup) + ENSG-unmapped note; P08
sample-level dedup (1214 samples, 1188 with amplicon) + GRCh38 assembly
resolved from the data (audit chr13 false positive retracted) + CN-scale
verification (342,778/342,778) + FISH-label data-access protocol; P13
"why not scaled" note. Portfolio-wide: FINAL_PORTFOLIO_STATUS.md
(one-page record x 20), all top-level docs reconciled to the 2026-12-09
state, whole-repo timestamped test log (results/test_suite_
20261209_221626.log: 10 passed / 10 exploratory-skip / 0 failed, 103
tests + 1 documented skip).

Open items (honest, non-blocking):
1. P08 FISH/long-read ecDNA labels (manual curation; protocol written) —
   the single external dependency that would close P08's labeled result.
2. P15 IEDB >1M-measurement LOAFO (403-blocked; NetMHCpan-4.0 eluted-
   ligand set is the stand-in). The <10-example rare-allele regime and the
   peptide-dedup + time-split ablations are now CLOSED: rare-allele is a
   dataset limitation (min n_test 130), strict dedup executed (0.8754),
   time split infeasible from metadata.
3. P10 longitudinal transition pair + marker-gene symbol mapping
   (precise versioned data requirement written in p10_report.md).
4. P13 MMseqs2 production OOD splits + 650M vs 3B + larger sample
   (optional scale-up, out of pilot scope).
5. `git rm --cached` of P10 CCLE raw files: NOT needed -- verified
   2026-07-16 that the CCLE/DepMap/.seg/NetMHCpan raw files are
   gitignored and not tracked; no history rewrite performed.
