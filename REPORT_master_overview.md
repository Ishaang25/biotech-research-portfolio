# REPORT_master_overview - Computational Biology Research Portfolio (20 projects)

Phase E consolidation. Tiers, scores, and statuses below trace to
`NOVELTY_OVERVIEW.md`, `MASTER_PLAN.md`, `REPORT_milestone1.md`,
`REPORT_phaseB.md`, `DATASET_REGISTER.md`, and the per-project
`README.md` / `novelty_audit*.md` / `scoring.md` / `report/*.md` files.
Nothing in this report claims a result that was not executed.

---

## 1. TL;DR

- This portfolio contains 20 audited computational-biology projects, tiered as
  **4 flagships** (P13, P15, P10, P08), **6 supporting** (P04, P05, P09, P11,
  P12, P14), and **10 exploratory** (P01, P02, P03, P06, P07, P16, P17, P18,
  P19, P20). No project scored below 72/100 in the Phase A audit.
- Two flagships ran on real data that was actually pulled: **P13** computed
  ESM-2 650M embeddings on 125 real UniProt sequences and reported a
  documented negative result (k-mer OOD proxy degenerate on real families);
  **P10** ran a 5-state cell-line landscape on real Broad CCLE data and
  recovered known EMT/Hippo/apoptosis axes as an internal-consistency
  check, with the longitudinal-transition portion honestly not run.
- **P15** is harness-complete and synthetic-validated; its real-data path is
  blocked by IEDB (HTTP 403, verified), so no real pMHC result is claimed.
  **P08** has a full pipeline with a real GDC loader that is prepared but
  blocked (GDC controlled access + API 400/500, cBioPortal 404, FISH labels
  not bulk-downloadable); it reports a clearly-labeled synthetic baseline
  (AUROC 0.993, pipeline sanity check only) and does not fake a real result.
- Standing integrity posture, applied to every project: no fabricated
  data, citations, or results; data-access verified not assumed; synthetic
  vs real vs exploratory labeled per deliverable; a high test score is not
  treated as a biological discovery.

---

## 2. Status board

Statuses are from `MASTER_PLAN.md` (Phases A-D complete; Phase E in
progress). "Key deliverables" point at files that exist in the repo.

| Proj | Tier | Topic (one line) | Key deliverables | Status |
|:---:|:---:|-------------------|------------------|--------|
| P13 | Flagship (91) | pLM failure analysis on OOD sequences | `report/pilot_report.md`, `results/pilot_esm2/`, `results/figures/fig1-3.png` | Real ESM-2 pilot done (5 families x 25 seqs); OOD + failure modules built and tested; MMseqs2 splits and real-task error analysis open |
| P15 | Flagship (89) | pMHC generalisation to unseen HLA allele families | `report/p15_report.md`, `src/benchmark.py`, `tests/test_benchmark.py` | Harness complete + synthetic tests PASS; IEDB 403-blocked; NetMHCpan/MHCflurry integration and real-data run pending |
| P10 | Flagship (85) | Cancer cell-state landscape + distinguishing regulators | `report/p10_report.md`, `data/ccle_expr_tpm.txt.gz` + `data/ccle_rppa.csv`, `results/ccle_landscape/` | Real CCLE landscape + regulator ranking done; transition machinery NOT run on real pair; SOX10 proxy skipped; bootstrap + 5-state validation open |
| P08 | Flagship (83) | ecDNA oncogene-amplification detection from CN profiles | `report/p08_report.md`, `src/ecdna_pipeline.py`, `results/cc08_figs/` | Pipeline built; synthetic baseline (sanity only) complete; real TCGA pull BLOCKED and documented; FISH labels need manual curation |
| P04 | Supporting (85) | Confidently-incorrect annotations (CIR + ECE) | `report/p04_report.md`, `src/core.py` | Core + 6 passing tests + report (Phase C complete); synthetic-only |
| P05 | Supporting (85) | Active-learning experiment selection (EIG/UCB) | `report/p05_report.md`, `src/core.py` | Core + 8 passing tests + report; synthetic-only |
| P09 | Supporting (82) | Tumour immune-exclusion fraction | `report/p09_report.md`, `src/core.py` | Core + 6 passing tests + report; synthetic planted-relationship recovery |
| P11 | Supporting (84) | Multi-objective (NSGA-II) protein mutation optimisation | `report/p11_report.md`, `src/pareto_optimization.py` | Geometry (HV, knee) verified analytically, 7 tests; pymoo absent so no optimisation run executed |
| P12 | Supporting (85) | Antibody developability heuristic prior | `report/p12_report.md`, `src/developability.py` | Feature extraction + documented heuristic, 5 passing tests; weights not fitted to data |
| P14 | Supporting (82) | Docking false positives, leave-program-out CV | `report/p14_report.md`, `src/docking_fp.py` | LOPO CV + mass-weighted ECE (genuine bug fixed), 4 passing tests; no real docking runs yet |
| P01 | Exploratory (73) | Reference-free de-novo transcript discovery in scRNA-seq | `report/exploration.md`, `scripts/exp01_de_novo_transcripts.py` | Exploratory / protocol-only, not a completed study |
| P02 | Exploratory (82.5) | Virtual-cell OOD failure under distribution shift | `report/exploration.md`, `scripts/exp02_virtualcell_ood.py` | Exploratory; runner-up at 82.5, demoted on "benchmark paper stigma" risk |
| P03 | Exploratory (79) | Long-read cell-type-specific isoform discovery | `report/exploration.md`, `scripts/exp03_longread_isoforms.py` | Exploratory; synthetic read simulation; real bug found and fixed in Phase D |
| P06 | Exploratory (78) | Context-dependent drug resistance (conditional dependency) | `report/exploration.md`, `scripts/exp06_context_vulnerability.py` | Exploratory / protocol-only, not a completed study |
| P07 | Exploratory (76) | Alternative escape routes under therapy pressure | `report/exploration.md`, `scripts/exp07_escape_routes.py` | Exploratory; toy Markov landscape; Markov-sum bug found and fixed in Phase D |
| P16 | Exploratory (78) | 3D genome organisation from sequence (Hi-C) | `report/exploration.md`, `scripts/exp16_3d_genome.py` | Exploratory / protocol-only, not a completed study |
| P17 | Exploratory (79) | Robustness of whole-cell / metabolic models | `report/exploration.md`, `scripts/exp17_model_robustness.py` | Exploratory / protocol-only, not a completed study |
| P18 | Exploratory (75) | Microbial community stability and resilience | `report/exploration.md`, `scripts/exp18_community_stability.py` | Exploratory / protocol-only, not a completed study |
| P19 | Exploratory (74) | Wastewater-based AMR surveillance | `report/exploration.md`, `scripts/exp19_wastewater_amr.py` | Exploratory / protocol-only, not a completed study |
| P20 | Exploratory (72) | Neural population-code robustness to variability | `report/exploration.md`, `scripts/exp20_population_coding.py` | Exploratory / protocol-only, not a completed study |

---

## 3. Flagship deep-dives

### P13 - pLM Failure Analysis (91/100, rank 1)

**Research question.** What are the systematic failure modes of protein
language models on out-of-distribution sequences, and can those failures be
predicted from sequence features? (See `project_13/README.md`,
`project_13/research_question.md`.)

**What actually executed (real data).** Real sequences from the UniProt REST
API (verified working) into 5 functional families x 25 sequences
(kinases, GPCRs, transcription factors, antibodies, oxidoreductases),
stored in `project_13/data/*.fasta`. ESM-2 650M (`esm2_t33_650M_UR50D`)
mean-pooled last-layer embeddings computed on CPU, one sequence at a time
(variable-length sequences cannot be batched), producing 1280-d vectors in
`project_13/results/pilot_esm2/`. Three pilot figures from those artifacts
in `project_13/results/figures/`.

**Concrete computed results.** Cross-family geometry inter/within ratio
**1.40** (within-family mean L2 2.84 vs between-family 3.98) - ESM-2's
space carries functional signal. PCA PC1 explains 46.9% and separates
antibodies from the four overlapping enzyme-like families.

**Documented negative result.** The k-mer (k=8, Jaccard) OOD proxy is
**degenerate on real families**: singleton rates kinase 81%, GPCR 100%,
transcription factor 100%, antibody 57%, oxidoreductase 100%. This is
reported as a finding in `report/pilot_report.md`, not hidden; it is the
direct motivation for the MMseqs2 identity-based splits.

**What remains open.** MMseqs2 OOD splits at production identity cutoffs;
a real function-prediction task (e.g. EC classification) with a simple
baseline; the failure taxonomy applied to *actual* pLM mis-predictions;
failure-predictability AUROC on real task errors; bootstrap uncertainty on
geometry ratios; final production report. The module
`project_13/src/failure_analysis.py` (identity OOD splits, failure
taxonomy, planted-signal failure-predictability check: AUROC 1.0 with a
planted signal, 0.43 with none) is built and covered by 12 passing unit
tests. The 125-sequence pilot is explicitly a smoke sample, not a
production benchmark.

### P15 - pMHC HLA Generalisation (89/100, rank 2)

**Research question.** How reliably do pMHC binding predictors generalise
to HLA alleles that are absent from, or severely under-represented in,
training data - the regime that matters for neoantigen prediction in
non-European populations? The design is leave-**one-allele-family**-out
(LOAFO), which holds out an entire family so the target allele is truly
unseen, unlike existing leave-one-allele-out benchmarks.

**What actually executed (synthetic).** The LOAFO protocol and curation in
`project_15/src/benchmark.py`: per-family AUROC/AUPRC/Spearman/F1 plus
pooled aggregates, and a population-bias analysis (family AUROC vs
population frequency, Spearman). Tests in
`project_15/tests/test_benchmark.py` PASS on a realistic synthetic
IEDB-like table with a logistic stand-in predictor: 3 class-level LOAFO
folds, pooled AUROC approx 0.79, per-family AUROC 0.77-0.83; a
single-class fold is recorded as skipped (NaN, logged) rather than
fatal. That PASS validates the protocol and its robustness - it is not a
result on real pMHC data and not a comparison of real predictors.

**Data-access finding (verified).** The IEDB scripted full-database export
returns **HTTP 403** (bot-blocked); per-allele web-UI downloads work, and
the NetMHCpan-shipped dataset (MIT-licensed) is the documented fallback
(`DATASET_REGISTER.md`). `project_15/scripts/download_iedb.py` exists but
is not runnable in this environment. No real predictor (NetMHCpan,
MHCflurry, transformer) has been wrapped as `.fit/.predict_proba` yet.

**What remains open.** NetMHCpan/MHCflurry integration; re-running LOAFO
on real epitope data at class and allele levels; a real population-
frequency table (1000 Genomes HLA) for the equity analysis; bootstrap CIs
on per-family AUROC; ablations (with/without peptide dedup, time split);
figures; rare-allele (<10 examples) sub-benchmark. Anti-leakage controls
are already in the harness: peptide-allele dedup, time-based split
(default train cutoff 2020-01-01), family hold-out, per-fold failure
isolation. Any future family-AUROC-vs-frequency correlation will be
reported as an association, not a causal claim.

### P10 - Cancer Cell-State Transitions (85/100, rank 3)

**Research question.** Can a state-landscape + regulator-scoring pipeline
identify biologically coherent cell-state regulators (and, on a matched
treatment pair, distinguish true transition drivers from passenger
regulators)? The audit's DTP-specific regulator is SOX10.

**What actually executed (real data).** Real Broad CCLE data on disk:
57,820 genes x 1,019 cell lines (rSEM TPM,
`project_10/data/ccle_expr_tpm.txt.gz`) + 214 RPPA assays x 899 cell
lines (`project_10/data/ccle_rppa.csv`), 890 in the
expression-RPPA intersection; CCLE was the reachable, no-auth source
(DepMap's public API failed DNS in this environment). A 5-state KMeans
landscape on the 890 common lines and one-vs-rest Mann-Whitney ranking of
50 curated RPPA assays produced `results/ccle_landscape/` artifacts and
figures.

**Concrete computed results.** A clean 5-state landscape (state 3
isolated; PC1 15.7%, PC2 11.1% of variance). The strongest one-vs-rest
separators are **E-Cadherin (min p = 1.8e-77, state spread 3.78)**,
YAP-pS127 (3.5e-69), YAP (1.9e-64), EGFR (4.5e-63), PAI-1 (1.5e-53),
VEGFR2 (2.6e-53), Bcl-2 (2.6e-46), Fibronectin (4.3e-46) - i.e.
EMT/invasion, RTK/Hippo, and apoptosis axes. This is explicitly an
**internal-consistency check** (the landscape recovers known biology),
not a claim of a new regulatory circuit, and not a causal claim.

**Documented limitation / honest skip.** CCLE is a cross-section (one
measurement per cell line), so the longitudinal transition machinery in
`state_transitions.py` was **not** run on a real treatment pair - it is
unit-tested on synthetic data only. The SOX10 regulator **has no CCLE
RPPA assay** (verified: 0 of 214 assays match), so its high/low proxy was
**skipped, not faked**.

**What remains open.** A matched drug-response pair (DepMap when
reachable, or a scRNA-seq atlas) to run the transition machinery on real
data; bootstrap uncertainty on the regulator ranking; cross-validation of
the 5-state choice (silhouette / gap statistic); marker-gene symbol
mapping (currently ENSG ids).

### P08 - ecDNA Oncogene Amplification (83/100, rank 4)

**Research question.** Can extrachromosomal DNA (ecDNA) amplicons - a hot
open problem in oncogene amplification - be distinguished from linear
chromosomal amplification on copy-number features, and what does a
baseline detector need to be valid?

**Data-access finding (verified, not assumed).** No freely-downloadable
real TCGA copy-number + ecDNA-label set is reachable from this
environment. Table from `report/p08_report.md`: GDC filtered query API
returns 400/500 server-side; returned GDC files are **controlled-access**;
a guessed GDC open S3 bucket path 404s; cBioPortal copy-number endpoint
404s on all profile-id variants; the FISH-validated ecDNA labels from
AmpliconClassifier / eDyNAmiC (the audit's references) are **not
bulk-downloadable**. Per the portfolio rule "never assume a dataset is
freely downloadable just because a paper mentions it," the pipeline was
validated on synthetic data instead, with the real loader prepared and
logged.

**What actually executed (synthetic, clearly labeled).**
`project_08/src/ecdna_pipeline.py`: a real GDC `.seg` manifest loader
(returns empty on controlled access, never fatal), a `.seg` -> feature
converter that leaves `is_ecdna=None` (no invented label) with structural
features set to 0 (SV data unavailable), and a labeled synthetic
baseline: AUROC 0.993 / accuracy 0.958 / F1 0.957 on 60 ecDNA + 60
linear synthetic amplicons with a deliberately overlapping signature.
This is a **pipeline-sanity check, not evidence the detector works on
real ecDNA** - the report states this plainly. Feature histograms in
`results/cc08_figs/`.

**What remains open.** Real TCGA `.seg` pull once GDC or an open mirror
is reachable; manual curation of FISH-validated labels; structural
features (BFB signatures, circularity) from real SV data; a gradient-
boosting baseline vs the logistic one; cross-cancer generalisation
check (train BRCA, test across TCGA panels).

---

## 4. Supporting projects

**P04 - Confidently-incorrect annotations (85/100).** A
confidence-damage diagnostic: `flag_confidently_incorrect`, the
confident-incorrect rate (CIR), and ECE, in `src/core.py`. On a seeded
synthetic overconfident 4-label set (n=400): overall accuracy approx 0.80
yet CIR at confidence >= 0.9 approx 0.145 and ECE approx 0.173 - the
failure mode P04 targets. 6 tests pass. Not yet validated against a real
annotation tool's outputs; needs a labeled benchmark + a confidence source
(`report/p04_report.md`).

**P05 - Active-learning perturbation selection (85/100).** Experiment
selection for a virtual-cell model: Gaussian-surrogate expected
information gain, UCB score, cost-aware acquisition, top-k shortlist.
8 tests pass on the seeded synthetic pool (monotonicity, determinism,
top-k cap, cost effect). Key documented limitation: the acquisition score
is only as good as the model's own calibrated uncertainty; real version
needs a posterior-exposing virtual-cell model and a cost model
(`report/p05_report.md`).

**P09 - Tumour immune-exclusion fraction (82/100).** A compartment
metric (interstitium / stroma / normal) plus a small linear predictor.
On synthetic data with a planted fibroblast-driven relationship, the
predictor recovers it: R^2 approx 0.975, fibroblast coefficient approx
0.64 - a test of the predictor, explicitly not a biological claim.
6 tests pass. Real version needs a spatial-omics atlas with correct
compartment boundaries (`report/p09_report.md`).

**P11 - Protein mutation multi-objective optimisation (84/100).**
NSGA-II runner, exact 3-D hypervolume, and knee-point detection. The
hypervolume was verified analytically (0.125 and 0.137 against closed-
form values); 7 tests pass. `pymoo` is **not installed**, so no
optimisation was actually executed - the runner's graceful ImportError
path is what was tested, and that is documented, not hidden. Needs
`pip install pymoo` + a real objective oracle (e.g. ProteinGym scores)
(`report/p11_report.md`).

**P12 - Antibody developability (85/100).** 9-feature sequence/structural
extraction plus a **documented heuristic** aggregation prior (aggregation,
stability, solubility risk). Monotonicity sanity check: aggregation risk
0.079 -> 0.5 -> 0.921 as hydrophobic fraction moves 0.1 -> 0.5 -> 0.9.
5 tests pass. The weights are a placeholder, not fitted to SAbDab/ADI;
structural features are 0.0 until structures are available
(`report/p12_report.md`).

**P14 - Docking false positives (82/100).** A leave-program-out CV
classifier on pose-level features + frequency-weighted ECE and Brier.
A genuine bug was found and fixed: ECE was computed as an unweighted bin
mean, corrected to the standard mass-weighted form. Under leave-program-
out, a planted signal is recovered at AUROC approx 0.90. 4 tests pass;
no real DUD-E/PDBbind docking runs yet (`report/p14_report.md`).

---

## 5. Exploratory projects

Each is explicitly **exploratory / protocol-only / NOT a completed study**:
one small reproducible synthetic mini-experiment (runs clean, exit 0) plus
a `report/exploration.md` stub that says so. None of their numbers are
results on real data.

- **P01 - de-novo transcripts (73/100).** Reference-free transcript
  discovery from scRNA-seq; `scripts/exp01_de_novo_transcripts.py`; see
  `project_01/report/exploration.md`.
- **P02 - virtual-cell OOD (82.5/100, runner-up demoted on benchmark-
  stigma risk).** In-vs-OOD evaluation protocol for virtual-cell models;
  `scripts/exp02_virtualcell_ood.py`; see
  `project_02/report/exploration.md`.
- **P03 - long-read isoforms (79/100).** Short-vs-long-read isoform-
  resolution argument; a real bug (list-multiply by float) was caught in
  the Phase D final run and fixed; `scripts/exp03_longread_isoforms.py`;
  see `project_03/report/exploration.md`.
- **P06 - context vulnerability (78/100).** Conditional-dependency
  (context-gate) drug-resistance protocol;
  `scripts/exp06_context_vulnerability.py`; see
  `project_06/report/exploration.md`.
- **P07 - escape routes (76/100).** Branch-specific Markov route-
  reconstruction; two real issues caught and fixed in Phase D (Markov
  rows not summing to 1; route metric corrected to an entry-attribution
  that revealed a degenerate readout); `scripts/exp07_escape_routes.py`;
  see `project_07/report/exploration.md`.
- **P16 - 3D genome (78/100).** Hi-C block/compartment readout protocol
  on synthetic contact matrices; `scripts/exp16_3d_genome.py`; see
  `project_16/report/exploration.md`.
- **P17 - model robustness (79/100).** Parameter-robustness
  quantification on toy ODE systems (whole-cell-like vs reduced);
  `scripts/exp17_model_robustness.py`; see
  `project_17/report/exploration.md`.
- **P18 - community stability (75/100).** Resilience readout from
  interaction architecture on toy Lotka-Volterra communities;
  `scripts/exp18_community_stability.py`; see
  `project_18/report/exploration.md`.
- **P19 - wastewater AMR (74/100).** Per-ARG attribution over aggregate
  resistance-load on synthetic weekly time series;
  `scripts/exp19_wastewater_amr.py`; see
  `project_19/report/exploration.md`.
- **P20 - population-code robustness (72/100).** Redundancy-robustness
  protocol on a synthetic linear neural population code;
  `scripts/exp20_population_coding.py`; see
  `project_20/report/exploration.md`.

---

## 6. Cross-cutting integrity notes

Standing rules applied across all 20 projects (see also `REPORT_phaseB.md`
and the root `README.md`):

1. **No fabricated data, citations, or results.** Every figure in a
   completed report was generated from a computed artifact (embeddings,
   CCLE tables, feature histograms), not hardcoded. `references.bib`
   transcribes only citations already documented in project audits;
   fields the audits did not record are flagged "verify before citing".
   No "real-data" claim is made where the real data was not actually
   pulled.
2. **Data-access verified, not assumed.** Findings documented in
   `DATASET_REGISTER.md` and per-project reports: IEDB scripted full
   export **403** (bot-blocked; per-allele web UI works; NetMHCpan
   fallback); GDC filtered API **400/500** + **controlled access** +
   guessed open S3 bucket **404**; cBioPortal copy-number endpoint
   **404**; FISH-validated ecDNA labels **not bulk-downloadable**;
   DepMap public API **DNS failure** in this environment (CCLE used
   instead); UniProt REST verified working (P13 data source); Broad CCLE
   verified no-auth (P10 data source).
3. **Leakage controls called out per project.** P15: peptide-allele
   dedup, time-based split, family hold-out, per-fold failure isolation.
   P14: leave-program-out CV instead of plain K-fold (K-fold can leak
   program-specific docking bias). P09: fixed compartment partition.
   P13: identity-based OOD splits (k-mer stand-in retired after the
   degenerate-proxy finding).
4. **"High test score != biological discovery".** P15's PASSing test is
   harness validation on a logistic stand-in, not a pMHC benchmark
   result. P09's R^2 0.975 recovers a *planted* relationship - a test of
   the predictor, not a claim about real tumours. P08's AUROC 0.993 is a
   synthetic sanity check with a deliberately overlapping signature. P14's
   AUROC 0.90 is on a planted signal. Correlation results (e.g. P10
   state-regulator p-values) are internal-consistency checks on known
   axes, reported as associations, never as causal circuit claims.
5. **Synthetic vs real vs exploratory labeled per deliverable.**
   Real-data: P13 (UniProt + ESM-2), P10 (CCLE). Synthetic-validated
   with real tools/pipelines where data is blocked: P15, P08. Synthetic-
   validated: all 6 supporting. Synthetic/protocol-only: all 10
   exploratory.
6. **Negative results concealed nowhere.** P13 k-mer OOD proxy degenerate
   (57-100% singletons); P10 SOX10 proxy skipped (0/214 assays match);
   P08 real data blocked and not faked; IEDB 403 and GDC/cBioPortal
   access failures documented with fallbacks, not papered over.
7. **Large raw data kept out of git (portfolio policy).** CCLE tables
   (approx 68 MB on disk under `project_10/data/`) are currently in the
   working directory; the MASTER_PLAN resource budget and Phase E
   checklist call for storing large raw datasets outside the git
   repository - moving them is an open Phase E item, so this is stated
   as a pending action, not a completed one.
8. **No invented professor interests or supervision claims.** Lab
   alignment in `LAB_MAPPING.md` / `LAB_MATCHING.md` records publicly
   verifiable lab focus areas; no project or lab has agreed to
   supervise, and no such agreement is implied anywhere in this report.

---

## 7. What's next

Mirrors the open items in `MASTER_PLAN.md`:

**P15 - real-data integration (the biggest open gap for a flagship).**
1. Wrap NetMHCpan (REST/CLI) and MHCflurry as `.fit/.predict_proba` and
   register them in the LOAFO runner.
2. Obtain real epitope data (NetMHCpan-shipped set or manually
   downloaded IEDB per-allele TSVs; scripted IEDB export stays 403) and
   re-run LOAFO on real data at class and allele levels.
3. Wire a real population-frequency table (1000 Genomes HLA) into
   `population_bias_analysis`; add bootstrap CIs, ablations, and figures;
   extend to the rare-allele (<10 examples) sub-benchmark.

**P08 - real TCGA pull.** 4. Once GDC's filtered API (or an open mirror)
   is reachable, pull real `.seg` files through the existing GDC loader;
   manually curate FISH-validated ecDNA labels; add structural (BFB,
   circularity) features from real SV data; gradient-boosting baseline
   and cross-cancer generalisation check.

**P10 - matched drug-response pair.** 5. Supply a genuine baseline/treated
   pair (DepMap when its API is reachable, or a matched scRNA-seq drug-
   response atlas) so the transition machinery runs on real data; add
   bootstrap uncertainty, silhouette/gap validation of the 5-state
   choice, and marker-gene symbol mapping.

**P13 - production OOD splits.** 6. Build MMseqs2-based OOD splits at
   production identity cutoffs; run a real function-prediction task (EC
   classification) against those splits with a simple baseline; apply
   the failure taxonomy to actual pLM mis-predictions; compute
   failure-predictability AUROC on real task errors; bootstrap
   uncertainty on geometry ratios; final report.

**Phase E open items (per `MASTER_PLAN.md`).** 7. This master overview
   report (this file) completes that item; `REPORT_reproducibility.md`,
   `references.bib`, `LAB_MAPPING.md` / `LAB_MATCHING.csv`, and
   `PRESENTATION.md` + `CV_SUMMARY.md` exist at the repo root and should
   be re-verified against this overview for consistency. 8. GitHub
   portfolio structure with large raw datasets (P10 CCLE files, P13
   embedding artifacts) kept outside git.
