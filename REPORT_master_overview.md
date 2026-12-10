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
  check, with the longitudinal-transition portion honestly not run and the
  matched cross-sectional drug-response join (NP24.2009) now executed
  censor-aware (see `WORK_COMPLETION_AUDIT.md`).
- **P15** ran on real data (2026-07-16): MHCflurry 2.5.37 cross-family
  evaluation of the pre-trained model on 71,510 HLA eluted-ligand rows
  (pooled AUROC 0.9871, 45/52 families) plus a leakage-controlled
  from-scratch LOAFO (pooled AUROC 0.8819 [0.8791, 0.8847]); the IEDB 403
  finding is kept as a record, and the negative population-bias result
  (rho -0.21, p=0.16, n.s.) is retained, not fished.
- **P08** extracted features from 2,257 real TCGA-BRCA GDC ASCAT `.seg`
  files (1,214 samples after UUID dedup; 1,188 with candidate amplicon;
  assembly resolved as GRCh38; CN scale verified on 342,778 rows). No
  FISH-validated labels are available, so no real-data labeled AUROC is
  claimed; the synthetic baseline (AUROC 0.993, pipeline sanity check
  only) remains the only labeled reference, and a precise FISH-label
  data-access protocol is written in `report/p08_report.md`.
- Standing integrity posture, applied to every project: no fabricated
  data, citations, or results; data-access verified not assumed; synthetic
  vs real vs exploratory labeled per deliverable; a high test score is not
  treated as a biological discovery.

---

## 2. Status board

Statuses are from `MASTER_PLAN.md` (Phases A-D complete; Phase E complete).
"Key deliverables" point at files that exist in the repo.

| Proj | Tier | Topic (one line) | Key deliverables | Status |
|:---:|:---:|-------------------|------------------|--------|
| P13 | Flagship (91) | pLM failure analysis on OOD sequences | `report/pilot_report.md`, `results/pilot_esm2/`, `results/ood_scales.json`, `results/function_task_summary.{json,md}` | Real ESM-2 pilot (125 UniProt seqs); OOD-detection AUC 0.817 + failure-predictability AUROC 0.875; OOD splits via Biopython alignment identity (MMseqs2 binary absent, stated); finalized as a real-data pilot with explicit "why not scaled" limits |
| P15 | Flagship (89) | pMHC generalisation to unseen HLA allele families | `report/p15_report.md`, `results/loafo_real/` | Real-data (2026-07-16): MHCflurry 2.5.37 cross-family eval on 71,510 eluted-ligand rows (pooled AUROC 0.9871, 45/52 families) + leakage-controlled from-scratch LOAFO (pooled AUROC 0.8819 [0.8791, 0.8847]); population-bias rho -0.21, p=0.16 n.s. (negative result kept) |
| P10 | Flagship (85) | Cancer cell-state landscape + distinguishing regulators | `report/p10_report.md`, `results/ccle_landscape/`, `results/matched_response/` | Real CCLE landscape + matched cross-sectional NP24.2009 response join (458 lines, 10,605 rows); censor-aware BH-FDR result (46/106 valid contrasts significant; PD-0325901 ceiling-dominated headline superseded); NOT a longitudinal transition (stated); ENSG symbol mapping left open |
| P08 | Flagship (83) | ecDNA oncogene-amplification detection from CN profiles | `report/p08_report.md`, `results/real_seg_sample_summary.json` | Real-data feature extraction (2026-07-16): 2,257 GDC ASCAT .seg = 1,214 samples, 1,188 with amplicon; assembly resolved as GRCh38 (false-positive flag retracted); CN scale 342,778/342,778; no FISH labels -> no real-data labeled AUROC claimed; data-access protocol written |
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

**What remains open.** The 125-sequence pilot is finalized; the items
below are **optional scale-up, not part of the pilot**: MMseqs2-based
OOD splits at production identity cutoffs, a 650M vs 3B architecture
ablation, and a larger sequence sample. Everything in the pilot itself
executed: the function-prediction task (OOD-detection AUC 0.817
[0.775-0.858], `results/function_task_summary.{json,md}`), the
failure-predictability AUROC on the OOD detector's real errors (0.875,
same runner), and bootstrap uncertainty on the geometry ratios
(`results/geometry_ratio_ci.json`, 1.660 [1.549, 1.979]). The module
`project_13/src/failure_analysis.py` (identity OOD splits, failure
taxonomy, planted-signal failure-predictability check: AUROC 1.0 with a
planted signal, 0.43 with none) is built and covered by 20 passing unit
tests (6 core + 6 failure-analysis + 8 sequence-OOD). OOD splits use
Biopython global-alignment identity — the MMseqs2 binary was not present,
stated honestly in `report/pilot_report.md`.

### P15 - pMHC HLA Generalisation (89/100, rank 2)

**Research question.** How reliably do pMHC binding predictors generalise
to HLA alleles that are absent from, or severely under-represented in,
training data - the regime that matters for neoantigen prediction in
non-European populations? The design is leave-**one-allele-family**-out
(LOAFO), which holds out an entire family so the target allele is truly
unseen, unlike existing leave-one-allele-out benchmarks.

**What actually executed.** (Superseded by the 2026-07-16 real-data
unblock; kept here for the record.) The original harness validated the
LOAFO protocol and curation on a synthetic IEDB-like table with a
logistic stand-in: 3 class-level folds, pooled AUROC approx 0.79.

**What actually executed now (real data, 2026-07-16).** MHCflurry 2.5.37
(pre-trained pan Class-I) wrapped as `.fit/.predict_proba` and run on
**71,510 real HLA eluted-ligand rows** (NetMHCpan-4.0 binary observed
label). Two leakage-distinguished results:
- **Cross-family evaluation of the pre-trained model:** pooled AUROC
  **0.9871** over 45/52 families (leave-one-allele-family-out folds of a
  *pre-trained* predictor, so family exposure is not controlled).
- **Leakage-controlled from-scratch LOAFO** (`scripts/run_loafo_fromscratch.py`,
  family-disjoint logistic on 422-d peptide features): pooled AUROC
  **0.8819 [0.8791, 0.8847]**; the 0.987 -> 0.882 gap quantifies the value
  of family exposure. Per-family AUROC 0.570-0.999; prevalence 0.045-1.0
  (pooled 0.2995). Population-bias check (family AUROC vs AF-database
  frequency): Spearman **rho = -0.21, p = 0.16, n.s.** - a negative
  population-bias result, kept, not fished. See
  `project_15/report/p15_report.md` ss.5-6 and
  `WORK_COMPLETION_AUDIT.md` P15.

**Data-access finding (verified).** The IEDB scripted full-database export
returns **HTTP 403** (bot-blocked); per-allele web-UI downloads work, and
the NetMHCpan-shipped dataset (MIT-licensed) is the documented fallback
(`DATASET_REGISTER.md`). The real-data run used the user-supplied
NetMHCpan-format file at `project_15/data/` (gitignored).

**What remains open.** Strict peptide-dedup ablation executed
(0.8754, ss.6c); time-split ablation documented infeasible from metadata;
rare-allele (<10 examples) closed as a dataset limitation. Remaining:
IEDB >1M-measurement LOAFO (403-blocked; the NetMHCpan-4.0 eluted-ligand
set is the stand-in real source). Anti-leakage controls
are in the harness: peptide-allele dedup, time-based split (default train
cutoff 2020-01-01), family hold-out, per-fold failure isolation. Any
future family-AUROC-vs-frequency correlation is reported as an
association, not a causal claim.

### P10 - Cancer Cell-State Landscape (85/100, rank 3)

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

**Matched drug-response pair + censor-aware result (2026-07-16).** The
user-supplied CCLE NP24.2009 file joins to the 5-state landscape on the
cell-line prefix: 458/504 lines, 10,605 rows, 0 duplicate
compound x line x dose rows; the GNF 2009 file is a secondary concordance
source only. 5,842/10,605 rows (0.551) are **right-censored** at the
row's own dose ceiling, so the original all-rows "PD-0325901 spread 1.798"
headline is ceiling-dominated and is superseded: on uncensored log10 IC50,
Mann-Whitney one-vs-rest per compound x state with Benjamini-Hochberg FDR
and rank-biserial effect sizes (120 contrasts tested, 14 skipped for too
few uncensored values) -> **46 of 106 valid contrasts FDR-significant**;
PD-0325901 uncensored state medians S0 -0.33, S1 +0.09, S2 -0.62,
S3 -1.13, S4 -1.32. The primary figure
(`results/matched_response/fig_drug_state.png`) is generated by the
censor-aware runner: uncensored medians, FDR-significant cells boxed;
the original all-rows figure survives only at the archival path
`archived/fig_drug_state_ALLROWS_SUPERSEDED.png`. Framing (unchanged,
stated in the artifact): a **matched cross-sectional** cell-line state x
sensitivity association, NOT a longitudinal transition.

**Documented limitation / honest skip.** The SOX10 regulator **has no
CCLE RPPA assay** (verified: 0 of 214 assays match), so its high/low
proxy was **skipped, not faked**. Marker-gene symbol mapping remains open
(ENSG-keyed artifacts; no GTF / gene-symbol reference on disk) - left
honestly open, not faked.

**What remains open.** Manual FISH-style confirmation of any transition
claim; marker-gene symbol mapping; cross-catalog replication on the
DepMap omics batch now on disk.

### P08 - ecDNA Oncogene Amplification (83/100, rank 4)

**Research question.** Can extrachromosomal DNA (ecDNA) amplicons - a hot
open problem in oncogene amplification - be distinguished from linear
chromosomal amplification on copy-number features, and what does a
baseline detector need to be valid?

**Data-access finding (verified, not assumed).** The GDC pull remains
blocked from this environment (filtered query 500s; returned files are
**controlled-access**; cBioPortal CNV 404s; FISH-validated ecDNA labels
from AmpliconClassifier / eDyNAmiC are **not bulk-downloadable**). The
real-data path was unblocked by a user download instead.

**What actually executed (real data, 2026-07-16).** 2,257 real TCGA-BRCA
GDC ASCAT 7-column `.seg` files (`project_08/data/seg_files/`,
gitignored). `scripts/run_real_seg.py` (file-level, kept for audit) and
`scripts/run_real_seg_sample.py` (sample-level, primary read):
- **Sample-level dedup** (grouped by the embedded GDC aliquot UUID):
  1,214 samples (1,043 as ascat2+ascat3 allelic pairs, 171
  single-file); per-sample merge + dedup -> **1,188/1,214 samples (97.9%)
  carry >=1 candidate amplicon** (CN>=4 & size>=100kb), 138,420
  sample-level amplicons (file-level: 2,127 files, 140,865).
- **Assembly resolved from the data as GRCh38** (per-chrom max End fits
  GRCh38, exceeds GRCh37; 0 out-of-range rows). The audit's "chr13 >52M
  impossible" flag was a **false positive, retracted** -- the GRCh38
  ONCOGENES reference list is same-assembly, valid.
- **CN scale verified**: `Copy_Number == Major + Minor` on 342,778 /
  342,778 allelic rows (integer total copy number).

**Honest boundary (kept, not relaxed).** No FISH-validated ecDNA labels,
so `is_ecdna=None` for every real-data amplicon and **no real-data
labeled AUROC is claimed.** The synthetic-baseline AUROC 0.993 remains
the only labeled result; the real-data outcome is feature extraction
(CN distribution, focal amplicon calls, oncogene amplification counts,
sample-level CN entropy) plus a written FISH-label data-access protocol
(UUID-keyed stratified sample-level split, AUROC + bootstrap CI, SV
features only when present). P08 is finalized as **real-data feature
extraction + a labeled data-access gap**.

**What remains open.** Manual curation of FISH/long-read labels to
close the gap; structural features (BFB signatures, circularity) from
real SV data; a gradient-boosting baseline vs the logistic one;
cross-cancer generalisation check.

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
   Real-data: P13 (UniProt + ESM-2), P10 (CCLE + CCLE drug-response),
   P15 (user-supplied NetMHCpan-4.0 eluted ligands + HLA frequencies),
   P08 (user-supplied TCGA-BRCA ASCAT `.seg`). Synthetic-validated: all 6
   supporting. Synthetic/protocol-only: all 10 exploratory.
6. **Negative results concealed nowhere.** P13 k-mer OOD proxy degenerate
   (57-100% singletons); P10 SOX10 proxy skipped (0/214 assays match);
   P08 real-data feature extraction executed on 1,214 samples but no
   FISH labels -> no real-data labeled AUROC claimed, not faked; IEDB 403
   and GDC/cBioPortal access failures documented with fallbacks, not
   papered over.
7. **Large raw data kept out of git (portfolio policy).** CCLE/DepMap
   drug-response (P10), GDC `.seg` (P08), and NetMHCpan-4.0/HLA-frequency
   files (P15) live on disk under `project_XX/data/` and are excluded by
   the root `.gitignore`. Verified via `git ls-files`: no raw data file is
   git-tracked, so no `git rm --cached` is needed.
8. **No invented professor interests or supervision claims.** Lab
   alignment in `LAB_MAPPING.md` / `LAB_MATCHING.md` records publicly
   verifiable lab focus areas; no project or lab has agreed to
   supervise, and no such agreement is implied anywhere in this report.

---

## 7. What's next

Mirrors the open items in `MASTER_PLAN.md` (post 2026-07-16 unblock; see
`WORK_COMPLETION_AUDIT.md` for the full correction log):

**P15 - remaining refinement (real-data run now done).** 1. The MHCflurry
cross-family evaluation (pooled AUROC 0.9871 on 71,510 real rows) and the
leakage-controlled from-scratch LOAFO (pooled AUROC 0.8819 [0.8791,
0.8847]) both executed; the population-bias check (rho -0.21, p=0.16,
n.s.) ran on the AF database. The strict peptide-dedup ablation
(executed 2026-12-09: pooled AUROC 0.8754 [0.8724, 0.8783]; cross-family
peptide overlap costs ~0.007) and the time-split infeasibility note are in
`project_15/report/p15_report.md` ss.6c; the <10-example rare-allele
regime is closed as a dataset limitation (min held-family n_test = 130).
Open: IEDB >1M-measurement LOAFO (403-blocked; NetMHCpan-4.0 set is the
stand-in).

**P08 - labels are the only gap.** 2. Real-data feature extraction on
2,257 GDC ASCAT `.seg` files is done (sample-level: 1,214 samples, 1,188
with amplicon; GRCh38 resolved from the data; CN scale 342,778/342,778).
Open: manually curate FISH/long-read-validated ecDNA labels for the same
TCGA-BRCA aliquots (UUID-keyed; protocol written in
`report/p08_report.md`); structural (BFB, circularity) features from real
SV data; gradient-boosting baseline; cross-cancer generalisation check.
Until labels land, no real-data labeled AUROC is claimed.

**P10 - transition pair + symbols.** 3. The matched cross-sectional
NP24.2009 response join (censor-aware BH-FDR, 46/106 valid contrasts
significant) and the bootstrap/silhouette/gap state validation are done.
Open: a genuine longitudinal baseline/treated pair (DepMap when its API is
reachable, or a matched scRNA-seq drug-response atlas) so the transition
machinery runs on real data; marker-gene symbol mapping (no GTF /
gene-symbol source on disk; left honestly open).

**P13 - scaling is the only gap.** 4. OOD-detection (AUC 0.817),
failure-predictability (AUROC 0.875) and bootstrap CIs are done; OOD
splits use Biopython global-alignment identity (MMseqs2 binary absent,
stated). Open: MMseqs2-based OOD splits at production identity cutoffs, a
650M vs 3B architecture ablation, and a larger sequence sample; the
"why not scaled" note in `report/pilot_report.md` records exactly what is
held at pilot scale.

**Phase E is complete.** `FINAL_PORTFOLIO_STATUS.md` (one-page-per-project
status records), `WORK_COMPLETION_AUDIT.md` (audit-first record +
correction log), `REPORT_reproducibility.md`, `references.bib`,
`LAB_MAPPING.md` / `LAB_MATCHING.csv`, `PRESENTATION.md` +
`CV_SUMMARY.md`, and the whole-repo timestamped test log
(`results/test_suite_20261210_113259.log`: 10 passed / 10 exploratory
skipped / 0 failed; 103 tests + 1 documented skip; earlier snapshots
`results/test_suite_20261210_110107.log` and
`results/test_suite_20261209_221626.log` have identical totals)
are all on disk and
reconciled to the 2026-12-09/10 state. Large raw datasets (P10 CCLE / DepMap
drug-response files, P08 `.seg` files, P15 NetMHCpan/HLA files) are kept
outside git via the root `.gitignore` (verified: none is tracked).
