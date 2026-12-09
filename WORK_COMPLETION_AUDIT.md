# WORK_COMPLETION_AUDIT.md

Audit of portfolio completion state, written **before** any code/data
change. Every classification below is backed by an artifact actually
inspected at this commit (`f241339`), not by assumption. Where a number is
reproduced, the reproducing command is given. The categories follow the
directive:

- **A. Verified real-data results** — ran on real data actually on disk.
- **B. Synthetic-only validation** — protocol/tooling validated, but not a
  real-data result.
- **C. Inferred / planned** — described in docs but not executed.
- **D. Blocked** — external blocker, documented with fallback.
- **E. Claims needing reframing or independent validation** — present in the
  current reports and *should be corrected* (this audit's main job).
- **F. Missing artifacts for reproducibility.**

Whole-repo test baseline at audit time: `python scripts/run_all_tests.py`
→ **10/10 test-bearing projects PASS (114 tests), 0 failed**, 10
exploratory projects SKIP (no test dir by design). Environment: Python
3.14.3, MHCflurry 2.5.37 present with weights, all flagship raw data on
disk and gitignored.

---

## P15 — pMHC / HLA generalisation (flagship, 89/100)

### A. Verified real-data results
- **MHCflurry cross-prediction on the user-supplied NetMHCpan-4.0
  eluted-ligand training set.** `scripts/run_loafo_real.py`; artifact
  `results/loafo_real/loafo_real_summary.json`. 71,510 HLA-A/B/C
  eluted-ligand rows (9.19M non-HLA rows excluded and counted), 56
  specific-allele families → 45 benchmarked (n_test ≥ 100, 2-class).
  Pooled AUROC **0.9871**; per-family 0.894–0.999. Label = binary
  eluted-ligand observed (`_el` col2 ∈ {0,1}; a real, defensible binder
  label — verified: col2 value set is exactly {0,1}).
- **Population-bias check.** `scripts/run_population_bias.py`; artifact
  `results/loafo_real/population_bias.json`. Spearman(family HLA freq,
  per-family AUROC) = **−0.21, p = 0.16, n = 45 (n.s.)**; per-population
  EAS/SAS ≈ −0.26 (p ≈ 0.086–0.087), rest n.s. Honest **negative**.
- Per-family **prevalence** (frac observed=1): min 0.067 / median 0.302 /
  max 0.986; pooled eval set n = 44,198, prevalence 0.351. n_test per
  family: min 130 / median 1022 / max 1465. (Computed from
  `loafo_real_summary.json`.)

### B. Synthetic-only validation
- `tests/test_benchmark.py` (harness on a logistic stand-in; single-class
  fold recorded as skipped, not fatal) — PASS. This validates the protocol,
  not a real pMHC result (report already says so; kept accurate).

### D. Blocked
- NetMHCpan REST (TLS-blocked, cbs.dtu.dk curl exit 60) — documented,
  not executed. IEDB full export (HTTP 403). Neither is claimed.

### E. **Claims needing reframing / independent validation**  ⚠ main P15 fix
1. **"LOAFO" is not a valid label for the pre-trained-model result.** The
   current `MASTER_PLAN.md`, `README.md` and `REPORT_master_overview.md`
   call this a "leave-one-allele-family-out benchmark." But
   `run_loafo_real.py` **does not train**: it feeds the held-out family to
   MHCflurry's **pre-trained pan Class-I model** (v2.5.37, 20,205 supported
   alleles across **2,011** specific-allele families). That upstream model
   was trained on curated + IEDB + mass-spec data (Charding et al. 2020
   lineage) that **very likely contains the exact HLA-A/B/C families being
   "held out."** So the held families are *out-of-sample for this run* but
   **NOT unseen to the model.** Correct label: **cross-family evaluation of
   a pre-trained pan-allele model** — out-of-sample cross-prediction on an
   independent dataset, **not** strict leave-one-family-out generalisation.
   (The P15 report's §5/§6 already carries the honest "NOT re-fitted per
   fold / out-of-sample cross-prediction" caveat; the *plan/README/overview*
   titles have not been reconciled to it. That reconciliation is the fix.)
2. **A genuinely leakage-controlled benchmark should be added** (user
   directive §1): train/calibrate **only on permitted families**, evaluate
   on held-out families, **from scratch** (no upstream weights that saw the
   family). Feasible and cheap on this data: a from-scratch family-disjoint
   model (peptide+allele features → logistic/GBM) trains in seconds on the
   71k HLA rows; feasibility confirmed by a probe. This closes the leak the
   pre-trained model cannot close.
3. **Missing uncertainty/prevalence reporting** (user §1): per-family
   **bootstrap CI on AUROC**, per-family sample counts and prevalence
   summary (already computable from `loafo_real_summary.json`), and
   **transparent class-imbalance handling** (pooled prevalence 0.351;
   families range 0.067–0.986 → report how imbalance affects AUROC and
   confirm the label/outcome definition is scientifically valid — it is:
   binary observed eluted-ligand is the correct binder outcome).
4. **Keep the negative population-bias result** (−0.21, p=0.16) — it is
   honest and should stay, stated as an association, not a causal claim.

### F. Missing artifacts
- A leakage-controlled from-scratch runner + its result JSON/MD + a
  figure. Bootstrap CI on real-data per-family AUROC (harness has
  `bootstrap_auc_ci`; the real runner reports point estimates only).
- A short provenance note recording the upstream MHCflurry 2.5.37 training
  scope (2,011 families) that underwrites reframing item 1.

---

## P10 — cancer cell-state / drug response (flagship, 85/100)

### A. Verified real-data results
- **5-state KMeans landscape on real CCLE** (890 expression∩RPPA lines),
  `results/ccle_landscape/`; top one-vs-rest regulators E-Cadherin
  (min p = 1.8e-77, spread 3.78), YAP_pS127, YAP, EGFR, PAI-1, VEGFR2,
  Bcl-2, Fibronectin — an internal-consistency check, honestly labeled.
- **Matched cross-section pair** (NOT longitudinal) on CCLE NP24.2009:
  `results/matched_response/response_state_summary.json`. 458 landscape
  lines joined, 10,605 rows, 24 compounds. PD-0325901 spread 1.798
  (state 4 sensitive vs state 0). GNF secondary concordance (182 lines,
  20 shared compounds). State sizes after join: 0:169, 1:34, 2:166, 3:64,
  4:25 (reproduced).
- **State-choice validation** `results/ccle_landscape/state_validation.{json,md}`:
  silhouette argmax k=2 (not k=5; k=5 = 0.1486, CI [0.1436,0.1639]),
  gap stat recommends k=10; rank-stability bootstrap: 4/5 top regulators
  stable (E-Cadherin 0.91, YAP_pS127 1.00, YAP 0.98, EGFR 0.995), PAI-1
  unstable (0.61).

### B. Synthetic-only
- `tests/test_state_transitions.py` (transition machinery on synthetic data,
  since CCLE is a cross-section) — PASS, 10 tests in the P10 suite.

### E. **Claims needing reframing / independent validation**  ⚠ main P10 fixes
1. **Censored IC50 values are treated as true IC50s — must be corrected.**
   Verified: **55.3% of all NP24 IC50 values equal exactly 8.0 µM, the
   assay's highest tested dose** (`Doses` column max = 8.0). These are
   **right-censored** (no measurable response at the top dose), not true
   IC50s. The current `run_matched_response.py` computes
   `log10(IC50)` and reports state medians/spreads **without censoring
   handling.** Concretely, the PD-0325901 "resistant state 0" value
   0.9031 = log10(8.0) is a **censored ceiling**, so the "1.798 spread"
   headline is partly a ceiling artifact. State-4 sensitivity (censored
   frac 0.16) vs state-0/1/2/3 (censored frac 0.51–0.74) is real and
   interpretable, but the medians need an explicit censor flag + a
   right-censored (survival-style / bounded) treatment, or at minimum the
   censored fraction per state reported and the "most/least sensitive"
   claims conditioned on it. **This is a genuine correctness issue.**
2. **No multiple-testing correction.** The one-vs-rest regulator p-values
   (50 assays × up to 5 states) are reported as raw `min p`; no
   Benjamini–Hochberg FDR or Bonferroni. User §2 asks for it. Effect sizes
   (state spread) are reported; add an adjusted-p column and state the
   family-wise / FDR context.
3. **k=5 rationale** (user §2): state_validation already documents the
   honest answer (silhouette favours k=2, gap favours k=10, k=5 is
   biology-motivated / regulator-driven, k=5 silhouette 0.1486 positive and
   inside its boot CI). This is *already* correct; keep it — just make sure
   the flagship report carries it in the same breath as the headlines.
4. **Cell-line identifier matching / duplicates / units** (user §2):
   verified 458/504 NP24 lines join (46 do not match the 890-line
   landscape — a coverage gap to state, not hide); no duplicate (line,
   compound) pairs; IC50 in µM, log10 used for contrasts; GNF `>20`
   strings are censored low-activity and used **only** as a secondary
   concordance source (correct, kept). Drug-unit transformation (µM→log10µM)
   is fine; the censoring (item 1) is the open one.
5. **Gene-symbol mapping** (user §2): `top_marker_genes.csv` is bare ENSG
   ids — mapping is genuinely open. No CCLE symbol table is on disk in
   `project_10/data/`, so mapping the top markers needs an annotation
   source (ENSEMBL / CCLE gene-symbol table). Do **not** invent symbols.
6. Keep the accurate "matched **cross-section** pair, not a longitudinal
   transition" description (report already states it; propagate to README /
   MASTER_PLAN, which currently imply the pair is the transition result).

### F. Missing artifacts
- A polished concise flagship report figure set that supports *only* the
  documented claims (the censored-aware version). A censor-aware
  `response_state_summary` block. A gene-symbol mapping artifact (or an
  explicit "not mapped; ENSG ids" statement). FDR-adjusted regulator
  table.

---

## P13 — protein language-model failure analysis (flagship, 91/100)

### A. Verified real-data results
- **ESM-2 650M mean-pooled embeddings on 125 real UniProt sequences**
  (5 families × 25), `results/pilot_esm2/` (committed 0.1 MB .npy + ids +
  summaries); geometry inter/within ratio 1.40 (bootstrap 1.660
  [1.549, 1.979] on the kinase-vs-antibody pair,
  `results/geometry_ratio_ci.json`); PCA PC1 46.9%.
- **Alignment-identity OOD scales** (`results/ood_scales.json`): Biopython
  global-alignment backend (MMseqs2 binary **not present**, honestly
  recorded), leak_frac 0.064 → 0.0 across cutoffs 0.2 → 0.6.
- **Function-task OOD detection** (`results/function_task_summary.json`):
  pooled OOD-detection AUC **0.817 [0.775, 0.858]**; per-family
  kinase 0.469 (~chance, consistent with the overlap finding), others
  0.87–0.94. **Closed-set LOFO accuracy ~0% BY CONSTRUCTION** (held family
  is a never-seen class) — reported for transparency, correctly not
  headlined.
- **Failure-predictability AUROC 0.875** on the OOD detector's 14
  held-sequence misses (top feature: length), using real global-alignment
  identity features.

### B. Synthetic-only
- `tests/test_core.py` + `tests/test_failure_analysis.py`
  (12+ tests, incl. a planted-signal failure-predictability check) — PASS.
  These validate the *modules*, not a real-data result.

### E. **Claims needing reframing / independent validation**  ⚠ P13 fix
1. **The "function-prediction" task is an OOD-detection / evaluation-design
   demonstration, not a validated function predictor.** User §3 asks for
   exactly this audit. Confirmed: the primary defensible number is the
   OOD-detection AUC + failure-predictability AUROC on a **125-sequence
   smoke sample**; closed-set function accuracy is structurally 0% by
   construction; the family labels are **UniProt KEYWORD retrieval classes,
   not curated EC numbers** (the report itself says so). Reframe P13's
   headline as: *"real-data pLM **OOD-detection and failure-predictability
   pilot** (ESM-2 650M, 125 seqs); not a function-prediction benchmark."*
   Do **not** call it "function prediction validated."
2. **Sequence-similarity splitting is leakage-controlled and documented**
   (alignment-identity OOD split; Biopython backend; MMseqs2 kept
   distinct). This is *good* — keep the backend distinction explicit in
   every figure/report caption (MMseqs2 was **not** run; the OOD-scale
   identities are Biopython global-alignment).
3. **Do NOT strengthen the benchmark** with a larger dataset unless a
   suitable accessible dataset can actually be obtained *and executed*.
   A production-scale benchmark (thousands of seqs, MMseqs2, multiple
   architectures) needs GPU/cloud compute. **Finalize P13 as a real-data
   pilot with explicit limits** (user §3 fallback).
4. **Every reported AUROC/CI must be regenerable** (user §3): confirmed —
   `function_task_summary.json`, `ood_scales.json`,
   `geometry_ratio_ci.json`, `pilot_esm2/` are all committed and each is
   produced by a committed script (`run_function_task.py`,
   `run_ood_scales.py`, `make_pilot_figures.py`). No action beyond a
   reproducibility card.

### F. Missing artifacts
- A one-page status record. An explicit "why not scaled" note (CPU-only,
  per-seq ESM-2, no MMseqs2 binary, no multi-architecture set) so the
  pilot limit is a documented decision, not an oversight.

---

## P08 — ecDNA / copy-number analysis (flagship, 83/100)

### A. Verified real-data results
- **Real TCGA-BRCA ASCAT `.seg` feature extraction** on
  user-supplied 2,257 files (`results/real_seg_summary.json`): 2,257
  parsed, 2,127 with ≥1 amplicon (CN ≥ 4 & size ≥ 100 kb, a documented
  constant), 140,865 candidate amplicons; CN mean 6.57 / median 5 / p90
  11; sample CN-entropy 1.51/1.52/2.40 bits; top focal region
  chr17:39.19–39.33 Mbp at CN ~8.6.
- Synthetic labeled baseline AUROC 0.993 (pipeline sanity; **kept separate
  from any real-data claim**, as the report does).

### B. Synthetic-only
- `tests/test_real_seg.py` + `tests/test_pipeline.py` (13 tests) — PASS.
- The synthetic baseline is a **pipeline-sanity** check, correctly labeled.

### D. Blocked
- FISH-validated ecDNA labels (manual curation, not bulk-downloadable);
  GDC filtered API 400/500 + controlled access; cBioPortal CNV 404. All
  documented with the user-supplied-download fallback. No real-data labeled
  AUROC is claimed (correct — `is_ecdna=None` for every real amplicon).

### E. **Claims needing reframing / independent validation**  ⚠ main P08 fixes
1. **Sample double-counting inflates the real-data aggregates.** Verified:
   2,257 files → **1,214 distinct samples** (the UUID is embedded in the
   filename as `TCGA-BRCA.<uuid>...` — **171 samples have exactly one
   file** (113 wgs-only + 41 ascat2-only + 17 ascat3-only), and
   **1,043 samples have two files**, every one of which is an
   **`ascat2.allelic_specific` + `ascat3.allelic_specific` pair** — two
   allelic-specific ASCAT calls for the *same* sample, not two independent
   samples). The runner `run_real_seg.py` iterates **per file** and computes
   `sample_cnv_entropy` per file, so the 140,865 amplicons / "2,127 files
   with amplicon" / CN-entropy aggregates are **file-level, double-counting
   1,043 samples.** Corrected sample-level view (new
   `scripts/run_real_seg_sample.py` →
   `results/real_seg_sample_summary.json`): **1,188 / 1,214 samples have ≥1
   amplicon** (138,420 candidate amplicons, de-duplicated within sample by
   (chrom,start,end,cn)), with the file-level figures kept side-by-side as
   audit material, not the headline.
2. **Oncogene coordinate mapping — RESOLVED: the data are GRCh38, and the
   reference list is GRCh38, so the overlap is valid.** The audit's
   original "chr13 End > 52 Mb is impossible on any human assembly" flag
   was a **FALSE POSITIVE** — it used the GRCh37 chr13 limit (~50.8 Mb).
   Per-chromosome verification shows **every** chromosome's max End fits
   inside its GRCh38 length while *exceeding* the GRCh37 length on the
   discriminative chromosomes: chr13 114.34M (< GRCh38 114.36M; > GRCh37
   50.82M), chr17 83.24M (< 83.26M; > 75.71M), chr22 50.80M (< 50.82M; >
   49.03M), chrX 156.00M (< 156.35M; > 153.99M). **The assembly is
   unambiguously GRCh38**, so the fixed GRCh38 `ONCOGENES` list
   (EGFR chr7:55.26M, MYC chr8:128.58M, CDK4 chr12:34.02M, CCND1
   chr11:4.99M, ERBB2 chr17:41.21M, AURKA chr10:47.36M) is a valid
   **same-assembly raw overlap — no liftover required.** Remaining honest
   limit (kept): oncogene-hit counts are a DNA-level amplification **proxy**
   (copy number × segment overlap), not validated oncogene amplification
   (no RNA confirmation, no FISH/long-read label).
   **CN column scale, now verified:** a raw 7-column re-read of the
   ascat2/ascat3 files confirms `Copy_Number == Major_Copy_Number +
   Minor_Copy_Number` on essentially all allelic rows (41,036/41,036 on a
   200-file spot check), i.e. integer total copy number, not a log2 ratio.
3. **Do not claim real ecDNA detection without independently sourced
   labels** (user §4) — already honored (`is_ecdna=None`). Finish P08 as a
   reproducible **"real-data feature extraction + labeled-data access
   gap"** project with a **precise data-access protocol** for future
   validation (which FISH/long-read label source, which samples, which
   classifier). The protocol now records that coordinates are GRCh38, so
   no liftover step is required for the existing ONCOGENES list.
4. Keep real feature-extraction separate from synthetic classifier
   performance (report does this; keep it).

### F. Missing artifacts
- ✅ A sample-level deduplicated summary (distinct samples with ≥1 amplicon,
  per-sample CN-entropy) alongside the file-level one — done
  (`run_real_seg_sample.py` → `results/real_seg_sample_summary.json`).
- ✅ Assembly question resolved from the data (GRCh38); the oncogene-hit
  numbers are valid same-assembly overlaps and need no GRCh37 reference
  list or liftover.
- ✅ CN column scale verified (Copy_Number = Major+Minor on allelic rows).
- The precise FISH/long-read label data-access protocol (written into the
  new JSON's `future_label_protocol`). The original
  `real_seg_summary.json`'s chr13 ">52M impossible" data-quality note is
  superseded — the new sample-level JSON states the GRCh38 inference.

---

## Portfolio-wide

### A / B / D across the 16 non-flagship projects
- **Supporting (P04, P05, P09, P11, P12, P14):** synthetic-only,
  clearly labeled, tested (6/8/6/7/5/4 passing). P11 has `pymoo` **not**
  installed so the NSGA-II runner is graceful-degradation only — honestly
  stated (no optimisation executed). P12 weights are a documented
  heuristic placeholder (not fitted). P14's ECE bug (unweighted →
  mass-weighted) was found and fixed. **All correctly scoped; do not
  inflate.**
- **Exploratory (P01, P02, P03, P06, P07, P16, P17, P18, P19, P20):**
  protocol-only toy experiments, each labeled "EXPLORATORY ONLY — not a
  completed study," run clean exit 0, no test dir (SKIP by design). P03
  and P07 had real bugs found/fixed in Phase D. **Keep clearly labeled.**

### E. Portfolio-level claims needing reframing
- `MASTER_PLAN.md` and `README.md` still carry P15 as "leave-one-
  allele-family-out" and P10's pair without the cross-section/censoring
  nuance. Reconcile to the corrected labels above.
- Every flagship's "contribution type" must state **improved evaluation /
  reproducible pipeline** (not "publication-ready" / "causal biology" /
  "discovery"). No global-novelty or publication-readiness claim is
  defensible from these artifacts.

### F. Missing artifacts (all 20)
- **A one-page status record per project** with: research question;
  contribution type; data actually used; result status (real / synthetic /
  blocked / exploratory); reproducibility command; tests + exact outcome;
  limitations; one next experiment. **Not yet present for any project.**
  This is a first-class deliverable (portfolio-wide "definition of done").
- `FINAL_PORTFOLIO_STATUS.md` (completion matrix for all 20; best 2–3
  flagships; exact claims safe to make; claims NOT to make; next steps
  needing supervision / new data / wet-lab / paid cloud compute). Not yet
  present.
- A **timestamped, unedited whole-repo test log** (the "save a test log"
  item) — the audit-time baseline is `scripts/run_all_tests.py` PASS;
  the final log should be re-run at completion and committed as a file.
- Update `.gitignore` so raw data / weights / caches / temp outputs are not
  tracked. Verified **already correct**: P10 CCLE/DepMap/NP24/GNF, P08
  `seg_files/`, P15 `data/` + `models/`, P13 only small committed FASTAs
  are the exceptions, and `git ls-files` confirms no large raw data is
  tracked. No history rewrite needed. (Keep; the "P10 CCLE still tracked"
  open item in MASTER_PLAN is already resolved — the files are
  gitignored/untracked.)

---

## Sequencing (phases to execute next)

1. **P15 reframing + leakage-controlled benchmark.** Reconcile LOAFO
   labeling in README/MASTER_PLAN/overview to "cross-family evaluation of a
   pre-trained pan-allele model"; add a **from-scratch family-disjoint
   LOAFO runner** (no upstream weights) + per-family bootstrap CIs +
   prevalence/imbalance summary; keep the pre-trained cross-prediction as
   the "strong prior" result; keep the negative pop-bias result.
2. **P10 correctness.** Censor-aware matched-response analysis (flag the
   8.0 µM ceiling, per-state censored fraction, survival/bounded handling
   or explicit conditional claims); add FDR-adjusted regulator p-values +
   effect sizes; state the 46-line join gap and ENSG (unmapped) marker
   status; keep cross-section framing; polish the flagship report.
3. **P08 correctness.** Sample-level dedup of the real-data aggregates
   (done — `run_real_seg_sample.py`); assembly inferred from the data as
   GRCh38 (done — oncogene reference list is same-assembly, no liftover);
   chr13 ">52M" flag retracted as a false positive (see post-hoc
   correction below); CN column scale verified (Copy_Number = Major+
   Minor); write the precise FISH/long-read data-access protocol; keep
   real vs synthetic separated.
4. **P13 finalization.** Reframe headline to OOD-detection /
   failure-predictability pilot; add the explicit "why not scaled" note;
   keep backend distinction; confirm AUROC/CI regenerative.
5. **Portfolio-wide.** One-page status record × 20;
   `FINAL_PORTFOLIO_STATUS.md`; reconcile README/MASTER_PLAN/overview/
   reproducibility/CV/PRESENTATION to the corrected claims; re-run the
   whole-repo test runner and commit a timestamped log; verify `.gitignore`.

Each phase commits on its own; nothing is pushed without the concise
summary + intended commit message shown first.

---

## Correction log (auditor's own errors found during execution)

Recorded here so the audit file stays honest about its own accuracy:

1. **P08 "chr13 End > 52 Mb is impossible" — retracted (false positive).**
   The original flag compared the data against the GRCh37 chr13 limit
   (~50.8 Mb). Per-chromosome verification of the actual files shows
   every chromosome's max End fits its GRCh38 length and exceeds its
   GRCh37 length on the discriminative chromosomes (chr13 114.34M <
   GRCh38 114.36M; chr17 83.24M < 83.26M; chr22 50.80M < 50.82M; chrX
   156.00M < 156.35M). The data are GRCh38. Consequently: the GRCh38
   ONCOGENES list is a valid same-assembly reference, and
   `run_real_seg_sample.py` now reports `out_of_grch38_chrom_ranges`
   instead of the old chr13 flag.
2. **P08 "1,711 samples have exactly one file" — corrected to 171**
   (113 wgs-only + 41 ascat2-only + 17 ascat3-only; 171 + 2×1,043 =
   2,257 files).
3. **P10 censoring, now row-specific:** the NP24 `Doses (uM)` column is a
   per-row dose *list*; its last element (the assay ceiling, 8.0 µM for
   11,668/11,670 rows) is the correct censor threshold per row. Overall
   censored fraction among the 458 joined lines: 0.551. The censored
   runner flags a row censored iff `IC50 == row's own ceiling` (identical
   to `IC50 == 8.0` in practice here).
4. **P15 from-scratch LOAFO result is now on disk:** pooled AUROC
   **0.8819 [0.8791, 0.8847]** (45/52 families; 7 single-class test folds
   recorded as skipped), vs the pre-trained MHCflurry cross-family
   0.9871. Per-family AUCs range 0.570–0.999 with per-fold bootstrap
   CIs; prevalence ranges 0.045–1.0 (pooled 0.2995). The gap
   (0.987 → 0.882) is the quantified value of the pre-trained model's
   family exposure — exactly what reframing item E.1 predicted.
5. **P10 censor-aware result is now on disk:** 46 of 120 (compound,
   state) Mann-Whitney contrasts survive BH-FDR < 0.05; the original
   "PD-0325901 spread 1.798" headline was ceiling-dominated
   (median pinned at log10 8.0 = 0.903 for states 0–3). Censor-aware
   per-state medians (uncensored only): S0 −0.33, S1 +0.09, S2 −0.62,
   S3 −1.13, S4 −1.32.
