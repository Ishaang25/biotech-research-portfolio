# FINAL QC AUDIT — Computational Biology Research Portfolio
> 2026-12-09 · Ishaan Garg

**Purpose.** A line-referenced inventory of every concrete inconsistency,
stale statement, unexecuted claim, incomplete artifact, and scientifically
unresolved limitation found in the pre-QC state. This is the "before changing
anything" gate: it names the target and the defect, but modifies no code,
data, or report. Each finding cites the reproducing file (and line where
useful) so the fix is unambiguous.

**Scope rule.** Only statements *contradicted by on-disk evidence* are flagged.
A finding is not a stylistic nit; it is a claim that a professor auditing this
repo would have to flag. The four non-negotiable scientific framings
(P15 cross-family vs. from-scratch; P10 cross-sectional not longitudinal; P08
no real-data ecDNA claim; P13 125-seq pilot not MMseqs2) are treated as
invariants this audit protects, not defects.

---

## 1. Cross-document inconsistencies

### 1.1 MASTER_PLAN.md — Phase E "in progress" vs. "complete" contradiction
- `MASTER_PLAN.md:209` — `## Phase E: IN PROGRESS (portfolio consolidation)`
- `MASTER_PLAN.md:211` — `- [ ] Master overview report — IN FLIGHT (subagent)`
- `MASTER_PLAN.md:253` — `Phase E consolidation is COMPLETE: master overview,
  reproducibility report, …`
- **Defect.** The header and the unchecked "IN FLIGHT" line contradict the
  HANDOFF POINT that Phase E is COMPLETE. The master overview report
  (`REPORT_master_overview.md`) exists and is current; the reproducibility
  report, references.bib, LAB_MATCHING, PRESENTATION, CV_SUMMARY, .gitignore,
  and 20/20 LEARNING_LOG.md are all on disk. Phase E is in fact complete, so
  the header should read COMPLETE and the "IN FLIGHT (subagent)" item should
  be checked off. This is the exact contradiction the QC directive names.

### 1.2 MASTER_PLAN.md — stale date in "Top-level docs reconciled" item
- `MASTER_PLAN.md:242` — `Top-level docs reconciled to the 2026-07-16 state`
- **Defect.** The top-level docs were reconciled again on 2026-12-09 (the
  audit-driven completion). The snapshot date in this bullet should read
  2026-12-09 (or "the 2026-12-09 state"), not the unblock-day 2026-07-16. The
  2026-07-16 date is still correct only for the original unblock execution.

### 1.3 MASTER_PLAN.md — P15 duplicate bullet
- `MASTER_PLAN.md:91` — `- [x] Figures (results/figures/) + report
  (report/p15_report.md) §5-§8 rewritten to executed state.`
- `MASTER_PLAN.md:92` — `- [x] Figures (results/figures/) + report
  (report/p15_report.md)`
- **Defect.** Two consecutive bullets describe the same figures+report
  deliverable. One is a leftover from before the §5-§8 rewrite; the second is
  a bare duplicate. Consolidate to a single bullet.

### 1.4 MASTER_PLAN.md — P10 header uses the word "Transitions"
- `MASTER_PLAN.md:94` — `### P10 — Cancer Cell-State Transitions`
- **Defect.** The P10 result is a matched **cross-sectional** cell-state
  vs. drug-sensitivity analysis, explicitly *not* a longitudinal
  transition. The section header repeats the project's original working
  title ("Transitions") even though every P10 artifact now states the
  cross-sectional framing. Rename the header to the cross-sectional framing
  so the live status board does not re-introduce the longitudinal wording the
  non-negotiable rule forbids.

### 1.5 REPORT_reproducibility.md — obsolete "CCLE committed, no .gitignore" claim
- `REPORT_reproducibility.md:71-79` (§1.3) — states the CCLE raw files
  "ARE committed to git and are NOT covered by any `.gitignore` (there is no
  `.gitignore` at the repo root)."
- **Defect.** This is contradicted by three on-disk facts: (a) a root
  `.gitignore` now exists and lists `project_10/data/` and the CCLE/DepMap
  drug files explicitly; (b) `git ls-files project_10/` shows **no** raw data
  file is tracked (only `results/`, `scripts/`, `src/`, `tests/`, `report/`);
  (c) `REPORT_reproducibility.md`'s own §5 item 4 marks this **RESOLVED** and
  its checklist lines 213-216 still advise `git rm --cached …` before
  publishing. The §1.3 body and the §5 checklist must both be corrected to
  "verified untracked; .gitignore covers them; no `git rm --cached` needed."

### 1.6 REPORT_reproducibility.md — stale test count for P13
- `REPORT_reproducibility.md:221` — P13 listed as "12 tests."
- **Defect.** P13 now ships 20 tests (`test_core.py` 6 +
  `test_failure_analysis.py` 6 + `test_sequence_ood.py` 8). The canonical
  whole-repo log `results/test_suite_20261209_221626.log:13` shows P13 as
  "20 passed."

### 1.7 REPORT_reproducibility.md — "Open items … not yet done" block
- `REPORT_reproducibility.md:195-197` — "Open items documented, not yet done:
  bootstrap uncertainty on P13 geometry ratios and P10 state-separation
  ranking; bootstrap CIs on P15 per-family AUROC."
- **Defect.** All three are now DONE and on disk:
  - P13 geometry-ratio CI → `project_13/results/geometry_ratio_ci.json`
  - P10 state-separation validation → `project_10/results/ccle_landscape/state_validation.{json,md}`
  - P15 per-family bootstrap CIs → `project_15/results/loafo_real/fromscratch_summary.json`
    (per-fold `auroc_ci` fields)
  This block must be rewritten to reflect that these items were executed,
  with artifact paths.

### 1.8 REPORT_master_overview.md — P13 deep-dive lists done items as open
- `REPORT_master_overview.md:104-113` — the P13 deep-dive lists the
  function-task / failure-predictability / bootstrap-CI / MMseqs2-OOD items as
  open, and says "12 passing unit tests."
- **Defect.** MASTER_PLAN and the P13 pilot report mark the function task,
  failure-predictability AUROC, and geometry-ratio bootstrap CI as **done**
  (artifacts `function_task_summary.json`, `ood_scales.json`,
  `geometry_ratio_ci.json` on disk). Test count is 20, not 12. The only
  genuinely open P13 item is MMseqs2 production clustering (documented as a
  limit, not a task). The overview P13 section must drop the done items from
  its "open" list and correct the test count.

### 1.9 REPORT_master_overview.md — P15/P08 still filed under "data blocked"
- `REPORT_master_overview.md:395-398` — still categorizes P15 and P08 under
  "where data is blocked."
- **Defect.** P15 has two executed real-data results (0.9871 cross-family;
  0.8819 from-scratch LOAFO) and P08 has real-data feature extraction on
  1,214 samples. The "blocked" label now applies only to specific *next-step
  dependencies* (P15 IEDB >1M rows; P08 FISH/long-read labels), not to the
  projects' current state.

### 1.10 REPORT_master_overview.md — Note 6 / Note 7 stale
- `REPORT_master_overview.md` Note 6 — "P08 real data blocked and not faked."
- `REPORT_master_overview.md` Note 7 — CCLE "open Phase E item… pending
  action."
- **Defect.** Note 6: P08 real data was *unblocked* 2026-07-16 (2,257 GDC
  `.seg` files on disk, feature extraction executed). Note 7: the CCLE drug-
  response pairing was executed 2026-07-16; the open Phase E item is closed.
  Both notes now misstate the current state.

### 1.11 REPORT_master_overview.md — §7 "Phase E open items" stale
- `REPORT_master_overview.md` §7 — lists FINAL_PORTFOLIO_STATUS and the test
  log as open Phase E items.
- **Defect.** Both exist and are current (`FINAL_PORTFOLIO_STATUS.md`;
  `results/test_suite_20261209_221626.log`). §7 must reflect that Phase E is
  complete.

### 1.12 FINAL_PORTFOLIO_STATUS.md — wrong open item 5
- `FINAL_PORTFOLIO_STATUS.md:169-170` — open item 5: "git rm --cached of P10
  CCLE raw files, only if the user approves removing already-committed large
  files."
- **Defect.** The CCLE raw files are **verified untracked** (`git ls-files`
  shows no `project_10/data/` path; the root `.gitignore` covers them). There
  is nothing to `git rm --cached`. This open item is obsolete and must be
  replaced with the true pending user decision, which is P08 FISH/long-read
  label access (the single external dependency blocking a labeled real-data
  P08 result).

### 1.13 DATASET_REGISTER.md — generic "pending verification" placeholder
- `DATASET_REGISTER.md` — section "## Pending Verification (projects 1-10,
  16-20) — To be completed when audits return."
- **Defect.** This is the placeholder the QC directive orders replaced. The
  per-project access/status is now fully known and must be written out,
  including the user-supplied datasets (CCLE expr/RPPA, NP24.2009 drug
  response, GNF 2009, DepMap 26Q3 omics, 2,257 GDC ASCAT `.seg`, NetMHCpan-4.0
  `c00X_ba/_el` ~88 MB, AF-database HLA-A/B/C frequency CSVs) and the blocked
  resources (IEDB 403, GDC controlled access + API 400/500, cBioPortal CNV 404,
  NetMHCpan REST TLS-block, FISH labels not bulk-downloadable).

### 1.14 DATASET_REGISTER.md — IEDB fallback note stale
- `DATASET_REGISTER.md` — IEDB entry's fallback note.
- **Defect.** The note implies a generic "NetMHCpan fallback pending." The
  actual executed path was the **user-supplied NetMHCpan-4.0 eluted-ligand
  file** (71,510 HLA rows), not a live download. The fallback should name the
  concrete artifact that was used.

### 1.15 README.md — historical reports not marked as snapshots
- `README.md:14-15` — lists `REPORT_milestone1.md` and `REPORT_phaseB.md` in
  the "How to read this" table without marking them as dated historical
  snapshots.
- **Defect.** Both are pre-unblock point-in-time reports (milestone1 is
  2026-12-07-era; phaseB reflects the pre-2026-12-09 state). The QC directive
  wants them explicitly labeled as **historical snapshots** so a reader does
  not mistake their "remaining / not yet done" lists for current open items.

### 1.16 README.md — "LOAFO" used for the cross-family result
- `README.md:29` — P15 bullet: "leakage-controlled from-scratch LOAFO, pooled
  AUROC 0.8819 …"
- **Note.** This is actually correct: the README attaches "LOAFO" only to the
  from-scratch result (0.8819), which is the valid leakage-controlled LOAFO.
  The cross-family 0.9871 is labeled "cross-family evaluation of the
  pre-trained model," not LOAFO. **No change needed here** — recorded so the
  QC sweep does not "correct" a correct statement. The non-negotiable rule
  (never call the pre-trained result LOAFO) is already honored in the README.

---

## 2. Stale / obsolete statements (project-level)

### 2.1 P08 report — "Data-access re-verification" framed as still-blocked
- `project_08/report/p08_report.md:74-106` — "Data-access re-verification
  (2026-07-16)" concludes "the real-data path remains blocked."
- **Defect.** This section is accurate *for 2026-07-16*, but the report now
  carries two later sections (2026-07-16 unblock + 2026-12-09 sample-level)
  that supersede it. The 2026-07-16 "remains blocked" line is stale in the
  context of the full report and should be explicitly marked as a historical
  snapshot superseded by the unblock. The current, final framing must remain
  the "real-data feature extraction + labeled data-access gap" state, not the
  "blocked" state.

### 2.2 P10 report — "Not yet done" check-box list mixes done + open
- `project_10/report/p10_report.md:81-95` — "## Not yet done" contains three
  `[x]` (matched pairing, bootstrap uncertainty, 5-state validation — all
  done) and one `[ ]` (ENSG symbol mapping — open).
- **Defect.** Section titled "Not yet done" containing three completed items
  is confusing. The three done items should move under their dedicated
  sections (they already have them); only the genuinely open ENSG mapping
  should remain as the open item.

### 2.3 P15 report — §4 "data-access finding" says P15 "runs on synthetic only"
- `project_15/report/p15_report.md:88-95` — "Therefore P15 currently runs on
  **synthetic** data only. The real-data path … is designed … but not
  executed."
- **Defect.** This is the pre-2026-07-16 build-time statement. P15 now has
  two executed real-data results (§6a/§6b). §4 must be re-anchored as the
  *historical* data-access finding that led to the synthetic fallback, with
  an explicit pointer that the real-data path was subsequently executed.

---

## 3. Unexecuted claims / incomplete artifacts

### 3.1 P15 — strict peptide dedup not yet executed
- `project_15/scripts/run_loafo_fromscratch.py:44-46, 139-146, 217-219` —
  the `--strict-peptide-dedup` flag exists and is **off by default**; the
  default run's `fromscratch_summary.json` shows `n_dropped_dedup = 0` for
  every fold (dedup not engaged).
- **Status.** The scientific gap "does any held-family peptide sequence also
  appear in another family's training set?" is implemented but **not
  executed**. The QC directive asks to execute it (if scientifically valid)
  to produce the strict-dedup number, or to document why it need not be
  re-run. This is an open, feasible computation.

### 3.2 P15 — time-split ablation not assessed against metadata
- `project_15/scripts/run_loafo_fromscratch.py:47-48, 265` — "No date/time
  split applies: this dataset carries no measurement-date column — documented
  as N/A."
- **Status.** The runner already asserts N/A, but the QC directive wants the
  assessment made explicit *against the metadata actually on disk*
  (`c00X_el` = peptide/label/allele; `MHC_pseudo.dat` = peptide/allele;
  `allelelist` = family/allele; no date column in any of them). A short
  note confirming the time-split is infeasible from available metadata (and
  therefore not simulated) should be written into the P15 report. This is a
  documentation task, not a computation.

### 3.3 P15 — rare-allele (<10 examples) question not formally closed
- `project_15/results/loafo_real/fromscratch_summary.json` — `min n_test = 130`
  (the smallest held family still has 130 test rows after the 1500/family cap).
- **Status.** The QC directive asks to assess the "fewer than 10 examples"
  rare-allele regime. Given `min n_test = 130`, **no family in this dataset
  falls below 10 test examples**, so a <10-example rare-allele test set
  cannot be constructed from this source. This must be documented as a
  **dataset limitation** (the supplied NetMHCpan-4.0 eluted-ligand set has no
  family sparse enough to test the rare-allele regime), not as an open task
  to simulate. The existing "empty rare set at 50-example threshold" wording
  in the P15 report should be aligned with this <10 framing.

### 3.4 P10 — ENSG→gene-symbol mapping source not on disk
- `project_10/report/p10_report.md:91-95` — "still open; left honestly open
  because no mapping source is on disk."
- **Status.** The QC directive: map ENSG→symbol **only** from a verifiable,
  versioned source; if none is obtainable on disk, leave ENSG IDs and write a
  precise reproducibility/data requirement. Currently the open item is stated
  but the *precise data requirement* (which versioned source, what join key,
  why it is not on disk) is not fully specified. This needs a one-paragraph
  data-requirement note.

### 3.5 P13 — "why not scaled" note present; future-work language not fully split
- `project_13/report/pilot_report.md:88-101` — "Why this stays a pilot"
  section is present and correct.
- **Status.** The QC directive wants all "future work" language to clearly
  separate **optional scale-up** (MMseqs2, 650M-vs-3B, larger sample — the
  "why not scaled" items) from the **core** (the 125-sequence pilot result,
  which is finalized). The pilot report does this mostly, but the "next,
  Phase B" / "What is NOT yet done" framing at the top and in §Limitations
  still reads MMseqs2 / production scale as *pending work* rather than
  *optional, out-of-scope scale-up*. This framing should be tightened so the
  pilot is read as a **completed, finalized** unit of work with optional
  scale-up clearly marked as not part of it.

### 3.6 P15 — run_loafo_fromscratch.py FEAT_DIM comment off by one
- `project_15/scripts/run_loafo_fromscratch.py:80` — `FEAT_DIM = N_AA + 1 +
  N_2MER + 1            # 423`
- **Status.** `N_AA + 1 + N_2MER + 1` = 20 + 1 + 400 + 1 = **422**, not 423.
  The trailing comment `# 423` is wrong; the computed value and every report
  string correctly say 422. This is a comment-only error, but it is exactly
  the kind of line-level inconsistency a reviewer would flag. Fix the comment.

---

## 4. Scientifically unresolved limitations (must be preserved, not "fixed")

These are the honest ceilings. The QC directive requires they be *preserved
and precisely stated*, not removed.

### 4.1 P15 — cross-family result is not strict LOAFO (preserve)
- The 0.9871 pooled AUROC is a **cross-family evaluation of the pre-trained
  MHCflurry 2.5.37 pan Class-I model** (upstream weights likely saw these
  families). It must **never** be relabeled as a strict leave-one-allele-
  family-out result. The valid leakage-controlled result is the from-scratch
  family-disjoint logistic benchmark: **AUROC 0.8819 [0.8791, 0.8847]**.
  Both P15 report (§5, §6a/§6b) and MASTER_PLAN already state this. **Preserve
  verbatim.** The final claim must also keep the sentence: *a family-disjoint
  logistic baseline is not equivalent to a modern pan-allele model.*

### 4.2 P10 — cross-sectional, not longitudinal (preserve)
- P10 is a **matched cross-sectional** cell-state vs. drug-sensitivity
  analysis. It must **never** be described as longitudinal
  treatment-state transition analysis. Every P10 artifact states this.
  **Preserve.** No causal/regulatory claims beyond cross-sectional evidence.

### 4.3 P08 — no real-data ecDNA claim (preserve)
- P08 must **never** claim it detects ecDNA on real data or report a
  real-data AUROC. There are no FISH/long-read ground-truth labels;
  `is_ecdna=None` everywhere. The valid state is: **real-data feature
  extraction and reproducibility complete; supervised ecDNA validation
  externally blocked** (pending FISH/long-read labels). The synthetic
  0.993 AUROC is a pipeline-sanity check only. **Preserve.**

### 4.4 P13 — pilot, not MMseqs2 (preserve)
- P13 must **never** be inflated beyond a **125-sequence real-data pilot**
  using Biopython alignment identity (MMseqs2 binary absent). The pilot is
  a completed computational result; MMseqs2 / 650M-vs-3B / larger sample are
  **optional scale-up, out of scope.** **Preserve.**

### 4.5 P10 — five-state choice is biology-motivated (preserve precisely)
- The k=5 landscape choice is **biology-motivated** (regulator ranking),
  **not** uniquely selected by silhouette/gap: silhouette argmax is k=2, gap
  stat recommends k=10, and k=5 sits on a declining tail. This must be
  stated exactly as "biology-motivated, not geometry-selected," never as
  "the data chose 5."

---

## 5. Missing per-project READMEs

- P06, P07, P08, P09, P10 have **no `README.md`** (confirmed by `ls`).
- P04/P05/P11/P12/P14/P15/P13 **do** have READMEs (7-43 lines).
- The QC directive asks for concise READMEs in P06, P07, P08, P09, P10
  matching the common project structure (what the project is, what was
  run, key artifact, how to reproduce, honest scope/limitation). P08/P10 are
  flagships and need the most complete version; P06/P07/P09 are exploratory
  and can be shorter.

---

## 6. Items that are CORRECT and must NOT be "fixed" by the sweep

Recorded so the stale-phrase sweep does not corrupt accurate statements:

- **README.md:29-30** — P15 "cross-family evaluation of the pre-trained
  model … AUROC 0.9871" + "leakage-controlled from-scratch LOAFO, AUROC
  0.8819" — both correct, LOAFO used only for the from-scratch result.
- **P15 report §5/§6a/§6b** — the 0.9871 vs 0.8819 distinction, the 7
  single-class nulls, prevalence 0.045–1.0, negative population-bias
  result (ρ=−0.21, p=0.16). All correct.
- **P10 report censor-aware section** — 46/106 FDR-significant,
  ceiling-dominated 1.798 superseded by 1.41, row-specific dose-ceiling
  censoring. Correct.
- **P08 report sample-level section** — 1,214 samples, 1,188 with
  amplicon, 138,420 sample-level amplicons, GRCh38 resolved, CN-scale
  342,778/342,778. Correct.
- **P13 pilot report** — OOD-detection AUC 0.817, failure-predictability
  0.875, geometry-ratio 1.660 [1.549,1.979]. Correct.
- **Test log** — 103 tests + 1 documented skip. Correct and current.

---

## 7. Sequencing for the fix pass (post-audit)

1. **Documentation consistency (Work item 1).**
   - FINAL_PORTFOLIO_STATUS.md: fix open item 5 (obsolete `git rm`), make
     it the canonical status record.
   - MASTER_PLAN.md: Phase E → single "COMPLETE" state (1.1); fix 2026-07-16
     → 2026-12-09 date (1.2); dedupe P15 bullet (1.3); P10 header →
     cross-sectional (1.4).
   - DATASET_REGISTER.md: replace "Pending Verification" with a
     per-project access/status table incl. user-supplied + blocked (1.13,
     1.14).
   - REPORT_milestone1.md + REPORT_phaseB.md: add "dated historical snapshot"
     banners (1.15).
   - REPORT_reproducibility.md: fix §1.3 CCLE/.gitignore (1.5), P13 test
     count (1.6), "open items not yet done" block (1.7).
   - REPORT_master_overview.md: P13 deep-dive (1.8), P15/P08 blocked
     categorization (1.9), Notes 6/7 (1.10), §7 (1.11).
   - Stale-phrase sweep: correct only the statements listed above; leave
     §6 (section 6) items untouched.
   - Add READMEs to P06, P07, P08, P09, P10 (section 5).
2. **Flagship gaps (Work item 2).**
   - P15: execute strict peptide dedup (3.1); document time-split infeasibility
     from metadata (3.2); close the <10 rare-allele as a dataset limitation
     (3.3); fix FEAT_DIM comment (3.6); add the "logistic baseline ≠ modern
     pan-allele model" sentence (4.1).
   - P10: write the precise ENSG data-requirement note (3.4); confirm the
     biology-motivated k=5 wording (4.5); no causal claims (4.2).
   - P08: close computational scope as "feature extraction + reproducibility
     complete; supervised validation externally blocked" (4.3); mark the
     2026-07-16 re-verification section as historical (2.1).
   - P13: split optional scale-up from the finalized core (3.5).
3. **Verification.** Re-run `scripts/run_all_tests.py` → new timestamped log;
   confirm every number in the reconciled docs maps to an on-disk artifact.

*End of audit. Nothing above has been modified yet.*
