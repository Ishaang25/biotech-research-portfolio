# REPORT_phaseB — 4 Flagships, Phase B Milestone

> **HISTORICAL SNAPSHOT (dated). Kept for the record, not a live status
> document.** This is a Phase B milestone snapshot; its per-flagship
> "Remaining" lists reflect that point in time, and several items were
> subsequently executed (the real-data unblock of 2026-07-16 and the
> audit-driven completion of 2026-12-09). For current status, read
> `FINAL_PORTFOLIO_STATUS.md` (canonical) and `MASTER_PLAN.md` (live
> checklist).

Consolidated status of the four flagship projects. Each is at a real-data
or honestly-labeled computational milestone: executable pipeline, passing
tests, figures generated from computed artifacts, and a report that states
limitations plainly. No "real-data" result is claimed where the real data
was not actually pulled.

---

## P13 — pLM Failure Analysis  ✅ real ESM-2 data

- **Real artifacts:** ESM-2 650M mean-pooled embeddings for 5 functional
  families × 25 sequences (UniProt), on CPU. `results/pilot_esm2/`.
- **Findings (computed):** cross-family ESM-2 geometry inter/within ratio
  1.40 (families carry functional signal); PCA PC1 46.9% separates
  **antibodies** from the four overlapping enzyme-like families; the k-mer
  OOD proxy is **degenerate on real families** (57–100% singletons) — a real,
  reportable negative result that motivates the MMseqs2 step.
- **New module (tested, 12 unit tests green):** `src/failure_analysis.py` —
  sequence-identity OOD splits, failure taxonomy, and a failure-predictability
  AUROC (planted signal → AUROC 1.0; no signal → 0.43, as expected).
- **Figures:** `results/figures/fig1-3` from the real embeddings.
- **Remaining:** MMseqs2 production splits, a real function-prediction task
  with a simple baseline, failure taxonomy on actual pLM errors, bootstrap
  uncertainty.

## P15 — pMHC HLA Generalisation  ✅ harness + tests

- **LOAFO benchmark** (leave-one-allele-family-out) implemented in
  `src/benchmark.py`; per-family AUROC/AUPRC/F1 + pooled + population-bias
  analysis.
- **Tests PASS** on realistic synthetic IEDB-like data (per-family AUROC
  0.77–0.83, pooled 0.79); single-class folds handled gracefully (logged,
  NaN, no crash).
- **IEDB data limitation documented:** scripted full export is 403-blocked
  (bot-protected); NetMHCpan fallback path documented in `DATASET_REGISTER.md`.
  The harness is data-agnostic and will run unchanged on real IEDB/NetMHC
  epitopes once those are staged locally.
- **Remaining:** wrap NetMHCpan/MHCflurry as `.fit/.predict_proba`, run on
  real epitope data, figures + final report.

## P10 — Cancer Cell-State Transitions  ✅ real CCLE data

- **Real data:** CCLE (Broad, no-auth) — 57,820 genes × 1,019 cell lines
  (rSEM TPM) + 214 RPPA assays × 899 cell lines; 890 in the intersection.
- **Findings (computed on real data):** a clean 5-state expression landscape
  (state 3 isolated); the states are separated by biologically coherent
  regulators — **E-Cadherin (p≈2e-77), YAP/YAP-pS127, EGFR, PAI-1, VEGFR2,
  Bcl-2, Fibronectin** — i.e. EMT/invasion, RTK/Hippo, and apoptosis axes.
  This is an internal-consistency check (recovers known biology), not a new
  circuit claim.
- **Honest limitation:** CCLE is a cross-section, so the longitudinal
  transition machinery was **not** run on a real drug pair; the DTP regulator
  SOX10 has **no CCLE RPPA assay** (0/214 match), so its proxy was
  **skipped, not faked**.
- **Figures + report:** `results/ccle_landscape/figures/`, `report/p10_report.md`.
- **Remaining:** a genuine treatment pair (DepMap/scRNA-seq atlas), bootstrap
  uncertainty, 5-state validation, marker-gene symbol mapping.

## P08 — ecDNA Oncogene Amplification  ⚠️ pipeline built, real data blocked

- **Data-access finding (verified, not assumed):** GDC filtered query API
  returns 400/500 and files are **controlled-access**; cBioPortal copy-number
  endpoint 404s; AmpliconClassifier/eDyNAmiC **FISH-validated labels are not
  bulk-downloadable**. No freely-downloadable real TCGA copy-number + ecDNA
  label set is reachable from this environment.
- **What's built:** `src/ecdna_pipeline.py` — a real GDC SEG loader (returns
  empty on controlled access, never fatal), a `.seg`→features converter that
  **leaves `is_ecdna=None`** (no invented label), and a clearly-labeled
  synthetic baseline (AUROC 0.993 / F1 0.957 on overlapping signatures — a
  pipeline-sanity check, **not** a real-data claim).
- **Figures + report:** `results/cc08_figs/`, `report/p08_report.md`.
- **Remaining:** real `.seg` pull once GDC (or an open mirror) is reachable;
  manual curation of FISH-validated labels; add structural (BFB/circularity)
  features from real SV data.

---

## Cross-cutting integrity notes

- Every figure in this milestone was generated from a computed artifact
  (embeddings / CCLE tables / feature histograms), not hardcoded.
- Two data sources are bot-blocked (IEDB 403; GDC controlled + API errors)
  and one label set is not bulk-downloadable (FISH ecDNA); each is documented
  with its fallback, not papered over.
- Directory layout reconciled: `project_01`–`project_20` (two-digit, no strays);
  a richer P10 audit was preserved as `project_10/novelty_audit_full.md`.
