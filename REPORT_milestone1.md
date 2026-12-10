# MILESTONE REPORT — Phase A Complete, Phase B Started
> 2026-12-07 | Ishaan Garg's computational biology research portfolio
>
> **HISTORICAL SNAPSHOT (dated). Kept for the record, not a live status
> document.** This is an early-Phase-B build snapshot; its "not yet done"
> and "remaining tasks" lists reflect that point in time, and several
> items were subsequently executed (the real-data unblock of 2026-07-16
> and the audit-driven completion of 2026-12-09). For current status,
> read `FINAL_PORTFOLIO_STATUS.md` (canonical) and `MASTER_PLAN.md`
> (live checklist).

## Work Completed

### Phase A (Research Audit): 20/20 projects
All 20 projects have novelty_audit.md + scoring.md under research_portfolio/.
Final ranking is in NOVELTY_OVERVIEW.md.

### Selected Flagships
1. P13 — pLM Failure Analysis (91/100)
2. P15 — pMHC HLA Generalisation (89/100)
3. P10 — Cancer Cell-State Transitions (85/100)
4. P08 — ecDNA Oncogene Amplification (83/100)

### Phase B Started

**P13 — pLM Failure Analysis**
- [x] Core module: tm_score, contact_precision, OOD split scaffolding, ExperimentLogger
- [x] Unit tests: 6/6 passing
- [x] Data pipeline: 5 protein families × 50 sequences from UniProt REST API (kinases, GPCRs, TFs, immunoglobulins, oxidoreductases)
- [x] ESM-2 650M pilot: model weights cached locally; running per-sequence embedding job in background
- [ ] Results not yet in — CPU inference at ~15 sec/sequence × 125 sequences ≈ 30 min

**P15 — pMHC**
- [x] Core module: IEDB curation, standard pMHC metrics (AUROC, AUPRC, Spearman, F1, MCC), allele-family helper
- [x] IEDB download script — discovered the IEDB full export blocks scripted access (HTTP 403). Fallback documented: NetMHCpan-shipped dataset + per-allele web downloads.

**P10 — Cancer Cell-State Transitions**
- [x] StateTransitionAnalyzer module (KMeans state fitting, transition matrix estimation, regulator scoring via Mann-Whitney)
- [x] Synthetic-data test passing: TF_A (true driver) correctly ranked above TF_B

**P08 — ecDNA**
- [x] AmpliconFeatures dataclass + CNV entropy + BP density + logistic-regression baseline
- [x] Synthetic-data test passing: AUROC = 1.0 on constructed ecDNA vs. chromosomal amplicons

**P11 — Protein Multi-Objective Optimisation**
- [x] NSGA-II runner (pymoo), knee-point detection, 3-objective hypervolume indicator
- [x] HV indicator verified against hand-computed analytic values (0.137, 0.125)

**P12 — Antibody Developability**
- [x] Feature extraction (hydrophobic fraction, CDR-H3 length, deamidation sites, charge density)
- [x] Aggregation/stability/solubility risk scoring with sigmoid combination
- [x] Monotonicity validated on controlled feature inputs

**P14 — Docking False Positives**
- [x] PoseFeatures dataclass, leave-program-out CV, ECE/Brier calibration metrics
- [x] LOPO CV on synthetic signal: AUROC 0.991, F1 0.941

## Code Actually Executed
- All of the above unit/synthetic tests above ran and passed in this session.
- ESM-2 650M loaded from local cache (6.5 s) and ran 50-sequence kinase embedding.

## Errors and Failed Approaches (recorded honestly)
1. **fair-esm 2.0 API drift**: `esm.load("esm2_t6_650M")` (old API) fails; correct API is `esm.pretrained.load_model_and_alphabet("esm2_t33_650M_UR50D")` with `repr_layers=[model.num_layers]` (negative layer indices silently return an empty dict in this version).
2. **CPU memory ceiling**: Batching 50 long kinases at once tried to allocate 22 GB attention tensors; fixed by per-sequence embedding.
3. **IEDB 403**: Scripted download of the full T-cell export is bot-blocked. Fallback documented in DATASET_REGISTER.md.
4. **UniProt REST keyword queries**: "GPCR" and "Antibody" keywords returned 0 hits; fixed with `go:0004930` and `keyword:Immunoglobulin` respectively.
5. **Python 3.14 / complex cube root**: `(-x)**(1/3)` yields complex for negative x; TM-score formula fixed by clamping `d0 = 1.24*(max(L,15)-15)**(1/3) - 1.8`.

## Research Insights (new, from this session)
- Normalised ranking showed P10 (102/120) is the highest-scoring cancer project, stronger than P08 (100/120).
- P04/P05/P10 all scored 102/120 — tied top of their respective clusters; P10 chosen for flagships due to its "leaning biological discovery" label.
- ESM-2 inference speed on CPU (~15 s/seq for 900-residue protein) is the rate-limiting step for P13 at full scale; GPU would be 10-20× faster.

## Limitations
- No real-benchmark evaluation yet (all tests use synthetic data).
- IEDB access requires manual download.
- ESM-2 pilot covers only 125 sequences — a sanity check, not a substitute for the full MMseqs2-clustered OOD benchmark.

## Remaining Tasks (Phase B)
1. Complete ESM-2 pilot embedding → OOD split construction → failure taxonomy
2. P15: NetMHCpan/MHCflurry harness + leave-one-allele-family-out benchmark
3. P10: Real DepMap/TCGA data download and state-transition analysis
4. P08: TCGA WGS feature extraction (requires ~100 GB of BAM files)
5. Figures, reports, reproducibility configs

## Concepts to Learn (Ishaan)
- Why the hypervolume indicator (HV) matters in multi-objective optimisation: it measures the "volume" of objective space dominated by your front. Higher HV = better overall trade-off. See P11 code + tests.
- Why leave-program-out CV is not the same as K-fold CV: K-fold can leak program-specific docking bias; LOPO tests true generalisation.
- ESM-2 `repr_layers` semantics in fair-esm 2.0 (integer layer indices, not negative Python indices).
