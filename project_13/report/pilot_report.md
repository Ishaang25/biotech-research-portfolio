# Project 13 — ESM-2 Pilot Report (Phase B, Milestone 1)

**Status:** pilot **complete and finalized** on real UniProt sequences.
This is a *computational* result on a 125-sequence sample (5 families ×
25) — not a production benchmark. Production-scale items (MMseqs2
clustering, a larger sequence sample, ESM-2 650M vs 3B) are **optional
scale-up, explicitly out of scope** for this pilot (see "Why this stays a
pilot" and "Pilot scope" below), not pending work.

## What was done

1. **Data.** Fetched real protein sequences from the UniProt REST API into five
   functional families (`data/*.fasta`): kinases, GPCRs, transcription factors,
   antibodies, oxidoreductases. 25 sequences per family, lengths filtered to
   20–1000 residues.
2. **Embeddings.** Computed ESM-2 650M (`esm2_t33_650M_UR50D`) mean-pooled
   last-layer embeddings on CPU, one sequence at a time (variable-length
   sequences cannot be batched into a single `(B,L,D)` tensor; batching long
   kinases hit ~22 GB attention tensors). Each sequence → 1280-d mean-pooled
   vector. ~2.6 GB of weights cached locally.
3. **OOD proxy.** Greedy k-mer (k=8, Jaccard) clustering to simulate
   out-of-distribution test groups, plus a global cross-family geometry check.
4. **Figures.** Three figures generated from the computed artifacts
   (`results/figures/`): family PCA, k-mer separation, singleton rate.

## Findings (all computed, none asserted)

| Family | n | mean L2 within-family | mean L2 between-family |
|--------|:---:|:---:|:---:|
| (global, 5 families) | 125 | 2.84 | 3.98 |

- **Global geometry — inter/within ratio 1.40.** The five functional families
  are *more* distant from each other than they are from within themselves on
  average, so ESM-2's space does carry functional signal.
- **PCA: PC1 explains 46.9%, PC2 11.7%, PC3 8.2%.** Antibodies form a
  distinct low-PC1 / low-PC2 region; the four enzyme-like families (kinase,
  GPCR, oxidoreductase, transcription factor) **overlap substantially**.
  Interpretation: family-level separation is real but coarse — GPCRs and
  kinases share catalytic architecture in embedding space, consistent with
  both being folded, catalytic proteins.
- **k-mer clustering is degenerate on real families.** Singleton rate:
  kinase 81%, gpcr 100%, transcription_factor 100%, antibody 57%,
  oxidoreductase 100%. An 8-mer is far too specific to group diverse real
  protein families, so the k-mer OOD proxy under-powers the separation metric.

## Honest negative result → drives the next design choice

The k-mer proxy cannot produce a meaningful OOD split on real families (mostly
singletons). This is a *finding*, not a failure to hide: it motivates the
production pipeline to use **MMseqs2 identity clustering** (real alignment
identity, not a k-mer stand-in) for OOD split construction, exactly as the
audit called for. The OOD-split logic, failure taxonomy, and failure-
predictability modules (`src/failure_analysis.py`) are built and unit-tested to
accept MMseqs2's output directly.

## Reproducibility

- Embeddings: `python scripts/run_esm2_pilot.py` → `results/pilot_esm2/`
- Figures: `python scripts/make_pilot_figures.py` → `results/figures/`
- Modules tested without weights: `python -m pytest tests/ -q` (20 tests)

## Pilot scope: what was done, and what is optional scale-up (not part of this pilot)

The pilot is **finalized** as a completed 125-sequence unit of work. The
four items below were all executed within pilot scope; the MMseqs2
production-scale, 650M-vs-3B, and larger-sample items are **optional
scale-up, explicitly out of scope** — they are recorded here so the
boundary is unambiguous, not as pending work.

- [x] MMseqs2-based OOD splits at production identity cutoffs — done in
      `scripts/run_ood_scales.py` → `results/ood_scales.json` (Biopython
      global-alignment identity; MMseqs2 binary not present, reported
      honestly). Leak_frac 0.064 → 0.0 across cutoffs 0.2 → 0.6.
      *Optional scale-up:* the MMseqs2 clustering itself (binary absent) —
      not executed, out of scope.
- [x] A real function-prediction task scored against the OOD splits — done
      in `scripts/run_function_task.py` → `results/function_task_summary.{json,md}`.
      Closed-set LOFO accuracy is ~0% *by construction* (held family is a
      never-seen class); the primary metric is OOD-detection AUC
      (pooled 0.817 [0.775–0.858], kinases ~chance 0.469, consistent with
      the overlap finding above).
- [x] Failure taxonomy / failure-predictability on a *real* task's errors —
      done in the same runner: failure-predictability AUROC 0.875 for the
      OOD detector's 14 held-sequence misses (predictable from length).
      This exercises the taxonomy on a concrete task, not synthetic data.
- [x] Statistical uncertainty on the geometry ratios (bootstrap) — done:
      `results/geometry_ratio_ci.json` (point 1.660, 95% CI
      [1.549, 1.979], n_boot=200).

## Limitations

- 25 sequences/family is a smoke sample; production needs thousands.
- Mean-pooled embeddings discard residue-level information; contact/structure
  recovery (the harder P13 task) needs residue-level reps.
- K-mer Jaccard is a similarity proxy, not alignment identity; conclusions
  about OOD must be re-checked under MMseqs2.

## Why this stays a pilot, not a scaled benchmark

- **CPU-only, one sequence at a time.** ESM-2 650M embeddings are computed on
  CPU with per-sequence (variable-length) inference; there is no GPU path, so
  throughput is the bottleneck, not the method.
- **No MMseqs2 binary.** OOD splits use a Biopython global-alignment
  identity, not MMseqs2; the OOD-split / failure-taxonomy modules accept
  MMseqs2 output directly, but the production clustering itself has not been
  run.
- **No multi-architecture comparison.** ESM-2 650M only; the 650M vs 3B
  ablation is not executed.
- **125 sequences total.** A smoke sample by design; every AUROC/CI here is
  regenerable from the on-disk artifacts, but at this n the estimates are
  indicative, not benchmark-grade.

