# Project 13 — ESM-2 Pilot Report (Phase B, Milestone 1)

**Status:** pilot complete on real UniProt sequences. This is a *computational*
result on a 125-sequence sample (5 families × 25) — not a production benchmark.
Production scale (MMseqs2 clustering, full-function prediction task, ESM-2 650M
vs ESM-2 3B) is the next step.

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
- Modules tested without weights: `python -m pytest tests/ -q` (12 tests)

## What is NOT yet done (next, Phase B)

- [ ] MMseqs2-based OOD splits at production identity cutoffs
- [ ] A real function-prediction task (e.g. EC classification) scored against
      the OOD splits, with a simple baseline
- [ ] Failure taxonomy applied to *actual* pLM mis-predictions (needs a
      downstream task to fail on)
- [ ] Failure-predictability AUROC on real task errors, not synthetic ones
- [ ] Statistical uncertainty on the geometry ratios (bootstrap)

## Limitations

- 25 sequences/family is a smoke sample; production needs thousands.
- Mean-pooled embeddings discard residue-level information; contact/structure
  recovery (the harder P13 task) needs residue-level reps.
- K-mer Jaccard is a similarity proxy, not alignment identity; conclusions
  about OOD must be re-checked under MMseqs2.
