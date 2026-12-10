# Project 08 — ecDNA Amplicon Feature Extraction (Flagship, 83/100)

**Domain**: copy-number / extrachromosomal DNA (ecDNA) · **Tier**: flagship
**Data**: 2,257 real TCGA-BRCA GDC ASCAT 7-column `.seg` files (user-
supplied, gitignored at `data/seg_files/`) + a clearly-labeled synthetic
baseline.

## What was executed
- **Real-data feature extraction** (not a detector): 2,257 `.seg` files
  grouped by embedded GDC aliquot UUID = **1,214 samples** (1,043 two-file
  ascat2+ascat3 pairs, 171 single-file); **1,188/1,214 (97.9%)** carry ≥1
  candidate amplicon (CN≥4 & size≥100 kb); 138,420 sample-level amplicons
  (file-level 140,865 kept for audit). Assembly **resolved from the data as
  GRCh38**; CN scale verified `Copy_Number == Major + Minor` on
  342,778/342,778 rows.
- **Synthetic baseline only** for the labeled reference: logistic baseline
  AUROC 0.993 on a deliberately-overlapping signature — a pipeline-sanity
  check, **not** a real-ecDNA claim.

## Honest scope (do not overclaim)
- No FISH/long-read ground-truth labels → `is_ecdna=None` for every real
  amplicon and **no real-data labeled AUROC is claimed.** The valid state is:
  *real-data feature extraction and reproducibility complete; supervised ecDNA
  validation externally blocked* (pending FISH/long-read labels). A precise
  FISH-label data-access protocol (UUID-keyed stratified split, AUROC +
  bootstrap CI) is written in `report/p08_report.md`.

## Reproduce
```bash
cd project_08
python -m pytest tests/ -q            # 13 tests
python src/ecdna_pipeline.py          # GDC attempt (logged) + synthetic baseline
python scripts/make_p08_figures.py    # -> results/cc08_figs/
python scripts/run_real_seg.py        # -> results/real_seg_summary.json (file-level, audit)
python scripts/run_real_seg_sample.py  # -> results/real_seg_sample_summary.json (sample-level, primary)
```
(needs numpy, pandas, scipy, scikit-learn, matplotlib; real-data runs need
`data/seg_files/` on disk.)

## Read first
`report/p08_report.md` (full report incl. the 2026-07-16 unblock + 2026-12-09
sample-level/GRCh38/label-access sections), `novelty_audit.md`, `scoring.md`.
