# P03 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Can full-length long reads (PacBio/ONT) resolve a cell-type-specific isoform
that short reads cannot, and quantify the isoform switch?

## What exists
- `scripts/exp03_longread_isoforms.py` — a read-simulation mini-experiment.
  A gene has two isoforms (spliced vs intron-retained) at cell-type-specific
  fractions. A short read (100 bp) that lands inside an exon is
  uninformative about the ~300 bp junction; a full-length long read spanning
  the junction is diagnostic. Measures each read type's accuracy at
  recovering the cell-type-specific isoform.

## Honest status
- **Synthetic read simulation only.** No real PacBio/ONT data, no real
  isoform calls.
- Demonstrates the *short-vs-long-read isoform-resolution argument*, not a
  biological finding.
- A real version needs: genuine long-read single-cell/cell-type transcript
  data + a splice-junction caller (e.g. minimap2 + a splice-aware aligner)
  + isoform quantification across cell types.

## Do not
- Do not present the recovery accuracies as a real dataset's result.
- Do not label this complete.
