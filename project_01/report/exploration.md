# P01 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory data-exploration + one small reproducible experiment.
Not a finished result; nothing here should be read as a validated finding.

## Research question
Can we detect *de-novo* (non-canonical) transcripts from RNA-seq reads that do
not map to the reference annotation, and characterise their abundance?

## What exists
- `scripts/exp01_de_novo_transcripts.py` — a synthetic mini-experiment that
  plants a few de-novo transcripts into reads, maps the bulk against the
  "reference" set, and flags the unassigned reads as candidate de-novo
  transcripts. Measures recall/precision of the candidate call.

## Honest status
- **Synthetic data only.** No real RNA-seq, no real de-novo calls.
- The experiment demonstrates the *method* (read-pair / unmapped-read
  scaffolding), not a biological discovery.
- A real version needs: raw RNA-seq (FASTQ) + a reference genome + an
  annotation set, a mapper (STAR/HISAT2), and de-novo assembly
  (Trinity/CPC) on the unmapped reads, with a quantitative threshold for
  candidate transcripts.

## Do not
- Do not cite the recall/precision numbers as a result on real data.
- Do not label this project complete or validated.
