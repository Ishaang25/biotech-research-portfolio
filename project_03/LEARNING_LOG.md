# Learning Log - Project 03: Long-Read scRNA-seq for Cell-Type-Specific Isoform Discovery

**Status note:** This project is currently exploratory. The existing
experiment (`scripts/exp03_longread_isoforms.py`) is a synthetic
read-simulation: a toy gene with two isoforms at cell-type-specific
fractions, read as either 100 bp short reads or full-length long reads.
It demonstrates the short-vs-long-read isoform-resolution argument, not a
real dataset result. A completed version would use public PacBio
Iso-Seq / Nanopore single-cell data (e.g. scISO-seq, scLupus), a
splice-aware aligner (minimap2), and isoform quantification across
cell types.

## 1. Why Short Reads Cannot Resolve Isoforms

### Biological motivation
Genes produce multiple **isoforms** (splice variants) by including or
skipping exons, retaining introns, or using alternative promoters or
polyA sites. A cell-type-specific isoform switch (e.g. a neuron-specific
exon) is a compact way for tissues to diversify their proteome without
changing genes. Detecting such switches needs to know which isoform was
made, not just which genes were expressed.

### Mathematical intuition
A short read of length L can span a splice junction of length g only
when L > g. Human exons are typically 100-300 bp; a 100 bp read that
lands inside a single exon carries *zero* information about whether the
flanking intron was spliced. Formally, if a read's support interval
contains no junction, the likelihoods of all isoforms consistent with the
exon overlap are equal, so the read is uninformative about the isoform
choice. Full-length long reads (PacBio HiFi, ONT) span the whole
transcript including junctions, so one read is *diagnostic*: it either
contains the junction signature (intron-retained: yes) or not.

The toy experiment quantifies this: with two cell types at 80/20 isoform
fractions, short reads recover the cell type near chance, full-length
reads near the planted fraction. The gap is the information content of a
junction-spanning read.

### Implementation insight
Real pipelines differ from the toy in two honest ways: (1) long reads
carry errors (ONT especially), so isoform calling needs consensus
clustering of similar reads, not one-read-per-isoform; (2) single-cell
long-read protocols capture far fewer cells than short-read, so
cell-type-specific isoform calls need many cells per type for any
statistical power.

## 2. Cell-Type-Specific Isoform Quantification

### The readout we want
For gene g, isoform j, cell type c: the isoform **usage** fraction

    usage(c, j) = count(c, j) / sum_j count(c, j)

and the switch size between two types, |usage(c1, j) - usage(c2, j)|.
The toy experiment's "recovery accuracy" is a proxy for this: how well
reads identify the isoform they came from, and hence the cell type that
made it.

### How we build it (real version)
1. Align long reads with a splice-aware aligner (minimap2 --splicing-gtf).
2. Cluster reads into isoforms (FLAIR/FLAMES-style, or Isosceles for
   single-cell).
3. Call cell types from matched short-read data or marker genes, then
   compute usage per type.
4. A cell-type-specific isoform is one with a large usage difference
   between types, stable across replicates.

### Statistical subtlety
With few reads per cell, usage estimates are noisy; the classic
correction is to pool reads within a cell-type cluster (as in P01)
before computing usage, and to report a confidence interval, not a
point estimate. Low-abundance isoforms in single cells have the worst
precision - the audit's main published limitation.

## 3. Evaluation Design for a Discovery Benchmark

### What counts as success
1. **Recovery on a known switch**: simulate or use a dataset with a
   ground-truth cell-type-specific isoform; measure whether the pipeline
   finds it (sensitivity) and how far its usage estimate is from truth.
2. **False-invention rate**: fraction of "novel" isoforms that fail
   long-read RT-PCR or database (gnomAD) checks - the precision side.
3. **Cross-platform consistency**: the same switch should be visible on
   PacBio and ONT where both exist, at comparable effect size.

### Anti-leakage
Cell-type labels used to pool reads must come from *independent*
information (matched short-read data or marker genes), never from the
long-read isoform calls themselves - otherwise the benchmark asks "does
the data contain its own answer".

## 4. How We Evaluate This Work

### Success criteria
1. A benchmark of Isosceles / Bambu on public PacBio single-cell data
   with cell-type labels from matched short reads.
2. A quality-scoring framework that down-weights isoform calls with few
   supporting reads or poor cross-replicate stability.
3. A small validated catalog of cell-type-specific isoforms in one
   tissue, checked against GTEx / gnomAD.

### Discussion questions
1. How many cells per type are needed before a usage difference of,
   say, 20% becomes statistically detectable?
2. Which isoform classes (intron-retained, novel start site, alternative
   3' UTR) survive single-cell long-read error rates best?
3. Should a "cell-type-specific isoform" be defined by usage difference
   or by a usage *ratio* (fold change)? What breaks when one cell type
   expresses the gene rarely?
