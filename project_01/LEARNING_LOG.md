# Learning Log - Project 01: Reference-Free Transcript Discovery in Raw scRNA-seq

**Status note:** This project is currently exploratory. The only experiment
that exists (`scripts/exp01_de_novo_transcripts.py`) is a synthetic
mini-experiment on toy "reads"; its numbers demonstrate the method, not a
biological finding. A completed version would use real FASTQ + a reference
genome + an annotation set, a real aligner (STAR/HISAT2), and a real
assembler (Trinity/rnaSPAdes-class) on the unmapped reads.

## 1. De Novo Transcript Assembly: Building Transcripts Without a Reference

### Biological motivation
Standard scRNA-seq quantification (Cell Ranger, Salmon, kallisto) counts
reads against a reference transcriptome (GENCODE, RefSeq). That reference
is incomplete: it misses novel isoforms, disease-specific transcripts, and
whole transcriptomes of non-model organisms. Reference-free discovery asks:
can we reconstruct transcripts that exist only in the data?

### Mathematical intuition
The core object is the **overlap (De Bruijn) graph**: split every read into
k-mers (substrings of length k); k-mers shared by reads become nodes, and
reads that share k-mers define edges. A **contig** is a path through this
graph; candidate transcripts are contigs not covered by any annotated
transcript. Two quantities govern recoverability:
- **Coverage**: expected reads per transcript = (total reads x read length) / transcript length. A transcript is reconstructable only if its coverage stays above the error/branching threshold of the graph.
- **Novel signature**: a planted transcript is "discoverable" when its k-mer set is not a subset of the k-mers assembled from the known set. That is exactly the control the toy experiment checks: k-mers of the novel transcript absent from the known-only assembly (should be > 0), and absent after adding its reads to the assembly (should drop to ~0).

### Implementation insight
`exp01_de_novo_transcripts.py` simulates short reads of known + one planted
"novel" transcript and compares two k-mer sets. It is a principle
demonstration: a reference-free assembler can surface an unannotated
transcript as a contig. It is not an assembler.

## 2. Single-Cell Sparsity and Cell-Type Pooling

### Why it matters
A typical single cell detects only ~2,000-5,000 genes, vs ~10,000-20,000
in bulk. Per-cell assembly is hopeless: coverage of any single transcript
is far below what a contig assembler needs. That is why the project's
methodological idea is to **pool UMI counts across cell-type clusters**
before assembly: a cluster of thousands of cells of the same type behaves
like a bulk sample of that cell type, with the bonus that cell-type-specific
transcripts stay separated between clusters.

### Mathematical intuition
Pooling M cells multiplies per-transcript coverage by ~M (ignoring
duplicate UMIs and dropouts). If a transcript's per-cell detection
probability is p, the probability it is detected in at least one of M cells
is 1 - (1-p)^M, which rises steeply with M. The trade-off: pooling blurs
rare cell types and can mix transcripts of co-expressed variants, so
pooling should follow the cell-type partition, never the whole dataset.

## 3. Evaluation Design: Simulated Ground Truth

### Why we need it
There is no standard ground-truth benchmark for *novel* transcript
discovery, so the benchmark has to be built. The standard construction:
1. Simulate reads with known transcripts (Splatter, polyester, or ZUMI).
2. Plant a set of "novel" transcripts the simulator's reference lacks.
3. Run the pipeline; measure **recall** (planted transcripts found) and
   **precision** (found contigs that are genuine transcripts) over
   transcript-level matches (a common criterion: >= 90% of exons/length
   overlapping a truth transcript).
4. Add a real-data leg: validate top candidates against a matched
   long-read (PacBio Iso-Seq) sample where possible.

### Anti-leakage
Simulation and evaluation must use the same error model (indel rates,
UMI duplicates, sparsity). A pipeline that "wins" on noise the simulator
did not model is overfit to the simulator, not to biology.

## 4. How We Evaluate This Work

### Success criteria
1. A reproducible benchmark: planted-transcript recall/precision of at
   least two existing assemblers on simulated scRNA-seq.
2. A pooling step that measurably improves sensitivity over per-cell or
   whole-dataset assembly at equal false-positive rate.
3. Long-read or RT-PCR-style validation of a small candidate set.

### Discussion questions
1. How does pool size (cells per cluster) trade off recall against
   false-positive contigs?
2. Which transcripts are *never* recoverable at realistic coverage, and
   can we detect that from the data instead of reporting them?
3. How would the benchmark change if the cell-type partition itself is
   wrong (a wrong clustering fed into the pooler)?
