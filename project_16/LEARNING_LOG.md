# Learning Log - Project 16: 3D Genome Organisation and Gene Regulation

This project is currently **exploratory**: one small synthetic experiment
(`scripts/exp16_3d_genome.py`), no real Hi-C data. The protocol below is
what a completed version would do; the synthetic numbers are demonstrations
of the method, not findings on a real genome.

## 1. Hi-C contact maps: folding the genome into measurable 3D

### Biological motivation
DNA is packaged into a crowded nucleus. Genes find their enhancers,
silencers, and chromatin-modifying factors by 3D proximity, so the folding
pattern of the genome (which megabase-scale regions sit close together)
is a direct determinant of gene regulation and a major explanation for
disease variants in non-coding DNA. Hi-C (high-throughput chromosome
conformation capture) makes folding measurable genome-wide.

### Mathematical intuition
A Hi-C experiment yields a symmetric matrix M where M[i,j] = number of
cross-linked contacts between bin i and bin j. Three structural signatures
appear in the matrix:
- **Distance decay**: M[i,j] falls roughly as a power law in genomic
  distance |i-j| - chromatin is a polymer, and close loci meet more often.
- **TAD blocks** (topologically associating domains): squares of elevated
  contact frequency along the diagonal, bounded by insulators (CTCF
  sites). The insulator *suppresses* cross-block contacts.
- **Compartments** (A/B): checkerboard pattern - active ("A") chromatin
  prefers to contact other A chromatin over B, even at distance.

### Implementation insight
The pilot plants both signatures into a synthetic matrix: exponential
distance decay, an A/B compartment term (0.9 active vs 0.4 inert contact
affinity), and a boundary multiplier (0.2x across the insulator). Recovery
is then measured two ways: the across-boundary vs within-block contact
ratio (does the insulator show up?), and the correlation between each bin's
row-sum and the planted compartment label (is the compartment linearly
readable out of the matrix?).

## 2. TADs and compartments: the two main folding features

### TADs and their insulators
A TAD is a genomic interval whose internal contact frequency is high and
whose boundary contact frequency is low. Mechanistically, boundaries form
where CTCF binds in opposing orientations and cohesin-mediated **loop
extrusion** stalls at them. Deleting an insulator in the wet lab fuses the
adjacent TADs - the experimental signature that makes TAD boundary
prediction biologically meaningful.

### Compartments
Compartment A (open, active, gene-rich) and B (closed, inactive) are
read off a real contact matrix by eigendecomposition: the sign of the
first eigenvector of the normalised (distance-corrected) matrix separates
the two. The pilot uses the cheap row-sum surrogate instead of a full
eigendecomposition, and that is stated plainly.

## 3. Folding from sequence: the prediction question

### Why it matters
A contact map is a measurement; the harder problem is **predicting it from
sequence alone** - which is what makes it useful for interpreting non-coding
variants we have not measured. Sequence encodes regulatory grammar
(CTCF motif orientation, DNA shape, CpG content) that the 3D structure
implements.

### How a completed version would build it
1. Sequence window (a few megabases, one-hot or k-mer encoded).
2. A CNN/transformer sequence-to-map predictor (the Akita-style baseline)
   outputs the contact matrix.
3. Evaluation: distance-stratified precision/recall on real contact
   counts, held out across chromosomes so no genomic position leaks.
4. The extension this project targets: a second stage that maps predicted
   contacts to predicted expression change (graph over a
   promoter-enhancer bipartite graph), evaluated against measured
   perturbation responses - the sequence-to-*expression* gap, which is
   less saturated than sequence-to-contact prediction.

## 4. How we evaluate this work

### Success criteria
1. A planted insulator is recovered from the synthetic matrix's block
   structure (across-boundary contacts strongly suppressed).
2. A linear readout recovers the planted compartment label from row sums.
3. Real-data stage: held-out chromosomes, distance-stratified metrics,
   and cross-cell-type transfer reported.

### Discussion questions
1. How much of the contact map is "generic polymer physics" (distance
   decay) versus sequence-specific signal, and how should a predictor
   separate the two?
2. If TAD boundaries are predictable from CTCF motif orientation, how much
   does cell-type-specific chromatin state change the boundary list?
3. Can an expression delta be predicted from the *difference* in contact
   maps between two perturbations, or does the model need absolute
   structure?
