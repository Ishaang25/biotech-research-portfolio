# Learning Log - Project 08: ecDNA Copy-Number and Amplicon Detection

**Data-access note (stated plainly, not assumed):** The real-data path
(GDC/TCGA copy-number `.seg` files) is **blocked in this environment** -
the TCGA SEG files are controlled-access and the GDC filtered-query API
returned errors; FISH-validated ecDNA labels (from AmpliconClassifier /
eDyNAmiC) are not bulk-downloadable. The pipeline is therefore
validated on a **clearly-labeled synthetic** amplicon set (60 ecDNA /
60 linear, seed 42); the AUROC/accuracy/F1 printed there are a
pipeline sanity check, *not* evidence the detector works on real ecDNA.
The real loader and `.seg` parser are in place and would run the moment
access is available.

## 1. ecDNA vs Linear Amplification: What Distinguishes Them

### Biological motivation
Extrachromosomal DNA (ecDNA) are circular, non-integrated DNA
molecules carrying amplified oncogenes. They inherit non-Mendelian
(unequal) copies across mitosis, so a tumor's ecDNA burden and the
genes on it are highly heterogeneous between cells - a major driver of
rapid adaptation to therapy. Linear chromosomal amplification, by
contrast, is a fixed genomic segment replicated together. The
detection problem: given standard WGS output (copy-number segments +
breakpoints), classify an amplicon as ecDNA-like vs linear.

### Mathematical intuition
Copy-number profiles are represented as **segments**: a list of
(chrom, start, end, log2_ratio) tuples, where log2_ratio = log2 of the
read-depth ratio to a diploid baseline. An **amplified candidate
region** is a segment with log2_ratio >= ~1.0 (doubled or more) and
size >= ~100 kb. Two derived features do the separating work:
- **CNV entropy**: the Shannon entropy of the copy-number distribution
  *within* the amplicon's genomic footprint. ecDNA carries subclonal
  copy-number variation cell-to-cell, so the local CN distribution is
  multimodal -> high entropy; a clonal linear amplification is nearly
  uniform -> low entropy.
- **Breakpoint density**: structural break points (rearrangement
  anchors) per megabase inside the region. ecDNA is built of
  rearranged fragments, so a high BP density per Mb is a structural
  signature of it; a clean chromosomal amplification has few.
Together with B-allele-frequency oscillation and circularity indicators
(from SV data), these form the feature vector the classifier consumes.

## 2. Feature Entropy, Formally

### Definition
For an amplicon, partition its footprint into CN segments
(start_j, end_j, log2ratio_j). The length-normalized copy-number
distribution is p_j = (end_j - start_j) / total, and the **CNV
entropy** is the Shannon entropy:
    H = - sum_j p_j * log2(p_j)
H ranges from 0 (one CN value across the whole region - perfectly
clonal) to log2(n_segments) (all CN values equally frequent -
maximally heterogeneous). The implementation guards p = 0 with a
log2(p + 1e-12) floor.

### Breakpoint density
    BPdensity = n_breakpoints / max((end - start) / 1e6, 1e-3)
breaks per megabase; the floor prevents divide-by-zero on tiny
regions.

### Implementation insight
`src/ecdna_features.py` keeps these as *pure functions* over
plain-list inputs (segments, breakpoint positions) so they can be
unit-tested without any genomic file. `AmpliconFeatures` carries the
full 9-dim vector plus an explicit `is_ecdna: Optional[bool] = None`
field: **no label is invented** - real `.seg`-derived features keep the
label as None until FISH-validated ecDNA labels exist, and the
classifier is only ever run where labels are present.

## 3. The Baseline Classifier and Why It Is Only a Baseline

### How it works
`train_baseline_logreg` does a stratified 80/20 split on
`is_ecdna`, fits an L2-regularized logistic regression on the feature
vector, and reports AUROC, accuracy, and F1 on the held-out 20%.
Logistic regression is deliberately the *weakest reasonable* model:
linear, calibrated, inspectable. It establishes the coordinate system
against which a stronger model (gradient boosting, a small network)
must be compared - a strong-model-only report would hide whether the
*features* carry the signal at all.

### The anti-leakage point
The synthetic set is built with **deliberately overlapping** ecDNA and
linear signatures (high vs low CNV entropy, BP density, BFB count,
circularity), so the baseline's good AUROC is a sanity check that the
pipeline, not the difficulty, is what is under test. On real data the
overlaps are unknown - repeats and mapping bias create false B-allele
oscillations; the audit lists high false-positive rate as the field's
core limitation, and a real-data AUROC must be compared against
FISH-validated labels, not against the feature overlap we chose.

## 4. How We Evaluate This Work

### Success criteria
1. A real-data pull that runs the moment GDC/label access opens:
   the `.seg` parser, feature extraction, and classifier are wired,
   so only the download is gated.
2. FISH-validated ecDNA labels (AmpliconClassifier / eDyNAmiC,
   manually curated) as the ground truth, not the synthetic signature.
3. A non-linear baseline (gradient boosting) plus a cross-cancer-type
   generalization check (train on one panel, test on another) before
   any "the detector works" claim.

### Discussion questions
1. Which single feature (CNV entropy vs BP density vs BFB oscillation)
   carries most of the ecDNA signal - and does that change by cancer
   type?
2. Is high CNV entropy inside an amplicon always ecDNA, or can
   subclonal chromosomal amplification mimic it?
3. What would a negative control look like: a set of amplicons with
   known linear origin, and how would we know the classifier is
   separating biology from artifact?

## 5. Execution log - real TCGA-BRCA ASCAT .seg (2026-07-16)

- User-supplied 2257 GDC ASCAT `.seg` files (`data/seg_files/`, gitignored).
- ASCAT schema is absolute-integer copy number (`chr7`, 7 TAB columns),
  NOT log2_ratio - required a dedicated `parse_ascate_seg` rather than
  reusing the BCF/CNV loader. Two traps caught: (a) the parser's
  `isinstance(path_or_text, str)` gate silently parses zero rows when
  handed a `pathlib.Path`; (b) `chr7` vs `7` prefix mismatch means
  oncogene-overlap counts stay at zero unless both sides are
  normalized through `_norm`.
- Amplicon call is a documented constant (CN>=4 & size>=100kb), not a
  discovered threshold; SV features (BFB, circularity, ATAC, H3K9ac)
  are set to 0, and `is_ecdna` is None for every real row because
  FISH labels are unavailable. Consequently the synthetic labeled AUROC
  0.993 remains the ONLY labeled result - no real-data AUROC is
  claimed.
- Output: `results/real_seg_summary.json` (2127/2257 files with
  amplicon, 140,865 amplicons; CN mean 6.57 / median 5 / p90 11;
  entropy 1.51/1.52/2.40 bits; MYC 1258, EGFR 818, CDK4 808,
  AURKA 606, ERBB2 597, CCND1 482; top focal region
  chr17:39193402-39325139, CN ~8.6). 4 new tests; suite 13/13.
- Remaining honest ceiling: FISH-validated ecDNA labels would have to
  be curated manually per sample - not bulk-downloadable.
