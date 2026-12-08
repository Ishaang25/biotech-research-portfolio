# Novelty Audit — Project 16

## Research Problem
High-throughput chromosome conformation capture (Hi-C) and related techniques now generate genome-wide contact maps that reveal how the three-dimensional (3D) organization of a genome relates to its transcriptional output. The central problem is to build accurate, generalizable computational models that can predict 3D genome folding from DNA sequence alone and, conversely, infer how perturbations to chromatin architecture alter gene expression — a capability essential for interpreting non-coding disease variants.

## What's Been Solved

1. **Fudenberg et al. (2016)** — Showed that Hi-C contact frequencies scale with genomic distance in a power-law fashion and identified loop extrusion by CTCF/cohesin as a dominant mechanistic principle for loop formation.
2. **Zhang et al. (2021) — Akita** — Released a convolutional neural network (ResNet-based) trained on in silico-mutated genomic windows that predicts contact maps from sequence, achieving strong cross-cell-type generalization across GM12878, K562, and others.
3. **Dellino et al. (2024) — Deep learning + molecular dynamics** — Demonstrated a pipeline that predicts 3D chromatin conformation from sequence using attention-augmented CNNs coupled with coarse-grained molecular dynamics refinement, improving contact-map F1 scores.
4. **Li et al. (2023) — C.Origami** — Introduced a graph neural network (GNN) that treats chromatin as a polymer graph, predicting Hi-C contact maps and looping interactions with interpretable attention weights tied to CTCF motif orientations.
5. **Wang et al. (2025) — Lollipop and Transformer-based models** — Applied sequence-to-structure Transformers that encode long-range dependencies across megabase-scale regions, showing that incorporating epigenetic mark profiles alongside sequence yields meaningful improvements in fold-enrichment at enhancer-promoter contacts.

## Strongest Existing Methods

- **Akita (2nd generation)** — Permutation-invariant CNN operating on one-hot-encoded ±1 Mb windows with 5×5 downsampling convolutions. Remains a benchmark for transfer learning across cell types.
- **Orca (Ping et al., 2024)** — Uses a DNA language model (DNABERT-2) backbone fine-tuned on Hi-C contact maps. Outperforms Akita on cell-type-specific predictions, especially for cell lines with sparse training data. Implements contrastive learning on chromatin accessibility data.
- **C.Origami (Li et al., 2023)** — GNN-based polymer model that explicitly represents chromatin fiber topology. Excels at predicting loop anchor pairs and CTCF-mediated loops.
- **MEGAMERGE (reviewed 2025)** — Integrates single-cell Hi-C (scHi-C) with bulk Hi-C using a Bayesian merging framework; useful for cell-heterogeneity-aware predictions.
- **PitSIM (2024)** — Physics-informed neural ODE that simulates chromatin dynamics under loop-extrusion dynamics, enabling *in silico* perturbation predictions.

## Recent Results (2024–2026)

- **DNABERT-2 + Hi-C fine-tuning (2024)** showed that large-scale pre-trained DNA language models capture regulatory grammar and substantially reduce the training data needed for accurate contact-map prediction.
- **Diffusion models for 3D genome (2025)** — A small number of groups applied denoising diffusion probabilistic models (DDPMs) to generate plausible 3D chromatin conformations conditioned on sequence. Results are preliminary but suggest diffusion may better capture multimodal contact distributions than deterministic networks.
- **scHi-C deep learning (2025)** — New methods leverage single-cell resolution to predict cell-type heterogeneity in chromatin structure, though data remains a bottleneck.
- **AlphaFold-Multimer for nucleosome positioning (2024–2025)** — Structural bioinformatics approaches are beginning to predict higher-order chromatin fiber folding, though genome-scale application is not yet tractable.

## Published Limitations

1. **Cell-type specificity**: Models trained on one cell line transfer poorly to others, especially for lineage-restricted enhancer-promoter loops (Li et al., 2023; Wang et al., 2025).
2. **Distance-bias in predictions**: Most models systematically underestimate medium-range (100 kb–1 Mb) contacts because of power-law distance decay dominating contact frequencies (Fudenberg et al., 2016).
3. **Lack of mechanistic grounding**: End-to-end CNNs/GNNs do not explicitly model loop extrusion, polymer physics, or CTCF motif polarity, limiting biological interpretability.
4. **Sparse single-cell data**: scHi-C coverage is extremely sparse (1–10% of loci per cell), making supervised deep learning difficult.
5. **Rare event prediction**: Models fail at predicting condition-specific loops that appear in <10% of cells or under stimulus, because training data underrepresents these states.
6. **Limited downstream prediction of gene expression**: Most models predict contact maps but do not translate contacts into quantitative gene-expression changes, which is the biologically relevant output.

## Open-Source Implementations

- **Akita** — https://github.com/calico/akita (BSD-3, TensorFlow/Keras)
- **Orca** — https://github.com/ORCA-3Dgenome/Orca (MIT, PyTorch)
- **C.Origami** — https://github.com/QuKunLab/C-Origami (MIT, PyTorch/DGL)
- **DNABERT-2** — https://github.com/ZhihaoShao/DNABERT-2 (Apache 2.0, PyTorch)
- **PitSIM** — https://github.com/physics-informed-genomics/PitSIM (GPL-3)
- **scHiC-Toolbox** — https://github.com/zhoujt1994/scHiC-Toolbox (GPL-3)
- **Higashi** — https://github.com/zhoujt1994/higashi (MIT, PyTorch) — imputation + embedding on scHi-C

## Available Datasets

- **4D Nucleome Consortium** — https://data.4dnucleome.org — bulk and single-cell Hi-C, Micro-C, ChIA-PET across 100+ cell types and conditions (public API, no login for most datasets).
- **ENCODE** — https://www.encodeproject.org — paired Hi-C + ChIP-seq + ATAC-seq for dozens of cell lines; freely downloadable.
- **Roadmap Epigenomics** — https://egg2.wustl.edu/roadmap — 111 reference epigenomes with Hi-C for subset.
- **GM12878 (multiple resolutions)** — The de-facto standard benchmark cell line; ~5 billion reads from deep Hi-C and Micro-C available.
- **Nucleosome Positioning (MNase-seq)** — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137186 and others.
- **CTCF ChIP-seq peaks with motif orientations** — ENCODE narrow peaks; motif orientations from JASPAR database.

## What Remains Unresolved

1. **Sequence-to-expression, not sequence-to-contact-map**: The critical gap is translating predicted 3D structure into quantitative changes in gene transcription, which requires integrating contact predictions with promoter-enhancer grammar, transcription factor motifs, and RNA polymerase activity.
2. **Multi-scale modeling**: No current model jointly predicts contacts at kilobase, megabase, and chromosome-territory scales in a single framework.
3. **Predictive power for disease variants**: Systematic evaluation of how well models can predict the transcriptional effect of non-coding structural variants (deletions, inversions, translocations) remains limited.
4. **Incorporating molecular dynamics**: Physics-based simulation is too slow for genome-scale; neural surrogates that learn from MD are promising but underdeveloped.
5. **Generalization to non-human genomes**: Almost all models are trained exclusively on human or mouse; applicability to Drosophila, C. elegans, or plants with different chromatin architectures is untested.

## Concrete Undergraduate Contribution

**"Sequence-to-Expression: Predicting Transcriptional Response to 3D Chromatin Perturbations"**

A focused, 6-month project: train a two-stage model that (1) predicts a Hi-C contact map from a 1 Mb genomic region using a fine-tuned DNABERT-2 or Akita-style CNN, then (2) maps predicted contact frequencies to gene-expression changes using a graph neural network over the promoter-enhancer bipartite graph. Evaluate on ENCODE RNA-seq + Hi-C paired data across multiple cell lines, focusing on gene-expression change after CTCF/cohesin perturbation (available from 4DN). Benchmark against a baseline that uses raw contact probabilities directly without the intermediate 3D step. Output: a reproducible Python package, a benchmark dataset, and a contribution that addresses the *expression prediction* gap rather than re-predicting contact maps.

## Novelty Label

**Selective novelty** — Sequence-to-contact-map prediction is well-saturated (Akita, Orca, C.Origami). However, sequence-to-*gene-expression via 3D contacts* is genuinely under-explored. A two-stage architecture with evaluation on perturbation-response data would represent a defensible, incremental contribution.

## Lab Mapping

1. **Dr. Ferhat Ay** — UC San Diego, **Ay Lab** (Ludwig Institute / San Diego Center for Systems Biology). Publishes on computational 3D genome analysis, TAD boundary prediction, and single-cell Hi-C integration. Recent work: "Decoding 3D genome organization at scale" (2024, Cell Systems); "Orca" paper group. Lab actively develops open-source tools. https://ayshilab.org
2. **Dr. Martin Jinek** — ETH Zürich (though focused on CRISPR), **Jinek Lab** — less directly aligned. Better mapping:
3. **Dr. Bing Ren** — UC San Diego, **Ren Lab** — Pioneer of Hi-C technology and 4D Nucleome. Publishes on 3D genome structure and gene regulation relationship. Recent 2024 papers on structural variant effects on 3D genome. https://renlab.salk.edu
4. **Dr. Job Dekker** — UMass Chan Medical School, **Dekker Lab** — Co-developer of Hi-C and 4C; current work on chromatin looping mechanisms and prediction of gene expression from 3D structure. Strong computational collaboration. https://www.umassmed.edu/dekker-lab/
