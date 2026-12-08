# Novelty Audit — Project 01
## Reference-Free Discovery of Unannotated Transcripts in Raw scRNA-seq Data

---

### Research Problem

Current scRNA-seq annotation pipelines rely on reference transcriptomes (GENCODE, RefSeq) that are incomplete—particularly for non-model organisms, disease states, and novel alternative splicing events. This project aims to build a reference-free pipeline that discovers novel transcripts directly from raw scRNA-seq reads or alignments, using de novo assembly combined with single-cell-aware filtering, enabling transcript discovery without any prior gene annotation.

---

### What's Been Solved

1. **Trans-ABySS / Oases** — Trans-ABySS (2010) and Oases (2012) pioneered de novo transcriptome assembly from bulk RNA-seq, but operate at the sample level, not single-cell resolution.
2. **StringTie / Scallop** — Reference-guided transcript assemblers for bulk RNA-seq (Pertea et al., 2015; Shao & Kingsford, 2017). Scallop2 improved accuracy but requires a reference genome.
3. **scisoftgen / single-cell deconvolution tools** — Multiple recent works have tackled isoform quantification in scRNA-seq (Soneson et al., 2021; Anavy et al., 2023), but most still require a reference.
4. **rnaSPAdes / metaspades** — SPAdes-based de novo assemblers handle single-cell sequencing data with higher error rates (Bushmanova et al., 2019) but are designed for microbial/meta-transcriptomics, not eukaryotic scRNA-seq.
5. **Cell Ranger + Barcoded-based UMI deduplication** — 10x Genomics pipelines handle the technical noise of scRNA-seq but depend entirely on reference-based gene annotation.

---

### Strongest Existing Methods

| Tool | Approach | Benchmark |
|------|----------|-----------|
| **rnaSPAdes** | De novo assembly for single-cell RNA-seq | Works for microbial, less validated for mammalian |
| **StringTie2** | Reference-guided transcript assembly | dRNA-seq benchmark, TRANSCRIPT level |
| **Scallop2** | Reference-guided, graph-based | High sensitivity/specificity in bulk |
| **FlipFlop** | Deconvolution-based de novo | RNA-seq benchmark |
| **Bambu** (Bioconductor) | Reference-guided + novel transcript discovery in long-read RNA-seq | Available via Bioconductor |
| **Splaice** (Bioconductor) | Reference-guided isoform quantification | Supports novel events |

**Key benchmarks**: TALON (ref-based evaluation), RNA-seq simulators (Polyester, RSEM), ground-truth datasets like scNT-seq.

---

### Recent Results (2024–2026)

- **Bambu** (Kamp, Gupta et al. 2023, extended 2024) — Novel transcript discovery from long-read bulk RNA-seq with Bioconductor release. Not single-cell specific but closest related tool.
- **Splaice** (2024) — Extended for long-read single-cell isoform detection.
- **NanoNOMe** (2024) — Nanopore methylation + transcript discovery approach.
- **rnaSPAdes v3** updates (2024) — Improved handling of high-error nanopore reads.
- **scCobra** (2024, bioRxiv) — Reference-free cell type annotation using gene regulatory networks, not transcript assembly.
- **CATS** (2023/2024) — Reference-free annotation tool for single-cell ATAC, not RNA-seq.

---

### Published Limitations

- **Sensitivity vs. specificity tradeoff**: De novo assemblers produce many false positives in noisy single-cell data (low UMI counts, high dropout). Oases-based methods produce >50% false-positive transcripts in benchmarks.
- **Computational cost**: De novo assembly of thousands of cells is extremely resource-intensive.
- **Reference bias**: Even "reference-free" methods often implicitly use genome aligners that prefer annotated regions.
- **Validation gap**: Most novel transcripts from scRNA-seq de novo assembly lack experimental validation (RT-PCR, long-read confirmation).
- **Single-cell sparsity**: Median 2,000–5,000 detected genes per cell vs. 10,000–20,000 in bulk makes transcript assembly nearly impossible per-cell.

---

### Open-Source Implementations

- **Bambu** (GitHub: https://github.com/GoekeLab/bambu / Bioconductor) — Python/R, novel transcript discovery
- **rnaSPAdes** (GitHub: https://github.com/ablab/spades) — C++, de novo assembly
- **Oases** (https://www.ebi.ac.uk/~zerbino/oases/) — C++
- **StringTie** (https://ccb.jhu.edu/software/stringtie/) — C
- **Scallop2** (https://github.com/Kingsford-Group/scallop) — C++
- **Splaice** (Bioconductor) — R
- **Flair** (GitHub: https://github.com/BrooksLabUCSC/flair) — Long-read transcript discovery

---

### Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **scNT-seq** | Simultaneous scRNA-seq + scATAC-seq, 10k+ mouse brain cells | GEO GSE126478 |
| **scRNA-seq from Adam et al. 2017** | 1,000+ mouse embryonic cells | https://www.nature.com/articles/s41586-019-0965 |
| **10x Mouse Brain (v3)** | Benchmark dataset widely used for annotation tools | 10x Genomics |
| **scNMT-seq** (Clark et al. 2018) | scRNA-seq + scBS-seq + scATAC-seq | GEO GSE109262 |
| **HCA datasets** | Multiple tissues, publicly accessible | https://data.humancellatlas.org/ |
| **Mouse Cell Atlas** | 100+ tissues, well-annotated | http://bis.zju.edu.cn/MCA/ |
| **Simulated scRNA-seq** | Generated with Splatter, polyester, or ZUMI for benchmarks | R/Bioconductor |

---

### What Remains Unresolved

1. No reference-free de novo transcript assembler specifically designed for the extreme sparsity of scRNA-seq.
2. No systematic benchmarking of reference-free transcript discovery in single-cell data.
3. Integration of short-read and long-read single-cell data for novel transcript validation is underdeveloped.
4. No standard ground-truth evaluation dataset for novel transcript discovery in single cells.
5. Cell-type-specific novel transcript patterns across tissues have not been systematically catalogued.

---

### Concrete Undergraduate Contribution

A focused undergraduate project could (1) benchmark existing de novo assemblers (rnaSPAdes, Oases, StringTie in "de novo" mode) on simulated scRNA-seq data generated with known ground-truth transcripts using Splatter + polyester, (2) implement a lightweight cell-barcode-aware pre-filtering step that pools UMI counts across cell-type clusters before assembly to overcome single-cell sparsity, and (3) validate candidate novel transcripts on a public long-read dataset (PacBio Iso-Seq matched samples). This would produce a reproducible benchmark of ~8–12 weeks, a usable software artifact (Python/R package), and a benchmarking paper contribution.

---

### Novelty Label

**Potential methodological contribution**

Rationale: The core problem (reference-free transcript discovery in scRNA-seq) is established, but no tool is purpose-built for single-cell sparsity and cell-barcode structure. A pooled-cell-type assembly approach with rigorous benchmarking on simulated + real data would constitute a methodological contribution.

---

### Lab Mapping

1. **Prof. Rahul Satija** — New York University / NYU Grossman School of Medicine, Satija Lab. Seminal work on single-cell annotation (Seurat), integration, and cell-type discovery. Recent papers on scRNA-seq analysis frameworks. Aligned: Prof. Satija's group works on the foundational problems of single-cell data interpretation and has expressed interest in methods that reduce reference dependence.

2. **Prof. Cole Trapnell** — University of Washington, Trapnell Lab. Developed Monocle, stringtie, and numerous single-cell and transcript assembly methods. Recent work on RNA velocity and scRNA-seq trajectory analysis. Aligned: Prof. Trapnell's group has a long track record in transcriptome assembly and single-cell methods development.

3. **Prof. Barbara Treutlein** — ETH Zurich / D-BSSE, Treutlein Lab. Pioneering work on single-cell spatial transcriptomics, organoid development, and cell atlas construction. Recent Nature papers on human brain cell atlases using scRNA-seq + spatial data. Aligned: Prof. Treutlein's group produces high-quality single-cell data and develops methods for cell-type characterization that would benefit from reference-free transcript discovery.
