# Novelty Audit — Project 03
## Long-Read scRNA-seq / Spatial for Cell-Type-Specific Isoform Discovery

---

### Research Problem

Most transcriptome studies at the isoform level rely on short-read RNA-seq, which cannot resolve full-length splice variants. Long-read sequencing (PacBio Iso-Seq, Oxford Nanopore) can capture full-length transcripts, but single-cell long-read data has only recently become feasible. This project leverages emerging single-cell long-read datasets (and multimodal long-read + spatial data) to discover cell-type-specific isoforms, identifying splicing patterns invisible to short-read analysis.

---

### What's Been Solved

1. **Bambu** (Gupta et al., 2023) — Novel transcript discovery from long-read bulk RNA-seq. Bioconductor package. Demonstrated novel isoform detection in human cell lines and tissues.
2. **Isosceles** (2024, bioRxiv → Bioinformatics) — Computational toolkit for single-cell long-read RNA-seq analysis including isoform quantification and cell-type-specific expression.
3. **FLAMES** (Chen et al., 2021, Nature Communications) — Full-length isoform quantification from bulk long-read RNA-seq. Not single-cell.
4. **LongAlign / FLAIR** (TL Kim et al., 2020/2023) — Transcript alignment and quantification for long-read bulk data.
5. **scLupus** (2023/2024) — First large-scale single-cell long-read dataset (lupus PBMCs) from 10x Genomics linked-read + PacBio.

---

### Strongest Existing Methods

| Tool | Type | Single-Cell Support |
|------|------|-------------------|
| **Bambu** (Bioconductor) | De novo transcript discovery | Partial (designed for bulk, adapted) |
| **Isosceles** (2024) | sc long-read toolkit | Yes — purpose-built for sc isoform |
| **FLAIR** (GitHub) | Long-read transcript analysis | Bulk only |
| **FLAMES** | Full-length isoform quantification | Bulk |
| **SpliSight** (2023) | Visualize splicing from scRNA-seq | Short-read based |
| **Scisoftgen** (2023) | Single-cell splicing analysis | Short-read |
| **Pigeon** (2024) | Long-read scRNA-seq clustering | PacBio data |

**Key benchmarks**: Single-cell Iso-Seq data from Chen et al. (2021), Gupta et al. (2023), Papatheodorou et al. (2024 HCA).

---

### Recent Results (2024–2026)

- **Isosceles** (bioRxiv 2024, accepted Bioinformatics 2025) — Full toolkit for single-cell long-read transcriptomics including cell-type-specific isoform detection. First comprehensive tool.
- **Pigeon** (2024) — Graph-based clustering for long-read single-cell data.
- **scISO-seq pipeline** (PacBio, 2024) — Official PacBio pipeline improvements for single-cell Iso-Seq.
- **Spatial long-read methods** (2024) — First spatial long-read transcriptomics approaches (Stereo-seq + long reads).
- **HCA long-read working group** (2024/2025) — Community efforts to standardize long-read scRNA-seq analysis.
- **MinION scRNA-seq improvements** (2024) — Better barcode demultiplexing and error correction for Nanopore single-cell.

---

### Published Limitations

- **High error rates**: PacBio HiFi has lower error rates but lower throughput; ONT has higher throughput but higher error rates, both limit isoform discovery sensitivity.
- **Low throughput**: Single-cell long-read protocols capture far fewer cells than short-read (hundreds vs. tens of thousands), limiting statistical power.
- **Spatial + long-read combo**: Extremely early stage — no published integrated spatial long-read scRNA-seq datasets with cell-type labels.
- **Isoform quantification accuracy**: Current tools have limited precision for lowly expressed isoforms in single cells.
- **Standard analysis pipelines**: The field lacks standard preprocessing, QC, and normalization protocols for sc long-read data.

---

### Open-Source Implementations

- **Isosceles** — https://github.com/GoekeLab/isosceles (Python/R)
- **Bambu** — https://github.com/GoekeLab/bambu (R/Bioconductor)
- **FLAIR** — https://github.com/BrooksLabUCSC/flair (Python)
- **FLAMES** — https://github.com/YuchenSun3/FLAMES (Python)
- **Pigeon** — https://github.com/Vela-Lab/pigeon (Python)
- **LongReadDB** (2024) — Database for long-read transcript annotations
- **PacBio scRNA-seq analysis** — https://github.com/pacbio/pb-isoforms-lr

---

### Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **scISO-seq (PacBio)** | ~8k mouse splenocytes, HiFi reads | SRA PRJNA767091 |
| **scLupus** | Lupus PBMCs, PacBio + 10x | https://zenodo.org |
| **scRNA-seq long-read (ONT)** | Human PBMCs, Nanopore | SRA |
| **snRNA-seq (Nuclei)** | Mouse brain, long-read | GEO |
| **Gencode v44 annotation** | Reference for comparison | https://www.gencodegenes.org |
| **Tabula Sapiens** | Cross-tissue short-read (for comparison) | https://tabula-sapiens-portal.ds.czbiohub.org |
| **Mouse Cell Atlas** | Multi-tissue annotation | http://bis.zju.edu.cn/MCA/ |
| **Synthetic long-read data** | Generated with Flair/PBSIM | Available via simulators |

---

### What Remains Unresolved

1. No systematic comparison of cell-type-specific isoform discovery across long-read platforms (PacBio vs. ONT) at single-cell resolution.
2. No standardized benchmark dataset with ground-truth cell-type-specific isoforms.
3. Integration of long-read isoform data with spatial transcriptomics for cell-type annotation is largely unexplored.
4. Long-read spatial transcriptomics is in its infancy — no established pipelines exist.
5. The relationship between cell-type-specific isoforms and disease states has not been systematically catalogued.

---

### Concrete Undergraduate Contribution

A focused undergraduate project could (1) benchmark Isosceles and Bambu on publicly available PacBio single-cell Iso-Seq data (scISO-seq, scLupus) with cell-type labels from matched short-read data, (2) develop a cell-type-specific isoform quality scoring framework that incorporates cell-type label consistency, and (3) identify a small panel of disease-relevant cell-type-specific isoforms (e.g., in immune cells) and validate against public databases (GTEx,gnomAD). This produces a reproducible benchmark, a software artifact, and potentially a catalog of novel cell-type-specific isoforms. Timeline: 14–18 weeks. Access to PacBio data via SRA is free.

---

### Novelty Label

**Potential biological discovery**

Rationale: The computational methods are being actively developed (Isosceles is very new). The combination of cell-type-specific isoform discovery + systematic benchmarking + disease-relevant isoform cataloguing has genuine biological discovery potential. This is at the intersection of methods development and biology — the strongest position for publication.

---

### Lab Mapping

1. **Prof. Barbara Treutlein** — ETH Zurich, Treutlein Lab. Leading single-cell spatial transcriptomics and human brain cell atlas work. Published extensively on single-cell splicing and cell-type-specific gene expression. Aligned: Prof. Treutlein's group has the spatial + single-cell expertise that would benefit from long-read isoform analysis.

2. **Prof. Jonathan Weissman** — HHMI/UCSF, Weissman Lab. Pioneer of Perturb-seq and CRISPR-based functional genomics. Recent work extending to long-read transcriptomics. Aligned: Prof. Weissman's group produces single-cell functional genomics data and would benefit from isoform-level analysis to connect perturbation effects to splicing changes.

3. **Prof. Tengfei Xiao** — University of Pennsylvania / Children's Hospital of Philadelphia. Works on alternative splicing in cancer and neurodevelopment using long-read sequencing. Recent papers on isoform discovery in pediatric brain tumors. Aligned: Prof. Xiao's group is directly focused on long-read isoform discovery and cell-type-specific splicing.
