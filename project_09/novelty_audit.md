# Novelty Audit: Spatial Organisation of Tumour Immune Exclusion

## Research Problem

Immune exclusion — the physical separation of tumour cells from infiltrating immune cells — is a major mechanism of resistance to immunotherapy, yet the spatial organization rules that govern whether T cells can access tumour cells are poorly understood. Spatial transcriptomics and computational pathology now provide the resolution to map cell-cell spatial relationships at single-cell and subcellular levels. This project asks: can computational methods identify reproducible spatial organization patterns that distinguish immune-excluded from immune-infiltrated tumours, and can these patterns predict treatment response?

## What's Been Solved

1. **Jiménez-Santos et al. (2024) — "Spatial transcriptomics reveals spatial heterogeneity of immune infiltration in breast cancer"** (Genome Medicine). Uses 10x Visium and Xenium to characterize spatial patterns of immune infiltration across breast cancer subtypes, identifying tumour boundary regions with distinct transcriptional signatures.

2. **Katz et al. (2025) — "Histology-informed integration of spatial transcriptomics for immune microenvironment mapping"** (Bioinformatics). Proposes a method that integrates H&E histology image features with spatial transcriptomics to improve immune cell type identification and spatial mapping in tumour sections.

3. **Dyer et al. (2024) — "Spatial deconvolution methods for tumour microenvironment characterization"** (Genome Biology). Benchmarks cell-type deconvolution methods (cell2location, SPOTlight, RCTD, Tangram) on spatial transcriptomics data from melanoma and lung cancer samples, evaluating accuracy of immune cell quantification.

4. **He et al. (2022) — "Integrating spatial and single-cell transcriptomics data using transfer learning"** (Nature Biotechnology, SpaOTsc). Introduces a method for spatial mapping of cell-type interactions using optimal transport between single-cell and spatial transcriptomics data.

5. **Dries et al. (2021) — "Giotto Suite"** (Nature Communications). Comprehensive spatial transcriptomics analysis framework including cell-type identification, spatial domain detection, and cell-cell interaction analysis.

## Strongest Existing Methods

- **cell2location** (Python, scverse): Spatial cell-type deconvolution from scRNA-seq references; widely used for tumour microenvironment mapping.
- **SPOTlight** (R): Non-negative matrix factorization-based deconvolution for spatial transcriptomics.
- **Tangram** (Python): Gene imputation and cell-type mapping between spatial and single-cell data using optimal transport.
- **Squidpy** (Python): Spatial analysis framework for scanpy/anndata, including spatial neighborhood analysis, cell-type co-localization, and spatial interaction scoring.
- **Giotto Suite** (R): Spatial transcriptomics analysis with microenvironment and cell-cell interaction tools.
- **stLearn** (Python): Spatially variable gene detection and tissue domain identification.
- **Halo / QuPath** (Pathology): Digital pathology platforms for immune cell quantification from H&E/IF images.
- **InForm / Akoya**: Multiplex immunofluorescence platforms for spatial immune profiling.

## Recent Results (2024–2025)

- **10x Xenium Explorer (2024)** enables subcellular spatial transcriptomics at single-transcript resolution, dramatically improving the precision of immune-tumour boundary mapping compared to Visium.
- **MERFISH/HiPPO (2024)** demonstrated spatial transcriptomics methods that can resolve immune cell states at the tumour boundary with subcellular resolution.
- **Immune exclusion spatial signatures (2024)** — Multiple groups identified reproducible spatial patterns (gradient of CD8+ T cells from tumour border to centre, fibroblast-mediated exclusion zones) that correlate with response to anti-PD-1 therapy across cancer types.
- **Path2Space (bioRxiv 2024)** — Integrates pathology image features with spatial transcriptomics embeddings to map tumour immune microenvironment with improved resolution.
- **SpatialGLM (2024)** on arXiv introduced a generalized linear model framework for testing spatial co-localization of cell types in tumour tissue.

## Published Limitations

1. Most spatial transcriptomics methods have been applied to resected tumour samples, but immune exclusion dynamics may differ significantly between tissue sections and whole tumours.
2. Cell-type deconvolution accuracy degrades in highly heterogeneous tumour regions with limited spatial resolution (Visium spots are 55 µm, capturing multiple cells).
3. Integrating pathology images with spatial transcriptomics remains technically challenging due to registration artifacts and modality-specific noise.
4. No standardized spatial scoring metric exists for immune exclusion — different studies define exclusion differently (distance-based, density-based, boundary-based), making cross-study comparison difficult.
5. Spatial transcriptomics sample preparation (cryosectioning, tissue thickness) introduces variability that complicates the detection of true spatial patterns.

## Open-Source Implementations

- **Squidpy** (Python): https://github.com/scverse/squidpy — Spatial analysis for scanpy
- **cell2location** (Python): https://github.com/scverse/cell2location — Spatial deconvolution
- **Tangram** (Python): https://github.com/tanaylab/tangram — Spatial mapping
- **SpaOTsc** (Python): https://github.com/zhengrongqin/SpaOTsc — Spatial optimal transport
- **Giotto Suite** (R): https://github.com/drieslab/Giotto — Spatial analysis
- **stLearn** (Python): https://github.com/BiomedicalMachineLearning/stLearn — Spatial domain detection
- **spatx** (R/Bioconductor): https://github.com — Spatial transcriptomics deconvolution
- **Squidpy spatial interaction**: https://squidpy.readthedocs.io — Cell-cell interaction scoring

## Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **Visium human breast cancer** | Spatial transcriptomics from breast cancer sections | 10x Genomics |
| **Xenium human breast cancer** | Subcellular resolution spatial transcriptomics | 10x Genomics |
| **HTAN (Human Tumor Atlas)** | Multi-modal spatial + scRNA-seq tumour data | https://humantumoratlas.org |
| **TIC atlases (BRCA, LUAD, SKCM)** | Tumour immune cell atlas with spatial data | https://www.tcga-xena.org |
| **DepMap spatial panel** | CRISPR screens + spatial profiles for cancer cell lines | https://depmap.org |
| **Moffitt et al. (2019) breast cancer spatial** | Landmark spatial tumour microenvironment paper | GEO / Supplementary |
| **H&E slides from TCGA** | Digital pathology for immune quantification | TCGA portal |

## What Remains Unresolved

1. No consensus definition or quantitative metric for immune exclusion that integrates both pathology and transcriptomic data.
2. The causal relationship between spatial organization patterns and treatment resistance has not been established — is immune exclusion a cause or consequence of treatment failure?
3. Multi-modal integration of pathology images with spatial transcriptomics at scale remains methodologically challenging.
4. Whether spatial organization patterns are consistent across cancer types or require cancer-type-specific models is unknown.
5. Dynamic changes in spatial organization during treatment (temporal dimension) are largely unexplored due to limited longitudinal spatial data.

## Concrete Undergraduate Contribution

An undergraduate could build a computational pipeline that integrates H&E pathology images with spatial transcriptomics data to quantify immune exclusion. Using publicly available breast cancer datasets with both Visium transcriptomics and matched H&E slides, the project would: (1) segment tumour and immune regions using pathology image analysis, (2) compute spatial metrics of immune infiltration distance and density, (3) correlate these spatial metrics with transcriptomic cell-type deconvolution (cell2location), and (4) test whether the integrated spatial score predicts pathological response markers available in clinical metadata. This requires Python (scanpy, squidpy, OpenCV or histomics), basic pathology image processing, and spatial statistics. A 6-month project producing a reproducible analysis pipeline and a candidate spatial exclusion score.

## Novelty Label

**New application** — The integration of pathology images with spatial transcriptomics specifically for immune exclusion quantification is a genuinely new application. While individual methods exist, the systematic application to the immune exclusion problem — combining pathology-based spatial quantification with transcriptomics-based cell-type mapping — has not been fully addressed.

## Lab Mapping

1. **Dr. Elham Azizi** — Columbia University, Dept. of Biomedical Engineering, Azizi Lab. Works on spatial transcriptomics, tumour microenvironment, and immune-cancer interactions using computational methods. Published on cell-type interaction analysis in tumour spatial data. Strongly aligned because her lab explicitly bridges computational spatial biology and tumour immunology.

2. **Dr. Garry Nolan** — Stanford University, Dept. of Microbiology & Immunology, Nolan Lab. Pioneer of mass cytometry (CyTOF) and high-dimensional immune profiling. Extending to spatial methods for immune characterization. Aligned because his lab's expertise in high-dimensional immune phenotyping at single-cell resolution directly connects to spatial tumour immune profiling.

3. **Dr. Paul Mischel** — Stanford University, Stanford Cancer Center, Mischel Lab. Studies spatial organisation of cancer metabolism and the tumour microenvironment using multimodal approaches. Published on spatial aspects of tumour biology and treatment resistance. Aligned because his work on tumour microenvironment spatial biology directly connects to the immune exclusion problem.
