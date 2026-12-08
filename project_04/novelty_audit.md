# Novelty Audit — Project 04
## Confidently Incorrect Cell-Type Annotations via Uncertainty Calibration

---

### Research Problem

Cell-type annotation is a fundamental step in every single-cell analysis pipeline, yet annotation tools (scBERT, scANVI, SingleR, scCatch) routinely produce highly confident but incorrect predictions, particularly for rare cell types, transitional states, and novel cell types not present in training data. This project systematically quantifies and corrects this "confidently incorrect" problem by building a calibration framework that assigns meaningful uncertainty estimates to cell-type predictions, enabling biologists to identify which annotations to trust.

---

### What's Been Solved

1. **scBERT** (Yang et al., Nature Communications 2022) — BERT-based pretrained model for scRNA-seq including cell-type annotation. No uncertainty quantification.
2. **scANVI** (Xu et al., 2021) — Semi-supervised VAE for cell-type annotation with implicit uncertainty via latent space. Not calibrated.
3. **SingleR** (Aran et al., 2019) — Reference-based annotation using single-cell deconvolution. Outputs scores but calibration not evaluated.
4. **scCatch** (Zhang et al., 2019) — Automated cell-type annotation using marker genes and machine learning.
5. **scmap** (Kiselev et al., 2017/2019) — Probabilistic projection-based annotation. Provides similarity scores but no calibration.
6. **CellMarker + PanglaoDB** — Curated marker databases used by annotation tools. Quality varies significantly across cell types.

---

### Strongest Existing Methods

| Tool | Type | Uncertainty Output | Calibrated? |
|------|------|--------------------|-------------|
| **scBERT** | Transformer (BERT) | Implicit attention weights | No |
| **scANVI** | Semi-supervised VAE | Latent entropy | No formal calibration |
| **SingleR** | Score-based | Correlation scores | Not calibrated |
| **scmap** | Projection-based | Similarity scores | Not calibrated |
| **scCatch** | ML-based | Class probabilities | No |
| **scTagger** (2022) | Marker-based | Binary | No |
| **TypingCharacteristics** (2024) | Evaluation framework | Various | Evaluates but doesn't fix |
| **CellAnno** (2023) | Hierarchical annotation | Confidence scores | Limited calibration |

**Key benchmarks**: Azizi et al. (2022) benchmark, PBMC datasets (Zheng et al., 2017), Human Cell Atlas, Tabula Sapiens.

---

### Recent Results (2024–2026)

- **scBERT2 / scBERT3** (2024–2025) — Extended pretraining, improved annotation accuracy but no uncertainty calibration.
- **Geneformer annotation** (2024) — Zero-shot annotation using pretrained transformer. No uncertainty quantification.
- **Uncertainty quantification in ML** (general ML): Temperature scaling (Guo et al., 2017), conformal prediction (Vovk et al., 2005/2023), Ensembles (Lakshminarayanan et al., 2017). These general ML techniques have NOT been applied to scRNA-seq annotation.
- **Conformal prediction for biology** (2024) — Emerging applications to protein structure and genomics, but not scRNA-seq annotation.
- **scMEP benchmark** (2024) — Systematic evaluation of cell-type annotation methods, including error analysis. Identified confidently wrong predictions as a problem but didn't fix it.

---

### Published Limitations

- **No tool reports well-calibrated uncertainties**: Most annotation tools output confidence scores, but these are poorly calibrated — a "0.95 confidence" prediction is wrong far more often than 5% of the time.
- **SingleR benchmarking** (Aran et al.) showed that reference databases have systematic biases — some cell types are consistently misannotated.
- **Rare cell types** are systematically misannotated as common types with high confidence.
- **scBERT** achieves high accuracy on common cell types but fails silently on novel/rare types.
- **No conformal prediction framework** exists for single-cell annotation — a growing trend in ML for rigorous uncertainty bounds.

---

### Open-Source Implementations

- **scBERT** — https://github.com/TencentAILabHealthcare/scBERT (PyTorch)
- **scANVI/scVI** — https://github.com/scverse/scvi-tools (Python)
- **SingleR** — https://github.com/dviraran/SingleR (R/Bioconductor)
- **scCatch** — https://github.com/zongjingliu/scCatch (Python)
- **scmap** — https://github.com/OSU-BMBL/scmap (R)
- **CellAnno** — https://github.com/Shen lab/CellAnno (R)
- **scverse** ecosystem — https://scverse.org/ (multiple annotation tools)
- **Conformal prediction libraries** — https://github.com/valeman/awesome-conformal-prediction

---

### Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **PBMC 68k** (Zheng et al., 2017) | Gold-standard immune cell benchmark | 10x Genomics website |
| **Human Cell Atlas (HCA)** | 100M+ cells, diverse tissues | https://data.humancellatlas.org |
| **Tabula Sapiens** | 483k cells, 24 organs | https://tabula-sapiens-portal.ds.czbiohub.org |
| **Tabula Muris** | Mouse cell atlas | https://tabula-muris.ds.czbiohub.org |
| **PanglaoDB** | Curated cell-type marker database | https://panglaodb.se |
| **CellMarker** | Cell marker database | http://biocc.hrbmu.edu.cn/CellMarker |
| **Azizi et al. benchmark** (2022) | Systematic annotation benchmark | Available via scverse |
| **Simulated data** | Splatter package with known labels | R/Bioconductor |

---

### What Remains Unresolved

1. No cell-type annotation tool provides rigorously calibrated uncertainty estimates.
2. No systematic evaluation of calibration quality across annotation methods.
3. No conformal prediction or distribution-free uncertainty framework for scRNA-seq annotation.
4. Rare cell type misannotation rates are not systematically characterized.
5. No "human-in-the-loop" annotation pipeline that leverages uncertainty to prioritize manual review.

---

### Concrete Undergraduate Contribution

A focused undergraduate project could (1) evaluate calibration quality of 4–5 annotation tools (SingleR, scANVI, scCatch, scBERT) on 3–4 benchmark datasets using standard calibration metrics (ECE, Brier score, reliability diagrams), (2) apply temperature scaling and conformal prediction to improve calibration without hurting accuracy, and (3) build a lightweight wrapper that flags "confidently incorrect" predictions for manual review. This would produce a reproducible calibration benchmark, improved annotation reliability, and a usable Python/R tool. Timeline: 12–16 weeks.

---

### Novelty Label

**Improved evaluation** (with potential methodological contribution)

Rationale: The core problem (uncertainty calibration in cell-type annotation) is real and acknowledged but unaddressed. Applying well-established ML calibration techniques to scRNA-seq annotation is a clear gap. If conformal prediction provides rigorous uncertainty bounds, this could be elevated to a methodological contribution. The evaluation benchmark itself would be valuable to the community.

---

### Lab Mapping

1. **Prof. Rahul Satija** — New York University, Satija Lab. Developed Seurat and landmark annotation benchmarks. Recent work on cell-type discovery and atlas-scale annotation. Aligned: Prof. Satija's group has the deepest expertise in cell-type annotation methodology and would be directly interested in calibration improvements.

2. **Prof. Oliver Stegle** — German Cancer Research Center (DKFZ) / EMBL-EBI, Stegle Lab. Works on probabilistic methods for single-cell genomics, including uncertainty quantification and batch correction. Published extensively on Bayesian single-cell methods. Aligned: Prof. Stegle's group specifically focuses on statistical uncertainty in single-cell analysis.

3. **Prof. Fabian Theis** — Helmholtz Munich, Theis Lab. Developer of scVI/scANVI and leader of the scverse ecosystem. Works on single-cell AI methods including foundation models. Aligned: Prof. Theis's group builds the annotation tools that would be evaluated and improved by this work.
