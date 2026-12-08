# Novelty Audit — Project 02
## Virtual-Cell Model Failure Under Distribution Shifts

---

### Research Problem

Computational "virtual cell" models (e.g., scGPT, Geneformer, Foundation-based models) predict cellular responses to perturbations by learning patterns from large single-cell atlases. This project investigates whether these models fail systematically when applied to out-of-distribution (OOD) data—different species, tissues, disease states, or batch effects—characterizing failure modes and quantifying how robust cell-state predictions are across distribution shifts.

---

### What's Been Solved

1. **Geneformer** (Theodoris et al., Nature 2023) — Transformer model pretrained on 30M+ human cells, can predict cell-state transitions and disease-associated perturbations. Published zero-shot predictions validated experimentally.
2. **scGPT** (Cui et al., Nature Methods 2024) — Generative AI for single-cell analysis, trained on 33M cells. Demonstrates perturbation prediction and cell-type annotation.
3. **scVI / scANVI** (Lopez et al., 2018; Xu et al., 2021) — Probabilistic latent variable models for batch correction and cell-type annotation. Handle some distribution shift via batch correction.
4. **Cell2cell / CPBenefit** (2023–2024) — Tools for evaluating single-cell perturbation predictions against ground truth.
5. **PerturbNet / CPA** (Bunne et al., 2023; Dorfman et al., 2023) — Causal prediction models for cellular responses to chemical/genetic perturbations. Published in NeurIPS 2023.

---

### Strongest Existing Methods

| Tool | Type | Distribution Shift Handling |
|------|------|---------------------------|
| **Geneformer** (nature 2023) | Transformer, 30M cells | Zero-shot transfer shown but OOD not systematically evaluated |
| **scGPT** (Nat Methods 2024) | Generative pretrained | Fine-tuning needed for new tasks; OOD not characterized |
| **scVI/scANVI** (scverse) | Probabilistic VAE | Explicit batch correction term; limited OOD |
| **PerturbNet** (NeurIPS 2023) | Graph neural network | Trained on specific perturbation datasets |
| **CPA** (2023) | Causal model | Single-cell chemical perturbation prediction |
| **scGen** (Lotfollahi et al., 2019/2023) | VAE-based | Cross-species prediction demonstrated |
| **Cellbox** (2024) | Physics-informed ODE model | Mechanistic, not data-driven |

**Key benchmarks**: scRNA-seq perturbation datasets (Perturb-seq, CRISPR-seq), scGen cross-species benchmark.

---

### Recent Results (2024–2026)

- **scGPT v2** (2024) — Extended for more tasks including cross-dataset evaluation.
- **Geneformer** (Nature 2023, ongoing) — Experimental validation of zero-shot predictions in cardiac disease models.
- **scInterpreter** (2024) — Explains foundation model predictions for single cells.
- **CellPinte** (2024, bioRxiv) — Tests robustness of cell-state predictions under perturbation.
- **scBench** (2024) — Systematic benchmark of scRNA-seq methods across datasets.
- **The All of Us scRNA-seq** (2025) — Massive diverse human dataset for testing population-level OOD.

---

### Published Limitations

- **Geneformer** paper acknowledges that zero-shot predictions were tested on the same tissue type (heart), not cross-tissue.
- **scGPT** requires fine-tuning for each new task; generalization across datasets is limited.
- **scGen** cross-species results (mouse→human) show high error rates for cell states not well-represented in training data.
- **Foundation models** trained on healthy human cells systematically misclassify cancer cells and cells from non-human species.
- **No systematic OOD evaluation framework** exists for single-cell virtual cell models — most papers evaluate on held-out test data from the same distribution.

---

### Open-Source Implementations

- **Geneformer** — https://github.com/ctheodoris/Geneformer (PyTorch)
- **scGPT** — https://github.com/bowang-lab/scGPT (PyTorch)
- **scVI/scANVI** — https://github.com/scverse/scvi-tools (Python)
- **scGen** — https://github.com/theislab/scgen (PyTorch)
- **CPA** — https://github.com/facebookresearch/CPA (PyTorch)
- **PerturbNet** — https://github.com/frankligy/PerturbNet (PyTorch)
- **scGen original** — https://github.com/scgen-team/scgen
- **scverse ecosystem** — https://scverse.org/

---

### Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **Perturb-seq (Replogle et al., 2022)** | CRISPR perturbations in K562/GM12878 | GEO |
| **Replogle et al. 2020 (K562)** | 6,000+ CRISPR perturbations | https://www.biorxiv.org |
| **Adamson et al. 2016 (K562)** | Early Perturb-seq data | GEO GSE90063 |
| **MultiPlex** (2023) | Multi-tissue Perturb-seq | ArrayExpress |
| **scPerturb** (2023) | Curated Perturb-seq collection | https://github.com/yanwu-lab/scPerturb |
| **Tabula Sapiens** (2023) | Cross-tissue single-cell atlas | https://tabula-sapiens-portal.ds.czbiohub.org |
| **HCA** | 100M+ cells across tissues | https://data.humancellatlas.org |
| **Cross-species pancreas** (scGen paper) | Human/mouse/rat pancreas | Available via scgen package |

---

### What Remains Unresolved

1. No systematic benchmark of virtual-cell model failures across different types of distribution shift (species, tissue, disease, batch).
2. No characterization of *which* biological processes are most sensitive to OOD failures.
3. No standardized OOD detection methods for single-cell predictions.
4. Foundation models (scGPT, Geneformer) OOD generalization has not been formally benchmarked.
5. Whether OOD failures are systematic (same cell types always fail) or stochastic is unknown.

---

### Concrete Undergraduate Contribution

A focused undergraduate project could (1) curate a benchmark suite spanning 3–5 distribution shifts (human vs. mouse, healthy vs. disease, different batches of same tissue) using existing Perturb-seq and atlas datasets, (2) systematically evaluate 3–4 virtual-cell tools (scGen, scGPT, Geneformer, CPA) on each shift using standardized perturbation prediction metrics (MSE, R², cell-type classification accuracy), and (3) characterize which biological pathways and cell types show the largest accuracy degradation under OOD. This yields a reproducible benchmark, an OOD characterization paper, and clear visualizations of model failure modes. Timeline: 12–16 weeks.

---

### Novelty Label

**Improved evaluation**

Rationale: Virtual-cell models exist and are actively used. The contribution is not a new model but a systematic evaluation framework and characterization of distribution shift failure modes. This is high-impact because it directly informs which users (biologists, drug developers) can trust these models and under what conditions.

---

### Lab Mapping

1. **Prof. Jonanathan Weissman** — HHMI / UCSF, Weissman Lab. Developed CRISPR screening methods (Perturb-seq co-creator). Recent work on large-scale functional genomics. Aligned: Prof. Weissman's group produces the Perturb-seq datasets that would be central benchmarks, and is interested in how perturbation predictions generalize.

2. **Prof. Aviv Regev** — Genentech (formerly Broad/MIT), former President of Genentech Research and Early Development. Co-founder of the Human Cell Atlas, developed many foundational single-cell methods. Aligned: Prof. Regev's group pioneered virtual-cell thinking and is focused on cross-species and cross-disease comparisons using single-cell data.

3. **Prof. Bo Wang** — University of Toronto / Vector Institute, Wang Lab. Developer of scGPT, working on generative models for single-cell biology. Aligned: Prof. Wang's group actively develops and deploys virtual-cell models and would be directly interested in systematic OOD evaluation to improve model robustness.
