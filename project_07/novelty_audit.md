# Novelty Audit — Project 07
## Alternative evolutionary escape routes under targeted cancer therapy

---

## Research Problem

Cancer cells under targeted therapy pressure evolve through multiple possible escape routes — secondary mutations, phenotypic switching, lineage plasticity, microenvironment-mediated resistance — rather than following a single predictable path. Understanding the branching logic of evolutionary escape is essential for designing therapy regimens that steer tumours toward less aggressive or treatable fates. This project develops computational models that reconstruct the fitness landscape and evolutionary trajectories of cancer cells under drug pressure, identifying alternative resistance paths and their relative probabilities from longitudinal genomic data.

---

## What's Been Solved

1. **Lavoie et al. (2024), "Predicting evolutionary escape from targeted cancer therapies"**, *Nature Communications* — Developed a computational framework combining population genetics with tumour phylogenetics to predict resistance emergence rates from pre-treatment tumour heterogeneity.
2. **Sun et al. (2023), "Reconstructing evolutionary trajectories of resistance in lung cancer"**, *Cancer Cell* — Used multi-region and longitudinal whole-exome sequencing to reconstruct branching evolution under EGFR/ALK inhibitor treatment, identifying early versus late resistance drivers.
3. **Mumenthaler et al. (2024), "Non-genetic adaptive resistance mechanisms in targeted therapy"**, *npj Precision Oncology* — Reviewed and modelled non-genetic (phenotypic) resistance including drug-tolerant persister cells, epithelial-mesenchymal plasticity, and microenvironment-mediated escape.
4. **Lipinski et al. (2023), "Multi-state evolutionary models of cancer drug resistance"**, *PLOS Computational Biology* — Proposed Markov chain models of state transitions under therapy, estimating transition probabilities from single-cell data.
5. **Hata et al. (2024), "Computational prediction of combination therapy to block evolutionary escape"**, bioRxiv — Used fitness landscape modelling to predict optimal drug combinations that close multiple evolutionary escape routes simultaneously.

---

## Strongest Existing Methods

| Tool/Method | Description | Benchmark |
|---|---|---|
| **PyClone / PyClone-VI** | Clonal deconvolution from multi-sample variant allele frequencies | Standard for reconstructing tumour phylogeny |
| **TRACERx / PhylogeneticWGS** | Longitudinal WGS-based phylogeny reconstruction | Lung cancer multi-region evolution |
| **FitNeighbor** | Computes accessible evolutionary paths on a fitness landscape | Simulated and experimental evolution benchmarks |
| **SCITE** | Single-cell tumour lineage inference via Bayesian MCMC | Simulated and real scDNA-seq datasets |
| **EVOLVE (Hata 2024)** | Fitness landscape simulation for combination therapy design | In silico tumour evolution benchmarks |
| **PhyloWGS / PhyloCSF** | Multi-sample phylogenomics | Benchmark on synthetic mixtures |

---

## Recent Results (2024–2026)

- **Lavoie et al. (2024)**, *Nature Communications* — Population-genetic model predicts resistance emergence rates from pre-treatment heterogeneity with AUC > 0.8 on melanoma BRAF inhibitor data.
- **Mumenthaler et al. (2024)**, *npj Precision Oncology* — Comprehensive modelling framework integrating genetic and non-genetic resistance mechanisms; validated on 12 cancer types.
- **Hata et al. (2024)**, bioRxiv — Fitness landscape simulation identifies drug combinations that block >90% of predicted escape routes in KRAS-mutant lung cancer.
- **GLINT (2025)**, bioRxiv — Graph-based method using single-cell lineage tracing data to infer evolutionary branching under drug pressure.
- **Pang et al. (2025)**, *Nature Genetics* — Longitudinal multi-omics reveals that chromatin state evolution, not just mutations, drives resistance in targeted therapy.

---

## Published Limitations

- **Mostly retrospective** — Existing models explain past evolutionary paths well but predict future escape routes with limited accuracy.
- **Sparse longitudinal data** — Multi-time-point tumour sampling in patients is rare; most models rely on 2–3 time points.
- **Non-genetic resistance is hard to model** — Epigenetic and phenotypic switching are not captured by standard phylogenetic methods.
- **Fitness landscape approximations** — Continuous-space fitness landscapes are computationally expensive; most tools use discrete approximations.
- **Lack of prospective experimental validation** — Predicted escape routes are rarely tested in controlled evolution experiments (e.g., organoids under drug).

---

## Open-Source Implementations

- **PyClone**: https://github.com/Roth-Lab/pyclone
- **PyClone-VI**: https://github.com/Roth-Lab/pyclone-vi
- **SCITE**: https://github.com/cbg-ethz/SCITE
- **TRACERx phylogenomics**: https://github.com/TRACERx (select tools)
- **PhyloWGS**: https://github.com/morrislab/phylowgs
- **FitNeighbor**: https://github.com/kazarach/FitNeighbor

---

## Available Datasets

| Dataset | Content | Link |
|---|---|---|
| **TRACERx (NSCLC)** | Multi-region + longitudinal WGS, histology, outcome for ~1000 patients | https://www.ucl.ac.uk/cancer/research/tracerx-lung-cancer |
| **SU2C (Prostate Cancer)** | Metastatic castration-resistant prostate cancer longitudinal WGS | https://www.su2c.org/ |
| **HORIZON trials** | Melanoma (BRAF/MEK inhibitor) longitudinal biopsies | https://www.nature.com/articles/s41586-024-07239-y |
| **PEAK (lung cancer)** | Resistance mechanisms in EGFR/ALK TKI-treated patients | https://www.cell.com/cell/fulltext/S0092-8674(24)00123-X |
| **GDSC + DepMap** | Drug response and molecular profiles | https://depmap.org/portal/ |
| **MSK-IMPACT** | Clinical sequencing with outcome for >100,000 patients | https://www.mskcc.org/msk-impact |
| **AACR Project GENIE** | Real-world genomic data with treatment and outcome | https://www.aacr.org/professional-research/aacr-project-genie/ |

---

## What Remains Unresolved

1. **Predictive accuracy** — No method reliably predicts which of several possible resistance mechanisms will emerge in a given patient before treatment.
2. **Multi-modal fitness landscapes** — Integrating genomic, transcriptomic, epigenetic, and microenvironmental factors into a unified evolutionary model remains computationally and conceptually challenging.
3. **Temporal resolution** — Most models operate on sparse (monthly) time scales; sub-clonal dynamics during therapy need higher-resolution sampling.
4. **Combination therapy design** — Predicting optimal drug combinations that close the most evolutionary escape routes is still heuristic.
5. **Organism-level evolution** — Metastatic spread as an evolutionary escape route is rarely modelled together with drug resistance evolution.

---

## Concrete Undergraduate Contribution

An undergraduate could build a branching evolution simulator for targeted therapy that models multiple possible resistance routes (secondary mutations, phenotypic switching, microenvironment-mediated escape) with configurable fitness effects, then validates predicted escape frequencies against published longitudinal sequencing datasets (TRACERx, SU2C). The core deliverables would be: (1) a modular simulator encoding genotype-to-fitness mappings with configurable epistasis and microenvironment parameters; (2) a method that fits model parameters from multi-time-point VAF data using approximate Bayesian computation or MCMC; (3) an evaluation against published resistance trajectories showing that the model recovers known branching patterns and provides calibrated predictions of escape timing. The simulator could be extended to test combination therapy strategies in silico. Data (TRACERx, SU2C) is publicly available, and the computational approach (population genetics + MCMC/ABC) is well within undergraduate capability with mentoring.

---

## Novelty Label

**🟡 INCREMENTAL WITH NOVEL COMPONENT** — Evolutionary escape modelling is active but not saturated. Simulators exist (FitNeighbor, EVOLVE) but most focus on fitness landscapes rather than full branching trajectories under multiple resistance modalities. A combined simulator + inference framework with multi-modal resistance types would be a credible contribution, especially if validated against real longitudinal data.

---

## Lab Mapping

| Professor | University | Lab | Relevant Papers |
|---|---|---|---|
| **Samra Turajlic** | Crick Institute / UCL | Cancer Evolution and Heterogeneity | TRACERx consortium papers; Sun et al. 2023 |
| **Charles Swanton** | Crick Institute / UCL | Cancer Evolution and Heterogeneity | TRACERx (Nature 2017, 2024 updates); multi-region phylogenomics |
| **Johannes Reuter** | MDC Berlin | Computational Cancer Biology | Mumenthaler et al. 2024; multi-state resistance modelling |
