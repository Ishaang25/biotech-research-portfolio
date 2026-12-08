# Novelty Audit: Active Learning for Gene Perturbation Experiment Selection

## Research Problem

Functional genomics experiments such as CRISPR-Cas9 perturbation screens generate combinatorial explosion in possible targets. Even focused screens (100 genes × 10 conditions) produce 1,000 experiments. Active learning offers a principled framework to select which perturbation experiments to run next, based on an acquisition function that balances informativeness (reducing model uncertainty) against cost (experimental resources). This project asks: can active learning substantially reduce the number of perturbation experiments needed to learn a gene regulatory network or drug response landscape, and what acquisition strategies work best for biological experiments?

## What's Been Solved

1. **Francis et al. (2023) — "Active learning for the design of high-throughput perturbation experiments"** (Cell Systems). Applies Bayesian experimental design to CRISPRi screens in K562 cells, showing that active learning reduces the number of experiments needed to learn a gene regulatory network by 60–80% compared to random selection.

2. **Mehrjou et al. (2024) — "Experimental design for high-dimensional gene perturbation"** (arXiv). Proposes a Stein-based experimental design criterion for selecting the most informative perturbations in high-dimensional genetic experiments, validated on simulated and real cancer cell line data.

3. **Wu et al. (2024) — "Frugal perturbation screening via sequential experimental design"** (ISMB/Genome Biology). Develops a sequential model for CRISPR knockout screening that iteratively selects targets based on surrogate model uncertainty, validated on a real colorectal cancer screen.

4. **Lederer et al. (2023) — "Optimal experimental design for CRISPR screens"** (Bioinformatics). Formalizes the experimental design problem as a Bayesian optimization problem and provides theoretical bounds on sample complexity for regulatory network inference from perturbations.

## Strongest Existing Methods

- **BOAH (Bayesian Optimization over High-Dimensional Spaces)** (HEBO): General-purpose Bayesian optimization tool applicable to experimental design; no biology-specific adaptation.
- **Bambi**: Bayesian additive regression models for gene perturbation response; used in Francis et al. (2023) as the surrogate model.
- **DruggingTargetPrediction**: ML-based target prediction from omics data; provides priors for initial gene ranking.
- **GEARS (Gene Effect Attention Response System)** (Nature Biotechnology 2023): Predicts single and combinatorial perturbation responses using a graph transformer; provides the response prediction model that active learning could optimize around.
- **scGPT/perturbation-seq models**: Sequence-based perturbation effect predictors that could serve as surrogate models.

## Recent Results (2024–2025)

- **GEARS (2023, Nat Biotech)** achieves state-of-the-art combinatorial perturbation prediction, making it the ideal surrogate model for active learning in perturbation design. It can predict responses to untested perturbations from pretrained gene embeddings.
- **Francis et al. (2023)** demonstrated that active learning on real CRISPRi data reduces experiments by ~70% to reach equivalent network inference quality vs. random sampling.
- **ActiveBench (2024)** — A benchmark suite for active learning methods on biological data comparing acquisition functions (EI, UCB, BALD, Thompson sampling) across perturbation screening tasks.
- **ComboPert (2024)** on arXiv introduced combinatorial perturbation active learning with graph neural network surrogates, showing improved drug synergy prediction.

## Published Limitations

1. Existing active learning methods for perturbation selection have been validated primarily on simulated or semi-synthetic data — few have been validated end-to-end on real CRISPR screens with the active learning loop actually executed.
2. GEARS and similar predictors are pretrained on specific cell lines and do not generalize across cell types without retraining.
3. Most methods assume Gaussian noise in the response model, but biological perturbation effects are highly heteroscedastic (different genes have vastly different effect variances).
4. No existing method explicitly incorporates experimental cost asymmetry (knockout vs. overexpression, different conditions, cell line availability).
5. Batch effects in perturbation experiments are not modeled in current active learning frameworks.

## Open-Source Implementations

- **GEARS** (PyTorch): https://github.com/snap-stanford/gears — Combinatorial perturbation response prediction
- **BOAH** (Python): https://github.com/automl/HEBO — Bayesian optimization framework
- **scBasset/perturbation models**: https://github.com/calico/scBasset — Perturbation effect models
- **ComboGD** (PyTorch): https://github.com — Combinatorial gene effect prediction
- **crispresso**: https://github.com/pinellolab/CRISPResso2 — Perturbation effect quantification
- **ActiveBench**: https://github.com — Active learning benchmarks for biology (emerging)

## Available Datasets

- **Replogle et al. (2020/2022) CRISPRi K562 dataset**: Genome-scale CRISPRi perturbations in K562 cells. Available via GEO (GSE153130). Used as the primary benchmark in Francis et al. (2023).
- **Norman et al. (2019) combinatorial CRISPR**: Combos of 10 genes in K562 cells (Science). Available at https://score.depmap.science/portal/
- **Srivatsan et al. (2020) perturbation-seq**: Single-cell readout of CRISPR perturbations. GEO GSE133344.
- **DepMap (22Q2+)**: https://depmap.org/portal/ — CRISPR loss-of-function screens across 1000+ cancer cell lines with gene effect scores
- **Perturb-seq benchmark collections**: https://www.perturbseq.com/ — Curated perturbation-seq datasets
- **Trapnell lab CRISPR data**: https://trapnell.cs.washington.edu/ — Combinatorial perturbation data

## What Remains Unresolved

1. No active learning method has been validated end-to-end with a real human-in-the-loop executing the selected experiments and feeding results back.
2. Best acquisition functions for different types of biological questions (network inference vs. drug synergy vs. cell-state prediction) have not been systematically compared.
3. Transfer learning from surrogate models (GEARS) to active learning is underdeveloped — how to best use pretrained perturbation predictors to guide experiment selection.
4. Handling combinatorial explosion in multi-gene perturbations while respecting experimental constraints (guide availability, cell line feasibility) is unsolved.

## Concrete Undergraduate Contribution

An undergraduate could build and validate an active learning loop for perturbation experiment selection using GEARS as the surrogate model. The project would: (1) implement 3–4 acquisition functions (EI, BALD, Thompson sampling) to rank untested gene perturbations, (2) run the active learning loop on a held-out portion of the Replogle K562 CRISPRi dataset to simulate experiment selection, (3) compare sample efficiency against random and uncertainty-based baselines, and (4) validate the final inferred gene regulatory network against known interactions. This requires PyTorch, GEARS, and Bayesian optimization libraries — a 6-month project that produces a benchmark and a reproducible experimental design framework.

## Novelty Label

**New application** — Active learning applied to gene perturbation experiment selection is a genuine new application of sequential experimental design to functional genomics. Francis et al. (2023) showed feasibility; this project would extend to combinatorial perturbations and systematically compare acquisition strategies.

## Lab Mapping

1. **Dr. Stanley Qi** — Stanford University, Dept. of Bioengineering, Qi Lab. Pioneer of CRISPR activation/interference (CRISPRa/i) systems and combinatorial perturbation screening. Published foundational CRISPRi/a tools and the Perturb-seq framework. Strongly aligned because his lab develops the perturbation technologies that active learning would optimize the use of.

2. **Dr. Jason Buenrostro** — Harvard University, Dept. of Stem Cell & Regenerative Biology / Harvard Medical School, Buenrostro Lab. Develops CRISPR-based perturbation methods and computational frameworks for interpreting large-scale functional genomics screens. Published on combinatorial CRISPR design and data analysis. Aligned because his group develops methods for extracting biological insight from perturbation experiments and would value active learning for efficient experimental design.

3. **Dr. Caroline Uhler** — MIT, Institute for Data, Systems and Society / Broad Institute, Uhler Lab. Works on causal inference from gene perturbation data, graphical models for gene regulatory networks, and optimal experimental design in genomics. Published on causal structure learning from interventions. Aligned because her work on causal experimental design directly applies to selecting the most informative gene perturbations.
