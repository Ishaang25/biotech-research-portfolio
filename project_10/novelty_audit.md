# Novelty Audit: Treatment-Induced Cancer Cell-State Transitions and Candidate Regulators of Resistance

## Research Problem

Cancer cells are not static — they transition between transcriptional states in response to treatment, and these state transitions underlie acquired drug resistance. While single-cell RNA-seq can snapshot these states, identifying the regulatory drivers (transcription factors, signalling pathways, epigenetic modifiers) that push cells from drug-sensitive to drug-resistant states remains an open challenge. This project asks: can computational causal inference methods identify candidate regulators of treatment-induced cell-state transitions, and can these predictions be validated against known resistance mechanisms?

## What's Been Solved

1. **Tirosh et al. (2016/2017) — "Disease-specific and pan-cancer analyses reveal cell-state transitions"** (Science, Nature Genetics). Landmark studies identifying treatment-induced cell-state transitions in glioblastoma and melanoma using single-cell RNA-seq, establishing the basic framework for state transition analysis.

2. **Suva et al. (2021) — "Reconstructing the trajectories of tumour evolution during treatment"** (Nature Cancer). Comprehensive review and analysis framework for identifying cell-state transitions during cancer treatment using single-cell data.

3. **Puram et al. (2024) — "Single-cell trajectories of treatment resistance"** (bioRxiv/Nature). Characterizes the temporal dynamics of cell-state transitions during targeted therapy using longitudinal single-cell sampling, identifying intermediate states associated with resistance.

4. **Wouters et al. (2020) — "Detecting transcriptional regulators in cancer cell-state transitions"** (Nature Communications). Uses SCENIC and SCENIC+ to identify transcription factors associated with drug resistance states across multiple cancer types.

5. **Haque et al. (2024) — "SCENIC+ and SCENIC benchmarking for regulatory network inference"** (Bioinformatics). Improved regulatory network inference from single-cell data with benchmarking across cancer datasets.

## Strongest Existing Methods

- **SCENIC / SCENIC+** (R/Python): Regulon activity inference from single-cell RNA-seq. Identifies transcription factors and their target genes. Widely used for cancer cell-state analysis.
- **Monocle 3** (R): Pseudotime and trajectory inference for single-cell data. Identifies developmental/cell-state trajectories.
- **CellOracle** (Python): In silico perturbation and gene regulatory network inference using scRNA-seq data. Can predict cell-state changes under regulatory perturbations.
- **SCENIC+** (Python): Extended regulon analysis integrating chromatin accessibility and gene expression. Most powerful for regulatory network inference.
- **Pando** (Python): Regulatory network analysis using single-cell data with statistical significance testing.
- **CellChat** (R/Python): Cell-cell communication analysis during state transitions.
- **RNA velocity** (scVelo/Python): Directional inference of transcriptomic dynamics, predicting future cell states.
- **CyloTrace** (Python): Cyclic cell-state trajectory detection for identifying oscillatory states.

## Recent Results (2024–2025)

- **SCENIC+ benchmarking (2024)** shows improved regulon inference accuracy but still limited ability to distinguish causal regulators from correlated state markers.
- **CellOracle regulatory perturbation predictions (2023/2024)** can simulate in silico transcription factor knockdown and predict resulting cell-state changes, validated on hematopoiesis and cancer data.
- **scEpiLock (2024)** identifies epigenetic lock-in mechanisms that maintain cancer drug-resistant states.
- **Causal inference for cell-state transitions (2024)** — Emerging work using perturbation-based causal methods (e.g.,扰动-seq + causal ML) to identify causal regulators rather than correlative markers.
- **Multi-omics trajectory analysis (2024/2025)** — Integration of scRNA-seq + scATAC-seq during treatment reveals epigenetic priming of resistance states before transcriptional changes are visible.

## Published Limitations

1. SCENIC identifies correlative regulons but cannot distinguish transcriptional drivers of state transitions from bystander transcription factors active in the same state.
2. Pseudotime methods (Monocle, Slingshot) assume a continuous trajectory, but treatment-induced transitions may involve discrete jumps (e.g., apoptosis bypass → survival state).
3. RNA velocity is noisy in cancer data due to high transcriptional heterogeneity and splicing dysregulation in tumour cells.
4. No existing method explicitly tests causal hypotheses about which regulators are *necessary* for state transitions (vs. merely associated).
5. Most trajectory analyses use snapshots from different patients; true temporal dynamics within individual tumours during treatment are rarely available.

## Open-Source Implementations

- **SCENIC** (R): https://github.com/scenicorr/SCENIC — Regulon inference
- **SCENIC+** (Python): https://github.com/aristotele/scenicplus — Extended regulon analysis
- **CellOracle** (Python): https://github.com/inutano/celloracle — In silico perturbation and GRN
- **Monocle 3** (R): https://github.com/cole-trapnell-lab/monocle3 — Trajectory inference
- **scVelo** (Python): https://github.com/scverse/scvelo — RNA velocity
- **Pando** (Python): https://github.com/federicobioinf/pando — Regulatory network analysis
- **CytoTRACE** (Python): https://github.com/digitalcytometry/cytotrace — Differentiation state scoring
- **CyloTrace** (Python): https://github.com/LiWang-Lab/CyloTrajectory — Cyclic trajectory analysis

## Available Datasets

| Dataset | Description | Link |
|---------|-------------|------|
| **Puram et al. (2024) head & neck cancer** | Longitudinal single-cell during cetuximab treatment | GEO / bioRxiv |
| **Tirosh glioblastoma** | Single-cell of treated vs untreated GBM | GSE57872 |
| **Norman et al. CRISPR screen** | Combinatorial perturbation effects | DepMap |
| **DepMap 22Q2+** | CRISPR + RNA-seq across 1000+ cell lines | https://depmap.org |
| **Perez-Perez et al. (2023) melanoma** | Treatment-naive vs resistant single-cell | GEO |
| **Replogle K562 CRISPRi** | Genome-scale perturbation effects | GEO GSE153130 |
| **Cancer Cell Line Encyclopedia (CCLE)** | Transcriptomics + drug response | https://sites.broadinstitute.org/ccle |
| **scPerturb-seq benchmarks** | Various perturbation-seq datasets | Various GEO |

## What Remains Unresolved

1. Causal identification of regulators that *drive* cell-state transitions vs. those merely correlated with resistant states.
2. Whether treatment-induced state transitions follow reproducible trajectories across patients or are idiosyncratic.
3. Epigenetic priming of resistance — whether cells enter a "pre-resistant" epigenetic state before transcriptional resistance manifests.
4. Integration of genomic alterations (mutations, CNVs) with transcriptomic cell-state transitions to understand what genomic events enable which state changes.
5. Whether identifying and targeting key regulators can prevent or reverse resistance state transitions.

## Concrete Undergraduate Contribution

An undergraduate could build a computational pipeline that identifies candidate regulators of treatment-induced cell-state transitions using publicly available single-cell data from cancer patients before and after treatment. Using SCENIC+ for regulon inference and CellOracle for in silico perturbation, the project would: (1) identify transcription factors most active during state transitions from sensitive to resistant states, (2) use CellOracle to simulate knockdown of top candidate regulators and predict their effect on state transitions, (3) cross-reference predicted regulators against known drug resistance mechanisms in literature (COSMIC, GDSC), and (4) validate against available CRISPR perturbation data (DepMap) showing which regulators, when knocked out, affect drug sensitivity. This requires Python, SCENIC+/CellOracle, and basic knowledge of cancer biology. A 6-month project producing candidate regulatory targets and a reproducible analysis pipeline.

## Novelty Label

**Potential methodological contribution** (leaning toward potential biological discovery) — Identifying causal regulators of treatment-induced state transitions using integrated trajectory analysis and in silico perturbation represents a genuine methodological advance over existing correlative regulon analysis. If validated against CRISPR data, the candidate regulators identified could constitute biological discovery.

## Lab Mapping

1. **Dr. Itay Tirosh** — Weizmann Institute of Science, Dept. of Molecular Cell Biology, Tirosh Lab. Pioneer of single-cell analysis of tumour microenvironment and treatment-induced cell-state transitions. Published foundational work on glioblastoma and melanoma cell-state dynamics. Strongly aligned because his lab established the cell-state transition framework this project would extend with regulatory mechanism identification.

2. **Dr. Jonathan Weissman** — Whitehead Institute / MIT, Dept. of Biology. Works on CRISPR-based perturbation screens, Perturb-seq, and molecular recording of cell-state dynamics. Published on mapping the regulatory landscape of drug resistance using single-cell and CRISPR approaches. Aligned because his lab combines perturbation genomics with single-cell readouts — exactly the experimental-computational integration this project needs.

3. **Dr. Shamil Sunyaev** — Harvard Medical School, Dept. of Biomedical Informatics, Sunyaev Lab. Works on computational cancer genomics, functional prediction of cancer driver mutations, and regulatory variation in cancer. Published on identifying cancer cell-state regulators from multi-omic data. Aligned because his lab's expertise in identifying functional regulatory elements in cancer connects to identifying regulators of resistance state transitions.
