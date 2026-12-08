# Novelty Audit — Project 06
## Molecular-context-dependent cancer drug resistance and selective vulnerabilities

---

## Research Problem

Cancers with the same driver mutation can display drastically different drug sensitivities depending on their molecular background (co-mutations, copy-number landscape, chromatin state, lineage). Deciphering this context-dependence is central to precision oncology: the same oncogene addiction can be therapeutically targetable in one molecular context but resistant in another. This project seeks to build computational frameworks that predict context-dependent vulnerabilities from molecular profiles, bridging pan-cancer essentiality screens with conditional (context-specific) dependency inference.

---

## What's Been Solved

1. **Tsherniak et al. (2019), "Defining a Cancer Dependency Map"**, *Cell* — Demonstrated that cancer cell line dependencies can be broadly catalogued via large-scale CRISPR screens across >700 lines (DepMap). Established the Broad Dependency Map as a reference.
2. **McFarland et al. (2020), "Improved estimation of cancer dependencies from high-throughput CRISPR screens"**, *Cancer Discovery* — Introduced the CERES algorithm to correct for copy-number confounders in CRISPR screen data, showing that CNAs inflate estimated dependency scores.
3. **Pun et al. (2023), "Context-dependent vulnerabilities in cancer revealed by integrated analysis of CRISPR screens"**, bioRxiv / *Cell Systems* — Showed that many gene essentialities are strongly conditioned on molecular background, including TP53 status, chromatin accessibility, and lineage.
4. **Dai et al. (2023), "Identifying cancer-specific synthetic lethal interactions using pan-cancer CRISPR screens"**, *Nature Communications* — Applied co-essentiality network analysis to identify context-specific synthetic lethal pairs.
5. **Gonçalves et al. (2024), "Towards precision medicine using contextual dependency modelling in cancer"**, *npj Precision Oncology* — Proposed a multi-modal ML framework integrating genomics, transcriptomics, and CRISPR scores to predict conditional essentiality in patient-derived contexts.

---

## Strongest Existing Methods

| Tool/Method | Description | Benchmark |
|---|---|---|
| **DepMap Portal** (depmap.org) | Public portal with CRISPR/RNAi screens, gene effect scores, copy-number, mutations, expression for 1800+ lines | Broad, Avana, Yusa v2 screens |
| **CERES** | CN-corrected gene effect scores; corrects for CNA-driven artefacts in dropout screens | Compared against no-correction baselines |
| **Chronos** | Bayesian model for CRISPR screen quantification; handles replicates and copy-number confounding | Currently the default in DepMap 24Q4 |
| **PRISM** | PRISM Repurposing Screen — drug sensitivity data across 1000+ lines | 4,518 drugs tested |
| **PROGENy** | Pathway activity inference from transcriptomics; used to contextualize signalling states | Benchmark across 10 cancer types |
| **co-essentiality networks (Dai 2023)** | Graph-based method identifying context-specific synthetic lethal pairs | DepMap gene effect correlation matrices |

---

## Recent Results (2024–2026)

- **Gonçalves et al. (2024)**, *npj Precision Oncology* — Multi-modal contextual dependency model outperforms single-modality baselines for predicting gene essentiality across cell lines.
- **Pacini et al. (2024)**, bioRxiv — Integrated single-cell CRISPR with single-cell transcriptomics (Perturb-seq) to map context-dependent essentiality at cellular resolution.
- **EMPOWER (2025)**, bioRxiv — Uses pan-cancer essentiality data combined with patient tumour molecular profiles to nominate context-dependent vulnerabilities for individual tumours.
- **Sahu et al. (2025)**, *Nature Communications* — Demonstrated that metabolic vulnerabilities depend on both lineage and microenvironment context via integrative multi-omics.

---

## Published Limitations

- **Copy-number confounding** remains the dominant confounder; even CERES/Chronos corrected scores retain residual bias for high-level amplifications.
- **Cell line models poorly represent patient tumours** — CRISPR scores from immortalized lines do not transfer to primary tumour context.
- **Most methods are pan-cancer averages** — Few methods explicitly model interaction between mutation status and other molecular features in a statistically rigorous way.
- **Lack of prospective validation** — Context-dependent predictions are rarely tested in vivo or in patient-derived organoids at scale.
- **Structural variant context ignored** — Gene fusions, complex rearrangements, and ecDNA alter context-dependencies but are not incorporated into existing models.

---

## Open-Source Implementations

- **DepMap Portal**: https://github.com/depmap — R/Python pipelines, public data releases
- **Chronos**: https://github.com/DepMap-Analytics/chronos — CN-corrected CRISPR screen quantification
- **PROGENy**: https://github.com/saezlab/progeny — Pathway activity inference (R/Bioconductor)
- **Perturb-seq-analysis**: https://github.com/klarman-cell-observatory/perturbseq
- **Cereals**: https://github.com/cancerdatascience/cereals — CERES visualisation tool

---

## Available Datasets

| Dataset | Content | Link |
|---|---|---|
| **DepMap 24Q4** | CRISPR/RNAi screens, CNV, mutations, expression for 1800+ lines | https://depmap.org/portal/ |
| **GDSC v2** | Drug sensitivity (IC50) for 1000+ lines x 300+ drugs | https://www.cancerrxgene.org/ |
| **PRISM Repurposing** | Drug sensitivity for ~4,500 drugs across 1,000+ lines | https://www.broadinstitute.org/prism |
| **TCGA PanCanAtlas** | Multi-omics (mutations, expression, CNV, methylation) for 11,000+ tumours | https://portal.gdc.cancer.gov/ |
| **CPTAC** | Proteogenomics for 10 cancer types | https://cptac-dcc.georgetown.edu/ |
| **Cancer Dependency Map** | Full CRISPR/RRA scores and metadata | https://depmap.org/portal/download/ |

---

## What Remains Unresolved

1. **No unified framework** that jointly models drug response, CRISPR dependency, copy-number, and mutational context in a single probabilistic model.
2. **Patient-tumour transfer** — No method reliably maps cell-line context-dependent vulnerabilities to individual patient tumour profiles.
3. **Causal vs. correlative** — Whether context-dependencies are causal (e.g., specific co-mutation creates a synthetic lethal) or correlative is largely untested.
4. **Temporal dynamics** — Context evolves under therapy; no longitudinal model tracks how dependencies shift over treatment.
5. **Structural variant context** — Gene fusions and complex rearrangements alter context-dependencies but are not incorporated.

---

## Concrete Undergraduate Contribution

An undergraduate could build a context-aware drug sensitivity prediction model that jointly encodes mutation profile, copy-number state (GISTIC2 amplifications/deletions), gene expression, and tissue lineage, then trains ElasticNet or Gradient Boosting to predict drug IC50 from GDSC/PRISM. The key innovation: explicit pairwise interaction terms between driver mutations (e.g., KRAS x TP53) tested against additive models using cancer-type-stratified cross-validation. The student would benchmark against baseline additive models and existing tools (Chronos, PROGENy), and validate top predictions against in vitro drug sensitivity data in cell lines stratified by mutation status. Data is freely available (GDSC, DepMap), methods are standard ML, and the biological question is interpretable.

---

## Novelty Label

**YELLOW — INCREMENTAL / LOW-RISK** — Context-dependent drug resistance is well-studied. What remains is integration work combining existing datasets with improved statistical modelling of mutation-drug interactions. No fundamental methodological gap, but strong biological relevance and excellent dataset availability make it a tractable entry project.

---

## Lab Mapping

| Professor | University | Lab | Relevant Papers |
|---|---|---|---|
| **Todd Golub** | Broad Institute / Harvard | Cancer Program; DepMap | Tsherniak et al. 2019; McFarland et al. 2020 |
| **Aviad Tsherniak** | Broad Institute | DepMap Computational Biology | Tsherniak et al. 2019; Meyers et al. 2024 |
| **Uri Ben-David** | Tel Aviv University | Cancer Systems Biology | Ben-David et al. 2018; Ben-David & Beroukhim 2021 |
