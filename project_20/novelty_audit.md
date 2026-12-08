# Novelty Audit — Project 20
## Robustness of Neural Population Coding Under Biological Variability

### Research Problem
Neural population codes (how groups of neurons represent information) are studied extensively, but most analyses assume stable tuning properties. How robust are population-level representations to biological variability across individuals, sessions, and experimental conditions?

### What's Been Solved
1. **Stringer et al. (2019)** — Large-scale calcium imaging in mouse visual cortex showing that neural responses are reliable across trials but variable across animals.
2. **Siegle et al. (2021)** — Neuropixels recordings across mouse brain regions establishing cross-area variability patterns.
3. **Ponce-Alvarez et al. (2023)** — Task-based population coding frameworks showing mixed selectivity in prefrontal cortex.
4. **Bathellier et al. (2024)** — Variability in olfactory representations across individuals and species.
5. **Cross-session alignment** (2024) — Deep learning methods (CPA, Suite2p) for aligning neural recordings across sessions.

### Strongest Existing Methods
- Canonical Correlation Analysis (CCA) for cross-session alignment
- Neural network-based alignment (CPA, jPCA)
- Factor analysis / demixing PCA for population structure
- Generalized Linear Models (GLMs) for tuning curves
- Information-theoretic measures (mutual information, decoding accuracy)

### Recent Results (2024-2026)
- Foundation models for neural data (Neural Data Transformers)
- Cross-species population coding comparisons
- Variability quantification in large-scale recording datasets

### Published Limitations
- Most studies use small numbers of animals (2-5 per condition)
- Cross-species comparisons are rare
- Sample size requirements for population-level conclusions are unknown
- Variability sources (genetic, developmental, experimental) are not disentangled

### Open-Source
- Suite2p, CaImAn: spike sorting and calcium imaging analysis
- Neo: neural data object model
- Elephant: spike train analysis
- BrainGlobe: atlas tools

### Datasets
- Allen Brain Observatory: visual cortex recordings
- DANDI Archive: distributed neural data
- Neuropixels datasets (Allen, IBL)
- CRCNS: collaborative research in computational neuroscience

### What Remains Unresolved
1. No systematic quantification of population code robustness across species
2. Sample size requirements for reproducible population conclusions are unknown
3. How neural variability constrains decoding accuracy is unclear

### Undergraduate Contribution
Analyze publicly available multi-animal Neuropixels or calcium imaging datasets to quantify how population coding reliability changes with the number of animals and sessions. Define a "reproducibility curve" showing how decoding accuracy scales with sample size.

### Novelty Label
Improved evaluation

### Lab Mapping
1. **Prof. Matteo Carandini** — UCL, Carandini Lab. Visual cortex population coding, cross-animal variability.
2. **Prof. Anne Churchland** — UC Irvine. Decision-making and population coding in cortex.
3. **Prof. Ian Goldstein** — Princeton. Neural variability and population dynamics.
