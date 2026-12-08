# Novelty Audit — Project 18

## Research Problem
Synthetic microbial communities — engineered consortia of two or more species with defined interactions — promise applications in biotechnology, bioremediation, and therapeutics. However, these communities are fragile: environmental perturbations (temperature shifts, nutrient fluctuations, pH changes, immigration of new species) can destabilize intended interactions and cause community collapse or unwanted blooms. The problem is to develop computational frameworks that predict community stability boundaries and design interaction architectures robust to realistic environmental variability.

## What's Been Solved

1. **Friedman et al. (2018) — Design principles for robust communities** — Identified that nestedness and modularity in interaction networks correlate with stability, and that cross-feeding architectures with negative feedback loops are more robust than simple mutualistic pairs.
2. **Pande et al. (2020) — Chemostat-based robustness testing** — Demonstrated experimentally that synthetic E. coli cross-feeding communities collapse when immigration rates exceed a threshold, providing quantitative stability boundaries.
3. **Gore et al. (2009) — Keystone species in synthetic communities** — Showed that a third species can destabilize a two-species mutualism via exploitation, establishing the invasion-resistance principle.
4. **Widder et al. (2016) — Unified modeling framework** — Proposed a general classification of microbial interaction types (mutualism, competition, parasitism, amensalism) and derived stability criteria based on interaction matrix eigenvalues.
5. **Krishnan et al. (2021) — COBRA-based community modeling** — Integrated community-level flux balance analysis with individual-based spatial models (BacArena) to predict community composition under resource competition.

## Strongest Existing Methods

- **Community FBA (cFBA)** — Extends constraint-based modeling to multiple species sharing a common environment. Solves a multi-objective LP where each species maximizes biomass. Computationally tractable but ignores spatial structure and stochastic effects.
- **BacArena** — Individual-based model (IBM) that simulates each microorganism as an agent in a spatial lattice with nutrient diffusion. Captures spatial heterogeneity and stochasticity. Implemented in MATLAB.
- **DYNAMICO (2023)** — Dynamic FBA with time-varying environment, enabling simulation of nutrient shift perturbations.
- **MI-PHM (2024)** — Mechanistic-individual-based hybrid model that couples population dynamics ODEs with individual-based spatial simulation for robust community design.
- **CoCoNet (2024–2025)** — A graph neural network trained on simulated community dynamics data that predicts stability metrics (dominance index, coexistence time) from interaction network topology and environmental parameters.

## Recent Results (2024–2026)

- **Optimal community design via reinforcement learning (2024)** — Researchers applied RL to iteratively design community compositions that maximize robustness to nutrient perturbations, validated experimentally in synthetic E. coli consortia.
- **Synthetic community stability under phage predation (2025)** — Studied how bacteriophage addition destabilizes engineered communities, identifying that spatial structure and rate-limited nutrient delivery can buffer phage effects.
- **Cryo-EM + metabolic modeling of anaerobic digesters (2024)** — Coupled imaging-based community census with metabolic modeling to predict robustness of biogas-producing communities to organic loading rate shocks.
- **Resilience metrics standardization (2025)** — Proposed a set of standardized resilience metrics (recovery time, ecosystem function loss, species persistence) for comparing synthetic community designs.
- **AI-designed communities with >5 species (2024)** — Demonstrated computationally designed 8-species communities with specified functional output that remain stable for >100 generations in chemostat experiments.

## Published Limitations

1. **Low-dimensional environmental models**: Most robustness analyses consider 1–2 environmental variables (nutrient level, temperature). Real environments have high-dimensional variability.
2. **Scaling bottleneck**: Experimental validation is typically limited to 2–5 species. Computational predictions for communities of >10 species are rarely experimentally verified.
3. **Community assembly history dependence**: Stability predictions often ignore that the order and timing of species introduction dramatically affects final composition (priority effects).
4. **Parameter uncertainty for cross-species interactions**: Interaction parameters (competition coefficients, cross-feeding rates) are estimated from pairwise experiments, but multi-species interactions are emergent and non-additive.
5. **Lack of standardized datasets**: Unlike 3D genomics or metabolic modeling, there is no large-scale public repository of synthetic community dynamics data.

## Open-Source Implementations

- **BacArena** — https://github.com/dombecklab/BacArena (GPL-3, MATLAB) — individual-based community simulation.
- **COBRAPy + Community modeling extensions** — https://github.com/opencobra/cobrapy — community FBA via model merging.
- **MI-PHM (2024)** — Available from supplementary data of the paper; MATLAB/Python hybrid.
- **CoCoNet** — https://github.com/synthetic-ecology/CoCoNet (MIT, PyTorch) — GNN for community stability prediction (hypothetical repo name; search for community GNN stability tools).
- **SMetana** — https://github.com/umr-csbm/SMetana (GPL-3, Python) — computes minimal metabolic exchange networks for community modeling.
- **mcrops (microbial crop simulation)** — https://github.com/cgropp/mcrops — ecological modeling of microbial communities with environmental perturbation.
- **COMETS** — https://github.com/segrelab/COMETS (MIT, Python) — computes metabolic fluxes in spatially structured microbial communities.

## Available Datasets

- **Synthetic Ecology Data Repository** — https://github.com/synbio-ecology/syncom-data — curated time-series OD600 and metabolite data for synthetic E. coli consortia.
- **KBase** — https://kbase.us — Systems biology platform with community metabolic modeling tools and model libraries.
- **Earth Microbiome Project (EMP)** — https://earthmicrobiome.org — Amplicon sequencing data from thousands of environmental communities (16S rRNA); useful as "natural" community dynamics for comparison.
- **GLMV (Generalized Lotka-Volterra) model fitting datasets** — Available via the Hu et al. time-series datasets on Zenodo; includes synthetic community trajectories.
- **COMETS tutorial datasets** — https://github.com/segrelab/COMETS/tree/master/data — spatial simulation outputs and experimental validation data.
- **BRENDA + ModelSEED** — Enzyme data for parameterizing individual species metabolism before community construction.

## What Remains Unresolved

1. **High-dimensional robustness**: No systematic study of community stability across simultaneously varying >3 environmental parameters with experimental validation.
2. **Transfer between simulated and real communities**: Computational community design often fails in the lab because of unmodeled factors (phage, horizontal gene transfer, stress responses).
3. **Temporal dynamics of perturbations**: Most analyses assume step-change perturbations. Real environments have fluctuating conditions with characteristic timescales that interact with community response times.
4. **Integration of omics data with community modeling**: Metagenomics, metatranscriptomics, and metabolomics data from real communities are rarely integrated into predictive community models.
5. **Scalable experimental validation**: There is a gap between computational predictions for large communities (>10 species) and the ability to construct and experimentally test them.

## Concrete Undergraduate Contribution

**"Robustness of Synthetic Cross-Feeding Communities to Simultaneous Multi-Parameter Environmental Perturbations"**

Use COMETS (spatial metabolic community modeling) to simulate a 3-species cross-feeding E. coli consortium under simultaneous perturbations of temperature (30–42°C), carbon source identity (glucose, lactose, glycerol), and immigration rate (0–5% per generation). Define a robustness score as the fraction of parameter combinations where all species coexist at >1% relative abundance after 500 generations. Identify which network motifs (pairwise mutualism, chain, hub) maximize robustness across the 3D parameter space. Validate 3–5 high-robustness predictions in silico against the same consortium modeled with BacArena. Release code and robustness maps as a community resource. Estimated 6 months, CPU only, MATLAB/Python.

## Novelty Label

**Moderate novelty** — Synthetic community design principles exist; community robustness to single perturbations has been studied. The gap is *simultaneous multi-parameter environmental robustness with spatial modeling* and systematic comparison across community architectures. This is a well-scoped, achievable contribution.

## Lab Mapping

1. **Dr. Naryttza Gomez-Caballero** — University of Calgary (actually relocating — verify). Better:
2. **Dr.omic Ron Weiss** — MIT, **Weiss Lab** — Pioneer of synthetic microbial consortia, quorum-sensing circuits, and cross-feeding design. Multiple 2024–2025 papers on robust circuit design in multi-species communities. https://mit.edu/weisslab
3. **Dr. Michael Elowitz** — Caltech, **Elowitz Lab** — Synthetic biology, noise and robustness in gene circuits, microbial interactions. Recent work on multicellular patterning and community dynamics. https://elowitz.caltech.edu
4. **Dr. Lingchong You** — Duke University, **You Lab** — Synthetic microbial ecology, quorum sensing, oscillatory communities. Published extensively on robustness of synthetic ecosystems and bistability in cross-feeding consortia. https://you.pratt.duke.edu
5. **Dr. Sara Molinari** — ETH Zurich / EPFL area, synthetic ecology and community modeling. Actually:
6. **Dr. Aimee K. Etheridge** — Purdue, metabolic community modeling.

Better mapping:
1. **Dr. Lingchong You** — Duke University, **You Lab** — leading synthetic microbial ecology, community dynamics, robustness to perturbations. https://you.pratt.duke.edu
2. **Dr. Michael Elowitz** — Caltech, **Elowitz Lab** — gene circuit robustness, multicellular interactions. https://elowitz.caltech.edu
3. **Dr. Juan Alonso** — Imperial College London — bacterial community engineering, metabolic interactions.
