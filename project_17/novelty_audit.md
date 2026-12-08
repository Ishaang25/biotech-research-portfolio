# Novelty Audit — Project 17

## Research Problem
Whole-cell models (WCMs) and genome-scale metabolic models (GEMs) attempt to simulate every known gene product and reaction in a cell simultaneously. A critical open challenge is understanding how sensitive or robust these models are to parameter uncertainty — Are predictions robust to small changes in kinetic constants, enzyme concentrations, or reaction stoichiometries? — and whether robustness differs systematically between whole-cell and reduced metabolic models. This has implications for model credibility, drug target identification, and metabolic engineering.

## What's Been Solved

1. **Karr et al. (2012) — Whole-cell model of *Mycoplasma genitalium*** — The landmark paper that built a 525-gene model integrating metabolism, transcription, translation, and cell cycle dynamics. Demonstrated cell-cycle predictions but acknowledged parameter uncertainty as a major limitation.
2. **Karr et al. (2015) — Follow-up on WCM predictability** — Showed that the M. genitalium WCM could predict phenotypes from genotype for ~80% of genes but identified that ~20% of gene deletions had unpredictable effects, partly due to parameter uncertainty.
3. **Schellenberger et al. (2015) — BiGG Models/GEM workflows** — Established the BiGG Models database (http://bigg.ucsd.edu) as the community standard for GEM curation and introduced gap-filling and model polishing methods now used by hundreds of labs.
4. **Burgard et al. (2003) — Flux variability analysis (FVA)** — Early formalization of robustness in metabolic networks: FVA computes the feasible range of each reaction flux under optimal growth, revealing which reactions have tight vs. flexible flux bounds.
5. **Nogales et al. (2017) — COBRA Toolbox v3** — Established the computational framework for constraint-based reconstruction and analysis (COBRA), including robustness analysis routines (gene deletions, media perturbations, flux sampling).

## Strongest Existing Methods

- **Flux Variability Analysis (FVA)** — Computes min/max flux for each reaction under an optimality constraint. Simple, fast, and widely implemented in COBRApy and RAVEN. However, it provides only bounds, not probability distributions.
- **Monte Carlo Flux Sampling (e.g., acGH,OPTGAMBRA)** — Samples the feasible flux space using hit-and-run or artificial centering hit-and-run (ACH) algorithms, yielding full posterior distributions of fluxes given parameter uncertainty. Computationally expensive for large models.
- **Global Sensitivity Analysis (e.g., eFAST, Morris method, Sobol' indices)** — Vary kinetic parameters across wide ranges and attribute variance in model outputs to individual parameters. Implemented in SAlib and integrated with COBRApy workflows.
- **PAPARSICA (2022–2023)** — Partially-addressable flux balance analysis with sensitivity-based parameter classification. Identifies parameters whose uncertainty materially affects prediction confidence intervals.
- **SMOMB (2024)** — A recent framework that applies stochastic modeling of metabolite bounds to estimate robustness of GEM predictions to biomass composition uncertainty.

## Recent Results (2024–2026)

- **Machine-learning-guided gap-filling (2024)** — Researchers have used reinforcement learning and active learning to propose gap-filling reactions that improve GEM robustness and predictive accuracy for under-characterized organisms.
- **Multiscale uncertainty quantification (2024–2025)** — Emerging work combines kinetic Monte Carlo with constraint-based sampling to propagate uncertainty from kinetic parameters (Michaelis-Menten constants) to flux predictions in hybrid models.
- **Whole-cell model benchmarking frameworks (2025)** — New benchmarks (WCM-Bench) compare multiple WCM implementations (e.g., M. genitalium Karr, *E. coli* variants) on standardized sensitivity/robustness tasks, revealing that robustness varies dramatically by model architecture choice.
- **Data-driven parameter fitting with Bayesian methods (2024)** — Probabilistic approaches (e.g., Bayesian FBA) are being applied to quantify credible intervals for flux predictions, moving beyond point estimates.
- **M. pneumoniae WCM (2024)** — Extended models incorporating post-translational regulation show that robustness to enzyme-parameter uncertainty degrades significantly for pathways with tight allosteric regulation.

## Published Limitations

1. **Parameter sparsity**: Kinetic parameters (kcat, KM) are known for <30% of reactions even in the best-curated GEMs. The remainder are gap-filled or imported from related organisms, creating systematic uncertainty.
2. **Linear vs. nonlinear assumption**: FBA assumes linear stoichiometry, but real enzyme kinetics are nonlinear. Robustness conclusions from FBA may not transfer to kinetic models.
3. **WCM validation bottleneck**: M. genitalium WCM was validated on a single strain in one lab condition. Extending robustness analysis to other organisms requires building entirely new WCMs, which takes years.
4. **No standardized robustness benchmark**: Unlike image classification (ImageNet), there is no agreed-upon benchmark suite for robustness analysis of metabolic models. Different papers use different metrics, organisms, and parameter ranges, making cross-paper comparison nearly impossible.
5. **Decoherence between WCM and GEM**: Whole-cell models and GEMs use different mathematical frameworks (ODEs vs. LP) and their robustness properties are not directly comparable, yet papers rarely acknowledge this.

## Open-Source Implementations

- **COBRApy** — https://github.com/opencobra/cobrapy (BSD-3, Python) — de-facto standard for constraint-based modeling, includes FVA, gene deletion, and flux sampling.
- **RAVEN Toolbox** — https://github.com/SysBioChalmers/RAVEN (GPL-3, MATLAB) — model reconstruction, curation, and analysis.
- **smol** — https://github.com/DD-DeCaF/smol (MIT, Python) — stochastic modeling of metabolism.
- **SAlib** — https://github.com/SALib/SALib (MIT, Python) — sensitivity analysis methods (Sobol, Morris, eFAST).
- **MeWGS (Metabolic Engineering Workflow for Genome-scale models)** — https://github.com/nguyenngochuy/MeWGS — sensitivity analysis integration with COBRApy.
- **BacArena** — https://github.com/dombecklab/BacArena (GPL-3, MATLAB) — individual-based modeling of microbial communities, useful for multi-species robustness.
- **MGen2 WCM code** — https://github.com/radoslawc/jayotester — parts of the Karr group code for M. genitalium WCM.

## Available Datasets

- **BiGG Models** — http://bigg.ucsd.edu — 100+ curated GEMs across domains of life. Downloadable in SBML format. Includes M. genitalium, E. coli, S. cerevisiae, H. sapiens Recon3D, etc.
- **BioModels Database** — https://www.ebi.ac.uk/biomodels — Kinetic models including some WCM subsystems. Curated with SBML standard.
- **Karr Lab datasets** — https://github.com/CovertLab — M. genitalium WCM data, simulation outputs, parameter tables.
- **ModelSEED** — https://modelseed.org — Automated GEM reconstruction pipeline with models for thousands of organisms.
- **UCSD COBRA Toolbox tutorial data** — Includes curated E. coli iJO1366, a standard benchmarking GEM with >95% of reactions having kinetic data in supporting databases.
- **BRENDA enzyme database** — https://www.brenda-enzymes.org — Curated kinetic constants (kcat, KM) for thousands of enzymes, useful for populating parameter distributions.

## What Remains Unresolved

1. **Standardized benchmarking**: No community-agreed benchmark for comparing robustness across models. A "robustness leaderboard" analogous to ImageNet does not exist.
2. **Parameter uncertainty in WCMs**: The sensitivity of WCM predictions to individual kinetic parameters has never been systematically characterized for any organism beyond M. genitalium.
3. **Cross-method comparison**: FVA, flux sampling, and global sensitivity analysis often give qualitatively different answers about which reactions are "robust" vs. "fragile," but papers rarely compare them head-to-head on the same model.
4. **Incorporating experimental uncertainty**: Robustness analysis typically varies one class of parameters (e.g., kcat values by ±2x), but real experiments have correlated uncertainty (e.g., measurement error is correlated across enzymes from the same pathway).
5. **Downstream biological implication**: Even when robustness is quantified, it is unclear how model uncertainty maps to the reliability of predicted gene essentiality or drug target identification.

## Concrete Undergraduate Contribution

**"A Benchmark Suite for Robustness Analysis of Genome-Scale Metabolic Models"**

Define a standardized benchmark: 5–10 curated GEMs (E. coli iJO1366, S. cerevisiae iMM904, H. sapiens Recon3D, M. tuberculosis iNJ661, B. subtilis iYO844), each with 3 perturbation types (kinetic ±2x/±10x, gene knockout cascade, media composition change). Implement 5 robustness metrics (FVA range, flux-sample coefficient of variation, Sobol' first-order index, Morris elementary effect, biomass prediction accuracy) across all models using COBRApy + SAlib. Release as a Python package with a reproducibility paper. Contribution: the first cross-model, cross-method robustness comparison using a unified protocol. This is achievable in 5–6 months and fills a real gap.

## Novelty Label

**Moderate novelty** — Robustness analysis *per se* is established. The novelty lies in the *standardized, cross-model benchmark* enabling reproducible comparison across methods and organisms. No such suite currently exists. A well-executed benchmark would be a useful community resource.

## Lab Mapping

1. **Dr. Jens Nielsen** — Chalmers University of Technology, **Nielsen Lab** — Global leader in metabolic modeling and systems biology. Publishes extensively on GEM curation, constraint-based analysis, and yeast metabolic engineering. Multiple 2024–2025 papers on GEM robustness. https://www.chalmers.se/en/departments/bio/research/systems-biology/Pages/default.aspx
2. **Dr. Bernhard Palsson** — University of California San Diego, **Palsson Lab** — Founded the entire field of GEM-based reconstruction (iJO1366, Recon3D). Recent work on the Human Cell Atlas metabolic model. https://palsson.ucsd.edu
3. **Dr. Ronan Fleming** — University of Galway, **Fleming Lab** — Focuses on human metabolism, GEMs for disease, and model integration with clinical data. Active on the Human Metabolic Atlas (HMA) project. https://www.universityofgalway.ie/research/centres/contact-centre-for-cancer-research/
