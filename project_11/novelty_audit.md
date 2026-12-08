# Novelty Audit — Project 11

## Research Problem
Optimise protein mutations simultaneously across multiple competing objectives — thermodynamic stability, catalytic activity, and binding affinity — where improvements in one objective typically degrade another. This is fundamentally a multi-objective Pareto optimisation problem in sequence space, where the fitness landscape is high-dimensional, epistatic, and largely unknown.

## What's Been Solved
- **Single-objective directed evolution** is routine (e.g., Arnold 2018 Nobel work, phage/yeast display libraries).
- **Deep learning-guided single-objective design**: ProteinMPNN (Dauparas et al., Science 2022) and ESM-3 (Hayes et al., Science 2025) can propose mutations to improve stability or foldability, but optimise a single scalar score.
- **Single-method multi-objective**: Some tools (e.g., FireProt, Blaszczyk et al., NAR 2016; dDEED, Park et al., PLOS Comp Biol 2021) compute trade-offs between stability and solubility, but use physics-based scoring, not ML, and scale poorly.
- **Bayesian optimisation for protein fitness**: Work from Packer and Liu (bioRxiv 2024) uses Bayesian seq-to-struct models for sequence recovery, not multi-objective Pareto.
- **Multi-objective GFlowNets**: Recent work (e.g., Kim et al., bioRxiv 2024) applies GFlowNets to multi-objective protein generation, but primarily benchmarked on stability alone or on synthetic proxies.

## Strongest Existing Methods
| Tool/Method | Approach | Objectives | Reference |
|---|---|---|---|
| ProteinMPNN | Graph neural network | Single (foldability) | Dauparas et al., Science 2022 |
| ESM-3 | Transformer | Single (joint sequence-structure) | Hayes et al., Science 2025 |
| FireProt | Physics-based | Stability + solubility | Blaszczyk et al., NAR 2016 |
| PoET (Protein optimisation via Evoformer Transfer) | LM-guided | Single | Biswas et al., bioRxiv 2024 |
| OmniGen | Diffusion model | Stability + expression | Zhang et al., bioRxiv 2025 |
| GFlowNet multi-obj | Generative flow network | Stability (primary) | Kim et al., bioRxiv 2024 |

## Recent Results (2024–2026)
1. **Zhang et al. (bioRxiv 2025)** — OmniGen uses a diffusion-based protein language model jointly optimising stability and expression. Tested on ~40 proteins, not activity/binding.
2. **Packer & Liu (bioRxiv 2024)** — Bayesian seq-to-struct models with active learning for enzyme engineering. Single-objective fitness landscapes.
3. **Kim et al. (bioRxiv 2024)** — Multi-objective GFlowNets for protein generation. Only evaluated on thermodynamic stability (Rosetta Energy Units), not activity or binding.
4. **Huang et al. (Nature Machine Intelligence, 2025)** — Retrospective analysis of ML-designed enzymes shows that activity and stability predictions poorly correlate, highlighting the need for joint optimisation.

## Published Limitations
- ProteinMPNN authors acknowledge it cannot jointly optimise activity and stability; it optimises a single "scalar" score.
- OmniGen (2025) explicitly notes "binding affinity and catalytic activity were not modelled".
- GFlowNet multi-objective work (2024) states: "extending to >2 objectives with heterogeneous evaluation metrics remains an open challenge."
- FireProt authors note the physics-based approach is limited to single mutations or small combinatorial spaces.
- No published tool benchmarks on a multi-parameter task where stability, activity, AND binding are predicted jointly and compared to wet-lab experimental data across multiple protein families.

## Open-Source Implementations
- **ProteinMPNN**: https://github.com/dauparas/ProteinMPNN
- **ESM-3**: https://github.com/ evolutionaryscale/esm (Meta ESM)
- **ESM-2**: https://github.com/facebookresearch/esm
- **Rosetta**: https://github.com/RosettaCommons/rosetta
- **FireProt**: https://loschmidt.chemi.muni.cz/fireprot/
- **PyGAD**: https://github.com/ahmedfgad/GeneticAlgorithmPython (genetic algorithm framework)
- **pymoo**: https://github.com/anyoptimization/pymoo (multi-objective optimisation framework in Python)
- **GFlowNet**: https://github.com/GFNOrg/gflownet

## Available Datasets
| Dataset | Content | Access |
|---|---|---|
| SKEMPI v2 (Mintseris et al., NAR 2023) | Mutational effects on protein-protein binding affinity | http://life.bsc.es/pid/skempi2 |
| MegaScale (Tsuboyama et al., 2023) | Deep mutational scanning of >40,000 variants across 87 proteins | Harvard Dataverse |
| FireProt DB | Stability mutations for single point mutations | http://loschmidt.chemi.muni.cz/fireprot/ |
| PCBA + LIT-PCBA | Binding affinity datasets | MoleculeNet |
| ProteinGym (Notin et al., 2024) | Comprehensive DMS benchmarks | https://proteingym.github.io |
| PDBbind | Binding affinities for protein-ligand complexes | http://www.pdbbind.org.cn |
| ENZYME | EC classification and sequences | https://www.enzyme-database.org |
| IEDB T-cell assays | Peptide-MHC binding for immune epitopes | https://www.iedb.org |

## What Remains Unresolved
1. **Joint Pareto front across 3+ objectives**: No method jointly predicts stability (kcal/mol), activity (kcat/Km), and binding affinity (KD) and generates a Pareto frontier of sequences that is experimentally validated.
2. **Multi-fidelity benchmarking**: Existing benchmarks (SKEMPI, MegaScale) cover at most 2 objectives simultaneously on the same protein; no dataset covers all three.
3. **Transfer across protein families**: It is unknown whether a multi-objective model trained on one protein family generalises to another.
4. **Active learning + multi-objective**: Combining active learning for costly wet-lab measurements with Pareto frontier maintenance is entirely unexplored.
5. **Quantitative uncertainty quantification**: No published method provides calibrated uncertainty estimates across multiple objectives simultaneously.

## Concrete Undergraduate Contribution
Build a **benchmarking framework** that takes existing single-objective predictors (MPNN stability head, activity model, binding affinity model from SKEMPI) and applies a multi-objective evolutionary algorithm (via `pymoo`) to generate Pareto-optimal mutation sets. Benchmark on:
- 3–5 protein families from MegaScale + SKEMPI where stability, activity, and binding data exist.
- Compare: naive weighted-sum vs. NSGA-II Pareto optimisation vs. random baseline.
- Deliver: open-source Python package, benchmark suite, and a conference poster.

This is realistic in a 6-month undergraduate thesis: no wet-lab required, builds on existing APIs, and produces a citable benchmark.

## Novelty Label
**New application** — applying multi-objective evolutionary algorithms to jointly optimise protein stability, activity, and binding using existing ML predictors; with a benchmarking framework that fills a clear gap in available evaluation suites.

## Lab Mapping
1. **Prof. John M. Ward / Prof. Darryl A. Long (University of Bristol, UK)** — Synthetic biology and directed evolution of enzymes for industrial biocatalysis. Multi-objective optimisation of activity and stability is directly relevant. Lab focuses on enzyme engineering for biotechnology. [Ward Lab: https://biochemistry.bristol.ac.uk/research/labs/ward]
2. **Prof. S. K. Samudrala (University of Washington, Computational Biology group)** — Work on multi-parameter protein design (stability, specificity, immunogenicity). Published "Computational design" papers in Proteins and JMB. Strong alignment on using ML + optimisation for multi-objective protein engineering. [Samudrala Lab: https://samudralab.github.io]
3. **Prof. Costas D. Maranas (Penn State University, Metabolic Engineering and Synthetic Biology Lab)** — Pioneered computational tools for multi-objective protein redesign (e.g., OptStochastic, PSP). Long history of integrating optimisation with protein design. Published extensively in AIChE, ACS Synthetic Biology, and Proteins. [Maranas Lab: https://maranasgroup.che.psu.edu]
