# Scoring — Project 11

## Research Relevance: 17/20
Multi-objective protein engineering sits at the intersection of active ML-for-science research and a real industrial need (thermally stable, active enzymes for therapeutics and biocatalysis). Protein engineering was a 2018 Nobel Prize area; ML-guided methods now dominate top venues (ProteinMPNN, Science 2022; ESM-3, Science 2025). The multi-objective extension is explicitly cited as an open challenge in recent papers (OmniGen, bioRxiv 2025; GFlowNet, bioRxiv 2024). High relevance to biotech, synthetic biology, and therapeutic development.

## Defensible Contribution Potential: 14/20
A benchmarking framework with a new Pareto-optimisation pipeline using existing predictors is technically defensible but not methodologically novel. If the benchmark reveals clear winners across protein families, the contribution rises to "improved evaluation". If the Pareto frontier reveals surprising trade-off patterns across families, it could shift to "potential biological discovery". The open-source package lowers the barrier for future work, which adds citation potential. Risk: the value depends on comparing diverse enough protein families to produce generalisable conclusions.

## Dataset Accessibility: 13/15
- SKEMPI v2: freely available, 167 complexes.
- MegaScale: Harvard Dataverse, 87 proteins, free registration.
- ProteinGym: GitHub + HuggingFace, free.
- PCBA/LIT-PCBA: public benchmark.
- PDBbind: free for non-commercial.
Gap: no single dataset covers all three objectives (stability, activity, binding) on the same protein set; the student would need to align datasets manually across proteins. Slight friction but solvable.

## Feasibility: 13/15
All building blocks are available as Python packages (ProteinMPNN, pymoo, scikit-learn). No wet-lab required — a computational-only project. The main risk is data harmonisation across MegaScale, SKEMPI, and ProteinGym, which have different formats and protein coverage. A motivated undergraduate with Python/ML experience can complete a working prototype in 3 months and a polished framework in 6 months. Supervision from someone with protein ML experience recommended.

## Evaluation Quality: 12/15
Benchmarking against baselines (weighted-sum, random, single-objective) is straightforward. Statistical tests (hypervolume indicator for Pareto fronts, Wilcoxon signed-rank) are well-established in the multi-objective literature. The limitation is the absence of a "ground truth" Pareto frontier to compare against — evaluation relies on surrogate predictor quality. If the student evaluates on proteins where experimental Pareto data exists (even if sparse), the evaluation improves significantly. Use of ProteinGym's held-out mutations adds credibility.

## Lab Relevance: 15/15
1. **Maranas group (Penn State)** — Multi-objective protein redesign is in their established toolkit (OptStochastic, PSP). Direct fit; they publish regularly in AIChE J, ACS SynBio, Proteins. Lab has access to experimental collaborators for validation.
2. **Samudrala group (UW)** — Focuses on multi-parameter protein design; would value a benchmarking contribution that tests trade-offs across objectives.
3. **Ward group (Bristol)** — Enzyme engineering with explicit stability-activity trade-off problem; benchmarking results could directly inform their design strategy.

## Total Score: 84/100

## Classification: **Supporting**
A well-scoped computational benchmarking project with strong relevance, feasible scope, and clear lab fit. The contribution is a high-quality evaluation rather than a new method or discovery, making it "supporting" — excellent for an undergraduate thesis or as a component of a larger PhD programme, but not a standalone flagship.
