# Scoring: Active Learning for Gene Perturbation Experiment Selection

## Scores (0–20 per criterion)

| Criterion | Score | Evidence |
|-----------|-------|----------|
| Research relevance | 18/20 | CRISPR perturbation screens are among the most resource-intensive experiments in functional genomics. The problem of experiment selection is urgent for every lab running screens. Active learning has broad applicability across network inference, drug screening, and synthetic biology. High impact potential. |
| Defensible contribution potential | 17/20 | Francis et al. (2023) demonstrated feasibility for single-gene CRISPRi; extending to combinatorial perturbations (GEARS) is a clear gap. Systematic comparison of acquisition functions on biological data is genuinely useful. The simulation framework (using real data as a held-out oracle) provides a realistic evaluation strategy. Risk: the contribution may be incremental relative to Francis et al. |
| Dataset accessibility | 18/20 | Replogle K562 CRISPRi dataset (GEO GSE153130) and Norman combinatorial CRISPR (DepMap) are freely available. GEARS provides pretrained models and data loaders. DepMap provides 1000+ cell line CRISPR screens. Simulated data generation is straightforward. |
| Feasibility | 16/20 | GEARS provides pretrained models with inference mode. Active learning loop is conceptually straightforward to implement. Main challenge is the computational cost of running GEARS inference iteratively over large candidate perturbation sets. A 6–9 month project is realistic with GPU access. |
| Evaluation quality | 17/20 | Can compare multiple acquisition functions across multiple datasets using standard metrics (network recovery, gene effect prediction error, sample efficiency curves). The active learning simulation framework provides a rigorous but practical evaluation. Real-world validation would require wet-lab collaboration (optional). |
| Lab relevance | 16/20 | Qi (Stanford CRISPR tools), Buenrostro (Harvard combinatorial perturbation), and Uhler (MIT causal experimental design) are all highly aligned. Qi Buenrostro labs develop the perturbation technologies; Uhler's work on causal experimental design is directly applicable. This project sits at the intersection of computational and experimental biology. |

**Total: 102/120**

## Classification: **Supporting**

This is a strong supporting project with near-flagship potential. The problem is well-motivated and the feasibility is high given the availability of pretrained models (GEARS) and data. The active learning simulation framework is a realistic evaluation approach that avoids requiring wet-lab collaboration. The project could be elevated to flagship status by (1) including an actual wet-lab validation of selected perturbations, or (2) developing a genuinely novel acquisition function that incorporates biological prior knowledge (gene ontology, protein-protein interactions) beyond standard Bayesian optimization criteria. As is, it provides excellent training in Bayesian optimization, surrogate modeling, and functional genomics — a solid supporting project with a clear path to flagship follow-up.
