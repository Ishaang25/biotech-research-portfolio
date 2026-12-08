# Scoring: Treatment-Induced Cancer Cell-State Transitions and Candidate Regulators of Resistance

## Scores (0-20 per criterion)

| Criterion | Score | Evidence |
|-----------|-------|----------|
| Research relevance | 18/20 | Treatment resistance is the central problem in oncology. Identifying regulators of resistance state transitions has direct therapeutic implications. Single-cell trajectory analysis is a rapidly growing field. High clinical relevance and fundamental scientific interest. |
| Defensible contribution potential | 18/20 | The gap between correlative regulon analysis (SCENIC) and causal identification of state transition drivers is real and important. CellOracle provides in silico perturbation capability; combining it with trajectory inference for resistance mechanism identification is a genuine advance. Validation against CRISPR data provides a strong evaluation strategy. |
| Dataset accessibility | 17/20 | Multiple single-cell datasets of treatment-naive vs. resistant cancer samples are publicly available (GEO, DepMap). SCENIC+ and CellOracle are open-source. CRISPR perturbation data from DepMap provides validation. Main limitation: longitudinal within-patient data is limited. |
| Feasibility | 15/20 | SCENIC+ and CellOracle are Python tools but have significant computational requirements and learning curves. Trajectory inference in noisy cancer data is challenging. Integration of multiple analysis steps (trajectory -> regulon -> in silico perturbation -> CRISPR validation) requires careful design. 6-9 month project is feasible with strong bioinformatics background. |
| Evaluation quality | 17/20 | Can evaluate predicted regulators against (1) known resistance mechanisms from COSMIC/GDSC, (2) CRISPR knockout effects from DepMap (do regulators affect drug sensitivity when knocked out?), (3) enrichment of predicted regulators in resistant vs. sensitive cell lines. Multiple validation strategies available. |
| Lab relevance | 17/20 | Tirosh (Weizmann, cell-state transitions), Weissman (MIT, Perturb-seq), and Sunyaev (HMS, cancer regulatory genomics) are all directly aligned. Tirosh's work on cell-state transitions is the foundation; Weissman's perturbation approaches provide the experimental validation framework. |

**Total: 102/120**

## Classification: Flagship

This project ranks as a flagship candidate. It addresses a high-impact problem (treatment resistance), has a genuine methodological contribution (causal identification of state transition regulators), and connects directly to therapeutic applications. The combination of trajectory analysis, regulon inference, in silico perturbation, and CRISPR validation provides a complete analysis pipeline. The project could potentially identify novel resistance regulators worthy of experimental validation. Risk: the analysis pipeline is complex and may require significant troubleshooting. Mitigation: start with a focused analysis on one cancer type with good data availability.
