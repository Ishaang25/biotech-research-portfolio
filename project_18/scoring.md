# Scoring — Project 18: Synthetic Microbial Community Robustness

| Criterion | Score (0-20) | Rationale |
|---|---|---|
| Research relevance | 16 | Synthetic microbial communities are important for biotechnology, bioremediation, and therapeutics. Robustness to perturbations is a recognized challenge. Moderate NIH/BBSRC funding interest. Narrower scope than disease-focused projects. |
| Defensible contribution | 16 | Multi-parameter robustness analysis with COMETS + BacArena comparison is genuinely novel. No existing study systematically compares community architectures across simultaneous temperature/nutrient/immigration perturbations. |
| Dataset accessibility | 14 | Public community dynamics data exists (KBase, EMP) but synthetic community time-series data is limited. COMETS tutorial datasets are small. May need to simulate most data. |
| Feasibility | 17 | COMETS (Python), COBRApy, and BacArena (MATLAB) are documented. CPU-only. Simulation of 3-species consortia is fast. 6-month timeline realistic. Main risk: BacArena requires MATLAB (may need Octave). |
| Evaluation quality | 13 | Standard metrics (coexistence time, biomass, stability) exist but no standard benchmark suite. Comparison between COMETS (spatial FBA) and BacArena (agent-based) provides internal validation. |
| Lab relevance | 14 | You (Duke), Elowitz (Caltech), Alonso (Imperial) are strong fits. Synthetic ecology labs are growing but fewer than ML-for-biology labs. |

**Total: 90/120 = 75/100**

**Classification: Supporting**

Rationale: Solid feasibility and genuine novelty in the multi-parameter robustness angle. Limited by smaller lab ecosystem and dataset availability compared to protein/cancer projects. Good for a computational biology thesis chapter.
