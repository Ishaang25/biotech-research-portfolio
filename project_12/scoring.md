# Scoring — Project 12

## Research Relevance: 18/20
Antibody therapeutics are the fastest-growing drug class (~$200B market). Developability failure is a $1B+ cost per approved antibody. ML-based developability prediction is an active, well-funded area with dozens of papers in 2024–2025 across Nature Machine Intelligence, Bioinformatics, mAbs, and Proteins. The combination of structure (AlphaFold-Multimer now makes this feasible at scale) + multi-property prediction is a recognised gap. Extremely high translational relevance.

## Defensible Contribution Potential: 14/20
A unified, structure-aware multi-property predictor that outperforms individual tools is a defensible contribution. If the benchmark reveals that combining structure + sequence features significantly improves aggregation prediction (the hardest sub-problem), the paper could be positioned as an improvement. The uncertainty quantification adds scientific rigor. The main risk is that individual tools already exist and a composite score (ADI) partially fills this role; differentiation must be clear. Potential to escalate to "potential methodological contribution" if the structure features are shown to matter significantly.

## Dataset Accessibility: 12/15
SAbDab is freely accessible (5,000+ structures). The MITLL antibody dataset is on MIT Dataverse. AlphaFold-Multimer structures are freely available. TANGO and SOLart are usable as baselines without authentication. Friction points: (1) aggregation data is limited to the MITLL dataset (~few hundred antibodies); (2) solubility/stability data must be merged from multiple sources with different formats. Data cleaning expected to take 3–4 weeks of a student's time.

## Feasibility: 13/15
AlphaFold-Multimer prediction + structural feature extraction is scriptable. Gradient boosting models for property prediction are standard. Benchmarking against TANGO/SOLart is straightforward. No wet-lab needed. Main feasibility risk is data harmonisation across 3–4 datasets. The AlphaFold prediction step is compute-intensive but can be cached. 3 months for a working prototype, 6 months for a polished package + paper draft.

## Evaluation Quality: 13/15
AntibodyBench provides a standardised evaluation protocol that the student can adopt or extend. Multiple well-established baselines exist (TANGO, SOLart, ADI). Cross-validation on a held-out set of antibodies not seen during training is standard. Correlation metrics (Pearson r, Spearman rho) and classification metrics (AUROC, F1) are appropriate. The evaluation is limited by the small size of experimental aggregation/solubility datasets.

## Lab Relevance: 15/15
1. **Deane group (Oxford)** — SAbDab creators; active in antibody ML + structure. Published on antibody developability benchmarking. Perfect alignment.
2. **Li group (MIT)** — Created the MITLL antibody dataset; actively publishing on ML-driven antibody design and developability. Would value a structure-aware benchmarking framework.
3. **Wu group (Tsinghua)** — Active in antibody design with deep learning; published solubility/aggregation prediction work. Strong fit for a structure-aware multi-property framework.

## Total Score: 85/100

## Classification: **Supporting**
High translational relevance with realistic scope and clear lab alignment. Structure-aware multi-property prediction is a genuine improvement over existing sequence-only tools. Positioned as "supporting" because the methodological novelty is incremental (combining existing features with existing ML methods) rather than groundbreaking, but the benchmarking and standardisation contribution is significant enough to produce a strong conference paper.
