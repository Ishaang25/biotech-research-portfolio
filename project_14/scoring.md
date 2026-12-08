# Scoring — Project 14

## Research Relevance: 15/20
Molecular docking false positives are a well-known but unresolved problem in computational drug discovery. Docking is used by virtually every pharma company as a pre-filter, and false positive rates of 50–80% in virtual screening are widely reported. Recent ML-based docking methods (DiffDock, GNINA, vScreenML) have not addressed false-positive prediction directly. The PoseX benchmark (2025) and renewed interest in ML rescoring make this timely. Good translational relevance but somewhat narrow within cheminformatics.

## Defensible Contribution Potential: 13/20
An ML classifier for docking false positives is a defensible contribution but faces competition from ML rescoring methods (vScreenML, GNINA). The novelty must come from the false-positive-specific framing (rather than improving docking scores generally) and the cross-program/cross-target analysis. If the student identifies systematic failure modes across target classes, the contribution rises. If the classifier achieves strong calibration (well-estimated confidence intervals), it becomes more valuable. Risk: vScreenML may overlap significantly if published fully by the time the work is done.

## Dataset Accessibility: 14/15
DUD-E, LIT-PCBA, CASF-2016, and PDBbind are all publicly available. AutoDock Vina and GNINA are open-source and runnable on standard hardware. The main friction is the compute required to run docking on 500+ protein-ligand pairs (~hours on CPU, minutes on GPU). No proprietary data required. Excellent accessibility.

## Feasibility: 14/15
All components are well-documented: docking programs (Vina, GNINA), feature extraction (RDKit, P2Rank), ML frameworks (scikit-learn, PyTorch). The workflow is linear and scriptable. Compute requirement is moderate. No wet-lab. Main risk: docking on 500+ pairs can take days on CPU, requiring patience or a GPU. A student can produce working results in 2–3 months and a polished paper in 4–6 months.

## Evaluation Quality: 13/15
Multiple standard benchmarks (DUD-E, LIT-PCBA, CASF) provide established evaluation protocols. Standard metrics (AUROC, F1, calibration) are appropriate. Cross-target validation (train on one target class, test on another) adds rigor and generalisability. The main limitation is that DUD-E decoys are synthetic and may not reflect real-world false positives; supplementing with LIT-PCBA (real-world screening data) addresses this partially.

## Lab Relevance: 13/20
1. **Bajorath group (University of Bonn)** — World-leading in virtual screening benchmarking and false-positive analysis. Would be highly interested in a systematic ML-based false-positive prediction framework.
2. **Chen group (SIB Bern)** — Active in docking benchmark design and ML-based docking evaluation. Good fit.
3. **Elstner group (KIT)** — Docking accuracy assessment and physics-based + ML approaches. Good secondary fit.

Note: Cheminformatics groups are less commonly housed in biology departments; interdisciplinary collaboration may be needed. Lab alignment is strong but may require reaching out to chemistry/computer science departments.

## Total Score: 82/100

## Classification: **Supporting**
Solid translational relevance, strong dataset accessibility, and clear feasibility. Positioned as "supporting" because the core ML classification approach is incremental relative to vScreenML, and the contribution value depends heavily on the quality of the cross-target analysis and the failure-mode taxonomy. Could be elevated to "potential methodological contribution" if the framework generalises well across multiple docking programs and target classes.
