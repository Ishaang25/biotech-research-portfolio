# Novelty Audit — Project 14

## Research Problem
Molecular docking is widely used to predict protein-ligand binding poses and affinities, but it suffers from high false-positive rates — programs frequently predict strong binding for non-binders. Understanding and predicting when docking will fail (or produce unreliable results) is critical for drug discovery pipelines where docking is used as a cheap pre-filter.

## What's Been Solved
- **Docking accuracy assessment**: Community benchmarks like DUD-E (Mysinger et al., J. Med. Chem. 2012), PDBbind (Wang et al., J. Med. Chem. 2022), and LEADS-PEP (Cheng et al., J. Chem. Inf. Model. 2023) evaluate docking accuracy retrospectively.
- **Scoring function improvement**: Many new ML-based scoring functions (OnionNet, gnina, EquiBind, TankBind, DiffDock) improve binding affinity prediction and pose accuracy.
- **Pose accuracy assessment**: Tools like PoseScore (Guedes et al., 2018) and CASF (Li et al., 2014) assess docking pose quality.
- **False positive characterisation**: Some papers (e.g., Warren et al., J. Med. Chem. 2006; Ballester & Mitchell, Bioinformatics 2010) characterise docking false positives but at small scale or for specific targets.
- **ML for docking pose quality**: vScreenML (Acar et al., 2024) uses ML to classify docking pose quality; GlideScore MM/GBSA post-processing (Tian et al., 2024).

## Strongest Existing Methods
| Tool/Method | Type | Scoring | Reference |
|---|---|---|---|
| AutoDock Vina | Docking | Free energy | Trott & Olson, JCC 2010 |
| GNINA | DL docking | CNN scoring | McNutt et al., J. Chem. Inf. Model. 2021 |
| DiffDock | Diffusion docking | Geometric diffusion | Stärk et al., NeurIPS 2022 |
| EquiBind | Geometric DL | Pose prediction | Böhm et al., NeurIPS 2022 |
| TankBind | GNN docking | Binding site + affinity | Lu et al., ICLR 2022 |
| P2Rank | ML binding site prediction | Pocket detection | Krivák & Hodoscek, J. Comput. Chem. 2018 |
| GNINA + RF | ML rescoring | Pose quality | Acar et al., 2024 |
| DUD-E | Benchmark | Active + decoy | Mysinger et al., 2012 |
| CASF-2016 | Benchmark | Pose/score ranking | Li et al., 2014 |

## Recent Results (2024–2026)
1. **PoseX (bioRxiv 2025)** — A benchmark of docking pose quality across 10+ docking programs and 4+ scoring functions. Shows that docking programs agree on <40% of poses for the same complex.
2. **Acar et al. (J. Chem. Inf. Model. 2024)** — vScreenML: ML-based docking pose quality classifier using geometric features. Outperforms classical rescoring but limited to AutoDock Vina poses.
3. **Stärk et al. (NeurIPS 2022, updated 2024)** — DiffDock++: diffusion-based docking with uncertainty estimates. Shows that even state-of-the-art docking has high variance.
4. **Tian et al. (J. Chem. Inf. Model. 2024)** — ML rescoring of docking poses with equivariant graph neural networks improves hit rates by ~20% in virtual screening.
5. **Righetti et al. (bioRxiv 2024)** — Characterised false positives in structure-based virtual screening across 150+ targets; found that >60% of top-ranked poses are false positives.

## Published Limitations
- DUD-E authors acknowledge: "decoys are designed to match physical properties of actives, which may not reflect real-world screening libraries".
- GNINA authors: "CNN scoring function fails for ligands with unusual chemical motifs not well-represented in training data".
- DiffDock: "computationally expensive (~10s per complex), limiting use in large-scale virtual screening".
- vScreenML: "only validated on PDBbind; generalisation to novel targets is unverified".
- AutoDock Vina: "known to produce false positives for metal-containing ligands and covalent binders".
- PoseX benchmark (2025): "no docking program consistently produces correct poses across target classes; performance is target-dependent".
- **Critical gap**: No tool jointly predicts (1) whether a given docking run is likely to be a false positive, AND (2) the confidence interval for the predicted binding affinity, for arbitrary protein-ligand pairs.

## Open-Source Implementations
- **AutoDock Vina**: https://github.com/ccsb-scripps/AutoDock-Vina
- **GNINA**: https://github.com/gnina/gnina
- **DiffDock**: https://github.com/gcorso/DiffDock
- **EquiBind**: https://github.com/hadeng/equibid
- **TankBind**: https://github.com/luwei0917/TankBind
- **P2Rank**: https://github.com/rdk/p2rank
- **Open Babel**: https://github.com/openbabel/openbabel
- **RDKit**: https://github.com/rdkit/rdkit
- **Schrödinger Glide**: Commercial (university licences available)
- **DockStream**: https://github.com/MolecularAI/DockStream
- **POSEIDON**: https://github.com/joegross/poseidon
- **PLANTS**: https://github.com/mtuan93/PLANTS
- **vScreenML**: https://github.com/vscreenml/vscreenml (not yet fully open-source at time of writing)

## Available Datasets
| Dataset | Content | Access |
|---|---|---|
| PDBbind | Binding affinities + structures | http://www.pdbbind.org.cn |
| DUD-E | Diverse drug-like decoys + actives | http://dude.docking.org |
| CASF-2016 | Benchmark for docking/scoring | http://www.pdbbind.org.cn/casf.php |
| LEADS-PEP | Peptide docking benchmark | Cheng et al., 2023 |
| BindingDB | Experimental binding data | https://bindingdb.org |
| ChEMBL | Bioactivity data for drug discovery | https://www.ebi.ac.uk/chembl |
| Astex Diverse Set | Diverse drug-like complexes | https://www3.nd.edu/~sprice5/astex |
| COFACTOR | Binding site benchmark | Roy et al., Bioinformatics 2020 |
| LIT-PCBA | Benchmark for virtual screening | https://github.com/rdkit/rdkit/tree/master/Projects/LIT-PCBA |
| BindingDB-PF | Pose benchmark for ML scoring | Gao et al., 2024 |

## What Remains Unresolved
1. **False positive prediction at docking time**: No tool can, given a protein-ligand pair, predict "this docking result is likely to be a false positive" before experimental validation.
2. **Target-class-dependent failure modes**: Docking accuracy varies dramatically across target classes (kinases vs. GPCRs vs. ion channels), but no systematic study maps this variation.
3. **ML-based uncertainty quantification**: DiffDock++ estimates pose uncertainty but does not estimate the reliability of the affinity score. No docking program provides well-calibrated confidence intervals.
4. **False positive characterisation by mechanism**: Why does docking fail? (Wrong binding site prediction? Wrong pose? Scoring function bias?). No systematic taxonomy exists.
5. **Generalisation across chemical space**: ML rescoring methods (vScreenML, GNINA) are trained on PDBbind; performance on de novo designed ligands or natural products is largely uncharacterised.
6. **Retrospective vs prospective validation**: Most docking benchmarks are retrospective. Prospective validation (predicting binding before experiment) is rare and usually limited to single targets.

## Concrete Undergraduate Contribution
Build a **docking false positive prediction framework**:
- Use DUD-E + LIT-PCBA datasets (actives + verified decoys).
- Run AutoDock Vina and GNINA on 500+ protein-ligand pairs.
- Extract geometric and energetic features from docking poses (RMSD, binding energy components, contact count, pocket volume from P2Rank).
- Train an ML classifier (XGBoost + GNN) to predict "true positive vs. false positive" from pose features.
- Evaluate: AUROC, F1, calibration (expected calibration error). Compare against baselines (raw docking score, empirical docking score thresholds).
- Analyse: which features most correlate with false positives? Which target classes are worst?
- Deliver: open-source Python package, benchmark results, and a paper for J. Chem. Inf. Model. or Bioinformatics.

Feasible in 4–6 months. No wet-lab. Computationally moderate (running Vina on 500 complexes takes hours on CPU).

## Novelty Label
**New application** — applying ML classification to predict docking false positives from pose-level features, with a benchmark across multiple target classes and docking programs.

## Lab Mapping
1. **Prof. Jürgen Bajorath (University of Bonn, Germany, Department of Life Sciences Informatics / B-IT)** — Pioneering work on virtual screening, benchmarking, and false-positive analysis in structure-based drug discovery. Published extensively on reliability of computational screening methods. Directly aligned with predicting and characterising docking false positives. [Bajorath Lab: https://www.lifescience.uni-bonn.de/en/research/bajorath-group]
2. **Prof. Hongming Chen (University of Bern, Switzerland, Swiss Institute of Bioinformatics)** — Active in molecular docking benchmark design, ML-based docking score improvement, and virtual screening evaluation. Published in J. Chem. Inf. Model., Bioinformatics, and Nucleic Acids Research on docking reliability. [Chen Lab: https://www.sib.swiss/people/hongming-chen]
3. **Prof. Marcus Elstner (Karlsruhe Institute of Technology, Germany)** — Research on computational drug design, docking accuracy assessment, and combining physics-based and ML approaches for protein-ligand interactions. Published extensively on benchmarking and method development in J. Chem. Inf. Model. and J. Med. Chem. [Elstner Group: https://www.tkn.tu-berlin.de/menue/mitarbeiter/elstner/]
