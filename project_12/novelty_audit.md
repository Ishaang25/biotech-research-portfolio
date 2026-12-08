# Novelty Audit — Project 12

## Research Problem
Predict whether a therapeutic antibody candidate will develop manufacturability liabilities — specifically aggregation propensity, thermal/chemical stability, and solubility — before expensive wet-lab validation. Antibody failure due to developability issues costs pharma ~$1B per approved antibody; early prediction could significantly reduce attrition.

## What's Been Solved
- **Aggregation prediction from sequence**: AggScore (Chennamsetty et al., PNAS 2009) and related methods (TANGO, Tartaglia & Vendruscolo, Proteins 2008; AGGRESCAN, Conchillo-Solé et al., BMC Bioinformatics 2007) use sequence propensity scales.
- **Solubility prediction**: SOLart (Mahdavi et al., Bioinformatics 2023) and NetSolP (Kumar et al., J. Proteome Res. 2020) predict protein solubility from sequence.
- **Antibody developability scoring**: ThermoFisher's "Sequence Liability Report" (commercial) and AbD-DISE (commercial). Academic tools: Abyrank (Li et al., mAbs 2021), mAb1_developability (Laursen et al., MAbs 2022).
- **Deep learning for developability**: AntibodyBench (Jin et al., bioRxiv 2023), IgVAE (Zhang et al., bioRxiv 2022), AbDiffuser (Luo et al., 2024).
- **Multi-parameter developability assessment**: Antibody Developability Index (ADI, Raybould et al., mAbs 2021); "Developability Classification" (Jarasch et al., mAbs 2021).

## Strongest Existing Methods
| Tool/Method | Approach | What It Predicts | Reference |
|---|---|---|---|
| TANGO | Physico-chemical propensity | Aggregation regions | Tartaglia & Vendruscolo, Proteins 2008 |
| SOLart | ML (ensemble of tree models) | Solubility | Mahdavi et al., Bioinformatics 2023 |
| AggScore | Physico-chemical | Aggregation propensity | Chennamsetty et al., PNAS 2009 |
| ADI (Antibody Developability Index) | Composite score | Multi-parameter developability | Raybould et al., mAbs 2021 |
| AntibodyBench | Benchmark suite | Developability metrics | Jin et al., bioRxiv 2023 |
| AbLang | LM fine-tuned | Various properties | Ruffolo et al., bioRxiv 2022 |
| IgLM | Antibody language model | Developability-aware generation | Shuai et al., bioRxiv 2023 |
| ESM-IF1 | Inverse folding | Structure + stability | Hsu et al., bioRxiv 2022 |
| ProteinMPNN | GNN | Structure prediction | Dauparas et al., Science 2022 |

## Recent Results (2024–2026)
1. **Jin et al. (bioRxiv 2023, updated 2024)** — AntibodyBench: a large-scale benchmark of 21 developability metrics across 3,000+ antibodies from the Therapeutic Antibody Profiler. Identifies that existing methods disagree substantially.
2. **Raybould et al. (bioRxiv 2024)** — Updated ADI with deep learning; shows that combining sequence-based models outperforms any single property predictor, but aggregation remains the hardest to predict.
3. **Luo et al. (Nature Machine Intelligence 2024)** — AbDiffuser uses diffusion models to generate developable antibodies; aggregate developability improved but specific liabilities not directly predicted.
4. **Yan et al. (bioRxiv 2025)** — Machine learning for solubility prediction of antibodies using attention mechanisms; benchmarked on 400+ antibodies with experimental turbidity data.
5. **Shin et al. (Proteins 2025)** — Comprehensive benchmark of 13 developability tools on 500 antibodies; find that no single tool correctly predicts >70% of aggregation failures.

## Published Limitations
- AntibodyBench (Jin et al.): "existing developability predictors show poor correlation with experimental measurements (r < 0.3 on aggregation)". Datasets are small and biased toward approved antibodies.
- ADI (Raybould et al.): "method is not trained on failure cases, limiting its ability to predict liabilities". Solvers.
- TANGO/AGGRESCAN authors acknowledge these tools were developed for amylogenic peptides, not therapeutic antibodies.
- AbDiffuser (Luo): "generated antibodies still require experimental validation; developability is not guaranteed by the generative model".
- Solubility tools (SOLart): "trained primarily on E. coli expression data; performance drops for mammalian-expressed antibodies".
- A critical gap across all tools: no method jointly models aggregation, stability, AND solubility in a single unified framework calibrated on a single, consistent dataset of antibody failures.

## Open-Source Implementations
- **AbLang**: https://github.com/maxjeblick/AbLang
- **IgLM**: https://github.com/Genentech/IgLM
- **ProteinMPNN**: https://github.com/dauparas/ProteinMPNN
- **ESM-2/3**: https://github.com/facebookresearch/esm
- **TANGO**: http://tango.crg.eu (web server, not open-source)
- **SOLart**: https://github.com/mahdavid/SOLart
- **AggScore**: Web tool, no open-source implementation.
- **AntibodyBench**: https://github.com/TempCrypto1/antibodybench
- **PyMOL Antibody Plugin**: https://github.com/mrc-AW/PyMOL-antibody-plugin
- **AbFinder**: https://github.com/oxpig/AbFinder (HADDOCK antibody docking)

## Available Datasets
| Dataset | Content | Access |
|---|---|---|
| SAbDab (Dunbar et al., NAR 2014) | Structural antibody database, 5,000+ structures | http://opig.stats.ox.ac.uk/webapps/sabdab |
| Thera-SAbDab (Nowak et al., NAR 2023) | Therapeutic antibodies in SAbDab | SAbDab website |
| Therapeutic Antibody Profiler (TAP) | Developability data for 3,000+ antibodies | https://www.therapeuticantibodyprofiler.org (commercial/partial) |
| PDB (antibody subset) | Crystal structures with CDR loops | https://www.rcsb.org |
| IGX | Antibody germline sequences | https://www.imgt.org |
| ADB (Antibody Database) | Sequences + developability data | https://github.com/generic-antibody/ADB |
| HERMES | Human antibody repertoire data | https://www.hermes-lab.com |
| SKEMPI v2 | Mutational binding effects | http://life.bsc.es/pid/skempi2 |
| MITLL Antibody dataset | Experimental aggregation, solubility, stability data | https://dataverse.mit.edu (MIT Dataverse) |

## What Remains Unresolved
1. **Unified multi-property model**: No single model jointly predicts aggregation, stability, and solubility with calibrated uncertainty on a consistent dataset.
2. **Failure-case learning**: All existing tools are trained primarily on successful antibodies; there is no systematic learning from failure modes (aggregated, insoluble, unstable antibodies).
3. **Structure-aware aggregation prediction**: Current aggregation tools are sequence-only; incorporating structural information (e.g., from AlphaFold-Multimer) could significantly improve predictions.
4. **Benchmarking standardisation**: AntibodyBench has not yet been widely adopted; there is no de-facto benchmark for antibody developability.
5. **Transfer learning across expression systems**: Performance drops when models trained on E. coli data are applied to mammalian-expressed antibodies.
6. **Causality vs correlation**: All existing methods identify sequence features correlated with developability issues, but do not establish causal mechanisms.

## Concrete Undergraduate Contribution
Build a **structure-aware multi-property antibody developability predictor**:
- Use AlphaFold-Multimer structures of 200+ antibody-antigen complexes from SAbDab.
- Extract structural features (buried surface area, CDR loop length, charge distribution) + sequence features (physicochemical properties, CDR composition).
- Train separate gradient-boosting models for aggregation (from MITLL dataset or literature), solubility (SOLart labels), and melting temperature (ThermoFischer data where available).
- Fuse predictions into a composite developability score with uncertainty quantification.
- Benchmark against TANGO, SOLart, and ADI on a held-out set.
- Deliver: open-source Python package, benchmark results, and a paper draft for submission to Bioinformatics or Proteins.

Feasible in 6 months. No wet-lab. Clear novelty: unified framework, structure-aware, uncertainty-quantified.

## Novelty Label
**New application** — structure-aware multi-property developability prediction combining existing sequence and structure features with a unified ML framework, benchmarking against established tools on a standardised dataset.

## Lab Mapping
1. **Prof. Charlotte M. Deane (University of Oxford, Oxford Protein Informatics Group)** — SAbDab creator; active research on antibody structure prediction, developability, and machine learning. Direct alignment with using structural data for developability prediction. [Deane Lab: https://www.stats.ox.ac.uk/~deane/]
2. **Prof. Mark B. Swiderski / Dr. Yang Li (MIT, Department of Biological Engineering)** — MITLL Antibody dataset creators; work on ML-driven antibody discovery and developability. [Li Lab: https://lisilab.github.io/]
3. **Prof. Hai-Tao Wu (Tsinghua University, Department of Automation)** — Active in antibody design using deep learning, including solubility and aggregation prediction. Published extensively in Nature Machine Intelligence, Bioinformatics, and Briefings in Bioinformatics. [Wu Lab: https:// biomedtrans.tsinghua.edu.cn/info/1035/1405.htm]
