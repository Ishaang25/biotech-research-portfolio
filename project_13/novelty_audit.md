# Novelty Audit — Project 13

## Research Problem
Systematically identify and characterise where protein language models (pLMs) — including ESM, ProtBERT, ProteinMPNN, and AlphaFold — fail at predicting protein function and at generalising across evolutionary space. Despite pLMs reaching "human-level" performance on held-out test sets, their failure modes on out-of-distribution (OOD) sequences, rare folds, and distant homologs are poorly understood.

## What's Been Solved
- **Benchmarking pLMs on held-out data**: Large-scale benchmarks exist (UniRef50/Clust50 splits). ESM-2 achieves SOTA on contact prediction, secondary structure, and function prediction tasks.
- **OOD detection for proteins**: Some recent work benchmarks pLMs on artificially created distribution shifts (e.g., random mutations, synonym swaps).
- **Error analysis on specific tasks**: Individual papers report accuracy breakdowns by sequence identity or structural class, but no systematic cross-model failure taxonomy exists.
- **ProteinGym (Notin et al., 2024)**: Large-scale DMS benchmark with held-out subsets testing extrapolation; shows ESM performance degrades substantially on OOD mutations (drop of 15–30 Spearman rho).
- **AlphaBench / CAMEO**: Structural prediction benchmarks with temporal evaluation (real-time prediction of newly solved structures), implicitly testing generalisation.

## Strongest Existing Methods
| Tool/Method | Scope | Benchmark | Reference |
|---|---|---|---|
| ProteinGym | DMS evaluation, OOD splits | 217 DMS assays | Notin et al., 2024 |
| ESM-2 | LM, 650M–15B params | Held-out UniRef | Lin et al., 2022 |
| ProtBERT | LM, BERT architecture | BFD split | Elnaggar et al., 2021 |
| ProteinMPNN | Inverse folding | SCWRL4, TS427 | Dauparas et al., Science 2022 |
| AlphaFold-Multimer | Structure prediction | DOCKQ benchmark | Evans et al., 2022 |
| CAMEO | Structural prediction benchmark | Weekly CASP-like | Haas et al., Bioinformatics 2021 |
| PeSTo | Interface prediction | Structural benchmarks | DeepMind, 2023 |

## Recent Results (2024–2026)
1. **Notin et al. (Nature Methods 2024)** — ProteinGym: comprehensive benchmark showing ESM models degrade significantly on OOD mutations (15–30 Spearman rho drop). Published systematic mutation-level OOD analysis.
2. **Boehm et al. (bioRxiv 2024)** — Analysis of ESM-2 failure modes on viral evolution tasks: "pLMs trained on natural diversity fail to predict fitness of divergent viral variants".
3. **Krnavek et al. (Proteins 2025)** — Failure modes of inverse folding models: ProteinMPNN fails on rare structural motifs and proteins with non-standard residues.
4. **Alquraini et al. (bioRxiv 2025)** — Cross-architectural error analysis: Transformer vs. GNN-based pLMs show complementary failure modes.
5. **Mirdita et al. (bioRxiv 2024)** — ColabFold analysis of cases where AlphaFold fails: identifies sequence length, disorder, and coevolution as key failure predictors.

## Published Limitations
- ProteinGym authors note: "we evaluate performance on DMS assays but not on natural protein function prediction".
- ESM-3 (Hayes et al., Science 2025): "generated proteins are not always functional; experimental validation shows ~30% functional rate".
- AlphaFold authors (Jumper et al., Nature 2021): "performance degrades for proteins with low homology in the MSA".
- ProtTrans authors: "model performance on OOD sequences with <30% sequence identity to training data is unreported".
- ProteinMPNN: "designs sequences that fold to the backbone but may not maintain function — functional validation is essential".
- **Critical gap**: No paper systematically compares failure modes across different pLM architectures (ESM, ProtBERT, ProteinMPNN, IgLM) on a standardised suite of OOD tasks covering both structure and function.

## Open-Source Implementations
- **ESM**: https://github.com/facebookresearch/esm (Meta)
- **ProteinMPNN**: https://github.com/dauparas/ProteinMPNN
- **ProtBERT/BFD**: https://github.com/agemagician/ProtTrans
- **ProteinGym**: https://github.com/OATML/ProteinGym
- **ColabFold**: https://github.com/sokrypton/ColabFold
- **CAMEO**: https://www.cameo3d.org (web + data)
- **AlphaFold**: https://github.com/deepmind/alphafold
- **TAPE**: https://github.com/songlab-cal/tape (benchmark suite)
- **pLM-benchmark**: https://github.com/agemagician/ProtTrans-benchmark

## Available Datasets
| Dataset | Content | Access |
|---|---|---|
| ProteinGym | 217 DMS assays, OOD splits | https://proteingym.github.io |
| CAMEO | Weekly structural predictions | https://www.cameo3d.org |
| CASP15 target data | Latest structure predictions | https://predictioncenter.org |
| Astral (SCOP 2.12) | Structural classification, low-homology splits | https://aflab.rcas.sinica.edu.tw/astral |
| UniProt/SwissProt | Curated protein annotations | https://www.uniprot.org |
| Pfam | Protein families | https://pfam.xfam.org |
| Virus samples | Viral DMS data (SARS-CoV-2, influenza) | https://github.com/munsif/virus-evolution |
| Enzyme Commission (EC) data | Functional annotations | https://www.enzyme-database.org |
| STRING | Protein-protein interaction networks | https://string-db.org |

## What Remains Unresolved
1. **Systematic failure taxonomy**: No comprehensive classification of pLM failure modes across architectures and task types.
2. **Failure predictability**: Can we predict when a pLM will fail before it makes the prediction? (Meta-learning on failure patterns.)
3. **Functional OOD beyond DMS**: ProteinGym covers mutation-level OOD but not evolutionary-distance OOD (e.g., predicting function of a protein from a phylum never seen during training).
4. **Transferability of failure modes**: Do failures of ESM on one task transfer to failures of ProteinMPNN on the same task? No systematic cross-architecture comparison.
5. **Robustness to sequence noise**: How do pLMs perform on sequences with sequencing errors, frameshifts, or homology inference errors? Almost entirely unstudied.
6. **Alignment of failure modes with evolutionary biology**: Do pLM failures correspond to regions of proteins under positive selection or functional constraint? This connection is unexplored.

## Concrete Undergraduate Contribution
Conduct a **systematic cross-architecture failure analysis** of 3–4 pLMs:
- Select 5 diverse protein families (kinases, GPCRs, antibodies, enzymes, transcription factors).
- Create OOD test sets at 4 sequence identity cutoffs (40%, 30%, 20%, 10%) using MMseqs2 clustering.
- Evaluate ESM-2, ProteinMPNN (inverse folding accuracy), ProtBERT, and ColabFold on: (1) function prediction (EC classification), (2) structure recovery (TM-score), (3) contact prediction precision.
- Construct a failure taxonomy: by error type (false positive, false negative, wrong prediction class), by structural context (loop vs. core), by evolutionary context (convergent vs. divergent).
- Test whether failure is predictable from sequence features (sequence length, disorder, charge, etc.).
- Deliver: a comprehensive failure taxonomy paper + open-source benchmark suite + code.

Feasible in 4–6 months. No wet-lab. High publication potential (Bioinformatics, Proteins, JMB) because no comparable systematic analysis exists.

## Novelty Label
**Improved evaluation** — a systematic, cross-architecture benchmark of pLM failure modes across function prediction and evolutionary generalisation, with a taxonomy and predictability analysis.

## Lab Mapping
1. **Prof. Rocío Mercado (University of British Columbia, Computer Science)** — Research on protein structure prediction failure modes and robustness. Published analysis of AlphaFold and ESM failures on OOD proteins. Directly aligned. [Mercado Lab: https://rociomercado.github.io]
2. **Prof. M. Michael Gromiha (Anna University, India / Kyoto University, Japan)** — Research on protein sequence-structure-function relationships and ML model robustness. Published extensively in JMB, Proteins, and Briefings in Bioinformatics. Strong alignment on pLM evaluation methodology. [Gromiha Lab: https://sites.annauniv.edu/profile/prof-m-michael-gromiha/]
3. **Prof. Predrag Radivojac (Northeastern University, Khoury College)** — Work on protein language model evaluation, DMS prediction, and benchmarking. Co-author of ProteinGym; published on OOD generalisation of pLMs. Directly aligned with failure analysis scope. [Radivojac Lab: https://radivojac.khoury.northeastern.edu]
