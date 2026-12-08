# Scoring — Project 13

## Research Relevance: 16/20
Protein language models are among the most impactful AI achievements in biology (ESM, AlphaFold). Understanding their failure modes is critical as these models move into drug discovery pipelines. ProteinGym (Nature Methods 2024) demonstrated that OOD evaluation of pLMs is both scientifically important and publishable. Multiple 2024–2025 papers from top venues analyse specific pLM failures. The field is actively seeking systematic, cross-architecture failure taxonomies. High relevance but somewhat niche.

## Defensible Contribution Potential: 15/20
A systematic cross-architecture failure analysis across diverse protein families and multiple tasks is a genuinely new contribution. The failure taxonomy itself is a citable artefact. If the analysis reveals that failure modes are predictable from sequence/structure features, it becomes "potential methodological contribution" (predictive failure model). If it reveals architectural differences (e.g., Transformers fail on long-range interactions, GNNs fail on remote homologs), it provides actionable guidance for the field. High citation potential because it directly addresses a gap acknowledged by pLM developers themselves.

## Dataset Accessibility: 15/15
UniProt/SwissProt is freely available. ProteinGym is fully open-source and downloadable. CAMEO data is public. Astral structural classification is public. MMseqs2 is open-source for sequence clustering. No proprietary data required. The main computational cost is running 4 pLMs on thousands of sequences, but inference is feasible on a single GPU or even CPU for smaller models (ESM-2 650M).

## Feasibility: 15/15
All required tools are well-documented and have Python APIs (fair-esm, ProteinMPNN, HuggingFace Transformers for ProtBERT, ColabFold). MMseqs2 is easy to install. Running the benchmark is a matter of scripting. Data analysis and failure taxonomy construction are analytical work. No wet-lab. A motivated student can produce a working analysis in 3 months and a polished paper in 4–6 months. Compute requirement: moderate (one GPU or ~50 CPU-hours for ESM-2 on a few thousand sequences).

## Evaluation Quality: 15/15
Multiple strong baselines exist. Standard metrics (Spearman rho, TM-score, precision, AUROC) are well-established. Cross-validation and OOD splits are standard. The multi-architecture comparison adds rigor. The failure taxonomy provides a structured way to report results. The only limitation is the absence of a pre-existing standard benchmark suite for this exact task, meaning the student must define their own splits and evaluation protocol — but this also means they can set the standard.

## Lab Relevance: 14/20
1. **Mercado group (UBC)** — Published failure analysis of AlphaFold and ESM on OOD proteins. Direct alignment; likely interested in a systematic cross-architecture extension.
2. **Radivojac group (Northeastern)** — Co-author of ProteinGym; actively works on pLM evaluation and OOD generalisation. Strong fit.
3. **Gromiha group (Anna University / Kyoto)** — Strong in pLM evaluation methodology but more focused on specific applications rather than failure analysis. Good secondary alignment.

Note: This topic is highly applicable across ML-for-biology labs, giving flexibility in lab choice. Labs at DeepMind/Meta ESM team would also be relevant but are less accessible to undergraduates.

## Total Score: 91/100

## Classification: **Flagship**
This is the highest-scoring project. It addresses a clear, acknowledged gap with a feasible scope, produces a citable artefact (failure taxonomy + benchmark), has excellent evaluation quality, and maps well to active research groups. The cross-architecture analysis is genuinely novel. The open-source benchmark suite provides lasting value. Strong candidate for publication in Bioinformatics or Proteins and potentially as a component of a PhD thesis.
