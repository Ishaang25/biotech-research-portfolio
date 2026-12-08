# Project 13: Research Question

## Central Question
What are the systematic failure modes of protein language models (pLMs) on out-of-distribution (OOD) sequences, and can these failures be predicted from sequence features?

## Sub-questions

1. **Failure taxonomy**: How do ESM-2, ProteinMPNN, ProtBERT, and ColabFold fail differently across 5 protein families at 4 OOD levels (40%, 30%, 20%, 10% sequence identity)?

2. **Cross-architecture comparison**: Do Transformer-based pLMs (ESM-2, ProtBERT) and inverse-folding models (ProteinMPNN) show complementary or overlapping failure modes?

3. **Predictability of failure**: Can we predict when a pLM will fail using simple sequence features (length, disorder, charge, structural context)?

4. **Evolutionary generalisation**: How does performance degrade as a function of evolutionary distance from training data, and is the degradation predictable?

## Success Criteria
- A published failure taxonomy covering ≥3 error categories with clear boundaries
- Benchmark results on ≥5 protein families across ≥4 OOD cutoffs
- Statistical evidence that failure is predictable from sequence features (AUROC > 0.7)
- Open-source benchmark suite usable by other researchers

## Scope (Undergraduate, 4-6 months)
- 5 protein families: kinases, GPCRs, antibodies, enzymes, transcription factors
- 4 pLMs: ESM-2 (650M), ProteinMPNN, ProtBERT, ColabFold
- 3 tasks: function prediction (EC), structure recovery (TM-score), contact prediction
- OOD splits via MMseqs2 at 40/30/20/10% identity

## Out of Scope
- Training new pLMs (use existing models only)
- Wet-lab validation
- Large-scale protein design
