# Project 13: Literature Review

## Protein Language Models: A Primer for Implementation

### What is a protein language model?
A pLM is a neural network trained on millions of protein sequences from UniProt, analogous to how GPT models are trained on text. The key insight: protein sequences have "syntax" (structural constraints) and "semantics" (function), and large-scale sequence modelling captures both.

### The core models we will evaluate

**ESM-2 (Meta, 2022)**
- Transformer architecture, 650M–15B parameters
- Trained on ~250M sequences from UniRef50
- Achieves SOTA on contact prediction, secondary structure, function prediction
- We use the 650M variant for accessibility

**ProteinMPNN (Dauparas et al., Science 2022)**
- Message-passing neural network for inverse folding
- Given a backbone structure, predicts the sequence that would fold to it
- Different task: not a sequence-only model, but critical for structure recovery evaluation

**ProtBERT (Elnaggar et al., 2021)**
- BERT architecture pre-trained on BFD (server at RostLab)
- Strong baseline for sequence-only function prediction

**ColabFold (Mirdita et al., 2022)**
- Local AlphaFold implementation using MMseqs2 for MSAs
- Benchmark for structure prediction quality

### Why failure analysis matters
pLMs are increasingly used for:
- Antibody design (therapeutics)
- Enzyme engineering (biocatalysis)
- Variant effect prediction (clinical genomics)

If a model is confidently wrong, it wastes wet-lab resources. Understanding failure modes is essential for safe deployment.

### The OOD evaluation paradigm
The standard held-out test set measures interpolation performance. OOD evaluation tests whether the model has truly learned biological principles or just memorized training data patterns.

**Key insight from ProteinGym (Notin et al., 2024)**: ESM-2 Spearman rho drops 15-30 points when moving from in-distribution to OOD mutations.

### Our approach
1. Select 5 protein families from diverse structural/functional classes
2. Use MMseqs2 to cluster sequences at 4 identity thresholds
3. Train on high-identity clusters, test on low-identity clusters
4. Evaluate 3 tasks across 4 models
5. Classify failures, test predictability

### How this connects to implementation
- The `src/core.py` module handles metrics (TM-score, contact precision)
- `src/eval_runner.py` will wrap model inference
- `src/failure_taxonomy.py` classifies failures
- `tests/test_core.py` validates metrics (tests we can run NOW)
