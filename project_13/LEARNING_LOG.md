# Learning Log — Project 13: pLM Failure Analysis

## 1. Protein Language Models: What and Why

### Biological motivation
Proteins are the machines of life. Their function is determined by their 3D structure, which is determined by their amino acid sequence. If we can learn the "language" of protein sequences, we can predict structure, function, and the effect of mutations — enabling antibody design, enzyme engineering, and clinical variant interpretation.

### Mathematical intuition
A pLM is a transformer trained on millions of protein sequences. During training, it learns:
- **Positional patterns**: certain amino acids prefer certain positions (conservation)
- **Pairwise interactions**: which amino acids co-vary across evolution (contact prediction)
- **Higher-order motifs**: recurring structural patterns (beta sheets, active sites)

The model embeds each amino acid into a high-dimensional vector where similar sequences have similar embeddings.

### Implementation insight
We use ESM-2 from Meta (fair-esm package). The 650M parameter model is small enough to run on CPU. It takes a sequence → returns per-residue embeddings.

## 2. Out-of-Distribution Evaluation

### Why OOD matters
A held-out test set from the same distribution measures interpolation. OOD measures whether the model learned generalizable principles. Example: a model trained on human enzymes may fail on bacterial enzymes from a different phylum.

### How we create OOD splits
1. Cluster all sequences by identity (MMseqs2)
2. At cutoff 40%: clusters share <40% identity
3. Train on all sequences in clusters A, B, C...
4. Test on sequences in clusters never seen during training
5. This ensures no sequence homology leakage

### Key metric
Performance drop from in-distribution to OOD = generalization gap. Large gap = model memorized training patterns.

## 3. TM-Score: Measuring Structural Similarity

### Definition
TM-score (Template Modeling score) measures structural similarity between two proteins, accounting for protein length. Range: [0, 1] where 1 = identical.

### Formula
TM = (1/L) Σᵢ 1/(1 + (dᵢ/d₀)²)

Where:
- L = number of residues
- dᵢ = distance between corresponding Cα atoms
- d₀ = normalization constant = 1.24(L-15)^(1/3) - 1.8

### Why this formula
The 1/(1+(d/d₀)²) term means:
- Small distances (d << d₀) contribute nearly 1 to the score
- Large distances (d >> d₀) contribute nearly 0
- The d₀ term normalizes by length so short and long proteins are comparable
- The function is smooth, making it differentiable (useful for optimization)

### Interpretation
- TM > 0.5: same fold
- TM > 0.7: highly similar structure
- TM < 0.3: unrelated structures

## 4. Contact Prediction

### Definition
A "contact" is a residue pair (i, j) where |i-j| > 6 and the Cα atoms are within 8Å in the native structure.

### Precision@L
Take the top L predicted contacts, check what fraction are true contacts. Higher = better.

### Biological significance
Correct contact prediction implies correct structural prediction. Contacts constrain the protein folding problem enormously.

## 5. Failure Taxonomy

### Why classify failures
Not all errors are equal. A model that consistently fails on disordered regions behaves differently from one that fails on rare folds.

### Our categories
1. **Low TM-score**: structure recovery fails (model doesn't predict correct fold)
2. **Contact miss**: specific residue pairs missed (partial structural failure)
3. **Disorder region failure**: model fails on intrinsically disordered proteins
4. **Rare fold failure**: model fails on proteins with few homologs
5. **Wrong function class**: EC classification error (functional failure)

## 6. How to Evaluate Our Work

### Success criteria
1. Failure taxonomy with ≥3 clear categories
2. Benchmark on 5 families × 4 OOD cutoffs
3. Statistical evidence for failure predictability (AUROC > 0.7)
4. Open-source release

### Key questions for discussion
1. Does ESM-2 fail differently than ProteinMPNN?
2. Can we predict failure from sequence length + disorder?
3. Do failure modes transfer across protein families?
4. Is there a "hard" subset of proteins that all models fail on?
