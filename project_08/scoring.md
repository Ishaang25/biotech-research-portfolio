# Scoring — Project 08
## Extrachromosomal DNA configurations and oncogene amplification

---

| Criterion | Score (0–20) | Rationale |
|---|---|---|
| **Research relevance** | 20/20 | ecDNA is among the hottest emerging topics in cancer genomics (Nature 2017, Nature Genetics 2024, Molecular Cell 2024). Directly linked to treatment resistance and poor prognosis. Clinical translation is beginning. |
| **Defensible contribution** | 16/20 | An improved, ML-based ecDNA classifier trained on multi-signal features would be a genuine advance over rule-based methods. EcDNA detection from standard WGS without matched normal is an open problem. Likely publishable as a methods paper. |
| **Dataset accessibility** | 18/20 | DepMap ecDNA calls, TCGA WGS, PCAWG, and PacBio validation data are all publicly accessible. Labelled ecDNA calls from AmpliconClassifier provide training data. |
| **Feasibility** | 13/20 | Requires WGS BAM processing (pysam, HMMCopy), feature engineering, and ML classification. Not trivial — genomic data processing is time-consuming. But no novel algorithms required. 12–16 weeks realistic. |
| **Evaluation quality** | 15/20 | Benchmarks exist (AmpliconClassifier ground truth, FISH validation, long-read PacBio data). Evaluation against held-out TCGA and cross-lab validation would be strong. Some ground truth is FISH-based (low resolution). |
| **Lab relevance** | 18/20 | Verhaak, Luebeck, and Shukla are all actively publishing on ecDNA computational methods. This is a high-demand area with multiple competing groups. Excellent fit for a rotation. |
| **TOTAL** | **100/120** | |
| **CLASSIFICATION** | **Novel / High-Potential** | Best project in the portfolio for an undergraduate. ecDNA is a hot, open problem with excellent dataset availability, clear methodology, and genuine novelty. An improved classifier with validation could be a first-author conference paper. High-risk, high-reward. |
