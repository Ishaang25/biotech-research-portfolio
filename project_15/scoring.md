# Scoring — Project 15

## Research Relevance: 17/20
pMHC prediction is central to cancer immunotherapy (neoantigen-based vaccines, TCR-T therapies) which is a multi-billion dollar therapeutic area. The HLA diversity problem (different alleles across populations) is increasingly recognised as an equity issue in immunotherapy — tools trained on European data underperform for African and East Asian patients. NetMHCpan updates (2024) and BigMHC (2024) show active research momentum. Very high clinical relevance with a clear equity/justice angle that adds narrative weight.

## Defensible Contribution Potential: 15/20
A systematic leave-one-allele-family-out benchmark that truly tests zero-shot generalisation to unseen HLA alleles is a genuinely new contribution. Existing work tests closely-related alleles; truly unseen allele families is harder. If the analysis reveals which model architectures handle OOD alleles best, it's "improved evaluation". If the student identifies sequence features that predict successful cross-allele generalisation, it becomes "potential methodological contribution". The population bias analysis adds a translational impact angle. High potential for a strong Bioinformatics or J. Immunol. paper.

## Dataset Accessibility: 15/15
IEDB is fully public (downloadable database, >1M measurements). NetMHCpan, MHCflurry, and pVACtools are freely available. 1000 Genomes HLA data is public. No proprietary data required. The main friction is the IEDB data curation needed (filtering for quality, removing ambiguous entries) but this is manageable.

## Feasibility: 14/15
All tools have APIs or web servers (NetMHCpan has a REST API, MHCflurry has Python bindings). The evaluation protocol is straightforward: train on all alleles except family X, test on family X. The IEDB dataset is large enough for this. The main challenge is curating IEDB data (removing duplicates, filtering for quality measurements). No wet-lab. A student can produce working results in 3 months and a polished paper in 5–6 months. Compute requirement is minimal (NetMHCpan has a web API; MHCflurry runs on CPU).

## Evaluation Quality: 14/15
The leave-one-allele-family-out protocol is a rigorous evaluation design. Standard metrics (AUROC, Spearman rho for affinity, precision/recall for binder classification) are well-established for pMHC. Comparing multiple methods (NetMHCpan, MHCflurry, TransformerMHC) adds rigor. The population bias analysis provides an additional dimension of evaluation. The limitation is that IEDB data has quality issues (mixed assay types, batch effects) that require careful curation.

## Lab Relevance: 14/20
1. **Bax group (WEHI / University of Melbourne)** — Structural immunology with focus on pMHC recognition. Active in cancer immunotherapy and T-cell engineering. Direct alignment with HLA generalisation.
2. **Harari group (Washington University in St. Louis)** — Computational immunology with focus on HLA diversity and biases in neoantigen prediction across populations. Perfect alignment with the population bias analysis.
3. **Schneck group (Johns Hopkins)** — T-cell therapy and computational neoantigen prediction. Good fit for the clinical translation angle.

Note: Immunology labs may require wet-lab capabilities that a purely computational student can support, but the computational component (benchmarking + population analysis) is a real contribution.

## Total Score: 89/100

## Classification: **Flagship**
Highest clinical relevance with a strong equity narrative, excellent dataset accessibility, and feasible scope. The leave-one-allele-family-out protocol is a novel evaluation design. Population bias analysis adds significant translational impact. This is a strong candidate for publication in a venue like Bioinformatics, J. Immunol., or Genome Medicine. Could potentially form the core of a PhD thesis chapter in immunology or computational biology.
