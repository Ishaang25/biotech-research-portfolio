# Scoring — Project 16

## Scores (0–20 each)

| Criterion | Score | Rationale |
|-----------|-------|-----------|
| Research relevance | 17 | 3D genome organization directly connects non-coding variants to disease mechanisms. Non-coding regulatory mutations explain a large fraction of GWAS hits, and structural variants disrupting chromatin topology are a rapidly growing research area. Strong NIH/NHGRI funding priority. |
| Defensible contribution | 13 | Sequence-to-contact-map prediction is crowded (Akita, Orca, C.Origami). However, the two-stage sequence→contacts→expression formulation is genuinely under-explored and a focused undergraduate can build and evaluate a credible prototype using pre-trained contact predictors. Novelty depends on the downstream expression prediction module. |
| Dataset accessibility | 18 | 4D Nucleome (data.4dnucleome.org) and ENCODE provide Hi-C + RNA-seq paired data for multiple cell lines. Data is freely downloadable without login barriers. ~50+ cell lines with matched data. GM12878 has near-saturation depth coverage. |
| Feasibility | 14 | Requires moderate PyTorch proficiency and familiarity with genomic data formats (cooler, .hic). DNABERT-2 and Akita provide strong baselines. Expression prediction is a supervised regression task amenable to standard GNN training. Estimated timeline: 5–6 months at 10–15 hrs/week. Computational cost is moderate (single GPU, 8–16 GB VRAM). |
| Evaluation quality | 16 | Well-established metrics: (1) distance-stratified contact map F1/precision/recall at multiple resolutions, (2) gene-expression correlation (Pearson R) between predicted and measured log2 fold-change across perturbations, (3) enhancer-promoter link precision-recall, (4) cross-cell-line transfer F1. ENCODE 4D Nucleome provides ground truth perturbations. |
| Lab relevance | 15 | Ay Lab (UCSD) and Dekker Lab (UMass) are the natural homes. Both have open-source tooling culture, publicly available trained models, and explicit interest in predictive 3D-genome modeling. The Ay Lab has a strong computational methods focus. Dekker Lab focuses more on wet-lab mechanism. |

**Total: 93 / 120**

## Classification: **Firm Maybe**

The project is scientifically important and datasets are excellent. The primary risk is novelty: the contact-prediction sub-problem is well-saturated. The contribution must clearly shift to the expression-prediction bridge to be defensible. Dataset access and evaluation infrastructure are strong. Recommended if the student is comfortable with deep learning on genomic sequences and can position the work around the expression-prediction angle.
