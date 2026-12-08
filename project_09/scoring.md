# Scoring: Spatial Organisation of Tumour Immune Exclusion

## Scores (0–20 per criterion)

| Criterion | Score | Evidence |
|-----------|-------|----------|
| Research relevance | 18/20 | Immune exclusion is a major mechanism of immunotherapy resistance across multiple cancer types. Spatial transcriptomics is a rapidly growing field with increasing clinical relevance. Integration of pathology and spatial transcriptomics is an active frontier. High clinical translation potential. |
| Defensible contribution potential | 16/20 | The integrated spatial exclusion score combining pathology and transcriptomics is a clear gap. While individual methods exist, no unified framework for immune exclusion quantification using both modalities has been published. Risk: the contribution may be primarily technical (integration) rather than biological discovery if not combined with clinical outcomes. |
| Dataset accessibility | 17/20 | 10x Visium and Xenium datasets are freely available. HTAN provides multi-modal tumour data. TCGA provides H&E slides with clinical metadata. Primary limitation: matched spatial transcriptomics + H&E + clinical outcome data for the same patients is limited. |
| Feasibility | 15/20 | Python spatial analysis tools (squidpy, scanpy, cell2location) are mature. Pathology image processing requires additional libraries (histomics, OpenCV) but is well-documented. Integration is the main technical challenge. Requires familiarity with both transcriptomics and image analysis — moderate complexity. |
| Evaluation quality | 16/20 | Can evaluate spatial exclusion scores against known immune infiltration markers (CD8 density from pathology, immune gene expression from transcriptomics). Can test predictive power for pathological response endpoints available in clinical metadata. Cross-validation across independent tumour sections provides validation. |
| Lab relevance | 16/20 | Azizi (Columbia), Nolan (Stanford), and Mischel (Stanford) are all directly aligned with tumour microenvironment spatial biology. Azizi's lab focuses on spatial transcriptomics for cancer; Mischel's on spatial tumour biology. This project sits at the intersection of computational spatial analysis and tumour immunology. |

**Total: 98/120**

## Classification: **Supporting**

This is a strong supporting project with clear biological motivation. The technical approach is feasible with publicly available data and mature tools. The main limitation is that the project sits in a methodological gap (integration framework) rather than producing a clear biological discovery. It could be elevated to flagship status by (1) identifying a specific biological hypothesis about spatial organization rules (e.g., "fibroblast-organized exclusion zones predict anti-PD-1 resistance in triple-negative breast cancer") and testing it, or (2) collaborating with a pathology lab to validate the spatial exclusion score on an independent cohort. As is, it provides excellent training in spatial transcriptomics, digital pathology, and multi-modal data integration.
