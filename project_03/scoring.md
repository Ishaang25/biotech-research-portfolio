# Scoring — Project 03
## Long-Read scRNA-seq / Spatial for Cell-Type-Specific Isoform Discovery

| Criterion | Score (0–20) | Evidence |
|-----------|:------------:|----------|
| **Research relevance** | **17** | Single-cell long-read sequencing is one of the fastest-growing areas in genomics. The switch from bulk to single-cell resolution is the natural next step. Cell-type-specific splicing has direct implications for disease mechanisms and therapeutic targets. High relevance. |
| **Defensible contribution potential** | **15** | Isosceles is brand new (2024), so the tooling landscape is still forming. A benchmark + cell-type-specific isoform catalog would be valuable. Risk: Isosceles may quickly become the standard, making independent tooling less novel. Biological discovery (disease isoforms) adds strength. |
| **Dataset accessibility** | **16** | PacBio scISO-seq data available on SRA. Some datasets are large (100GB+), requiring storage and compute. Spatial long-read datasets are scarce. Compute requirement for alignment (minimap2) is moderate but manageable. |
| **Feasibility** | **14** | Requires long-read alignment (minimap2), cell-type deconvolution (matching short-read data), and isoform quantification. Isosceles provides a pipeline but needs customization. Undergraduate timeline: 14–18 weeks achievable. Main risk: data size and compute requirements. |
| **Evaluation quality** | **16** | Can benchmark against known annotations (GENCODE, RefSeq). GTEx provides tissue-specific isoform data for validation. Cell-type labels from matched short-read data provide ground truth. Novel isoform validation via public databases (gnomAD). |
| **Lab relevance** | **16** | Treutlein (ETH) is directly aligned — spatial + single-cell splicing. Weissman (UCSF/HHMI) has the functional genomics angle. Xiao (UPenn) is directly focused on long-read splicing. Multiple strong targets. Treutlein and Xiao labs are particularly well-matched. |

---

### Total: **94 / 120**

### Classification: **Flagship**

**Rationale**: Strong across all dimensions. The field is actively evolving, datasets are available, and the biological discovery angle (cell-type-specific disease isoforms) adds impact beyond pure methods. Isosceles is very new, so there is still room for complementary contributions. The spatial long-read angle is particularly novel. Main risk is data availability for the spatial component.
