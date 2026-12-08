# Scoring — Project 02
## Virtual-Cell Model Failure Under Distribution Shifts

| Criterion | Score (0–20) | Evidence |
|-----------|:------------:|----------|
| **Research relevance** | **17** | Foundation/virtual-cell models are among the hottest topics in computational biology (Geneformer in Nature 2023, scGPT in Nat Methods 2024). OOD generalization is a critical open question for clinical translation. Drug development applications make this highly relevant. |
| **Defensible contribution potential** | **16** | A systematic OOD benchmark across multiple models and distribution shift types would be a high-impact contribution. The field currently lacks this. Risk: may be "just a benchmark" paper, which can struggle for novelty unless failure modes are deeply characterized. |
| **Dataset accessibility** | **18** | Perturb-seq datasets are public (GEO, SRA). Atlas datasets (HCA, Tabula Sapiens) are publicly accessible. Cross-species benchmarks available through scGen. No access restrictions. |
| **Feasibility** | **16** | Most models provide pretrained weights and inference code. Benchmarking is mostly evaluation, not development. Main cost: compute for inference across large datasets (GPU needed but not extreme). Undergraduate timeline: 14–18 weeks. |
| **Evaluation quality** | **17** | Can use standard metrics (R², MSE, accuracy) plus novel OOD metrics. Results are easily visualizable. Multiple distribution shifts provide natural experiments. Strongest path: if failure modes are biophysically interpretable, the paper transcends benchmarking. |
| **Lab relevance** | **15** | Weissman (UCSF) produces the data but is harder to access. Regev (Genentech) and Wang (Toronto) are well-aligned. The Wang lab specifically may compete on the same problem. Weissman may be receptive to a systematic analysis. |

---

### Total: **99 / 120**

### Classification: **Flagship**

**Rationale**: Highest total score. The topic is at the cutting edge of computational biology, datasets are fully accessible, and the contribution (systematic OOD evaluation) is genuinely needed by the field. This project has the highest potential for publication in a top venue. Main risk is the "benchmark paper" stigma — must characterize failure modes biophysically, not just report numbers.
