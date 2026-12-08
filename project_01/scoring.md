# Scoring — Project 01
## Reference-Free Discovery of Unannotated Transcripts in Raw scRNA-seq Data

| Criterion | Score (0–20) | Evidence |
|-----------|:------------:|----------|
| **Research relevance** | **15** | Reference dependency is a known bottleneck in scRNA-seq for non-model organisms, cancer transcriptomes, and novel splicing events. scRNA-seq market growing 15%+ annually. High relevance for cell atlas projects (HCA) and cancer genomics. However, single-cell sparse data limits transcript-level analysis — bulk RNA-seq is a more natural fit for de novo assembly. |
| **Defensible contribution potential** | **12** | A pooled-cell-type assembly approach + benchmark dataset would be a clear methodological advance. Risk: results may be incremental if they simply repackage existing bulk de novo methods. Strongest path is (a) benchmark that exposes gaps in current methods, and (b) a lightweight pooling strategy that genuinely improves sensitivity. |
| **Dataset accessibility** | **18** | Public scRNA-seq datasets are abundant (HCA, 10x Genomics, GEO). Simulated data can be generated with Splatter/polyester with ground truth. Long-read matched datasets (PacBio Iso-Seq) exist for validation. No access restrictions. |
| **Feasibility** | **13** | De novo assembly is computationally expensive (rnaSPAdes requires ~50GB RAM for moderate datasets). However, a pooled-cell-type approach reduces input size. Benchmarking on simulated data is straightforward. Undergraduate timeline: 12–16 weeks achievable with proper scoping. Main risk: computation time on full datasets. |
| **Evaluation quality** | **14** | Can use simulated data with known transcripts for precision/recall, then real data validated against long-read matches. Standard transcript evaluation metrics (TransRate, rnaQUAST) available. Risk: no standard scRNA-seq-specific evaluation benchmark exists, so you must build one. |
| **Lab relevance** | **16** | Satija (NYU), Trapnell (UW), and Treutlein (ETH) labs all work on single-cell methods or atlas-scale data. Satija and Trapnell labs are particularly aligned. A strong methods paper from an undergrad would be noticed in the single-cell community. |

---

### Total: **88 / 120**

### Classification: **Supporting**

**Rationale**: The problem is well-defined and datasets are readily available. The methodological contribution is real but not guaranteed — the gap between "benchmark existing tools" and "genuinely useful new method" requires careful scoping. This is a solid supporting project that could become flagship if the pooling approach yields significant sensitivity gains over existing methods. Strong undergraduate-friendly scope with clear deliverables.
