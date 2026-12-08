# Scoring: Confidently Incorrect Cell-Type Annotations via Uncertainty Calibration

## Scores (0–20 per criterion)

| Criterion | Score | Evidence |
|-----------|-------|----------|
| Research relevance | 17/20 | Cell-type annotation is a universal step in scRNA-seq pipelines; confidently incorrect annotations cause widespread reproducibility failures. HCA, Tabula Sapiens, and clinical single-cell workflows all depend on reliable annotation. Active problem in comp bio community. |
| Defensible contribution potential | 16/20 | Calibration benchmarking (ECE, reliability diagrams) is clearly novel for scRNA-seq annotation tools. Temperature scaling and conformal prediction application is a genuine gap. The "confidently incorrect" detection pipeline is a concrete, testable deliverable. Risk: technique may be too simple for a flagship thesis project unless extended. |
| Dataset accessibility | 19/20 | PBMC 3k/68k, Human Cell Atlas, Tabula Sapiens all freely downloadable via 10x Genomics and HCA portals. No authentication barriers. Multiple gold-standard annotated subsets available. Splatter for simulated data. |
| Feasibility | 18/20 | Uses established Python tools (scvi-tools, scanpy, anndata). Calibration metrics (ECE, Brier score) are simple to implement. Conformal prediction libraries available. A 6–9 month undergraduate project is realistic. Main complexity is assembling diverse benchmarks. |
| Evaluation quality | 17/20 | Can compare 4–5 annotation tools across 3–4 datasets with gold-standard labels. Standard calibration metrics (ECE, reliability diagrams, Brier score) provide rigorous evaluation. Conformal prediction adds theoretical guarantees. Benchmark results would be publishable as a methodology paper. |
| Lab relevance | 15/20 | Satija (NYU), Stegle (DKFZ/EMBL), and Theis (Helmholtz Munich) all directly relevant. Satija leads annotation benchmarking. Stegle's Bayesian uncertainty focus is a strong match. Theis's scverse tools are the objects of evaluation. Alignment is clear but the project sits at the intersection of their work rather than squarely within any one lab's primary focus. |

**Total: 102/120**

## Classification: **Supporting**

This is a strong supporting project. The problem is genuine, the datasets are accessible, and the evaluation framework would produce community value. The calibration techniques are well-established in ML and their application to single-cell annotation is a clear gap. However, the project's contribution is primarily evaluative rather than methodologically novel, which limits flagship potential. It could be elevated to flagship status if extended with a genuinely novel calibration method (e.g., biologically informed conformal prediction sets that incorporate cell-type ontology constraints) or if the benchmark becomes the foundation for a follow-on methodological paper. As a standalone project, it provides solid training in single-cell methods, uncertainty quantification, and reproducible benchmarking — an excellent supporting project that could seed a flagship follow-on.
