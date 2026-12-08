# Scoring — Project 17

## Scores (0–20 each)

| Criterion | Score | Rationale |
|-----------|-------|-----------|
| Research relevance | 15 | Robustness of metabolic models is important for metabolic engineering, drug discovery, and microbiome modeling, but it is a *methodology* problem rather than a direct biological discovery. Relevance is solid but narrower than disease-genomics projects. Moderate funding priority. |
| Defensible contribution | 16 | A cross-model, cross-method robustness benchmark suite is genuinely novel. No standardized comparison exists. An undergraduate can implement this in 5–6 months using existing tools (COBRApy, SAlib). The contribution is a community resource, which is a credible output. |
| Dataset accessibility | 18 | BiGG Models provides 100+ freely downloadable GEMs. Kinetic parameters available via BRENDA. E. coli iJO1366 is the gold-standard benchmarking model. All tools are open-source Python. No institutional login required. |
| Feasibility | 17 | All building blocks exist: COBRApy for constraint-based simulation, SAlib for sensitivity analysis, BiGG for models. The work is integration + benchmarking + standardization rather than novel algorithm development. Estimated 5–6 months at 10–15 hrs/week. Single CPU sufficient (no GPU needed). |
| Evaluation quality | 15 | Robustness metrics are well-defined (FVA range, flux CV, Sobol' indices). However, there is no ground-truth for "correct" robustness — the value is in enabling reproducible comparison across studies. Evaluation quality depends on how well the benchmark is adopted by the community. |
| Lab relevance | 14 | Nielsen (Chalmers) and Palsson (UCSD) are the natural homes. Both are generous with code/tools and have a track record of community resource papers. However, these labs are highly competitive and may prefer more biologically novel projects over benchmarking. Fleming (Galway) has a growing GEM program. |

**Total: 95 / 120**

## Classification: **Likely Acceptable**

Strong feasibility, excellent dataset access, and genuine novelty in the benchmark-suite angle. The main limitation is that benchmarking papers can be harder to publish in top-tier systems biology journals unless they are adopted as community standards. Recommend if the student is comfortable with Python scientific computing and interested in methods development. Pairing with a small biological application (e.g., applying the benchmark to M. tuberculosis drug-target prediction) would strengthen the story.
