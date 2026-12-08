# Project 11 — Protein Mutation Optimisation (supporting)

**Scope:** supporting project. The multi-objective optimisation *framework*
is complete and its pure-geometry parts are validated; the NSGA-II runner is
in place but depends on `pymoo` (not installed here), so it is tested for
graceful degradation, not for a real optimisation run.

## What was built / verified
`src/pareto_optimization.py`:
- `hypervolume_indicator` — exact 3-D hypervolume (slab decomposition over a
  2-D HV). **Verified analytically**: a single point (0.5,0.5,0.5) vs ref (1,1,1)
  → 0.125 = 0.5³; two points {0.125-box, extra} → 0.137; a non-dominated
  point adds no volume; a point outside the reference gives 0.
- `find_knee_points` — normalized distance-to-extreme-segment heuristic.
  Verified it picks the elbow (index 1) on a convex synthetic front and falls
  back to a valid index on a short front.
- `nsga2_run` — pymoo-based NSGA-II over an integer-encoded sequence pool.
- `ParetoResult.to_dataframe`.

## Verification result
**7 tests pass.** The hypervolume values match closed-form expectations to
1e-9; knee detection recovers the synthetic elbow; and `nsga2_run` correctly
raises `ImportError` when `pymoo` is absent (documented, not hidden).

## One limitation
`pymoo` is not installed in this environment, so no optimisation was actually
executed — only the indicator/geometry were validated, and the runner was
checked for graceful failure. A real run also needs a *real* objective oracle
(ProteinGym / stability / binding predictors), which is not yet wired in.

## What a real-data version needs
- `pip install pymoo`
- plug-in objective functions on a candidate-pool of real protein sequences
  (e.g. ProteinGym scores) instead of the synthetic surrogate,
- and reporting hypervolume + knee points on that run.

## Reproduce
```
cd project_11 && python -m pytest tests/ -q
```
