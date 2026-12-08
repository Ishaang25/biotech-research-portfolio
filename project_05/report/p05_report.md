# Project 05 — Active-Learning Perturbation Selection (supporting)

**Scope:** supporting project. Core computation + synthetic validation.
All candidates are **synthetic**; the acquisition function is what's under
test, not any biological result.

## What was built
`src/core.py` — experiment-selection for a virtual-cell model:
- `make_synthetic_candidates(n)` — a deterministic pool of candidate
  perturbations, each with `predicted_impact` (model mean effect),
  `uncertainty` (posterior spread), and `cost` (relative lab effort).
- `expected_information_gain` — Gaussian-surrogate EIG:
  `0.5·σ²·σn²/(σ²+σn²)` (nats of expected posterior-entropy reduction).
- `ucb_score` — `impact + κ·uncertainty − cost_weight·cost`.
- `acquisition_score` — `EIG + UCB`, balancing information gain vs impact
  vs cost.
- `rank_candidates` — returns a top-k shortlist, stable-tied, descending.

## Synthetic result
On the seeded synthetic pool, the acquisition ranking **prefers candidates
that are simultaneously high-impact and high-uncertainty and low-cost**, and
deterministically so (same seed → same shortlist). The EIG term is monotone
in uncertainty only, so it acts as an explore-encouragement that the impact
and cost terms temper. **8 tests pass** (monotonicity, determinism,
top-k cap, cost-penalty effect, shape).

## One limitation
The scores assume the surrogate's `uncertainty` is a *valid* posterior
spreads estimate. In a real virtual-cell loop that depends on the model's
own uncertainty being calibrated — an uncalibrated or over-confident model
would make the acquisition score misleading (high "EIG" where none is real).
Cost is a single scalar; real experiments have multi-dimensional cost
(guides, time, validation).

## What a real-data version needs
- A virtual-cell model (e.g. CellOracle / GEARS) exposing posterior
  uncertainty per gene knockdown, and
- a cost model (guide availability, knockdown efficiency),
- then a closed loop: rank → run top-k → update posterior → re-rank,
  reporting *expected improvement in a held-out readout* vs random / top-impact
  baselines.

## Reproduce
```
cd project_05 && python -m pytest tests/ -q
```
