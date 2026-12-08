"""
Project 11: Multi-Objective Protein Mutation Optimisation
=========================================================

Benchmarking framework for Pareto-optimal mutation selection across
stability, activity, and binding objectives.

Design:
  - Objective functions are plug-in predictors (ProteinGym scores,
    stability predictors, binding scores).
  - Optimiser: NSGA-II via pymoo.
  - Evaluation: hypervolume indicator + knee-point detection.

Key references:
  - Notin et al. (2024) ProteinGym
  - OmniGen (bioRxiv 2025) — multi-objective design
  - GFlowNet (bioRxiv 2024)
"""

import logging
from dataclasses import dataclass, asdict
from typing import Callable, Dict, List, Optional
import numpy as np

logger = logging.getLogger(__name__)


@dataclass
class ParetoResult:
    """Output of a multi-objective optimisation run."""
    design_matrix: np.ndarray      # (N_des, n_obj) objective values at Pareto points
    sequences: List[str]           # corresponding sequences
    hypervolume: float
    knee_points: List[int]
    n_evaluations: int
    config: Dict

    def to_dataframe(self):
        import pandas as pd
        rows = []
        for i, seq in enumerate(self.sequences):
            row = {"sequence": seq, "hypervolume_rank": i}
            for j, obj in enumerate(["stability", "activity", "binding"]):
                row[obj] = self.design_matrix[i][j]
            rows.append(row)
        return pd.DataFrame(rows)


def hypervolume_indicator(objs: np.ndarray, reference_point: np.ndarray) -> float:
    """
    Exact hypervolume (HV) for 3 minimisation objectives, relative to
    a reference point strictly dominated by all objective values.

    Slab decomposition: with points sorted by obj1 descending, the
    3-D HV is the integral over obj1 of the 2-D HV of the active
    points' (obj2, obj3) projections.

    Parameters
    ----------
    objs : (N, 3) array of objective values (to be minimised; negate
           maximisation objectives before calling)
    reference_point : (3,) strictly greater than every obj value

    Returns
    -------
    hv : float >= 0
    """
    objs = np.asarray(objs, dtype=float)
    ref = np.asarray(reference_point, dtype=float)
    if objs.ndim != 2 or objs.shape[1] != 3:
        raise ValueError("pilot HV supports exactly 3 objectives")
    # Keep only points dominated by the reference point
    pts = [tuple(o) for o in objs if all(o < ref)]
    if not pts:
        return 0.0
    pts.sort(key=lambda o: -o[0])
    x = [ref[0]] + [o[0] for o in pts] + [0.0]
    total = 0.0
    # Slab k (0-indexed): [x[k], x[k+1]), active points = pts[:k]
    for k in range(len(pts) + 1):
        slab_width = x[k] - x[k + 1]
        if slab_width <= 0:
            continue
        active = [o[1:] for o in pts[:k]]
        total += slab_width * _hv2d(active, ref[1:])
    return float(total)


def _hv2d(points, ref):
    """
    Exact 2-D HV of the union of origin-anchored boxes [0,x]x[0,y],
    relative to reference point ref (ref > all points).
    """
    pts = sorted([p for p in points if p[0] < ref[0] and p[1] < ref[1]],
                 key=lambda p: -p[0])
    total = 0.0
    run_max = 0.0
    prev_x = ref[0]
    for x, y in pts:
        total += (prev_x - x) * run_max
        run_max = max(run_max, y)
        prev_x = x
    total += prev_x * run_max
    return total


def find_knee_points(design_matrix: np.ndarray, n_knees: int = 1) -> List[int]:
    """
    Detect knee points of the Pareto front via the normalized
    distance-to-line (knee point) heuristic.
    """
    if len(design_matrix) < 3:
        return [len(design_matrix) // 2]
    # Normalize objectives to [0, 1]
    mins = design_matrix.min(axis=0)
    ranges = design_matrix.max(axis=0) - mins + 1e-12
    normed = (design_matrix - mins) / ranges
    # Knee point heuristic: for each point p, consider its two Pareto
    # neighbours in the sorted front; find the point that maximises
    # distance from the segment connecting the extreme points.
    ext_a, ext_b = normed[0], normed[-1]
    seg = ext_b - ext_a
    seg_len = np.linalg.norm(seg) + 1e-12
    seg_unit = seg / seg_len
    dists = []
    for p in normed:
        v = p - ext_a
        proj = np.clip(np.dot(v, seg_unit), 0, seg_len)
        closest = ext_a + proj * seg_unit
        dists.append(np.linalg.norm(p - closest))
    dists = np.array(dists)
    # Pick top-n_knees by distance, return their indices
    idxs = np.argsort(dists)[::-1][:n_knees]
    return [int(i) for i in sorted(idxs)]


def nsga2_run(
    objective_fns: Dict[str, Callable[[str], float]],
    initial_sequences: List[str],
    mutate_fn: Callable[[str], str],
    n_gen: int = 50,
    pop_size: int = 20,
    seed: int = 42,
) -> ParetoResult:
    """
    Run NSGA-II over sequence space using plug-in objective functions.

    objective_fns: {"stability": f, "activity": f, "binding": f}
        Each f(seq) -> higher is better (we negate for minimisation).
    """
    try:
        from pymoo.core.problem import Problem
        from pymoo.algorithms.nsga2 import NSGA2
        from pymoo.optimizers import Optimizer, OptimizationResult
    except ImportError:
        logger.error("pymoo not installed. Install with: pip install pymoo")
        raise

    n_obj = len(objective_fns)
    names = list(objective_fns.keys())

    # Encode sequences as indices into initial_sequences + mutated variants
    # Pilot approach: integer genome = index into candidate pool
    rng = np.random.default_rng(seed)
    pool = list(initial_sequences)
    # Expand pool with mutants
    for _ in range(3):
        pool.extend([mutate_fn(s) for s in initial_sequences[:5]])
    n_var = len(pool)

    class SeqProblem(Problem):
        def __init__(self):
            super().__init__(
                n_var=n_var,
                n_obj=n_obj,
                n_constr=0,
                xl_bounds=np.zeros((n_var, 2)),
                xh_bounds=np.ones(n_var) * 2,  # allow 0,1,2 copies
                type_=None,
            )
            self.pool = pool

        def _eval(self, X, out, *args, **kwargs):
            scores = np.zeros((len(X), n_obj))
            for i, x in enumerate(X):
                seq = self.pool[int(x[0]) % len(self.pool)]
                for j, name in enumerate(names):
                    scores[i, j] = -objective_fns[name](seq)  # negate: minimise
            out["F"] = scores

    problem = SeqProblem()
    algorithm = NSGA2(pop_size=min(pop_size, n_var))
    optimizer = Optimizer(algorithm, n_var=n_var, n_obj=n_obj, seed=seed)
    res = optimizer.minimize(problem, max_feas=400)

    F = res.opt.get("F")
    seqs = [pool[int(r[0]) % len(pool)] for r in res.opt.get("X")]
    ref = np.array([np.max(F[:, j]) * 1.1 + 0.01 for j in range(n_obj)])
    hv = hypervolume_indicator(-F, ref * 1.5)  # negate back to maximisation
    knees = find_knee_points(-F, n_knees=2)

    return ParetoResult(
        design_matrix=F,
        sequences=seqs,
        hypervolume=hv,
        knee_points=knees,
        n_evaluations=res.feas.get() if hasattr(res.feas, "get") else 400,
        config={"n_gen": n_gen, "pop_size": pop_size, "seed": seed},
    )
