"""Core computation for P05: Active Learning Perturbation Experiment Selection.

Central computation: given candidate gene/protein perturbations, each with a
model-predicted effect estimate (mean impact) and an uncertainty estimate,
compute an acquisition score and return a ranked shortlist of the next
experiments to run.

Two acquisition functions are provided:

  * UCB with cost penalty:
        score = predicted_impact + kappa * uncertainty - cost_weight * cost
    This favours perturbations that are both impactful and uncertain,
    penalising expensive ones (e.g. harder-to-make guides, overexpression
    vs knockout).

  * Expected information gain (EIG) for a Gaussian surrogate with unit
    observation noise. Running one experiment on candidate i reduces the
    posterior variance sigma_i^2 to (sigma_i^2 * sigma_n^2)/(sigma_i^2 +
    sigma_n^2); the expected log-variance reduction is
        EIG = 0.5 * sigma_i^2 * sigma_n^2 / (sigma_i^2 + sigma_n^2)
    (in nats), i.e. the expected information gain in bits of entropy of the
    posterior. EIG is monotone in uncertainty only, so we combine it with the
    impact term to obtain a balanced acquisition score:
        score = EIG + predicted_impact - cost_weight * cost

All functions are deterministic given a seed. No network I/O, no external
data files; candidate inputs may be synthetic.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "make_synthetic_candidates",
    "ucb_score",
    "expected_information_gain",
    "acquisition_score",
    "rank_candidates",
]


def make_synthetic_candidates(
    n: int = 64,
    seed: int = 0,
    gene_prefix: str = "GENE",
) -> dict:
    """Build a synthetic candidate-perturbation pool.

    Returns a dict with keys ``gene``, ``predicted_impact`` (model mean
    effect estimate), ``uncertainty`` (model std / posterior spread), and
    ``cost`` (relative experimental cost, e.g. in labours). Values are
    drawn from a deterministic seeded RNG.

    Synthetic data only -- not real biological measurements.
    """
    rng = np.random.default_rng(seed)
    n = int(n)
    if n <= 0:
        raise ValueError("n must be a positive integer")

    gene = np.array([f"{gene_prefix}_{i:03d}" for i in range(n)])
    predicted_impact = rng.normal(loc=0.0, scale=1.0, size=n)
    uncertainty = np.abs(rng.normal(loc=0.5, scale=0.4, size=n)) + 0.05
    cost = np.round(rng.uniform(low=0.5, high=3.0, size=n), 2)

    return {
        "gene": gene,
        "predicted_impact": predicted_impact,
        "uncertainty": uncertainty,
        "cost": cost,
    }


def expected_information_gain(uncertainty: np.ndarray, obs_noise_std: float = 1.0) -> np.ndarray:
    """Expected information gain (in nats) from running one experiment.

    Gaussian surrogate, unit-scale observation noise. Higher posterior
    variance on a candidate yields more expected entropy reduction.
    """
    uncertainty = np.asarray(uncertainty, dtype=float)
    s2 = uncertainty ** 2
    n2 = float(obs_noise_std) ** 2
    return 0.5 * s2 * n2 / (s2 + n2)


def ucb_score(
    predicted_impact: np.ndarray,
    uncertainty: np.ndarray,
    kappa: float = 1.0,
    cost: np.ndarray | None = None,
    cost_weight: float = 0.0,
) -> np.ndarray:
    """Upper-confidence-bound style acquisition score.

    score = predicted_impact + kappa * uncertainty - cost_weight * cost
    """
    predicted_impact = np.asarray(predicted_impact, dtype=float)
    uncertainty = np.asarray(uncertainty, dtype=float)
    out = predicted_impact + float(kappa) * uncertainty
    if cost is not None and float(cost_weight) > 0.0:
        out = out - float(cost_weight) * np.asarray(cost, dtype=float)
    return out


def acquisition_score(
    predicted_impact: np.ndarray,
    uncertainty: np.ndarray,
    cost: np.ndarray | None = None,
    kappa: float = 1.0,
    cost_weight: float = 0.0,
    obs_noise_std: float = 1.0,
    eig_weight: float = 1.0,
) -> np.ndarray:
    """Combined acquisition score: EIG + impact + kappa*uncertainty - cost.

    Balances expected information gain (uncertainty reduction) against
    predicted biological impact and experimental cost.
    """
    impact_term = ucb_score(
        predicted_impact, uncertainty, kappa=kappa, cost=cost, cost_weight=cost_weight
    )
    return float(eig_weight) * expected_information_gain(uncertainty, obs_noise_std) + impact_term


def rank_candidates(candidates: dict, top_k: int = 5, **kwargs) -> list[dict]:
    """Rank candidate perturbations by acquisition score; return top-k shortlist.

    Parameters
    ----------
    candidates : dict
        Output of :func:`make_synthetic_candidates` (or any dict with keys
        ``gene``, ``predicted_impact``, ``uncertainty``, and optional
        ``cost``).
    top_k : int
        Number of candidates to shortlist.
    **kwargs
        Forwarded to :func:`acquisition_score`.

    Returns
    -------
    list[dict] of length min(top_k, n) with keys ``rank``, ``gene``,
    ``score``, ``predicted_impact``, ``uncertainty`` (and ``cost`` if given),
    sorted descending by score.
    """
    genes = np.asarray(candidates["gene"])
    n = len(genes)
    if top_k is None or top_k > n:
        top_k = n
    if top_k < 1:
        raise ValueError("top_k must be >= 1")

    scores = acquisition_score(
        candidates["predicted_impact"],
        candidates["uncertainty"],
        cost=candidates.get("cost"),
        **kwargs,
    )
    order = np.argsort(-scores, kind="stable")[:top_k]

    shortlist = []
    for rank, idx in enumerate(order, start=1):
        row = {
            "rank": rank,
            "gene": genes[idx],
            "score": float(scores[idx]),
            "predicted_impact": float(candidates["predicted_impact"][idx]),
            "uncertainty": float(candidates["uncertainty"][idx]),
        }
        if "cost" in candidates:
            row["cost"] = float(candidates["cost"][idx])
        shortlist.append(row)
    return shortlist
