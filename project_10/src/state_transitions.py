"""
Project 10: Treatment-Induced Cancer Cell-State Transitions
=============================================================

Core module for analysing cell-state transitions in cancer
drug response data and scoring candidate regulators of resistance.

Pipeline:
  1. Load drug response expression data (bulk RNA-seq or scRNA-seq)
  2. Define cell states via clustering of expression profiles
  3. Estimate transition probabilities between states under drug
  4. Score transcription factors / regulators as transition drivers
"""

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from dataclasses import dataclass, asdict

import numpy as np
import pandas as pd
from scipy import stats
from scipy.sparse import csr_matrix
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

logger = logging.getLogger(__name__)


@dataclass
class TransitionMatrixResult:
    """Result of a state transition analysis."""
    n_states: int
    transition_probs: np.ndarray      # (S, S) stationary transition matrix
    drug_effect_strength: float       # aggregate shift under treatment
    dominant_transitions: List[Tuple[int, int, float]]
    regulator_scores: Dict[str, float]  # regulator name -> log-likelihood ratio
    base_labels: Optional[np.ndarray] = None  # baseline state labels

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame(
            self.transition_probs,
            index=[f"state_{i}" for i in range(self.n_states)],
            columns=[f"state_{j}" for j in range(self.n_states)],
        )


class StateTransitionAnalyzer:
    """
    Defines expression-based cell states and estimates their
    transition dynamics under drug treatment.

    Assumptions:
      - States are defined in the untreated (baseline) condition.
      - Under drug, the same expression space partitions into a
        mixture of the original states (some cells shift states).
      - Transition probability P(state_j | drug, started state_i)
        is estimated by nearest-neighbour state assignment of
        treated cells to baseline states.
    """

    def __init__(self, n_states: int = 4, seed: int = 42):
        self.n_states = n_states
        self.seed = seed
        self._centers: Optional[np.ndarray] = None
        self._scaler: Optional[StandardScaler] = None

    def fit_states(self, baseline_expr: np.ndarray) -> np.ndarray:
        """
        Fit KMeans on baseline (untreated) expression.

        Parameters
        ----------
        baseline_expr : (N, G) expression matrix (log counts / log2 TPM)

        Returns
        -------
        labels : (N,) baseline state labels
        """
        self._scaler = StandardScaler().fit(baseline_expr)
        X = self._scaler.transform(baseline_expr)
        km = KMeans(n_clusters=self.n_states, n_init=10, random_state=self.seed)
        labels = km.fit_predict(X)
        self._centers = km.cluster_centers_
        logger.info("Fitted %d states on %d x %d matrix",
                    self.n_states, *baseline_expr.shape)
        return labels

    def assign_states(self, expr: np.ndarray) -> np.ndarray:
        """Assign expression rows to fitted states (nearest centre)."""
        if self._scaler is None:
            raise RuntimeError("Call fit_states() first.")
        X = self._scaler.transform(expr)
        d2 = np.sum((X[:, None, :] - self._centers[None, :, :]) ** 2, axis=2)
        return np.argmin(d2, axis=1)

    def estimate_transitions(
        self, baseline_expr: np.ndarray, treated_expr: np.ndarray
    ) -> TransitionMatrixResult:
        """
        Estimate the transition matrix between baseline states
        under drug treatment.

        Parameters
        ----------
        baseline_expr : (N0, G) untreated expression
        treated_expr : (N1, G) drug-treated expression

        Returns
        -------
        TransitionMatrixResult
        """
        base_labels = self.fit_states(baseline_expr)
        treat_labels = self.assign_states(treated_expr)

        S = self.n_states
        trans_counts = np.zeros((S, S), dtype=int)
        for s0, s1 in zip(base_labels, treat_labels):
            trans_counts[s0, s1] += 1
        transition_probs = trans_counts / np.maximum(trans_counts.sum(axis=1, keepdims=True), 1)

        dominant = []
        for i in range(S):
            j = int(np.argmax(transition_probs[i]))
            dominant.append((i, j, float(transition_probs[i, j])))
        drug_effect = float(np.mean(np.abs(transition_probs - 1.0 / S)))

        return TransitionMatrixResult(
            n_states=S,
            transition_probs=transition_probs,
            drug_effect_strength=drug_effect,
            dominant_transitions=dominant,
            regulator_scores={},
            base_labels=base_labels,
        )

    def score_regulators(
        self,
        tf_expr: np.ndarray,
        tf_names: List[str],
        baseline_expr: np.ndarray,
        treated_expr: np.ndarray,
    ) -> Dict[str, float]:
        """
        Score each candidate regulator as a driver of state transition
        using a two-sample rank test (Wilcoxon) between baseline cells
        in the most-shifted state and treated cells.

        Higher positive scores -> regulator activity predicts transition.
        """
        result = self.estimate_transitions(baseline_expr, treated_expr)
        i0, j0, _ = result.dominant_transitions[0]
        base_mask = result.base_labels == i0
        base_sub = tf_expr[base_mask]
        treat_sub = tf_expr  # treated cells

        scores = {}
        for name, col in zip(tf_names, range(tf_expr.shape[1])):
            x, y = base_sub[:, col], treat_sub[:, col]
            try:
                _, p = stats.mannwhitneyu(x, y)
            except ValueError:
                continue
            # signed, effect-size-ish score
            u = np.mean(y) - np.mean(x)
            scores[name] = float(u * np.log(1.0 / max(p, 1e-300)))
        result.regulator_scores = scores
        return scores
