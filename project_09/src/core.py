"""Core computations for P09: tumour immune exclusion.

Defines an "immune-exclusion fraction" metric from compartment-level
immune-cell counts, plus a small linear predictor of that fraction from
a few covariates.

- Pure functions and one dataclass only; no network I/O, no external
  data files.
- ALL data generated or used in this package is SYNTHETIC. Nothing in
  this module is derived from real patient measurements, and no result
  computed here is an experimental or clinical result.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

#: Default anti-tumour marker used by the metric (CD8+ T cells).
DEFAULT_MARKER = "CD8"

#: Column order for the covariate matrix X used by the linear predictor.
COVARIATE_NAMES = ("fibroblast_density", "stroma_area_fraction", "normal_tissue_cd8")


@dataclass(frozen=True)
class CompartmentProfile:
    """Compartment-level immune-cell counts for one tissue sample.

    ``interstitium`` is the tumour-cell compartment (the part of the
    microenvironment in which an immune signal counts as "infiltrating").
    ``stroma`` and ``normal`` are compartments outside the tumour, where
    the same immune signal is "excluded".

    Values are non-negative counts or area-normalized densities, keyed
    by cell marker (e.g. ``"CD8"``).
    """

    interstitium: Mapping[str, float]
    stroma: Mapping[str, float]
    normal: Mapping[str, float]

    def count(self, marker: str, compartment: str) -> float:
        """Return the count of ``marker`` in ``compartment`` (0.0 if absent)."""
        if compartment not in ("interstitium", "stroma", "normal"):
            raise ValueError(f"unknown compartment: {compartment!r}")
        return float(getattr(self, compartment).get(marker, 0.0))


def immune_exclusion_fraction(
    profile: CompartmentProfile, marker: str = DEFAULT_MARKER
) -> float:
    """Fraction of the anti-tumour immune signal excluded from the TME.

    Defined as ``1 - interstitium / total`` over the three compartments.
    Returns 0.0 for fully infiltrated samples (all signal in the
    interstitium), 1.0 for fully excluded samples, and 0.0 when the
    total marker count is zero (undefined; documented sentinel).
    """
    inter = profile.count(marker, "interstitium")
    total = (
        inter
        + profile.count(marker, "stroma")
        + profile.count(marker, "normal")
    )
    if total <= 0.0:
        return 0.0
    return 1.0 - inter / total


def train_exclusion_predictor(
    X: np.ndarray, y: np.ndarray
) -> tuple[LinearRegression, float]:
    """Fit a small linear predictor ``exclusion ~ X``.

    Returns ``(model, r2_train)`` where ``r2_train`` is the R^2 of the
    fit on the training rows.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    if X.ndim != 2 or X.shape[0] != y.shape[0]:
        raise ValueError("X must be a (n_samples, n_covariates) array matching y")
    model = LinearRegression().fit(X, y)
    return model, float(r2_score(y, model.predict(X)))


def predict_exclusion(model: LinearRegression, X: np.ndarray) -> np.ndarray:
    """Predict exclusion fractions for rows of ``X`` with a trained model."""
    return model.predict(np.asarray(X, dtype=float))


def make_synthetic_dataset(
    n: int = 400, seed: int = 0
) -> tuple[list[CompartmentProfile], np.ndarray, np.ndarray]:
    """Generate a SYNTHETIC dataset with a planted positive relationship.

    Fibroblast density is planted as a positive driver of exclusion:
    as fibroblast density rises, interstitium CD8 counts fall and
    stroma CD8 counts rise, so the exclusion fraction increases.
    Stroma area fraction and normal-tissue CD8 are unrelated
    covariates (noise dimensions for the predictor).

    Returns ``(profiles, X, y)`` where ``X`` columns follow
    ``COVARIATE_NAMES`` and ``y`` are exclusion fractions computed
    from the same profiles.
    """
    rng = np.random.default_rng(seed)
    fibro = rng.uniform(0.0, 1.0, n)
    stroma_frac = rng.uniform(0.1, 0.9, n)
    normal_cd8 = rng.normal(1.0, 0.2, n).clip(min=0.0)
    inter_cd8 = (10.0 * (1.0 - 0.8 * fibro) + rng.normal(0.0, 0.5, n)).clip(min=0.0)
    stroma_cd8 = (10.0 * (0.2 + 1.2 * fibro) + rng.normal(0.0, 0.5, n)).clip(min=0.0)

    X = np.column_stack([fibro, stroma_frac, normal_cd8])
    profiles: list[CompartmentProfile] = [
        CompartmentProfile(
            {"CD8": float(i), "CD4": 5.0},
            {"CD8": float(s), "CD4": 3.0},
            {"CD8": float(norm)},
        )
        for i, s, norm in zip(inter_cd8, stroma_cd8, normal_cd8)
    ]
    y = np.array([immune_exclusion_fraction(p) for p in profiles])
    return profiles, X, y


def __all__() -> list[str]:  # pragma: no cover - convenience
    return [
        "DEFAULT_MARKER",
        "COVARIATE_NAMES",
        "CompartmentProfile",
        "immune_exclusion_fraction",
        "train_exclusion_predictor",
        "predict_exclusion",
        "make_synthetic_dataset",
    ]


__all__: Any = [
    "DEFAULT_MARKER",
    "COVARIATE_NAMES",
    "CompartmentProfile",
    "immune_exclusion_fraction",
    "train_exclusion_predictor",
    "predict_exclusion",
    "make_synthetic_dataset",
]
