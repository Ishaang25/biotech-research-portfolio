"""
Project 13: Protein Language Model Failure Analysis
====================================================

Core module for evaluating and analysing failure modes of
protein language models on out-of-distribution sequences.

Author: Computational Biology Research Portfolio
"""

import os
import json
import logging
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from dataclasses import dataclass, field, asdict
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

logger = logging.getLogger(__name__)


# ---- Configuration --------------------------------------------------------

@dataclass
class EvalConfig:
    """Configuration for a single pLM evaluation run."""
    model_name: str
    task: str  # "function_prediction", "structure_recovery", "contact_prediction"
    dataset: str
    ood_identity_cutoff: float
    output_dir: str = "results"
    seed: int = 42

    def to_dict(self):
        return asdict(self)


@dataclass
class FailureRecord:
    """Records a single prediction failure."""
    protein_id: str
    protein_family: str
    sequence_length: int
    model: str
    task: str
    prediction: any
    ground_truth: any
    error_metric: float
    sequence_identity_to_train: float
    disorder_fraction: float
    gc_content: float
    secondary_structure_composition: str
    error_category: str = ""
    notes: str = ""


# ---- Sequence utilities ---------------------------------------------------

def cluster_sequences_by_identity(
    sequences: Dict[str, str],
    identity_cutoff: float,
    mmseqs_path: str = "mmseqs2",
) -> Dict[str, List[str]]:
    """Cluster sequences by sequence identity using MMseqs2."""
    logger.info(
        "Clustering %d sequences at %.0f%% identity using %s",
        len(sequences), identity_cutoff * 100, mmseqs_path,
    )
    raise NotImplementedError("MMseqs2 clustering wrapper — implement in Phase B")


def create_ood_splits(
    train_clusters: Dict[str, List[str]],
    test_clusters: Dict[str, List[str]],
    min_train_size: int = 100,
) -> Tuple[List[str], List[str]]:
    """Create train/test splits that enforce OOD constraints."""
    raise NotImplementedError("OOD split logic — implement in Phase B")


# ---- Metrics --------------------------------------------------------------

def tm_score(predicted_coords: np.ndarray, native_coords: np.ndarray) -> float:
    """Compute TM-score between predicted and native structures."""
    L = len(predicted_coords)
    d0 = 1.24 * (max(L, 15) - 15) ** (1.0 / 3.0) - 1.8
    d0 = max(d0, 0.5)
    d = np.linalg.norm(predicted_coords - native_coords, axis=1)
    return np.sum(1.0 / (1.0 + (d / d0) ** 2)) / L


def contact_precision(
    predicted_contacts: np.ndarray,
    native_contacts: np.ndarray,
    top_l: int = None,
) -> float:
    """Compute precision of top-L predicted contacts."""
    L = len(predicted_contacts)
    top_l = top_l or L
    mask = np.triu(np.ones_like(predicted_contacts, dtype=bool), k=6)
    masked_pred = predicted_contacts * mask
    top_indices = np.argsort(masked_pred.ravel())[-top_l:]
    top_predicted = np.zeros_like(masked_pred).ravel()
    top_predicted[top_indices] = 1
    top_predicted = top_predicted.reshape(L, L)
    true_positives = np.sum(top_predicted * native_contacts)
    return true_positives / max(np.sum(top_predicted), 1)


# ---- Experiment logging ---------------------------------------------------

class ExperimentLogger:
    """Logs experiment configuration and results to a structured directory."""

    def __init__(self, output_dir: str, experiment_name: str):
        self.output_dir = Path(output_dir) / experiment_name
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.metrics_file = self.output_dir / "metrics.jsonl"
        self._setup_logging()

    def _setup_logging(self):
        handler = logging.FileHandler(self.output_dir / "experiment.log", mode="w")
        handler.setFormatter(
            logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
        )
        logger.addHandler(handler)
        logger.setLevel(logging.INFO)

    def log_config(self, config: dict):
        with open(self.output_dir / "config.json", "w") as f:
            json.dump(config, f, indent=2)

    def log_metric(self, metric_name: str, value: float, step: int = 0):
        record = {"step": step, "metric": metric_name, "value": value,
                  "timestamp": datetime.now().isoformat()}
        df = pd.DataFrame([record])
        df.to_json(self.metrics_file, orient="records", lines=True, mode="a")

    def save_failure_table(self, failures: pd.DataFrame, filename: str = "failures.csv"):
        path = self.output_dir / filename
        failures.to_csv(path, index=False)
