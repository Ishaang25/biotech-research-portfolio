"""Evaluation runner for Project 13."""

import logging
from pathlib import Path
from typing import Dict, List

import numpy as np

logger = logging.getLogger(__name__)


class EvaluationRunner:
    """Coordinates pLM inference and collects metrics."""

    def __init__(self, config, output_dir="results"):
        self.config = config
        self.output_dir = Path(output_dir)

    def run_function_prediction(self, sequences, labels):
        raise NotImplementedError("Phase B")

    def run_structure_recovery(self, sequences, structures):
        raise NotImplementedError("Phase B")

    def run_contact_prediction(self, sequences, native_contacts):
        raise NotImplementedError("Phase B")
