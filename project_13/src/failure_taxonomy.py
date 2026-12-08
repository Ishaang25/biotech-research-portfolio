"""
Failure taxonomy and analysis for Project 13.
Classifies and analyses pLM prediction failures.
"""

import logging
import numpy as np
import pandas as pd
from typing import Dict, List

logger = logging.getLogger(__name__)


class FailureTaxonomy:
    """Classifies pLM failures into interpretable categories."""

    CATEGORIES = [
        "false_negative_function",
        "false_positive_function",
        "wrong_function_class",
        "low_tm_score",
        "contact_miss",
        "long_range_failure",
        "disorder_region_failure",
        "rare_fold_failure",
        "sequence_length_failure",
    ]

    def classify_failure(self, record) -> str:
        """Assign a failure category to a prediction record."""
        scores = {}
        if record.error_metric > 0.8:
            scores["low_tm_score"] = 1.0
        if record.disorder_fraction > 0.4:
            scores["disorder_region_failure"] = 1.0
        if record.sequence_length > 800:
            scores["sequence_length_failure"] = 1.0
        if record.sequence_identity_to_train < 0.2:
            scores["rare_fold_failure"] = 1.0

        if scores:
            return max(scores, key=scores.get)
        return "other"

    def build_taxonomy_table(self, failures: pd.DataFrame) -> pd.DataFrame:
        """Aggregate failures by category and model."""
        failures["error_category"] = failures.apply(self.classify_failure, axis=1)
        return (
            failures.groupby(["model", "error_category"])
            .agg(count=("protein_id", "count"), mean_error=("error_metric", "mean"))
            .reset_index()
        )
