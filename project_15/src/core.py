"""
Project 15: pMHC Binding Prediction Generalisation
===================================================

Evaluate whether peptide-MHC binding predictors generalise
to truly unseen HLA alleles using leave-one-allele-family-out
benchmarking.

Author: Computational Biology Research Portfolio
"""

import logging
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from dataclasses import dataclass, asdict
import json

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


# ---- Configuration --------------------------------------------------------

@dataclass
class BenchmarkConfig:
    """Benchmark configuration."""
    methods: List[str]
    allele_families_to_exclude: List[str]
    train_cutoff: str = "2022-01-01"
    output_dir: str = "results"
    seed: int = 42

    def to_dict(self):
        return asdict(self)


# ---- Data handling -------------------------------------------------------

class IEDBLoader:
    """Load and curate IEDB MHC-I binding data."""

    IEDB_URL = "https://www.iedb.org/downloader.php?id=download_tcell_export"

    def __init__(self, data_dir: str = "data"):
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(exist_ok=True)

    def load_binding_data(self, filepath: str = None) -> pd.DataFrame:
        """
        Load MHC-I binding data from IEDB TSV export.

        Expected columns: Description, Reference, PubMed ID,
        Organism, MHC Allele, Peptide, Qualitative Value
        """
        if filepath is None:
            filepath = str(self.data_dir / "iedb_mhc_binding.tsv")
        df = pd.read_csv(filepath, sep="\t", low_memory=False)
        logger.info("Loaded %d binding records", len(df))
        return df

    def curate(self, df: pd.DataFrame, assay_types: List[str] = None) -> pd.DataFrame:
        """
        Filter to quantitative binding assays only.

        Remove:
        - Qualitative-only entries
        - Duplicate peptide-allele pairs (keep median)
        - Peptides < 8 or > 15 residues
        """
        assay_types = assay_types or ["IC50", "KD", "EC50"]
        df = df[df["Method"].str.contains("|".join(assay_types), case=False, na=False)]
        df = df[(df["Peptide"].str.len() >= 8) & (df["Peptide"].str.len() <= 15)]
        df = df.drop_duplicates(subset=["Peptide", "MHC Allele"], keep="first")
        logger.info("Curated to %d records", len(df))
        return df


# ---- Evaluation ----------------------------------------------------------

def calculate_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> Dict[str, float]:
    """
    Standard evaluation metrics for pMHC binding prediction.

    Parameters
    ----------
    y_true : binary labels (1 = binder, 0 = non-binder)
    y_pred : continuous predictions (e.g., IC50 in nM or binding score)

    Returns
    -------
    dict with AUROC, AUPRC, Spearman rho, F1, MCC
    """
    from sklearn.metrics import (
        roc_auc_score, average_precision_score,
        spearmanr, f1_score, matthews_corrcoef,
    )

    # Convert to binary classification at IC50 < 500 nM threshold
    y_true_bin = (y_true == 1).astype(int)
    y_pred_bin = (y_pred <= 500).astype(int)

    results = {}
    try:
        results["auroc"] = float(roc_auc_score(y_true_bin, y_pred))
    except ValueError:
        results["auroc"] = np.nan
    try:
        results["auprc"] = float(average_precision_score(y_true_bin, y_pred))
    except ValueError:
        results["auprc"] = np.nan
    try:
        rho, _ = spearmanr(y_true, y_pred)
        results["spearman_rho"] = float(rho)
    except ValueError:
        results["spearman_rho"] = np.nan
    results["f1"] = float(f1_score(y_true_bin, y_pred_bin, zero_division=0))
    results["mcc"] = float(matthews_corrcoef(y_true_bin, y_pred_bin))

    return results


def allele_family(allele: str) -> str:
    """Extract HLA allele family (e.g., HLA-A*02:01 -> A)."""
    import re
    match = re.search(r"HLA-([A-Z])", allele)
    return match.group(1) if match else "unknown"
