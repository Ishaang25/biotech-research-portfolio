"""
Project 10 — CCLE (Broad Institute) data loader.

LOCAL-FILE ONLY: this module parses two files already present on disk
(project_10/data/ccle_expr_tpm.txt.gz and ccle_rppa.csv). It performs no
network I/O and sends data nowhere.

CCLE is a *cross-section*: one expression + protein-measurement profile per
cancer cell line. It is NOT a matched baseline/treated-pair, so it supports a
real **state landscape** (where do cell lines sit in expression space?) and
**regulator-distinguishes-states** analysis (which RPPA proteins separate the
states?), but not a true longitudinal transition. The transition machinery in
`state_transitions.py` is therefore demonstrated on a documented,
biologically-grounded proxy (SOX10 high-vs-low, the drug-tolerant-persister
regulator flagged in the P10 audit), stated plainly in the report.

Verified formats (downloaded 2024-12 from data.broadinstitute.org, no auth):
  expression: CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz
              tab-separated; row 0 = ['gene_id','transcript_ids',
              <cell_line_1>, ...]; 57,820 gene rows x 1,020 cell lines.
              Values are whitespace-padded TPM strings.
  RPPA:       CCLE_RPPA_20181003.csv
              column 0 = cell line, columns 2.. = 214 protein assays.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


# Candidate-regulator panel: a curated, pathway-organized set of CCLE RPPA
# assays (exact names as they appear in the 20181003 release). All are
# biologically relevant to drug-tolerant-persister / resistance biology:
# receptor tyrosine kinases, PI3K/AKT/mTOR, apoptosis, proliferation,
# EMT, and DNA-repair/stress. RPPA has no SOX10 assay, so the DTP-specific
# regulator from the audit is not directly measurable here (documented).
REGULATOR_PANEL = [
    # Receptor tyrosine kinases / upstream signaling
    "EGFR", "EGFR_pY1173", "HER2", "c-Kit", "c-Met", "VEGFR2", "JAK2",
    # PI3K / AKT / mTOR / translation
    "PI3K-p110-alpha", "Akt", "Akt_pS473", "Akt_pT308",
    "p70S6K", "S6_pS235_S236", "mTOR", "mTOR_pS2448", "PTEN",
    # Apoptosis / survival
    "Bcl-2", "Bcl-xL", "Bax", "Bad_pS112", "Bak_Caution",
    "Bim(CST2933)", "Caspase-8_Caution", "HSP70_Caution", "14-3-3_beta",
    # Proliferation / cell cycle
    "Cyclin_B1", "Cyclin_D1", "Cyclin_E1", "CDK1", "p21", "p27",
    "PCNA_Caution", "c-Myc_Caution",
    # EMT / invasion
    "E-Cadherin", "N-Cadherin", "Snail_Caution", "Fibronectin", "PAI-1",
    # DNA damage / stress / repair
    "BRCA2_Caution", "RAD51", "MSH2", "Chk2", "53BP1", "TIGAR",
    # Notch / Hippo / YAP
    "Notch1", "YAP_Caution", "YAP_pS127_Caution", "ETS-1",
    # Estrogen / breast-relevant
    "ER-alpha", "GATA3",
]


def load_ccle_expression(
    path: str,
    gene_subset: int = 5000,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Load CCLE rSEM TPM into a log2(TPM+1) matrix.

    Returns
    -------
    expr : (N_genes, N_cell_lines) DataFrame; index=gene_id, cols=cell lines.
    cell_lines : ordered column names.
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = next(fh).rstrip("\n").split("\t")
        cell_lines = header[2:]
        if verbose:
            print(f"CCLE expression: {len(cell_lines)} cell lines")

        gene_ids: List[str] = []
        mat: List[List[float]] = []
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            gene_ids.append(parts[0])
            rowvals = [0.0] * len(cell_lines)
            for j, v in enumerate(parts[2:2 + len(cell_lines)]):
                s = v.strip()
                try:
                    rowvals[j] = float(s)
                except ValueError:
                    rowvals[j] = 0.0
            mat.append(rowvals)

    vals = np.asarray(mat, dtype=float)
    expr = pd.DataFrame(vals, index=gene_ids, columns=cell_lines)
    expr = expr.map(lambda x: 0.0 if x <= 0 else np.log2(x + 1.0))

    if gene_subset and gene_subset < expr.shape[0]:
        top = expr.var(axis=1).nlargest(gene_subset).index
        expr = expr.loc[top]
        if verbose:
            print(f"  kept top {gene_subset} of {len(gene_ids)} genes by variance")

    return expr, cell_lines


def load_ccle_rppa(path: str, verbose: bool = True) -> pd.DataFrame:
    """Load CCLE RPPA protein assays -> (cell_line x assay), numerised."""
    df = pd.read_csv(path, header=0, index_col=0)
    df.columns = [str(c).strip() for c in df.columns]
    df = df.apply(pd.to_numeric, errors="coerce")
    if verbose:
        print(f"CCLE RPPA: {df.shape[0]} cell lines x {df.shape[1]} assays")
    return df


def select_regulators(rppa: pd.DataFrame,
                      panel: List[str] = REGULATOR_PANEL) -> pd.DataFrame:
    """Pick the RPPA columns matching the candidate panel (case-insensitive)."""
    picked: Dict[str, str] = {}
    used = set()
    for probe in panel:
        for col in rppa.columns:
            if col in used:
                continue
            if probe.lower() in col.lower():
                picked[probe] = col
                used.add(col)
                break
    return rppa[list(picked.values())]


def align_cell_lines(expr: pd.DataFrame, rppa: pd.DataFrame
                      ) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """
    Intersect the cell-line axis of the two matrices.

    `expr` is oriented gene x cell_line (cell lines are the *columns*);
    `rppa` is oriented cell_line x assay (cell lines are the *index*).
    Returns (expr_c, rppa_c, common) where both share the identical
    `common` cell-line axis: expr_c.columns == common, rppa_c.index == common.
    """
    common = [c for c in expr.columns if c in rppa.index]
    return expr[common], rppa.loc[common], common
