#!/usr/bin/env python3
"""Project 15: Download and curate IEDB MHC class I binding data."""
import logging
import pandas as pd
from pathlib import Path

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(exist_ok=True)
RAW_PATH = DATA_DIR / "iedb_tcell.tsv"


def download_iedb() -> pd.DataFrame:
    if RAW_PATH.exists():
        logger.info("Using cached: %s", RAW_PATH)
        return pd.read_csv(RAW_PATH, sep="\t", low_memory=False)
    import requests
    logger.info("Downloading IEDB full export...")
    url = "https://www.iedb.org/cgi-bin/downloads/download_epitope_export.php?export=download_all"
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    RAW_PATH.write_text(r.text, encoding="utf-8")
    df = pd.read_csv(RAW_PATH, sep="\t", low_memory=False)
    logger.info("Loaded %d rows, %d cols", len(df), len(df.columns))
    return df


def curate_mhci(df: pd.DataFrame) -> pd.DataFrame:
    """Filter to MHC class I, standard peptide length, deduplicated."""
    df = df.copy()
    if "MHC class" in df.columns:
        df = df[df["MHC class"].astype(str).str.strip() == "I"]
    elif "MHC Allele" in df.columns:
        df = df[df["MHC Allele"].str.startswith(("HLA-A", "HLA-B", "HLA-C"))]
    pep = df["Peptide"]
    df = df[pep.str.len().between(8, 15)]
    df = df[pep.str.match(r"^[A-Z]+$")]
    dedup_cols = [c for c in ["Peptide", "MHC Allele"] if c in df.columns]
    df = df.drop_duplicates(subset=dedup_cols, keep="first")
    logger.info("After curation: %d rows", len(df))
    return df


def main():
    df = download_iedb()
    curated = curate_mhci(df)
    curated.to_csv(DATA_DIR / "iedb_mhci_curated.tsv", sep="\t", index=False)

    import re
    alleles = curated["MHC Allele"].apply(
        lambda x: re.sub(r":\d+$", "", x) if isinstance(x, str) else x
    )
    counts = alleles.value_counts()
    counts.to_csv(DATA_DIR / "hla_allele_distribution.csv", header=["n_epitopes"])
    logger.info("Top 20 alleles:\n%s", counts.head(20).to_string())


if __name__ == "__main__":
    main()
