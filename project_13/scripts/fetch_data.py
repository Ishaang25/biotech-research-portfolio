#!/usr/bin/env python3
"""Data loading script for Project 13. Downloads pilot datasets from UniProt."""

import logging
import requests
from pathlib import Path

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(exist_ok=True)

FAMILIES = {
    "kinases": ("keyword:Kinase+AND+reviewed:true+AND+organism_id:9606", "kinases.fasta"),
    "gpcr": ("keyword:G-protein+coupled+receptor+AND+reviewed:true+AND+organism_id:9606", "gpcr.fasta"),
    "transcription_factors": ("keyword:Transcription+AND+reviewed:true+AND+organism_id:9606", "transcription_factors.fasta"),
    "antibodies": ("keyword:Antibody+AND+reviewed:true+AND+organism_id:9606", "antibodies.fasta"),
    "enzymes": ("keyword:Oxidoreductase+AND+reviewed:true+AND+organism_id:9606", "oxidoreductases.fasta"),
}

def fetch_family(family_name, query, filename, max_seqs=50):
    url = f"https://rest.uniprot.org/uniprotkb/search?query={query}&format=fasta&size={max_seqs}"
    logger.info("Fetching %s...", family_name)
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    path = DATA_DIR / filename
    path.write_text(r.text, encoding="utf-8")
    seqs = r.text.count(">")
    logger.info("Saved %d sequences to %s", seqs, path)
    return path

def main():
    for name, (query, filename) in FAMILIES.items():
        try:
            fetch_family(name, query, filename)
        except Exception as e:
            logger.error("Failed %s: %s", name, e)

if __name__ == "__main__":
    main()
