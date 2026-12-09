"""Fast tests for the population-bias real-data path (no model load)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from run_population_bias import family_from_allele, load_family_frequencies, \
    FREQ_DIR, SUMMARY, OUT  # noqa: E402


def test_family_from_allele_format_map():
    assert family_from_allele("HLA-A*02:01") == "HLA-A02"
    assert family_from_allele("HLA-C*14:02") == "HLA-C14"
    assert family_from_allele("HLA-B*44:02") == "HLA-B44"
    # non-matching (non-HLA species / class II / other) -> None
    assert family_from_allele("H-2-Kb") is None
    assert family_from_allele("BoLA-3:00201") is None
    assert family_from_allele("HLA-D*01:01") is None  # class II


def test_load_family_frequencies_shape():
    if not FREQ_DIR.exists():
        import pytest
        pytest.skip("HLA frequency CSVs not on disk")
    ff = load_family_frequencies()
    assert ff, "no families parsed"
    fam = ff["HLA-A02"]
    for p in ("AFR", "EAS", "EUR", "SAS", "AMR", "mean"):
        assert p in fam
        assert 0.0 <= fam[p] <= 1.0
    # HLA-A02:01 is the most common HLA-A allele -> mean > 0
    assert fam["mean"] > 0.0


def test_summary_families_map_to_freq_table():
    if not SUMMARY.exists() or not FREQ_DIR.exists():
        import pytest
        pytest.skip("loafo_real summary / freq data not on disk")
    d = json.loads(SUMMARY.read_text())
    fams = {r["family"] for r in d["per_family"] if r.get("auroc")}
    ff = load_family_frequencies()
    # LOAFO family keys are already in AF-database family-key form
    # (HLA-A02 etc.), so it is a direct dict membership.
    direct = {f for f in fams if f in ff}
    assert len(direct) >= 0.9 * len(fams), (
        "most benchmarked families must map to AF-database families")


def test_output_artifacts_exist():
    if not OUT.exists():
        import pytest
        pytest.skip("no real-data run yet on this machine")
    pb = OUT / "population_bias.json"
    if pb.exists():
        d = json.loads(pb.read_text())
        assert "spearman_freq_mean_vs_auroc" in d
        assert d["n_families_with_freq_and_auroc"] >= 3
    else:
        import pytest
        pytest.skip("population_bias.json not generated yet")
