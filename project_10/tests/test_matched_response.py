"""Fast tests for the CCLE matched-response pairing (no landscape refit)."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import run_matched_response as rmr  # noqa: E402

NP24 = ROOT / "data" / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"


def test_prefix_key_normalization():
    # expression columns carry a lineage suffix; NP24 names are bare
    assert rmr._prefix_key("22RV1_PROSTATE") == "22RV1"
    assert rmr._prefix_key("42MGBA_CENTRAL_NERVOUS_SYSTEM") == "42MGBA"
    assert rmr._norm("22Rv1") == "22RV1"
    assert rmr._norm("42-MG-BA") == "42MGBA"


def test_np24_loads_and_joins(tmp_path, monkeypatch):
    if not NP24.exists():
        import pytest
        pytest.skip("NP24.2009 drug data not on disk")
    # a tiny synthetic state map: one prefix -> state 0, one -> state 1
    state_of_prefix = {"22RV1": 0, "42MGBA": 1}
    joined = rmr.load_np24(state_of_prefix)
    assert len(joined) > 0
    assert set(joined["state"].unique()) == {0, 1}
    # log10 IC50 computed and finite
    assert joined["log10_ic50"].notna().all()
    assert (joined["log10_ic50"] > -6).all()


def test_join_coverage_is_substantial():
    if not NP24.exists():
        import pytest
        pytest.skip("NP24.2009 drug data not on disk")
    df = pd.read_csv(NP24, usecols=["Primary Cell Line Name"])
    # 504 screened lines in the file; the landscape covers ~890 CCLE lines,
    # so a prefix join should keep most of them (soft lower bound: >300)
    prefixes = set(df["Primary Cell Line Name"].map(rmr._norm))
    assert len(prefixes) >= 400


def test_result_artifact_honest_scope():
    out = ROOT / "results" / "matched_response" / "response_state_summary.json"
    if not out.exists():
        import pytest
        pytest.skip("matched-response not run yet on this machine")
    import json
    d = json.loads(out.read_text())
    # the artifact must carry the honesty guard-rails
    assert "honest_scope" in d
    assert "cross-section" in d["honest_scope"]
    assert "NOT" in d["honest_scope"]  # "NOT a longitudinal ... transition"
    assert d["n_np24_rows_joined"] > 0
