"""P12 tests: sequence features + developability risk scores.

All synthetic. The aggregation/stability/solubility priors are a documented
heuristic (placeholder) until fitted to SAbDab/ADI data, so the monotonicity
tests exercise the prior directly via controlled feature-table inputs, and the
sequence_features tests use a fixed synthetic sequence.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd
from developability import (
    sequence_features, aggregate_features, build_dataset,
    DevelopabilityFeatures, AA20,
)


def test_sequence_features_fixed_values():
    # 10-residue synthetic V-region-like string
    seq = "ILVMAFWCYK"  # hydrophobic + charged mix
    f = sequence_features(seq, cdr_h3_length=7)
    assert f["cdr_length"] == 10
    assert f["cdr_h3_length"] == 7
    # C is counted as hydrophobic here (HYDROPHOBIC = "ILVMAFWCY")
    hydro = sum(c in set("ILVMAFWCY") for c in seq)
    assert abs(f["hydrophobic_fraction"] - hydro / 10) < 1e-9
    charged = sum(c in "KRDE" for c in seq)
    assert abs(f["charged_residue_density"] - charged / 10) < 1e-9
    assert f["cys_count"] == 1
    # deamidation sites (NQ)
    assert abs(f["n_deamidation_sites"] -
               sum(c in "NQ" for c in seq) / 10) < 1e-9


def test_sequence_features_empty_string_safe():
    f = sequence_features("")
    assert f["cdr_length"] == 0
    assert f["hydrophobic_fraction"] == 0.0
    assert f["charged_residue_density"] == 0.0


def test_aggregate_features_monotone_in_hydrophobicity():
    # Controlled feature table: only hydrophobic_fraction varies (0 -> 1).
    # The documented prior weights aggregation UP and solubility-risk UP with
    # hydrophobicity, so both should rise with the input.
    rows = []
    for hf in [0.1, 0.5, 0.9]:
        r = {c: 0.0 for c in [
            "cdr_length", "cdr_h3_length", "hydrophobic_fraction",
            "charged_residue_density", "n_disulfide_mismatches",
            "n_deamidation_sites", "cys_count",
            "sah_hydrophobic", "loop_disorder"]}
        r["hydrophobic_fraction"] = hf
        r["cdr_h3_length"] = hf * 12.0
        rows.append(r)
    df = pd.DataFrame(rows)
    scores = aggregate_features(df)
    agg = scores[:, 0]; sol = scores[:, 2]
    assert agg[0] < agg[1] < agg[2], f"aggregation should rise with hydrophobicity: {agg}"
    assert sol[0] < sol[1] < sol[2], f"solubility-risk should rise with hydrophobicity: {sol}"
    print(f"   aggregation: {np.round(agg, 3)}  solubility: {np.round(sol, 3)}")


def test_aggregate_risk_in_unit_interval():
    df = pd.DataFrame([{"cdr_length": 120, "cdr_h3_length": 6,
                        "hydrophobic_fraction": 0.3,
                        "charged_residue_density": 0.1,
                        "n_disulfide_mismatches": 0, "n_deamidation_sites": 0.1,
                        "cys_count": 1, "sah_hydrophobic": 0.0,
                        "loop_disorder": 0.0}] * 3)
    s = aggregate_features(df)
    assert np.all((s >= 0.0) & (s <= 1.0)), s


def test_build_dataset_columns_and_score_range():
    df = pd.DataFrame({"sequence": [
        "ILVMAFWCYK",          # hydrophobic-ish
        "DEKRNQASTP",          # charged / polar
    ]})
    out = build_dataset(df)
    for c in ["aggregation_risk", "stability_risk", "solubility_risk",
              "developability_score"]:
        assert c in out.columns, out.columns
    assert np.all((out["developability_score"] >= 0.0) &
                  (out["developability_score"] <= 1.0))
    # a more polar/charged sequence should be *more* developable
    # (lower mean risk) than the hydrophobic one -> higher developability_score
    assert out.loc[1, "developability_score"] > out.loc[0, "developability_score"], \
        out[["developability_score"]].values
    print(f"   developability_score: {np.round(out['developability_score'].values, 3)}")


def main():
    for t in [test_sequence_features_fixed_values, test_sequence_features_empty_string_safe,
              test_aggregate_features_monotone_in_hydrophobicity,
              test_aggregate_risk_in_unit_interval, test_build_dataset_columns_and_score_range]:
        t(); print(f"PASS: {t.__name__}")
    print("\nALL P12 TESTS PASS")


if __name__ == "__main__":
    main()
