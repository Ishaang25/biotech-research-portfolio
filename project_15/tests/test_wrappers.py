"""
Project 15 — predictor-wrapper tests (open item 1).

Three groups:
  (a) MHCflurry wrapper path: real predictions if the package + pre-trained
      weights are available in this environment; otherwise the documented
      failure (MHCflurryUnavailable) is asserted. Status is recorded to
      results/wrapper_probe_status.json on every run.
  (b) NetMHCpan reachability-gated test: skips (with reason) when the cbs
      .dtu.dk service is unreachable, so the suite stays green without
      claiming a prediction that was not made.
  (c) Interface conformance: every registered predictor exposes the
      benchmark-required methods (fit / predict_proba / clone duck-type).
"""
import os
import sys
import json
import datetime

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

import numpy as np
import pytest

from predictor_wrappers import (
    MHCflurryPredictor, NetMHCpanPredictor, PREDICTORS,
    MHCflurryUnavailable, NetMHCpanUnavailable,
)

HERE = os.path.dirname(os.path.dirname(__file__))
STATUS_PATH = os.path.join(HERE, "results", "wrapper_probe_status.json")

# Genuine HLA-A*02:01 ligand peptides (real amino-acid sequences, used so a
# MHCflurry run would be on real data; the synthetic benchmark table uses the
# LinPredictor stand-in instead).
REAL_PEPS = ["ILKEVHATL", "SIPYGLFNT", "GILGFVTHL"]


def _record(status):
    os.makedirs(os.path.dirname(STATUS_PATH), exist_ok=True)
    prev = {}
    if os.path.exists(STATUS_PATH):
        try:
            prev = json.load(open(STATUS_PATH))
        except Exception:
            prev = {}
    prev["MHCflurry"] = status
    prev["updated"] = str(datetime.date.today())
    with open(STATUS_PATH, "w") as f:
        json.dump(prev, f, indent=2)


# ---------------------------------------------------------------------------
# (a) MHCflurry wrapper: real prediction, or the documented failure
# ---------------------------------------------------------------------------

def test_mhcflurry_wrapper():
    status = {"available": False, "reason": None, "version": None}
    m = MHCflurryPredictor(load_now=False)
    try:
        m._ensure_loaded()
        prob = m.predict_proba(peptides=REAL_PEPS,
                               alleles=["HLA-A*02:01"] * len(REAL_PEPS))
        ic50 = m.predict_affinities(REAL_PEPS, allele="HLA-A*02:01")
        prob = np.asarray(prob, dtype=float)
        ic50 = np.asarray(ic50, dtype=float)
        assert len(prob) == len(REAL_PEPS)
        assert np.isfinite(ic50).all(), "IC50 predictions must be finite"
        assert ((prob >= 0) & (prob <= 1)).all(), "P(binder) in [0, 1]"
        # sanity: the strong binder GILGFVTHL must outrank the others
        assert prob[2] > prob[1], "P(binder) must be monotone in binding"
        status.update(available=True,
                      version=m.loaded_version,
                      ic50_nm=[round(float(v), 1) for v in ic50])
    except MHCflurryUnavailable as e:
        # documented failure path: assert the error type carries the honest
        # reason, NOT a working prediction.
        assert ("MHCflurry" in str(e)) or ("weights" in str(e).lower())
        status.update(available=False, reason=str(e)[:400])
    _record(status)
    return status


# ---------------------------------------------------------------------------
# (b) NetMHCpan: reachability-gated, skip (not fail) when blocked
# ---------------------------------------------------------------------------

def test_netmhcpan_reachability_gated():
    n = NetMHCpanPredictor(timeout=15)
    reachable = n.is_reachable()
    if not reachable:
        pytest.skip(
            "NetMHCpan service (cbs.dtu.dk) unreachable in this environment "
            "(2026-07-16): %s. No prediction was executed."
            % (n._last_status,))
    # Only reached when the service genuinely responded 2xx/3xx:
    prob = n.predict_proba(REAL_PEPS, alleles=["HLA-A*02:01"] * len(REAL_PEPS))
    assert len(np.asarray(prob)) == len(REAL_PEPS)


def test_netmhcpan_blocked_raises_not_claims():
    """If unreachable, predict_proba must raise, not fabricate a value."""
    n = NetMHCpanPredictor(timeout=15)
    if n.is_reachable():
        pytest.skip("NetMHCpan reachable: blocked-path test not applicable.")
    with pytest.raises(NetMHCpanUnavailable):
        n.predict_proba(REAL_PEPS, alleles=["HLA-A*02:01"] * len(REAL_PEPS))


# ---------------------------------------------------------------------------
# (c) Interface conformance for every registered predictor
# ---------------------------------------------------------------------------

REQUIRED_METHODS = ("fit", "predict_proba", "clone")


def test_registry_predictors_expose_benchmark_interface():
    assert set(PREDICTORS) == {"MHCflurry", "NetMHCpan"}
    for name, cls in PREDICTORS.items():
        # construct without network: MHCflurry without load, NetMHCpan plain
        if name == "MHCflurry":
            obj = cls(load_now=False)
        else:
            obj = cls()
        for meth in REQUIRED_METHODS:
            assert hasattr(obj, meth), "%s missing .%s()" % (name, meth)
        # clone() must return an object exposing the same interface
        cp = obj.clone()
        for meth in REQUIRED_METHODS:
            assert hasattr(cp, meth), "clone() of %s missing .%s()" % (name, meth)


def test_mhcflurry_clone_shares_loaded_weights():
    m = MHCflurryPredictor(load_now=False)
    try:
        m._ensure_loaded()
    except MHCflurryUnavailable:
        pytest.skip("MHCflurry weights unavailable in this environment.")
    c = m.clone()
    assert c._predictor is m._predictor, "clone should reuse the loaded model"


def main():
    s = test_mhcflurry_wrapper()
    print("MHCflurry status:", s)
    print("STATUS written to", STATUS_PATH)


if __name__ == "__main__":
    main()
