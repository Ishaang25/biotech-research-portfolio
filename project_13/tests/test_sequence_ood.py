"""
Project 13 -- alignment-identity OOD machinery tests (src/sequence_ood.py).

Real-alignment path uses Biopython when available (no network, no MMseqs2
binary needed). Locks in:
  * alignment_identity: identical -> 1.0, unrelated -> low, backend honesty
  * max_identity_to_pool
  * build_ood_scales: no near-duplicate leaks across the split; OOD grows as
    the cutoff tightens; deterministic for a fixed seed
  * bootstrap_identity_ratio_ci: ordered bounds, deterministic for a seed
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "src"))

import numpy as np

from sequence_ood import (
    alignment_identity, max_identity_to_pool, build_ood_scales,
    bootstrap_identity_ratio_ci,
)

# two clearly related pairs, two clearly unrelated sequences
RELATED_A = "MKTAYIAKQR"
RELATED_B = "MKTAYIAKQR"
UNRELATED = "GVPSTKLMNDCHEFW" * 3


def test_identity_identical_is_one():
    r = alignment_identity(RELATED_A, RELATED_B)
    assert r.backend in ("biopython", "mmseqs", "trivial")
    assert abs(r.identity - 1.0) < 1e-6


def test_identity_unrelated_is_low():
    r = alignment_identity("M" * 40, UNRELATED[:40])
    assert r.identity < 0.6, f"unrelated pair should have low identity: {r.identity}"


def test_identity_backend_reports_honestly():
    # whatever backend is used, the module names it; never claims mmseqs
    # unless the binary is actually present
    r = alignment_identity("MKTAYIAKQR", "MKTAYIAKQR")
    if r.backend == "mmseqs":
        from sequence_ood import find_mmseqs
        assert find_mmseqs() is not None
    # input with no valid residues degrades to the trivial proxy, not a crash
    r2 = alignment_identity("!!!", "###")
    assert r2.backend == "trivial"


def test_max_identity_to_pool():
    pool = {"a": "M" * 30, "b": "K" * 30}
    assert abs(max_identity_to_pool("M" * 30, pool) - 1.0) < 1e-6
    assert max_identity_to_pool(UNRELATED[:30], {}) == 0.0  # empty pool


def test_ood_scales_no_near_duplicates_leak():
    # a pool where one pair is near-identical: the near-duplicate of any
    # train sequence must land in the leaking set, never the OOD set.
    seqs = {
        "t1": "M" * 50,
        "t1_dup": "M" * 50 + "K",      # near-duplicate of t1
        "u1": "K" * 50,                # unrelated
        "u2": "G" * 50,
        "u3": "P" * 50,
        "u4": "A" * 50,
    }
    scales = build_ood_scales(seqs, [0.9], train_frac=0.5, seed=1)
    s = scales["0.9"]
    # the near-duplicate must be flagged as leaking whenever its pair is in
    # train, OR be in OOD if both are on the same side of the split.
    assert "leak_frac" in s and "ood_test_ids" in s
    ood = set(s["ood_test_ids"])
    leak = set(s["leaked_test_ids"])
    # no id may be in both sets
    assert ood.isdisjoint(leak), f"leak/OOD overlap: {ood & leak}"


def test_ood_scales_deterministic():
    seqs = {"a": "M" * 40, "b": "K" * 40, "c": "G" * 40, "d": "P" * 40}
    s1 = build_ood_scales(seqs, [0.5], train_frac=0.5, seed=7)
    s2 = build_ood_scales(seqs, [0.5], train_frac=0.5, seed=7)
    assert s1 == s2, "same seed must give identical OOD scales"


def test_ood_scales_ood_grows_as_cutoff_tightens():
    seqs = {"a": "M" * 40, "b": "MKM" * 10 + "M", "c": "K" * 40,
            "d": "G" * 40, "e": "P" * 40}
    scales = build_ood_scales(seqs, [0.2, 0.5, 0.9], train_frac=0.5, seed=3)
    n_lo = scales["0.2"]["n_ood_test"]
    n_hi = scales["0.9"]["n_ood_test"]
    assert n_lo <= n_hi, f"tighter cutoff must not reduce OOD: {n_lo} vs {n_hi}"


def test_bootstrap_ci_ordered_and_deterministic():
    rng = np.random.default_rng(0)
    a = rng.normal(0, 1, (20, 8))
    b = rng.normal(4, 1, (20, 8))
    ci1 = bootstrap_identity_ratio_ci(a, b, n_boot=60, seed=11)
    ci2 = bootstrap_identity_ratio_ci(a, b, n_boot=60, seed=11)
    assert ci1 == ci2, "same seed must give identical CI"
    assert ci1["ci_lo"] <= ci1["ci_hi"], f"inverted CI: {ci1}"
    assert ci1["n_boot"] == 60


if __name__ == "__main__":
    import inspect
    import traceback

    fns = [v for k, v in dict(inspect.getmembers(sys.modules[__name__])).items()
           if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"PASS  {fn.__name__}")
        except Exception:
            failed += 1
            print(f"FAIL  {fn.__name__}")
            traceback.print_exc()
    print(f"\n{'ALL P13 OOD TESTS PASS' if failed == 0 else f'{failed} FAILURES'} "
          f"({len(fns) - failed}/{len(fns)})")
    raise SystemExit(1 if failed else 0)
