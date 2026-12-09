"""Fast ingest test for the real NetMHCpan _el data (NO MHCflurry load).

Asserts the runner's parse_el() (a) handles the real row format
'PEPTIDE<TAB>0_or_1<TAB>HLA-XXXX', (b) excludes non-HLA species,
(c) groups by specific-allele family (split on ':'), (d) coerces col2 to
binary. Runs in <1 s on a 10-row slice of one real file.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from run_loafo_real import parse_el, _HLA_CLASS1  # noqa: E402


def _tmp_el(tmp_path, rows):
    p = tmp_path / "mini_el"
    p.write_text("\n".join(rows) + "\n")
    return [p]


def test_parse_el_format_and_families(tmp_path):
    rows = [
        "LKFLPSRL\t1\tHLA-C14:02",
        "KESKINQVF\t0\tHLA-B44:02",
        "AAAAAAYAAM\t1\tHLA-A02:01",
        "AAAAAAYAAM\t1\tH-2-Db",          # non-HLA -> excluded
        "ZZZZZZZZZ\t0\tMamu-A*01:01",     # non-HLA -> excluded
        "",                                # blank -> skipped
    ]
    by_fam, meta = parse_el(_tmp_el(tmp_path, rows))
    # HLA-A02, HLA-B44, HLA-C14 families; non-HLA excluded
    assert set(by_fam) == {"HLA-A02", "HLA-B44", "HLA-C14"}
    assert meta["n_total_rows_seen"] == 5
    assert meta["n_nonhla_excluded"] == 2
    assert meta["n_bad_rows"] == 0
    assert len(by_fam["HLA-A02"]) == 1
    # col2 coerced to int 0/1
    pep, allele, fam, obs = by_fam["HLA-C14"][0]
    assert obs in (0, 1)
    assert fam == "HLA-C14"


def test_parse_el_max_rows_cap(tmp_path):
    rows = ["PEP%d\t%s\tHLA-A02:01" % (i, 1 if i % 2 == 0 else 0)
            for i in range(50)]
    by_fam, _ = parse_el(_tmp_el(tmp_path, rows), max_rows_per_family=10)
    assert len(by_fam["HLA-A02"]) == 10


def test_hla_class1_regex_exclusions():
    assert _HLA_CLASS1.match("HLA-A02:01")
    assert _HLA_CLASS1.match("HLA-C14:02")
    assert not _HLA_CLASS1.match("H-2-Db")
    assert not _HLA_CLASS1.match("Mamu-A*01:01")
    assert not _HLA_CLASS1.match("BoLA-3:00201")
    # HLA-D/E (MHC class II / non-I) are not Class-I targets
    assert not _HLA_CLASS1.match("HLA-D01:01")


def test_real_slice_runs_without_mhcflurry(tmp_path):
    """Parse a real 10-line slice of one shipped _el file (fast, no model)."""
    import glob
    el = sorted(glob.glob(str(ROOT / "data" / "NetMHCpan_train" / "c00*_el")))
    if not el:
        import pytest
        pytest.skip("no _el data on disk")
    with open(el[0]) as fh:
        lines = [fh.readline() for _ in range(10)]
    tmp = tmp_path / "slice_el"
    tmp.write_text("".join(lines))
    by_fam, meta = parse_el([tmp])
    # real rows are valid: 0 bad rows; every kept row matched HLA-A/B/C and
    # grouped under a specific-allele family name
    assert meta["n_bad_rows"] == 0
    total = sum(len(r) for r in by_fam.values())
    assert total + meta["n_nonhla_excluded"] == 10
    for fam in by_fam:
        # family name is the allele without its ':' subvariant
        assert fam.count(":") == 0
