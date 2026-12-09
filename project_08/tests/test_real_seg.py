"""Fast tests for the GDC ASCAT real-data path (no full-file load).

Covers the 7-column ASCAT schema the user-supplied TCGA-BRCA files use
(GDC_Aliquot Chromosome Start End Copy_Number Major Minor):
  * parse_ascate_seg parses data rows, skips the header
  * ascate_to_amplicon_features applies the CN>=4 AND size>=100kb amplicon
    filter, fills CN features, leaves SV features 0, is_ecdna=None
  * sample_cnv_entropy is the sample-level CN distribution entropy
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ecdna_pipeline import (  # noqa: E402
    parse_ascate_seg, ascate_to_amplicon_features, sample_cnv_entropy)
from ecdna_features import AmpliconFeatures  # noqa: E402


def _ascate_text():
    # header + 3 data rows (aliquot col1, chrom, start, end, copy_number)
    return (
        "GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor"
        "\tMinor\n"
        "abc\tchr1\t100\t50000\t2\t1\t1\n"
        "abc\tchr7\t55200000\t55400000\t8\t5\t3\n"
        "abc\tchr8\t128584847\t128594847\t3\t2\t1\n"
    )


def test_parse_ascate_schema():
    df = parse_ascate_seg(_ascate_text())
    assert list(df.columns) == ["chrom", "start", "end", "copy_number"]
    assert len(df) == 3
    row = df.iloc[1]
    assert row["chrom"] == "chr7"
    assert row["copy_number"] == 8
    assert row["start"] == 55200000


def test_amplicon_filter_and_zero_sv_features():
    import pandas as pd
    df = parse_ascate_seg(_ascate_text())
    ONCO = [("7", 55263409, 55359164)]  # EGFR fixed reference
    feats = ascate_to_amplicon_features(
        df, sample_id="abc", oncogenes=ONCO,
        cn_threshold=4, min_size=100_000)
    # only the chr7:8-CN, 200kb segment passes (CN>=4 AND size>=100kb);
    # chr1 CN=2 (diploid) and chr8 CN=3 (below threshold) do not.
    assert len(feats) == 1
    a = feats[0]
    assert isinstance(a, AmpliconFeatures)
    assert a.amplicon_id == "chr7:55200000-55400000"
    assert a.size_bp == 55400000 - 55200000
    # CN features filled, SV features NOT invented
    assert a.mean_log2_ratio == float(np.log2(8))
    assert a.n_bfb_signatures == 0
    assert a.circularity_score == 0.0
    assert a.atac_signal == 0.0
    assert a.h3k9ac_signal == 0.0
    assert a.is_ecdna is None            # no FISH label invented
    assert a.is_fish_validated is False
    assert a.max_oncogene_rna_dna_ratio == 8.0  # overlapping EGFR


def test_sample_cnv_entropy():
    import pandas as pd
    df = parse_ascate_seg(_ascate_text())
    ent = sample_cnv_entropy(df)
    # 3 distinct CN states {2,3,8} weighted by length -> between 0 and log2(3)
    assert 0.0 < ent <= np.log2(3)
    # single-state genome -> entropy 0
    one = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [1000],
                        "copy_number": [2]})
    assert sample_cnv_entropy(one) == 0.0


def test_real_slice_no_misparse():
    """One real 10-line slice parses as ASCAT, not the 4-col .seg schema."""
    import glob
    segs = sorted(glob.glob(str(ROOT / "data" / "seg_files" / "*.seg.txt")))
    if not segs:
        import pytest
        pytest.skip("no real seg files on disk")
    with open(segs[0]) as fh:
        lines = [fh.readline() for _ in range(10)]
    import pandas as pd
    # header is present in the real file; parser must not count it
    df = parse_ascate_seg("".join(lines))
    if len(df) == 0:
        # slice was header-only on this file; fall back to full-file head
        with open(segs[0]) as fh:
            lines = [fh.readline() for _ in range(20)]
        df = parse_ascate_seg("".join(lines))
    assert len(df) > 0
    assert "copy_number" in df.columns
    # ASCAT copy numbers are small integers, not log2 ratios
    assert df["copy_number"].max() <= 50
    assert df["copy_number"].min() >= 0
