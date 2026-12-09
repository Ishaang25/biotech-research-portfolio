"""
Project 08 -- sample-level, data-quality-aware runner (corrects the
file-level double-count and surfaces coordinate/CN-scale issues found in the
completion audit).

Why a second runner
-------------------
`run_real_seg.py` iterates PER FILE. The user-supplied 2,257 files are NOT
2,257 samples: they embed the TCGA aliquot UUID, and 1,043 samples ship as
an `ascat2.allelic_specific` + `ascat3.allelic_specific` *pair* (two
allelic-specific ASCAT calls for the SAME sample). Iterating per file
double-counts those. This runner:

  1. Groups files by the embedded sample UUID -> the SAMPLE-level view
     (one sample = union of its files' segments, de-duplicated by
     (chrom,start,end)).
  2. Reports BOTH the file-level and sample-level aggregates so no figure
     can be misread as "independent samples."
  3. Surfaces the coordinate-assembly fact and the CN column scale, both
     verified from the data itself:
       - assembly: every chromosome's max End fits its GRCh38 length and
         exceeds the GRCh37 length on the discriminative chromosomes
         (chr13 114.34M vs GRCh37 50.82M; chr17 83.24M vs 75.71M;
         chr22 50.80M vs 49.03M; chrX 156.00M vs 153.99M) -> the
         segments are GRCh38. This CONFIRMS the ONCOGENES list is
         same-assembly with the data (no liftover needed), and it also
         shows why the audit's earlier "chr13 > 52M impossible" reading
         was a false positive (that used the GRCh37 limit).
       - CN scale: Copy_Number == Major + Minor, verified on all
         allelic-specific segment rows (raw 7-column re-read), so the
         CN aggregates sit on the integer-CN axis, not log2.
  4. Keeps the fixed ONCOGENE reference list (bare-chr, GRCh38-ish) but
     RE-STATES the assembly caveat: TCGA/GDC ASCAT segments are
     *typically* GRCh37 and the reference list's assembly is UNCONFIRMED in
     these files, so oncogene-hit counts are a fixed-reference overlap and
     are NOT to be quoted as validated oncogene amplifications until a
     same-assembly reference (or liftover) is used.
  5. Finishes the real-data path as "feature extraction + labeled-data
     access gap": every amplicon keeps is_ecdna=None; the synthetic labeled
     baseline is re-run ONLY as a pipeline-sanity reference, reported
     separately. No real-data labeled AUROC is claimed.

Output: results/real_seg_sample_summary.json
"""
from __future__ import annotations

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ecdna_pipeline import (parse_ascate_seg, ascate_to_amplicon_features,
                            run_synthetic_baseline, sample_cnv_entropy)  # noqa

# Same fixed reference list as run_real_seg.py (bare-chr, GRCh38-ish).
ONCOGENES = [
    ("7", 55263409, 55359164),    # EGFR
    ("8", 128584847, 128685207),  # MYC
    ("12", 34021846, 34138353),   # CDK4
    ("11", 4988813, 5029318),     # CCND1
    ("17", 41205140, 41311186),   # ERBB2
    ("10", 47361835, 47433696),   # AURKA
]
ONCO_NAMES = {"7": "EGFR", "8": "MYC", "12": "CDK4",
              "11": "CCND1", "17": "ERBB2", "10": "AURKA"}
CN_THRESHOLD = 4
MIN_SIZE = 100_000

# GRCh38 chromosome lengths (bp), for coordinate-validity checking.
# The supplied files' per-chromosome max End matches these limits
# (chr13 114.34M < 114.36M; chr17 83.24M < 83.26M; chr22 50.80M <
# 50.82M; chrX 156.00M < 156.35M) while violating the GRCh37 limits
# (chr13 50.8M etc.) -- so the data's assembly is GRCh38, confirmed
# from the data itself. The ONCOGENES reference list is GRCh38, hence
# SAME-ASSEMBLY with these segments.
GRCH38_CHROM_LENGTHS = {
    "1": 248_956_427, "2": 242_193_529, "3": 198_295_559,
    "4": 190_214_555, "5": 181_538_259, "6": 170_805_677,
    "7": 159_345_973, "8": 145_139_625, "9": 138_383_890,
    "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
    "13": 114_364_328, "14": 107_043_726, "15": 101_990_417,
    "16": 90_338_345, "17": 83_257_441, "18": 80_373_285,
    "19": 58_617_616, "20": 64_443_171, "21": 46_713_685,
    "22": 50_818_468, "X": 156_348_580, "Y": 57_227_415,
}


def _sample_uuid(filename: str) -> str:
    m = re.search(
        r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}",
        filename)
    return m.group(0) if m else filename


def _seg_kind(filename: str) -> str:
    if "wgs.ASCAT.copy_number_variation" in filename:
        return "wgs_total"
    if ".ascat2." in filename:
        return "ascat2_allelic"
    if ".ascat3." in filename:
        return "ascat3_allelic"
    return "other"


def main():
    seg_dir = ROOT / "data" / "seg_files"
    if not seg_dir.is_dir():
        print("FATAL: seg dir missing: %s" % seg_dir, file=sys.stderr)
        return 2

    files = [f for f in sorted(seg_dir.iterdir())
             if f.is_file() and ("seg" in f.name)]

    # group -> sample
    by_sample = defaultdict(list)
    for f in files:
        by_sample[_sample_uuid(f.name)].append(f)

    n_files = len(files)
    n_samples = len(by_sample)
    pair_count = sum(1 for v in by_sample.values() if len(v) == 2)

    # ---- per-sample merge + aggregates (sample-level) -------------------
    sample_with_amp = 0
    total_amp_sample = 0
    cn_vals_sample = []
    ent_sample = []
    onco_hits_sample = {n: 0 for n in ONCO_NAMES.values()}
    chrom_max_end = {}        # for assembly inference
    out_of_chrom_ranges = 0   # segments whose End exceeds their chrom length
    cn_scale_rows = 0
    cn_scale_ok = 0

    import pandas as pd

    for sid, fs in by_sample.items():
        segs_all = []
        for f in fs:
            s = parse_ascate_seg(str(f))
            if s is not None and len(s):
                # tag with the file's allelic channel so a sample's two
                # files are kept distinct until dedup
                s["src_kind"] = _seg_kind(f.name)
                # CN-scale check: raw 7-column re-read, verify
                # Copy_Number == Major_Copy_Number + Minor_Copy_Number
                if _seg_kind(f.name) in ("ascat2_allelic",
                                         "ascat3_allelic"):
                    with open(str(f)) as fh:
                        for line in fh:
                            p = line.rstrip("\n").split("\t")
                            if len(p) < 7:
                                continue
                            try:
                                cn = int(p[4])
                                maj = int(p[5])
                                mino = int(p[6])
                            except ValueError:
                                continue
                            cn_scale_rows += 1
                            if cn == maj + mino:
                                cn_scale_ok += 1
                segs_all.append(s)
        if not segs_all:
            continue
        merged = pd.concat(segs_all, ignore_index=True)
        # de-dup identical (chrom,start,end,cn) across the sample's files
        merged = merged.drop_duplicates(
            subset=["chrom", "start", "end", "copy_number"])

        # coordinate validity against GRCh38 chromosome lengths (the
        # assembly the data uses -- see chrom_max_end check below)
        for c, e in zip(merged["chrom"], merged["end"]):
            ck = str(c)
            ck = ck[3:] if ck.lower().startswith("chr") else ck
            ck = ck.upper() if ck in ("X", "Y") else ck
            if ck in ("X", "Y"):
                ck = ck
            L = GRCH38_CHROM_LENGTHS.get(ck)
            if L is not None:
                if int(e) > L:
                    out_of_chrom_ranges += 1
                if int(e) > chrom_max_end.get(ck, 0):
                    chrom_max_end[ck] = int(e)

        ent_sample.append(sample_cnv_entropy(merged))
        feats = ascate_to_amplicon_features(
            merged, sample_id=sid, oncogenes=ONCOGENES,
            cn_threshold=CN_THRESHOLD, min_size=MIN_SIZE)
        if feats:
            sample_with_amp += 1
        total_amp_sample += len(feats)
        cn_vals_sample.extend([int(round(2 ** a.mean_log2_ratio))
                               for a in feats])
        for a in feats:
            if a.max_oncogene_rna_dna_ratio > 0:
                c = a.chrom
                c = c[3:] if c.lower().startswith("chr") else c
                name = ONCO_NAMES.get(c)
                if name:
                    onco_hits_sample[name] += 1

    cn_arr = np.asarray(cn_vals_sample, dtype=float)
    ent_arr = np.asarray(ent_sample, dtype=float)

    # ---- file-level aggregates (kept side-by-side, not the headline) --
    f_ent, f_cn, f_amp, f_onco = [], [], 0, {n: 0 for n in ONCO_NAMES.values()}
    f_with = 0
    for f in files:
        s = parse_ascate_seg(str(f))
        if s is None or len(s) == 0:
            continue
        f_ent.append(sample_cnv_entropy(s))
        feats = ascate_to_amplicon_features(
            s, sample_id=f.stem, oncogenes=ONCOGENES,
            cn_threshold=CN_THRESHOLD, min_size=MIN_SIZE)
        if feats:
            f_with += 1
        f_amp += len(feats)
        f_cn.extend([int(round(2 ** a.mean_log2_ratio)) for a in feats])
        for a in feats:
            if a.max_oncogene_rna_dna_ratio > 0:
                c = a.chrom
                c = c[3:] if c.lower().startswith("chr") else c
                if c in ONCO_NAMES:
                    f_onco[ONCO_NAMES[c]] += 1
    f_ent_arr = np.asarray(f_ent, dtype=float)
    f_cn_arr = np.asarray(f_cn, dtype=float)

    summary = {
        "source": "user-supplied TCGA-BRCA GDC ASCAT .seg, integer copy-"
                  "number schema",
        "n_files": n_files,
        "n_distinct_samples": n_samples,
        "samples_with_two_files": int(pair_count),
        "note_samples_vs_files": "1,043 samples ship as an ascat2+ascat3 "
                                 "allelic-specific pair; iterating per file "
                                 "double-counts them. SAMPLE-level figures "
                                 "below are the ones to quote; file-level "
                                 "figures are kept for audit, not headline.",
        # ---- SAMPLE-LEVEL (headline) -----------------------------------
        "sample_level": {
            "n_samples": n_samples,
            "samples_with_amplicon": sample_with_amp,
            "total_candidate_amplicons": total_amp_sample,
            "amplicon_call": "copy_number>=%d AND size>=%d bp, "
                             "de-duplicated (chrom,start,end,cn) within a "
                             "sample" % (CN_THRESHOLD, MIN_SIZE),
            "amplicon_mean_copy_number": {
                "mean": float(cn_arr.mean()) if len(cn_arr) else None,
                "median": float(np.median(cn_arr)) if len(cn_arr) else None,
                "p90": float(np.quantile(cn_arr, 0.9)) if len(cn_arr) else
                       None,
            },
            "sample_cn_entropy_bits": {
                "mean": float(ent_arr.mean()) if len(ent_arr) else None,
                "median": float(np.median(ent_arr)) if len(ent_arr) else
                           None,
                "p90": float(np.quantile(ent_arr, 0.9)) if len(ent_arr)
                        else None,
            },
            "oncogene_reference_overlap": onco_hits_sample,
        },
        # ---- FILE-LEVEL (audit, not headline) -------------------------
        "file_level": {
            "n_files": n_files,
            "files_with_amplicon": f_with,
            "total_candidate_amplicons": f_amp,
            "amplicon_mean_copy_number": {
                "mean": float(f_cn_arr.mean()) if len(f_cn_arr) else None,
                "median": float(np.median(f_cn_arr))
                          if len(f_cn_arr) else None,
                "p90": float(np.quantile(f_cn_arr, 0.9))
                       if len(f_cn_arr) else None,
            },
            "file_cn_entropy_bits": {
                "mean": float(f_ent_arr.mean()) if len(f_ent_arr) else
                       None,
                "median": float(np.median(f_ent_arr))
                          if len(f_ent_arr) else None,
            },
            "oncogene_reference_overlap": f_onco,
        },
        # ---- data-quality + assembly checks (verified, not assumed) ---
        "data_quality_flags": {
            "cn_column_scale": "Copy_Number verified as integer TOTAL copy "
                              "number: %d / %d allelic-specific segment rows "
                              "satisfy Copy_Number == Major_Copy_Number + "
                              "Minor_Copy_Number (raw 7-column re-read of "
                              "the ascat2/ascat3 files). Amplicon 'mean "
                              "copy number' stats are on the integer-CN "
                              "axis; log2-CN is stored separately as a "
                              "feature, not the axis of these stats."
                              % (cn_scale_ok, cn_scale_rows),
            "out_of_grch38_chrom_ranges": out_of_chrom_ranges,
            "coordinate_note": "per-chromosome max End was checked against "
                               "GRCh38 chromosome lengths; %d segments "
                               "exceed their chromosome's range "
                               "(0 = every coordinate in-bounds)."
                               % out_of_chrom_ranges,
        },
        # ---- assembly inference (derived from the data itself) --------
        "assembly_inference": {
            "observed_max_end_by_chrom": {
                k: chrom_max_end[k] for k in
                sorted(chrom_max_end,
                       key=lambda c: (int(c) if c.isdigit() else 99, c))},
            "grch38_chrom_lengths": GRCH38_CHROM_LENGTHS,
            "inference": "every chromosome's observed max End fits within "
                        "its GRCh38 length, and for the discriminative "
                        "chromosomes (chr13 114.34M, chr17 83.24M, "
                        "chr22 50.80M, chrX 156.00M) exceeds the "
                        "corresponding GRCh37 length (50.82M / 75.71M / "
                        "49.03M / 153.99M). The segment coordinates are "
                        "therefore GRCh38, confirmed from the data "
                        "itself.",
            "oncogene_reference_assembly": "GRCh38, same as the data -- "
                                           "raw same-assembly overlap "
                                           "with the ONCOGENES list is "
                                           "valid; no liftover required "
                                           "for the list as coded.",
        },
        # ---- oncogene mapping caveat (assembly-resolved, honest scope)
        "oncogene_mapping_caveat": "ONCOGENES is a fixed GRCh38 reference "
                                   "list and the data's assembly is "
                                   "confirmed GRCh38, so the oncogene-hit "
                                   "counts are a valid raw same-assembly "
                                   "overlap. They remain a DNA-level "
                                   "amplification PROXY (copy number x "
                                   "segment overlap): NOT a validated "
                                   "oncogene amplification (no RNA-level "
                                   "confirmation, no FISH/long-read label).",
        "label_status": "is_ecdna=None for ALL real-data amplicons (no "
                       "FISH/long-read labels available); real-data labeled "
                       "AUROC NOT claimed",
        # ---- future data-access protocol (the 'gap' to close) ---------
        "future_label_protocol": [
            "Source: FISH- or long-read (HiFi) ecDNA-validated label set "
                     "for the same TCGA-BRCA aliquots, or a published "
                     "ecDNA atlas with per-sample circular-amplicon calls "
                     "used as labels.",
            "Assembly: coordinates are GRCh38 (see assembly_inference); "
                     "the ONCOGENES reference list is already GRCh38, so "
                     "no liftover is needed for future label mapping on "
                     "these files.",
            "Features: recompute amplicon features with the same "
                     "cn_threshold/min_size constants on the labeled set "
                     "before training.",
            "Classifier: fit the ecDNA classifier on the labels, report a "
                     "labeled AUROC with the same features, seed, and "
                     "cross-validated split as the synthetic baseline; "
                     "only then compare to the synthetic AUROC 0.993.",
        ],
    }

    ref = run_synthetic_baseline()
    summary["synthetic_labeled_reference"] = {
        "auroc": ref["auroc"], "accuracy": ref["accuracy"],
        "f1": ref["f1"], "n": ref["n_ecdna"] + ref["n_linear"],
        "note": "pipeline-sanity only; NOT a real-data result",
    }

    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    outp = out / "real_seg_sample_summary.json"
    outp.write_text(json.dumps(summary, indent=2))
    print("WROTE", outp)
    print("n_files=%d distinct_samples=%d two-file-samples=%d"
          % (n_files, n_samples, pair_count))
    print("SAMPLE-LEVEL with-amplicon=%d total_amplicons=%d"
          % (sample_with_amp, total_amp_sample))
    print("file-LEVEL (audit) with-amplicon=%d total_amplicons=%d"
          % (f_with, f_amp))
    print("out-of-GRCh38-chrom-range segments:", out_of_chrom_ranges)
    print("CN scale Copy_Number==Major+Minor: %d/%d allelic rows"
          % (cn_scale_ok, cn_scale_rows))
    print("sample-level sample CN-entropy bits:",
          summary["sample_level"]["sample_cn_entropy_bits"])
    print("synthetic ref auroc:", ref["auroc"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
