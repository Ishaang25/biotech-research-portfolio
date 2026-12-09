"""
Project 08 -- real-data runner: parse the user-supplied TCGA-BRCA GDC ASCAT
copy-number `.seg` files (7-column schema: GDC_Aliquot Chromosome Start End
Copy_Number Major_Minor) and extract candidate high-level focal amplicons.

Integrity invariant (kept, not relaxed): no FISH-validated ecDNA labels are
available, so every real-data amplicon keeps is_ecdna=None. We do NOT claim a
real-data labeled AUROC. The labeled synthetic baseline (AUROC ~0.993) is
re-run only as a labeled reference so the pipeline's labeled path stays live.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ecdna_pipeline import parse_ascate_seg, ascate_to_amplicon_features, \
    run_synthetic_baseline, sample_cnv_entropy  # noqa: E402

# Fixed reference oncogene coordinate list (human, GRCh38-ish). Labeled as a
# fixed reference, NOT discovered from the data.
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

CN_THRESHOLD = 4   # high-level amplification call (>=2 extra copies over diploid)
MIN_SIZE = 100_000  # 100 kb focal-segment floor


def _iter_seg_files(seg_dir: Path):
    seen = set()
    for f in sorted(seg_dir.iterdir()):
        if f.is_file() and ("seg" in f.name):
            if f.name in seen:
                continue
            seen.add(f.name)
            yield f


def main():
    seg_dir = ROOT / "data" / "seg_files"
    if not seg_dir.is_dir():
        print("FATAL: seg dir missing: %s" % seg_dir, file=sys.stderr)
        return 2

    n_files = 0
    unparseable = 0
    files_with_amplicon = 0
    per_file_mean_cn = []
    per_file_sample_entropy = []
    top = []
    total_amplicons = 0
    cn_values_all = []
    onco_hits = {n: 0 for n in ONCO_NAMES.values()}

    for f in _iter_seg_files(seg_dir):
        n_files += 1
        segs = parse_ascate_seg(str(f))
        if segs is None or len(segs) == 0:
            unparseable += 1
            continue
        sample_id = f.stem
        ent = sample_cnv_entropy(segs)
        per_file_sample_entropy.append(ent)
        per_file_mean_cn.append(float(segs["copy_number"].mean()))
        feats = ascate_to_amplicon_features(
            segs, sample_id=sample_id, oncogenes=ONCOGENES,
            cn_threshold=CN_THRESHOLD, min_size=MIN_SIZE)
        if feats:
            files_with_amplicon += 1
        total_amplicons += len(feats)
        cn_values_all.extend([int(round(2 ** a.mean_log2_ratio))
                              for a in feats])
        for a in feats:
            top.append({
                "region": a.amplicon_id, "sample": sample_id,
                "log2_cn": a.mean_log2_ratio, "size_bp": a.size_bp,
                "score": a.mean_log2_ratio * (a.size_bp / 1e6),
            })
            if a.max_oncogene_rna_dna_ratio > 0:
                chrom = a.chrom
                chrom = chrom[3:] if chrom.lower().startswith("chr") \
                    else chrom
                name = ONCO_NAMES.get(chrom)
                if name:
                    onco_hits[name] += 1

    # top-20 by (log2_cn * size_mbp), capped
    all_regions = top
    top = sorted(all_regions, key=lambda r: r["score"], reverse=True)[:20]
    # focal-only top-20: rank by CN level, prefer segments in a focal
    # size band (5 kb..10 Mb) so whole-arm / low-CN arms do not dominate
    focal = [r for r in all_regions
             if 5e3 <= r["size_bp"] <= 1e7 and r["log2_cn"] >= 2.0]
    focal = sorted(focal, key=lambda r: (r["log2_cn"], -r["size_bp"]),
                   reverse=True)[:20]

    cn_arr = np.asarray(cn_values_all, dtype=float) if cn_values_all else \
        np.array([])
    ent_arr = np.asarray(per_file_sample_entropy, dtype=float)
    cn_mean_arr = np.asarray(per_file_mean_cn, dtype=float)

    summary = {
        "source": "user-supplied TCGA-BRCA GDC ASCAT .seg (controlled access,"
                  " n=%d files), integer copy-number schema" % n_files,
        "n_files": n_files,
        "unparseable": unparseable,
        "n_files_with_amplicon": files_with_amplicon,
        "total_candidate_amplicons": total_amplicons,
        "amplicon_call": "copy_number>=%d AND size>=%d bp" % (CN_THRESHOLD, MIN_SIZE),
        "amplicon_mean_copy_number": {
            "mean": float(cn_arr.mean()) if len(cn_arr) else None,
            "median": float(np.median(cn_arr)) if len(cn_arr) else None,
            "p90": float(np.quantile(cn_arr, 0.9)) if len(cn_arr) else None,
        },
        "per_file_sample_cn_entropy_bits": {
            "mean": float(ent_arr.mean()) if len(ent_arr) else None,
            "median": float(np.median(ent_arr)) if len(ent_arr) else None,
            "p90": float(np.quantile(ent_arr, 0.9)) if len(ent_arr) else None,
        },
        "per_file_mean_copy_number": {
            "mean": float(cn_mean_arr.mean()) if len(cn_mean_arr) else None,
        },
        "top20_regions": top,
        "top20_focal_regions": focal,
        "oncogene_amplification_counts": onco_hits,
        "label_status": "is_ecdna=None for ALL real-data amplicons (no FISH "
                        "labels); real-data labeled AUROC NOT claimed",
    }
    ref = run_synthetic_baseline()
    summary["synthetic_labeled_reference"] = {
        "auroc": ref["auroc"], "accuracy": ref["accuracy"],
        "f1": ref["f1"], "n": ref["n_ecdna"] + ref["n_linear"],
    }

    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    outp = out / "real_seg_summary.json"
    outp.write_text(json.dumps(summary, indent=2))
    print("WROTE", outp)
    print("n_files=%d unparseable=%d with_amplicon=%d total_amplicons=%d"
          % (n_files, unparseable, files_with_amplicon, total_amplicons))
    print("amplicon mean copy-number stats:",
          summary["amplicon_mean_copy_number"])
    print("sample CN-entropy bits:",
          summary["per_file_sample_cn_entropy_bits"])
    print("synthetic labeled ref auroc:", ref["auroc"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
