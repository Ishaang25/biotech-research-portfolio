"""
Project 08 — ecDNA detection pipeline: feature extraction + baseline classifier,
with an honest GDC real-data loader and a clearly-labeled synthetic fallback.

Data-access reality (documented, not assumed):
  * The P08 audit cites Shalev et al. 2025 (eDyNAmiC) and Koche et al. 2024
    (AmpliconClassifier). Their *labels* (FISH-validated ecDNA amplicons) are
    not bulk-downloadable, and TCGA copy-number (GDC) is controlled-access in
    this environment; GDC's filtered query API was returning 400/500 during
    development, so a real-data pull is attempted but the synthetic path is
    what the pipeline is validated on. This module never fabricates a
    "real-data" result.
"""

from __future__ import annotations

import json
import urllib.request
import urllib.parse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from ecdna_features import (
    AmpliconFeatures, build_feature_table, train_baseline_logreg,
    compute_cnv_entropy, compute_breakpoint_density,
)


# --------------------------------------------------------------------------
# GDC (real data, attempted) — TCGA copy-number SEG files
# --------------------------------------------------------------------------

def fetch_gdc_seg_manifest(project: str = "TCGA-BRCA",
                          max_files: int = 10,
                          timeout: int = 30) -> List[Dict]:
    """
    Query the GDC files API for public TCGA `.seg` files and return download
    manifests (md5 / url / case).  Returns [] on any failure (controlled
    access, API error, or network) so callers fall back to synthetic.

    Note: GDC now requires `filters` as a JSON query param. If the service
    errors (400/500) the manifest is empty and the caller logs the limit.
    """
    flt = {"op": "AND", "content": [
        {"op": "=", "content": [
            {"field": "project.project_id", "value": project, "op": "="}]},
        {"op": "=", "content": [
            {"field": "file.format", "value": "SEG", "op": "="}]},
    ]}
    url = ("https://api.gdc.cancer.gov/files"
           "?format=false&fields=file.md5,file.file_name,file.size,"
           "case.case_submitter_id,file.access"
           f"&{urllib.parse.urlencode({'filters': json.dumps(flt)})}")
    try:
        import ssl
        ctx = ssl.create_default_context()
        req = urllib.request.Request(url, headers={
            "User-Agent": "Mozilla/5.0", "Accept": "application/json"})
        j = json.loads(
            urllib.request.urlopen(req, timeout=timeout,
                                   context=ctx).read().decode())
        hits = j.get("data", j.get("data", []))
        if isinstance(hits, dict):
            hits = hits.get("hits", [])
        out = []
        for h in hits:
            d = h.get("data", h)
            if d.get("access") != "open":      # controlled access -> cannot pull
                continue
            out.append({
                "md5": d.get("md5"), "file_name": d.get("file_name"),
                "size": d.get("size"), "case": d.get("case_submitter_id"),
                "url": f"https://data.gdc.cancer.gov/files/{d.get('md5')}",
            })
            if len(out) >= max_files:
                break
        return out
    except Exception:
        return []


def parse_seg_lines(path_or_text) -> pd.DataFrame:
    """Parse TCGA/cbioportal `.seg` lines: chrom start end log2_ratio [id]."""
    import io
    if isinstance(path_or_text, str) and Path(path_or_text).is_file():
        lines = Path(path_or_text).read_text().splitlines()
    else:
        lines = str(path_or_text).splitlines()
    rows = []
    for ln in lines:
        ln = ln.strip()
        if not ln or ln.lower().startswith("chrom") or ln.startswith("#"):
            continue
        p = ln.split()
        if len(p) >= 4:
            try:
                rows.append({"chrom": p[0], "start": int(p[1]),
                             "end": int(p[2]), "log2_ratio": float(p[3])})
            except ValueError:
                continue
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# GDC ASCAT .seg (integer copy number) — the schema the user-supplied
# TCGA-BRCA files actually use. Distinct from parse_seg_lines above.
# --------------------------------------------------------------------------

# GDC ASCAT copy-number variation files are TAB-separated with 7 columns:
#   GDC_Aliquot  Chromosome  Start  End  Copy_Number  Major  Minor
# i.e. absolute integer copy number, NOT a log2 ratio. This parser returns
# [chrom, start, end, copy_number] and lets the header + any non-numeric row
# fall out via the try/except (int("Start") / int("Copy_Number") -> skip).
def parse_ascate_seg(path_or_text) -> pd.DataFrame:
    """Parse GDC ASCAT `.seg` (chrom start end copy_number) rows."""
    if isinstance(path_or_text, str) and Path(path_or_text).is_file():
        lines = Path(path_or_text).read_text().splitlines()
    else:
        lines = str(path_or_text).splitlines()
    rows = []
    for ln in lines:
        ln = ln.strip()
        if not ln:
            continue
        p = ln.split("\t")
        if len(p) < 5:
            p = ln.split()
        if len(p) < 5:
            continue
        chrom, start_s, end_s, cn_s = p[1], p[2], p[3], p[4]
        try:
            rows.append({"chrom": chrom, "start": int(start_s),
                         "end": int(end_s),
                         "copy_number": int(cn_s)})
        except ValueError:
            continue  # header row or malformed line
    return pd.DataFrame(rows)


def sample_cnv_entropy(segs: pd.DataFrame) -> float:
    """
    Sample-level CNV entropy: Shannon entropy (bits) of the absolute
    copy-number distribution across ALL of a sample's segments, weighted by
    segment length. Captures how many distinct CN states a sample's genome
    sits in (0 for a single-state genome). A sample-level feature; assigned
    to every amplicon call from that sample.
    """
    if segs is None or len(segs) == 0:
        return 0.0
    cns = np.asarray(segs["copy_number"].to_numpy())
    lens = np.asarray((segs["end"] - segs["start"]).to_numpy())
    total = int(lens.sum())
    if total == 0:
        return 0.0
    ent = 0.0
    for cn in np.unique(cns):
        p = float(lens[cns == cn].sum()) / total
        if p > 0:
            ent -= p * np.log2(p)
    return float(ent)


def ascate_to_amplicon_features(
    segs: pd.DataFrame,
    sample_id: str = "ascate",
    oncogenes: Optional[List[Tuple[str, int, int]]] = None,
    cn_threshold: int = 4,
    min_size: int = 100_000,
) -> List[AmpliconFeatures]:
    """
    Turn GDC ASCAT CN rows into `AmpliconFeatures`. A segment with
    ``copy_number >= cn_threshold`` AND length ``>= min_size`` is a
    high-level focal amplification (candidate amplicon). CN features are
    filled (mean_log2_ratio stores log2(copy_number)); SV-derived features
    (breakpoint density is the trivial 2-boundary value, BFB/circularity,
    ATAC, H3K9ac) are set to 0 -- not invented. ``is_ecdna`` stays None
    (no FISH-validated label); ``cnv_entropy`` is the sample-level CN
    distribution entropy.

    ``cn_threshold=4`` (two extra copies over diploid) is the standing
    high-level amplification call; CN 3 (a single-copy gain) is recorded in
    the CN distribution but not treated as an amplicon. The threshold is a
    named, documented constant, not a discovered value.
    """
    oncogenes = oncogenes or []
    ent = sample_cnv_entropy(segs)

    def _norm(c):
        # ASCAT rows carry "chr7" while the fixed reference list is bare "7"
        c = str(c)
        return c[3:] if c.lower().startswith("chr") else c

    out: List[AmpliconFeatures] = []
    for _, row in segs.iterrows():
        cn = int(row["copy_number"])
        size = int(row["end"] - row["start"])
        if cn < cn_threshold or size < min_size:
            continue
        bpd = compute_breakpoint_density([int(row["start"]), int(row["end"])],
                                         int(row["start"]), int(row["end"]))
        chrom_norm = _norm(row["chrom"])
        onco = 0.0
        for oc, os_, oe in oncogenes:
            if chrom_norm == _norm(oc) and int(row["start"]) <= oe and \
                    int(row["end"]) >= os_:
                onco = max(onco, float(cn))  # DNA amplification proxy
        out.append(AmpliconFeatures(
            sample_id=sample_id,
            amplicon_id=f"{row['chrom']}:{int(row['start'])}-{int(row['end'])}",
            chrom=str(row["chrom"]), start=int(row["start"]),
            end=int(row["end"]),
            mean_log2_ratio=float(np.log2(max(cn, 1))),
            cnv_entropy=float(ent),
            size_bp=size,
            breakpoint_density=float(bpd),
            n_bfb_signatures=0,
            circularity_score=0.0,
            max_oncogene_rna_dna_ratio=float(onco),
            atac_signal=0.0, h3k9ac_signal=0.0,
            is_ecdna=None,            # NO LABEL -- not FISH-validated
            is_fish_validated=False,
        ))
    return out



def segments_to_amplicon_features(
    segs: pd.DataFrame,
    sample_id: str = "tcga",
    oncogenes: Optional[List[Tuple[str, int, int]]] = None,
) -> List[AmpliconFeatures]:
    """
    Turn real `.seg` segments into `AmpliconFeatures` for the baseline
    classifier. Amplified regions (log2_ratio >= 1.0, size >= 100 kb) are
    candidate amplicons; labels remain None until FISH-validated ecDNA is
    supplied (so the classifier is only run on the synthetic set, or when
    real labels exist).

    Structural features (breakpoint density, BFB signatures, circularity) are
    set to 0 for pure-seg input — they need SV data, and we do not invent
    them. Only copy-number features are filled.
    """
    oncogenes = oncogenes or []
    feat: List[AmpliconFeatures] = []
    for _, row in segs.iterrows():
        amp = row["log2_ratio"] >= 1.0 and (row["end"] - row["start"]) >= 100_000
        if not amp:
            continue
        # CNV entropy of the local region approximated by the single segment
        ent = compute_cnv_entropy([(row["chrom"], row["start"], row["end"],
                                   row["log2_ratio"])])
        bpd = compute_breakpoint_density([row["start"], row["end"]],
                                         row["start"], row["end"])
        onco = 0.0
        for oc, os_, oe in oncogenes:
            if row["chrom"] == oc and row["start"] <= oe and row["end"] >= os_:
                onco = max(onco, row["log2_ratio"])  # DNA over-expression proxy
        feat.append(AmpliconFeatures(
            sample_id=sample_id,
            amplicon_id=f"{row['chrom']}:{row['start']}-{row['end']}",
            chrom=row["chrom"], start=int(row["start"]), end=int(row["end"]),
            mean_log2_ratio=float(row["log2_ratio"]), cnv_entropy=float(ent),
            size_bp=int(row["end"] - row["start"]),
            breakpoint_density=float(bpd), n_bfb_signatures=0,
            circularity_score=0.0, max_oncogene_rna_dna_ratio=float(onco),
            atac_signal=0.0, h3k9ac_signal=0.0,
            is_ecdna=None,   # NO LABEL — not FISH-validated
            is_fish_validated=False,
        ))
    return feat


# --------------------------------------------------------------------------
# Synthetic fallback (clearly labeled) — exercises the full pipeline
# --------------------------------------------------------------------------

def make_synthetic_amplicons(n_ecdna=60, n_linear=60, seed: int = 42
                              ) -> pd.DataFrame:
    """
    Synthetic amplicon feature table with realistic, *separable-but-overlapping*
    ecDNA vs linear-amplification signatures:

      ecDNA  -> high CNV entropy, high breakpoint density, high BFB signature
                count, high circularity.
      linear -> low CNV entropy, low breakpoint density, BFB ~ 0.

    This is training data for the baseline classifier, NOT a real dataset.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_ecdna):
        rows.append(dict(
            mean_log2_ratio=rng.uniform(1.2, 3.2),
            cnv_entropy=rng.uniform(1.0, 2.5),
            log10_size=rng.uniform(5.5, 8.0),
            breakpoint_density=rng.uniform(50, 400),
            n_bfb_signatures=int(rng.integers(2, 8)),
            circularity_score=rng.uniform(0.5, 0.95),
            max_oncogene_rna_dna_ratio=rng.uniform(0.5, 3.0),
            atac_signal=rng.uniform(0.0, 1.0),
            h3k9ac_signal=rng.uniform(0.0, 1.0),
            is_ecdna=True,
        ))
    for i in range(n_linear):
        rows.append(dict(
            mean_log2_ratio=rng.uniform(0.6, 2.4),
            cnv_entropy=rng.uniform(0.0, 0.7),
            log10_size=rng.uniform(5.0, 7.5),
            breakpoint_density=rng.uniform(0, 60),
            n_bfb_signatures=int(rng.integers(0, 2)),
            circularity_score=rng.uniform(0.0, 0.3),
            max_oncogene_rna_dna_ratio=rng.uniform(0.0, 1.0),
            atac_signal=rng.uniform(0.0, 1.0),
            h3k9ac_signal=rng.uniform(0.0, 1.0),
            is_ecdna=False,
        ))
    return pd.DataFrame(rows)


def feature_table_from_synthetic(df: pd.DataFrame) -> pd.DataFrame:
    """Map a synthetic dict-table into the classifier's expected schema."""
    out = pd.DataFrame({
        "cnv_entropy": df["cnv_entropy"],
        "breakpoint_density": df["breakpoint_density"],
        "n_bfb_signatures": df["n_bfb_signatures"],
        "circularity_score": df["circularity_score"],
        "log10_size_bp": df["log10_size"],
        "mean_log2_ratio": df["mean_log2_ratio"],
        "max_oncogene_rna_dna_ratio": df["max_oncogene_rna_dna_ratio"],
        "atac_signal": df["atac_signal"],
        "h3k9ac_signal": df["h3k9ac_signal"],
        "is_ecdna": df["is_ecdna"],
    })
    out["feature_vector"] = [np.array([
        r["mean_log2_ratio"], r["cnv_entropy"], r["log10_size_bp"],
        r["breakpoint_density"], r["n_bfb_signatures"],
        r["circularity_score"], r["max_oncogene_rna_dna_ratio"],
        r["atac_signal"], r["h3k9ac_signal"],
    ]) for _, r in out.iterrows()]
    return out


def run_synthetic_baseline(seed: int = 42) -> Dict:
    """Full pipeline on the synthetic set: build table -> logistic baseline."""
    raw = make_synthetic_amplicons(seed=seed)
    table = feature_table_from_synthetic(raw)
    res = train_baseline_logreg(table)
    res["source"] = "synthetic"
    res["n_ecdna"] = int(raw["is_ecdna"].sum())
    res["n_linear"] = int((~raw["is_ecdna"]).sum())
    return res


if __name__ == "__main__":
    # 1. Attempt GDC real data (logged, not fatal)
    manifest = fetch_gdc_seg_manifest(max_files=3)
    print(f"GDC TCGA-BRCA .seg open files fetched: {len(manifest)}")
    for m in manifest:
        print("   ", m.get("file_name"), m.get("size"), m.get("case"))

    # 2. Synthetic baseline (the validated path)
    r = run_synthetic_baseline()
    print(f"\nSynthetic ecDNA baseline (n={r['n_ecdna']} ecDNA / "
          f"{r['n_linear']} linear):")
    print(f"   AUROC {r['auroc']:.3f} | acc {r['accuracy']:.3f} | "
          f"F1 {r['f1']:.3f}  (train {r['n_train']} / test {r['n_test']})")
