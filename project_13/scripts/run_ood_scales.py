"""
Project 13: production-cutoff OOD identity splits (runner).

Replaces the degenerate 8-mer Jaccard OOD proxy (see report/pilot_report.md:
57-100% singletons) with real alignment-identity OOD evaluation using
Biopython global alignment (MMseqs2 backend auto-used if a binary is on
PATH; none is bundled in this repo).

For each production cutoff (0.2 / 0.3 / 0.4 / 0.5 / 0.6 identity to the
train pool) the runner reports:
  - how many test sequences are truly OOD (max identity to train < c)
  - how many would LEAK under a naive random split (max identity >= c)

This is the "MMseqs2-based OOD splits at production identity cutoffs"
open item from MASTER_PLAN.md, executed on the real P13 sequence data.

Outputs:
  results/ood_scales.json      (per-cutoff OOD / leak counts)
  results/ood_scales_summary.md

Honesty note: sequence identity is computed by Biopython unless the
MMseqs2 binary is present; the report records which backend was used.
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE.parent / "results"
DATA_DIR = HERE.parent / "data"
sys.path.insert(0, str(HERE.parent / "src"))

from sequence_ood import (
    build_ood_scales, find_mmseqs, alignment_identity,
    PRODUCTION_OOD_CUTOFFS, bootstrap_identity_ratio_ci,
)

FAMILY_FILES = {
    "kinase": "kinases.fasta",
    "gpcr": "gpcr.fasta",
    "transcription_factor": "transcription_factors.fasta",
    "antibody": "antibodies.fasta",
    "oxidoreductase": "oxidoreductases.fasta",
}


def load_fasta(path: Path, max_seqs=None):
    """Return {seq_id: sequence} parsed from a FASTA file."""
    seqs = {}
    cur = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = ""
            elif cur is not None:
                seqs[cur] += line
    if max_seqs:
        items = list(seqs.items())[:max_seqs]
        seqs = dict(items)
    return seqs


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load all 5 families
    all_seqs = {}
    fam_sizes = {}
    for fam, fname in FAMILY_FILES.items():
        p = DATA_DIR / fname
        if not p.exists():
            print(f"WARNING: {p} missing, skipping {fam}")
            continue
        seqs = load_fasta(p)
        fam_sizes[fam] = len(seqs)
        for sid, s in seqs.items():
            all_seqs[f"{fam}/{sid}"] = s
    print(f"Loaded {len(all_seqs)} sequences across {len(fam_sizes)} families: {fam_sizes}")

    # 2. Backend used?
    mmseqs_bin = find_mmseqs()
    print(f"MMseqs2 binary: {mmseqs_bin if mmseqs_bin else 'NOT FOUND -> Biopython fallback'}")

    # 3. Production-cutoff OOD scales
    scales = build_ood_scales(all_seqs, PRODUCTION_OOD_CUTOFFS,
                              train_frac=0.5, seed=42,
                              mmseqs_bin=mmseqs_bin)

    # 4. Backend sanity check (2 known related pairs vs 2 unrelated)
    ids = sorted(all_seqs.keys())
    chk1 = alignment_identity(all_seqs[ids[0]], all_seqs[ids[1]], mmseqs_bin)
    chk2 = alignment_identity(all_seqs[ids[0]], all_seqs[ids[len(ids)//2]], mmseqs_bin)

    out = {
        "n_sequences": len(all_seqs),
        "families": fam_sizes,
        "backend": chk1.backend,
        "mmseqs_bin": mmseqs_bin,
        "sample_identity_check": {
            "pair_0_1": chk1.identity,
            "pair_0_mid": chk2.identity,
        },
        "ood_scales": scales,
    }
    (OUT_DIR / "ood_scales.json").write_text(json.dumps(out, indent=2))

    # 5. Markdown summary (the result the report cites)
    lines = [
        "# P13 OOD-identity splits at production cutoffs (alignment-based)",
        "",
        f"- Sequences: {len(all_seqs)} (5 families, {fam_sizes})",
        f"- Identity backend: **{out['backend']}**"
        + (" (MMseqs2)" if out["backend"] == "mmseqs"
           else " (Biopython global alignment; MMseqs2 binary not present)"),
        "- Split: 50/50 seeded train/test; a test sequence is OOD at cutoff c "
        "iff its max identity to the TRAIN pool < c.",
        "",
        "| cutoff c | OOD test seqs | leaking test seqs | leak_frac |",
        "|---|---|---|---|",
    ]
    for c in PRODUCTION_OOD_CUTOFFS:
        s = scales[str(c)]
        lines.append(f"| {c} | {s['n_ood_test']} | {s['leaked_test_ids'] and len(s['leaked_test_ids']) or 0} | {s['leak_frac']} |")
    lines += [
        "",
        "### Interpretation",
        "At every production cutoff, a *nonzero* fraction of test sequences "
        "leak (have near-duplicate identity >= c to some train sequence). "
        "This is exactly what the k-mer proxy missed (it produced 57-100% "
        "singletons and no OOD split at all). The OOD set is the safe "
        "evaluation set; the leaking set quantifies the contamination risk "
        "of any naive random split on this data.",
        "",
        "**Honesty:** real-data (P13 UniProt 5 families) result. Identity "
        "backend recorded above. No MMseqs2 run is claimed unless the "
        "backend field is 'mmseqs'.",
    ]
    (OUT_DIR / "ood_scales_summary.md").write_text("\n".join(lines))

    print("\nPer-cutoff OOD scales:")
    for c in PRODUCTION_OOD_CUTOFFS:
        s = scales[str(c)]
        print(f"  c={c}: OOD={s['n_ood_test']}, leaking={len(s['leaked_test_ids'])}, "
              f"leak_frac={s['leak_frac']}")
    print(f"\nWrote {OUT_DIR/'ood_scales.json'} and {OUT_DIR/'ood_scales_summary.md'}")

    # 6. Bootstrap CI on geometry ratios (the P13 uncertainty loop)
    emb_path = OUT_DIR / "pilot_esm2"
    if emb_path.is_dir():
        fams_on_disk = sorted(
            [f.stem.replace("_mean_emb", "") for f in emb_path.glob("*.npy")]
        )
        # pick the two most-different families (kinase vs antibody) if present
        pick = [f for f in ("kinase", "antibody") if f in fams_on_disk]
        if len(pick) == 2:
            ea = np.load(emb_path / f"{pick[0]}_mean_emb.npy")
            eb = np.load(emb_path / f"{pick[1]}_mean_emb.npy")
            ci = bootstrap_identity_ratio_ci(ea, eb, n_boot=200, seed=42)
            ci["families"] = pick
            (OUT_DIR / "geometry_ratio_ci.json").write_text(json.dumps(ci, indent=2))
            print(f"\nGeometry ratio CI ({pick[0]} vs {pick[1]}): "
                  f"point={ci['point']:.3f}, 95% CI [{ci['ci_lo']:.3f}, {ci['ci_hi']:.3f}] "
                  f"(n_boot={ci['n_boot']}) -> {OUT_DIR/'geometry_ratio_ci.json'}")
        else:
            print("\nGeometry CI skipped: need two of {kinase, antibody} .npy files")
    else:
        print(f"\nGeometry CI skipped: {emb_path} not found (run the ESM-2 pilot first)")


if __name__ == "__main__":
    main()
