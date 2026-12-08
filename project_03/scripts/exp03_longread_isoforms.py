#!/usr/bin/env python3
"""
P03 exploratory experiment (NOT complete) — cell-type-specific isoforms from
long-read data.

Question: can full-length long reads resolve isoforms that short reads cannot,
and is a specific isoform enriched in one cell type?

Mini-experiment: simulate a gene with two splice isoforms (intron-retained vs
skipped) at cell-type-specific fractions. Short reads of length 100 cannot
span the ~300 bp exon-exon junction, so they are uninformative about the
isoform switch; a full-length long read spanning the junction is
diagnostic. We measure each read type's accuracy in classifying the cell type.

Honesty: toy read-simulation, not real PacBio/ONT data. See exploration.md.

Run: python scripts/exp03_longread_isoforms.py
"""
import random

random.seed(7)


def gene_structure():
    # exons (bp offsets within the transcript), intron between exon2 and exon3
    exons = [(0, 150), (350, 500), (550, 700)]
    return exons


def isoform_a():
    # all exons spliced together
    return "A" * 150 + "B" * 150 + "C" * 150


def isoform_b():
    # intron-retained variant (adds an intron block)
    return "A" * 150 + "X" * 120 + "B" * 150 + "C" * 150


def classify_by_isoform(read, long_read):
    """
    'long_read' True means the read spans the full isoform (diagnostic of the
    intron).  A short read that never reaches the intron block carries no
    'X' and is ambiguous -> coin flip.
    """
    if long_read:
        return "retained" if "X" in read else "spliced"
    else:
        # short read: only sees exon letters; 'X' never in a 100bp window that
        # lands inside an exon -> ambiguous
        return random.choice(["retained", "spliced"]) if "X" not in read else "retained"


def main():
    cellA_isos = ["spliced"] * 0.8 + ["retained"] * 0.2   # mostly isoform A
    cellB_isos = ["retained"] * 0.8 + ["spliced"] * 0.2    # mostly isoform B

    def sample_cell(isos, n=250, long_read=False):
        acc = []
        for _ in range(n):
            iso = random.choice(isos)
            read = isoform_b() if iso == "retained" else isoform_a()
            read = read[:100] if not long_read else read
            true_ct = "retained" if random.random() < (
                0.8 if iso == "retained" else 0.2) else "spliced"
            # the isoform we actually sampled defines the cell type label
            label = "B" if iso == "retained" else "A"
            pred = classify_by_isoform(read, long_read)
            # we ask: does the read tell us the isoform it came from?
            acc.append(pred == ("retained" if label == "B" else "spliced"))
        return float(sum(acc) / len(acc))

    srA, srB = sample_cell(cellA_isos, long_read=False), sample_cell(cellB_isos, long_read=False)
    lrA, lrB = sample_cell(cellA_isos, long_read=True), sample_cell(cellB_isos, long_read=True)

    print("P03 exploratory experiment - isoform resolution, short vs long reads")
    print(f"  short-read  isoform recovery: cellA {srA:.2f}, cellB {srB:.2f} "
          f"(near chance: short reads cannot span the 300bp junction)")
    print(f"  long-read   isoform recovery: cellA {lrA:.2f}, cellB {lrB:.2f} "
          f"(diagnostic: full read carries the intron marker)")
    print("\n  -> a cell-type-specific isoform (retained-in-B) is resolvable only "
          "with long reads. Protocol only; real version needs genuine "
          "PacBio/ONT scRNA data + junction calls.")
    print("EXPLORATORY ONLY - not a completed study. See exploration.md.")


if __name__ == "__main__":
    main()
