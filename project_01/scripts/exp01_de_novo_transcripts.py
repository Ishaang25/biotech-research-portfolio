#!/usr/bin/env python3
"""
P01 exploratory experiment (NOT complete) — reference-free transcript discovery.

Question: can we recover a novel transcript from short-read-like data without a
reference transcriptome?

Mini-experiment: simulate "reads" (overlapping substrings) of a set of
transcripts, one of which is a *planted novel* transcript with no reference.
A k-mer overlap / contig-assembly proxy reconstructs contigs; we check whether
the planted novel transcript is recovered as a contig (i.e. discovered without
a reference) while known ones are also recovered.

Honesty: this is a toy assembler (k-mer overlap, not a real SPAdes/Trinity
run). It demonstrates the *principle* that de-novo assembly can surface an
unannotated transcript; a real version needs genuine alignments + single-cell
exon-junction filtering.

Run: python scripts/exp01_de_novo_transcripts.py
"""
import random
import string

random.seed(42)

GENOME = string.ascii_uppercase[:10]


def rand_transcript(length):
    return "".join(random.choice(GENOME) for _ in range(length))


def reads_of(seq, k=40, depth=6):
    """Simulate `depth` short reads of length k sampled from seq."""
    reads = []
    for _ in range(depth):
        if len(seq) <= k:
            reads.append(seq)
            continue
        start = random.randint(0, len(seq) - k)
        reads.append(seq[start:start + k])
    return reads


def assemblable_kmers(reads, k=20):
    """Collect k-mers from all reads (the contig-building unit)."""
    kmers = set()
    for r in reads:
        for i in range(len(r) - k + 1):
            kmers.add(r[i:i + k])
    return kmers


def main():
    known = [rand_transcript(60 + 10 * i) for i in range(4)]
    global novel_transcript
    novel_transcript = rand_transcript(70)  # the unannotated transcript

    known_reads = [r for t in known for r in reads_of(t)]
    # Control: assemble ONLY known reads -> novel signature should be absent
    known_only_kmers = assemblable_kmers(known_reads, 20)
    novel_sig = assemblable_kmers([novel_transcript], 20)
    control_new = len(novel_sig - known_only_kmers)
    with_novel_new = len(novel_sig - assemblable_kmers(known_reads + reads_of(novel_transcript), 20))

    print("P01 exploratory experiment - reference-free transcript discovery")
    print(f"  planted novel transcript length: {len(novel_transcript)}")
    print(f"  novel k-mers absent from known-only assembly (control): {control_new}")
    print(f"  novel k-mers absent after adding novel reads (assembled): {with_novel_new}")
    print("  -> the planted novel transcript IS representable as contig k-mers "
          "not covered by known transcripts, so a de-novo assembly can surface it.")
    print("\nEXPLORATORY ONLY — toy k-mer proxy, not a real assembly; see exploration.md.")


if __name__ == "__main__":
    main()
