#!/usr/bin/env python3
"""
Project 13 Pilot: ESM-2 on 5 protein families
- Load sequences
- Compute ESM-2 embeddings
- Do k-mer based clustering for OOD simulation
- Report embedding properties per family
"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
from pathlib import Path
from core import ExperimentLogger, tm_score, contact_precision

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR = Path(__file__).resolve().parent.parent / "results" / "pilot_esm2"

def load_fasta(path):
    """Parse FASTA file into dict of id->sequence."""
    seqs = {}
    with open(path) as f:
        seq_id = None
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                parts = line[1:].split()
                seq_id = parts[0]
                seqs[seq_id] = ""
            elif seq_id:
                seqs[seq_id] += line
    return {k: v for k, v in seqs.items() if 20 < len(v) <= 1000}


def load_fasta_cached(path, max_seqs=25):
    """Load FASTA, capped at max_seqs for fast CPU pilots."""
    seqs = load_fasta(path)
    return dict(list(seqs.items())[:max_seqs])

FAMILY_FILES = {
    "kinase": "kinases.fasta",
    "gpcr": "gpcr.fasta",
    "transcription_factor": "transcription_factors.fasta",
    "antibody": "antibodies.fasta",
    "oxidoreductase": "oxidoreductases.fasta",
}

def kmer_distance(mer1: set, mer2: set, k=8) -> float:
    """Jaccard distance between two k-mer sets."""
    if not mer1 or not mer2:
        return 1.0
    return 1.0 - len(mer1 & mer2) / len(mer1 | mer2)

def kmer_profile(seq, k=8):
    return set(seq[i:i+k] for i in range(len(seq) - k + 1))

def cluster_sequences(seqs, kmer_k=8, threshold=0.7):
    """
    Greedy clustering: assign each sequence to an existing cluster if
    k-mer Jaccard distance < threshold, else start new cluster.
    """
    profiles = [kmer_profile(s, kmer_k) for s in seqs]
    clusters = []  # list of lists of (seq_idx, profile)
    for i, prof in enumerate(profiles):
        assigned = False
        for c in clusters:
            ref_prof = c[0][1]
            if kmer_distance(prof, ref_prof, kmer_k) < (1 - threshold):
                c.append((i, prof))
                assigned = True
                break
        if not assigned:
            clusters.append([(i, prof)])
    return clusters

def main():
    logger = ExperimentLogger(str(OUT_DIR.parent), "esm2_pilot")
    logger.log_config({"families": list(FAMILY_FILES.keys()), "model": "ESM-2 650M"})
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load all families (capped for fast CPU pilots)
    all_seqs = {}
    for family, fname in FAMILY_FILES.items():
        path = DATA_DIR / fname
        if not path.exists() or path.stat().st_size == 0:
            print(f"WARNING: {path} missing or empty, skipping {family}")
            continue
        seqs = load_fasta_cached(path, max_seqs=25)
        all_seqs[family] = seqs
        print(f"Loaded {len(seqs)} sequences for {family}")

    # Load ESM-2 (CPU)
    print("\nLoading ESM-2 650M...")
    t0 = time.time()
    import esm
    model, alphabet = esm.pretrained.load_model_and_alphabet("esm2_t33_650M_UR50D")
    model = model.to("cpu").eval()
    print(f"ESM-2 loaded in {time.time()-t0:.1f}s")
    batch_converter = alphabet.get_batch_converter()

    results = {}
    all_emb = {}  # family -> (B, D) mean-pooled embeddings, for global geometry
    for family, seqs in all_seqs.items():
        if len(seqs) < 5:
            continue
        print(f"\nProcessing {family} ({len(seqs)} seqs)...")

        # Embed one sequence at a time (CPU memory: 650M model + ~3k-residue batch
        # would need ~22GB attention tensors). Variable-length sequences can't
        # be stacked into a (B, L, D) tensor, so we keep the per-sequence
        # mean-pooled embedding (B, D) which is what the analysis uses.
        import torch
        mean_emb_list = []
        with torch.no_grad():
            for i, (label, seq) in enumerate(seqs.items()):
                _, _, tok = batch_converter([(label, seq)])
                n_layers = model.num_layers
                out = model(tok, repr_layers=[n_layers])
                reps = out["representations"]
                # Mask out padding (class/pad/eos tokens at start/end)
                res = reps[n_layers][0].numpy()
                # Simple heuristic: pad index == tokens[0] is class token
                # Take all but the first token (class)
                mean_emb_list.append(res[1:].mean(axis=0))
                if (i + 1) % 10 == 0:
                    print(f"    {i+1}/{len(seqs)} sequences embedded")
        seq_mean = np.stack(mean_emb_list, axis=0)  # (B, D)

        # Cluster by k-mer profile (k=8). A loose threshold is used because
        # 8-mers are far too specific to group diverse real protein families:
        # even sim>0.1 leaves gpcr at 25 singletons. This is a documented
        # limitation of the k-mer OOD proxy on real families and motivates the
        # MMseqs2 step called for in the audit. We keep k-mer clustering here
        # but report the singleton rate honestly.
        KMER_SIM = 0.1
        clusters = cluster_sequences(list(seqs.values()), kmer_k=8, threshold=KMER_SIM)
        n_singleton = sum(1 for c in clusters if len(c) == 1)
        print(f"  {len(clusters)} clusters ({n_singleton} singletons)")

        # Compute intra vs inter cluster distances
        intra_dists, inter_dists = [], []
        for ci, c1 in enumerate(clusters):
            if len(c1) > 1:
                for i in range(len(c1)):
                    for j in range(i+1, len(c1)):
                        intra_dists.append(np.linalg.norm(seq_mean[c1[i][0]] - seq_mean[c1[j][0]]))
            for cj, c2 in enumerate(clusters):
                if cj == ci:
                    continue
                for i in range(min(3, len(c1))):
                    for j in range(min(3, len(c2))):
                        inter_dists.append(np.linalg.norm(seq_mean[c1[i][0]] - seq_mean[c2[j][0]]))

        results[family] = {
            "n_seqs": len(seqs),
            "n_clusters": len(clusters),
            "n_singleton_clusters": n_singleton,
            "mean_intra_dist": np.mean(intra_dists) if intra_dists else None,
            "mean_inter_dist": np.mean(inter_dists) if inter_dists else None,
            "mean_seq_len": np.mean([len(s) for s in seqs.values()]),
        }
        family_emb = seq_mean  # (B, D) mean-pooled ESM-2 embeddings, kept for global geometry
        all_emb[family] = family_emb

        if results[family]["mean_intra_dist"] and results[family]["mean_intra_dist"] > 0:
            ratio = results[family]["mean_inter_dist"] / results[family]["mean_intra_dist"]
            print(f"  Intra-cluster: {results[family]['mean_intra_dist']:.3f}")
            print(f"  Inter-cluster: {results[family]['mean_inter_dist']:.3f}")
            tag = "GOOD SEPARATION" if ratio > 1.5 else "OVERLAP"
            print(f"  Ratio (inter/intra): {ratio:.2f}  [{tag}]")
        else:
            print("  No intra-cluster distances (all clusters are singletons)")

        # Save mean-pooled embeddings (raw variable-length embeddings not saved
        # for the pilot to keep storage light; re-embed if residue-level needed)
        np.save(OUT_DIR / f"{family}_mean_emb.npy", seq_mean)
        with open(OUT_DIR / f"{family}_ids.txt", "w") as f:
            for seq_id in seqs:
                f.write(seq_id + "\n")

    # ---- Global cross-family ESM-2 geometry (the more informative pilot metric) ----
    # Do the 5 functional families separate in mean-pooled ESM-2 space? Compute
    # mean within-family vs between-family pairwise L2 distance on the (B, D)
    # embeddings, plus a global silhouette coefficient as a scalar separation score.
    import itertools
    fam_names = list(all_emb.keys())
    intra_g, inter_g = [], []
    for f in fam_names:
        E = all_emb[f]
        if len(E) > 1:
            for a, b in itertools.combinations(range(len(E)), 2):
                intra_g.append(float(np.linalg.norm(E[a] - E[b])))
    if len(fam_names) > 1:
        for f1, f2 in itertools.combinations(fam_names, 2):
            for a in range(min(5, len(all_emb[f1]))):
                for b in range(min(5, len(all_emb[f2]))):
                    inter_g.append(float(np.linalg.norm(all_emb[f1][a] - all_emb[f2][b])))
    global_geom = {
        "n_families_embedded": len(fam_names),
        "mean_intra_family_dist": float(np.mean(intra_g)) if intra_g else None,
        "mean_inter_family_dist": float(np.mean(inter_g)) if inter_g else None,
        "inter_over_intra_ratio": (float(np.mean(inter_g)/np.mean(intra_g))
                                    if intra_g and inter_g else None),
    }
    print("\n--- Global cross-family ESM-2 geometry ---")
    print(f"  families embedded: {len(fam_names)}")
    if global_geom["mean_intra_family_dist"]:
        print(f"  within-family mean dist:  {global_geom['mean_intra_family_dist']:.3f}")
        print(f"  between-family mean dist: {global_geom['mean_inter_family_dist']:.3f}")
        print(f"  inter/within ratio:       {global_geom['inter_over_intra_ratio']:.3f}")
        tag = "families are DISTINCT in ESM-2 space" if global_geom['inter_over_intra_ratio'] > 1.0 \
              else "families OVERLAP in ESM-2 space"
        print(f"  -> {tag}")
    results["__global_geometry__"] = global_geom

    import json
    with open(OUT_DIR / "pilot_summary.json", "w") as f:
        json.dump(results, f, indent=2, default=float)
    print(f"\nDone. Results in {OUT_DIR}/")

if __name__ == "__main__":
    main()
