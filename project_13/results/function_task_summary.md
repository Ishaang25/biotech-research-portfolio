# P13 Function task (real ESM-2 embeddings, LOFO OOD)

- Sequences: 125 (5 families x 25), ESM-2 650M mean-pooled 1280-d (computed artifacts in results/pilot_esm2/).
- OOD design: leave-one-family-out (train on 4 families, test on 1).

## Closed-set LOFO accuracy (reported, NOT the headline metric)

| Probe | pooled closed-set acc |
|---|---|
| esm2_logistic | 0.000 |
| esm2_knn | 0.000 |
| length_only | 0.000 |
| kmer_profile | 0.000 |

These are ~0.0 **by construction**: when an entire family is held out, the probe has never seen that class, so a closed-set classifier cannot emit it. This is a structural property of leave-one-family-out, not a data/pipeline bug. It is reported here so the 0% is *explained*, not hidden.

## OOD detection (the primary, non-degenerate metric)

Can we FLAG a held-family sequence as OOD (far from every *seen* family) vs a train-family sequence as in-distribution? Detector: nearest-seen-family-centroid distance, normalized by within-training median distance. Per-fold AUC:

| Held family | OOD-detection AUC |
|---|---|
| kinase | 0.469 |
| gpcr | 0.901 |
| transcription_factor | 0.884 |
| antibody | 0.943 |
| oxidoreductase | 0.874 |
| **pooled** | **0.817** |

Pooled OOD-detection AUC 95% bootstrap CI: [0.775, 0.858] (n=500, resampling held + train scores across all 5 folds).

## Failure predictability

For every sequence we compute ONE family-independent OOD-identity feature (max alignment identity to other-family sequences, ~12.5k real global alignments). The OOD detector's per-sequence score flags OOD above the median ID-side threshold (1.007); a held sequence below it is a detector MISS (miss rate 0.11 over 125 sequences). Can sequence features (length, redundancy, OOD-identity) predict which held sequences the detector misses?

Failure-predictability AUROC = **0.875** (> 0.5 = misses are foreseeable from cheap features).
Top feature by |coef|: **length** (coefs: {'length': 0.0053834903774689245, 'redundancy': 0.0006556477836781097, 'ood_identity': 0.0005666918141078858}).

## Honest limitations
- Family labels are UniProt KEYWORD retrieval classes used as functional proxies, not curated EC numbers; a true EC-class task needs EC annotation curation.
- 25 seqs/family is a PILOT; AUCs on tiny folds are noisy (kinase OOD-detection is ~chance 0.47, consistent with the pilot's 'four enzyme-like families overlap substantially' finding).
- The 0% closed-set figure is structural (held class never seen), not a claim that ESM-2 lacks signal: OOD detection recovers pooled AUC 0.82.
- No real-data pLM mis-predictions are involved: the failures analyzed are those of a *logistic probe on ESM-2 embeddings*, used to exercise the failure-taxonomy / predictability machinery on a concrete task.
- This is an evaluation-design + pilot result on REAL ESM-2 embeddings; it does not claim a new SOTA function predictor.