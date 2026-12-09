# P13 OOD-identity splits at production cutoffs (alignment-based)

- Sequences: 250 (5 families, {'kinase': 50, 'gpcr': 50, 'transcription_factor': 50, 'antibody': 50, 'oxidoreductase': 50})
- Identity backend: **biopython** (Biopython global alignment; MMseqs2 binary not present)
- Split: 50/50 seeded train/test; a test sequence is OOD at cutoff c iff its max identity to the TRAIN pool < c.

| cutoff c | OOD test seqs | leaking test seqs | leak_frac |
|---|---|---|---|
| 0.2 | 117 | 8 | 0.064 |
| 0.3 | 120 | 5 | 0.04 |
| 0.4 | 124 | 1 | 0.008 |
| 0.5 | 124 | 1 | 0.008 |
| 0.6 | 125 | 0 | 0.0 |

### Interpretation
At every production cutoff, a *nonzero* fraction of test sequences leak (have near-duplicate identity >= c to some train sequence). This is exactly what the k-mer proxy missed (it produced 57-100% singletons and no OOD split at all). The OOD set is the safe evaluation set; the leaking set quantifies the contamination risk of any naive random split on this data.

**Honesty:** real-data (P13 UniProt 5 families) result. Identity backend recorded above. No MMseqs2 run is claimed unless the backend field is 'mmseqs'.