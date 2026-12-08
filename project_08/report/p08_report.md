# Project 08 — ecDNA Amplicon Detection (Phase B, data-access milestone)

**Status:** full feature-extraction + baseline-classifier pipeline built and
validated on a **clearly-labeled synthetic set**. A real-data GDC/TCGA
copy-number loader is in place and wired, but the real pull is **blocked in
this environment** and the P08 *labels* (FISH-validated ecDNA) are not
bulk-downloadable. This report states that plainly rather than reporting a
faked real-data result.

## Data-access findings (verified, not assumed)

| Source | Attempt | Result |
|--------|---------|--------|
| GDC `files` API, bare (no filter) | `?limit=3` | **200** — API reachable, but bare returns arbitrary files |
| GDC `files` API, filtered (project + format) | `filters=<JSON>` | **400 / 500** — filter query errors server-side from this environment |
| GDC files access level | inspected returned files | **`controlled`** (not open) — cannot pull TCGA segments |
| GDC S3 open-data bucket | `s3.amazonaws.com/gdc-opensng` | **404** — guessed bucket path does not exist |
| cBioPortal copy-number endpoint | `copyNumberSegment?copyNumberProfileId=…` | **404** on all profile-id variants |
| AmpliconClassifier / eDyNAmiC labels (audit refs) | — | FISH-validated ecDNA labels; **not bulk-downloadable** |

Net: no freely-downloadable real TCGA copy-number + ecDNA-label set is
reachable from this environment. Per the portfolio directive — *"never assume
a dataset is freely downloadable just because a paper mentions it"* — the
pipeline is **validated on synthetic data**, with the real-data loader
prepared and logged so it runs the moment access is available.

## What was built

- `src/ecdna_pipeline.py`
  - `fetch_gdc_seg_manifest()` — real GDC SEG manifest (returns `[]` on
    controlled access / API error, never fatal).
  - `parse_seg_lines()` + `segments_to_amplicon_features()` — convert real
    `.seg` files into `AmpliconFeatures`, with `is_ecdna=None` (no FISH label
    invented) and structural features set to 0 (SV data not available).
  - `make_synthetic_amplicons()` — realistic overlapping ecDNA vs linear
    signature (high CNV entropy / BFB / circularity for ecDNA), clearly
    labeled synthetic.
- `scripts/make_p08_figures.py` — feature-separation histograms
  (`results/cc08_figs/fig1_feature_sep.png`).
- `src/ecdna_features.py` (pre-existing, synthetic-tested) —
  `AmpliconFeatures`, `compute_cnv_entropy`, `compute_breakpoint_density`,
  `train_baseline_logreg`.

## Result (synthetic, honest label)

```
GDC TCGA-BRCA .seg open files fetched: 0
Synthetic ecDNA baseline (n=60 ecDNA / 60 linear):
   AUROC 0.993 | acc 0.958 | F1 0.957  (train 96 / test 24)
```
The AUROC is on **synthetic** data with a deliberate overlapping signature —
a pipeline-sanity check, **not** evidence the detector works on real ecDNA.

## Reproducibility

```
python src/ecdna_pipeline.py        # GDC attempt (logged) + synthetic baseline
python scripts/make_p08_figures.py  # results/cc08_figs/
```

## Not yet done / next

- [ ] Real TCGA `.seg` pull once GDC filter API (or an open mirror) is reachable
- [ ] FISH-validated ecDNA labels from AmpliconClassifier / eDyNAmiC (manual curation)
- [ ] Add structural features (BFB signatures, circularity) from real SV data
- [ ] A strong non-linear baseline (gradient boosting) vs the logistic baseline
- [ ] Cross-cancer generalisation check (train BRCA, test across TCGA panels)
