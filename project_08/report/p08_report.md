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

- [x] Real TCGA `.seg` pull: GDC API still blocked, but the user-supplied
      2257 TCGA-BRCA ASCAT `.seg` files are now on disk and feature
      extraction has been executed (see the "Real-data feature extraction"
      section at the end of this report)
- [ ] FISH-validated ecDNA labels from AmpliconClassifier / eDyNAmiC (manual curation)
- [ ] Add structural features (BFB signatures, circularity) from real SV data
- [ ] A strong non-linear baseline (gradient boosting) vs the logistic baseline
- [ ] Cross-cancer generalisation check (train BRCA, test across TCGA panels)

## Data-access re-verification (2026-07-16)

Re-checked both real-data paths, mirroring `src/ecdna_pipeline.py::fetch_gdc_seg_manifest`
exactly (same GDC files-API filter + fields). All runs from this environment, 2026-07-16.

Commands and responses:

1. GDC files API, filtered for open TCGA-BRCA SEG files (mirror of the loader,
   `fetch_gdc_seg_manifest`, filters: `project.project_id=TCGA-BRCA AND
   file.format=SEG`):
   `GET https://api.gdc.cancer.gov/files?format=false&fields=file.md5,file.file_name,file.size,case.case_submitter_id,file.access&filters=<JSON>`
   -> HTTP 500 INTERNAL SERVER ERROR (1.5 s). Same as the original
   "filter query errors server-side" finding; API reachable but the
   filtered path still 500s from here.

2. GDC files API, open-only count (`file.access=open` appended to the same
   filters, `format=true&limit=1`):
   `GET https://api.gdc.cancer.gov/files?format=true&limit=1&filters=<JSON+open>`
   -> HTTP 500 INTERNAL SERVER ERROR (1.2 s).

3. GDC files API bare reachability check (`files?limit=1`):
   -> HTTP 200 (2.0 s). Service up; only the filtered query 500s.

4. cBioPortal copy-number endpoint (re-probed both schemes):
   `GET https://www.cbioportal.org/api/copyNumberSegment?copyNumberProfileId=TCGA`
   -> HTTP 404 Not Found (0.3 s)
   `GET http://www.cbioportal.org/api/copyNumberSegment?copyNumberProfileId=TCGA`
   -> HTTP 404 Not Found (0.7 s)

Conclusion: still 0 open `.seg` files reachable; the GDC filtered/open-only
queries 500 server-side from this environment (controlled-access data still not
pullable) and cBioPortal CNV still 404s; the real-data path remains blocked and
the synthetic-baseline AUROC 0.993 stands as the only executable result.

## Real-data feature extraction (2026-07-16, UNBLOCKED via user download)

The GDC pull is still blocked, but the user has since downloaded **2257 real
TCGA-BRCA GDC ASCAT copy-number `.seg` files** into `project_08/data/seg_files/`
(gitignored, ~31 MB). These use a 7-column ASCAT integer-copy-number schema
(`GDC_Aliquot Chromosome Start End Copy_Number Major_Minor`), which is distinct
from the 4-column `log2_ratio` `.seg` the original `parse_seg_lines` assumed.
So an ASCAT-aware parser + amplicon builder was added (`parse_ascate_seg`,
`ascate_to_amplicon_features`, `sample_cnv_entropy` in `src/ecdna_pipeline.py`)
and a runner (`scripts/run_real_seg.py`) executes the real-data path.

Real-data aggregates (`results/real_seg_summary.json`):

```
n_files parsed          2257   (0 unparseable)
files with >=1 amplicon 2127   (94%)
total candidate amplicons    140,865
amplicon call             copy_number>=4 AND size>=100 kb
amplicon mean copy no.    mean 6.57 / median 5 / p90 11
per-file CN-entropy bits  mean 1.51 / median 1.52 / p90 2.40
oncogene amplifications   MYC 1258, EGFR 818, CDK4 808, AURKA 606,
                          ERBB2 597, CCND1 482   (fixed reference list)
top focal region          chr17:39.19-39.33 Mbp at CN~8.6
```

**Honest boundary (kept, not relaxed):** no FISH-validated ecDNA labels are
available, so `is_ecdna=None` for every real-data amplicon and **no real-data
labeled AUROC is claimed.** The synthetic-baseline AUROC 0.993 remains the only
labeled result; the real-data result is feature extraction (CN distribution,
focal amplicon calls, oncogene amplification counts, sample-level CN entropy),
which is the correct and only defensible outcome without FISH labels.
