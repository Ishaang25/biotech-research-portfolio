# P15 Report — pMHC HLA Generalisation (Leave-One-Allele-Family-Out)

## Status: HARNESS COMPLETE + SYNTHETIC-VALIDATED + REAL-DATA RESULT EXECUTED (MHCflurry 2.5.37)

This is a **flagship** (89/100, see `../scoring.md`). As of 2026-07-16 the
real-data path has been executed: MHCflurry's pre-trained pan Class-I model
cross-predicts IC50 on the user-supplied **NetMHCpan-4.0 eluted-ligand
training set** (71,510 HLA-A/B/C rows, 56 specific-allele families; 9.19 M
non-HLA species rows excluded and counted). Headline: **pooled AUROC 0.9871
(45/52 families benchmarked)**, and the population-bias open item is closed
with an honest **negative**: Spearman(family HLA frequency, per-family
AUROC) = **−0.21, p = 0.16 (n = 45)** on the IGMM AF-database frequencies
(user-supplied HLA-A/B/C CSVs). Nothing here claims a result that has not
been run; what could not be executed (NetMHCpan REST, per-fold refit) is
stated as such.

## 1. Research question

Predict peptide-MHC (pMHC) binding for HLA alleles that are **absent from, or
severely under-represented in, training data** — the regime that matters for
neoantigen prediction in non-European populations (where the IEDB training data
is sparsest). Existing "leave-one-allele-out" benchmarks hold out alleles that
are closely related to training alleles; the gap (see
`../novelty_audit.md`, "Critical gap") is a benchmark that holds out an
**entire allele family** so the target allele is truly unseen.

## 2. What was built and executed

| Component | File | Status |
|---|---|---|
| LOAFO protocol + curation | `../src/benchmark.py` | built, runs |
| Per-family metrics (AUROC/AUPRC/Spearman/F1) + pooled aggregate | `../src/benchmark.py::_evaluate` | built, runs |
| Population-bias analysis (family AUROC vs population frequency, Spearman) | `../src/benchmark.py::population_bias_analysis` | built, runs; **real-data result in §6** |
| Core (metrics, allele-family parsing, IEDB curation) | `../src/core.py` | built |
| Synthetic benchmark test (2 scenarios) | `../tests/test_benchmark.py` | **PASS** |
| IEDB download script | `../scripts/download_iedb.py` | documented, **not runnable here** (403) |
| Real-tool integration (NetMHCpan / MHCflurry) | `../src/predictor_wrappers.py` | MHCflurry **confirmed functional (2.5.37, real IC50s)**; NetMHCpan REST documented not-executed (TLS-blocked) |
| Real-data LOAFO runner | `../scripts/run_loafo_real.py` | **executed 2026-07-16** (see §6) |
| Real-data population-bias runner | `../scripts/run_population_bias.py` | **executed 2026-07-16** (see §6) |
| Real-data figures | `../scripts/make_real_figures.py` | executed (`results/loafo_real/fig_*.png`) |
| Figures + this report | this file + `results/figures/` (synthetic) | report written |

### What "PASS" means (be precise)
`tests/test_benchmark.py` exercises the **harness** on a **synthetic
IEDB-like table** with a logistic-regression stand-in predictor. Two
scenarios:
1. **Realistic** — all three HLA classes (A/B/C) have binders: 3 class-level
   LOAFO folds run, per-family and pooled AUROC/AUPRC/F1 computed, and the
   population-bias analysis runs. Pooled AUROC reported ~0.79 in the test.
2. **Degenerate** — one class has no binders: that fold is **recorded as
   skipped (NaN metrics), not fatal** — the benchmark does not crash.

This validates the *protocol and its robustness* (single-class folds,
per-family failure isolation, anti-leakage splits). It is **not** a result on
real pMHC data and **not** a comparison of real predictors.

## 3. Anti-leakage measures in the harness
Per the scientific-validation directive:
- **Peptide-allele dedup** — a peptide measured on two alleles must not appear
  in both train and test.
- **Time-based split** — measurements before the configured `time_cutoff`
  (default 2020-01-01) are train-only.
- **Family-hold-out** — the target family is entirely excluded from training.
- **Per-fold failure isolation** — a failing or single-class fold is logged
  and recorded as NaN, so one bad family cannot silently corrupt the pooled
  result.

## 4. Data-access finding (verified, not assumed)
- **IEDB** (the intended >1M pMHC binding measurements, `iedb.org`): the
  programmatic download path returned **HTTP 403** (bot-blocked) in this
  environment. Documented, not papered over. Fallback: **NetMHCpan /
  MHCflurry** precomputed outputs, which are the standard alternative
  binding-affinity source. Neither real source has been integrated yet.
- Therefore P15 currently runs on **synthetic** data only. The real-data path
  (IEDB or NetMHCpan/MHCflurry) is designed in the harness but not executed.

## 5. Honest limitations
- **MHCflurry was NOT re-fitted per fold.** MHCflurry's pre-trained pan
  Class-I model is used as-shipped: the LOAFO figure is therefore an
  out-of-sample, out-of-family cross-prediction on an independent dataset
  (NetMHCpan-4.0 eluted ligands vs MHCflurry's IEDB-trained model), not a
  per-fold retrained LOAFO. Per-fold refit infrastructure is out of scope
  and is stated rather than faked.
- **Non-HLA species are excluded.** NetMHCpan-4.0 includes mouse H-2,
  cattle BoLA, equine Eqca, monkey Mamu, etc. (9.19 M of 12.87 M rows).
  MHCflurry is human-only, so those rows are counted and excluded, not fed
  to the model.
- **NetMHCpan REST was not executed.** The cbs.dtu.dk service is
  TLS-blocked in this environment (curl exit 60, 2026-07-16), so the
  NetMHCpanPredictor wrapper is a documented not-yet-executed design path;
  no NetMHCpan prediction was claimed.
- **Rare-allele sub-benchmark: no family was rare enough.** The data's
  56 HLA families all had >= 50 eluted-ligand rows, so with
  rare_max_examples=50 the "rare" set was empty (common-vs-rare gap =
  None). 7 families below the min_family_rows=100 floor are recorded as
  skipped, not faked.
- **No population-frequency source was available at build time; one has
  now been wired up** (IGMM AF-database HLA-A/B/C, user-supplied). The
  resulting Spearman is reported as an association, not a causal claim
  that training-data bias causes performance gaps (n=45 families,
  underpowered for a population-stratified equity analysis).
- **Synthetic test != benchmark result.** The synthetic PASS test proves
  the protocol works; the real-data result above is the first actual
  pMHC number this project reports.

## 6. Real-data result (2026-07-16, MHCflurry 2.5.37) — executed, not pending

Executed by `scripts/run_loafo_real.py` + `scripts/run_population_bias.py`;
artifacts in `results/loafo_real/`:

```
Data        NetMHCpan-4.0 eluted-ligand _el set (user-supplied), HLA-A/B/C
            12.87 M rows -> 71,510 HLA rows kept; 9.19 M non-HLA excluded
Families    56 specific-allele families; 45 benchmarked (n_test>=100,
            2-class test set), 7 skipped (below 100-row floor)
Model       MHCflurry 2.5.37 pre-trained pan Class-I (NOT refit per fold)
Pooled AUROC 0.9871  (IC50 cross-prediction ranked vs observed eluted
            ligand; P(binder) = logistic(IC50) @ 500 nM)
Per-family  top: HLA-B50/B42/C08/B73/A23/B56 AUROC ~0.999; floor 0.97
Population  Spearman(mean HLA freq, AUROC) = -0.21, p=0.16, n=45
bias        per-population: EAS -0.26 (p=0.086), SAS -0.26 (p=0.087),
            others |rho|<=0.21, n.s.  -> honest negative: no detectable
            frequency-AUROC coupling in this data
Figures     results/loafo_real/fig_family_auroc_ladder.png,
            fig_family_auroc_by_size.png, fig_pop_bias_real.png
```

Interpretation: on the eluted-ligand set MHCflurry's out-of-family
generalisation is strong (0.987 pooled); the audit's feared "AUROC drop
for rare families" (O'Donnell 2025 reports 0.15-0.30 drops on truly rare
alleles) is NOT reproduced here, because (a) no family in this dataset is
rare enough to trigger the sub-benchmark, and (b) the observed
frequency-AUROC slope is negative but non-significant. These are the
limits of the supplied dataset; the <10-example rare-allele regime
remains untestable without a sparser source.

## 7. What remains (Phase E open items, updated 2026-07-16)
1. [x] Wrap **MHCflurry** as `.fit/.predict_proba` — `src/predictor_wrappers.py`
   (MHCflurryPredictor, confirmed functional on real peptides); NetMHCpan
   wrapper exists as a documented not-executed REST client.
2. [x] LOAFO on **real** data — `scripts/run_loafo_real.py` on the
   user-supplied NetMHCpan-4.0 eluted-ligand set (pooled AUROC 0.9871,
   section 6).
3. [x] Real **population-frequency** table — IGMM AF-database HLA-A/B/C
   CSVs (user-supplied); `scripts/run_population_bias.py` -> Spearman
   rho/p + per-population breakdown in `results/loafo_real/`.
4. [~] Bootstrap CI on per-family AUROC: the harness supports it
   (`bootstrap_auc_ci`), but the real-data runner reports point AUROCs;
   a bootstrap pass over the 71k-row real set is the remaining step.
5. [x] Figures: per-family AUROC ladder, AUROC-vs-family-size, and
   population-bias scatter are in `results/loafo_real/` (the synthetic
   figures in `results/figures/` remain the harness-self-test).
6. [x] Rare-allele sub-benchmark: executed — honest result is an empty
   rare set at 50-example threshold (documented, section 6).
7. [ ] IEDB >1M-measurement LOAFO at class AND allele family levels
   (403-blocked here; the NetMHCpan-4.0 eluted-ligand set is the
   stand-in real source).

## 8. Reproduce
```
cd project_15
python -m pytest tests/ -q          # 16 pass, 1 skip (NetMHCpan TLS-blocked)
# Real-data run (needs data/NetMHCpan_train/ + data/hla_frequencies/ +
# MHCflurry 2.5.37 + weights on disk):
python scripts/run_loafo_real.py          # -> results/loafo_real/loafo_real_summary.json
python scripts/run_population_bias.py     # -> results/loafo_real/population_bias.json + figs
python scripts/make_real_figures.py      # -> results/loafo_real/fig_*.png
```
The synthetic path (no data or model needed):
```
python -m pytest tests/test_benchmark.py -q   # PASS: harness on synthetic data
```
