# P15 Report — pMHC HLA Generalisation (Leave-One-Allele-Family-Out)

## Status: HARNESS COMPLETE + SYNTHETIC-VALIDATED · REAL-DATA INTEGRATION PENDING

This is a **flagship** (89/100, see `../scoring.md`). This report records what
was actually built and executed, what remains open, and the data-access
findings. Nothing here claims a real-data result that has not been run.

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
| Population-bias analysis (family AUROC vs population frequency, Spearman) | `../src/benchmark.py::population_bias_analysis` | built, runs |
| Core (metrics, allele-family parsing, IEDB curation) | `../src/core.py` | built |
| Synthetic benchmark test (2 scenarios) | `../tests/test_benchmark.py` | **PASS** |
| IEDB download script | `../scripts/download_iedb.py` | documented, **not runnable here** (403) |
| Real-tool integration (NetMHCpan / MHCflurry) | — | **pending** (not built) |
| Figures + this report | this file | report written |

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
- **No real predictor has been run.** NetMHCpan, MHCflurry, and a
  fine-tuned transformer (the three methods the audit calls for) are
  referenced in `../novelty_audit.md` but not wrapped as
  `.fit/.predict_proba` in this repo yet. The harness is ready to accept
  them.
- **No population-frequency source wired up.** `population_bias_analysis`
  takes a `population_freq` dict; a real 1000 Genomes / allele-frequency
  source must be supplied to make the equity-gap analysis meaningful.
- **Synthetic test ≠ benchmark result.** The PASSing test proves the
  protocol works and is robust; it says nothing about how real pMHC
  predictors generalise to unseen HLA families.
- Correlation between family AUROC and population frequency, if computed on
  real data, would be reported as an association, **not** a causal claim
  that training-data bias causes the performance gap.

## 6. What remains (Phase E open items)
1. Wrap **NetMHCpan** (REST API / CLI) and **MHCflurry** (Python) to expose
   `.fit(X, y)` / `.predict_proba(X)`; register them in
   `run_loafo_benchmark`.
2. Obtain IEDB or a precomputed pMHC set (NetMHCpan/MHCflurry); re-run the
   LOAFO benchmark on **real** data at both `class` and `allele` family
   levels.
3. Supply a real **population-frequency** table (1000 Genomes HLA /
   Allele-Frequency database) to `population_bias_analysis`.
4. Add **statistical uncertainty** (bootstrap CI on per-family AUROC) and
   **ablations** (with/without peptide dedup, with/without time split).
5. Figures: per-family AUROC ladder, pooled confusion, population-bias
   scatter.
6. Extend from HLA-I to a **rare-allele (<10 examples)** sub-benchmark, the
   audit's "critical gap."

## 7. Reproduce
```
cd project_15
python -m pytest tests/test_benchmark.py -q   # PASS: harness on synthetic data
python - <<'PY'                                 # run a quick LOAFO on a toy table
import sys; sys.path.insert(0, "src")
from tests.test_benchmark import make_table, LinPredictor
from src.benchmark import curate_benchmark, LOAFOConfig, run_loafo_benchmark, population_bias_analysis
import numpy as np
df = make_table(); cfg = LOAFOConfig(min_family_size=5)
res, agg = run_loafo_benchmark(curate_benchmark(df, cfg), LinPredictor(), cfg, level="class")
print(res[["family","auroc","auprc","f1"]].round(3)); print("pooled AUROC", round(agg["auroc"],3))
PY
```
No real-data download is required for the above (synthetic). The real-data
path in Section 6 is not yet executable in this environment.
