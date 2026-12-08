# Reproducibility Report -- Computational Biology Research Portfolio

Phase E consolidation. Covers all 20 projects in `project_01/` ... `project_20/`.
Every command, path, and dataset claim below was verified against the repo
contents and project reports at HEAD (`7cfcfd8 Initial computational biology
research portfolio`). Where a claim cannot be verified, it is marked as such.

Tiers (per `MASTER_PLAN.md`):
- Flagships (4): P13, P15, P10, P08
- Supporting (6): P04, P05, P09, P11, P12, P14
- Exploratory / protocol-only (10): P01, P02, P03, P06, P07, P16, P17, P18, P19, P20

---

## 1. Environment

### 1.1 Observed stack (verified on the development machine)

| Component | Observed version |
|-----------|------------------|
| Python | 3.14.3 |
| NumPy | 2.4.6 |
| pandas | 3.0.3 |
| scikit-learn | 1.9.0 |
| matplotlib | 3.10.9 |
| SciPy | 1.17.1 |
| PyTorch | 2.13.0+cpu (CPU-only build) |
| fair-esm | installed (imports cleanly) -- used only by P13 |
| pymoo | NOT installed -- P11 relies on this and tests graceful degradation |

Per-project lower-bound pins (from each project's `requirements.txt`, which
are `>=` floors, not exact pins): numpy>=1.24, pandas>=2.0, scipy>=1.10,
scikit-learn>=1.3, matplotlib>=3.7. The observed stack above satisfies all of
them.

Note: `project_13/environment.yml` specifies python=3.11 + pytorch conda
channels; that file is an alternative spec, not what the artifacts in this
repo were produced with (byte-compiled `__pycache__` files in P08/P13/P15 are
CPython 3.14).

### 1.2 Root vs per-project requirements

Root `requirements.txt` (loose, unpinned): numpy, pandas, scipy,
scikit-learn, matplotlib, seaborn, pyyaml, tqdm.

Projects with their own `requirements.txt` (8):

| Project | Contents |
|---------|----------|
| P04 | numpy, pandas, scikit-learn, matplotlib (unpinned) |
| P05 | numpy, pandas, scikit-learn, matplotlib (unpinned) |
| P09 | numpy, pandas, scikit-learn, matplotlib (unpinned) |
| P11 | full stack incl. biopython>=1.83 (pymoo deliberately NOT listed; see limits) |
| P12 | full stack incl. biopython>=1.83 |
| P13 | full stack incl. biopython>=1.83 + fair-esm>=2.0 |
| P14 | full stack incl. biopython>=1.83 |
| P15 | full stack incl. biopython>=1.83 |

Projects with NO `requirements.txt` (12): P01, P02, P03, P06, P07, P08, P10,
P16, P17, P18, P19, P20. They use the root `requirements.txt`:
- P01/P03/P07-style toy experiments need only the stdlib.
- P02/P06/P16/P17/P18/P19/P20 experiments need numpy.
- P08 (ecdna) needs numpy, pandas, scipy, scikit-learn, matplotlib.
- P10 (CCLE landscape) needs numpy, pandas, scipy, scikit-learn, matplotlib.

### 1.3 Data storage policy -- and one documented exception

Root `README.md` states: "Large raw datasets are kept outside Git
(downloaded to `project_XX/data/` on demand, not committed)."

What is actually on disk and in git at HEAD:
- `project_10/data/ccle_expr_tpm.txt.gz` (66 MB) and
  `project_10/data/ccle_rppa.csv` (1.9 MB) ARE committed to git and are NOT
  covered by any `.gitignore` (there is no `.gitignore` at the repo root).
  This contradicts the policy line above and must be corrected before
  publishing (move to gitignore + fetch script, or keep with a documented
  exception). The P10 report states the files were "downloaded 2024-12 from
  `data.broadinstitute.org/ccle/` (static files, no auth)" and that
  "expressions + RPPA already on disk; no network needed" to re-run.
- `project_13/data/*.fasta` (6 files, 15-46 KB each, real UniProt FASTA) are
  also committed. They are small outputs of `scripts/fetch_data.py` and are
  committed so the ESM-2 pilot re-runs without network.
- `project_15/data/` is an empty directory (no files committed); the P15
  harness is synthetic-only and needs no download.
- All `results/` trees are computed artifacts (figures, JSON summaries,
  mean-embedding .npy files, CSVs) and are committed.

### 1.4 Real-data access per project (only what the repo documents)

| Project | Real data? | Source | Status |
|---------|-----------|--------|--------|
| P10 | YES, actually pulled | CCLE (Broad Institute, `data.broadinstitute.org/ccle/`, no auth): 1,019 expression profiles + 899 RPPA assays | On disk, committed |
| P13 | YES, actually pulled | UniProt REST API (5 functional families x 25 reviewed human sequences, FASTA) | On disk, committed; fetchable via `scripts/fetch_data.py` |
| P15 | No (synthetic harness) | IEDB intended; scripted download returns HTTP 403 (bot-blocked, documented in `DATASET_REGISTER.md` + `project_15/report/p15_report.md`); fallback = NetMHCpan-bundled epitope dataset (MIT-licensed) | Not executed; `scripts/download_iedb.py` exists but is "not runnable here" |
| P08 | No (synthetic baseline) | GDC (TCGA copy-number) intended; GDC filtered `files` API returns 400/500 and access level is `controlled`; cBioPortal CNV endpoint 404; FISH-validated ecDNA labels are not bulk-downloadable (documented in `project_08/report/p08_report.md`) | Real-data pull BLOCKED; pipeline loader in place |
| P11 | No | MegaScale (Harvard Dataverse), SKEMPI v2, ProteinGym listed in README/register; not yet ingested | Pending |
| P12 | No | SAbDab / MITLL / AntibodyBench in register; not yet ingested; weights are a documented heuristic placeholder | Pending |
| P14 | No | DUD-E, LIT-PCBA, CASF-2016, PDBbind in register; not yet ingested | Pending |
| P04, P05, P09 | No | Synthetic only, explicitly labeled | Done as scoped |
| P01, P02, P03, P06, P07, P16, P17, P18, P19, P20 | No | Synthetic toy experiments, each labeled "EXPLORATORY ONLY -- not a completed study" | Done as scoped |

---

## 2. Per-project reproducibility cards

### Summary table

| Project | Tier | Install | Test | Run | Data | Expected outputs | Key limit |
|---------|------|---------|------|-----|------|------------------|-----------|
| P01 | Exploratory | root reqs (stdlib) | none documented | `python scripts/exp01_de_novo_transcripts.py` | none (synthetic toy) | stdout | toy assembler, not real RNA-seq |
| P02 | Exploratory | root reqs | none documented | `python scripts/exp02_virtualcell_ood.py` | none (synthetic) | stdout | synthetic stand-in for a foundation model |
| P03 | Exploratory | root reqs | none documented | `python scripts/exp03_longread_isoforms.py` | none (synthetic) | stdout | toy read simulation |
| P04 | Supporting | `project_04/requirements.txt` | `python -m pytest tests/ -q` (6 tests) | `python -c "import sys; sys.path.insert(0,'src'); core=__import__('core'); core.demo()"` (documented in `report/p04_report.md`) | none (synthetic, seed 42, n=400) | stdout (CIR ~0.145, ECE ~0.173 on the synthetic set) | not yet validated on real annotation outputs |
| P05 | Supporting | `project_05/requirements.txt` | `python -m pytest tests/ -q` (8 tests) | none documented beyond tests | none (synthetic) | stdout | acquisition score depends on calibrated uncertainty |
| P06 | Exploratory | root reqs | none documented | `python scripts/exp06_context_vulnerability.py` | none (synthetic) | stdout | synthetic context gate |
| P07 | Exploratory | root reqs | none documented | `python scripts/exp07_escape_routes.py` | none (synthetic) | stdout | toy Markov landscape |
| P08 | Flagship | root reqs (no own reqs file) | NO test files (the `tests/` dir is empty) | `python src/ecdna_pipeline.py` + `python scripts/make_p08_figures.py` (documented in `report/p08_report.md`) | synthetic baseline; real GDC pull blocked | `results/cc08_figs/fig1_feature_sep.png`; synthetic AUROC 0.993 (pipeline sanity, NOT a real-ecDNA claim) | GDC controlled-access + no bulk FISH labels |
| P09 | Supporting | `project_09/requirements.txt` | `python -m pytest tests/ -q` (6 tests) | none documented beyond tests | none (synthetic, seed 0) | stdout (planted-relationship recovery R^2 ~0.975) | planted driver, not a spatial-omics result |
| P10 | Flagship | root reqs (no own reqs file) | `python -m pytest tests/test_state_transitions.py -q` (synthetic) | `python scripts/run_ccle_landscape.py` | REAL CCLE (Broad, no-auth), on disk | `results/ccle_landscape/{regulator_state_scores.csv, top_marker_genes.csv, landscape_summary.json, figures/fig1_state_pca.png, fig2_regulator_heat.png}` | cross-section only; SOX10 proxy skipped (no RPPA assay); transition machinery not run on a real pair |
| P11 | Supporting | `project_11/requirements.txt` | `python -m pytest tests/ -q` (7 tests) | none documented (pymoo absent; no run command given) | none yet (MegaScale/SKEMPI/ProteinGym pending) | `results/` tree exists but is empty (no artifacts committed) | pymoo not installed -- NSGA-II runner only test-fails gracefully; no real optimisation executed |
| P12 | Supporting | `project_12/requirements.txt` | `python -m pytest tests/ -q` (5 tests) | none documented beyond tests | none (SAbDab pending) | `results/` tree exists but is empty | heuristic placeholder prior, not fitted to data |
| P13 | Flagship | `project_13/requirements.txt` (adds fair-esm>=2.0; `environment.yml` is an alternative) | `python -m pytest tests/ -q` (12 tests: `test_core.py` + `test_failure_analysis.py`) | `python scripts/fetch_data.py` (optional, files committed) -> `python scripts/run_esm2_pilot.py` -> `python scripts/make_pilot_figures.py` | REAL UniProt FASTA (committed) + ESM-2 650M weights (~2.6 GB, cached by fair-esm on first run) | `results/pilot_esm2/` (mean-embedding .npy per family, ids, `pilot_summary.json`, `config.json`); `results/figures/fig{1,2,3}_*.png`; `results/esm2_pilot/experiment.log` | CPU-only ESM-2; 125-seq smoke sample; k-mer OOD proxy found degenerate (documented negative result) -> MMseqs2 path pending |
| P14 | Supporting | `project_14/requirements.txt` | `python -m pytest tests/ -q` (4 tests) | none documented beyond tests | none (DUD-E/PDBbind pending) | `results/` tree exists but is empty | all synthetic; ECE bug (unweighted bins) found and fixed |
| P15 | Flagship | `project_15/requirements.txt` | `python -m pytest tests/test_benchmark.py -q` (PASS, synthetic) | quick LOAFO on a toy table, inline snippet documented in `report/p15_report.md` section 7 | synthetic; IEDB blocked (403), NetMHCpan fallback not executed | `results/` tree exists but is empty; report only | no real predictor wrapped yet (.fit/.predict_proba pending); population-freq source not wired |
| P16 | Exploratory | root reqs | none documented | `python scripts/exp16_3d_genome.py` | none (synthetic) | stdout | synthetic contact map |
| P17 | Exploratory | root reqs | none documented | `python scripts/exp17_model_robustness.py` | none (synthetic) | stdout | toy ODE models |
| P18 | Exploratory | root reqs | none documented | `python scripts/exp18_community_stability.py` | none (synthetic) | stdout | toy ODE community |
| P19 | Exploratory | root reqs | none documented | `python scripts/exp19_wastewater_amr.py` | none (synthetic) | stdout | synthetic time series |
| P20 | Exploratory | root reqs | none documented | `python scripts/exp20_population_coding.py` | none (synthetic) | stdout | synthetic linear code |

Per the root `README.md`, the canonical pattern is `cd project_XX && pip
install -r requirements.txt`, `python -m pytest tests/ -q`, then the
documented script. Every run command above is taken verbatim from a project's
`report/*.md` or a script's docstring; if a cell says "none documented", no
run instruction exists in that project.

### P15 documented quick-run snippet (verbatim from `report/p15_report.md`)

```bash
cd project_15
python -m pytest tests/test_benchmark.py -q
python - <<'PY'
import sys; sys.path.insert(0, "src")
from tests.test_benchmark import make_table, LinPredictor
from src.benchmark import curate_benchmark, LOAFOConfig, run_loafo_benchmark, population_bias_analysis
import numpy as np
df = make_table(); cfg = LOAFOConfig(min_family_size=5)
res, agg = run_loafo_benchmark(curate_benchmark(df, cfg), LinPredictor(), cfg, level="class")
print(res[["family","auroc","auprc","f1"]].round(3)); print("pooled AUROC", round(agg["auroc"],3))
PY
```

---

## 3. Leakage-control & statistical reproducibility

Where each project documents its anti-leakage / determinism controls:

- **P15 -- `src/benchmark.py` (LOAFO benchmark)**. Documented anti-leakage
  measures (also in `report/p15_report.md` section 3): peptide-allele dedup
  (a peptide on two alleles must not cross the train/test boundary), time
  split (measurements before `time_cutoff`, default 2020-01-01, are
  train-only), whole-family hold-out (the target allele family is entirely
  excluded from training), and per-fold failure isolation (a failing or
  single-class fold is recorded as NaN, not fatal). `src/core.py`
  `BenchmarkConfig` carries `train_cutoff="2022-01-01"` and `seed=42`.
- **P13 -- `src/failure_analysis.py` OOD splits**.
  `create_ood_splits()` clusters the pool at `cluster_identity_cutoff=0.6`
  (k-mer Jaccard, k=5), declares a test sequence OOD only if its similarity
  to every train representative is below `ood_identity_cutoff=0.3`, and
  surfaces violations instead of silently keeping them.
  `src/core.py` `ExperimentLogger` uses `seed=42`; pilot scripts use
  seed-42 deterministic sampling. MMseqs2-based identity cutoffs are the
  documented next step (k-mer proxy found degenerate on real families --
  `report/pilot_report.md`).
- **P14 -- `src/docking_fp.py`**. `leave_program_out_cv`: GroupKFold over
  docking program so a model cannot memorise program-specific score biases
  (documented target-leakage guard). Calibration is mass-weighted ECE:
  `(1/N) * sum n_b * |meanconf_b - fracpos_b|`; the original unweighted-bin
  ECE bug was caught by the tests and fixed (`report/p14_report.md`).
- **P04 -- `src/core.py`**. CIR (confidently-incorrect rate) and ECE are
  complementary diagnostics; `make_miscalibrated_synthetic(n=400, seed=42)`
  is fully deterministic.
- **P09 -- `src/core.py`**. `make_synthetic_dataset(n=400, seed=0)`; the
  fibroblast-density driver is explicitly labeled as planted.
- **P10**. `StateTransitionAnalyzer(n_states=5, seed=42)`,
  `PCA(random_state=42)`; KMeans landscape fit on the 890
  expression-intersect-RPPA cell lines.
- **P11**. Tests use fixed synthetic fronts; hypervolume checked analytically
  (e.g. single point (0.5,0.5,0.5) vs reference (1,1,1) = 0.125).
- **Exploratory P01/P02/P03/P06-P07/P16-P20**. Every script fixes its RNG
  (`random.seed(42)`, `np.random.default_rng(0)`, etc.), so each stdout run
  is reproducible; they are labeled "EXPLORATORY ONLY" and carry no
  statistical-uncertainty claims.
- **Open items documented, not yet done**: bootstrap uncertainty on P13
  geometry ratios and P10 state-separation ranking; bootstrap CIs on P15
  per-family AUROC.

---

## 4. Reproduction checklist

Ordered, copy-pasteable. From the repo root. The `cd project_XX` lines use
Git-Bash syntax as documented in the root README; on cmd/PowerShell use the
same commands without backslashes.

```bash
# 0. Environment (run once)
cd research_portfolio
pip install -r requirements.txt
# For P13 only (fair-esm pulls PyTorch; CPU build already present):
pip install fair-esm
# A portfolio .gitignore now exists and ignores project_10/data/*. NOTE:
# the 66 MB CCLE file is still git-tracked (added before the .gitignore),
# so run `git rm --cached project_10/data/ccle_expr_tpm.txt.gz project_10/data/ccle_rppa.csv`
# before publishing to fully honor the "large data outside git" rule.

# 1. Flagship P13 (ESM-2 pilot; needs network for first weight download ~2.6 GB)
cd project_13
pip install -r requirements.txt
python -m pytest tests/ -q                  # 12 tests, no weights needed
# Data already committed; re-fetch only if you want fresh UniProt output:
python scripts/fetch_data.py                 # optional, UniProt REST
python scripts/run_esm2_pilot.py             # -> results/pilot_esm2/
python scripts/make_pilot_figures.py         # -> results/figures/
cd ..

# 2. Flagship P10 (CCLE landscape; data already on disk, no network)
cd project_10
python -m pytest tests/test_state_transitions.py -q   # synthetic tests
python scripts/run_ccle_landscape.py                   # -> results/ccle_landscape/
cd ..

# 3. Flagship P15 (synthetic LOAFO harness; no download required)
cd project_15
pip install -r requirements.txt
python -m pytest tests/test_benchmark.py -q   # PASS
# then the inline toy-LOAFO snippet (Section 2)
cd ..

# 4. Flagship P08 (synthetic baseline; real GDC pull is blocked)
cd project_08
python src/ecdna_pipeline.py                  # GDC attempt (logged) + synthetic baseline
python scripts/make_p08_figures.py            # -> results/cc08_figs/
cd ..

# 5. Supporting
cd project_04 && pip install -r requirements.txt && python -m pytest tests/ -q
cd project_05 && pip install -r requirements.txt && python -m pytest tests/ -q
cd project_09 && pip install -r requirements.txt && python -m pytest tests/ -q
cd project_11 && pip install -r requirements.txt && python -m pytest tests/ -q
# P11: optional -- pip install pymoo to make nsga2_run executable (not required for tests)
cd project_12 && pip install -r requirements.txt && python -m pytest tests/ -q
cd project_14 && pip install -r requirements.txt && python -m pytest tests/ -q

# 6. Exploratory / protocol-only (single command each; runs clean, exit 0;
#    clearly labeled "EXPLORATORY ONLY -- not a completed study" in their
#    report/exploration.md)
python project_01/scripts/exp01_de_novo_transcripts.py
python project_02/scripts/exp02_virtualcell_ood.py
python project_03/scripts/exp03_longread_isoforms.py
python project_06/scripts/exp06_context_vulnerability.py
python project_07/scripts/exp07_escape_routes.py
python project_16/scripts/exp16_3d_genome.py
python project_17/scripts/exp17_model_robustness.py
python project_18/scripts/exp18_community_stability.py
python project_19/scripts/exp19_wastewater_amr.py
python project_20/scripts/exp20_population_coding.py
```

Honesty notes for the checklist:
- P11, P12, P14, P04, P05, P09 have no standalone run/figure script
  documented; their deliverable is the tested module + report, so "reproduce"
  = pytest + reading `report/*.md`.
- P15's real-data path (IEDB/NetMHCpan) is NOT executable in this
  environment; the checklist covers the documented synthetic path only.
- P08's checklist entry reproduces the synthetic baseline; the real TCGA
  pull is intentionally left to the "once GDC/open mirror reachable" state
  documented in `project_08/report/p08_report.md`.

---

## 5. Carried-forward caveats (data access)

1. **P08 GDC/TCGA**: filtered GDC `files` API returns 400/500 from this
   environment; TCGA files are `controlled` access; cBioPortal CNV endpoint
   404; FISH-validated ecDNA labels are not bulk-downloadable. All documented
   in `project_08/report/p08_report.md`; nothing faked.
2. **P15 IEDB**: scripted full-database download returns HTTP 403 (bot
   protection, documented in `DATASET_REGISTER.md`). Per-allele TSV via the
   web UI works; pragmatic automated fallback is the NetMHCpan-bundled
   epitope set. Not executed.
3. **P10 CCLE vs DepMap**: DepMap's public API failed DNS in this
   environment; CCLE (Broad, static files, no auth) was the reachable source
   actually used. Longitudinal transition portion remains blocked pending a
   matched drug-response pair.
4. **Git policy exception**: the 66 MB `project_10/data/ccle_expr_tpm.txt.gz`
   and `project_10/data/ccle_rppa.csv` are committed even though the README
   says large raw data stay outside git; no `.gitignore` exists. Fix before
   publishing.
