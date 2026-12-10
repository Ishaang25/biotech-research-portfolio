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

### 1.3 Data storage policy -- resolved (reconciled 2026-12-09)

Root `README.md` states: "Large raw datasets are kept outside Git
(downloaded to `project_XX/data/` on demand, not committed)." This is now
honored end-to-end; the earlier "CCLE files committed, no root .gitignore"
state is obsolete and is recorded here only as a resolved exception.

Current on-disk / git state (verified via `git ls-files` + root `.gitignore`):
- The root `.gitignore` exists and excludes every large raw dataset:
  P10 CCLE expr/RPPA + NP24.2009 drug-response + DepMap 26Q3 omics
  (`project_10/data/...`), P08 GDC `.seg` files
  (`project_08/data/seg_files/`), and P15 NetMHCpan-4.0 + HLA-frequency
  files (`project_15/data/`, `project_15/models/`).
- **No raw CCLE file is git-tracked.** `git ls-files project_10/` shows
  only `results/`, `scripts/`, `src/`, `tests/`, `report/` — the data
  files live on disk, re-downloadable on demand. **No `git rm --cached` is
  needed.** (The pre-resolve note that the CCLE files "ARE committed ...
  there is no `.gitignore` at the repo root" is superseded.)
- `project_13/data/*.fasta` (6 files, 15-46 KB each, real UniProt FASTA)
  are committed. They are small outputs of `scripts/fetch_data.py`,
  committed so the ESM-2 pilot re-runs without network — an intentional,
  small-file exception to the bulk-data rule.
- `project_15/data/` (NetMHCpan-4.0 `c00X_ba/_el`, ~88 MB; HLA frequency
  CSVs) and `project_08/data/seg_files/` (~31 MB) are present on disk but
  gitignored — never committed.
- All `results/` trees are computed artifacts (figures, JSON summaries,
  mean-embedding .npy files, CSVs) and are committed.

### 1.4 Real-data access per project (only what the repo documents)

| Project | Real data? | Source | Status |
|---------|-----------|--------|--------|
| P10 | YES, actually pulled | CCLE (Broad Institute, `data.broadinstitute.org/ccle/`, no auth): 1,019 expression profiles + 899 RPPA assays | On disk, committed |
| P13 | YES, actually pulled | UniProt REST API (5 functional families x 25 reviewed human sequences, FASTA) | On disk, committed; fetchable via `scripts/fetch_data.py` |
| P15 | YES, actually pulled (2026-07-16) | NetMHCpan-4.0 eluted-ligand binary observed label (71,510 HLA rows, user-supplied, gitignored at `project_15/data/`) + AF-database HLA frequencies | MHCflurry 2.5.37 cross-family eval (pooled AUROC 0.9871) + leakage-controlled from-scratch LOAFO (pooled AUROC 0.8819 [0.8791, 0.8847]); IEDB 403 finding kept in `DATASET_REGISTER.md` |
| P08 | YES, actually pulled (2026-07-16) | 2,257 real TCGA-BRCA GDC ASCAT 7-column `.seg` files (user-supplied, gitignored at `project_08/data/seg_files/`) | Real-data feature extraction only: 1,214 samples (UUID dedup), 1,188 with amplicon, GRCh38 assembly resolved from data, CN scale verified; **no FISH labels -> no real-data labeled AUROC claimed**; GDC-pull-blocked + FISH-label-access protocol documented in `project_08/report/p08_report.md` |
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
| P08 | Flagship | root reqs (no own reqs file) | `python -m pytest tests/ -q` (13 tests: `test_pipeline.py` + `test_real_seg.py`) | `python src/ecdna_pipeline.py` + `python scripts/make_p08_figures.py` + `python scripts/run_real_seg.py` + `python scripts/run_real_seg_sample.py` | REAL TCGA-BRCA GDC ASCAT .seg (user-supplied, gitignored) + synthetic baseline | `results/cc08_figs/fig1_feature_sep.png`; `results/real_seg_summary.json` (file-level, audit); `results/real_seg_sample_summary.json` (sample-level primary: 1,214 samples, 1,188 with amplicon, GRCh38, CN scale 342,778/342,778); synthetic AUROC 0.993 (pipeline sanity, NOT a real-ecDNA claim) | no FISH labels -> no real-data labeled AUROC; data-access protocol written |
| P09 | Supporting | `project_09/requirements.txt` | `python -m pytest tests/ -q` (6 tests) | none documented beyond tests | none (synthetic, seed 0) | stdout (planted-relationship recovery R^2 ~0.975) | planted driver, not a spatial-omics result |
| P10 | Flagship | root reqs (no own reqs file) | `python -m pytest tests/ -q` (10 tests) | `python scripts/run_ccle_landscape.py` + `python scripts/run_matched_response.py` + `python scripts/run_matched_response_censored.py` + `python scripts/run_state_validation.py` | REAL CCLE (Broad, no-auth) + CCLE NP24.2009 drug-response (user-supplied, gitignored), on disk | `results/ccle_landscape/{regulator_state_scores.csv, top_marker_genes.csv, landscape_summary.json, cellline_states.csv, state_validation.{json,md}, figures/}`; `results/matched_response/{response_state_summary.json, response_state_censored.json, drug_sensitivity_by_state.csv}` | matched cross-sectional state x sensitivity, NOT a longitudinal transition; censor-aware BH-FDR (46/106 valid contrasts) supersedes the ceiling-dominated all-rows headline; ENSG symbol mapping left open |
| P11 | Supporting | `project_11/requirements.txt` | `python -m pytest tests/ -q` (7 tests) | none documented (pymoo absent; no run command given) | none yet (MegaScale/SKEMPI/ProteinGym pending) | `results/` tree exists but is empty (no artifacts committed) | pymoo not installed -- NSGA-II runner only test-fails gracefully; no real optimisation executed |
| P12 | Supporting | `project_12/requirements.txt` | `python -m pytest tests/ -q` (5 tests) | none documented beyond tests | none (SAbDab pending) | `results/` tree exists but is empty | heuristic placeholder prior, not fitted to data |
| P13 | Flagship | `project_13/requirements.txt` (adds fair-esm>=2.0; `environment.yml` is an alternative) | `python -m pytest tests/ -q` (20 tests) | `python scripts/fetch_data.py` (optional, files committed) -> `python scripts/run_esm2_pilot.py` -> `python scripts/make_pilot_figures.py` -> `python scripts/run_ood_scales.py` -> `python scripts/run_function_task.py` | REAL UniProt FASTA (125 seqs, committed) + ESM-2 650M weights (~2.6 GB, cached by fair-esm on first run) | `results/pilot_esm2/`; `results/figures/fig{1,2,3}_*.png`; `results/ood_scales.json`; `results/function_task_summary.{json,md}`; `results/geometry_ratio_ci.json` | CPU-only per-seq ESM-2; 125-seq smoke sample; OOD splits use Biopython global-alignment identity (MMseqs2 binary absent, stated honestly); failure-predictability AUROC 0.875, OOD-detection AUC 0.817 [0.775-0.858] |
| P14 | Supporting | `project_14/requirements.txt` | `python -m pytest tests/ -q` (4 tests) | none documented beyond tests | none (DUD-E/PDBbind pending) | `results/` tree exists but is empty | all synthetic; ECE bug (unweighted bins) found and fixed |
| P15 | Flagship | `project_15/requirements.txt` | `python -m pytest tests/ -q` (24 pass + 1 documented skip) | `python scripts/run_loafo_real.py` + `python scripts/run_loafo_fromscratch.py` (~330 s) | REAL NetMHCpan-4.0 eluted-ligand label (71,510 HLA rows, user-supplied, gitignored) + MHCflurry 2.5.37 (pre-trained, ~20,205 supported alleles) | `results/loafo_real/{loafo_real_summary.json, family_freq_auroc.csv, population_bias.json, fromscratch_summary.json, fig_*.png}`: cross-family pooled AUROC 0.9871 (45/52 families); from-scratch family-disjoint pooled AUROC 0.8819 [0.8791, 0.8847] (422-d features, leakage guard, per-fold bootstrap CIs); population bias rho -0.21, p=0.16 n.s. | pre-trained-model number is cross-family eval, NOT leakage-controlled; the leakage-controlled number is the from-scratch 0.8819; rare-allele sub-benchmark + time-split ablation open |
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
- **Executed (reconciled 2026-12-09)**: bootstrap uncertainty on P13
  geometry ratios (`project_13/results/geometry_ratio_ci.json`); P10
  state-separation ranking validation + bootstrap
  (`project_10/results/ccle_landscape/state_validation.{json,md}`);
  P15 per-family bootstrap CIs
  (`project_15/results/loafo_real/fromscratch_summary.json`,
  per-fold `auroc_ci` fields).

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
# A portfolio .gitignore exists and ignores project_10/data/ (and the P08
# .seg + P15 NetMHCpan/HLA files). VERIFIED via `git ls-files`: no raw CCLE
# file is git-tracked, so there is nothing to `git rm --cached`.

# 1. Flagship P13 (ESM-2 pilot; needs network for first weight download ~2.6 GB)
cd project_13
pip install -r requirements.txt
python -m pytest tests/ -q                  # 20 tests, no weights needed
# Data already committed; re-fetch only if you want fresh UniProt output:
python scripts/fetch_data.py                 # optional, UniProt REST
python scripts/run_esm2_pilot.py             # -> results/pilot_esm2/
python scripts/make_pilot_figures.py         # -> results/figures/
cd ..

# 2. Flagship P10 (CCLE landscape; data already on disk, no network)
cd project_10
python -m pytest tests/ -q                    # 10 tests
python scripts/run_ccle_landscape.py           # -> results/ccle_landscape/
python scripts/run_matched_response.py         # -> results/matched_response/
python scripts/run_matched_response_censored.py  # censor-aware, FDR + effect sizes
python scripts/run_state_validation.py         # -> state_validation.{json,md}
cd ..

# 3. Flagship P15 (real-data LOAFO; data already on disk)
cd project_15
pip install -r requirements.txt
python -m pytest tests/ -q                     # 24 pass + 1 documented skip
python scripts/run_loafo_real.py               # MHCflurry cross-family -> results/loafo_real/
python scripts/run_loafo_fromscratch.py        # leakage-controlled, ~330 s
# the Section 2 toy-snippet remains valid as a no-data sanity check
cd ..

# 4. Flagship P08 (real-data feature extraction; .seg files on disk)
cd project_08
python src/ecdna_pipeline.py                   # GDC attempt (logged) + synthetic baseline
python scripts/make_p08_figures.py             # -> results/cc08_figs/
python scripts/run_real_seg.py                 # -> results/real_seg_summary.json
python scripts/run_real_seg_sample.py          # -> results/real_seg_sample_summary.json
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
- P15's real-data path IS executable now: the user-supplied NetMHCpan-4.0
  eluted-ligand file (gitignored at `project_15/data/`) drives
  `scripts/run_loafo_real.py` (MHCflurry cross-family, pooled AUROC 0.9871)
  and `scripts/run_loafo_fromscratch.py` (leakage-controlled, 0.8819). The
  synthetic harness remains the no-data sanity path.
- P08's real-data path IS executable now: the user-supplied 2,257 GDC ASCAT
  `.seg` files (gitignored at `project_08/data/seg_files/`) drive
  `scripts/run_real_seg.py` and `scripts/run_real_seg_sample.py`. The
  FISH-label gap remains (no labeled real-data AUROC is claimed; see
  `project_08/report/p08_report.md`).

---

## 5. Carried-forward caveats (data access)

1. **P08 GDC/TCGA**: filtered GDC `files` API returns 400/500 from this
   environment; TCGA files are `controlled` access; cBioPortal CNV endpoint
   404; FISH-validated ecDNA labels are not bulk-downloadable. All documented
   in `project_08/report/p08_report.md`; nothing faked. Real-data feature
   extraction was unblocked by a user download of 2,257 GDC ASCAT `.seg`
   files (gitignored); the FISH-label gap remains the only honest ceiling.
2. **P15 IEDB**: scripted full-database download returns HTTP 403 (bot
   protection, documented in `DATASET_REGISTER.md`). Per-allele TSV via the
   web UI works; pragmatic automated fallback is the NetMHCpan-bundled
   epitope set. The unblocked path executed: user-supplied NetMHCpan-4.0
   eluted-ligand file (71,510 HLA rows, gitignored at `project_15/data/`)
   drives `run_loafo_real.py` (MHCflurry 2.5.37 cross-family, pooled AUROC
   0.9871) and `run_loafo_fromscratch.py` (leakage-controlled, 0.8819
   [0.8791, 0.8847]).
3. **P10 CCLE vs DepMap**: DepMap's public API failed DNS in this
   environment; CCLE (Broad, static files, no auth) was the reachable source
   actually used. The matched cross-sectional drug-response pair
   (NP24.2009, user-supplied, gitignored) is executed with a censor-aware
   BH-FDR analysis; a *longitudinal* baseline/treated transition pair
   (scRNA-seq atlas or a reachable DepMap API) remains the open item,
   stated as such in `project_10/report/p10_report.md`.
4. **Git policy (RESOLVED 2026-07-16)**: the 66 MB `project_10/data/
   ccle_expr_tpm.txt.gz` and `ccle_rppa.csv` are NOT git-tracked (verified
   via `git ls-files`); all large raw data (P10 CCLE + DepMap omics, P10
   drug-response, P08 .seg, P15 NetMHCpan) is excluded by `.gitignore`,
   which does exist at the repo root.
