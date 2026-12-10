# FINAL PORTFOLIO STATUS — one-page record, 20 projects

Snapshot 2026-12-09 (post-audit state; the real-data unblock was
2026-07-16 and the audit-driven corrections 2026-12-09). One status
record per project: what was actually executed, real-data vs synthetic,
the key numbers, and the honest open item. Cross-referenced to
`WORK_COMPLETION_AUDIT.md` (the audit-first record + correction log),
`MASTER_PLAN.md` (the live checklist), and each project's `report/`. No
result listed here is unverified; every number maps to an on-disk
artifact in `project_XX/results/`.

Tiers (kept, not downgraded): **4 flagship, 6 supporting, 10
exploratory.** Flagship = deepest work, at least one real-data result;
supporting = synthetic-validated with a passing test suite; exploratory =
self-contained protocol-only mini-experiment, explicitly *not* a
completed study.

---

## Flagship projects

### P13 — pLM failure analysis (91/100)
- **Real-data result (executed).** ESM-2 650M mean-pooled embeddings on
  125 real UniProt sequences (5 families × 25). OOD-detection AUC 0.817
  [0.775, 0.858]; failure-predictability AUROC 0.875; geometry-ratio
  bootstrap 1.660 [1.549, 1.979].
- **Limits (stated, not hidden).** CPU-only per-sequence; 125-seq smoke
  sample; OOD splits use **Biopython** global-alignment identity (MMseqs2
  binary absent, not faked); no 650M vs 3B ablation. "Why not scaled"
  note added to the pilot report.
- **Open.** MMseqs2 production OOD splits; 650M vs 3B; larger sample.

### P15 — pMHC / HLA generalisation (89/100)
- **Real-data result (executed).** MHCflurry 2.5.37 cross-family
  evaluation of the **pre-trained** model on 71,510 real HLA
  eluted-ligand rows (NetMHCpan-4.0 observed label): pooled AUROC 0.9871
  over 45/52 families.
- **Leakage-controlled result (executed).** From-scratch family-disjoint
  logistic LOAFO (422-d features, leakage guard): pooled AUROC
  **0.8819 [0.8791, 0.8847]**; the 0.987 → 0.882 gap quantifies family
  exposure. Per-family AUROC 0.570–0.999; prevalence 0.045–1.0
  (pooled 0.2995).
- **Kept negative result.** Population-bias check (family AUROC vs
  AF-database frequency): Spearman rho −0.21, p=0.16, n.s.
- **Closings (executed 2026-12-09).** Strict peptide-dedup ablation of
  the from-scratch LOAFO: pooled AUROC **0.8754 [0.8724, 0.8783]** vs 0.8819
  default (cross-family peptide overlap costs ≈0.007; conclusion
  unchanged). Time-split ablation documented as **infeasible from this
  metadata** (no date/assay-id column in any on-disk NetMHCpan-4.0 file;
  not simulated). Rare-allele (<10-example) regime closed as a **dataset
  limitation** (min held-family n_test = 130; that fold cannot be built
  from this source). Claim kept precise: the leakage-controlled result is a
  **family-disjoint logistic baseline, not equivalent to a modern
  pan-allele model.**
- **Open.** IEDB >1M-measurement LOAFO (403-blocked; NetMHCpan-4.0 set is
  the stand-in).

### P10 — cancer cell-state landscape + matched response (85/100)
- **Real-data result (executed).** 5-state KMeans landscape on real
  Broad CCLE (1,019 expr + 899 RPPA, 890 common); regulator scoring by
  one-vs-rest Mann-Whitney (E-Cadherin min p ≈ 2e-77). Internal-
  consistency check (recovers known biology), not a new circuit.
- **Matched cross-sectional drug-response (executed).** NP24.2009 join on
  cell-line prefix: 458/504 lines, 10,605 rows, 0 duplicate rows. 5,842/
  10,605 rows (0.551) right-censored at the row's own dose ceiling, so
  the all-rows "PD-0325901 spread 1.798" is ceiling-dominated and
  **superseded** by the censor-aware result: Mann-Whitney one-vs-rest on
  uncensored IC50 + Benjamini-Hochberg FDR + rank-biserial → 120
  contrasts tested, 14 skipped (too few uncensored), **46/106 valid
  contrasts FDR-significant**; PD-0325901 uncensored state medians S0
  −0.33 … S4 −1.32.
- **Limits (stated).** Matched **cross-section, NOT a longitudinal
  transition**; SOX10 proxy honestly skipped (no CCLE RPPA assay);
  ENSG marker symbols unmapped (no GTF/gene-symbol source on disk;
  precise versioned-source data requirement written in the report).
  Primary figure `fig_drug_state.png` is the **censor-aware** heatmap
  (uncensored medians; FDR-significant cells boxed); the all-rows
  figure survives only at
  `archived/fig_drug_state_ALLROWS_SUPERSEDED.png`.
- **Open.** A genuine longitudinal baseline/treated pair; symbol mapping.

### P08 — ecDNA amplicon feature extraction (83/100)
- **Real-data result (executed).** Feature extraction on 2,257 real
  TCGA-BRCA GDC ASCAT 7-column `.seg` files. Sample-level (grouped by
  embedded GDC aliquot UUID): **1,214 samples** (1,043 two-file
  ascat2+ascat3 pairs, 171 single-file); **1,188/1,214 (97.9%) carry ≥1
  candidate amplicon** (CN≥4 & size≥100kb), 138,420 sample-level
  amplicons (file-level 140,865 kept for audit).
- **Assembly resolved from the data as GRCh38** (per-chrom max End fits
  GRCh38, exceeds GRCh37; 0 out-of-range rows). The audit's earlier
  "chr13 >52M impossible" flag was a **false positive, retracted** — the
  GRCh38 ONCOGENES reference list is same-assembly, valid.
- **CN scale verified.** `Copy_Number == Major + Minor` on 342,778/
  342,778 allelic rows.
- **Limit (stated).** No FISH-validated ecDNA labels → `is_ecdna=None`
  for every real amplicon and **no real-data labeled AUROC is claimed.**
  Synthetic baseline AUROC 0.993 is the only labeled reference (pipeline
  sanity, not a detector claim). A precise FISH-label data-access
  protocol (UUID-keyed stratified split, AUROC + bootstrap CI) is
  written.
- **Open.** FISH/long-read label curation; structural BFB/circularity
  features; gradient-boosting baseline; cross-cancer generalisation.

---

## Supporting projects (synthetic-validated, passing tests)

- **P04 — CIR + ECE** (85). Confidently-incorrect rate + expected
  calibration error; 6 passing tests; deterministic synthetic
  (n=400, seed 42). Not validated on real annotation outputs.
- **P05 — Active-learning selection** (85). EIG/UCB acquisition; 8
  passing tests; synthetic; the score depends on calibrated uncertainty.
- **P09 — Tumour immune-exclusion fraction** (82). Planted-relationship
  recovery R² ≈ 0.975; 6 passing tests; synthetic, seed 0. A planted
  driver, not a spatial-omics result.
- **P11 — Multi-objective mutation optimisation** (84). NSGA-II /
  hypervolume / knee verified analytically (7 tests); **pymoo absent**,
  so no optimisation run executed — the runner fails gracefully, no
  faked Pareto.
- **P12 — Antibody developability prior** (85). Feature extraction +
  documented heuristic, 5 passing tests; weights **not** fitted to data
  (a stated placeholder, not a trained prior).
- **P14 — Docking false positives** (82). Leave-program-out CV +
  mass-weighted ECE; 4 passing tests; includes a genuine ECE bug fix
  (unweighted → mass-weighted bins, caught by tests).

---

## Exploratory projects (protocol-only, not completed studies)

Each is a self-contained, reproducible mini-experiment plus an
`exploration.md`, labeled **"EXPLORATORY ONLY — not a completed study"**
in its own report; nothing here is a validated finding.

- **P01 — scRNA de-novo transcripts.** Synthetic toy assembler; no real
  RNA-seq; recall/precision numbers must not be cited as real results.
- **P02 — Virtual-cell OOD.** Synthetic stand-in for a foundation model
  (runner-up slot, demoted to keep 4+6+10 = 20).
- **P03 — Long-read isoforms.** Synthetic read simulation.
- **P06 — Cancer drug resistance.** Synthetic; no real drug-response
  labels.
- **P07 — Cancer escape routes.** Toy Markov landscape; honest negative
  (route metric reveals a degenerate readout).
- **P16 — 3D genome organisation.** Synthetic contact map.
- **P17 — Metabolic-model robustness.** Toy ODE models.
- **P18 — Microbial communities.** Toy ODE community; stability
  boundary vs architecture.
- **P19 — Wastewater AMR.** Synthetic time series.
- **P20 — Neural population coding.** Synthetic linear code; robustness
  scales with redundancy.

---

## Portfolio-level ground rules (applied to every record above)

- **No synthetic result is called "real", "validated", or a "biological
  discovery".** Real-data claims name the exact source, sample size,
  split, metric, seed, software version, and artifact.
- **Data-access is verified, not assumed** (IEDB 403, GDC controlled
  access / API 500, cBioPortal 404, FISH labels not bulk-downloadable —
  all recorded with the fallback that was actually used).
- **Limitations are stated, never downgraded** (leakage gap in P15,
  cross-section-not-transition in P10, no labeled AUROC in P08, pilot
  scale in P13).
- **No fabricated dataset, citation, benchmark, test result, or figure.**
- **Large raw data stay outside git** (`.gitignore` at the repo root;
  verified via `git ls-files`).

## Whole-repo test status

Timestamped log: `results/test_suite_20261210_113259.log` (runner:
`python scripts/run_all_tests.py` from the portfolio root, 2026-12-10;
re-run after the P15 strict-dedup ablation and the P10 censor-aware
figure; earlier snapshots `results/test_suite_20261210_110107.log` and
`results/test_suite_20261209_221626.log` kept in history with identical
totals).
Result: **20 projects — 10 passed, 10 exploratory skipped (no test
suites by design), 0 failed; 103 tests passed + 1 documented skip
(NetMHCpan REST TLS-blocked).** Per suite: P04 6, P05 8, P08 13, P09 6,
P10 10, P11 7, P12 5, P13 20, P14 4, P15 24 (+1 skip).

## Open items across the portfolio (honest, not hidden)

1. P15 IEDB >1M-measurement LOAFO (403-blocked). The <10-example
   rare-allele regime (dataset limitation), the strict peptide-dedup
   ablation (executed: 0.8754), and the time-split infeasibility note are
   now closed (QC pass 2026-12-09).
2. P08 FISH/long-read label curation (closes the only P08 gap).
3. P10 longitudinal transition pair + marker-gene symbol mapping.
4. P13 MMseqs2 production OOD splits + 650M vs 3B + larger sample.
5. P10 CCLE/DepMap drug files: `git rm --cached` is **NOT needed** —
   verified 2026-07-16 via `git ls-files` that no raw data file under
   `project_10/data/` is git-tracked, and the root `.gitignore` covers
   them. The single pending user decision is P08 FISH/long-read label
   access (the one external dependency that would close P08's labeled
   result).
