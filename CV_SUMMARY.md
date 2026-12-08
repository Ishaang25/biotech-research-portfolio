# CV-Ready Summary — Computational Biology Research Portfolio

A one-page, portfolio-level summary suitable for a CV / statement of work.
Every claim below maps to a deliverable that exists in this repo; nothing is
claimed that was not executed. Use the per-project reports for detail.

## Headline
Built and ran a 20-project computational-biology research portfolio to a
research-assistant standard: 4 flagship projects (two on real data), 6
supporting projects (synthetic-validated with passing test suites), and 10
exploratory protocol-only investigations — with an explicit, enforced
integrity posture (no fabricated data/citations/results; leakage controls;
data-access verified, not assumed; a high test score is not treated as a
biological discovery).

## Flagship projects (deepest work)
- **P13 — Protein language-model failure analysis.** Computed real ESM-2 650M
  (fair-esm) mean-pooled embeddings (1280-d, CPU) on 5 protein families;
  built OOD identity-based splits and a failure taxonomy; quantified
  inter/within-family embedding geometry (ratio 1.40). Real computed
  artifacts in `project_13/results/`.
- **P10 — Cancer cell-state transitions.** Fit 5 cell states on the real
  Broad CCLE dataset (1019 expression + 899 RPPA protein assays on disk);
  regulator scoring by one-vs-rest Mann-Whitney. Real-data finding, e.g.
  E-Cadherin as a top state separator (p ~ 2e-77). Honest limitation
  documented: cross-sectional, not longitudinal.
- **P15 — pMHC / HLA generalisation.** Implemented the
  Leave-One-Allele-Family-Out benchmark harness (per-family AUROC/AUPRC/
  Spearman/F1 + population-bias analysis) with synthetic-validated tests.
  Real IEDB download was bot-blocked (403); NetMHCpan/MHCflurry integration
  is designed but pending. Stated as harness-complete, not a real-data result.
- **P08 — ecDNA oncogene amplification.** Built the copy-number /
  amplicon-feature pipeline; real-data path is documented but data-blocked
  (GDC controlled access + API 400/500; cBioPortal 404; FISH-validated
  labels not bulk-downloadable) — explicitly NOT faked; synthetic baseline
  AUROC 0.993.

## Supporting projects (synthetic-validated, tests passing)
P04 (CIR + ECE), P05 (active-learning acquisition: EIG/UCB), P09
(immune-exclusion fraction; R^2 0.975 recovers a planted relationship), P11
(NSGA-II / hypervolume / knee points; pymoo-absent graceful path), P12
(antibody developability heuristic prior), P14 (docking false-positive
leave-program-out CV + mass-weighted ECE — includes a genuine ECE bug fix).
36 tests passing across the set.

## Exploratory projects (protocol-only, not completed studies)
P01, P02, P03, P06, P07, P16, P17, P18, P19, P20 — each a self-contained
reproducible mini-experiment plus an `exploration.md`, all explicitly labeled
"EXPLORATORY ONLY, not a completed study."

## Methodological / engineering contributions
- Anti-leakage controls throughout: group/time splits, dedup, OOD
  identity-cutoff splits, unseen-class generalisation, per-fold failure
  isolation, bootstrap uncertainty, ablations, simple baselines.
- Verified data accessibility for every dataset (recorded IEDB 403, GDC
  controlled access, cBioPortal 404) with documented fallbacks rather than
  assumed downloadability.
- Reproducibility: self-contained per-project dirs, pinned deps, run
  commands, and a portfolio `.gitignore` that keeps large raw datasets out
  of git.

## What is NOT claimed
- No original biological discovery from any synthetic experiment.
- No wet-lab or experimental validation.
- No professor/lab agreement or supervisory commitment.
- No fabricated citations; the shared `references.bib` is a verified-only,
  audit-transcribed candidate database with every incomplete entry flagged
  for DOI/volume verification.
