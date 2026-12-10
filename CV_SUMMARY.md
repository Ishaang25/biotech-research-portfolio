# CV-Ready Summary — Computational Biology Research Portfolio

A one-page, portfolio-level summary suitable for a CV / statement of work.
Every claim below maps to a deliverable that exists in this repo; nothing is
claimed that was not executed. Use the per-project reports for detail.

## Headline
Built and ran a 20-project computational-biology research portfolio to a
research-assistant standard: 4 flagship projects (three with executed
real-data results, one a real-data pilot), 6 supporting projects
(synthetic-validated with passing test suites), and 10 exploratory
protocol-only investigations — with an explicit, enforced integrity
posture (no fabricated data/citations/results; leakage controls;
data-access verified, not assumed; a high test score is not treated as a
biological discovery).

## Flagship projects (deepest work)
- **P13 — Protein language-model failure analysis.** Computed real ESM-2 650M
  (fair-esm) mean-pooled embeddings (1280-d, CPU) on 125 UniProt sequences
  (5 families); OOD-detection AUC 0.817 [0.775–0.858], failure-predictability
  AUROC 0.875; bootstrap CIs on geometry ratios (1.660 [1.549, 1.979]).
  OOD splits use Biopython global-alignment identity (MMseqs2 binary
  absent, stated); "why not scaled" limits explicit in the pilot report.
  Real computed artifacts in `project_13/results/`.
- **P10 — Cancer cell-state landscape.** Fit 5 cell states on the real
  Broad CCLE dataset (1019 expression + 899 RPPA protein assays on disk);
  regulator scoring by one-vs-rest Mann-Whitney. Real-data finding, e.g.
  E-Cadherin as a top state separator (p ~ 2e-77). **Matched
  cross-sectional** drug-response join (NP24.2009, 458/504 lines,
  10,605 rows) with a censor-aware analysis: 5,842/10,605 rows
  right-censored, Mann-Whitney one-vs-rest + Benjamini-Hochberg FDR +
  rank-biserial effect sizes -> 46 of 106 valid contrasts
  FDR-significant; the ceiling-dominated all-rows headline is explicitly
  superseded. NOT a longitudinal transition (stated in every artifact);
  SOX10 proxy honestly skipped (no CCLE RPPA assay); ENSG symbol mapping
  left open.
- **P15 — pMHC / HLA generalisation.** Cross-family evaluation of
  MHCflurry 2.5.37 (pre-trained pan Class-I, *not* refit) on **71,510 real
  HLA eluted-ligand rows** (NetMHCpan-4.0 observed label): pooled AUROC
  0.9871 (45/52 families) — labeled a cross-family evaluation of a
  pre-trained model, NOT strict leave-one-allele-family-out generalisation
  (upstream weights likely saw these families). Because of that, I also
  built the **leakage-controlled from-scratch LOAFO** (family-disjoint
  logistic on 422-d peptide features, per-fold held-family assert): pooled
  AUROC 0.8819 [0.8791, 0.8847]; a strict peptide-dedup ablation (0.8754
  [0.8724, 0.8783]) confirms the conclusion; the time split is documented
  as infeasible from this metadata (no date column; not simulated); the
  <10-example rare-allele regime is a dataset limitation (min held-family
  n_test = 130). Population-bias check (family AUROC vs AF-database
  frequency): Spearman rho -0.21, p=0.16, n.s. — a negative result kept,
  not fished. The claim is kept precise: the leakage-controlled result is a
  family-disjoint logistic baseline, not equivalent to a modern pan-allele
  model. The IEDB 403 finding is kept as a record.
- **P08 — ecDNA oncogene amplification.** Extracted copy-number /
  amplicon features from **2,257 real TCGA-BRCA GDC ASCAT `.seg`
  files** (1,214 samples after UUID dedup; 1,188 with a candidate
  amplicon). Assembly resolved from the data as **GRCh38** (correcting an
  earlier false-positive chr13 flag); CN scale verified
  (Copy_Number == Major+Minor on 342,778/342,778 rows). No
  FISH-validated ecDNA labels are available, so **no real-data labeled
  AUROC is claimed** — the synthetic baseline (AUROC 0.993, pipeline
  sanity only) remains the labeled reference, and a precise FISH-label
  data-access protocol is written.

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
