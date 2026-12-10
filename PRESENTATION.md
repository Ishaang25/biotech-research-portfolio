# Presentation Outline — Computational Biology Research Portfolio

A 12-slide deck outline. Each slide lists the title, the 3-5 bullet takeaways,
and short speaker notes. Every number below is taken from a real report in this
repo; nothing here is claimed that was not run.

> Deck posture: "here is what was actually executed, what is synthetic vs real,
> and what is still open." Honesty over polish.

---

## Slide 1 — Title
- "A 20-project computational-biology research portfolio"
- Flagship / supporting / exploratory tiers; research-assistant standard
- *Note:* set the tone that real-data vs synthetic vs protocol-only is
  labelled throughout, and that a high test score is not a biological discovery.

## Slide 2 — Portfolio map
- 4 flagships: P13, P15, P10, P08
- 6 supporting: P04, P05, P09, P11, P12, P14
- 10 exploratory: P01-P03, P06-P07, P16-P20
- *Note:* one-line for each tier: flagship = deepest (some real data),
  supporting = synthetic-validated with passing tests, exploratory =
  protocol-only mini-experiments.

## Slide 3 — Integrity ground rules
- No fabricated data / citations / results
- Data-access verified, not assumed (IEDB 403, GDC controlled access, cBioPortal 404)
- Leakage controls: group/time splits, dedup, OOD identity cutoffs, per-fold isolation
- Correlation is not causation; synthetic results are labeled synthetic
- *Note:* this is a feature, not a limitation — it makes the portfolio
  citable and defensible.

## Slide 4 — Flagship P13: pLM failure analysis
- Real ESM-2 650M embeddings, 125 UniProt sequences (5 families),
  mean-pooled 1280-d, CPU
- OOD-detection AUC 0.817 [0.775-0.858]; failure-predictability AUROC 0.875
- OOD splits use Biopython global-alignment identity (MMseqs2 binary
  absent, stated honestly); "why not scaled" limits explicit
- Honest negative: k-mer OOD proxy is degenerate for diverse real families
- *Note:* point to `project_13/results/figures`, `results/ood_scales.json`,
  and the pilot report.

## Slide 5 — Flagship P15: pMHC HLA generalisation
- MHCflurry 2.5.37 cross-family evaluation on 71,510 real HLA
  eluted-ligand rows: pooled AUROC 0.9871 (45/52 families)
- Leakage-controlled from-scratch LOAFO (family-disjoint, 422-d features):
  pooled AUROC 0.8819 [0.8791, 0.8847] -- the gap quantifies family
  exposure; strict peptide-dedup ablation 0.8754 [0.8724, 0.8783]
  (conclusion unchanged)
- Population-bias check: Spearman rho -0.21, p=0.16, n.s. (negative result
  kept, not fished)
- Time split documented infeasible (no date column in the metadata; not
  simulated); <10-example rare-allele regime = dataset limitation
- *Note:* the pre-trained-model number is NOT leakage-controlled; the
  from-scratch number is the controlled one, and it is a logistic
  baseline -- not equivalent to a modern pan-allele model. Stated in
  every artifact.

## Slide 6 — Flagship P10: cancer cell-state landscape + matched response
- Real Broad CCLE: 1019 expression + 899 RPPA protein assays on disk
- 5-state KMeans landscape; regulator scoring (one-vs-rest Mann-Whitney)
- Matched cross-sectional NP24.2009 join (458/504 lines, 10,605 rows),
  censor-aware: 5,842 rows right-censored, BH-FDR + rank-biserial ->
  46/106 valid contrasts significant; ceiling-dominated headline superseded
- Limitation: matched cross-section, NOT a longitudinal transition;
  SOX10 proxy skipped (not in CCLE RPPA); ENSG symbol mapping open
- *Note:* real-data finding, honestly bounded.

## Slide 7 — Flagship P08: ecDNA oncogene amplification
- Feature extraction on 2,257 real TCGA-BRCA GDC ASCAT .seg files:
  1,214 samples (UUID dedup), 1,188 with a candidate amplicon
- Assembly resolved from the data as GRCh38 (earlier false-positive
  chr13 flag retracted); CN scale 342,778/342,778 rows verified
- No FISH-validated labels -> NO real-data labeled AUROC claimed
  (synthetic AUROC 0.993 = pipeline sanity only); data-access protocol
  written
- *Note:* the value is real-data extraction + an honest labeled gap.

## Slide 8 — Supporting projects (synthetic-validated)
- P04 CIR + ECE; P05 active-learning acquisition (EIG/UCB); P09
  immune-exclusion fraction (R^2 0.975); P11 NSGA-II / hypervolume / knee;
  P12 antibody developability prior; P14 docking leave-program-out CV
- 36 tests passing; P14 includes a genuine ECE bug fix (unweighted -> mass-weighted)
- *Note:* one slide, quick tour; each has a report + passing tests.

## Slide 9 — Exploratory projects (protocol-only)
- 10 self-contained mini-experiments, each explicitly "not a completed study"
- Examples: P18 community-stability boundary vs architecture; P20
  population-code robustness scales with redundancy; P07 route metric reveals
  a degenerate readout (an honest negative)
- *Note:* these demonstrate the *method*; real version needs named data.

## Slide 10 — Methodology highlights
- Statistical uncertainty (bootstrap), ablations, simple baselines everywhere
- OOD / unseen-class evaluation, not just in-distribution accuracy
- Per-fold failure isolation so one bad group can't corrupt an aggregate
- *Note:* this is the reusable methodological spine across all 20.

## Slide 11 — Reproducibility & integrity of deliverables
- Per-project dirs: code, tests, reports, figures; pinned deps
- Portfolio `.gitignore` keeps large raw datasets out of git
- `references.bib` is a verified-only, audit-transcribed candidate DB;
  every incomplete entry flagged [VERIFY]
- *Note:* the portfolio is auditable line by line.

## Slide 12 — What's next / open items
- P15: IEDB >1M-measurement LOAFO (403-blocked). Closed this pass:
  strict peptide-dedup ablation (0.8754), time-split infeasibility
  (no date column; not simulated), <10-example rare-allele regime
  (dataset limitation, min held-family n_test = 130)
- P08: FISH/long-read ecDNA labels for the same TCGA-BRCA aliquots
  (UUID-keyed protocol written) -- the single external dependency
  blocking P08's labeled result; structural BFB/circularity features;
  gradient-boosting baseline
- P10: a genuine longitudinal baseline/treated pair (DepMap when its API
  is reachable, or a matched scRNA-seq atlas); ENSG->gene-symbol
  mapping from a versioned, pinned source (data requirement written in
  the report)
- P13: optional scale-up only (pilot finalized): MMseqs2-based OOD
  splits, 650M vs 3B ablation, larger sequence sample
- Consolidation: done -- `FINAL_PORTFOLIO_STATUS.md` one-page status
  records, `FINAL_QC_AUDIT.md` gate, whole-repo timestamped test log
- *Note:* these are honest open loops, not gaps hidden.

---

## Build notes
- Keep the deck to ~12 slides, one idea per slide.
- Use the per-project `report/*.md` as the source for any figure on slides
  4-7 (e.g. `project_13/results/figures/fig1_family_pca.png`).
- Never present a synthetic number as a real one; the "EXPLORATORY ONLY"
  label must carry through slides 9.
