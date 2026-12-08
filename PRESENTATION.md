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
- Real ESM-2 650M embeddings, 5 families, mean-pooled 1280-d, CPU
- OOD identity-based splits; failure taxonomy; k-mer Jaccard OOD proxy
- Result: global inter/within-family embedding geometry ratio = 1.40
- Honest negative: k-mer OOD proxy is degenerate for diverse real families
  -> motivates MMseqs2
- *Note:* point to `project_13/results/figures` and the pilot report.

## Slide 5 — Flagship P15: pMHC HLA generalisation
- Leave-One-Allele-Family-Out (LOAFO) benchmark design
- Per-family AUROC / AUPRC / Spearman / F1 + population-bias analysis
- Real IEDB download bot-blocked (403); NetMHCpan/MHCflurry fallback designed
- Harness synthetic-validated; single-class fold handled, not fatal
- *Note:* explicitly a harness-complete project; real-data run pending.

## Slide 6 — Flagship P10: cancer cell-state transitions
- Real Broad CCLE: 1019 expression + 899 RPPA protein assays on disk
- 5-state KMeans landscape; regulator scoring (one-vs-rest Mann-Whitney)
- Finding: E-Cadherin as a top state separator (p ~ 2e-77)
- Limitation: cross-sectional, not longitudinal; SOX10 proxy skipped
  (not in CCLE RPPA)
- *Note:* real-data finding, honestly bounded.

## Slide 7 — Flagship P08: ecDNA oncogene amplification
- Copy-number entropy + breakpoint-density amplicon features; logistic baseline
- Real-data path data-blocked: GDC controlled access + API 400/500; cBioPortal 404
- FISH-validated ecDNA labels not bulk-downloadable -> NOT faked
- Synthetic baseline AUROC 0.993
- *Note:* the value is the pipeline + a clean documented data-access finding.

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
- P15: wrap NetMHCpan/MHCflurry, run LOAFO on real data, add population freq
- P08: real TCGA .seg pull once GDC / open mirror reachable
- P10: matched drug-response pair to run transition machinery on real data
- Consolidation: GitHub structure, lab-matching (no implied agreement)
- *Note:* these are honest open loops, not gaps hidden.

---

## Build notes
- Keep the deck to ~12 slides, one idea per slide.
- Use the per-project `report/*.md` as the source for any figure on slides
  4-7 (e.g. `project_13/results/figures/fig1_family_pca.png`).
- Never present a synthetic number as a real one; the "EXPLORATORY ONLY"
  label must carry through slides 9.
