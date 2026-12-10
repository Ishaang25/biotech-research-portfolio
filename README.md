# Computational Biology Research Portfolio

A portfolio of 20 computational-biology research projects, built to a
research-assistant standard: each has a novelty audit, a score, and (for the
flagships) an executable pipeline with synthetic-validated tests, figures
generated from computed artifacts, and an honest report.

## How to read this

| File / folder | What it is |
|---------------|------------|
| `NOVELTY_OVERVIEW.md` | Final 20-project ranking + flagship-selection rationale |
| `MASTER_PLAN.md` | Phase A–E progress checklist (the live status board) |
| `FINAL_QC_AUDIT.md` | Pre-change QC gate: line-referenced defect inventory |
| `REPORT_milestone1.md` | **Dated historical snapshot** (early Phase B build point) — not a live status doc |
| `REPORT_phaseB.md` | **Dated historical snapshot** (Phase B milestone) — not a live status doc |
| `REPORT_master_overview.md` | Consolidated overview of all 20 projects (post-unblock claims) |
| `WORK_COMPLETION_AUDIT.md` | Audit-first record: verified vs synthetic vs inferred vs blocked; correction log |
| `DATASET_REGISTER.md` | Every dataset, with verified accessibility (incl. the IEDB/GDC 403/controlled-access findings) |
| `LAB_MAPPING.md` | Professor/lab directory for the protein-AI cluster |
| `project_01/` … `project_20/` | One directory per project (two-digit names, consistent) |

## The four flagships

- **P13** — protein-language-model failure analysis (real ESM-2 650M
  embeddings on 125 UniProt sequences; OOD-detection AUC 0.817,
  failure-predictability AUROC 0.875; "why not scaled" limits stated)
- **P15** — pMHC / HLA generalisation (MHCflurry cross-family evaluation
  of the pre-trained model on 71,510 real HLA eluted-ligand rows, pooled
  AUROC 0.9871; leakage-controlled from-scratch LOAFO, pooled AUROC
  0.8819 [0.8791, 0.8847])
- **P10** — cancer cell-state landscape (real CCLE expression + RPPA;
  matched cross-sectional drug-response join, censor-aware BH-FDR; NOT a
  longitudinal transition, stated in every artifact)
- **P08** — ecDNA amplicon feature extraction (2,257 real TCGA-BRCA
  ASCAT `.seg` files; 1,214 samples, GRCh38 resolved from the data; no
  FISH labels -> no real-data labeled AUROC claimed; data-access protocol
  documented)

Each lives in `project_XX/` with `novelty_audit.md`, `scoring.md`, `src/`,
`tests/`, `report/`, and `results/` (where the computed artifacts are).

## Integrity ground rules applied throughout

- **No fabricated data, citations, or "real" results.** Anything on synthetic
  data is labeled synthetic; anything on real data states exactly which source
  and that it was actually pulled.
- **Data-access is verified, not assumed.** IEDB (403, bot-blocked), GDC
  (controlled access + API errors) and FISH-validated ecDNA labels (not
  bulk-downloadable) are documented with fallbacks, not papered over.
- **Leakage controls** (group/time-based splits, dedup, unseen-class
  generalisation, statistical uncertainty) are called out per project.
- A high test score alone is **not** treated as biological discovery.

## Reproduce

```bash
# each project is self-contained:
cd project_XX && pip install -r requirements.txt
python -m pytest tests/ -q          # unit tests
python scripts/<demo>.py           # the documented demo / figure pipeline
```

Large raw datasets are kept **outside** Git (downloaded to `project_XX/data/`
on demand, not committed).
