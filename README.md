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
| `REPORT_milestone1.md` | Honest milestone-1 report: what ran, what failed, what's next |
| `REPORT_phaseB.md` | 4-flagship Phase B status + cross-cutting integrity notes |
| `DATASET_REGISTER.md` | Every dataset, with verified accessibility (incl. the IEDB/GDC 403/controlled-access findings) |
| `LAB_MAPPING.md` | Professor/lab directory for the protein-AI cluster |
| `project_01/` … `project_20/` | One directory per project (two-digit names, consistent) |

## The four flagships

- **P13** — protein-language-model failure analysis (real ESM-2 650M embeddings)
- **P15** — pMHC / HLA generalisation (leave-one-allele-family-out benchmark)
- **P10** — cancer cell-state transitions (real CCLE expression + RPPA)
- **P08** — ecDNA amplicon detection (pipeline built; real data blocked, documented)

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
