# NOVELTY_OVERVIEW.md — Portfolio Novelty Summary (Final Phase A)

## Phase A: COMPLETE — 20/20 projects audited

### Final Ranking (normalized /100)

| Rank | Proj | Title | Raw | /100 | Tier |
|:---:|:---:|-------|:---:|:---:|:---:|
| 1 | P13 | pLM Failure Analysis | 91/100 | **91** | FLAGSHIP |
| 2 | P15 | pMHC HLA Generalisation | 89/100 | **89** | FLAGSHIP |
| 3 | P10 | Cancer Cell-State Transitions | 102/120 | **85** | FLAGSHIP |
| 4 | P08 | ecDNA Oncogene Amplification | 100/120 | **83** | FLAGSHIP |
| 5 | P02 | Virtual-cell OOD | 99/120 | 82.5 | Runner-up |
| 6 | P04 | Confidently Incorrect Annotations | 102/120 | 85 | Supporting |
| 7 | P05 | Active Learning Perturbations | 102/120 | 85 | Supporting |
| 8 | P12 | Antibody Developability | 85/100 | 85 | Supporting |
| 9 | P09 | Tumour Immune Exclusion | 98/120 | 82 | Supporting |
| 10 | P11 | Protein Mutation Optimisation | 84/100 | 84 | Supporting |
| 11 | P14 | Docking False Positives | 82/100 | 82 | Supporting |
| 12 | P03 | Long-read Isoforms | 95/120 | 79 | Supporting |
| 13 | P17 | Metabolic Model Robustness | 95/120 | 79 | Supporting |
| 14 | P06 | Cancer Drug Resistance | 93/120 | 78 | Supporting |
| 15 | P16 | 3D Genome Organisation | 93/120 | 78 | Supporting |
| 16 | P07 | Cancer Escape Routes | 91/120 | 76 | Supporting |
| 17 | P01 | scRNA De Novo | 88/120 | 73 | Supporting |
| 18 | P18 | Microbial Communities | 90/120 | 75 | Exploratory |
| 19 | P19 | Wastewater AMR | 89/120 | 74 | Exploratory |
| 20 | P20 | Neural Population Coding | 86/120 | 72 | Exploratory |

### Selection Rationale (evidence-based, not preference)

**Flagships (4):**
1. P13 — Highest absolute score (91). Novelty in evaluation design (cross-architecture failure taxonomy), all data free, tools mature (fair-esm, ProteinGym).
2. P15 — 89. Leave-one-allele-family-out protocol is a genuinely new evaluation design with a strong equity/clinical narrative.
3. P10 — 85 (normalized). Highest research relevance in the cancer cluster (102/120); cell-state transition + regulator identification has biological discovery potential.
4. P08 — 83 (normalized). Hot open problem (ecDNA), labelled "Novel/High-Potential" by its own audit; strong lab fit.

**Why P02 (82.5) is runner-up not flagship:** Virtual-cell OOD benchmarking is strong but the audit flags "benchmark paper stigma" risk; P08 and P10 offer more defensible novel contributions at comparable scores.

**Supporting (6):** P04, P05, P12, P09, P11, P14

**Exploratory (10):** P01, P03, P06, P07, P16, P17, P18, P19, P20 + P02 (demoted from flagship slot to keep 4+6+10 = 20)

### Key dataset findings
- IEDB: scripted download blocked (403). Workaround documented in DATASET_REGISTER.md (NetMHCpan bundled data + manual per-allele downloads).
- UniProt REST API: verified working (used for P13 pilot data).
- ProteinGym: verified accessible (GitHub + HuggingFace).

### Portfolio-level insights
1. Protein-AI cluster (P11-15) scores highest and is most feasible (all free data, mature tools).
2. Cancer cluster (P06-10) has highest research relevance but more dataset friction.
3. No project scored below 72/100 — the entire portfolio is defensible.
4. Evaluation-design contributions (P13, P15, P02) outscore method-combination contributions in the audit — the field rewards rigorously scoped benchmarks.
