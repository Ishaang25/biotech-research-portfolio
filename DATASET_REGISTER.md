# DATASET_REGISTER.md — Verified Dataset Inventory

> Updated as audits complete. Only datasets with confirmed accessibility are listed.

## Shared / Cross-project Datasets

### UniProt / SwissProt
- **URL**: https://www.uniprot.org/downloads
- **Format**: FASTA, XML, TSV
- **Size**: ~570M sequences (UniProtKB), ~570K SwissProt curated
- **License**: Creative Commons BY 4.0
- **Used by**: Projects 1, 13, 16, 17
- **Access**: Free, no registration required
- **Notes**: Primary protein sequence/annotation resource

### ProteinGym (Notin et al., Nature Methods 2024)
- **URL**: https://github.com/OATML-Markslab/ProteinGym
- **HuggingFace**: https://huggingface.co/datasets/OATML-Markslab/ProteinGym_v1
- **Format**: CSV, JSON (DMS assays with mutation-level fitness scores)
- **Size**: 217 DMS assays, 1.3M+ mutations
- **License**: Open (CC-BY-4.0 via Zenodo)
- **Used by**: Projects 11, 13
- **Access**: Free, downloadable
- **Notes**: Includes held-out OOD splits (substitutions, insertions, deletions)

### IEDB — Immune Epitope Database
- **URL**: https://www.iedb.org/downloads (per-allele and curated TSV exports)
- **Format**: TSV, SQLite
- **Size**: >1M epitope records, 173 MHC class I molecules, 119 human HLA alleles
- **License**: Public domain (NIAID-funded)
- **Used by**: Project 15
- **Access**: ⚠️ Scripted full-database download returns 403 (bot protection). Per-allele TSV downloads via the web UI work. Fallback for automated pipelines: NetMHCpan's shipped epitope dataset (MIT-licensed) covers the same HLA alleles.
- **Notes**: Contains binding affinity data (IC50, KD). Requires curation (mixed assay types). For the leave-one-allele-family-out benchmark, the pragmatic path taken: **the user-supplied NetMHCpan-4.0 eluted-ligand set** (see below), not a live IEDB pull.

### SAbDab — Structural Antibody Database
- **URL**: https://opig.stats.ox.ac.uk/webapps/sabdab/
- **Format**: PDB files, metadata TSV
- **Size**: 5,000+ antibody structures
- **License**: Free for academic use
- **Used by**: Project 12
- **Access**: Free download

### PDBbind / CASF-2016
- **URL**: https://pdbbind.org.cn/
- **Format**: PDB, SDF, CSAR (affinity data)
- **Size**: ~20K protein-ligand complexes (v2020)
- **License**: Free for academic use
- **Used by**: Project 14
- **Access**: Free, registration required for full set

### DUD-E (Directory of Useful Decoys, Enhanced)
- **URL**: http://dude.docking.org/
- **Format**: SDF, MOL2, receptor PDB
- **Size**: 102 target sets, ~3M compounds
- **License**: Public domain
- **Used by**: Project 14
- **Access**: Free download

### LIT-PCBA
- **URL**: https://zenodo.org/records/2545545
- **Format**: SDF, activity CSV
- **Size**: 15 targets, ~1.4M compounds
- **License**: CC0
- **Used by**: Project 14
- **Access**: Free download via Zenodo

### SKEMPI v2
- **URL**: https://life.bsc.es/pid/skempi2/
- **Format**: CSV (mutation + ΔΔG)
- **Size**: 167 complexes, 7,051 mutations
- **License**: Academic use
- **Used by**: Projects 11, 12
- **Access**: Free download

### MegaScale
- **URL**: https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/BSQRVP
- **Format**: CSV (deep mutational scanning data)
- **Size**: 87 proteins, ~2.4M mutations
- **License**: Open (CC0)
- **Used by**: Projects 11, 13

## Per-project data access & status (reconciled 2026-12-09, replacing the former "Pending Verification" placeholder)

Status vocabulary: **EXECUTED** = real data actually on disk and analyzed;
**SYNTHETIC-ONLY** = no external data; the experiment is a labeled synthetic
toy; **BLOCKED** = documented external dependency the project cannot reach
or does not have; **PENDING** = listed in a register, not yet ingested.

### User-supplied datasets (on disk, gitignored — verified via `git ls-files`)

| Project | Dataset | Location (on disk) | Status |
|---------|---------|--------------------|--------|
| P10 | Broad CCLE expression (rSEM TPM, 57,820 x 1,019) + RPPA (214 x 899) | `project_10/data/ccle_expr_tpm.txt.gz`, `ccle_rppa.csv` | EXECUTED (5-state landscape, seed=42, 890 lines) |
| P10 | CCLE NP24.2009 drug-response (Novartis, 504 lines x 24 compounds) + GNF 2009 IC50 (secondary concordance) + profiling | `project_10/data/CCLE_NP24.2009_*.csv`, `CCLE_GNF_data_090613.xls` | EXECUTED (matched cross-sectional join 458/504 lines, 10,605 rows; censor-aware BH-FDR) |
| P10 | DepMap Public 26Q3 omics batch (TPM, Profiles, GlobalSignatures, Model, ModelCondition) | `project_10/data/Omics*.csv` | On disk as alternative cross-catalog source; not required for the NP24 pairing |
| P08 | 2,257 TCGA-BRCA GDC ASCAT 7-column `.seg` files | `project_08/data/seg_files/` | EXECUTED (real-data feature extraction: 1,214 samples, GRCh38 resolved, CN-scale verified) |
| P15 | NetMHCpan-4.0 eluted-ligand set (`c00X_ba/_el`, ~88 MB; 71,510 HLA-A/B/C rows kept of 12.87M) | `project_15/data/NetMHCpan_train/` | EXECUTED (pre-trained cross-family 0.9871; from-scratch LOAFO 0.8819) |
| P15 | IGMM AF-database HLA-A/B/C population-frequency CSVs | `project_15/data/hla_frequencies/` | EXECUTED (population-bias Spearman, negative result kept) |
| P13 | 6 UniProt FASTA files (125 real sequences, 5 families) | `project_13/data/*.fasta` | EXECUTED (committed small files; ESM-2 650M pilot) |

### Blocked external resources (documented findings, not assumptions)

| Resource | Attempted finding | Affects |
|----------|-------------------|---------|
| IEDB scripted full export | HTTP 403 (bot-blocked) | P15 — user-supplied NetMHCpan-4.0 set used instead |
| GDC filtered/open-only file API | HTTP 400/500; files controlled-access | P08 — user-supplied `.seg` files used instead |
| cBioPortal copy-number endpoint | HTTP 404 | P08 (above) |
| NetMHCpan REST (cbs.dtu.dk) | TLS-blocked in this environment (curl exit 60, 2026-07-16) | P15 — wrapper documented as not-executed |
| FISH-validated ecDNA labels (AmpliconClassifier / eDyNAmiC) | Not bulk-downloadable | P08 — supervised ecDNA validation externally blocked; protocol written |
| DepMap public API | DNS failure in this environment | P10 — CCLE (no-auth) used instead |

### Pending (register-listed, not yet ingested)

| Project | Dataset | Note |
|---------|---------|------|
| P11 | MegaScale, SKEMPI v2, ProteinGym | pymoo absent: NSGA-II runner test-fails gracefully, no run executed |
| P12 | SAbDab / MITLL / AntibodyBench | weights are a documented heuristic placeholder, not fitted to data |
| P14 | DUD-E, LIT-PCBA, CASF-2016, PDBbind | all results synthetic; ECE bug found+fixed on synthetic signal |
| P01, P02, P03, P06, P07, P16, P17, P18, P19, P20 | (Scanpy/scvi, Visium/MERFISH, DepMap/TCGA/CPTAC, 4D Nucleome/ENCODE, BiGG/COBRApy, Qiita/MG-RAST as applicable) | Exploratory tier: synthetic/protocol-only by design, labeled "EXPLORATORY ONLY — not a completed study"; real-data ingestion is out of scope for this tier |
