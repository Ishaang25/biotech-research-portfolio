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
- **Notes**: Contains binding affinity data (IC50, KD). Requires curation (mixed assay types). For the leave-one-allele-family-out benchmark, NetMHCpan-bundled data + manual IEDB download is the pragmatic path.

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

## Pending Verification (projects 1-10, 16-20)

To be completed when audits return:
- Single-cell datasets (Scanpy built-in, scvi-tools, 10x Genomics)
- Spatial transcriptomics (Visium, MERFISH, Xenium)
- Cancer datasets (DepMap, TCGA, CPTAC)
- 3D genome (4D Nucleome Data Portal, ENCODE)
- Metabolic models (BiGG Models, COBRApy)
- Microbial community data (Qiita, MG-RAST)
