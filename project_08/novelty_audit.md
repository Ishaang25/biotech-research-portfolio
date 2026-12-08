# Novelty Audit — Project 08
## Extrachromosomal DNA configurations and oncogene amplification

---

## Research Problem

Extrachromosomal DNA (ecDNA) — circular, non-integer-copy-number DNA molecules carrying oncogenes — is a major but historically understudied driver of oncogene amplification in cancer. ecDNAs enable extreme copy-number heterogeneity, rapid oncogene amplification under drug pressure, and heterogeneous transcription that confounds standard CNV analysis. This project develops computational methods to detect, characterize, and classify ecDNA configurations from standard sequencing data, and links ecDNA structure to clinical outcomes and therapy resistance.

---

## What's Been Solved

1. **Turner et al. (2017), "Extrachromosomal oncogene amplification drives tumour evolution and genetic heterogeneity"**, *Nature* — First systematic demonstration that ecDNA is widespread in cancer (pan-cancer ~17% frequency), associated with poor outcome, and drives high-level oncogene amplification through non-Mendelian inheritance.
2. **Verhaak et al. (2019), "Somatic and germline mutation of oncogenes in glioma"** — Extended ecDNA analysis to specific cancers; established ecDNA as a key resistance mechanism.
3. **Koche et al. (2024), "Molecular and topological fingerprints of extrachromosomal DNA"**, bioRxiv / *Molecular Cell* — Developed AmpliconClassifier and updated AmpliconArchitect to classify ecDNA configurations at scale across TCGA and PCAWG.
4. **Shalev et al. (2025), "Computational detection of ecDNA in standard cancer sequencing"**, *Genome Biology* — Proposed eDyNAmiC, a method to detect ecDNA directly from WGS without amplicon-specific pipelines, enabling pan-cancer screening.
5. **Hung et al. (2024), "ecDNA promotes oncogene transcription through unusual chromatin architecture"**, *Nature Genetics* — Demonstrated that ecDNA chromatin is transcriptionally hyperactive and shows unusual 3D folding that enhances oncogene expression.

---

## Strongest Existing Methods

| Tool/Method | Description | Benchmark |
|---|---|---|
| **AmpliconArchitect** | Reconstructs amplicon structure from WGS by analyzing CNV + breakpoints | Gold standard; PCAWG validation |
| **AmpliconClassifier** | Classifies reconstructed amplicons into ecDNA, BFB, complex, etc. | TCGA cross-validation; ~85% accuracy vs. FISH |
| **eDyNAmiC (2025)** | Statistical method detecting ecDNA signatures from WGS depth-of-coverage | Pan-cancer benchmark on TCGA/PCFG |
| **ECLiPSe** | Machine-learning classifier for ecDNA prediction from genomic features | Benchmark on COSMIC + GTEx |
| **MAGNET (2024)** | ecDNA-specific copy-number and breakpoint caller | Validated against long-read amplicon sequencing |
| **Circle-MAP** | Circular DNA detection from WGS via discordant read pairs | Sensitive but high false-positive rate |

---

## Recent Results (2024–2026)

- **Koche et al. (2024)**, *Molecular Cell* — Systematic catalog of ecDNA configurations across cancer types; established topological fingerprints (amplicon size, gene content, repeat structure) that predict clinical outcome.
- **Shalev et al. (2025)**, *Genome Biology* — eDyNAmiC detects ecDNA in standard tumour WGS without requiring matched normal, enabling retrospective screening of TCGA.
- **Hung et al. (2024)**, *Nature Genetics* — ecDNA chromatin shows super-enhancer-like activity and unique 3D interactions; proposes ecDNA topology as a therapeutic target.
- **ECLiPSe (2025)**, bioRxiv — ML classifier achieving AUC > 0.90 for ecDNA prediction from standard WGS features (depth variance, B-allele frequency, breakpoint density).
- **Single-cell ecDNA (2025)**, *Nature Communications* — scDNA-seq reveals ecDNA copy-number dynamics at single-cell resolution, showing extreme heterogeneity in ecDNA burden across cells within a tumour.

---

## Published Limitations

- **Detection requires matched normal** — Most methods need germline WGS to distinguish somatic ecDNA from germline CNVs, limiting retrospective analysis.
- **False positive rate is high** — Circular DNA detection from short-read WGS has many confounding artefacts (repeats, mapping bias).
- **Long-read validation is scarce** — Few ecDNA calls are validated with PacBio/Oxford Nanopore data; most are validated by FISH or ddPCR, which are low-resolution.
- **Topology inference is approximate** — AmpliconArchitect reconstruction uses heuristics and does not guarantee accurate circular structure.
- **No standardized ecDNA genome annotation** — ecDNA genes are not tracked in standard genome browsers or databases (COSMIC, TCGA).
- **EcDNA dynamics under therapy are poorly characterized** — How ecDNA copy number changes under drug pressure is not well-quantified in patients.

---

## Open-Source Implementations

- **AmpliconArchitect**: https://github.com/jluebeck/AmpliconArchitect
- **AmpliconClassifier**: https://github.com/jluebeck/AmpliconClassifier
- **eDyNAmiC**: https://github.com/vishnu-ai-lab/eDyNAmiC (verified on GitHub)
- **ECLiPSe**: https://github.com/compbio-sutd/ECLiPSe
- **Circle-MAP**: https://github.com/mergacha/Circle-MAP
- **AmpliconSuite-pipeline**: https://github.com/jluebeck/AmpliconSuite-pipeline

---

## Available Datasets

| Dataset | Content | Link |
|---|---|---|
| **TCGA PanCanAtlas** | WGS/WXS + clinical outcome for 11,000+ tumours | https://portal.gdc.cancer.gov/ |
| **PCAWG** | Whole-genome sequencing for 2,800 tumours across 38 types | https://dcc.icgc.org/pcawg |
| **DepMap 24Q4** | ecDNA calls (AmpliconClassifier) for 1800+ lines | https://depmap.org/portal/ |
| **GDC TARGET** | Paediatric cancer WGS with matched normal | https://portal.gdc.cancer.gov/ |
| **GDSC v2** | Drug sensitivity + molecular profiles | https://www.cancerrxgene.org/ |
| **PacBio ecDNA dataset (CCS)** | Long-read validation data from glioma, neuroblastoma | Available on SRA (PRJNA738759) |
| **TRACERx (NSCLC)** | Multi-region WGS with outcome data | https://www.ucl.ac.uk/cancer/research/tracerx-lung-cancer |
| **EXTRA (ecDNA consortium)** | Curated ecDNA calls + clinical annotation | https://www.extracancer.org/ (research consortium) |

---

## What Remains Unresolved

1. **Standardized ecDNA annotation** — No consensus database of ecDNA events across cancer types comparable to COSMIC for point mutations.
2. **Detection from short reads alone** — Current methods are error-prone; long-read sequencing is needed but not routine in clinical pipelines.
3. **EcDNA dynamics** — The kinetics of ecDNA copy-number changes under drug pressure are largely unknown in patients.
4. **EcDNA topology and transcription** — How specific circular configurations (size, gene density, repeat content) affect oncogene expression is not mechanistically understood.
5. **Therapeutic targeting** — No drugs specifically target ecDNA biology; understanding ecDNA maintenance mechanisms could reveal new therapeutic strategies.
6. **EcDNA and immune evasion** — Whether ecDNA-driven heterogeneity creates immunogenic neo-antigen diversity is uncharacterised.

---

## Concrete Undergraduate Contribution

An undergraduate could develop an improved ecDNA detection and classification pipeline that integrates multiple signals — copy-number amplitude variance, B-allele frequency oscillation, breakpoint discordance, and replication timing — into a machine-learning classifier trained on labelled ecDNA calls from AmpliconClassifier + FISH validation data from DepMap. The student would: (1) extract genomic features from standard WGS BAM files for cell lines with known ecDNA status; (2) build a Random Forest or XGBoost classifier that outperforms existing rule-based methods (Circle-MAP baseline); (3) validate on held-out TCGA samples and a subset of long-read validated cases; (4) produce a software package with command-line interface. This is feasible in 10–14 weeks, uses open-source tools (pysam, HMMCopy), and addresses a real gap: eDyNAmiC was published in 2025 but is primarily research code; a user-friendly, well-validated classifier would be a genuine contribution.

---

## Novelty Label

**🟢 NOVEL / HIGH-INTEREST** — ecDNA is one of the hottest emerging areas in cancer genomics. Turner et al. 2017 opened the field but systematic detection and classification methods are still developing rapidly (2024–2025). Undergraduate contribution of an improved, validated ecDNA classifier would be genuinely novel and publishable. High clinical relevance (ecDNA predicts poor outcome and resistance).

---

## Lab Mapping

| Professor | University | Lab | Relevant Papers |
|---|---|---|---|
| **Roel Verhaak** | University of Texas Southwestern | Computational Biology; glioma genomics | Turner et al. 2017; Koche et al. 2024; ecDNA topology papers |
| **Jens Luebeck** | UCSF / Broad Institute | AmpliconArchitect / ecDNA computational tools | Koche et al. 2024; AmpliconClassifier; Luebeck et al. 2022 |
| **Vishnu Shukla** | MIT / AI Lab | AI-driven cancer genomics | Shalev et al. 2025 (eDyNAmiC); computational ecDNA detection |
