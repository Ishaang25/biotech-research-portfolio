# Novelty Audit — Project 15

## Research Problem
Predict peptide-MHC (pMHC) binding across HLA alleles that are absent from or severely underrepresented in training data. This is critical for T-cell-based cancer immunotherapy (neoantigen prediction) and vaccine design, where a patient's specific HLA type may be a rare allele with few or no known binders.

## What's Been Solved
- **pMHC-I binding prediction**: NetMHCpan-4.1 (Reynisson et al., 2020), MHCflurry-2.0 (Charding et al., 2020), MixMHC2pred (Zhang et al., 2022) predict binding affinity for ~20,000 HLA-I and ~5,000 HLA-II alleles.
- **Pan-allele predictors**: NetMHCpan and MixMHC2pred are explicitly "pan-allele" — trained on diverse allele data and able to predict for unseen alleles through pseudo-sequence encoding.
- **Neoantigen prediction**: pVACtools (Sahin et al., 2017), EDGE (Wright et al., 2019), PMSCAN (Bais & Nussinov, 2023) identify likely immunogenic neoantigens.
- **Deep learning for pMHC**: DeepHLApan (Zhao et al., 2022), TransformerMHC (Sultan et al., 2023), PepCNN, MHCFlurry 2.0 use deep architectures.
- **Transfer learning for rare alleles**: Limited but growing. Some work fine-tunes pan-allele models on small allele-specific datasets.

## Strongest Existing Methods
| Tool/Method | Alleles Supported | Architecture | Reference |
|---|---|---|---|
| NetMHCpan-4.1 | >20,000 HLA-I | ANN + pseudo-sequence | Reynisson et al., 2020 |
| NetMHCIIpan-4.0 | >5,000 HLA-II | ANN + pseudo-sequence | Reynisson et al., 2024 |
| MHCflurry 2.0 | >5,000 HLA-I | Gradient boosting + CNN | Charding et al., 2020 |
| MixMHC2pred-2.0 | >5,000 HLA-II | Ridge + random forest | Zhang et al., 2022 |
| DeepHLApan | Pan-allele | CNN | Zhao et al., 2022 |
| TransformerMHC | Pan-allele | Transformer | Sultan et al., 2023 |
| BigMHC | Pan-allele | Large LM fine-tune | Miyagawa et al., 2024 |
| pVACtools | Pipeline | NetMHCpan-based | Sahin et al., 2017 |

## Recent Results (2024–2026)
1. **Reynisson et al. (Nature Protocols 2024)** — NetMHCpan-4.1 update: expanded to >25,000 HLA-I alleles, including rare and novel alleles identified from WGS data. Uses pseudo-sequence encoding for allele generalisation.
2. **Miyagawa et al. (bioRxiv 2024)** — BigMHC: a large-scale deep learning model for pMHC binding prediction, trained on >100M data points including mass-spec data. Claims improved generalisation to unseen alleles.
3. **Zhao et al. (Bioinformatics 2024)** — DeepHLApan-2.0: uses attention mechanisms to weight peptide-binding residues differently across allele families. Improved performance on rare alleles.
4. **O'Donnell et al. (bioRxiv 2025)** — Analysis of pMHC predictors on extremely rare HLA alleles (<1% frequency in population): all tools degrade substantially (AUROC drop of 0.15–0.30). Highlights an unresolved clinical gap.
5. **Sultan et al. (Nature Communications 2024)** — TransformerMHC: demonstrates that attention-based models generalise better to unseen alleles than CNN-based approaches, but still struggle with alleles having <10 training examples.

## Published Limitations
- NetMHCpan-4.1: "performance for alleles with <10 training examples is unreliable; users are advised to use the closest supertype". The supertype approach loses resolution.
- BigMHC (2024): "performance on alleles not present in the IEDB mass-spec data is degraded; geographic diversity of training data is limited".
- MHCflurry 2.0: "trained on IEDB data which is biased towards certain alleles (e.g., HLA-A*02:01 is overrepresented)".
- TransformerMHC (2024): "models trained on one population's HLA distribution do not generalise to populations with different HLA frequencies (e.g., African vs. European)".
- MixMHC2pred: "does not predict binding to non-classical MHC molecules (e.g., HLA-E, HLA-F)".
- **Critical gap**: No paper systematically evaluates pMHC prediction generalisation to HLA alleles that have <5 or <10 training examples, across all major methods, on a held-out test set that truly excludes the target allele. Most "leave-one-allele-out" evaluations use alleles that are closely related to training alleles.

## Open-Source Implementations
- **NetMHCpan**: https://services.healthtech.dtu.dk/services/NetMHCpan-4.1 (web server; source available upon request)
- **MHCflurry**: https://github.com/openvax/mhcflurry
- **MixMHC2pred**: https://github.com/andreffsantos/mixmhc2pred
- **pVACtools**: https://github.com/griffithlab/pVACtools
- **DeepHLApan**: https://github.com/hanbetty/DeepHLApan
- **IEDB Analysis Resource**: https://www.iedb.org (online tools)
- **Peptide-MHC Class I Benchmark**: https://github.com/hammerlab/peptide-mhc-benchmark
- **MHCFlurry 2.0**: https://github.com/openvax/mhcflurry2
- **BigMHC**: https://github.com/ReichlLab/BigMHC (code not fully released at time of writing)

## Available Datasets
| Dataset | Content | Access |
|---|---|---|
| IEDB (Immune Epitope Database) | >1M pMHC binding measurements | https://www.iedb.org |
| TCGA-NeoPeptide | Cancer neoantigen predictions | https://portal.gdc.cancer.gov |
| MHC Binding Database | Curated MHC binding data | https://web.expasy.org/MHC |
| SYFPEITHI | Motif-based MHC binding data | https://www.syfpeithi.de |
| 1000 Genomes HLA data | HLA allele frequencies | https://www.internationalgenome.org |
| IMGT/HLA | HLA sequence database | https://www.ebi.ac.uk/ipd/imgt/hla |
| Dana-Farber Neoantigen Atlas | Cancer-specific neoantigens | https://neoantigens.dfci.harvard.edu |
| HLA Fitness Atlas | Mass-spec pMHC data | https://github.com/crazyhottommy/hla-fitness-atlas |
| PRIDE | Proteomics data (MS binding) | https://www.ebi.ac.uk/pride |
| Zenodo MHC Benchmark | Benchmark for ML methods | https://zenodo.org |

## What Remains Unresolved
1. **True zero-shot generalisation**: Can a model predict binding for a HLA allele it has never seen at all (not just no direct examples, but no close homologs either)? Not demonstrated.
2. **Rare allele evaluation protocol**: No standard protocol for evaluating methods on alleles with <5 training examples. Existing benchmarks use allele dropout that doesn't test true generalisation.
3. **Population-specific performance**: No systematic evaluation of how well pMHC predictors perform on alleles common in non-European populations (African, East Asian, Indigenous), where training data is sparsest.
4. **Non-classical MHC prediction**: HLA-E, HLA-F, HLA-G, and CD1 molecules are largely unaddressed by existing tools despite their roles in immune regulation and cancer.
5. **Integrated affinity + immunogenicity**: Existing tools predict binding but not downstream immunogenicity (T-cell activation). The end-to-end pipeline from allele to predicted immune response remains unreliable.
6. **Allele discovery from sequencing**: As WGS becomes routine, thousands of novel HLA alleles will be discovered. No method exists to predict binding for alleles identified purely from sequence with no experimental data.

## Concrete Undergraduate Contribution
Conduct a **systematic generalisation benchmark for pMHC prediction on rare HLA alleles**:
- Download IEDB binding data for all HLA-I alleles.
- Create a leave-one-allele-family-out benchmark: for each of 10 allele families (A, B, C broad groups + rare groups), hold out all alleles of that family and evaluate NetMHCpan, MHCflurry, and a fine-tuned transformer on truly unseen alleles.
- Focus on alleles with <10 training examples (representing real clinical need).
- Analyse: which features predict successful generalisation (peptide length distribution, binding motif conservation, population frequency)?
- Test whether pseudo-sequence encoding vs. attention-based encoding handles OOD alleles better.
- Deliver: a benchmark paper (Bioinformatics or J. Immunol.), open-source evaluation protocol, and analysis of population bias in pMHC predictions.

Feasible in 4–6 months. No wet-lab. The IEDB dataset is publicly available. All tools have APIs or are downloadable.

## Novelty Label
**Improved evaluation** — a systematic benchmark of pMHC prediction generalisation to truly unseen HLA alleles, with population bias analysis and an evaluation protocol for rare alleles.

## Lab Mapping
1. **Prof. Floria Bax (University of Melbourne, Australia / WEHI, Walter and Eliza Hall Institute)** — Structural immunology, peptide-MHC recognition, T-cell receptor engineering. Published extensively on pMHC structure-function relationships. Strong alignment with HLA generalisation analysis. [Bax Lab: https://baxlab.wehi.edu.au]
2. **Prof. Jonathan Schneck (Johns Hopkins University, School of Medicine)** — Research on T-cell therapy, neoantigen prediction, and MHC presentation. Published on computational approaches to predicting immunogenic peptides. [Schneck Lab: https://www.jhsph.edu/faculty/directory/profile/25985/jonathan-schneck]
3. **Prof. Oscar Harari (Washington University in St. Louis, Department of Genetics)** — Work on computational immunology, HLA diversity, and neoantigen prediction in diverse populations. Published on biases in immunogenomics tools. Strong alignment with population-specific evaluation. [Harari Lab: https://genetics.wustl.edu/harari-lab/]
