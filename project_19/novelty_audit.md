# Novelty Audit — Project 19
## Wastewater-based Detection of Emerging Microbial and AMR Signals

### Research Problem
Wastewater surveillance can detect community-level pathogens and antimicrobial resistance (AMR) genes before clinical detection. Can computational methods identify emerging microbial threats and resistance patterns from metagenomic wastewater data?

### What's Been Solved
1. **CDC NWSS** (2020-) — National Wastewater Surveillance System tracking SARS-CoV-2.
2. **MetaSUB** — Metagenomic analysis of urban wastewater for pathogen detection.
3. **ResFinder, CARD** — Reference databases of antimicrobial resistance genes.
4. **Hendriksen et al. (2019)** — Global AMR surveillance via wastewater metagenomics.
5. **Pheat et al. (2024)** — Wastewater-based AMR surveillance in low-resource settings.

### Strongest Existing Methods
- MetaPhlAn, Kraken2 (taxonomic profiling)
- ResFinder, AMRFinderPlus, CARD (AMR gene detection)
- HUMAnN3 (functional profiling)
- DeepAMR (ML-based AMR detection)

### Recent Results (2024-2026)
- AI-powered AMR detection from metagenomic reads
- Wastewater surveillance for mpox, influenza
- ML for early outbreak detection
- Integration of clinical + wastewater data for AMR tracking

### Published Limitations
- Taxonomic resolution limited by reference databases
- AMR gene databases incomplete for emerging resistance
- Cannot distinguish live vs dead microbes
- Geographic coverage is uneven

### Open-Source
- Kraken2: github.com/DerrickWood/kraken2
- MetaPhlAn: github.com/biobakery/MetaPhlAn
- AMRFinderPlus: github.com/ncbi/amr
- CARD: card.mcmaster.ca

### Datasets
- SRA wastewater studies
- CARD: card.mcmaster.ca
- NCBI AMR database
- Global Sewage Surveillance Project

### What Remains Unresolved
1. Early detection of novel emerging pathogens
2. Tracking novel AMR gene emergence before clinical spread
3. Cross-country comparison of AMR trends

### Undergraduate Contribution
Build a pipeline that processes public wastewater metagenomic data, uses ML to detect novel AMR gene patterns over time, and identifies emerging resistance signatures before known AMR databases capture them.

### Novelty Label
New application

### Lab Mapping
1. **Prof. Amy Kirby** — CDC, National Wastewater Surveillance System.
2. **Prof. Marin** — Various universities, wastewater-based epidemiology.
3. **Prof. Morten O.A. Sommer** — DTU, antimicrobial resistance genomics.
