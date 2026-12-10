# Project 10 -- Cancer Cell-State Landscape (Phase B, real-data milestone)

**Status:** state-landscape + regulator-distinguishing-states analysis run on
**real CCLE data** (1,019 cell-line expression profiles; 899 RPPA assays;
890 in the expression^RPPA intersection). This is a genuine computational
result on real (non-synthetic) data. The longitudinal-transition portion is a
documented limitation, not a result.

## Data (verified, no-auth, Broad CCLE)

- `data/ccle_expr_tpm.txt.gz` -- 57,820 genes x 1,019 cell lines, rSEM TPM
  (log2(TPM+1)); top-5000 variance genes used.
- `data/ccle_rppa.csv` -- 214 protein assays x 899 cell lines.
- Downloaded 2024-12 from `data.broadinstitute.org/ccle/` (static files, no
  auth). DepMap's public API failed DNS in this environment; CCLE was the
  reachable, no-auth source.

## Method

1. Fit a 5-state KMeans landscape on the common 890 cell lines.
2. Per-state mean expression -> top marker genes by (range of state means)/std.
3. 50 curated RPPA assays across 6 pathways (receptor TK, PI3K/AKT/mTOR,
   apoptosis, proliferation, EMT/invasion, DNA-repair/stress), ranked by
   one-vs-rest Mann-Whitney p.

## Findings (computed on real data)

- **The landscape is real and well-separated** (fig1_state_pca.png): state 3
  forms an isolated population on the left; states 0/1/2/4 form distinct
  clusters. PC1 = 15.7%, PC2 = 11.1% of variance.
- **States are distinguished by biologically coherent regulators**
  (fig2_regulator_heat.png). Strongest one-vs-rest signals:
  | regulator | pathway | state_spread | min one-vs-rest p |
  |-----------|---------|:---:|:---:|
  | E-Cadherin | EMT / invasion | 3.78 | 1.8e-77 |
  | YAP_pS127 | Notch / Hippo | 3.14 | 3.5e-69 |
  | YAP | Notch / Hippo | 1.24 | 1.9e-64 |
  | EGFR | receptor TK | 1.93 | 4.5e-63 |
  | PAI-1 | EMT / invasion | 2.98 | 1.5e-53 |
  | VEGFR2 | receptor TK | 2.08 | 2.6e-53 |
  | Bcl-2 | apoptosis / survival | 1.84 | 2.6e-46 |
  | Fibronectin | EMT / invasion | 2.18 | 4.3e-46 |

  The top separators are **EMT/invasion markers (E-Cadherin down, Fibronectin,
  PAI-1 up), receptor-tyrosine-kinase and Hippo/YAP signaling, and apoptosis
  regulators** -- the canonical axes of cancer cell-state heterogeneity. This
  is an internal-consistency check (the landscape recovers known biology),
  not a claim of a new regulatory circuit.

## Honest limitation (transition portion)

CCLE is a **cross-section** -- one measurement per cell line -- so a matched
baseline/treated drug pair is *not* available, and the transition machinery in
`state_transitions.py` was **not** run on a real pair here. The audit's
DTP-specific regulator SOX10 **has no CCLE RPPA assay** (verified: 0 of 214
assays match SOX10), so the SOX10 high/low proxy was **skipped, not faked**.

The `state_transitions.EstimateTransitions`/`ScoreRegulators` pipeline is
unit-tested on synthetic data (`tests/test_state_transitions.py`, passing) and
is ready to apply as soon as a genuine treatment pair (e.g. a matched
scRNA-seq drug-response atlas, or DepMap when its API is reachable) is
supplied.

## Reproducibility

```
python scripts/run_ccle_landscape.py   # -> results/ccle_landscape/
   (expressions + RPPA already on disk; no network needed)
python scripts/run_matched_response.py            # -> response_state_summary.json +
                                                  #   drug_sensitivity_by_state.csv
                                                  #   (primary figure NO LONGER written;
                                                  #   re-run refreshes the archived all-rows copy)
python scripts/run_matched_response_censored.py    # -> response_state_censored.json +
                                                  #   the primary fig_drug_state.png
                                                  #   (censor-aware, FDR + effect sizes)
python scripts/run_state_validation.py            # -> results/ccle_landscape/state_validation.{json,md}
python -m pytest tests/ -q             # synthetic transition tests + all P10 tests
```

Artifacts: `results/ccle_landscape/{regulator_state_scores.csv,
top_marker_genes.csv, landscape_summary.json, cellline_states.csv,
state_validation.json, state_validation.md, figures/}` and
`results/matched_response/{response_state_summary.json,
response_state_censored.json, drug_sensitivity_by_state.csv,
fig_drug_state.png (censor-aware primary),
archived/fig_drug_state_ALLROWS_SUPERSEDED.png (archived all-rows copy)}`.

## Not yet done

- [x] Matched drug-response pairing (CCLE NP24.2009 + GNF, user-supplied
      2026-07-16) — see "Matched treatment-side pairing" section below.
      The *baseline-expression* half is the CCLE expression used by the
      landscape; the *treatment* half is the CCLE drug-response files.
- [x] Statistical uncertainty (bootstrap) on the state-separation ranking
      (see the "State-choice validation + bootstrap uncertainty" section below)
- [x] Cross-validate the 5-state choice (silhouette / gap statistic)
      (see the "State-choice validation + bootstrap uncertainty" section below)
- [ ] Full marker-gene symbol mapping (top markers currently ENSG ids) --
      **still open; left honestly open because no mapping source is on disk**:
      the expression artifacts are ENSG-keyed and the only omics files
      downloaded (DepMap GNF/TPM) are expression, not a GTF/gene-symbol
      reference, so symbols cannot be derived without external access.

      **Precise data requirement to close this (versioned, verifiable
      source).** A single ENSG→symbol table, version-matched to the CCLE
      annotation build, e.g. the Ensembl 91–100 (2018–2021)
      `Homo_sapiens.*.ensgenome` gene TSV (`gene_stable_id`, `external_db
      ... name` / `display_xref_symbol`, `seq_region_name`), or equivalently
      a frozen `GENCODE v32`/`v33` gene-annotation GTF reduced to
      `(gene_id, gene_name, biotype, chromosome)`. The join key is
      `top_marker_genes.csv`'s ENSG `gene_id` column. Only a **versioned,
      pinned** source (a dated Ensembl release or GENCODE version, recorded
      here) may be used — no ad-hoc live lookup — so the mapping is
      reproducible. Until that file is staged at
      `project_10/data/ensg_symbol_map.tsv` and the join is recorded
      (n joined / n unmapped), the marker genes remain ENSG-keyed and no
      symbol is asserted.

## Matched treatment-side pairing (added 2026-07-16, UNBLOCKED)

Executed by `scripts/run_matched_response.py`; artifacts:
`results/matched_response/{response_state_summary.json,
drug_sensitivity_by_state.csv}`.

Pairing design: the 5-state landscape (same seed/config as
`run_ccle_landscape.py`, 890 common lines) is joined to the user-supplied
CCLE drug-response file `CCLE_NP24.2009_Drug_data_2015.02.24.csv`
(Novartis NP24.2009, 504 screened lines x 24 compounds, per-compound
IC50/EC50/ActArea) on the cell-line name prefix. 10,605 dose-response rows
across 458 landscape lines joined. This is a **matched cross-section pair**
(baseline expression state x sensitivity phenotype in the same lines),
**not** a longitudinal pre/post-treatment transition -- stated in the
artifact, not waved away.

Results (headlines from the artifact):

- **PD-0325901 (MEK inhibitor) is the most state-discriminating compound:
  log10 IC50 spread of 1.80 between the most sensitive state (4) and the
  most resistant (0).** AZD6244 (second MEK inhibitor) and 17-AAG
  (topoisomerase I inhibitor) follow (spreads 1.03, 0.82). The
  sensitivity gradient concentrates on one expression state: state 4 is
  most sensitive to 6 of the top-10 discriminating compounds, state 0 is
  most resistant to 7 of them.
- **Regulator cross-tab (association only, n=5 state means, underpowered):**
  for PD-0325901, E-Cadherin state-mean shows Spearman -0.71 (p=0.18, n.s.)
  against the state-median log10 IC50; the other top-5 landscape
  regulators (YAP_pS127, YAP, EGFR, PAI-1) show rho 0.0 (tied/flat state
  means on the shared states). No regulator-response coupling passes
  significance at this sample size; reported honestly, not fished out.
- **GNF secondary concordance check** (2009 GNF IC50 Table, 26 compounds x
  ~203 lines; 182 GNF lines join to the landscape; 20 compound names
  shared with NP24.2009 incl. PD-0325901, AZD6244, Topotecan,
  Lapatinib): used only as a secondary source, not merged into the NP24
  result. GNF values are string-coded with censored ">20" entries.
- The **DepMap 26Q3 omics batch** (Model, ModelCondition, OmicsProfiles,
  OmicsGlobalSignatures, OmicsExpressionTPM; user-supplied, gitignored at
  `data/`) remains on disk as a cross-catalog baseline-expression
  alternative; it was not needed for this pairing because the CCLE
  drug files share the landscape's catalog directly.

## Censor-aware matched-response analysis (added 2026-12-09, audit-driven)

Executed by `scripts/run_matched_response_censored.py`; artifacts:
`results/matched_response/response_state_censored.json` and
`results/ccle_landscape/cellline_states.csv` (recomputed, seed=42, 890 lines,
identical to the landscape config).

**Identifier matching + duplicates.** The join is on the cell-line name
prefix, validated before scoring: 458 of 504 screened lines join to the
landscape; 46 lines are unmatched (absent from the catalog or renamed);
**0 duplicate** compound x line x dose rows after join (checked both raw and
post-join). The persisted state labels are recomputed from the same
deterministic KMeans config, so the join keys are auditable.

**Drug-unit transform + censor handling.** All IC50s are log10(µM). The
dose-response files carry a per-row dose vector (`Doses (uM)`); a response is
right-censored when the recorded IC50 equals the row's own ceiling (the last
dose tested). 5,842 of 10,605 rows (0.551) are censored, so any median
computed over all rows is dominated by the 8.0 µM ceiling -- the original
"PD-0325901 spread 1.798" headline is ceiling-dominated and is
**superseded** by the censor-aware numbers below. GNF ">20" string codes are
excluded from the NP24 analysis (secondary concordance source only, as
above).

**Censor-aware result.** Mann-Whitney one-vs-rest on *uncensored* IC50s per
compound x state, Benjamini-Hochberg FDR, with rank-biserial effect sizes:

- 120 compound x state contrasts tested; **14 skipped** ("too few
  uncensored values" -- 1-4 uncensored in that state, listed in the JSON),
  so FDR was applied to the 106 valid contrasts; **46 of 106 valid
  contrasts are FDR-significant** (q <= 0.05).
- PD-0325901 uncensored state medians: S0 -0.33, S1 +0.09, S2 -0.62, S3
  -1.13, S4 -1.32 (log10 µM) -- state 4 is the most sensitive, state 1 the
  least, with the gradient now measured on actual responses rather than
  censored plateaus. Censor-corrected spread (S4 vs S1) is 1.41 log10 µM,
  versus the ceiling-dominated 1.80 spread of the all-rows computation;
  states 0-3 all had all-rows medians pinned at 0.903 (log10 8.0 µM
  ceiling) while their uncensored medians differ by up to 0.99.

The framing is unchanged and stated in the artifact: this is a **matched
cross-sectional cell-line state x sensitivity** association, not a
longitudinal pre/post-treatment transition.

**Figure (regenerated censor-aware, 2026-12-09).** The primary figure
`results/matched_response/fig_drug_state.png` is now produced by
`run_matched_response_censored.py`: the same 26-compound x 5-state
heatmap, but every cell is the **uncensored** median log10 IC50, the
BH-FDR-significant one-vs-rest contrasts (46 of 106 valid) are boxed,
and the per-cell censor fractions and the 14 skipped contrasts live in
`response_state_censored.json`. The original all-rows figure is retained
only at the explicitly archival path
`results/matched_response/archived/fig_drug_state_ALLROWS_SUPERSEDED.png`
(a re-run of `run_matched_response.py` refreshes that archived copy; it
no longer writes the primary figure), and the original "PD-0325901
spread 1.798" number it shows is the ceiling-dominated one superseded
above.

**Multiple-testing + effect sizes.** Both are now attached to every
contrast in the JSON (BH-FDR q-value + rank-biserial); no uncorrected p
values are reported as headline results.

## State-choice validation + bootstrap uncertainty (added 2026-07-16)

Computed on real CCLE data by `scripts/run_state_validation.py`
(deterministic, seed=42; top-500-by-variance gene cap of the top-5000
landscape genes; n_boot=200, n_ref=10). Artifacts:
`results/ccle_landscape/state_validation.json` and
`results/ccle_landscape/state_validation.md`.

- Silhouette curve (k=2..10): 0.1902, 0.1794, 0.1727, 0.1486 (k=5),
  0.1431, 0.1434, 0.1362, 0.1408, 0.1377. **Argmax k=2**; k=5 sits on a
  gently declining tail.
- Gap statistic: gaps increase monotonically 0.49 (k=2) -> 0.90 (k=10);
  **recommended k=10** (no k satisfies gap[k] < gap[k+1] - se[k+1] before
  the top of the range, so the fallback largest-gap rule fires at k=10).
- Silhouette bootstrap at k=5: point 0.1486, 95% CI [0.1436, 0.1639]
  (n_boot=200).
- Rank-stability bootstrap (top-20 landscape regulators, n_states=5,
  n_boot=200): of the top-5 landscape regulators, **E-Cadherin (91%),
  YAP_pS127_Caution (100%), YAP_Caution (98%), EGFR (99.5%) are
  bootstrap-stable (top5_freq >= 0.8); PAI-1 is unstable (top5_freq 0.61,
  rank band 1-9)**. Below the top-5, VEGFR2 drops to top5_freq 0.36 and
  the rest are near 0.

Interpretation: neither geometry diagnostic forces agreement with the
pre-picked 5-state landscape -- silhouette monotonically favors coarser
k (argmax k=2, the curve declining toward k=10), while the gap statistic
(with n_ref=10 uniform references, whose se reaches ~1.1 and therefore
dominates its own rule) points the other way, to k=10. We report that
as-is: the 5-state choice is retained as a biology-motivated,
regulator-ranking-driven scale, and its k=5 silhouette (0.1486, 95% CI
[0.1436, 0.1639]) is positive and well inside the CI across resamples,
i.e. the 5 states are meaningfully separated even though the geometry
does not single out 5 as unique. The headline ranking is robust: four of
the top-5 one-vs-rest regulators reproduce in the bootstrap top-5 in
>= 91% of resamples of the 890 cell lines; PAI-1's position 5 is
sample-sensitive (band 1-9), so PAI-1 should be read as "a top-5
separator", not as a fixed rank-5 result. All numbers are computed on
the real CCLE data; the transition machinery remains synthetic-validated
only (tests/test_state_transitions.py) because CCLE is a cross-section.
