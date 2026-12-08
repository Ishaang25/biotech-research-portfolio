# Learning Log - Project 09: Spatial Organization of Tumour Immune Exclusion

**Scope note:** The implemented core (`src/core.py`) and tests run on
synthetic compartment data only; the recovered R2 (about 0.975) is a
test of the predictor against a *planted* relationship, not a
biological claim. A completed version would use a spatial-omics or
compartment-resolved atlas (CODEX, IMC, or scRNA-seq + stromal
markers) with ground-truth infiltrated-vs-excluded annotation.

## 1. Immune Exclusion as a Spatial Quantity

### Biological motivation
A major resistance mechanism to checkpoint immunotherapy is **immune
exclusion**: the anti-tumour immune signal (CD8 T cells, dendritic
cells) is physically segregated from the tumour cell compartment by
stroma, fibroblasts, or hypoxia, so it cannot kill the tumour. Two
tumours with the same *total* immune cell count can behave very
differently if the cells sit in different places - so a bulk count is
the wrong readout. The quantity we want is spatial: *what fraction of
the immune signal is inside the tumour compartment?*

### Mathematical intuition
Partition the tissue into three compartments: interstitium (the
tumour compartment, where immune cells count as *infiltrating*),
stroma, and normal tissue. For a marker m, the **immune-exclusion
fraction** is:

    exclusion(m) = 1 - count_interstitium(m) /
                   (count_interstitium(m) + count_stroma(m) +
                    count_normal(m))

It ranges 0 (fully infiltrated: all signal in the tumour) to 1
(fully excluded: none in the tumour). It is a conditional probability
of the form "given the marker is present somewhere, where is it?" -
exactly the spatial question. The implementation defines a documented
sentinel: when the total marker count is 0 the ratio is undefined, so
the fraction is returned as 0.0 rather than NaN, keeping downstream
predictors clean.

### Why compartment, not density
A naive "CD8 density per square mm" metric confounds exclusion with
total immune abundance. The exclusion fraction is *normalized by total
signal*, so it is invariant to the overall immune load and isolates
the spatial question. That is the core design idea of the project.

## 2. From a Spatial Score to a Spatial Readout

### Why it matters
The exclusion fraction is a per-tumour number; the useful scientific
question is *what predicts it* - which stromal or cellular features
drive exclusion. This is a regression readout: exclusion ~
fibroblast density, stromal area fraction, etc. The audit's open
problem is that no standardized spatial metric exists, so the first
contribution is a *reproducible definition* (the metric above) plus a
predictor.

### How we build it
`train_exclusion_predictor` fits a small `LinearRegression` of
exclusion on a few covariates (`fibroblast_density`,
`stroma_area_fraction`, `normal_tissue_cd8`) and returns the model
plus the training R2. On the synthetic set a positive fibroblast
relationship is planted (fibroblasts push interstitium CD8 down and
stroma CD8 up), so a high R2 and a positive fibroblast coefficient
verify the pipeline recovers the signal it was given. The unrelated
covariates should *not* steal the coefficient - that is the
interpretability check.

### The spatial / co-expression readout
In real spatial data the compartment counts come from one of two
routes, and the choice is a design decision:
- **Cell-type co-localization** (Squidpy-style): build a
  neighborhood co-occurrence matrix between a tumour-marker and an
  immune-marker, then take the ratio of tumour-adjacent to total
  immune occurrences - a per-tissue exclusion readout.
- **Deconvolution** (cell2location, SPOTlight): estimate per-spot
  cell-type fractions, then aggregate to compartments and compute the
  same fraction.

Both reduce to the same normalized ratio; the difference is the
resolution and the confounders (spot size in Visium captures multiple
cells, which blurs the boundary the fraction depends on).

## 3. Why the Metric Treats Compartments as a Fixed Partition - and Its Limits

### The assumption
The metric presumes the three compartments are *correctly delineated*
and that one marker panel genuinely distinguishes anti-tumour
(non-specific T cells). In real tissue the boundary between
interstitium and stroma is the very thing the metric tries to
measure, so a bad boundary call biases the denominator. This is the
single biggest limitation and the reason a real version needs
ground-truth compartment annotation.

### Anti-leakage design
The synthetic dataset plants the relationship in the *counts*, and the
predictor is checked to recover the planted coefficient, not to
overfit. A real-data analog: hold out compartments or tumours so the
boundary delineation and the exclusion score are not fit and tested on
the same tissue.

## 4. How We Evaluate This Work

### Success criteria
1. A reproducible exclusion metric with a published definition and a
   compartment-delineation procedure.
2. A predictor that recovers a known driver on synthetic data (the
   current R2 check) and, on real data, generalizes to held-out
   tumours.
3. Correlation of the exclusion score with an independent, orthogonal
   readout of immune infiltration (CD8 density from pathology, or a
   transcriptomic immune signature).

### Discussion questions
1. Should exclusion be defined by distance (mean immune-to-tumour-cell
   distance), density, or the normalized fraction - and do they agree?
2. Does the boundary delineation error dominate the measurement error
   of the exclusion fraction? How sensitive is the score to a shifted
   boundary?
3. Can a spatial exclusion score predict treatment response, and is
   exclusion a *cause* of resistance or a *consequence* of it?
