# Learning Log - Project 12: Antibody Developability Prediction

## 1. Developability: why sequence predicts biopharma liability

### Biological motivation
Antibodies are the fastest-growing drug class, but candidates frequently die
in manufacturing, not in clinic. Three liabilities dominate:
- **Aggregation**: exposed hydrophobic patches and long CDR-H3 loops stick
  together, forming precipitates.
- **Instability**: deamidation sites (N->Q, D->E) and unusual charge
  distribution accelerate misfolding over shelf life.
- **Poor solubility**: net hydrophobic surface drives self-association.
Developability screening is done early and cheap, from sequence alone, because
each liability costs weeks of wet-lab and a potential $1B program.

### Mathematical intuition
We reduce each liability to a risk score in [0, 1]. The project builds a
9-feature vector per antibody variable domain (5 sequence features: CDR
length, CDR-H3 length, hydrophobic fraction, charged-residue density,
deamidation-site density, Cys count; plus structural features:
solvent-accessible hydrophobic surface and loop disorder, which are 0.0
until a structure is available). Features are mapped to per-liability risks,
and the combined developability score is `1 - mean(risk)`.

### Implementation insight
`src/developability.py` keeps the feature layer (real, sequence-level
computations) separate from the risk layer (currently a documented heuristic
prior, not data-fitted). That separation is deliberate: it is the seam where
a real training set (e.g. SAbDab/ADI developability labels) can later be
plugged in without changing feature extraction.

## 2. The developability heuristic as a prior

### Why it matters
Before any ML labels exist, domain knowledge gives signed expectations:
higher hydrophobic fraction should raise aggregation risk and lower
solubility; longer CDR-H3 raises aggregation; more deamidation sites lowers
stability. These expectations are a **prior** - a documented weight matrix
(9 features x 3 liabilities) that a fitted model should approach.

### How we build it
1. Standardise each feature column (mean/std over the dataset) so no single
   scale dominates.
2. Compute weighted logistic sums: `z = Xs @ W`, `risk = sigmoid(z)`.
3. Each liability gets its own column of W; e.g. the heuristic prior sets
   hydrophobic fraction with weight 1.5 on both aggregation and solubility
   risk, deamidation density on stability risk.

The prior is validated by **monotonicity tests**: vary one feature at a time
and check the corresponding risk moves the expected way. A coherent,
internally-consistent ranking heuristic is the bar - it is not a validated
predictive model, and the log/report say so.

### Key caution
The weights are a placeholder. Until they are fitted to experimental
developability data, the scores order antibodies sensibly but say nothing
about absolute predictive accuracy.

## 3. Anti-correlated liabilities: one sequence, three risks

### Idea
The liabilities share sequence causes in opposite directions. Hydrophobic
patches drive aggregation UP and solubility DOWN simultaneously; a charged,
polar variable domain tends to be developable on all three axes at once.
That means a single sequence vector can legitimately score high on two
liability risks at once - the "developability score" is therefore a mean of
risks, not an average of three independent measurements.

### Mathematical intuition
If risk_a (aggregation) and risk_s (solubility) are driven by the same
hydrophobicity term, their correlation is positive and a joint likelihood
model must capture it. A naive mean-score hides this structure; it is one
reason a unified multi-property model (the project's target) is harder than
three single-property predictors.

## 4. How we evaluate this work

### Success criteria
1. Feature extraction reproduces exact values on a fixed synthetic sequence.
2. Monotonicity: aggregation and solubility risk each rise with hydrophobic
   fraction at controlled CDR-H3 length (0.08 -> 0.5 -> 0.92 in the pilot).
3. A polar/charged sequence outscores a hydrophobic one on the combined
   developability score.

### Discussion questions
1. When real data arrives, which liability is hardest to predict, and why
   would aggregation be the hardest of the three?
2. Do the structural features (SAH, loop disorder) add predictive power
   beyond sequence, or do they just re-encode hydrophobicity?
3. Should the composite score be a mean of risks, or a learned combination
   that reflects how often each liability actually kills a program?
