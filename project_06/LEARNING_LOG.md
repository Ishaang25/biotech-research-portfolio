# Learning Log - Project 06: Molecular-Context-Dependent Drug Vulnerabilities

**Status note:** This project is currently exploratory; the only existing
experiment (`scripts/exp06_context_vulnerability.py`) is a synthetic
context-gate. The accuracy gap it prints is a demonstration of the
conditional-dependency protocol, not a result on any real screen. A
completed version would use CCLE/GeneRPPA expression + drug IC50 (GDSC,
PRISM) matched to genomic context (mutations, copy number from DepMap),
with an aware-vs-unaware model ablation.

## 1. The Context Gate: Drug Effect Depends on Background, Not Just Target

### Biological motivation
Two cancer lines with the same driver (say, an amplified oncogene) can
have completely different drug sensitivities depending on co-mutations,
copy-number state, or lineage. Precision oncology needs to predict
that *conditional* sensitivity - "this drug works in this molecular
context" - not just "the target is present". The audit frames this as
**context-dependent vulnerability**: essentiality or drug response as a
function of (target state, molecular background).

### Mathematical intuition
Model a binary sensitivity outcome S from two binary features, target
T and context C. An additive (context-unaware) model is
    P(S=1) = w_T * T + w_0
A *context gate* is an interaction:
    P(S=1) = f(T AND C)
i.e. the effect of T depends on the value of C. In regression language,
the gate is the **interaction term**: model y = a*T + b*C + g*T*C. If
g != 0, T and C have **effect modification** - the treatment effect of
T differs by C-level (here the audit's framing: sensitive = target ON
AND context OFF). The toy experiment plants exactly such a gate and
shows the additive model systematically misclassifying target-ON /
context-ON lines - the misclassifications cluster in one cell of the
2x2 table, which is the signature of a missing interaction.

## 2. Copy Number as the Canonical Confounder (Why the CERES Correction)

### Why it matters
CRISPR knockout screen scores are dominated by a mechanical artifact:
cells that have high copy number of the target gene lose more copies
when they knock the gene out, so amplified genes look essential in
proportion to their copy number - even when the biology has nothing to
do with it. The CERES/Chronos correction (McFarland et al. 2020; the
DepMap pipeline) regresses out the copy-number-associated baseline
expression when estimating gene effect, leaving the
copy-number-*independent* dependency signal.

### Mathematical intuition
For gene g in cell line i, measured screen score is approximated as
    score_ig = a_g * log2(CN_i(g)+1) + effect_ig + noise
where a_g is the gene's expression-per-copy-number coefficient (how much
transcript the cell makes per copy). The **corrected effect** removes
the copy-driven term, using the *mean* expression of the gene
expression across lines with the same copy number:
    corrected_effect_ig = effect_ig - E[exp_ig | same copy number]
The residual is what we call "dependency beyond copy number" - and
crucially, residual bias remains for high-level amplifications (the
audit's "dominant confounder" point), which motivates a model that
explicitly *conditions* on context instead of averaging it away.

## 3. Designing the Aware-vs-Unaware Ablation

### Why it matters
To claim a context dependence is *real*, not a data artifact, the
standard evidence is an ablation: train two models on the same data -
one that sees the context features (mutations, CN state, lineage) and
one that does not - and show the context-aware model wins on
context-stratified held-out lines.

### How we build it
1. **Stratified cross-validation**: split lines by cancer type (not
   randomly), so the context-aware model must generalize across
   context, not within it.
2. **Interaction terms**: include driver x context products
   (e.g. KRAS-mutated x TP53-lost) in an additive model; the
   coefficient on the product is a direct test of the gate.
3. **Baseline comparisons**: against an additive-only model, a
   context-unaware model, and existing tools (Chronos, PROGENy) run on
   the same split.
4. **Interpretability check**: top context features by absolute
   coefficient should be biologically coherent (lineage, known
   co-dependencies), not batch artifacts.

### Statistical subtlety
Context features in pan-cancer data are correlated (cancer type
predicts copy-number state, which predicts driver prevalence). An
interaction term on one context can be aliased with a main effect on
another - the audit's "statistically rigorous modeling of
mutation-drug interactions" gap is essentially a collinearity
problem, handled by regularization (ElasticNet) plus per-context
validation.

## 4. How We Evaluate This Work

### Success criteria
1. Context-aware model beats additive and context-unaware baselines on
   cancer-type-stratified held-out lines for drug IC50 prediction.
2. Identified interaction terms correspond to known co-dependencies
   (TP53, KRAS, lineage), i.e. the model finds *published* context
   effects before it finds new ones.
3. Ablation: removing each context family (mutations / CN /
   expression / lineage) shows its individual contribution to the
   improvement.

### Discussion questions
1. Is a detected context dependence *causal* or correlative - and what
   experiment (e.g. isogenic lines) would upgrade it?
2. How much of the "context effect" is actually copy-number
   confounding that CERES/Chronos already handled?
3. Should a context-aware drug model predict sensitivity in a patient
   tumor's *context* even when the line-level context was never
   measured? What is the transfer assumption?
