# Learning Log - Project 17: Metabolic Model Sensitivity and Robustness

This project is currently **exploratory**: one small toy ODE experiment
(`scripts/exp17_model_robustness.py`), no real GEM or whole-cell model. The
protocol below is what a completed version would do; the toy CV numbers are
a method demonstration, not a robustness result on a real metabolic model.

## 1. Metabolic models and the parameter-scarcity problem

### Biological motivation
Genome-scale metabolic models (GEMs) and whole-cell models (WCMs) predict
cell behaviour from the wiring of metabolism, transcription, and
translation. Their predictions are only as good as their parameters - and
that is the catch: kinetic constants (kcat, KM) are experimentally known
for a minority of reactions; the rest are gap-filled or imported from
homologs. A prediction from a model with uncertain parameters needs a
*robustness* statement: how much does the output move when the inputs
move?

### Mathematical intuition
A metabolic model is a system of ODEs (kinetic) or linear constraints
(FBA-style). Given a base parameter vector p0, uncertainty is a
distribution over p; the spread of outputs O(p) over that distribution is
the robustness quantity. The coefficient of variation

    CV = std(O) / |mean(O)|

is the standard dimensionless readout: CV << 1 means the prediction is
stable under that uncertainty; CV >> 1 means the model's readout is noise.

## 2. Monte Carlo sensitivity analysis

### Why it matters
Analytic sensitivity (e.g. single-parameter FVA bounds) tells you the
range one parameter can swing alone. Monte Carlo tells you what happens
when *all* parameters are wrong at once - which is the realistic regime,
because most parameters are unknown simultaneously.

### How we build it
For each of n_mc replicates:
1. Draw parameters: p = p0 * (1 + rel_noise * N(0, 1)), clipped positive.
2. Integrate the model to a long-time readout (steady state or a fixed
   horizon).
3. Collect O.

Then CV and the full distribution of O across replicates are the
robustness report. The global variant (Sobol', Morris) adds attribution:
which *individual* parameters drive the output variance - first-order
Sobol indices S_i = Var(E[O | p_i]) / Var(O).

### Implementation insight
The pilot swaps a real GEM for two toy ODE systems: a whole-cell-like
5-species Lotka-Volterra chain vs a reduced 2-species predator-prey, each
run under 20% relative parameter noise. The *comparison* of CVs between
model scales is the point: more interacting species can either absorb or
amplify parameter uncertainty, and the protocol is what measures it.

## 3. Whole-cell vs reduced: where robustness should differ

### Idea
A reduced model has few interacting compartments: one bad parameter can
dominate the readout. A whole-cell-like model has many feedback loops that
can buffer local errors (compensatory regulation) - but also long causal
chains through which uncertainty compounds over time. Neither direction is
guaranteed; that is exactly why a benchmark exists.

### How a completed version would build it
- Take a curated GEM (iJO1366, iMM904, or the M. genitalium WCM) and the
  matched reduced subsystem.
- Perturb kinetic constants by +/-2x and +/-10x, plus a gene-knockout
  cascade and a media change, all under the same MC protocol.
- Report CV of biomass / target flux, plus Sobol indices per parameter,
  side by side for both model scales - the cross-model, cross-method
  comparison that is the project's contribution.

## 4. How we evaluate this work

### Success criteria
1. The MC robustness protocol runs end-to-end on both toy models and
   reports CV under identical relative noise.
2. The readout spread is stable to the MC seed (a reproducibility check).
3. Real-data stage: CV + Sobol report for a genuine GEM vs its reduced
   subsystem under matched perturbations.

### Discussion questions
1. Does a more complex model actually give more robust *predictions*, or
   just more parameters that can be wrong? How would you separate the two?
2. Which is the more useful deliverable for a drug target: the CV of
   biomass, or the Sobol index of the target's own reaction?
3. If CV is high, is the model untrustworthy - or is it the parameter
   uncertainty that needs tightening next?
