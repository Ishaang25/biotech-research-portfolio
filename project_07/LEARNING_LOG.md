# Learning Log - Project 07: Alternative Evolutionary Escape Routes Under Therapy

**Status note:** This project is currently exploratory. The existing
experiment (`scripts/exp07_escape_routes.py`) is a toy Markov landscape
over {sensitive, R1, R2, resistant}. The reach fractions and route
distributions it prints are not a real experiment's results - they
demonstrate the *route-reconstruction protocol*: branch-specific
transitions are the recoverable signal. A completed version needs paired
pre/post-drug longitudinal sequencing of a treated population,
variant/lineage reconstruction, and route-level transition estimates
with statistical uncertainty.

## 1. Escape as a Branching Process: Why "Which Mutation" Is the Wrong Question

### Biological motivation
Under drug pressure, a resistant population does not follow one path.
It branches: secondary mutations, phenotypic/epigenetic switching,
lineage plasticity, microenvironment rescue - each is a route to a
resistant state. Clinically relevant question: which routes are open in
a given tumor, and which combination of drugs closes the most of them.
That is *branching* dynamics, not a single-driver story.

### Mathematical intuition
Model the process as a (time-discrete) **Markov chain** over states S
= {sensitive, intermediates R1...Rk, resistant}, with transition
probabilities P[i, j]. Two readouts matter:
- **Reach probability**: the fraction of trajectories that hit the
  resistant state within T steps. With a transient submatrix Q of the
  non-absorbing states, reachability in T steps is the row sum of
  (I - Q^T) against the absorption column - for finite T, just simulate
  or raise P^T.
- **Route distribution**: among the trajectories that reach
  resistance, the probability they entered from R_i. This is the
  *branch-specific* signal - which intermediate state gated the escape.

## 2. The Degeneracy Result: Why the Bare Route Distribution Is Not Enough

### The finding the toy experiment demonstrates
Run two landscapes:
- **Branch-specific**: R1 -> resistant at 0.30, R2 -> resistant at
  0.10, and R1 is entered much more often than R2 (0.40 vs 0.05 from
  sensitive).
- **Route-agnostic**: same per-state entry rates, but both R states
  exit to resistance at the *mean* rate (0.20 each) - branch
  information collapsed.

Both produce nearly the same bare route distribution: escape enters
overwhelmingly from R1, because R1 is simply the *dominant
intermediate state* - more trajectories live there, so more escape
through it, even though per-resident escape is harder. The bare
"which intermediate state preceded resistance" label is a **degenerate
readout**: it cannot distinguish the two landscapes. What it *can*
recover is only state occupancy (who lives in R1), not the per-resident
exit rate.

### Why this matters for inference
The real version of this protocol must estimate **per-resident
transition rates** - sojourn-time-weighted, not just state labels. In
longitudinal sequencing data that means: for each intermediate clone
found, how long did it persist, and when did the resistant clone
emerge relative to it? Route reconstruction without sojourn times
re-enters the same degeneracy. This is the audit's "sparse longitudinal
data" limitation in mathematical form.

## 3. Inference: Fitting a Branching Model to Observed Trajectories

### The problem
Given N observed trajectories (each a sequence of states, some censored
by sampling), estimate P[i, j] and test whether branch-specific rates
are needed. Standard tools:
- **Maximum likelihood on Markov chains**: for fully observed
  trajectories, log-likelihood is additive over observed transitions:
      L(P) = sum over all observed i->j transitions of log P[i, j]
  MLE is (observed count of i->j) / (observed departures from i).
- **Censored trajectories** (most real data): EM, or ABC/MCMC over P
  when the likelihood is intractable under the full generative model.
- **Model comparison**: branch-specific P (more parameters) vs
  route-agnostic P (shared rates) by likelihood-ratio or
  information-criterion on the observed data. This is the formal
  version of the toy experiment's "does the branching model beat the
  collapsed one".

### Statistical subtlety
With few time points per patient (the audit's 2-3 point limit), most
inter-state transitions are unobserved - the likelihood is dominated
by *which states were occupied* at sampling, not by observed
transitions. That is exactly the occupancy-vs-rate ambiguity of
Section 2, and it is why sojourn-time or trajectory-level data is the
gold standard, not pairwise state comparisons.

## 4. How We Evaluate This Work

### Success criteria
1. A simulator with configurable per-state rates and epistasis,
   producing N trajectories.
2. An inference procedure that recovers the planted branch-specific
   structure from censored trajectories (bias + CI on each P[i, j]).
3. A validation set: published resistance trajectories (TRACERx lung,
   SU2C prostate) where the recovered route distribution matches known
   early vs late resistance drivers.

### Discussion questions
1. How much longitudinal data (time points, sampling depth) is needed
   before sojourn-time estimation becomes informative rather than
   dominated by occupancy?
2. Should the model allow *non-Markov* escape (memory of prior state,
   epigenetic priming)? What does that add to the inference problem?
3. How do we design a drug combination that *closes routes* - in what
   sense (reach probability below threshold, expected time-to-escape
   above threshold, both)?
