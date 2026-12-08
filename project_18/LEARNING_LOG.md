# Learning Log - Project 18: Synthetic Microbial Community Robustness

This project is currently **exploratory**: one small toy ODE experiment
(`scripts/exp18_community_stability.py`), no real consortia time-series.
The protocol below is what a completed version would do; the toy mass and
resilience numbers are a method demonstration, not a biological finding.

## 1. Microbial communities as dynamical systems: Lotka-Volterra

### Biological motivation
Engineered consortia (cross-feeding E. coli pairs, bioremediation
communities) are designed to be stable - they must keep their species
coexisting through environmental noise. Stability here has a precise
dynamical-systems meaning: do the community's species abundances return
to a coexistence equilibrium after a perturbation, or does one species
take over / the community collapse?

### Mathematical intuition
A community of N species is modelled with a competition Lotka-Volterra
system:

    dx_i/dt = x_i * (K - x_i - sum_j C[i,j] * x_j)

where x_i is abundance, K is carrying capacity, and C[i,j] is how species
j limits species i (the **interaction matrix**). Diagonal C[i,i] is
self-limitation; off-diagonals >= 0 are competition; a negative
off-diagonal is mutualism (cross-feeding). The equilibrium of this system
- which species survive and at what mass - is a function of C alone.
Stability near equilibrium is read from the Jacobian: a community is
locally stable when the dominant eigenvalue of the Jacobian has negative
real part.

### Implementation insight
The pilot builds two 5-species communities that differ only in
architecture: "balanced" (moderate symmetric competition 0.3 plus one
mutualism pair at -0.2) vs "hypercompetitive" (strong symmetric
competition 0.9, no mutualism). Both are integrated to equilibrium with
Euler steps and a small-abundance clip; the question is which architecture
sustains more mass and more species.

## 2. Resilience vs stability: two different readouts

### Why they are different
- **Stability** (equilibrium property): does the community settle to a
  coexistence state at all? Measured at equilibrium, no perturbation.
- **Resilience** (dynamical property): after a push, how much is
  retained? Measured as a trajectory property.

The pilot's resilience readout: integrate to equilibrium, apply a
multiplicative environmental push (each species scaled by 1 + 0.10 *
N(0,1)), re-integrate to a new steady state, and report the mass ratio

    resilience = final_mass / equilibrium_mass

A value near 1.0 means the community recovered; a low value means the
push caused net loss. Species richness (count of species above a
relative-abundance floor) is the coexistence readout; total equilibrium
mass is the function readout.

### How a completed version would build it
Estimate the real interaction matrix C from data - regression on
abundance time-series (or Granger-style analysis of a consortia dataset) -
then run the same readouts plus the eigenvalue stability check, on a
genuine community with a measured collapse metric.

## 3. Interaction architecture as a predictor of resilience

### The idea
If resilience (and equilibrium mass, richness) is a function of C, then
network architecture should predict performance *without simulation*: the
pilot tracks a single architecture summary, net interaction strength
`sum |C|`, alongside the three readouts. The literature expectation is
that moderate, asymmetric, mutually supported architectures coexist better
than strong symmetric competition; the protocol tests that in the toy and,
later, on real consortia.

### How we build it
1. For each architecture: equilibrium mass, richness, resilience (above).
2. Correlate the readouts with architecture summaries (net interaction
   strength, eigenvalue spectrum of C) across a grid of architectures.
3. The multi-parameter version (the audit's contribution): sweep
   temperature / carbon source / immigration rate *simultaneously*,
   score each grid point by "all species coexist above a floor after a
   fixed number of generations", and map which network motif (pairwise
   mutualism, chain, hub) maximises that robustness score.

## 4. How we evaluate this work

### Success criteria
1. Both toy architectures settle to a well-defined equilibrium and the
   three readouts (mass, richness, resilience) can be computed without
   numerical failure.
2. Readouts track architecture: net interaction strength differs between
   the two communities and correlates with at least one readout.
3. Real-data stage: interaction matrix estimated from a real consortia
   time-series; the same readouts computed on measured dynamics.

### Discussion questions
1. Does a community with more mutualism pairs always resist a push better,
   or can mutualisms create fragility (one species' collapse starves its
   partner)?
2. Which is the more informative single readout for design - equilibrium
   mass, richness, or post-push recovery - and when do they disagree?
3. If the Jacobian eigenvalues say "stable", can a large real
   perturbation still collapse the community? (Stability is local; what
   does the basin of attraction look like?)
