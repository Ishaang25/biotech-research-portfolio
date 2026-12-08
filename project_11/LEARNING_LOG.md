# Learning Log - Project 11: Multi-objective Protein Mutation Optimisation

## 1. Multi-objective optimisation and the Pareto front

### Biological motivation
A protein engineer rarely wants one property maximised. A biocatalyst should be
thermally stable, catalytically active, and (for some targets) still bind well -
and improving one property typically costs you on another. Single-objective
predictors (ProteinMPNN foldability, ESM scores, single-assay DMS scores) force
you to collapse all of this into one scalar. Multi-objective optimisation keeps
the objectives separate and asks: which mutations are simultaneously
non-compromised across stability, activity, and binding?

### Mathematical intuition
Given objectives f1, f2, f3 (say: -ddGstability, -kcat, -log KD), a design
x dominates y if x is at least as good on every objective and strictly better
on at least one. The **Pareto front** is the set of non-dominated designs: the
boundary of what is simultaneously achievable. Every point on it is a
legitimate trade-off candidate; nothing off it can ever be optimal.

### Implementation insight
In `src/pareto_optimization.py`, objectives are plug-in callables
`f(seq) -> float` (higher is better), negated internally so the optimiser
minimises. The NSGA-II runner (`nsga2_run`) encodes candidate sequences as
indices into a pool of initial sequences plus mutated variants, so the search
space is discrete and the optimiser is generic over the oracle.

## 2. NSGA-II: non-dominated sorting and crowding distance

### Why it matters
Gradient descent needs one scalar loss; with 3 competing objectives there is no
single descent direction. NSGA-II (a genetic algorithm) is the standard
replacement: it evolves a population and selects by **rank**, not by one value.

### How it works
1. Evaluate the whole population on all 3 objectives.
2. Sort into fronts: F1 = all non-dominated points; F2 = points non-dominated
   among the rest; and so on.
3. When filling the next generation, take whole fronts in order.
4. If a front must be split, keep the most "crowded" region by
   **crowding distance** (distance to neighbours in objective space) - this
   spreads solutions along the front instead of stacking them.

Result: after enough generations the population converges to an approximation
of the whole Pareto front, not to one point on it.

## 3. Hypervolume: scoring an entire Pareto front

### Why a front-level metric
Comparison of two fronts is not pointwise (each front has different trade-off
mixes), so we need a single number that rewards fronts that are simultaneously
broad (cover the full trade-off range) and close to the ideal corner.

### Formula
The **hypervolume (HV)** indicator measures the volume of objective space
dominated by the front relative to a reference point r (chosen strictly worse
than all points, e.g. 10-20% beyond the worst value):

    HV = Vol( union over front points p of box(p, r) )

For the 3-objective pilot, `hypervolume_indicator` computes this exactly by
**slab decomposition**: sort points by obj1, and for each slab between
consecutive obj1 values, integrate the exact 2-D HV of the active points'
(obj2, obj3) projections times the slab width. A non-dominated point adds no
extra volume; a point outside the reference box contributes 0.

### Reading it
Larger HV = the front encloses more "good" objective space. It is the
community-standard single-number comparison between optimisation runs. (The
pilot is validated analytically: a single point (0.5, 0.5, 0.5) vs reference
(1,1,1) gives exactly 0.5^3 = 0.125.)

## 4. Knee points: where should the engineer actually build?

### Idea
The Pareto front can have dozens of candidates; wet-lab validation is
expensive. **Knee points** are the "elbows" of the front - places where one
more unit of cost buys very little improvement on the other objective.
`find_knee_points` uses the normalized distance-to-extreme-segment heuristic:
normalize objectives to [0,1], draw the segment between the two extreme
front points, and pick the point(s) with maximum perpendicular distance.

### Evaluation design
Because there is no experimental ground-truth Pareto frontier for real
proteins, the benchmark compares optimisation methods against each other:
naive weighted-sum (one fixed scalar -> one point on the front), NSGA-II
(the whole front), and a random baseline - scored by HV and by how close the
knee points land on an independently known elbow.

## 5. How we evaluate this work

### Success criteria
1. Exact HV implementation matches closed-form values on synthetic fronts.
2. Knee detection recovers a planted elbow on a convex synthetic front.
3. NSGA-II runner works end-to-end on a candidate pool and reports HV + knees.

### Discussion questions
1. Is HV the right single number for a 3-objective front, or should we also
   report the spread (e.g. epsilon) along the front?
2. What changes when two of the three objectives are predicted by the same
   underlying predictor - does the fake trade-off inflate HV?
3. Does a knee point from predicted objectives transfer to a knee point on
   experimentally measured objectives?
