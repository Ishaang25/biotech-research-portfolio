# Learning Log - Project 05: Active Learning for Gene Perturbation Experiment Selection

**Scope note:** The implemented core (`src/core.py`) works on a seeded
synthetic candidate pool; it teaches the acquisition-function math, not a
biological result. A completed version would close the loop on a real
surrogate model (e.g. GEARS) over the Replogle K562 CRISPRi dataset
(GEO GSE153130), running top-k, feeding the measured response back into
the posterior, and comparing sample efficiency against random and
top-impact baselines.

## 1. The Experiment-Selection Problem: Why Not Just Run Everything?

### Biological motivation
A CRISPR screen over 1,000 genes in 10 conditions is 10,000
experiments; combinatorial perturbations (pairs of 50 genes) are 1,200
per condition. Every experiment costs guides, plate space, time, and
sequencing. **Active learning** (sequential experimental design) asks:
given a surrogate model of the perturbation-response landscape, which
untested experiment maximizes what we learn per unit cost? Francis et
al. (2023) showed this idea cuts the number of CRISPRi experiments
needed for equivalent network inference by 60-80% versus random.

### Mathematical intuition
Each candidate x has a posterior over its true response: mean m(x) and
uncertainty sigma(x). An experiment "pays off" when the response is
informative *and* its effect on the quantity we care about is large.
The two standard building blocks:

- **UCB (Upper Confidence Bound)**: pick the candidate with the
  optimistic bound
      UCB(x) = m(x) + kappa * sigma(x)
  The kappa * sigma term is the exploration bonus: high uncertainty
  means more to learn. kappa trades exploitation (high m) against
  exploration (high sigma).
- **Expected Information Gain (EIG)**: the expected reduction in
  posterior entropy from one measurement. For a Gaussian surrogate with
  observation noise sigma_n, measuring x with posterior variance s2
  updates the variance to s2 * sigma_n^2 / (s2 + sigma_n^2); the
  expected entropy reduction is
      EIG(x) = 0.5 * s2 * sigma_n^2 / (s2 + sigma_n^2)    (in nats)
  EIG saturates: as s2 grows large, EIG -> 0.5 * sigma_n^2, so it
  ranks candidates by *useful* uncertainty, not raw uncertainty.

Our combined acquisition adds exploit and cost on top:
      score(x) = EIG(x) + m(x) + kappa * sigma(x) - cost_weight * cost(x)

## 2. Query Efficiency: The Metric That Actually Matters

### Why it matters
"Better acquisition" is meaningless without a budget comparison. The
standard object is the **learning curve**: expected improvement in the
held-out readout (e.g. RMSE on the untested portion of the dataset, or
network-recovery quality) after q experiments, for the acquisition
policy vs baselines:
    random, top-impact (argmax m only), top-uncertainty (argmax sigma
    only), and the full combined score.
A good policy dominates random at equal q, and reaches a fixed error
target with fewer experiments - the "sample complexity" of the task.
The audit's concrete plan evaluates on a held-out slice of Replogle
K562 CRISPRi, where "running" the selected experiments means looking
up their true responses from the held-out data (simulation of the lab).

### Implementation insight
`rank_candidates` returns a deterministic top-k shortlist (stable
ties, descending). Two design notes worth keeping: the cost term is a
single scalar, whereas real experiments have multi-dimensional cost
(guide availability, knockdown efficiency, turnaround time); and the
whole score assumes the surrogate's uncertainty is *valid* - an
overconfident surrogate (low sigma everywhere, cf. P04) makes the
exploration bonus vanish and quietly degenerates to top-impact.

## 3. The Closed Loop, and Its Failure Mode

### How a real loop works
1. Rank untested candidates by acquisition score.
2. Run (or, in simulation, look up) the top-k.
3. Update the surrogate posterior with the new (x, y) pairs.
4. Re-rank; repeat until a budget or stopping rule.
The stopping rule matters: pure EIG keeps picking the last
high-uncertainty candidate forever; in practice one stops when the
expected gain per dollar drops below a threshold.

### The calibration trap
Active learning on biological surrogates fails silently when the
surrogate's uncertainty is miscalibrated: a model that is wrong *and*
says it is certain reports tiny sigma, so EIG treats it as already
known and never re-measures it. The acquisition inherits the surrogate's
calibration (P04's ECE/CIR metrics are the diagnostic), which is why
the audit lists heteroscedastic response variance (different genes have
different effect variances) as the main unhandled assumption in the
field.

## 4. How We Evaluate This Work

### Success criteria
1. 3-4 acquisition policies compared on a held-out CRISPRi benchmark,
   reporting learning curves of expected improvement in the held-out
   readout vs q experiments.
2. Sample-complexity numbers: experiments to reach a fixed quality
   target for each policy vs random.
3. A deterministic, seeded pipeline: same seed, same shortlist
   (the current test suite checks monotonicity, determinism, top-k,
   and cost-penalty effects on synthetic candidates).

### Discussion questions
1. Is the EIG + UCB combination redundant (UCB already rewards
   sigma)? Which term wins, and can we drop one?
2. How should the budget be allocated across *gene pairs* if the
   combinatorial space is 100x larger than single knockdowns?
3. What happens to the learning curve if 20% of the surrogate's
   "uncertainty" labels are systematically wrong (miscalibrated)?
