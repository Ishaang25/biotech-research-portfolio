# Learning Log - Project 02: Virtual-Cell Model Failure Under Distribution Shifts

**Status note:** This project is currently exploratory. The existing
experiment (`scripts/exp02_virtualcell_ood.py`) trains a synthetic ridge
model on a synthetic cell-state manifold and measures error against an
induced mean shift. It teaches the OOD-evaluation *protocol*; it is not a
study of Geneformer or scGPT. A completed version would run 3-4
virtual-cell tools on 3-5 real distribution shifts (species, tissue,
disease, batch) over public Perturb-seq and atlas data.

## 1. Distribution Shift: Why In-Distribution Scores Lie

### Biological motivation
A virtual-cell model trained on, say, healthy human PBMCs is often asked
about a cancer cell line, a mouse pancreas, or a batch from a different
lab. Performance on held-out data from the *same* distribution measures
interpolation; it says nothing about these shifted questions. For drug
discovery, an over-optimistic OOD prediction can send an entire screening
campaign the wrong way.

### Mathematical intuition
Let training data come from P_train(X, Y) and test data from P_test. A
shift is any difference between the two. Two canonical decompositions:
- **Covariate (feature) shift**: P_test(X) differs from P_train(X) while
  the response function E[Y | X] is unchanged. Error grows because the
  model extrapolates outside its data.
- **Concept shift**: even the conditional E[Y | X] changes (e.g. a
  perturbation acts differently in a different cell type). No amount of
  more training data in P_train fixes this; the model has to be
  retrained or re-prioritized.

A useful scalar summary of covariate shift is the distance of a test point
to the training manifold, e.g. its k-nearest-neighbor distance in the
training feature space, or a maximum-mean-difference divergence between
training and test feature distributions. The experiment's mean-shift
parameter is a controlled version of exactly this: pushing test features
farther from the training centroid simulates a platform or species shift.

## 2. The OOD Gap and Error-vs-Shift Curves

### Why it matters
The central quantity is the **generalization gap**:

    gap = error(P_test) - error(P_train-held-out)

for each shift axis, measured with a fixed response metric (RMSE for
expression prediction, accuracy or AUC for cell-type classification).
Plotting this against shift magnitude (the "error vs shift" curve the toy
experiment produces) answers a practical question: *how far* can we push a
model before it stops being trustworthy? The curve's shape matters -
a model whose error stays flat to shift 2 and then cliffs is different
from one that degrades linearly, and the cliff location is the usable
operating range.

### Implementation insight
Two rules keep the protocol honest:
- The shift must be **induced**, not discovered: you control the shift
  magnitude (here: a mean shift in feature space; in real data: species
  or batch as the shift axis), so you can report error *against* it.
- In-distribution and OOD test sets must be scored with the *same*
  metric on the *same* readout, or the gap is confounded with
  readout differences.

## 3. OOD Detection: Uncertainty as a Flag

### The idea
If we cannot avoid OOD queries, we can at least flag them. The toy
experiment uses a residual-magnitude proxy: mean |prediction - truth| on
test cells against a baseline (mean residual on training cells). When the
test residual exceeds a fixed multiple (1.5x) of the training baseline,
the test cells are marked detectably OOD.

### Mathematical intuition
For a well-specified model under P_train, residuals are centered near
zero with known spread. Under shift, extrapolation error grows the
further test features sit from the training support, so residual
magnitude becomes a monotone function of distance-to-training-manifold -
which is precisely what an OOD detector wants. In a real virtual-cell
model the analogues are: predictive posterior variance (Bayes models like
scVI), MC-dropout or ensemble disagreement (neural models), and k-NN
distance in latent space. Each is only as good as the model's
calibration: an overconfident model that outputs tiny variance everywhere
makes the uncertainty flag useless (this connects directly to P04's
calibration work).

## 4. How We Evaluate This Work

### Success criteria
1. A benchmark suite of 3-5 shift axes with error-vs-shift curves for
   3-4 models, all metrics pre-registered.
2. OOD detectors compared by AUROC against the known shift labels (we
   know which shifts we induced, so detector quality is measurable).
3. A failure-mode characterization: which cell types / pathways lose
   accuracy first, i.e. where the gap is concentrated.

### Discussion questions
1. Does the OOD gap correlate with shift direction, or only magnitude?
2. Which uncertainty proxy (posterior variance, k-NN distance, ensemble
   disagreement) flags OOD cells most reliably for this data?
3. If we fine-tune the model on a little OOD data, does the error-vs-shift
   curve improve or just move the cliff?
