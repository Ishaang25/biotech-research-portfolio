# Learning Log - Project 14: Docking False-Positive Prediction

## 1. Why docking fails: the false-positive problem

### Biological motivation
Molecular docking (AutoDock Vina, GNINA, ...) is the cheap pre-filter of
structure-based drug discovery: thousands of ligands docked into a protein
pocket, ranked by predicted binding energy. But docking programs routinely
predict strong scores for molecules that do **not** bind - false positive
rates of 50-80% are commonly reported in virtual screening. A false positive
costs a week of chemistry and synthesis; a false negative may discard a real
hit. Understanding *when the docking result itself is unreliable* is a
different problem from improving docking scores.

### Mathematical intuition
Treat each docking run as a sample with pose-level features (docking score,
hydrogen-bond count, steric complementarity, pocket volume/SASA, ligand MW,
logP, HBA/HBD counts) plus metadata (which program, target class). The label
"is a true experimental binder?" turns this into binary classification. The
interesting signal is not "which molecules bind" (docking already says that)
but "which predictions are trustworthy" - e.g. a great score from a program
that is systematically optimistic on this target class is exactly the
false-positive pattern.

## 2. Leave-program-out cross-validation: anti-leakage by design

### Why it matters
The biggest leak in this project would be program-specific score bias. Each
docking program has its own score scale and failure style; a classifier
trained on Vina+GNINA poses and tested on the same programs can simply
memorise "Vina scores above -9 are usually false positives" - which tells us
nothing about docking in general.

### How we build it
`leave_program_out_cv` uses **GroupKFold with the docking program as the
group**: in each fold, entire programs are held out. The model trains on one
set of programs and must identify false positives on a program it has never
seen. This is the same logic as leave-one-cell-type-out in genomics or
leave-one-patient-out in clinical ML - the unit of generalisation is the
*producer* of the data, not individual samples. A per-program base-rate
audit (how often each program is optimistic) is needed first, otherwise the
pooled AUROC mixes base rates with skill.

### Implementation
`src/docking_fp.py` builds a 9-feature vector per pose and trains a
`GradientBoostingClassifier` per fold, reporting pooled AUROC + F1.

## 3. Calibration: mass-weighted ECE for false-positive confidence

### Why it matters
A detector that says "85% confident this is a false positive" must actually
be wrong ~15% of the time when it says that. Raw AUROC ignores how far off
the probabilities are; calibration tells us whether the alarm level can be
trusted for triage (which hits to send to synthesis).

### Formula
We use **expected calibration error**, mass-weighted over equal-width
probability bins b (this is the standard ECE; an unweighted mean over bins
over-weights sparse bins and does not match it):

    ECE = (1/N) * sum over bins b of  n_b * | meanconf_b - fracpos_b |

where N is the total sample count, n_b the number of samples in bin b,
meanconf_b the mean predicted probability in the bin, and fracpos_b the
observed positive (true-binder) fraction in the bin. Pairs with Brier score
`mean((p - y)^2)` for a proper scoring-function view. Bins are built
manually because sklearn's `calibration_curve` does not return per-bin
counts - the pilot version actually shipped with this bug and the test that
caught it (sparse-bin ECE inflated) is part of the lesson.

## 4. How we evaluate this work

### Success criteria
1. A planted "good score + H-bonds -> true binder" signal is recoverable
   under leave-program-out on unbiased synthetic programs.
2. An overconfident (miscalibrated) predictor gets a clearly worse ECE than
   a class-tracking one (0.42 vs 0.10 in the pilot).
3. Single-class held-out folds are recorded as NaN, not fatal.

### Discussion questions
1. Should the hold-out be at program level, target-class level, or both -
   and what does each measure?
2. If two programs agree on a pose, does that agreement carry calibration
   information?
3. When do the real DUD-E decoys (designed to match actives' physical
   properties) under-represent real-world false positives, and how would
   LIT-PCBA-style screening data change the base rates?
