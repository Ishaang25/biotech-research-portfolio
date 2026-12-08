# Learning Log - Project 19: Wastewater AMR Metagenomics Detection

This project is currently **exploratory**: one small synthetic detector
experiment (`scripts/exp19_wastewater_amr.py`), no real metagenome or ARG
annotation. The protocol below is what a completed version would do; the
hit rates and attribution results are a method demonstration, not
surveillance findings on real wastewater.

## 1. Wastewater as a sentinel for antimicrobial resistance

### Biological motivation
Wastewater is where a city's (or hospital's) shed antimicrobial-resistance
genes (ARGs) pool. Detecting a rising ARG signal in wastewater - days to
weeks before it shows up in clinical isolates - turns routine sewage
surveillance into an early-warning public-health instrument. The
computational problem: a metagenomic sample yields a catalogue of
ARGs and their relative abundances, and the detector must separate a
*real surge of one resistance mechanism* from normal background churn.

### Mathematical intuition
For each ARG a, the sample gives a log-abundance x_a. A surge means the
distribution of x_a has shifted relative to its own history. The natural
statistic is the standardised deviation (z-score) of the latest sample
against the ARG's historical baseline - the same "change-point vs
history" logic used in many time-series alarms. The interesting part is
that there are *many* ARGs simultaneously, each with its own history.

## 2. Per-gene z-score attribution: the core detector

### Why attribution matters
The naive baseline is total ARG load: sum abundance across all ARGs and
z-score that against its history. It will fire on *any* drift - a slowly
rising background, a batch artefact, seasonality. And even when it fires,
it cannot say *which* resistance gene is the culprit. Attribution -
naming the ARG - is what makes the alarm actionable for a public-health
response.

### Formula
For ARG a, let h be the last H historical weeks and x_a the current
sample:

    z_a = (x_a - mean(h_a)) / (std(h_a) + eps)

Alarm = max over a of z_a exceeds threshold. The culprit is
argmax_a z_a. The +eps avoids division by near-zero variance when an ARG
is nearly absent. The pilot evaluates two detectors: total-ARG-load
z-score (naive) vs per-ARG z-score with max over genes, and measures
(a) final-week hit rate and (b) baseline false-alarm rate over the
pre-influx weeks. The differentiator is the culprit name the per-ARG
method outputs.

## 3. Designing a surveillance detector: background drift vs real surge

### Why it matters
Real wastewater ARG load drifts slowly upward for years (antibiotic use,
selection pressure). A detector tuned to flag slow global drift will
either miss a sharp single-ARG surge (it is small relative to the total)
or raise constant alarms on the drift. The pilot plants exactly this
confound: two background ARGs drift up slowly while one target ARG jumps
sharply in the final weeks.

### How a completed version would build it
1. Longitudinal wastewater metagenomes (a public SRA study), ARG
   annotation against a reference catalogue (CARD or NCBI AMR).
2. Per-gene z-score against a rolling historical window; report baseline
   false-alarm rate over pre-event weeks and attribution of the event.
3. Temporal cross-validation: the detector is fit on the history window
   only and tested on future weeks - never on the surge it is trying to
   detect.

## 4. How we evaluate this work

### Success criteria
1. The per-ARG z-score detector flags the planted surge and names the
   correct ARG; the naive total-load detector cannot name it.
2. Baseline false-alarm rate over pre-influx weeks is quantified and
   reported for both detectors.
3. Real-data stage: detector on actual wastewater metagenomes with a
   documented annotation pipeline and temporal cross-validation.

### Discussion questions
1. How long should the history window be - long enough to establish
   baseline, short enough to adapt to genuine slow drift without masking
   a surge?
2. Should attribution use z-scores, or a change-point test (CUSUM) that
   is more sensitive to persistent small shifts?
3. What ground truth exists for "this ARG surged clinically" in real
   data, and how would you build the evaluation when no surge happened?
