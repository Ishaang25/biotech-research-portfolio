# Learning Log - Project 20: Neural Population Coding Robustness

This project is currently **exploratory**: one small synthetic decoding
experiment (`scripts/exp20_population_coding.py`), no real
electrophysiology or calcium-imaging data. The protocol below is what a
completed version would do; the R^2 values are a method demonstration, not
a result on a real neural population.

## 1. Population coding: a stimulus lives in a population, not one neuron

### Biological motivation
A single neuron's response to a stimulus is noisy; information about the
stimulus is carried by the *pattern across many neurons*. The decoder
question - given a population response vector r, what stimulus s was
present? - is the basic tool of population coding analysis. But real
recordings are not clean: observation noise, occasional dead or
unrecorded units, slow gain/offset drift in hardware or physiology. The
project asks how much of that variability a decoder tolerates, and whether
a more **redundant** code (more, broader-tuned units per signal) degrades
more gracefully than a compact one.

### Mathematical intuition
A linear population code: a scalar stimulus s in [0,1] is encoded by M
units with Gaussian tuning,

    r_i(s) = exp( -0.5 * (s - c_i)^2 / w^2 )

where c_i is unit i's preferred stimulus and w the tuning width. A
**ridge regression** decodes s from r:

    w = (X^T X + lambda I)^-1 X^T s

fit on a set of training stimuli, and prediction accuracy is scored by
R^2 against held-out stimuli.

## 2. R^2: the decoding readout, and why we floor it

### Formula

    R^2 = 1 - SS_res / SS_tot
        = 1 - sum((pred - s)^2) / sum((s - mean(s))^2)

R^2 = 1 is perfect reconstruction; R^2 = 0 is "no better than guessing
the mean"; negative R^2 means the decoder is *worse* than the mean.
The pilot reports R^2 **floored at 0** (`max(0, R^2)`), which is the
standard convention for reporting: a decoder that beats chance has R^2 in
[0,1]; one that does not is reported as 0, not as a negative number.

## 3. Redundancy vs variability robustness

### The hypothesis
A **compact** code (few, sharply-tuned units - small w, small M) encodes
s precisely but is fragile: lose one unit, drift one gain, and the
response vector changes a lot relative to the code's structure. A
**redundant** code (many, broad-tuned units) encodes s with more
correlated units; a perturbation to any few units changes little of the
overall pattern, so the decoder degrades more slowly.

### How we build it
Inject variability in four regimes and measure R^2 for each:
1. **Clean**: no variability, baseline.
2. **Additive noise**: observation noise on every response.
3. **20% dropout**: a random 20% of units are missing.
4. **Gain/offset drift**: per-unit multiplicative gain and additive
   offset (mild hardware/physiology drift).

Then compare compact (M=8, w=0.06) vs redundant (M=40, w=0.22) codes.
The readout is *how much* R^2 drops under each regime - the redundant
code should keep higher R^2 under noise and dropout.

### Why it is a protocol, not a finding
Because the code is synthetic (Gaussian tuning, ridge decoder, planted
variability), the numbers prove the pipeline works and the redundancy
effect is present in this constructed setting. They are not a claim about
any real cortical or retinal population.

## 4. How we evaluate this work

### Success criteria
1. Clean-code R^2 is high for both motifs (the decoder works on
   well-behaved data).
2. Under noise and dropout, the redundant motif retains more R^2 than the
   compact motif - the redundancy->robustness ordering holds.
3. Real-data stage: run the same decoder on a genuine population
   recording set with controlled variability, and report the
   reproducibility curve (decoding accuracy vs number of animals/
   sessions).

### Discussion questions
1. Is redundancy the only thing that buys robustness - does *broadness*
   of tuning (large w) do more than mere unit count?
2. How many animals/sessions does it take for a population-level
   conclusion to stop being noise-dominated (the audit's open question)?
3. Can a decoder be built that explicitly models gain/offset drift,
   instead of just tolerating it?
