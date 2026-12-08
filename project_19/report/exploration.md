# P19 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
In a wastewater metagenomic sample, can a detector flag a *sudden influx* of
a specific antibiotic-resistance gene (ARG) that signals a rising
public-health threat — AND attribute it to the right ARG — where a naive
"total resistance-gene load" baseline cannot?

## What exists
- `scripts/exp19_wastewater_amr.py` — synthetic weekly ARG-abundance time
  series for several ARGs. Two background ARGs drift up slowly; one target
  ARG jumps sharply in the final weeks. Compares a naive total-ARG-load
  detector against a per-ARG z-score detector. The differentiator is
  **attribution**: only the per-ARG method names the culprit ARG; the
  aggregate is swamped by background drift.

## Honest status
- **Synthetic abundance series only.** No real metagenome, no real ARG
  annotation.
- Demonstrates the *per-ARG attribution-over-aggregate protocol*, not a
  real surveillance finding.
- A real version needs: sequenced wastewater metagenomes + ARG annotation
  (e.g. CARD) + temporal cross-validation, with per-gene z-scores vs history.

## Do not
- Do not present the hit-rate / attribution as a real wastewater result.
- Do not label this complete.
