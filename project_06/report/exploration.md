# P06 — Exploration log (EXPLORATORY ONLY, not a completed study)

**Status:** exploratory. One small reproducible experiment; no real data.

## Research question
Does a drug's effect depend on molecular context (co-mutation / copy-number
background), not just the target's presence — i.e. is there a *conditional
dependency* (context gate)?

## What exists
- `scripts/exp06_context_vulnerability.py` — a synthetic context-gate
  mini-experiment. Sensitivity is defined as "target ON AND context OFF".
  A context-unaware model (predicts sensitivity from target ON alone) is
  compared to a context-aware model (predicts the gate); the unaware model
  systematically misclassifies target-ON/context-ON lines.

## Honest status
- **Synthetic context-gate only.** No real essentiality/drug screen.
- Demonstrates the *conditional-dependency protocol* (condition on genomic
  background, not the target alone), not a real drug-vulnerability finding.
- A real version needs: drug-sensitivity screens (e.g. CCLE/GeneRPPA +
  drug IC50) + matching genomic context (mutations/copy-number), and a model
  that conditions on context with an ablation comparing aware vs unaware.

## Do not
- Do not present the accuracy gap as a real screen's result.
- Do not label this complete.
