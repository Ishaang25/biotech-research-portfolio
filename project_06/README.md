# Project 06 — Cancer Drug-Resistance Context Vulnerability (Exploratory)

**Domain**: oncology / drug-response · **Tier**: exploratory — a
self-contained synthetic mini-experiment, **not** a completed study.

## Research question
Does a drug's effect depend on *molecular context* (co-mutation / copy-number
background), not just the target's presence — i.e. is there a **conditional
dependency** (a "context gate")?

## What exists
- `scripts/exp06_context_vulnerability.py` — a synthetic context-gate
  experiment. Sensitivity is defined as "target ON AND context OFF"; a
  context-unaware model is compared to a context-aware one.

## Honest status
- **Synthetic context-gate only. No real drug-response labels.** It
  demonstrates the *conditional-dependency protocol* (condition on genomic
  background, not the target alone), **not** a real drug-vulnerability
  finding.
- Do **not** present the accuracy gap as a real screen's result, and do not
  label this project complete.

## Reproduce
```bash
cd project_06 && python scripts/exp06_context_vulnerability.py   # stdlib only
```

## Read first
`report/exploration.md` (exploration log), `novelty_audit.md`, `scoring.md`.
