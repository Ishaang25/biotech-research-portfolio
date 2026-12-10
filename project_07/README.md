# Project 07 — Cancer Escape Routes under Drug Pressure (Exploratory)

**Domain**: oncology / evolutionary dynamics · **Tier**: exploratory — a
self-contained toy mini-experiment, **not** a completed study.

## Research question
Under drug pressure, do resistant cells reach a resistant state via multiple
distinct routes, and are those routes **branch-specific** (different
intermediate states gate different escapes)?

## What exists
- `scripts/exp07_escape_routes.py` — a toy Markov fitness landscape over
  {sensitive, R1, R2, resistant} with branch-specific transition
  probabilities. A bug found and fixed on the final run: Markov rows not
  summing to 1; the route metric was corrected to an entry-attribution that
  reveals a degenerate readout (an honest negative, kept as a finding).

## Honest status
- **Toy Markov landscape only. No real longitudinal sequencing, no real
  escape trajectories.** It demonstrates the *route-reconstruction
  protocol* (branch-specific transitions as the recoverable signal), **not**
  a real evolutionary-escape finding.
- Do **not** present the route distribution as a real experiment's result,
  and do not label this project complete.

## Reproduce
```bash
cd project_07 && python scripts/exp07_escape_routes.py   # stdlib only
```

## Read first
`report/exploration.md` (exploration log), `novelty_audit.md`, `scoring.md`.
