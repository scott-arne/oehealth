# `protein_health` nests `protein_geometry`

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 2)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish

## Decision

**`protein_health` nests `protein_geometry`.** The suite's children are
the `protein_geometry` suite followed by the five new assessments, so the
geometry results keep their own block in the JSON and the status is the
worst child's. Rejected: a flat list of all ten checks (it repeats the
geometry list and loses the `protein_geometry` grouping).

## What implementation changed

No change.
