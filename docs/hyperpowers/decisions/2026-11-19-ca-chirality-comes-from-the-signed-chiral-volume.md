# CA chirality comes from the signed chiral volume

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-19-protein-health-design.md (decision 8)
- Recorded: 2026-11-19; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-19-protein-health.md removed at finish

## Decision

**CA chirality comes from the signed chiral volume.** V = (N−CA)·[(C−CA)
× (CB−CA)] is positive for L residues (all 42 crambin residues with a CB
give 2.25 to 2.85 Å³), and V < 0 is an ERROR. Rejected: relying on the Cβ
deviation, which also flags an inverted CA but does not name the cause.

## What implementation changed

No change.
