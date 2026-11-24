# Planar groups come from three graph rules, judged by distance to the best plane

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 8)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish

## Decision

**Planar groups come from three graph rules, judged by distance to the
best plane.** The groups are aromatic rings of five or six atoms with the
heavy atoms bonded to them, non-aromatic double bonds between C, N, O and
divalent S with their heavy neighbours, and amide-like groups (stated
exactly under `ligand_planarity`). A group's largest atom distance from
its least-squares plane of 0.10 Å or more is a WARNING and 0.25 Å or more
an ERROR. 0.25 Å is the PoseBusters limit, which every crystal ligand in
its Astex Diverse and PoseBusters Benchmark sets passes by a wide margin
(Buttenschoen, Morris and Deane, Chem. Sci. 2024, 15, 3130); 0.10 Å is
five times the 0.020 Å plane `dist_esd` of the CCP4 monomer library (for
example `PHE.cif` and `ATP.cif` in CCP4 9). Rejected: PoseBusters' groups
alone, aromatic rings and C=C bonds (they miss carbonyls and amides);
planarity judged against a relaxed copy of the ligand (deferred with
decision 9).

## What implementation changed

Plan 1 did not implement this decision: there are no planar groups, plane fit or planarity assessment yet. It supplies the working copy, with OpenEye aromaticity and a map from each copy atom to its original atom, which those groups will be built on.
