# The tests rest on real ligands, one test molecule per Allen row, and the paper

- Status: accepted
- Spec: docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md (decision 10)
- Recorded: 2026-11-24; notes from the branch diff at finish; plan docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md removed at finish

## Decision

**The tests rest on real ligands, one test molecule per Allen row, and
the paper.** Ligands from public PDB entries (wwPDB data is CC0), read
from PDB files, are the assessment fixtures; each usable Allen row has an
example molecule on which it must win; and the PDF check runs whenever
the PDF is available. Rejected: synthetic ligands built with a conformer
generator (they add a dependency and do not exercise OEChem's PDB bond
perception).

## What implementation changed

Partly implemented. The fixtures are committed under `tests/data/`: `1A6M.pdb`, `1IEP.pdb`, `1IGT.pdb`, `6LU7.pdb` and `STI_ideal.sdf`. Their working-copy sizes and eligible and matched bond counts are pinned in the `WorkingCopy.*` and `AllenMatcher.*` tests. `tests/cpp/allen_1987_examples.h` is generated from the CSV and gives one example molecule per usable row, and the per-row tests require each row to win on it. The PDF check exists as `scripts/check_allen_1987.py`. The assessment fixtures, the distortion tests, the rules tests and the suite tests are Plan 2's.
