# Ligand Geometry Checks: Design

Date: 2026-11-21
Status: approved design

## Goal

The first two rounds built the assessment framework, five geometry checks
(`protein_geometry`) and six protein health checks (`protein_health`), all
limited to the 20 standard amino acids except `clashes`, `valence` and
`atom_integrity`. The project goal next names ligand geometry. This round
adds two checks for the small molecules in a structure and a suite that
groups them:

- `ligand_bond_lengths`: bond lengths compared with the mean values of
  Allen et al. (1987), "Tables of bond lengths determined by X-ray and
  neutron diffraction. Part 1. Bond lengths in organic compounds", J. Chem.
  Soc., Perkin Trans. 2, S1–S19, doi:10.1039/P298700000S1.
- `ligand_planarity`: aromatic rings and conjugated groups that are not
  flat.
- `ligand_geometry`: a suite of the two.

The checks do not depend on where a structure came from. A docked pose, a
frame from a simulation, a design unit and a deposited PDB entry are
assessed the same way, from the atoms and bonds the molecule carries.

## Scope

In scope:

- The two assessments, each with an options struct, in C++ with SWIG
  bindings and Python re-exports, and `make_ligand_geometry_suite()`.
- A curated copy of the Allen (1987) table, committed as a CSV with one
  SMARTS pattern per usable row, and a script that generates C++ from it.
- A script that checks the CSV against the paper's PDF when the PDF is
  available.
- Ligand fixtures from public PDB entries, and tests.
- README updates, with citations.

Out of scope for this round:

- Bond angles and strain energy. Both are deferred to a round that designs
  strain handling (decision 9).
- Torsion preferences, stereochemistry, and metal coordination geometry.
- Polymer residues: standard and modified amino acids (MSE) and nucleic
  acids. The standard amino acids keep their Engh & Huber checks.
- Bonds to hydrogen.
- Intermolecular contacts, which `clashes` already covers for every atom.
- Reports of any kind.

## Decisions

- **Ligand checks are origin agnostic and use the chemistry the molecule
  carries.** Bond orders, aromaticity and hydrogen counts come from the
  molecule as given, including bond orders OEChem's PDB reader assigned from
  the coordinates; the checks do not look up a ligand by name. When the
  reader infers bond orders wrongly for a badly distorted ligand, the checks
  judge the molecule as the reader understood it, as `clashes` assesses the
  atoms as given. Rejected: chemistry from the wwPDB Chemical Component
  Dictionary (a large external data dependency, and a deposited structure
  and a model of the same complex would be checked differently); different
  handling for modeled and deposited structures (the owner asked that the
  checks "just check the structure it is given").
- **Two assessments in a `ligand_geometry` suite, separate from
  `protein_health`.** `ligand_bond_lengths` and `ligand_planarity` are
  separate `Assessment` subclasses, following the decision "One assessment
  per check", and `make_ligand_geometry_suite()` groups them. Rejected:
  giving `bond_lengths` a second reference for ligands (it would change the
  meaning of results that check already publishes); adding the checks to
  `protein_health` (its name and its recorded scope are protein-only).
- **Ligands are every small molecule.** The checks cover residues that
  OEBio's complex categorization puts in its Ligand, Cofactor, Saccharide
  or Lipid categories or treats as a covalent ligand. Water, metals,
  counter-ions and polymer residues are not covered. A bond is assessed
  when at least one of its atoms is in such a residue and neither is a metal
  or a hydrogen, so a covalent ligand's attachment bond and an N-glycan's
  link to its asparagine are covered. Rejected: every residue Engh & Huber
  does not cover, including modified amino acids and nucleic acids (polymer
  residues need their own crystallographic standards, as the 20 amino acids
  have Engh & Huber); OEBio's Ligand category alone (it leaves out
  cofactors such as heme and NAD, which are often built by hand and worth
  checking).
- **Bond reference values come from Allen et al. (1987).** Each assessed
  bond is compared with the mean `d` and standard deviation `sigma` of the
  table row that describes its chemical environment. The table gives
  crystallographic means from the Cambridge Structural Database for 685 bond
  environments. Rejected: MMFF94 reference bond lengths (`r0` is 1.374 Å for
  an aromatic C–C bond, while MMFF's own minimized geometries put that bond
  at 1.39–1.40 Å); sums of covalent radii by bond order (too crude for
  aromatic and conjugated bonds); targets from an MMFF94 minimization of a
  copy of each ligand (it is half of a local strain calculation and waits
  for the strain round, decision 9); CCDC Mogul (needs a CSD license);
  CCP4 AceDRG's tables (172 MB keyed by AceDRG's own atom types, which
  would have to be reimplemented).
- **The Allen table is a committed, curated CSV, published with a
  citation.** The repository is public, and the RSC states that reusing the
  paper's material needs its permission; the owner decided to commit the
  values with a citation to the paper. The CSV was machine-extracted from
  the PDF by the owner and is committed as
  `src/data/allen_1987_organic_bonds.csv` with added curation columns; a
  committed script generates `src/data/allen_1987.cpp` from it, recording
  the CSV's SHA-256, as the Engh & Huber table records its source's. The
  PDF is not committed. The paper has no machine-readable form, so the
  extraction is verified against the PDF instead: a committed script
  compares every row with the PDF's text layer, and every row it cannot
  match is checked against the page image (see "The Allen table"). This
  does not reverse the decision "Reference tables are generated from
  `standard_geometry.cif`, not transcribed by hand", which concerns the
  Engh & Huber table, for which a machine-readable source exists.
  Rejected: loading the table from a file the user supplies at run time
  (the checks would not work out of the box or in CI); making the
  repository private.
- **The first matching row in the curated file wins.** Every usable row
  carries a SMARTS pattern whose first two mapped atoms are the bond. Rows
  are ordered within each bond type from specific to general, so a row such
  as "C*-Car (overall)" serves as the fallback for its bond type, and the
  first row whose pattern matches a bond gives its reference. Rejected: a
  computed specificity score (harder to review and test than an order);
  averaging every matching row (rows overlap by design, and an average has
  no published meaning).
- **A deviation becomes a finding through a Z-score with a slop added in
  quadrature.** For each bond, σ_eff = √(σ² + slop²) and
  Z = (observed − d) / σ_eff, with slop 0.02 Å by default. |Z| ≥ 4 is a
  WARNING and |Z| ≥ 10 an ERROR, the thresholds `bond_lengths` uses. The
  slop stands for the structure's own coordinate error, which Allen's σ (the
  spread of crystal measurements, as small as 0.003 Å) does not include.
  Rejected: Allen's σ alone (4σ is 0.036 Å for an aryl CH2, a deviation many
  correct models show); a fixed tolerance in Å (it ignores the difference
  between a stiff and a soft bond, and its numbers are not comparable with
  the protein Z-scores).
- **Planar groups come from three graph rules, judged by distance to the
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
- **Bond angles and strain energy wait for the strain round.** Strain
  energy needs a decision on how to relax a ligand and which energy model
  to trust. Allen (1987) has no angles, and the angle source considered
  (an MMFF94 minimization of a copy of the ligand) depends on the same
  relaxation question. The owner chose to design strain first. Rejected:
  MMFF94-based angle targets in this round (they would settle the
  relaxation question by default).
- **The tests rest on real ligands, one test molecule per Allen row, and
  the paper.** Ligands from public PDB entries (wwPDB data is CC0), read
  from PDB files, are the assessment fixtures; each usable Allen row has an
  example molecule on which it must win; and the PDF check runs whenever
  the PDF is available. Rejected: synthetic ligands built with a conformer
  generator (they add a dependency and do not exercise OEChem's PDB bond
  perception).

## Design

### Common rules

Both assessments work on the small-molecule residues defined below, heavy
atoms only. Each is NOT_APPLICABLE when it could assess nothing, with its
count metrics 0 and `message` saying why (messages are given in each
section). Status follows the existing rule: FAIL when any finding is an
ERROR, WARN when any is a WARNING, otherwise PASS.

- Within a residue, an atom whose name repeats an earlier atom's name is
  left out, so with alternate locations kept by the reader the first-listed
  copy is used, as in the protein checks. `atom_integrity` already reports
  the duplicate.
- A measurement with a non-finite coordinate is skipped and not counted
  (decision 11 of the protein health round). A bond length of zero is
  defined and stays an outlier.
- Metals are never part of an assessed bond or a planar group. A metal is
  an atom for which `OEAtomBase::IsMetal()` is true, the test `clashes`
  uses.
- Matching and planarity work on a copy of the molecule whose aromaticity is
  reassigned with OEChem's OpenEye aromaticity model, so a pattern written
  for that model matches however the input was read. Hydrogen counts in
  patterns are total counts (implicit plus explicit), so a ligand gives the
  same result with and without explicit hydrogens.

### Small-molecule residues

A residue is a small molecule when OEBio's complex categorization puts its
atoms in the Ligand, Cofactor, Saccharide or Lipid category, or marks it as
a covalent ligand. A molecule with no polymer, such as a single ligand read
from an SDF file, is one small molecule.

Assumption: OEBio's split options can be configured to select exactly these
categories, including cofactors (a default `OESplitMolComplex` put a heme
residue in its "other" component), and a lone ligand read from SDF is
categorized as a ligand; validate via a probe on the test fixtures before
the first implementation task.

### The Allen table

`src/data/allen_1987_organic_bonds.csv` keeps the extracted columns
unchanged (`Bond`, `Substructure`, `d`, `m`, `sigma`, `q_l`, `q_u`, `n`,
`Note`) and adds:

- `row`: the row's position in the extracted CSV (1 to 742), a stable
  identifier used in findings;
- `smarts`: the pattern, empty for an unusable row;
- `example_smiles`: a molecule with the target bond's atoms mapped 1 and 2;
- `use`: `yes` or `no`, and `reason`, required when `use` is `no`;
- `check`: `text` when the PDF check matched the row in the text layer,
  `image` when it was checked against the page image instead.

Facts about the extraction (2026-11-21): 742 rows, of which 685 carry values
and 57 only point to CSD reference codes ("see CUDLOC ..."); the 57 have
`use = no`. All six numbers of 672 rows match the PDF's text layer. The
other 13 differ through scanning errors in the text layer ("1SO5" for
1.505, "39 1" for 391), as far as inspected; all 13 are checked against the
page images during implementation. Two rows reproduce print errors in the
paper (on page S9, `Car-Cl (o-Cl2)` prints a median of 1.720 above an upper
quartile of 1.717; the aryl nitro N=O row on page S15 does the same) and
are kept as printed; only `d` and `sigma` are used. The CSV's file order is
its matching order.

`scripts/generate_allen_1987.py` writes `src/data/allen_1987.cpp`, which
holds, for each usable row in file order, the row number, bond label,
substructure text, SMARTS, `d`, `sigma` and `n`, and a
`// Source SHA-256:` line for the CSV. The generated file and the README
cite the paper.

`scripts/check_allen_1987.py` compares each row with the PDF's text layer,
allowing for spaces inside numbers. It runs when `OEHEALTH_ALLEN_PDF` names
the PDF and is skipped otherwise; a named file that is missing is an error,
as for `OEHEALTH_STANDARD_GEOMETRY_CIF`.

A pattern may reach at most two bonds beyond either atom of its target
bond, and uses total connectivity (`X`) and total hydrogen count (`H`)
rather than explicit degree (`D`) or explicit hydrogen atoms, so explicit
hydrogens do not change which row matches. Patterns are matched against
each small-molecule residue together with every atom within four bonds of
it. A target bond may have one atom outside the residue (an attachment
bond), so a pattern atom can lie three bonds out; with four bonds included,
every atom a pattern can touch has all its neighbours present, and a
covalent ligand keeps its real attachment.

### `ligand_bond_lengths` (`LigandBondLengthAssessment`)

```cpp
struct LigandBondLengthOptions {
    double slop = 0.02;     ///< Angstroms, added to sigma in quadrature.
    double warning_z = 4.0;
    double error_z = 10.0;
};
```

NaN, infinite or negative values throw `std::invalid_argument`, as does
`error_z < warning_z`. A slop of 0 is allowed; every usable row has
σ ≥ 0.003 Å.

An eligible bond is a bond with at least one atom in a small-molecule
residue and neither atom a metal or a hydrogen. The first usable row whose
pattern matches the bond (in either atom order) gives `d` and σ;
σ_eff = √(σ² + slop²) and Z = (observed − d) / σ_eff. |Z| ≥ `warning_z`
gives a WARNING and |Z| ≥ `error_z` an ERROR, code
`ligand_bond_length_outlier`. An eligible bond no row matches is counted,
not reported.

A finding carries the two atoms, `observed` (Å), `expected` = d,
`deviation` = Z, and `details` `sigma`, `sigma_eff`, `n` and `allen_row`.
Its message has the form
`A:LIG401 C12-N3 1.412 A, expected 1.334 (Allen row 412: Car-N(3) in
anilines), sigma_eff 0.025, Z 3.1`.

Metrics: `n_ligands` (small-molecule residues), `n_bonds` (eligible bonds),
`n_assessed`, `n_unmatched`, `n_outliers`, `rmsz`. Skipped measurements are
in `n_bonds` only.

NOT_APPLICABLE messages: "no small-molecule residues"; "no small-molecule
bonds matched an Allen (1987) row"; "no matched small-molecule bonds could
be measured".

### `ligand_planarity` (`LigandPlanarityAssessment`)

```cpp
struct LigandPlanarityOptions {
    double warning_distance = 0.10; ///< Angstroms from the best plane.
    double error_distance = 0.25;
};
```

Validation as for `LigandBondLengthOptions`, with `error_distance <
warning_distance` throwing.

Planar groups, built from the small-molecule residues' heavy atoms:

1. `aromatic_ring`: each ring of five or six atoms whose bonds are all
   aromatic, with the heavy atoms bonded to its atoms. Each ring of a fused
   system is its own group.
2. `double_bond`: each non-aromatic double bond whose two atoms are each
   C, N, O, or an S atom with at most two heavy neighbours, with both
   atoms' heavy neighbours. So double bonds to P, and to S with more than
   two heavy neighbours (sulfoxides, sulfones), are excluded, as are double
   bonds at an atom with two double bonds (allenes, ketenes, azides).
3. `amide_like`: a `double_bond` group whose carbon is double-bonded to O,
   N or S also takes in the heavy neighbours of each N single-bonded to
   that carbon. It replaces the plain `double_bond` group, covering
   amides, ureas, carbamates, amidines and guanidinium.

A group with fewer than four atoms is not assessed, and a group with the
same atoms as one already built is assessed once. The group's
least-squares plane is the plane through its centroid normal to the
eigenvector of the smallest eigenvalue of the 3×3 covariance matrix of its
coordinates. The largest atom distance from that plane ≥ `warning_distance`
gives a WARNING and ≥ `error_distance` an ERROR, code
`ligand_planarity_outlier`.

A finding carries the group's atoms, `observed` = the largest distance,
`expected` = 0, and `details` `rms_distance` and `n_atoms`; its message
names the residue, the group kind and the atom names, for example
`A:LIG401 aromatic_ring C1 C2 C3 C4 C5 C6 C7: max distance 0.182 A from
plane (rms 0.091)`.

Metrics: `n_ligands`, `n_groups`, `n_assessed`, `n_outliers`,
`max_distance`.

NOT_APPLICABLE messages: "no small-molecule residues"; "no planar groups in
the small molecules"; "no planar groups could be measured".

### The `ligand_geometry` suite

`make_ligand_geometry_suite()` in `suite.h` returns an `AssessmentSuite`
named `ligand_geometry` whose children are `ligand_bond_lengths` and
`ligand_planarity` with default options. A caller who needs other settings
builds an `AssessmentSuite` from the two assessments, as for the other
suites.

### Names and descriptions

| Class | `GetName()` | `GetDescription()` |
|---|---|---|
| `LigandBondLengthAssessment` | `ligand_bond_lengths` | "Compares small-molecule bond lengths with the mean values of Allen et al. (1987)." |
| `LigandPlanarityAssessment` | `ligand_planarity` | "Reports aromatic rings and conjugated groups of small molecules that are not planar." |
| suite | `ligand_geometry` | "Small-molecule geometry: bond lengths and planarity." |

### Python and JSON

The SWIG module wraps the two classes, `LigandBondLengthOptions`,
`LigandPlanarityOptions` and `make_ligand_geometry_suite`, and
`python/oehealth/__init__.py` re-exports them. Options are returned by
value. The JSON format does not change; it carries the new codes and
metrics.

### Speed

Pattern matching covers each small-molecule residue and its four-bond
neighbourhood, and planarity covers only small-molecule atoms, so the time
of both checks grows with the number of small-molecule atoms and not with
the size of the protein.

## Testing

Python tests (pytest):

- The generator reproduces `src/data/allen_1987.cpp` byte for byte from the
  committed CSV, and the file records the CSV's SHA-256.
- Every row with `use = no` has a reason; every row with `use = yes` has a
  SMARTS pattern, an example, and a `check` value.
- The PDF check passes when `OEHEALTH_ALLEN_PDF` names the PDF, is skipped
  when the variable is unset, and fails when it names a missing file.

C++ tests (GoogleTest):

- Patterns: for every usable row, the row wins for the mapped bond of its
  example molecule, both with implicit and with explicit hydrogens; this
  fails when an earlier, more general row shadows it.
- Fixtures: ligands from public PDB entries, committed under `tests/data/`
  and chosen during planning, covering a drug-like ligand, a heme, an
  N-glycan linked to asparagine, and a covalent inhibitor, plus one ligand
  read from SDF. Each is read as a file, so OEChem's bond perception is
  used, and its counts of eligible, matched and outlier bonds and of planar
  groups are pinned.
- Distortions in memory on a fixture: one bond stretched past the warning
  and past the error threshold; one aromatic ring atom moved 0.15 Å and
  0.30 Å out of its plane; an amide nitrogen pyramidalized. Each gives the
  expected finding and severity.
- Rules: invalid options throw; crambin (no small molecules) is
  NOT_APPLICABLE for both checks; a duplicated atom name and a non-finite
  coordinate are handled as in "Common rules"; a bond to a metal and a heme
  iron are never assessed.
- Suite: `ligand_geometry` has the two children, and its status is the
  worse of theirs.
- Speed: both checks on the 20,000-residue crambin copy used in earlier
  rounds, with the fixture ligands added, run in time that does not grow
  with the protein size, measured as in the earlier scaling tests.

Python tests mirror the C++ ones at a smaller scale: each assessment on one
fixture, options returned by value, and the suite.
