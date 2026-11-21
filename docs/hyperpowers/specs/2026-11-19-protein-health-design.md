# Protein Health Checks: Design

**Outcome:** implemented 2026-11-19 (2026-11-19-protein-health.md), 2026-11-20 (2026-11-20-atom-integrity.md); 11 decisions under docs/hyperpowers/decisions/.

Date: 2026-11-19
Status: approved design
Amended: 2026-11-20, decision 11 (`atom_integrity` and undefined measurements)

## Goal

The first round (`2026-11-18-assessment-framework-design.md`) built the
assessment framework and five geometry checks, grouped in the
`protein_geometry` suite. This round adds the next level the project goal
names, a set of assessments for protein structure health: six new checks
and a `protein_health` suite that combines them with `protein_geometry`.

- `missing_atoms`: heavy atoms absent from standard residues.
- `atom_integrity`: atoms on top of each other, duplicated atom names, and
  non-finite coordinates, in any residue (added by decision 11).
- `chain_breaks`: consecutive residues of a chain that are not linked.
- `peptide_omega`: cis and twisted peptides.
- `ca_chirality`: CA atoms modeled in the D form.
- `cbeta_deviation`: Cβ atoms far from their ideal position.

`protein_health` is meant for two uses: screening a structure before
docking, simulation or design, where missing atoms and chain breaks need
repair, and validating a model, where they do not count against it. The
completeness checks therefore take their finding severity as an option, and
the suite factory takes the same severity for both.

## Scope

In scope:

- The six assessments above, each with its options struct where it has
  settings, in C++ with SWIG bindings and Python re-exports.
- A private helper that lists the expected heavy atoms of each standard
  residue, derived from the generated Engh & Huber tables.
- `make_protein_health_suite()`.
- Skipping undefined measurements in the first round's `bond_lengths`,
  `bond_angles` and `ramachandran` (decision 11).
- Tests, including MolProbity reference output for crambin as a fixture.
- README updates for the new checks and the suite.

Out of scope for this round:

- Rotamer outliers.
- Chirality of the second chiral centers of ILE and THR (at CB).
- Modified and non-standard residues (MSE, ASX/GLX/UNK, ligands, nucleic
  acids), as in the first round; `atom_integrity` alone examines every
  atom.
- Missing residues known only from SEQRES records.
- Extra or unrecognized atoms other than duplicated names, and missing
  hydrogens.
- Reports of any kind.

## Decisions

- **One assessment per check.** `missing_atoms`, `chain_breaks`,
  `peptide_omega`, `ca_chirality` and `cbeta_deviation` are separate
  `Assessment` subclasses, as each first-round check is. Each has its own
  metrics and options and can run alone. Rejected: two grouped assessments,
  `completeness` and `backbone` (their metrics and options would mix
  unrelated checks, a WARN status would not say which check raised it, and
  splitting them later would rename JSON fields); folding the checks into
  `ramachandran` and `bond_lengths` (it would change the meaning of results
  those assessments already publish).
- **`protein_health` nests `protein_geometry`.** The suite's children are
  the `protein_geometry` suite followed by the five new assessments, so the
  geometry results keep their own block in the JSON and the status is the
  worst child's. Rejected: a flat list of all ten checks (it repeats the
  geometry list and loses the `protein_geometry` grouping).
- **Completeness severity is configurable, WARNING by default.**
  `MissingAtomOptions` and `ChainBreakOptions` carry a `finding_severity`,
  WARNING by default. A caller validating a model sets it to INFO, which
  lists the findings without changing the status;
  `make_protein_health_suite(Severity completeness_severity)` passes one
  value to both checks. Rejected: WARNING always
  (a validation user could not pass a correct but incomplete model);
  INFO always (a screening user would miss structures that need repair).
- **Expected atoms come from the generated Engh & Huber tables.** A
  residue's expected heavy atoms are the atom names in its residue bond
  rows, without OXT; the HIS variants share one list. Rejected: OEBio's
  residue database (a second source of atom names that could disagree with
  the tables the geometry checks use); hand-written lists (the first round
  chose generated tables over transcription).
- **Chain breaks use the existing peptide cutoff.** Consecutive standard
  residues of one chain form a break when C(i) and N(i+1) are both present
  and at least `PEPTIDE_BOND_CUTOFF` (2.5 Å) apart, the cutoff
  `peptide_successor` uses. A pair with C(i) or N(i+1) missing is not
  judged; `missing_atoms` reports the atom. Rejected: a separate cutoff
  (two meanings of "linked" in one library); reporting such pairs as breaks
  (the same defect reported twice, and a guess about a gap nobody
  measured).
- **Omega classes and severities follow MolProbity's omegalyze.** Omega is
  CA(i)–C(i)–N(j)–CA(j) for a residue i and its peptide successor j; cis is
  -30° < ω < 30°, trans is |ω| > 150°, and anything else is twisted, as in
  cctbx `mmtbx/validation/omegalyze.py` at commit
  2855008840fbd4dffc0e3a583132aa1f5873598a. A cis peptide whose residue j is
  PRO gives an INFO finding, any other cis peptide a WARNING, and a twisted
  peptide an ERROR. Rejected: a WARNING for cis-proline (it is normal);
  WARNING for twisted peptides (30° or more from planar is almost always a
  modeling error, and the existing checks reserve ERROR for gross errors).
- **Cβ deviation follows cctbx cbetadev.** The ideal Cβ is the average of
  the two `construct_fourth` constructions in cctbx
  `mmtbx/validation/cbetadev.py` at commit
  2855008840fbd4dffc0e3a583132aa1f5873598a, with its constants per residue
  class, and a deviation of 0.25 Å or more is an outlier. Each construction
  places an atom by bond length, bond angle and dihedral from three
  reference atoms (stated exactly under `cbeta_deviation` below); that
  reading reproduces MolProbity's crambin deviations to 0.00086 Å and its
  dihedrals to 0.005°. The method is reimplemented from the algorithm and
  constants, not copied. Rejected:
  building the ideal Cβ from Engh & Huber angles (the numbers would differ
  from MolProbity's, which users compare against).
- **CA chirality comes from the signed chiral volume.** V = (N−CA)·[(C−CA)
  × (CB−CA)] is positive for L residues (all 42 crambin residues with a CB
  give 2.25 to 2.85 Å³), and V < 0 is an ERROR. Rejected: relying on the Cβ
  deviation, which also flags an inverted CA but does not name the cause.
- **Rotamer outliers wait for a later round.** OEBio provides a discrete
  rotamer library but no distribution to score a side chain against, and a
  MolProbity-grade check needs the Top8000 distributions, whose license and
  generation need their own decision. Rejected: a heuristic distance to the
  nearest OEBio rotamer (it would disagree with MolProbity without a
  published basis).
- **MolProbity output is the test reference for Cβ deviation and omega.**
  The output of CCP4 9's `molprobity.cbetadev` for crambin is a test
  fixture, and the `molprobity.omegalyze` counts for crambin are test
  expectations. Rejected: self-consistency tests alone (they would not
  catch a mistake in the port of `construct_fourth`).
- **Coincident and duplicated atoms are reported by `atom_integrity`, and
  undefined measurements are skipped.** An atom on top of another is a
  real error, often left by an atom copied by accident. A new assessment,
  `atom_integrity`, examines every atom of the molecule, in any residue,
  and reports three cases as ERROR: two or more atoms of one residue with
  the same name whose alternate locations conflict; atoms closer than
  `coincident_distance` (0.5 Å by default), whatever their element, bonds
  or residue; and atoms with a non-finite coordinate. Two atoms conflict
  unless both have alternate location codes and the codes differ.
  `protein_health` runs it after `missing_atoms`. Every measurement check
  (`bond_lengths`, `bond_angles`, `ramachandran`, `chain_breaks`,
  `peptide_omega`, `ca_chirality`, `cbeta_deviation`) skips a measurement
  that cannot be computed, with no finding and without counting it, and
  `atom_integrity` reports the cause (for three bonded atoms on a line,
  `bond_angles` reports the 180° angle). A bond length of zero is defined
  and stays a `bond_lengths` outlier. Before this decision a copied atom
  record passed every check: OEChem bonds the copy to the original's
  neighbours, so `clashes` skips the pair as within three bonds, and the
  residue checks read only the first atom of each name. Rejected:
  reporting an undefined measurement as an ERROR in each check (an exact
  copy is never measured, and ligand and water atoms are not covered);
  removing every measurement that involves a flagged atom from the other
  checks (it would also drop well-defined results, such as the 0.000 Å
  bond, and tie every check to one shared policy); extending `clashes` (it
  would change what `clashes` means and turn passing clash results into
  failures, the reason decision 1 keeps checks separate); a 0.1 Å cutoff
  (it catches only near-exact copies, while 0.5 Å is still below the
  shortest real bond in deposited models, about 0.82 Å for a restrained
  O–H).

## Design

### Common rules

The five residue checks (every new assessment but `atom_integrity`)
consider only the 20 standard amino acids
(`ResidueInfo::is_standard_amino_acid`). They read atoms with
`ResidueInfo::FindAtom`, which returns the first atom of each name, so with
alternate locations the first-listed one is used, as in the other checks.
The four measurement checks (`chain_breaks`, `peptide_omega`,
`ca_chirality`, `cbeta_deviation`) skip a residue or residue pair missing
an atom their measurement needs; reporting those atoms is the job of
`missing_atoms`, which examines every standard residue. Each assessment is
NOT_APPLICABLE when it could assess nothing; its count metrics are then 0
and `message` says what was missing, as the existing checks do. A
measurement check whose candidates all had the atoms but none could be
measured says that instead (each check's message is given in its
section). Status follows
the existing rule: FAIL when any finding is an ERROR, WARN when any is a
WARNING, otherwise PASS.

A measurement that cannot be computed is skipped like a residue missing
an atom: it gives no finding and is not counted (decision 11). This holds
for the four measurement checks and for the first round's `bond_lengths`,
`bond_angles` and `ramachandran` (see "Undefined measurements in the
first-round checks"). A measurement is undefined when one of its atoms has
a non-finite coordinate, and also:

- an angle, when either arm is shorter than 1e-6 Å (two of its atoms
  coincide);
- a torsion, when two consecutive points coincide or three consecutive
  points are collinear (`geometry::torsion_defined`);
- the ideal Cβ, when two of N, CA and C coincide or the three are
  collinear, so `place` has no direction to build in.

A distance is defined whenever its coordinates are finite, so a bond
length of zero stays a `bond_lengths` outlier. The cause of every skip is
reported by another check: missing atoms by `missing_atoms`, coincident
atoms and non-finite coordinates by `atom_integrity`, and three bonded
atoms on a line by `bond_angles`, as a 180° angle.

Every residue check makes one pass over the residue table and uses no
pairwise search, so its time grows linearly with the number of residues.
`atom_integrity` finds close pairs with a neighbour search at its cutoff,
whose time grows close to linearly with the number of atoms.

### Expected atoms

`src/geometry/expected_atoms.{h,cpp}` (private) returns the expected heavy
atom names of a standard residue: the union of the atom names in that
residue's rows of the generated Engh & Huber residue bond table, without
OXT, in order of first appearance (row order, then atom1 before atom2).
The HIS variants share one list, taken from the first HIS variant in the
table. The lists are built once and cached.

Expected heavy-atom counts: ALA 5, ARG 11, ASN 8, ASP 8, CYS 6, GLN 9,
GLU 9, GLY 4, HIS 10, ILE 8, LEU 8, LYS 9, MET 8, PHE 11, PRO 7, SER 6,
THR 7, TRP 14, TYR 12, VAL 7.

### `missing_atoms` (`MissingAtomAssessment`)

Options: `MissingAtomOptions { Severity finding_severity = Severity::WARNING; }`.

For each standard residue, the expected atoms are compared with the
trimmed names of the residue's heavy atoms (atomic number above 1).
Hydrogens, atoms of atomic number 0 and names not in the expected list are
ignored. A residue with any expected atom missing gives one finding:

- code `missing_atoms`, severity `finding_severity`;
- message `<residue label> missing <names>`, with the names in
  expected-list order joined by ", ", for example "A LYS 45 missing CD,
  CE, NZ" (`residue_label` from `src/common.h`);
- `atoms` holding the residue's first atom, which identifies the residue;
- `observed` = the number of expected atoms present, `expected` = the
  number of expected atoms, `deviation` = the number missing (all three
  are counts stored as `double`).

Metrics: `n_residues_checked`, `n_residues_incomplete`, `n_atoms_missing`.

### `atom_integrity` (`AtomIntegrityAssessment`)

Options: `AtomIntegrityOptions { double coincident_distance = 0.5; }`, in
Å. The constructor throws `std::invalid_argument` for a NaN, infinite,
zero or negative value.

The assessment examines every atom of the molecule: any element
(hydrogens, metals and atomic number 0 included) in any residue, standard
or not. An atom's alternate location code is
`OEAtomGetResidue(atom).GetAlternateLocation()`; a space is blank (OEChem's
default). Two atoms conflict, meaning both can be present at once, unless
both codes are non-blank and they differ, so conformer A is never compared
with conformer B. Every finding has severity ERROR.

- `nonfinite_coordinates`: one finding per atom with a NaN or infinite x,
  y or z. `atoms` = [the atom]; message `<atom path> has non-finite
  coordinates`, for example "A ARG 10 CA has non-finite coordinates". Such
  atoms are left out of the distance test (`coincident_atoms`) but still
  take part in the name test (`duplicate_atom_name`), which does not use
  coordinates.
- `duplicate_atom_name`: within one entry of the residue table, the atoms
  that share a non-empty trimmed name and conflict with at least one other
  atom of that name form a group, and each group gives one finding,
  whatever the atoms' coordinates. `atoms` = the group in molecule order;
  `observed` = the largest distance between two conflicting atoms of the
  group that both have finite coordinates, in Å (0 for an exact copy);
  message `<residue label> has <n> atoms named <name> (largest separation
  <d> A)`, the distance with 3 decimals, for example "A ARG 10 has 2 atoms
  named CA (largest separation 0.000 A)". When no such pair has finite
  coordinates, `observed` is left unset (NaN, written as `null` in JSON)
  and the message ends `(separation undefined)` instead. Atoms with an
  empty name, as in molecules read from SDF or built in code, are never
  duplicates.
- `coincident_atoms`: two conflicting atoms closer than
  `coincident_distance` form a close pair, unless both belong to one
  `duplicate_atom_name` group, which already reports them. Close pairs that
  share an atom are joined, and each joined group gives one finding.
  `atoms` = the group in molecule order; `observed` = the smallest distance
  in the group in Å; message `<atom path> within <coincident_distance> A
  (closest <d> A)`, both numbers with 3 decimals, for example "A ARG 10
  CA-CB within 0.500 A (closest 0.000 A)". The pair distance itself is
  defined: a pair of atoms exactly `coincident_distance` apart is not
  close.

Findings are ordered by code (`nonfinite_coordinates`,
`duplicate_atom_name`, `coincident_atoms`), then by the index of the
group's first atom. An exact copy of an atom record gives one
`duplicate_atom_name` finding and no `coincident_atoms` finding; an atom
moved onto a differently named atom gives one `coincident_atoms` finding.

Close pairs come from `OEGetNearestNbrs(mol, coincident_distance)`, the
neighbour search `clashes` uses, followed by the strict distance test
above. A probe on OpenEye 2026.1 (crambin with one CA copied and one
coordinate set to NaN or to infinity, at cutoffs 0.5, 3.0 and 4.4 Å)
found that it returns exactly the pairs a brute-force search finds among
atoms with finite coordinates, pairs at distance 0 included, and never
pairs an atom with a non-finite coordinate. Non-finite atoms therefore
leave `clashes` unaffected as well; the suite test below keeps that
checked.

Metrics: `n_atoms_checked` (every atom of the molecule),
`n_nonfinite_atoms`, `n_duplicate_names` (the number of
`duplicate_atom_name` findings), `n_coincident_groups` (the number of
`coincident_atoms` findings). A molecule with no atoms is NOT_APPLICABLE,
with message "no atoms to check" and every count 0.

### `chain_breaks` (`ChainBreakAssessment`)

Options: `ChainBreakOptions { Severity finding_severity = Severity::WARNING; }`.

For each pair of consecutive entries in the residue table that are both
standard residues with the same chain id, with C(i) and N(i+1) present, the
pair is checked; it is a break when their distance is at least
`PEPTIDE_BOND_CUTOFF` (2.5 Å). A break gives a finding:

- code `chain_break`, severity `finding_severity`;
- message `<atom path> <distance> A apart (chain break)`, the distance
  with 3 decimals, for example "A GLY 20 C-A THR 21 N 11.832 A apart
  (chain break)" (`atom_path` from `src/common.h`);
- `atoms` = [C(i), N(i+1)], `observed` = their distance in Å.

A numbering gap between residues whose C–N distance is under the cutoff is
not a break. A pair involving a non-standard residue is not checked, so a
break next to a modified residue is not reported. A pair whose C–N
distance is not finite is skipped and not counted (Common rules).

Metrics: `n_links_checked`, `n_breaks`. NOT_APPLICABLE message: "no
consecutive standard amino-acid residues with C and N atoms to check" when
no pair had both atoms, otherwise "no consecutive standard amino-acid
residues with a finite C-N distance".

### `peptide_omega` (`PeptideOmegaAssessment`)

No options. For each residue i with a peptide successor j
(`peptide_successor`) and both CA atoms present, ω is the torsion
CA(i)–C(i)–N(j)–CA(j) in degrees, in (-180, 180].

| Class | Condition | Code | Severity |
|---|---|---|---|
| cis, j is PRO | -30 < ω < 30 | `cis_proline` | INFO |
| cis, other | -30 < ω < 30 | `cis_peptide` | WARNING |
| twisted | 30 ≤ \|ω\| ≤ 150 | `twisted_peptide` | ERROR |
| trans | \|ω\| > 150 | none | none |

`atoms` holds the four torsion atoms; `observed` is ω in degrees. The
message is `<atom path> omega <ω> deg (<class>)`, ω with 1 decimal and
class `cis proline`, `cis peptide` or `twisted peptide`.

Metrics: `n_peptides` (peptides whose ω was measured; a link with either CA
missing, or whose ω is undefined, is not counted), `n_cis_proline`,
`n_cis_general`, `n_twisted`. NOT_APPLICABLE message: "no linked standard
amino-acid residues with CA atoms to measure" when no link had both CA
atoms, otherwise "no linked standard amino-acid residues with a defined
omega torsion".

### `ca_chirality` (`CaChiralityAssessment`)

No options. For each standard residue other than GLY with N, CA, C and CB
present, V = (N−CA)·[(C−CA) × (CB−CA)] in Å³. V < 0 gives a finding:

- code `ca_chirality_inverted`, severity ERROR;
- message `<residue label> CA chiral volume <V> A^3 is negative (D form
  modeled for an L amino acid)`, V with 2 decimals;
- `atoms` = [N, CA, C, CB], `observed` = V.

A residue whose V is not finite is skipped and not counted (Common rules).
V = 0, as when CB lies on CA, is not negative and gives no finding here;
`atom_integrity` reports the coincident atoms.

Metrics: `n_assessed`, `n_inverted`. NOT_APPLICABLE message: "no standard
amino-acid residues with N, CA, C, and CB atoms" when no residue had the
four atoms, otherwise "no standard amino-acid residues with a finite CA
chiral volume".

### `cbeta_deviation` (`CbetaDeviationAssessment`)

Options: `CbetaDeviationOptions { double warning_deviation = 0.25; }`,
in Å. The constructor throws `std::invalid_argument` for a NaN, infinite,
zero or negative value.

For each standard residue other than GLY with N, CA, C and CB present, the
ideal Cβ is the midpoint of two constructed points, following cctbx
`cbetadev.py` (`construct_fourth` with methods "NCAB" and "CNAB").

`place(a, b, c; bond, angle, torsion)` is the point d with |d − c| = bond,
angle b–c–d = angle, and dihedral a–b–c–d = torsion, using the same sign
convention as `torsion_degrees` in `src/geometry/measure.h` (IUPAC). With
unit vectors u = (c − b)/|c − b| and n = (b − a) × u / |(b − a) × u|, and
m = n × u:

d = c + bond · (−cos(angle) · u + sin(angle) cos(torsion) · m +
sin(angle) sin(torsion) · n)

The two points are

- NCAB: `place(N, C, CA; dist, angleCAB, dihedralNCAB)`, so angle C–CA–Cβ =
  angleCAB and dihedral N–C–CA–Cβ = dihedralNCAB;
- CNAB: `place(C, N, CA; dist, angleNAB, dihedralCNAB)`, so angle N–CA–Cβ =
  angleNAB and dihedral C–N–CA–Cβ = dihedralCNAB;

with these constants (Å and degrees), copied from `idealized_calpha_angles`
in `cbetadev.py` at commit 2855008840fbd4dffc0e3a583132aa1f5873598a:

| Residues | dist | angleCAB | dihedralNCAB | angleNAB | dihedralCNAB |
|---|---|---|---|---|---|
| ALA | 1.536 | 110.1 | 122.9 | 110.6 | -122.6 |
| PRO | 1.530 | 112.2 | 115.1 | 103.0 | -120.7 |
| VAL, THR, ILE | 1.540 | 109.1 | 123.4 | 111.5 | -122.0 |
| others | 1.530 | 110.1 | 122.8 | 110.5 | -122.6 |

The deviation is the distance from CB to the ideal Cβ. A deviation of at
least `warning_deviation` gives a finding:

- code `cbeta_deviation`, severity WARNING;
- message `<residue label> CB deviates <deviation> A from its ideal
  position`, the deviation with 3 decimals;
- `atoms` = [CA, CB], `deviation` = the distance in Å;
- `details` = [{"dihedral", the N–CA–ideal–CB dihedral in degrees}], the
  dihedral MolProbity reports. When that dihedral is undefined
  (`geometry::torsion_defined` is false, as when CB lies on the line
  through CA and the ideal Cβ, CB on top of CA included), the finding is
  kept with its deviation and `details` is empty: the deviation is a real
  measurement, and skipping the residue would hide a gross outlier.

A residue whose deviation is not finite (the ideal Cβ cannot be built, or
a coordinate is not finite) is skipped and not counted (Common rules).

A residue with an inverted CA also has a large Cβ deviation, because the
ideal Cβ is built for the L form; it gets both findings, and `ca_chirality`
names the cause.

Metrics: `n_assessed`, `n_outliers`. NOT_APPLICABLE message: "no standard
amino-acid residues with N, CA, C, and CB atoms" when no residue had the
four atoms, otherwise "no standard amino-acid residues with a finite CB
deviation".

### Undefined measurements in the first-round checks

`bond_lengths` and `bond_angles` share `assess_geometry_terms`
(`src/assessments/geometry_outliers.cpp`). A term is skipped when its
value is not finite, and an angle also when either arm is shorter than
1e-6 Å; a new private helper, `geometry::angle_defined`, beside
`torsion_defined` in `src/geometry/measure.h`, decides for angles. A
skipped term is not counted in `n_assessed`, gives no finding, and is left
out of `rmsz` and `max_abs_z`. When there are terms but every one is
skipped, the result is NOT_APPLICABLE with message "no standard amino-acid
terms could be measured" and `n_assessed` and `n_outliers` 0. Before this,
a non-finite term was counted and made `rmsz` NaN (written as `null` in
JSON), and an angle at a coincident atom was reported as 0° or 180°,
depending on the sign of the zero-length arm's components.

`ramachandran` does not classify or count a residue whose phi or psi is
undefined. Phi is the torsion C(h)–N–CA–C, with h the residue's
`peptide_predecessor`, and psi the torsion N–CA–C–N(j), with j its
`peptide_successor`; the atoms come from `ResidueInfo::FindAtom`, and each
torsion whose four atoms are found is checked with
`geometry::torsion_defined`. OEBio finds the neighbouring residue through
bonds, at any distance, so each torsion is also checked through a C bonded
to N that belongs to the previous residue in the residue table and an N
bonded to C that belongs to the next one, both in the same chain. The walk
stops at the adjacent residue, so an unrelated bond does not decide a
defined torsion; a bonded neighbour out of table order is caught only by
the distance-based lookup. A residue for which OEBio reports a non-finite
phi or psi is also left out: OEBio links a neighbour with an infinite
coordinate, which `peptide_predecessor` and `peptide_successor` reject. A
torsion whose neighbour or atoms are not found is not checked, and OEBio's
classification stands, as before (OEBio returns category Unknown, which is
not counted, when it lacks the atoms). Coincident atoms always fall within
the peptide cutoff, so a torsion they make undefined is always checked.
Before this, OEBio read an undefined torsion as an arbitrary angle and
could report the residue as an outlier at a meaningless phi and psi.

### The `protein_health` suite

`make_protein_health_suite(Severity completeness_severity =
Severity::WARNING)` in `suite.h` returns an `AssessmentSuite` named
`protein_health` whose children are, in order,
`make_protein_geometry_suite()`, `missing_atoms`, `atom_integrity`,
`chain_breaks`, `peptide_omega`, `ca_chirality` and `cbeta_deviation`.
`missing_atoms` and
`chain_breaks` get `completeness_severity` as their `finding_severity`;
every other child uses its default options. A caller who needs other
settings builds an `AssessmentSuite` from the individual assessments, as
with `protein_geometry`.

With `completeness_severity` INFO, missing atoms do not change the suite's
status for a structure read from a file: OEChem assigns implicit hydrogens
to the atoms present, so the atom where a truncated side chain stops is not
under-valent. A caller who deletes atoms in memory must reassign implicit
hydrogens (`OEAssignImplicitHydrogens`) before running the suite, because
the nested `valence` check assumes they are assigned (first-round decision
"The valence check assumes implicit hydrogen counts are assigned"); the
suite's documentation says so.

### Names and descriptions

| Class | `GetName()` | `GetDescription()` |
|---|---|---|
| `MissingAtomAssessment` | `missing_atoms` | "Reports heavy atoms missing from standard amino-acid residues." |
| `AtomIntegrityAssessment` | `atom_integrity` | "Reports coincident atoms, duplicated atom names within a residue, and non-finite coordinates." |
| `ChainBreakAssessment` | `chain_breaks` | "Reports consecutive standard amino-acid residues of a chain whose C and N atoms are not linked." |
| `PeptideOmegaAssessment` | `peptide_omega` | "Classifies peptide omega torsions as trans, cis, or twisted." |
| `CaChiralityAssessment` | `ca_chirality` | "Reports CA atoms of standard amino acids modeled with inverted (D) chirality." |
| `CbetaDeviationAssessment` | `cbeta_deviation` | "Reports CB atoms that deviate from their ideal position given the backbone." |
| suite | `protein_health` | "Protein structure health: protein_geometry plus completeness, atom integrity, and backbone checks." |

### Python and JSON

The SWIG module wraps the six classes, `MissingAtomOptions`,
`AtomIntegrityOptions`, `ChainBreakOptions`, `CbetaDeviationOptions` and
`make_protein_health_suite` (callable as `make_protein_health_suite()` or
`make_protein_health_suite(Severity_INFO)`, with the existing SWIG enum
constants), and
`python/oehealth/__init__.py` re-exports them. Options are returned by
value, as for the existing options structs.
The JSON format does not change; it carries the new codes and metrics.

## Testing

C++ tests (GoogleTest), one file per assessment, on crambin
(`tests/data/1crn.pdb`) and in-memory edits of it:

- Expected atoms: the counts listed above for all 20 residues, and every
  crambin residue matches its list exactly.
- `missing_atoms`: crambin is complete (PASS, no findings); deleting one
  residue's side-chain atoms gives one finding naming them, a WARN status
  by default, and a PASS status with `finding_severity` INFO; deleting the
  CB of residue 45 and adding a hydrogen named CB to that residue still
  reports CB missing (the test fails if hydrogens count as present).
- `atom_integrity`: crambin passes with no findings and 327 atoms checked.
  PDB text with the ARG 10 CA line repeated gives one
  `duplicate_atom_name` finding (observed 0.000) and no `coincident_atoms`
  finding; with the copy moved 1 Å the finding remains with observed
  1.000. Moving CB of ARG 10 onto its CA gives one `coincident_atoms`
  finding with observed 0; three atoms at one point give one group of
  three. On a double-precision molecule, two atoms 0.499 Å apart are
  coincident and two atoms exactly 0.5 Å apart are not. Two copies of an
  atom under alternate locations A and B (read with the ALTLOC flavor) at
  one position give no finding; a blank copy beside an A copy gives a
  `duplicate_atom_name` finding. A NaN coordinate gives one
  `nonfinite_coordinates` finding and keeps that atom out of every
  `coincident_atoms` finding; a copied CA whose copy has a NaN coordinate
  gives both a `nonfinite_coordinates` finding and a `duplicate_atom_name`
  finding with `observed` unset and "(separation undefined)" in its
  message.
  Two atoms with empty names in one residue give no duplicate finding.
  The scope covers every atom: a water oxygen (residue HOH) added onto a
  protein atom gives a `coincident_atoms` finding across residues, and,
  on crambin with hydrogens placed, a hydrogen moved onto the heavy atom
  it is bonded to gives one too. Invalid options throw; an empty molecule
  is NOT_APPLICABLE.
- Undefined measurements: moving CB of ARG 10 onto its CA leaves
  `bond_lengths` counting all 337 terms (the 0.000 Å CA–CB bond is an
  ERROR) while `bond_angles` skips the three angles with a zero-length arm
  (N–CA–CB, CB–CA–C, CA–CB–CG) and counts 455; a NaN coordinate on one
  atom keeps `rmsz` finite in both and drops that atom's terms from
  `n_assessed`; moving N of ARG 10 onto its CA in memory makes
  `ramachandran` leave ARG 10 out of `n_assessed`, with no finding at
  phi 0, psi 0. Each of the four
  measurement checks gives its "no ... with a finite/defined ..."
  NOT_APPLICABLE message on a molecule whose candidates all have the atoms
  but no measurable value, and its missing-atom message on a molecule
  without the atoms. `bond_lengths` and `bond_angles` give "no standard
  amino-acid terms could be measured" when every term is skipped.
- `chain_breaks`: crambin has 45 links and no break; moving residues 21 on
  by 10 Å gives one break between 20 and 21; deleting N of residue 21 gives
  no break (and one missing atom from `missing_atoms`); renumbering across
  a bonded pair gives no break.
- `peptide_omega`: crambin has 45 peptides, none cis or twisted, matching
  `molprobity.omegalyze` (5 before a proline, 40 others); ω set to 0° at a
  non-proline peptide gives `cis_peptide`, set to 0° before a proline gives
  `cis_proline` with a PASS status, and set to 90° gives `twisted_peptide`
  with FAIL; the 30° and 150° boundaries are checked on a double-precision
  molecule.
- `ca_chirality`: crambin has 42 assessed residues and none inverted;
  reflecting one CB through its N–CA–C plane gives one inverted residue.
- `cbeta_deviation`: every crambin residue's deviation matches
  `tests/data/1crn_cbetadev.txt` (output of CCP4 9's `molprobity.cbetadev`)
  within 0.001 Å and its dihedral within 0.02°, with no outlier (a check of
  the construction above gave at most 0.00086 Å and 0.005°, against
  printed precision of 0.001 Å and 0.01°); moving one CB by 0.3 Å gives one
  outlier; a deviation of exactly 0.25 Å on a double-precision molecule is
  an outlier; invalid options throw.
- `protein_health`: on crambin it has seven children, the first being the
  `protein_geometry` suite; the six new children PASS, and the suite's
  status equals `protein_geometry`'s (WARN today, from 2 bond-length and
  3 bond-angle outliers at |Z| ≥ 4). Crambin with THR 1's side chain
  truncated is built from PDB text with the OG1 and CG2 lines removed, the
  way a deposited truncated side chain is read (deleting atoms in memory
  leaves CB's implicit hydrogen count stale, and the nested `valence` check
  then reports it). On it, `missing_atoms` is WARN with the default
  severity; with `make_protein_health_suite(Severity::INFO)` every new
  child PASSes, `missing_atoms` still lists its one finding with severity
  INFO, `valence` PASSes, and the suite's status equals
  `protein_geometry`'s on the same molecule. On crambin with the x
  coordinate of THR 21 CB set to NaN, the whole suite runs without error:
  `atom_integrity` FAILs with one `nonfinite_coordinates` finding,
  `clashes` reports what it reports on unedited crambin (no clashes), and
  every `rmsz` is finite.
- Shared rules, each tested once per assessment where it applies: a molecule
  with no standard residues (an empty molecule) is NOT_APPLICABLE with zero
  count metrics; a residue renamed to MSE is left out of every check;
  `peptide_omega` does not count a link whose CA is deleted; with a second
  CB added after the first under alternate location B, `cbeta_deviation`
  and `ca_chirality` measure the first CB.
- Scaling is measured, not unit-tested: each new check is timed on crambin
  copied to about 2,000 and about 20,000 residues, as in the first round's
  scaling fix, and the time grows roughly tenfold, not a hundredfold.

The cbetadev fixture keeps only MolProbity's table: its header line
(`pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:`), the per-residue
rows and the SUMMARY line. The run banner, which names the user, the date
and local file paths, is left out.

Python tests construct each assessment and options struct, run them on
crambin, check that options come back by value, and run the suite. The
suite test for `Severity_INFO` runs on crambin with one side-chain atom
removed from the PDB text and checks that the `missing_atoms` finding has
severity INFO, so it fails if the severity is not passed through.
