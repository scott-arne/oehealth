# Protein Health Checks: Design

**Outcome:** implemented 2026-11-19 (2026-11-19-protein-health.md); 10 decisions under docs/hyperpowers/decisions/.

Date: 2026-11-19
Status: approved design

## Goal

The first round (`2026-11-18-assessment-framework-design.md`) built the
assessment framework and five geometry checks, grouped in the
`protein_geometry` suite. This round adds the next level the project goal
names, a set of assessments for protein structure health: five new checks
and a `protein_health` suite that combines them with `protein_geometry`.

- `missing_atoms`: heavy atoms absent from standard residues.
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

- The five assessments above, each with its options struct where it has
  settings, in C++ with SWIG bindings and Python re-exports.
- A private helper that lists the expected heavy atoms of each standard
  residue, derived from the generated Engh & Huber tables.
- `make_protein_health_suite()`.
- Tests, including MolProbity reference output for crambin as a fixture.
- README updates for the new checks and the suite.

Out of scope for this round:

- Rotamer outliers.
- Chirality of the second chiral centers of ILE and THR (at CB).
- Modified and non-standard residues (MSE, ASX/GLX/UNK, ligands, nucleic
  acids), as in the first round.
- Missing residues known only from SEQRES records.
- Extra or unrecognized atoms, and missing hydrogens.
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

## Design

### Common rules

All five assessments consider only the 20 standard amino acids
(`ResidueInfo::is_standard_amino_acid`). They read atoms with
`ResidueInfo::FindAtom`, which returns the first atom of each name, so with
alternate locations the first-listed one is used, as in the other checks.
The four measurement checks (`chain_breaks`, `peptide_omega`,
`ca_chirality`, `cbeta_deviation`) skip a residue or residue pair missing
an atom their measurement needs; reporting those atoms is the job of
`missing_atoms`, which examines every standard residue. Each assessment is
NOT_APPLICABLE when it could assess nothing; its count metrics are then 0
and `message` says what was missing, as the existing checks do. Status follows
the existing rule: FAIL when any finding is an ERROR, WARN when any is a
WARNING, otherwise PASS.

Every check makes one pass over the residue table and uses no pairwise
search, so its time grows linearly with the number of residues.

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
break next to a modified residue is not reported.

Metrics: `n_links_checked`, `n_breaks`.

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
missing is not counted), `n_cis_proline`, `n_cis_general`, `n_twisted`.

### `ca_chirality` (`CaChiralityAssessment`)

No options. For each standard residue other than GLY with N, CA, C and CB
present, V = (N−CA)·[(C−CA) × (CB−CA)] in Å³. V < 0 gives a finding:

- code `ca_chirality_inverted`, severity ERROR;
- message `<residue label> CA chiral volume <V> A^3 is negative (D form
  modeled for an L amino acid)`, V with 2 decimals;
- `atoms` = [N, CA, C, CB], `observed` = V.

Metrics: `n_assessed`, `n_inverted`.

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
  dihedral MolProbity reports.

A residue with an inverted CA also has a large Cβ deviation, because the
ideal Cβ is built for the L form; it gets both findings, and `ca_chirality`
names the cause.

Metrics: `n_assessed`, `n_outliers`.

### The `protein_health` suite

`make_protein_health_suite(Severity completeness_severity =
Severity::WARNING)` in `suite.h` returns an `AssessmentSuite` named
`protein_health` whose children are, in order,
`make_protein_geometry_suite()`, `missing_atoms`, `chain_breaks`,
`peptide_omega`, `ca_chirality` and `cbeta_deviation`. `missing_atoms` and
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
| `ChainBreakAssessment` | `chain_breaks` | "Reports consecutive standard amino-acid residues of a chain whose C and N atoms are not linked." |
| `PeptideOmegaAssessment` | `peptide_omega` | "Classifies peptide omega torsions as trans, cis, or twisted." |
| `CaChiralityAssessment` | `ca_chirality` | "Reports CA atoms of standard amino acids modeled with inverted (D) chirality." |
| `CbetaDeviationAssessment` | `cbeta_deviation` | "Reports CB atoms that deviate from their ideal position given the backbone." |
| suite | `protein_health` | "Protein structure health: protein_geometry plus completeness and backbone checks." |

### Python and JSON

The SWIG module wraps the five classes, `MissingAtomOptions`,
`ChainBreakOptions`, `CbetaDeviationOptions` and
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
  by default, and a PASS status with `finding_severity` INFO.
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
- `protein_health`: on crambin it has six children, the first being the
  `protein_geometry` suite; the five new children PASS, and the suite's
  status equals `protein_geometry`'s (WARN today, from 2 bond-length and
  3 bond-angle outliers at |Z| ≥ 4). Crambin with THR 1's side chain
  truncated is built from PDB text with the OG1 and CG2 lines removed, the
  way a deposited truncated side chain is read (deleting atoms in memory
  leaves CB's implicit hydrogen count stale, and the nested `valence` check
  then reports it). On it, `missing_atoms` is WARN with the default
  severity; with `make_protein_health_suite(Severity::INFO)` every new
  child PASSes, `valence` PASSes, and the suite's status equals
  `protein_geometry`'s on the same molecule.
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
crambin, check that options come back by value, and run the suite.
