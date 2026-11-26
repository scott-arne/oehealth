# Ligand Geometry Checks: Design

**Outcome:** implemented 2026-11-24 (2026-11-21-ligand-allen-table.md), 2026-11-25 (2026-11-25-ligand-geometry-assessments.md); 14 decisions under docs/hyperpowers/decisions/.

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

The work is delivered in two implementation plans, each tested on its own.
The first builds the Allen table and the matcher: the curated CSV, the
generator, the PDF check, the working copy, small-molecule selection and
the per-row pattern tests. The second builds the two assessments, the
suite, the Python bindings and the README on top of it.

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
  carries.** Connectivity, bond orders, formal charges and hydrogen counts
  come from the molecule as given, including bond orders OEChem's PDB
  reader assigned from the coordinates; the checks do not look up a
  ligand's chemistry by name. Aromaticity is the one perceived property:
  it is recomputed from those bond orders with OEChem's OpenEye
  aromaticity model on the copy the checks work on, so a pattern written
  for that model matches however the input was read. When the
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
- **Ligands are every small molecule.** A residue is a small molecule
  unless it is a standard amino acid, its name is in the AminoAcid or
  NucleicAcid category of OEBio's residue category database
  (`OEResidueCategoryData`, which lists polymer residues such as MSE, DA
  and PSU), or it has fewer than two heavy atoms that are not metals
  (waters, single ions, metal ions). Ligands, cofactors, saccharides,
  lipids, buffer molecules such as sulfate and glycerol, covalent ligands
  and a molecule with no residue data are therefore covered. A bond is
  assessed when at least one of its atoms is in a small molecule and
  neither is a metal or a hydrogen, so a covalent ligand's attachment bond
  and an N-glycan's link to its asparagine are covered. A probe on four
  PDB entries (2026-11-21) showed the residue database classifying MSE as
  AminoAcid, DA and PSU as NucleicAcid, NAG as Saccharide, HEM as
  Cofactor and PLM as Lipid, and leaving STI, PJE, 010, 02J and UNL out of
  every category. Rejected: OEBio's complex splitter
  (`OEGetMolComplexFragments` with category filters), which the same probe
  showed keeping the N-glycans of 1IGT in the protein and, even with
  covalent splitting on, keeping the 02J cap of the 6LU7 inhibitor N3 in
  the protein; every residue Engh & Huber does not cover, including
  modified amino acids and nucleic acids (polymer residues need their own
  crystallographic standards, as the 20 amino acids have Engh & Huber);
  ligands alone (it leaves out cofactors such as heme and NAD, which are
  often built by hand and worth checking).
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
  values with a citation to the paper, choosing the option that read "you
  accept publishing the values with citation (or have permission)". This
  is an accepted risk; the design does not depend on permission being
  granted. The CSV was machine-extracted from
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
  heavy atoms bonded to them, non-aromatic double bonds between C, N with at
  most three connections, O and divalent S with their heavy neighbours, and
  amide-like groups (stated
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
- **Atoms with a repeated name are left out of the working copy.** An atom
  whose name repeats an earlier atom's name in the same residue (an
  alternate location the reader kept) is left out of the working copy
  together with its bonds, in every residue the copy reaches, protein
  residues included, so no pattern matches across two alternate positions.
  The owner decided this during Plan 1 (2026-11-22). Rejected: checking
  repeated names in small-molecule residues only (a protein neighbour with
  two positions would still give a pattern two copies of one atom).
- **A row pattern looks at most two bonds past the bond, and a qualifier
  beyond that is checked as far as allowed.** A recursive SMARTS part on
  atom 1 or atom 2 may reach two bonds; on any other atom, one bond or a
  single ring. A row whose printed qualifier lies beyond this reach, such
  as "C,H-subst." on far ring atoms or `C*` on a carbon two bonds out,
  stays usable: the qualifier is written as far as the reach allows and
  the farther atoms are left unconstrained. The owner decided both during
  Plan 1 (2026-11-22 and 2026-11-23). Rejected: marking such rows unusable
  (it would drop most ring and substituted rows); unlimited recursion (the
  working copy's neighbourhood and the review of each pattern both rest on
  a fixed reach).
- **Rows labelled P(3) whose printed phosphorus is P(V) use
  four-coordinate phosphorus.** Phosphazene-ring phosphorus, and rows
  labelled P(3) whose printed substructure clearly shows P(V) (P=S, P=O or
  four printed neighbours), are written `[PX4]`, departing from the
  paper's label. The owner decided this during Plan 1 (2026-11-23 and
  2026-11-24). Rejected: following the label with `[PX3]` (the rows would
  never match the compounds the paper measured); marking the rows
  unusable.
- **The working copy is drawn with QuacPac's hypervalent normalization.**
  Before aromaticity is reassigned, the working copy is passed to
  `OEHypervalentNormalization` (OpenEye QuacPac), so a group drawn either
  charge-separated or hypervalent reaches the row patterns in one drawing,
  and every row gives the same result for either input drawing. A probe on
  2026-11-24 showed what it does: `C[S+](C)[O-]` becomes `CS(=O)C`,
  `C[S+2]([O-])([O-])C` becomes `CS(=O)(=O)C`, `CN=[S+][S-]` becomes
  `CN=S=S`, perchlorate keeps one `[O-]`, nitro groups become `N(=O)=O`,
  N-oxides `n(=O)`, azides `N=N#N`, diazo groups `C=N#N`, borane adducts
  `B=N`, `B=P` and `B=S`, and sulfur and phosphorus ylides `S=C` and
  `P=C`; carboxylates, ammonium ions and sulfate are unchanged. Rows are
  written against these normalized drawings: the probe found the examples
  of rows 41, 42, 49, 51, 162, 360, 368, 371, 620, 621, 625, 626, 627, 634
  and 738 winning no row after normalization, and row 548's negative (a
  charge-separated sulfoxide) now winning row 547, so these are rewritten;
  the nitro and nitrate rows already match. The input molecule is never
  changed. This amends decision 1, which named aromaticity as the only
  property recomputed on the copy; the drawing is now the second, and
  oehealth links OEQuacPac beside OEChem and OEBio and needs its licence.
  The owner decided this after Plan 1 (2026-11-24), when the final review
  found rows disagreeing on the two drawings (rows 519, 522 and 523
  against 704 and 709; 664 against 733), and asked that the toolkit's
  normalization be used rather than a rule written in oehealth.
  `OERemoveFormalCharge`, which QuacPac's documentation pairs with this
  function before tautomer enumeration, is not used: it changes
  protonation (acetate to acetic acid, methylammonium to methylamine,
  phosphate and sulfonate anions to acids), which is chemistry the
  molecule carries under decision 1 and selects different Allen rows.
  Rejected: a redrawing rule written in oehealth for P, S, Cl and Se only
  (it would leave the nitrogen rows untouched, but duplicates a toolkit
  function); rewriting every affected row to accept both drawings (close
  to a hundred rows re-curated and re-reviewed, with longer patterns);
  requiring one drawing in the input (a structure from a tool that writes
  the other would silently lose those bonds).

## Design

### Common rules

Both assessments work on the small-molecule residues defined below, heavy
atoms only. Each is NOT_APPLICABLE when it could assess nothing, with
`message` saying why (messages are given in each section). Its metrics
then report what was counted before assessment stopped (for example
`n_bonds` and `n_unmatched`), with `n_assessed` and `n_outliers` 0 and the
summary metric (`rmsz`, `max_distance`) left out; each section lists the
metrics. Status follows the existing rule: FAIL when any finding is an
ERROR, WARN when any is a WARNING, otherwise PASS.

Every bond and every planar group is identified by the original
molecule's atom and bond indices and assessed once, however many
small-molecule residues it touches; a bond between two small molecules
(two sugars of a glycan) gives at most one finding.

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
- Matching and planarity work on one working copy: every small-molecule
  residue, every atom within four bonds of one, and every atom of a ring
  system that has an atom among those, so no ring is cut. It is passed to
  QuacPac's `OEHypervalentNormalization` (decision 14), then its
  aromaticity is reassigned with OEChem's OpenEye aromaticity model
  (decision 1), and
  each copied atom and bond keeps a map to its original index. Hydrogen
  counts in patterns are total counts (implicit plus explicit), so a
  ligand gives the same result with and without explicit hydrogens.

### Small-molecule residues

The residues are those of the context's residue table
(`StructureContext::GetResidues`). A residue is a small molecule unless:

- `is_standard_amino_acid` is true;
- its name is in the `AminoAcid` or `NucleicAcid` category of a
  default-constructed `OEResidueCategoryData`; or
- it has fewer than two heavy atoms for which `IsMetal()` is false.

A molecule without residue data, such as a ligand read from SDF, is one
residue (OEChem gives its atoms the residue UNL 1) and so one small
molecule. A peptide-like ligand built partly from standard amino acids
(N3 in 6LU7) has those residues checked by the protein checks and its
other residues checked here.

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
  `image` when it was checked against the page image instead;
- `image_note`: required for an `image` row, giving the page and the six
  numbers as printed there;
- `negative_smiles`: for a row whose description states an exclusion
  ("Omitting 1,2-dichlorides", "1,2-dinitro omitted"), a molecule with a
  mapped bond of the excluded kind, on which this row must not win;
- `reviewed`: who checked the pattern against the row's description, which
  must be someone other than the pattern's author.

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

`scripts/check_allen_1987.py` compares every row that carries values with
the PDF's text layer, allowing for spaces inside numbers. It fails when a
`text` row does not match, when a row that does not match is not marked
`image`, or when an `image` row has no `image_note`; it prints the number
of rows matched and the number attested by image. It runs when
`OEHEALTH_ALLEN_PDF` names the PDF and is skipped otherwise; a named file
that is missing is an error, as for `OEHEALTH_STANDARD_GEOMETRY_CIF`.

A pattern may reach at most two bonds beyond either atom of its target
bond, and uses total connectivity (`X`) and total hydrogen count (`H`)
rather than explicit degree (`D`) or explicit hydrogen atoms, so explicit
hydrogens do not change which row matches. Patterns are matched against
the working copy described under "Common rules". A target bond may have
one atom outside the small molecules (an attachment bond), so a pattern
atom can lie three bonds out; the four-bond neighbourhood gives every atom
a pattern can touch all its neighbours, and a covalent ligand keeps its
real attachment.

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
in `n_bonds` only. When NOT_APPLICABLE, `rmsz` is left out and the other
five are reported, with `n_assessed` and `n_outliers` 0.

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

Planar groups are built on the working copy. Each group has core atoms,
which must all be small-molecule atoms, and member atoms, which may lie
outside the small molecules (a protein atom bonded to a ligand ring lies
in the ring's plane). Members are heavy atoms that are not metals.

1. `aromatic_ring`: each simple cycle of five or six atoms all of whose
   bonds are aromatic. The cycle's atoms are the core; the members are the
   core plus every heavy atom bonded to a core atom. In a fused system each
   such cycle is its own group (naphthalene gives two). Azulene gives
   none: the OpenEye model marks all ten atoms aromatic but not the bond
   the two rings share, so neither ring has only aromatic bonds, and that
   single bond forms no `double_bond` group either.
2. `double_bond`: each non-aromatic double bond whose two atoms (the core)
   meet all of these conditions: each is C, O, an N atom with at most three
   connections (heavy neighbours and hydrogens), or an S atom with at most
   two heavy neighbours; and neither is a cumulated atom, one with two or
   more double or triple bonds (an aromatic bond counts by its Kekulé
   order) and at most two connections. The members are the core plus both
   atoms' heavy neighbours. Double bonds to
   P, to S with more than two heavy neighbours (sulfoxides, sulfones), to
   N with four connections (amine N-oxides, aminimides and ammonium
   ylides, which decision 14's normalization draws as `CN(=O)(C)C`,
   `N=N(C)(C)C` and `CN(=C)(C)C`), and at a cumulated atom (allenes,
   ketenes, isocyanates, azides and diazo compounds) therefore give no
   group. A nitro, nitrone or azoxy N, which the normalization draws
   with two double bonds and three connections, is not cumulated: it
   forms groups, and the two N=O groups of a nitro group have the same
   members, so they count once. The four-connected N limit was
   added on 2026-11-25, when the final review found a tetrahedral
   trimethylamine N-oxide failing the planarity check at 1.386 Å.
   The cumulated-atom condition replaced "a second double bond" the
   same day, so that nitro groups, nitrones and the N=O of an N-oxide,
   which are planar, are checked.
3. `amide_like`: a `double_bond` group whose carbon is double-bonded to O,
   N or S and has a non-aromatic single bond to at least one N also takes
   in, as members, the heavy neighbours of each such N. It replaces the
   plain `double_bond` group, covering amides, ureas, carbamates, amidines
   and guanidinium; a ketone or a carboxylate stays a `double_bond` group.

A group with fewer than four members is not a planar group: it is not
counted in `n_groups` and not assessed. A group whose
members are the same atoms as an earlier group's is assessed once. The
group's least-squares plane is the plane through its centroid normal to
the eigenvector of the smallest eigenvalue of the 3×3 covariance matrix of
its members' coordinates, computed with a self-contained Jacobi
eigenvalue routine (no new dependency) so the result is deterministic for
a given input. When the members are collinear or coincident, every
distance is 0 and the group passes; `atom_integrity` reports coincident
atoms. The largest atom distance from that plane ≥ `warning_distance`
gives a WARNING and ≥ `error_distance` an ERROR, code
`ligand_planarity_outlier`.

A finding carries the group's atoms, `observed` = the largest distance,
`expected` = 0, and `details` `rms_distance` and `n_atoms`; its message
names the residue, the group kind and the atom names, for example
`A:LIG401 aromatic_ring C1 C2 C3 C4 C5 C6 C7: max distance 0.182 A from
plane (rms 0.091)`.

Metrics: `n_ligands`, `n_groups`, `n_assessed`, `n_outliers`,
`max_distance`. When NOT_APPLICABLE, `max_distance` is left out and the
other four are reported, with `n_assessed` and `n_outliers` 0.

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

Selecting the small molecules is one pass over the residue table, so it
grows linearly with the number of residues. Everything after that,
building the working copy, matching and plane fitting, covers only the
small molecules and their neighbourhood, so it grows with the number of
small-molecule atoms and not with the size of the protein. Neither check
copies or re-perceives the whole molecule.

## Testing

Python tests (pytest):

- The generator reproduces `src/data/allen_1987.cpp` byte for byte from the
  committed CSV, and the file records the CSV's SHA-256.
- Every row with `use = no` has a reason; every row with `use = yes` has a
  SMARTS pattern, an example, a `check` value and a `reviewed` value; every
  `image` row has an `image_note`.
- The PDF check passes when `OEHEALTH_ALLEN_PDF` names the PDF, is skipped
  when the variable is unset, and fails when it names a missing file.

C++ tests (GoogleTest):

- Patterns: for every usable row, the row wins against all rows for the
  mapped bond of its example molecule, both with implicit and with
  explicit hydrogens; this fails when an earlier, more general row shadows
  it. For every row with a `negative_smiles`, the row does not win for that
  molecule's mapped bond. Examples and negatives pass through the same
  normalization as the working copy. Every usable row whose example has a
  group the normalization redraws also wins on the example drawn the
  other way, charge-separated or hypervalent (decision 14).
- Normalization (decision 14): the drawings the 2026-11-24 probe recorded
  are pinned, among them a sulfoxide, a sulfone, a nitro group, pyridine
  N-oxide and an azide in both drawings, and acetate, methylammonium and
  sulfate unchanged, so a QuacPac release that changes the drawing fails
  a test; the input molecule is never modified.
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
- Selection: the residue rule on the fixtures and on residues built in
  the test, including MSE kept out, a
  sulfate and a glycerol taken in, a water and a zinc ion left out, the
  1IGT N-glycans taken in, and a single SDF ligand as one small molecule.
- Ownership: a bond between two sugars of a glycan, and a planar group
  that spans two small-molecule residues, each give at most one finding.
- Speed: the working copy for a fixture complex holds only the small
  molecules, their four-bond neighbourhood and any rings it reaches; its
  atom count is pinned, and does not change when 20 copies of crambin,
  bonded to nothing, are added to the structure. (The earlier rounds have
  no timing tests; they checked scaling through the algorithm, and this
  test does the same.)

Python tests mirror the C++ ones at a smaller scale: each assessment on one
fixture, options returned by value, and the suite.
