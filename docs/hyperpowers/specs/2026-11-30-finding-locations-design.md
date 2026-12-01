# Finding Locations and Views: Design

**Outcome:** implemented 2026-11-30 (2026-11-30-finding-locations.md); 10 decisions under docs/hyperpowers/decisions/.

Date: 2026-11-30
Status: approved design

## Goal

oehealth reports what is wrong with a structure, but not in a form that lets
anyone see where. Every finding carries an untyped `atoms` list whose meaning
depends on its code: two atoms for a bond, four for an omega torsion, the
residue's N as a stand-in for `missing_atoms` (the missing names are only in
the message text), and only the buried atom for `buried_unsatisfied`, whose
nearest partner is a distance with no identity. A viewer has to know every
code to draw anything, and some of what it would need is not recorded at all.

This round makes findings locatable. Each assessment states what its finding
refers to (an atom, a bond, an angle, a torsion, a contact, a link between
residues, a group, or a residue) and which atoms are at fault, which only
locate or define the problem, and which are the missing partner of an
interaction. It records the facts it alone knows: the nearest partner's
identity, the missing atom names, the ideal CB position, and each atom's
alternate-location code. On top of that model, core oehealth gains lookup by
atom and residue and writes per-atom severity onto a molecule for other
viewers, and an optional `oehealth.view` module, installed with
`pip install "oehealth[view]"`, draws findings in cnotebook's 3D viewer (C3D)
and on 2D depictions through OEDepict.

## Scope

In scope:

- `FindingKind`, `AtomRole`, `Point`, `AtomRef::alt_loc`, `AtomRef::role`,
  `Finding::kind`, `Finding::missing_atom_names` and `Finding::points` in
  `include/oehealth/result.h`, set by every assessment.
- The partner atom on `buried_highly_unsatisfied` and `buried_unsatisfied`,
  the missing names on `missing_atoms`, and the `ideal_cb` point on
  `cbeta_deviation`.
- `FindingIndex` and `annotate_molecule` in C++, with SWIG bindings.
- JSON schema version 2 with the new fields.
- `python/oehealth/view.py` with `show_3d`, `depict_2d` and
  `SEVERITY_COLORS`, and a `view` optional dependency on `cnotebook>=4.0`.
- Tests in C++ and Python, README updates, and a new section in the demo
  notebook (`examples/oehealth_demo.py`, which stays untracked).

Out of scope:

- Modelled positions for missing atoms.
- Changes to cnotebook. The view module uses cnotebook 4.0.0's public API.
- Report formats (HTML, PDF), PyMOL sessions, and viewers other than C3D and
  OEDepict.
- Changes to what any assessment detects, its thresholds, or its messages.

## Decisions

- **Assessments record what each finding refers to.** Each C++ assessment
  sets the finding's kind, each atom's role, and any extra location facts,
  so C++, JSON and Python consumers all read the same meaning. Rejected:
  adding only missing facts in C++ and interpreting finding codes in a
  Python registry (the meaning would live in two places, every new code
  would need a matching adapter, and JSON consumers would have to repeat the
  interpretation; the partner atom and the ideal CB are known only inside
  the assessments anyway); a report-level graph of deduplicated atoms and
  relations that findings point into by id (suites would have to merge and
  renumber the tables, one assessment's result would no longer stand alone,
  against the record "Findings refer to atoms by copied identifiers, not
  OpenEye pointers", and nothing requested needs graph queries).
- **One atom list, with a kind on the finding and a role on each atom.**
  `Finding::kind` is a `FindingKind` (`ATOM`, `BOND`, `ANGLE`, `TORSION`,
  `CONTACT`, `LINK`, `GROUP`, `RESIDUE`) and `AtomRef::role` is an
  `AtomRole` (`SUBJECT`, `CONTEXT`, `PARTNER`). Every current code fits one
  kind; the table under Finding kinds and roles fixes each one. Rejected:
  separate typed lists per finding (`bonds`, `contacts`, `residues`,
  `points`), which can describe a finding with two shapes but leaves most
  lists empty and makes every consumer walk several lists; no current code
  has two shapes.
- **Facts only an assessment knows are recorded where they are found.**
  `buried_unsatisfied_hbonds` adds the nearest candidate partner as a
  `PARTNER` atom, `missing_atoms` fills `missing_atom_names`,
  `cbeta_deviation` adds the `ideal_cb` point, and `make_atom_ref` fills
  `alt_loc`. Rejected: recovering them later from the molecule (the partner
  and the ideal position depend on the assessment's own rules, and a
  structure read with every alternate location has several atoms with the
  same chain, residue and name).
- **Lookup and annotation are C++ and take severity from subject atoms.**
  `FindingIndex` flattens a result tree and answers by atom index and by
  residue; its severity rollups count `SUBJECT` atoms only, and residues
  also take the severity of `RESIDUE` findings. `annotate_molecule` writes
  0 (no finding), 1 (INFO), 2 (WARNING) or 3 (ERROR) to every atom's
  B-factor and to generic data tags, optionally spreading each residue's
  worst severity to all its atoms. Rejected: Python-only helpers (the record
  "C++ first" keeps logic in C++ with thin Python); counting context and
  partner atoms in rollups (a buried atom's partner would be coloured as a
  problem).
- **Annotation refuses a molecule that does not match the result.** Atom
  indices are meaningful only for the molecule that was assessed, so
  `annotate_molecule` checks every atom the result references against every
  identifier the reference copies (name, residue name, chain, residue
  number, insertion code, alternate location) before writing anything, and
  throws `std::invalid_argument` (Python `ValueError`) on a mismatch. The
  check covers referenced atoms only: atoms the result does not reference,
  and coordinates, are not compared, so a result with no findings checks
  nothing. Rejected: writing what matches and skipping the rest (a copy that
  was modified, or a different molecule, would be annotated wrongly without
  any sign); storing a fingerprint of the whole molecule in the result (a
  new kind of field on every result for a check that the referenced atoms
  already make in practice).
- **The view module is optional and lives in oehealth's Python package.**
  `oehealth.view` is installed by the `view` extra, which depends on
  `cnotebook>=4.0`; the core package never imports it. Rejected: putting the
  drawing code in cnotebook (two repositories would change and release in
  step, and cnotebook would depend on oehealth's data model); keeping it
  only in the demo notebook (not reusable and not tested).
- **3D selections use the serials in cnotebook's own molecule text.**
  `show_3d` converts the molecule with cnotebook's converter and matches
  each referenced atom to the serial in that text by chain, residue number,
  insertion code, residue name, atom name and alternate location (by order
  for SDF text), then selects with `entry <name> and (index a or index b
  ...)`, where `<name>` is an entry name `show_3d` made safe and unique
  (see View module). Rejected: chain, residue and name selections (the selection
  language has no alternate-location term, so they pick the wrong atom when
  alternate locations are present); OEChem atom indices (they are not the
  order of atoms in the written file).
- **2D depictions draw one small molecule and match atoms by index.**
  `depict_2d` draws the molecule when it is a single small molecule, or the
  named residue of a complex, and highlights findings with OEDepict.
  Atoms of an extracted residue are mapped back through their original
  indices, so unnamed atoms (from SDF) still match. Rejected: matching by
  atom name (SDF atoms are unnamed); depicting whole proteins (unreadable in
  2D).
- **The JSON schema goes to version 2, and oehealth to 0.3.0.** The new
  fields are added to every atom and finding object. oehealth is 0.x, so a
  minor version marks the change. Rejected: keeping schema version 1 (a
  reader could not tell whether `kind` and `role` are present).
- **The view module is tested in Python where cnotebook is installed, and
  checked by eye in the demo notebook.** `tests/python/test_view.py` skips
  without cnotebook, so CI, which does not install the extra, skips it. The
  notebook is where the drawings are inspected; it does not replace tests.
  Rejected: adding cnotebook to the `dev` extra (CI would install a viewer
  stack it cannot render).

## Data model

`include/oehealth/result.h` gains:

```cpp
/// \brief What a finding refers to, which decides how it is drawn.
enum class FindingKind { ATOM, BOND, ANGLE, TORSION, CONTACT, LINK, GROUP, RESIDUE };

/// \brief Why an atom is listed in a finding.
enum class AtomRole {
    SUBJECT,  ///< At fault: coloured, and counted in severity rollups.
    CONTEXT,  ///< Locates or defines the problem but is not at fault.
    PARTNER,  ///< The other end of an interaction that should exist.
};

/// \brief A named position, in the molecule's coordinate frame.
struct Point {
    std::string name;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};
```

`AtomRef` gains, after `insert_code`:

```cpp
    std::string alt_loc;                ///< Empty when the atom has none.
    AtomRole role = AtomRole::SUBJECT;
```

`Finding` gains, after `details`:

```cpp
    FindingKind kind = FindingKind::ATOM;
    std::vector<std::string> missing_atom_names; ///< Set by missing_atoms only.
    std::vector<Point> points;                   ///< Named positions, e.g. "ideal_cb".
```

`make_atom_ref` in `src/common.cpp` fills `alt_loc` from the residue's
alternate-location character, empty for a blank or NUL code, as
`insert_code` is filled now. It leaves `role` at `SUBJECT`; assessments set
other roles.

The new enums sit after the `push_macro("ERROR")` block, since none of
their names is a Windows macro. SWIG exposes them as `oehealth.FindingKind_BOND`, `oehealth.AtomRole_PARTNER`
and so on, as `Severity_*` and `Status_*` are now, and `Point` is a value
type like `Metric`. The record "Python reads result fields and options by
value" applies: the new vector fields are copied on access.

## Finding kinds and roles

Every finding of each code has this kind and these atoms, in this order:

| Code | Kind | Atoms and roles |
|---|---|---|
| `bond_length_outlier`, `ligand_bond_length_outlier` | BOND | the two bonded atoms, SUBJECT |
| `bond_angle_outlier` | ANGLE | the three angle atoms, SUBJECT |
| `cis_proline`, `cis_peptide`, `twisted_peptide` | TORSION | CA, C, N, CA, SUBJECT |
| `clash` | CONTACT | the two atoms, SUBJECT |
| `chain_break` | LINK | C of the first residue and N of the next, SUBJECT |
| `invalid_valence`, `nonfinite_coordinates` | ATOM | the atom, SUBJECT |
| `buried_highly_unsatisfied`, `buried_unsatisfied` | ATOM | the buried atom, SUBJECT; then the nearest candidate partner, PARTNER, when one is within `max_donor_acceptor_distance` |
| `ca_chirality_inverted` | ATOM | N, CONTEXT; CA, SUBJECT; C and CB, CONTEXT |
| `cbeta_deviation` | ATOM | CA, CONTEXT; CB, SUBJECT; point `ideal_cb` |
| `coincident_atoms`, `duplicate_atom_name`, `ligand_planarity_outlier` | GROUP | every atom listed today, SUBJECT |
| `ramachandran_outlier` | RESIDUE | N, CA, C, SUBJECT |
| `missing_atoms` | RESIDUE | the residue's first atom (the anchor listed today), CONTEXT; `missing_atom_names` holds the missing names in the order the message gives them |

The atoms each finding lists today stay, in the same order; only the
partner atom is new. Every finding except `missing_atoms` has at least one
`SUBJECT` atom. `missing_atom_names` and `points` are empty for every other
code.

The partner is the atom that sets `nearest_partner_distance`, under the
candidate rules the assessment applies now, which this round does not
change. Candidates are the assessment's partners (typed polar atoms and
metals with finite coordinates) whose alternate-location code is compatible
with the buried atom's and whose distance is at most
`max_donor_acceptor_distance`; then:

- a metal is a candidate when the buried atom can accept; the three-bond
  rule does not apply to metals;
- a typed polar atom is a candidate when it is not within three bonds of
  the buried atom and can take the opposite role for one of the buried
  atom's roles.

Neither rule looks at hydrogen-bond geometry. When two candidates are at the
same distance, the one with the lower atom index is the partner. The partner
and the detail are present together or absent together, and
`nearest_partner_distance` keeps its current value.

`ideal_cb` is the ideal position `cbeta_deviation` already computes with
`geometry::ideal_cbeta`, in the molecule's coordinates.

## Lookup

New header `include/oehealth/index.h`:

```cpp
/// \brief A finding with the name of the assessment that produced it.
struct LocatedFinding {
    std::string assessment; ///< `assessment` of the result node holding the finding, e.g. "bond_lengths".
    Finding finding;
};

struct AtomSeverity {
    AtomRef atom;     ///< The first reference seen for this atom index, with role SUBJECT.
    Severity severity;
};

struct ResidueSeverity {
    std::string chain_id;
    int residue_number = 0;
    std::string insert_code;
    std::string residue_name;
    Severity severity = Severity::INFO;
};

/// \brief Findings of a result tree, looked up by location.
class FindingIndex {
public:
    explicit FindingIndex(const AssessmentResult& result);
    std::vector<LocatedFinding> Findings() const;
    std::vector<LocatedFinding> ForAtom(unsigned int atom_idx) const;
    std::vector<LocatedFinding> ForResidue(const std::string& chain_id, int residue_number,
                                           const std::string& insert_code = "") const;
    std::vector<AtomSeverity> AtomSeverities() const;
    std::vector<ResidueSeverity> ResidueSeverities() const;
};
```

Rules:

- The index copies the findings of the result and of every descendant, in
  depth-first order (a parent's own findings, then each child's in order),
  so it outlives the result. `Findings()` returns them in that order, and
  every other method keeps that order.
- `ForAtom` returns the findings that list the atom index in any role.
- `ForResidue` returns the findings that list any atom of the residue in
  any role. A residue is identified by chain, residue number and insertion
  code; the residue name is reported but not compared.
- `AtomSeverities` holds one entry per atom index that is a `SUBJECT` of at
  least one finding, with the worst severity among those findings, sorted
  by atom index.
- `ResidueSeverities` holds one entry per residue that contains a `SUBJECT`
  atom of some finding or any atom of a `RESIDUE` finding, with the worst
  severity among those findings, sorted by chain, residue number and
  insertion code.
- Severity order is the declaration order, INFO < WARNING < ERROR.

## Annotation

Declared in `include/oehealth/index.h`:

```cpp
struct AnnotationOptions {
    bool by_residue = false;    ///< Give every atom its residue's worst severity too.
    bool write_bfactor = true;  ///< Write the severity code to the B-factor.
    bool write_data = true;     ///< Write the oehealth_severity and oehealth_codes tags.
};

/// \brief Write per-atom severity from a result onto the molecule it came from.
/// \throws std::invalid_argument if a referenced atom is missing from mol or
///         does not match the result.
void annotate_molecule(OEChem::OEMolBase& mol, const AssessmentResult& result,
                       const AnnotationOptions& options = {});
```

Rules:

- Before writing anything, every atom reference in every finding, in any
  role, is checked: `mol` has an atom with that index, and `make_atom_ref`
  of that atom equals the reference in `atom_name`, `residue_name`,
  `chain_id`, `residue_number`, `insert_code` and `alt_loc`. The first
  mismatch throws, with a message naming the atom reference and the field
  that differs, and the molecule is left unchanged. Atoms the result does
  not reference are not checked, so a result with no findings passes and
  every atom gets code 0.
- An atom's severity code is 0 when it is the `SUBJECT` of no finding, and
  otherwise 1, 2 or 3 for the worst of INFO, WARNING and ERROR among those
  findings (the same rule as `AtomSeverities`). With `by_residue`, each atom
  takes the larger of its own code and its residue's code from
  `ResidueSeverities`.
- `write_bfactor` sets every atom's B-factor to its code, through its
  `OEResidue`, so atoms with no finding are set to 0.
- `write_data` sets the integer tag `oehealth_severity` to the code on every
  atom, replacing any earlier value. It sets the string tag `oehealth_codes`
  on every atom with a non-zero code to the distinct codes, sorted and joined
  by commas, of every finding that contributed to that atom's code, whatever
  that finding's severity: the findings that list the atom as `SUBJECT`, and
  with `by_residue` also the findings that contributed to its residue's
  entry in `ResidueSeverities` (those with a `SUBJECT` atom in the residue,
  and `RESIDUE` findings with any atom in it). On atoms with code 0 it
  removes any existing `oehealth_codes` tag, so annotating a molecule twice
  gives the same tags as annotating it once.
- Nothing else on the molecule changes. In Python the caller passes a copy
  when the original must be kept, for example
  `annotated = oechem.OEGraphMol(mol)`.

## JSON

`JSON_SCHEMA_VERSION` becomes 2. Each atom object gains `"alt_loc"` (a
string, empty when none) and `"role"` (`"subject"`, `"context"` or
`"partner"`). Each finding object gains `"kind"` (the lowercase kind name,
for example `"bond"`), `"missing_atom_names"` (a list of strings) and
`"points"` (a list of objects with `"name"`, `"x"`, `"y"` and `"z"`). A
point with a non-finite coordinate is serialized with the same rule the
existing non-finite numbers use.

## View module

`python/oehealth/view.py` imports cnotebook at module level. When cnotebook
is missing, importing `oehealth.view` raises `ImportError` with the message
`oehealth.view needs cnotebook; install it with: pip install "oehealth[view]"`.
`python/oehealth/__init__.py` does not import it.

```python
SEVERITY_COLORS: dict[int, str] = {
    oehealth.Severity_INFO: "#4C78A8",
    oehealth.Severity_WARNING: "#F58518",
    oehealth.Severity_ERROR: "#E45756",
}

def show_3d(mol, result, *, min_severity=oehealth.Severity_INFO, viewer=None,
            name=None) -> C3D: ...

def depict_2d(mol, result, *, residue=None, min_severity=oehealth.Severity_INFO,
              width=400, height=300) -> oedepict.OE2DMolDisplay: ...
```

`show_3d`:

- Uses `viewer` or a new `C3D()`, and adds `mol` with
  `add_molecule(mol, name=<entry>, generate_3d=False)`. `<entry>` is `name`,
  or the molecule's title, or `"structure"`, with every character outside
  `A-Z a-z 0-9 _ . -` replaced by `_` (an empty result becomes
  `"structure"`), because the selection language accepts unquoted entry
  names of those characters only. The points entry is `<entry>_points`.
- C3D renames an entry whose name is already taken, and cnotebook 4.0.0 has
  no public way to list a viewer's entries, so `show_3d` cannot detect a
  collision with entries the caller added. With a new viewer there is none.
  With `viewer=`, the caller must pass a `name` for which neither `<entry>`
  nor `<entry>_points` is already used in the viewer (documented on the
  function). `show_3d` keeps, per viewer object, every entry name it could
  add in a call (`<entry>` and `<entry>_points`, whether or not points were
  drawn) and raises `ValueError`, before adding anything, when a call's
  `<entry>` or `<entry>_points` is among them.
- Considers the findings of `result` and its descendants whose severity is
  at least `min_severity`.
- Maps each referenced atom to a serial: it converts `mol` with
  `cnotebook.core.convert.convert_molecule(mol, generate_3d=False)`; for PDB
  text it reads the serial, atom name, alternate location, residue name,
  chain, residue number and insertion code of each ATOM and HETATM record
  and matches them to the atom reference's fields; for SDF text it uses the
  atom's position in `mol.GetAtoms()` order. An atom reference that matches
  no record is skipped and counted in a warning issued once per call.
  Several atoms can share all of those fields (a `duplicate_atom_name`
  finding exists for exactly this case), so the mapping is one-to-one by
  order: the molecule's atoms with identical fields, in increasing atom
  index, are paired with the PDB records with those fields, in file order;
  a reference takes the serial paired with its `atom_idx`. When the counts
  differ, the unpaired atoms match no record.
- Shows the residues containing any referenced atom as sticks, and the rest
  of a protein as cartoon; a molecule with no standard amino-acid residue is
  shown entirely as sticks.
- Colours `SUBJECT` atoms with `SEVERITY_COLORS`, applying INFO, then
  WARNING, then ERROR, so an atom with several findings shows the worst.
- Draws a dashed distance (`measure_distance`) between the two atoms of
  each `CONTACT` and `LINK` finding, and from the `SUBJECT` atom to the
  `PARTNER` atom of each `ATOM` finding that has one.
- Labels each `RESIDUE` finding at one atom: its CA when listed, otherwise
  its first atom. The label is the residue (`{resn}{resi}`) followed by
  `missing` and the missing names for `missing_atoms`, and by
  `Ramachandran outlier` for `ramachandran_outlier`.
- Adds the points of the findings as a second entry, `<entry>_points`, of
  one atom per point, drawn as small spheres, so the points can be hidden
  from the viewer's sidebar. No points entry is added when there are no
  points.
- Zooms to the referenced atoms when there are any.
- Every selection is a text selection scoped to the entry,
  `entry <entry> and (index a or index b ...)`, so other entries in a shared
  viewer are untouched.
- Returns the viewer, which is still mutable, so callers can add to it.

Assumption: 3Dmol.js assigns `serial` from the PDB serial column and from
atom order for SDF, so `index` selections built from cnotebook's text pick
the intended atoms, validate via the view tests that compare the recorded
selections with the converted text and by inspecting 1A6M read with every
alternate location and the imatinib SDF in the demo notebook.

Assumption: OEChem's PDB writer keeps atoms with identical identifiers in
increasing atom-index order relative to each other, so the order pairing
above matches each such atom to its own record, validate via the view test
on a molecule with a duplicated atom name whose two copies have different
coordinates.

Assumption: the selection language accepts a parenthesized `or` list after
`entry <name> and`, validate via the demo notebook drawing on 1A6M.

`depict_2d`:

- Without `residue`, the whole of `mol` is depicted. `mol` must then
  contain no standard amino-acid residue; otherwise it raises `ValueError`
  asking for `residue=`.
- With `residue=(chain_id, residue_number)` or
  `(chain_id, residue_number, insert_code)`, it extracts that residue's
  atoms into a new molecule and depicts that; an unknown residue raises
  `ValueError`.
- Keeps a map from each depicted atom to its index in `mol`, and uses it to
  place the findings whose `SUBJECT` atoms are all depicted and whose
  severity is at least `min_severity`.
- Highlights a `BOND` finding's bond, a `GROUP` finding's atoms and the
  bonds between them, and an `ATOM` finding's atom, each in its severity's
  colour, applying INFO, then WARNING, then ERROR.
- Prepares the depiction with `OEPrepareDepiction`, builds an
  `OE2DMolDisplay` of `width` by `height`, and returns it.

## Packaging and documentation

- `[project.optional-dependencies]` in `pyproject.toml` gains
  `view = ["cnotebook>=4.0"]`; `python/pyproject.toml` gains the same table
  with the same entry.
- The README gains a section on locating findings: the kinds and roles,
  `FindingIndex`, `annotate_molecule` with the PyMOL command
  `spectrum b, blue_white_red, minimum=0, maximum=3`, and `oehealth.view`
  with its install command.
- `make_protein_health_suite`'s and the assessments' docstrings are not
  changed; the result header documents the new fields.
- The version goes to 0.3.0 with `vrzn bump minor -y` when this work is
  released.

## Tests

C++ (GoogleTest):

- For each assessment, the existing finding tests also check the kind, the
  roles and the atom order from the table, on the structures they use now.
- `buried_unsatisfied_hbonds` on crambin: each finding with
  `nearest_partner_distance` has one `PARTNER` atom at that distance from
  the buried atom, and THR 39 N, which has no candidate within 3.9 Å, has
  neither.
- `missing_atoms` on crambin with ARG 10 CZ, NH1 and NH2 deleted:
  `missing_atom_names` is `["CZ", "NH1", "NH2"]`.
- `cbeta_deviation`: the `ideal_cb` point is at the deviation's distance
  from CB.
- `make_atom_ref` on 1A6M read with every alternate location: atoms with
  codes A and B report them, and atoms with none report an empty string.
- `FindingIndex` on crambin and on damaged crambin: depth-first order,
  `ForAtom` matching a partner atom, `ForResidue` with and without an
  insertion code, and both severity rollups including a `missing_atoms`
  residue.
- `annotate_molecule`: B-factors and tags for crambin, `by_residue`
  (including `oehealth_codes` on atoms that take a residue's severity), the
  `write_*` switches, a second annotation of the same molecule giving the
  same tags, a result with no findings giving code 0 everywhere, and
  molecules that differ from the result in each copied identifier (name,
  residue name, chain, residue number, insertion code, alternate location)
  throwing with the molecule unchanged.
- JSON: schema version 2 and the new fields, including `"partner"` and
  `"residue"`.

Python (pytest):

- The enums, `Point`, and the new fields read by value, and `FindingIndex`
  and `annotate_molecule` from Python, including the `ValueError`.
- `tests/python/test_view.py`, which starts with
  `pytest.importorskip("cnotebook")`:
  - `show_3d` on crambin records colour operations whose selections name
    the serials of the subject atoms, a distance for each buried atom with a
    partner, and labels for `RESIDUE` findings.
  - On 1A6M read with every alternate location, the selections for an atom
    with alternate locations name the serial of the right one.
  - `depict_2d` on the distorted imatinib highlights the two stretched bonds,
    and on 1IEP with `residue=("A", 201)` maps the ligand's findings onto the
    extracted residue (imatinib is STI A 201 and STI B 202 in 1IEP).
  - Entry names: a title with spaces and punctuation becomes a safe entry
    name, two `show_3d` calls with different names on one viewer target
    their own entries, a repeated name raises `ValueError`, and a call
    whose `<entry>` equals an earlier call's `<entry>_points` (or the
    reverse) raises `ValueError` before adding anything.
  - Duplicate atom names: crambin with one atom record copied into the same
    residue and moved 1 A maps each of the two references in the
    `duplicate_atom_name` finding to a different serial, each the serial of
    the record at its own coordinates.
  - Importing `oehealth.view` with cnotebook hidden raises the `ImportError`
    naming the extra.
- The view tests read C3D's recorded operations. They run where cnotebook
  is installed (the main development environment has cnotebook 4.0.0); CI,
  which does not install the extra, skips them.

Demo notebook (`examples/oehealth_demo.py`, untracked): a new section,
"Findings in the structure", shows crambin's health result with
`show_3d` (buried atoms joined to their partners), myoglobin with waters
removed, `depict_2d` of the distorted imatinib driven by the section 3.5
sliders, a `ResidueSeverities` table, and `annotate_molecule` writing a PDB
file with the PyMOL command to colour it.
