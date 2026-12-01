# Finding Locations and Views Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-finding-locations-design.md

**Goal:** Make every finding locatable (kind, atom roles, partner atom, missing names, ideal CB, alternate locations), add lookup and per-atom annotation in C++ with Python bindings, and add an optional `oehealth.view` module that draws findings in cnotebook's C3D viewer and in OEDepict depictions.

**Architecture:** Each C++ assessment fills the new `Finding::kind`, `AtomRef::role`, `AtomRef::alt_loc`, `missing_atom_names` and `points` fields where it builds the finding. `FindingIndex` and `annotate_molecule` (new `include/oehealth/index.h`, `src/index.cpp`) read those fields; SWIG exposes them; `python/oehealth/view.py` turns them into C3D operations and OEDepict highlights. JSON goes to schema version 2.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem, OEBio, OEDepict from Python), SWIG 4.5, nlohmann/json, GoogleTest, pytest, cnotebook 4.0.0.

## Global Constraints

- C++17; C++ naming: classes and methods PascalCase, free functions lower_snake_case, enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case.
- The new enums (`FindingKind`, `AtomRole`) sit after the `#pragma pop_macro("ERROR")` line in `include/oehealth/result.h`; none of their names is a Windows macro.
- Messages, thresholds, metrics and what each assessment detects do not change. Every existing test keeps passing unchanged except `ToJson.RootLayoutAndOrder` and `ToJson.FindingLayout`, whose expected schema version and key lists change.
- `JSON_SCHEMA_VERSION` becomes 2. The version stays 0.2.0 in this plan; `vrzn bump minor -y` to 0.3.0 happens at release, not in a task.
- The view extra is exactly `view = ["cnotebook>=4.0"]`, in both `pyproject.toml` and `python/pyproject.toml`. `python/oehealth/__init__.py` never imports `oehealth.view`.
- The ImportError text is exactly `oehealth.view needs cnotebook; install it with: pip install "oehealth[view]"`.
- `SEVERITY_COLORS` is exactly INFO `#4C78A8`, WARNING `#F58518`, ERROR `#E45756`.
- Annotation tag names are exactly `oehealth_severity` (int) and `oehealth_codes` (string); codes 0, 1, 2, 3.
- Python code passes `ruff check`, `ruff format --check` and `mypy` (run `mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python` from the repository root). C++ passes `clang-format --dry-run --Werror`.
- Python tests run with `/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest` and `PYTHONPATH=python`. That interpreter has pytest, openeye-toolkits and cnotebook 4.0.0. Never install packages into it.
- Build in `build/debug` of the worktree. A fresh worktree configures offline with the dependency sources of the main checkout:
  `cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug -DOEHEALTH_BUILD_TESTS=ON -DOEHEALTH_BUILD_PYTHON=ON -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -DPython3_EXECUTABLE=/Users/johnss51/Applications/micromamba/envs/main/bin/python -DFETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=/Users/johnss51/Development/cpp/oehealth/build/debug/_deps/cmake_openeye-src -DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=/Users/johnss51/Development/cpp/oehealth/build/debug/_deps/googletest-src -DFETCHCONTENT_SOURCE_DIR_NLOHMANN_JSON=/Users/johnss51/Development/cpp/oehealth/build/debug/_deps/nlohmann_json-src -DFETCHCONTENT_FULLY_DISCONNECTED=ON`
- Never stage `examples/` or `CMakeUserPresets.json`. No attribution lines in commits. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- **Merge-expected files:** none; every task depends on the one before it.

## Grounding

- Result structs and the ERROR macro guard: `include/oehealth/result.h:13-25` (push/pop block), `include/oehealth/result.h:27-56` (`AtomRef`, `Finding`).
- `make_atom_ref` and the blank-to-empty rule for residue characters: `src/common.cpp:80-90`, `src/common.cpp:36-41` (`residue_char`).
- Message building from atoms, which must not see the partner atom: `src/common.cpp:110-122` (`atom_path`), `src/assessments/buried_unsatisfied_hbonds.cpp:269-273`.
- JSON writer shape (enum name switches, NaN as null, ordered keys): `src/json.cpp:18-28`, `src/json.cpp:46-51`, `src/json.cpp:65-92`; schema constant `include/oehealth/json.h:11`.
- Where each assessment builds its finding atoms: `src/assessments/geometry_outliers.cpp:61-74`, `src/assessments/clashes.cpp:138-148`, `src/assessments/valence.cpp:63-75`, `src/assessments/ramachandran.cpp:133-152`, `src/assessments/missing_atoms.cpp:55-67`, `src/assessments/atom_integrity.cpp:224-256`, `src/assessments/chain_breaks.cpp:60-66`, `src/assessments/peptide_omega.cpp:88-95`, `src/assessments/ca_chirality.cpp:50-58`, `src/assessments/cbeta_deviation.cpp:51-81`, `src/assessments/buried_unsatisfied_hbonds.cpp:216-275`, `src/assessments/ligand_bond_lengths.cpp:64-90`, `src/assessments/ligand_planarity.cpp:75-95`.
- Error handling: `std::invalid_argument` thrown from C++ maps to Python `ValueError` through the `%exception` block at `swig/oehealth.i:366-379`; example throw `src/json.cpp:58`.
- SWIG value semantics: `%feature("naturalvar")` at `swig/oehealth.i:426`, `OEHEALTH_RETURN_COPY` at `swig/oehealth.i:431-445`, forward declarations `swig/oehealth.i:415-422`, vector templates `swig/oehealth.i:454-458`, header includes `swig/oehealth.i:460-477`, non-const `OEMolBase&` typemaps from `OE_CROSS_RUNTIME_REF_TYPEMAPS` at `swig/oehealth.i:300-304`.
- Python exports: explicit import block `python/oehealth/__init__.py:604-650` and `__all__` `python/oehealth/__init__.py:652-700`.
- Build lists: `CMakeLists.txt:83-122` (`OEHEALTH_SOURCES`), `tests/cpp/CMakeLists.txt:11-47` (test sources), umbrella header `include/oehealth/oehealth.h:9-27`.
- C++ test shape and helpers: `tests/cpp/test_helpers.h:16-190` (`read_crambin`, `find_atom`, `delete_atom`, `coords`, `metric`, `mentions_atom`); assertion style `tests/cpp/test_missing_atoms.cpp:41-67`; JSON key-order tests `tests/cpp/test_json.cpp:21-90`; constructed buried fragments `tests/cpp/test_buried_unsatisfied_hbonds.cpp:48-63` and `:215-232`; pinned crambin labels `tests/cpp/test_buried_unsatisfied_hbonds.cpp:307-332`; alternate-location reading `tests/cpp/test_buried_unsatisfied_hbonds.cpp:381-395`.
- Python test shape: fixtures `tests/python/conftest.py:12-30`; class-per-topic tests and the owning-copy check `tests/python/test_oehealth.py:18-56`; PDB text edited in memory `tests/python/test_protein_health.py:28-52`.
- Packaging: `pyproject.toml:27-28` (optional dependencies), `pyproject.toml:143-146` (mypy overrides), `python/pyproject.toml:1-14`.
- cnotebook 4.0.0 API (`/Users/johnss51/Development/python/cnotebook` at 2f70d39): `C3D.add_molecule` `cnotebook/c3d/c3d.py:190-210`, `add_style` `:350-395`, `set_color` `:690-721`, `zoom_to` `:779-790`, `label_residues` `:917-946`, `measure_distance` `:948-979`; operations are recorded as dicts in `C3D._operations` and molecules as `MoleculeData` in `C3D._molecules`; `convert_molecule` `cnotebook/core/convert.py:65-110` writes PDB when `OECount(mol, OEIsStandardAminoAcid()) > 1` (`:332-343`) through `_mol_to_pdb_string` (`:378-394`), else SDF.
- 3dmol-js-gui (submodule at 2bb887b): `index N` matches `atom.serial` (`vendor/3dmol-js-gui/src/parser/evaluator.js:171`); `entry NAME` with unquoted names of `[a-zA-Z0-9_\-.]` (`src/parser/selection.pegjs:207-211`); parentheses (`selection.pegjs:56-57`); models load with `{keepH: true, assignBonds: true}` and no `altLoc` option (`src/viewer.js:355-356`).
- OEDepict highlighting idiom: `cnotebook/core/helpers.py:166-209` (`OEPrepareDepiction`, `OE2DMolDisplay`, `OEAddHighlighting`).
- README usage section to extend: `README.md:108-229`.
- none: no existing pattern for writing generic data or B-factors onto atoms, for lookup structures over results, or for a Python module with an optional dependency.

## Measured facts from the prototype

The prototype built every task below in a scratch worktree (debug build, plus a second build with `OPENEYE_USE_SHARED=ON`). All 353 C++ tests passed there, and with the shared build 201 Python tests passed and 2 skipped (the two that need the Allen PDF and the full `standard_geometry.cif`). The facts the plan relies on:

- `make_protein_health_suite()` on crambin gives 10 findings in depth-first order: bond_lengths 2, bond_angles 3, buried_unsatisfied_hbonds 5. The partners of the buried atoms SER 6 N, VAL 8 N, THR 39 N, TYR 44 O, ALA 45 N are CYS 4 O (atom 23), SER 6 O (36), none, ASN 46 N (318), CYS 4 O (23). Subject atom indices: 33, 47, 66, 67, 69, 166, 167, 204, 205, 206, 260, 261, 269, 304, 313, 314, 317, all WARNING. Residues with a subject: 6, 8, 10, 23, 29, 37, 39, 44, 45.
- Crambin with ARG 10 CZ, NH1, NH2 deleted, residue 25 deleted and `OEAssignMDLHydrogens` gives 12 findings: bond_lengths 2, bond_angles 2 (ARG 10's angle is gone), missing_atoms 1 (`A ARG 10 missing CZ, NH1, NH2`, atom ARG 10 N as CONTEXT), chain_breaks 1 (`A ALA 24 C-A CYS 26 N 3.385 A apart (chain break)`), buried 6 (adds TYR 29 N, `buried_unsatisfied`, INFO, partner atom 191). Residues in `ResidueSeverities`: 6, 8, 10, 23, 24, 26, 29, 37, 39, 44, 45.
- STI_ideal.sdf with atom 0 moved +0.5 A in x gives two ERROR `ligand_bond_length_outlier` findings on atoms (0, 1) and (0, 5). 1IEP with STI A 201 C1 (atom 4462) moved +0.5 A gives two ERROR bond findings (C1-C6, C1-C2) and one WARNING planarity finding, all in A 201.
- OEChem's PDB writer writes each atom's stored serial number. Crambin as read keeps 1 to 327. A copied atom record keeps its source's serial, so crambin with ARG 10 CA copied has two records with serial 61. Atoms built in memory have serial 0 and are written as 0. Setting `OEResidue::SetSerialNumber` on each atom is honoured. Records come out in `GetAtoms()` order, which is increasing atom index for molecules read from files, duplicates included.
- 3Dmol.js (as bundled in cnotebook) sets a PDB atom's `serial` from columns 7-11, skips any ATOM/HETATM record whose altLoc is neither blank nor the parser's `altLoc` option (default `"A"`), and sets an SDF atom's `serial` to its 0-based position. cnotebook passes no `altLoc` option, so the viewer holds conformer A and blank atoms only.
- With the debug build (static OpenEye libraries) generic data written by `annotate_molecule` is not visible to `openeye.oechem` in Python, because the extension keeps its own tag table; with `OPENEYE_USE_SHARED=ON` (as wheels are built) `GetIntData("oehealth_severity")` reads the value. B-factors are visible in both. `oehealth._build_info.OPENEYE_LIBRARY_TYPE` is `"STATIC"` or `"SHARED"`.
- SWIG returns a struct member of struct type (`LocatedFinding.finding`, `AtomSeverity.atom`) as a non-owning view; after the parent is collected the view reads garbage (`len(finding.atoms) == 0`). `OEHEALTH_RETURN_COPY(OEHEALTH::Finding)` and `OEHEALTH_RETURN_COPY(OEHEALTH::AtomRef)` make them owning copies (`.this.own()` is True).
- `oedepict.OE2DMolDisplay` keeps a reference to its molecule. Rendering a display whose molecule has been collected hangs, so `depict_2d` stores the depicted molecule on the display.
- Rendered SVG contains highlight colours in lowercase hex (`#e45756`); a bond highlighted with `OEHighlightStyle_BallAndStick` puts 5 occurrences in the SVG.

## Corrections to decision 7

The prototype contradicted two of the spec's view assumptions, and the plan gate found a third problem. The user accepted the first two corrections on 2026-11-30 (and a BACKLOG.md entry for the second, commit 4548057). The third was added by the plan gate and needs the user's approval before Task 7 starts. Task 7 below is written with all three.

Correction (2026-11-30), decision 7 (3D selections use the serials in cnotebook's own molecule text): `show_3d` adds and converts a copy of `mol` whose atoms carry serial numbers 1 to N in `GetAtoms()` order, set with `OEResidue::SetSerialNumber`, instead of `mol` itself. OEChem's PDB writer writes each atom's stored serial, which repeats for a copied atom record and is 0 for atoms built in memory, and `index N` selects every atom with serial N; in the prototype crambin with ARG 10 CA copied wrote both records as serial 61. Serials are still read from cnotebook's text for the copy (the next correction but one says how they are matched); the caller's molecule is not changed.

Correction (2026-11-30), decision 7 (3D selections use the serials in cnotebook's own molecule text): an atom reference whose `alt_loc` is neither empty nor `"A"` is counted as not drawn, in the same once-per-call warning as an unmatched reference, when the text is PDB. 3Dmol.js loads only blank and conformer-A records from PDB text by default and cnotebook does not change that, so such an atom is not in the viewer even though the text has a serial for it. This also amends the spec's first Assumption (serials picked from the PDB column hold for the atoms the viewer loads, which excludes conformers other than A).

Correction (2026-11-30), decision 7 (3D selections use the serials in cnotebook's own molecule text): with the copy numbered 1 to N, each atom's serial is the one the copy assigned it, and cnotebook's text is read to confirm that a record with that serial is present and that its atom name, residue number and alternate location equal the reference's (a mismatch is counted as not drawn), instead of matching records to atoms by all their identifiers. A PDB record keeps one character of an extended chain id (cnotebook writes `AA` and `AB` as `A` and `B`, checked while gating this plan), so matching on the chain would drop every atom of such a chain; and because each serial names one atom, atoms with identical identifiers need no pairing rule. Checked against cnotebook's real output for crambin with chains `AA`/`AB`, crambin with a copied ARG 10 CA, 1A6M read with every alternate location (139 atoms of conformers other than A identified) and STI_ideal.sdf: every atom mapped to the record holding its coordinates, with unique serials.

Assumption: 3Dmol.js assigns `serial` from the PDB serial column and 0-based atom order for SDF, so `index` selections built from cnotebook's text pick the intended atoms (for conformer A and blank atoms), validate via reading the PDB and SDF parsers in cnotebook's bundled `cnotebook/core/static/3Dmol-min.js` (done while writing this plan; see the last item of Measured facts), before Task 7. Task 7's `test_small_molecule_uses_sdf_positions` and `test_alternate_locations` confirm the Python side on the built code, and Task 10's inspection of 1A6M (every alternate location) and the imatinib SDF confirms the rendered result.

Assumption: the selection language accepts a parenthesized `or` list after `entry <name> and`, validate via the grammar in cnotebook's `vendor/3dmol-js-gui/src/parser/selection.pegjs` (lines 56-57: parentheses around any expression, and `OrExpr` as a flat list; read while writing this plan), before Task 7. Task 10's drawing of 1A6M confirms it in the rendered viewer.

---

### Task 1: Data model, alternate locations and JSON schema 2

**Risk tier:** high — changes the JSON writer, a durable record other tools read (the schema version goes to 2), and the public result structs.

**Depends on:** none

**Files:**
- Modify: `include/oehealth/result.h:25-56`
- Modify: `src/common.cpp:88`
- Modify: `include/oehealth/json.h:11`
- Modify: `src/json.cpp:44-92`
- Modify: `swig/oehealth.i:415-422`, `swig/oehealth.i:454-455`
- Test: `tests/cpp/test_result.cpp`, `tests/cpp/test_json.cpp`

**Interfaces:**
- Consumes: nothing new.
- Produces: `enum class FindingKind { ATOM, BOND, ANGLE, TORSION, CONTACT, LINK, GROUP, RESIDUE }`; `enum class AtomRole { SUBJECT, CONTEXT, PARTNER }`; `struct Point { std::string name; double x, y, z; }`; `AtomRef::alt_loc` (`std::string`, empty for none) and `AtomRef::role` (`AtomRole`, default `SUBJECT`); `Finding::kind` (default `ATOM`), `Finding::missing_atom_names` (`std::vector<std::string>`), `Finding::points` (`std::vector<Point>`). `make_atom_ref` fills `alt_loc`. JSON atom keys gain `alt_loc`, `role` (`"subject"`, `"context"`, `"partner"`); finding keys gain `kind` (lowercase name), `missing_atom_names`, `points` (objects with `name`, `x`, `y`, `z`). SWIG templates `StringVector` and `PointVector`.

**Mirror:** `src/json.cpp:18-28` for the enum-name switches; `tests/cpp/test_json.cpp:77-90` for key-order assertions.

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/test_result.cpp`, add after `TEST(AtomRef, CopiesCrambinIdentifiers)` (which ends at line 88):

```cpp
TEST(AtomRef, CopiesAlternateLocations) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(std::string(OEHEALTH_TEST_DATA_DIR) + "/1A6M.pdb"));
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
    // GLU 4 has CB in conformers A and B, and a single CA.
    std::vector<std::string> codes;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const AtomRef ref = make_atom_ref(atom);
        if (ref.residue_number == 4 && ref.atom_name == "CB") {
            codes.push_back(ref.alt_loc);
        }
    }
    EXPECT_EQ(codes, (std::vector<std::string>{"A", "B"}));
    const AtomRef alpha = make_atom_ref(find_atom(mol, 4, "CA"));
    EXPECT_EQ(alpha.alt_loc, "");
    EXPECT_EQ(alpha.role, AtomRole::SUBJECT);
}
```

In `tests/cpp/test_json.cpp`, change `sample_result()` so the finding has a second, PARTNER atom with an alternate location, a kind, missing names and a point. After `ca.residue_number = 5;` add:

```cpp
    AtomRef partner;
    partner.atom_idx = 22;
    partner.atom_name = "OG";
    partner.residue_name = "SER";
    partner.chain_id = "A";
    partner.residue_number = 6;
    partner.alt_loc = "B";
    partner.role = AtomRole::PARTNER;
```

Replace `finding.atoms = {ca};` with `finding.atoms = {ca, partner};`, and after `finding.details = {{"phi", -60.0}, {"psi", -45.0}};` add:

```cpp
    finding.kind = FindingKind::RESIDUE;
    finding.missing_atom_names = {"CZ", "NH1"};
    finding.points = {{"ideal_cb", 1.5, -2.25, std::numeric_limits<double>::quiet_NaN()}};
```

In `TEST(ToJson, RootLayoutAndOrder)` change `EXPECT_EQ(root["schema_version"], 1);` to `EXPECT_EQ(root["schema_version"], 2);`. In `TEST(ToJson, FindingLayout)` replace the two key-list assertions with:

```cpp
    EXPECT_EQ(keys(finding), (std::vector<std::string>{
                                 "code", "severity", "message", "atoms", "observed", "expected",
                                 "deviation", "details", "kind", "missing_atom_names", "points"}));
    EXPECT_EQ(finding["severity"], "WARNING");
    EXPECT_EQ(keys(finding["atoms"][0]),
              (std::vector<std::string>{"atom_idx", "atom_name", "residue_name", "residue_number",
                                        "insert_code", "chain_id", "alt_loc", "role"}));
```

(the `EXPECT_EQ(finding["severity"], "WARNING");` line between them stays). After `TEST(ToJson, FindingLayout)` add:

```cpp
TEST(ToJson, LocationFields) {
    const Json finding = Json::parse(to_json(sample_result()))["findings"][0];
    EXPECT_EQ(finding["kind"], "residue");
    EXPECT_EQ(finding["missing_atom_names"], (Json{"CZ", "NH1"}));
    EXPECT_EQ(finding["atoms"][0]["role"], "subject");
    EXPECT_EQ(finding["atoms"][0]["alt_loc"], "");
    EXPECT_EQ(finding["atoms"][1]["role"], "partner");
    EXPECT_EQ(finding["atoms"][1]["alt_loc"], "B");
    ASSERT_EQ(finding["points"].size(), 1U);
    EXPECT_EQ(keys(finding["points"][0]), (std::vector<std::string>{"name", "x", "y", "z"}));
    EXPECT_EQ(finding["points"][0]["name"], "ideal_cb");
    EXPECT_DOUBLE_EQ(finding["points"][0]["x"].get<double>(), 1.5);
    EXPECT_DOUBLE_EQ(finding["points"][0]["y"].get<double>(), -2.25);
    EXPECT_TRUE(finding["points"][0]["z"].is_null());
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build/debug -j 10 --target oehealth_tests`
Expected: compile errors such as `no member named 'alt_loc' in 'OEHEALTH::AtomRef'` and `no member named 'PARTNER'`.

- [ ] **Step 3: Add the data model**

In `include/oehealth/result.h`, after `#pragma pop_macro("ERROR")` (line 25) add:

```cpp
/// \brief What a finding refers to, which decides how it is drawn.
enum class FindingKind { ATOM, BOND, ANGLE, TORSION, CONTACT, LINK, GROUP, RESIDUE };

/// \brief Why an atom is listed in a finding.
enum class AtomRole {
    SUBJECT, ///< At fault: coloured, and counted in severity rollups.
    CONTEXT, ///< Locates or defines the problem but is not at fault.
    PARTNER, ///< The other end of an interaction that should exist.
};

/// \brief A named position, in the molecule's coordinate frame.
struct Point {
    std::string name;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};
```

In `struct AtomRef`, after `std::string insert_code; ///< Empty when the residue has none.` add:

```cpp
    std::string alt_loc;     ///< Empty when the atom has none.
    AtomRole role = AtomRole::SUBJECT;
```

In `struct Finding`, after `std::vector<Metric> details; ///< Extra numbers, e.g. phi and psi.` add:

```cpp
    FindingKind kind = FindingKind::ATOM;
    std::vector<std::string> missing_atom_names; ///< Set by missing_atoms only.
    std::vector<Point> points;                   ///< Named positions, e.g. "ideal_cb".
```

In `src/common.cpp` `make_atom_ref`, after `ref.insert_code = residue_char(residue.GetInsertCode());` add:

```cpp
    ref.alt_loc = residue_char(residue.GetAlternateLocation());
```

- [ ] **Step 4: Write schema version 2**

In `include/oehealth/json.h` change line 11 to `constexpr int JSON_SCHEMA_VERSION = 2;`.

In `src/json.cpp`, add after `status_name` (before `Json number(double value)`):

```cpp
const char* kind_name(FindingKind kind) {
    switch (kind) {
        case FindingKind::ATOM:
            return "atom";
        case FindingKind::BOND:
            return "bond";
        case FindingKind::ANGLE:
            return "angle";
        case FindingKind::TORSION:
            return "torsion";
        case FindingKind::CONTACT:
            return "contact";
        case FindingKind::LINK:
            return "link";
        case FindingKind::GROUP:
            return "group";
        case FindingKind::RESIDUE:
            return "residue";
    }
    return "unknown";
}

const char* role_name(AtomRole role) {
    switch (role) {
        case AtomRole::SUBJECT:
            return "subject";
        case AtomRole::CONTEXT:
            return "context";
        case AtomRole::PARTNER:
            return "partner";
    }
    return "unknown";
}
```

In `atom_object`, after `object["chain_id"] = atom.chain_id;` add:

```cpp
    object["alt_loc"] = atom.alt_loc;
    object["role"] = role_name(atom.role);
```

In `finding_object`, after the `object["details"] = ...;` statement add:

```cpp
    object["kind"] = kind_name(finding.kind);
    object["missing_atom_names"] = finding.missing_atom_names;
    Json points = Json::array();
    for (const Point& point : finding.points) {
        Json item = Json::object();
        item["name"] = point.name;
        item["x"] = number(point.x);
        item["y"] = number(point.y);
        item["z"] = number(point.z);
        points.push_back(item);
    }
    object["points"] = points;
```

A point coordinate goes through `number()`, the rule the other numbers use.

- [ ] **Step 5: Wrap the new vector types in SWIG**

In `swig/oehealth.i`, add `struct Point;` after `struct Metric;` in the forward declarations (line 417), and replace the first two `%template` lines (454-455) with:

```
%template(StringVector) std::vector<std::string>;
%template(AtomRefVector) std::vector<OEHEALTH::AtomRef>;
%template(MetricVector) std::vector<OEHEALTH::Metric>;
%template(PointVector) std::vector<OEHEALTH::Point>;
```

`FindingKind_*`, `AtomRole_*` and `Point` come through the existing `%include "oehealth/result.h"`.

- [ ] **Step 6: Build everything and run the tests**

Run: `cmake --build build/debug -j 10 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ToJson.*:AtomRef.*'`
Expected: PASS (9 tests). Then run the whole suite, `./build/debug/tests/cpp/oehealth_tests --gtest_brief=1`, and expect every test to pass.

- [ ] **Step 7: Format and commit**

```bash
clang-format -i include/oehealth/result.h src/common.cpp include/oehealth/json.h src/json.cpp tests/cpp/test_result.cpp tests/cpp/test_json.cpp
git add include/oehealth/result.h src/common.cpp include/oehealth/json.h src/json.cpp swig/oehealth.i tests/cpp/test_result.cpp tests/cpp/test_json.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add finding kinds, atom roles, points and alternate locations; JSON schema 2"
```

---

### Task 2: Kinds and roles in every assessment

**Risk tier:** standard — touches thirteen assessments; a wrong role changes what is coloured and counted.

**Depends on:** Task 1

**Files:**
- Modify: `src/assessments/geometry_outliers.cpp:61-66`, `src/assessments/clashes.cpp:140`, `src/assessments/valence.cpp:65`, `src/assessments/ramachandran.cpp:135`, `src/assessments/missing_atoms.cpp:58-59`, `src/assessments/atom_integrity.cpp:227,235,249`, `src/assessments/chain_breaks.cpp:62`, `src/assessments/peptide_omega.cpp:91`, `src/assessments/ca_chirality.cpp:53`, `src/assessments/cbeta_deviation.cpp:69`, `src/assessments/buried_unsatisfied_hbonds.cpp:264`, `src/assessments/ligand_bond_lengths.cpp:68`, `src/assessments/ligand_planarity.cpp:81`
- Modify: `tests/cpp/test_helpers.h`
- Test: `tests/cpp/test_assessments_geometry.cpp`, `test_peptide_omega.cpp`, `test_clashes.cpp`, `test_chain_breaks.cpp`, `test_valence.cpp`, `test_atom_integrity.cpp`, `test_ca_chirality.cpp`, `test_ramachandran.cpp`, `test_missing_atoms.cpp`, `test_cbeta_deviation.cpp`, `test_ligand_bond_lengths.cpp`, `test_ligand_planarity.cpp` (all under `tests/cpp/`)

**Interfaces:**
- Consumes: `FindingKind`, `AtomRole`, `Finding::kind`, `AtomRef::role` from Task 1.
- Produces: every finding carries the kind and roles of the spec's table. Test helper `std::vector<AtomRole> roles_of(const Finding& finding)` in `tests/cpp/test_helpers.h`.

**Mirror:** `tests/cpp/test_missing_atoms.cpp:41-67` (assertions added to the existing finding tests).

The table this task implements (atom order is unchanged everywhere):

| Code | Kind | Roles |
|---|---|---|
| `bond_length_outlier`, `ligand_bond_length_outlier` | BOND | SUBJECT, SUBJECT |
| `bond_angle_outlier` | ANGLE | 3 x SUBJECT |
| `cis_proline`, `cis_peptide`, `twisted_peptide` | TORSION | 4 x SUBJECT |
| `clash` | CONTACT | SUBJECT, SUBJECT |
| `chain_break` | LINK | SUBJECT, SUBJECT |
| `invalid_valence`, `nonfinite_coordinates` | ATOM | SUBJECT |
| `buried_highly_unsatisfied`, `buried_unsatisfied` | ATOM | SUBJECT (partner added in Task 3) |
| `ca_chirality_inverted` | ATOM | CONTEXT (N), SUBJECT (CA), CONTEXT (C), CONTEXT (CB) |
| `cbeta_deviation` | ATOM | CONTEXT (CA), SUBJECT (CB) |
| `coincident_atoms`, `duplicate_atom_name`, `ligand_planarity_outlier` | GROUP | all SUBJECT |
| `ramachandran_outlier` | RESIDUE | N, CA, C all SUBJECT |
| `missing_atoms` | RESIDUE | CONTEXT (the residue's first atom) |

- [ ] **Step 1: Add the test helper**

In `tests/cpp/test_helpers.h` add `#include <vector>` after `#include <string>`, and after `mentions_atom` add:

```cpp
/// Return the roles of a finding's atoms, in order.
inline std::vector<AtomRole> roles_of(const Finding& finding) {
    std::vector<AtomRole> roles;
    for (const AtomRef& ref : finding.atoms) {
        roles.push_back(ref.role);
    }
    return roles;
}
```

- [ ] **Step 2: Add the failing assertions to the existing finding tests**

Each block goes immediately after the named line inside the named test.

`tests/cpp/test_assessments_geometry.cpp`, `TEST(BondLengthAssessment, StretchedBondIsTheOnlyNewOutlier)`, after `EXPECT_EQ(finding.atoms[1].atom_name, "CB");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::BOND);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

Same file, `TEST(BondAngleAssessment, DistortedAngleIsTheOnlyNewOutlier)`, after `EXPECT_EQ(finding.atoms[2].atom_name, "OG");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::ANGLE);
    EXPECT_EQ(roles_of(finding),
              (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_peptide_omega.cpp`, `TEST(PeptideOmegaAssessment, CisNonProlinePeptideIsAWarning)`, after `EXPECT_EQ(finding.atoms[3].atom_name, "CA");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::TORSION);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT,
                                                        AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_clashes.cpp`, `TEST(ClashAssessment, UnbondedCarbonsTwoAngstromsApartAreAnError)`, after `EXPECT_EQ(clash.atoms.size(), 2U);`:

```cpp
    EXPECT_EQ(clash.kind, FindingKind::CONTACT);
    EXPECT_EQ(roles_of(clash), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_chain_breaks.cpp`, `TEST(ChainBreakAssessment, MovedResiduesGiveOneBreak)`, after `EXPECT_EQ(finding.atoms[1].atom_name, "N");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::LINK);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_valence.cpp`, `TEST(ValenceAssessment, PentavalentCarbonIsReported)`, after `ASSERT_EQ(finding.atoms.size(), 1U);`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
```

`tests/cpp/test_atom_integrity.cpp`, `TEST(AtomIntegrityAssessment, CopiedAtomRecordIsADuplicateName)`, after `EXPECT_EQ(finding.atoms.size(), 2U);`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::GROUP);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

Same file, `TEST(AtomIntegrityAssessment, AtomMovedOntoAnotherIsCoincident)`, after `EXPECT_EQ(finding.atoms[1].atom_idx, beta->GetIdx());`: the same two lines. Same file, `TEST(AtomIntegrityAssessment, NonFiniteCoordinateIsReported)`, after `EXPECT_EQ(result.findings[0].message, "A THR 21 CB has non-finite coordinates");` (inside the loop):

```cpp
        EXPECT_EQ(result.findings[0].kind, FindingKind::ATOM);
        EXPECT_EQ(roles_of(result.findings[0]), (std::vector<AtomRole>{AtomRole::SUBJECT}));
```

`tests/cpp/test_ca_chirality.cpp`, `TEST(CaChiralityAssessment, MirroredCbetaIsInverted)`, after `EXPECT_EQ(finding.atoms[3].atom_name, "CB");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::CONTEXT, AtomRole::SUBJECT,
                                                        AtomRole::CONTEXT, AtomRole::CONTEXT}));
```

`tests/cpp/test_ramachandran.cpp`, `TEST(RamachandranAssessment, DisallowedTorsionsGiveOneOutlier)`, after `EXPECT_EQ(finding.atoms[2].atom_name, "C");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::RESIDUE);
    EXPECT_EQ(roles_of(finding),
              (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_missing_atoms.cpp`, `TEST(MissingAtomAssessment, DeletedSideChainGivesOneFinding)`, after `EXPECT_EQ(finding.atoms[0].residue_number, 44);`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::RESIDUE);
    EXPECT_EQ(finding.atoms[0].role, AtomRole::CONTEXT);
```

`tests/cpp/test_cbeta_deviation.cpp`, `TEST(CbetaDeviationAssessment, StretchedCbetaIsAnOutlier)`, after `EXPECT_EQ(finding.atoms[1].atom_name, "CB");`:

```cpp
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::CONTEXT, AtomRole::SUBJECT}));
```

`tests/cpp/test_ligand_bond_lengths.cpp`, `TEST(LigandBondLengths, StretchedBondWarnsThenErrs)`, after `EXPECT_TRUE(mentions_atom(finding, ring) && mentions_atom(finding, methyl));`:

```cpp
        EXPECT_EQ(finding.kind, FindingKind::BOND);
        EXPECT_EQ(roles_of(finding), (std::vector<AtomRole>{AtomRole::SUBJECT, AtomRole::SUBJECT}));
```

`tests/cpp/test_ligand_planarity.cpp`, `TEST(LigandPlanarity, RingAtomOutOfPlaneWarnsThenErrs)`, after `EXPECT_EQ(finding->severity, severity);`:

```cpp
        EXPECT_EQ(finding->kind, FindingKind::GROUP);
        EXPECT_EQ(roles_of(*finding),
                  std::vector<AtomRole>(finding->atoms.size(), AtomRole::SUBJECT));
```

The valence and non-finite assertions pass before Step 4 because ATOM and SUBJECT are the defaults; they pin the table.

- [ ] **Step 3: Run the tests to verify they fail**

Run: `cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_brief=1 --gtest_filter='BondLength*:BondAngle*:PeptideOmega*:Clash*:ChainBreak*:Valence*:AtomIntegrity*:CaChirality*:Ramachandran*:MissingAtom*:CbetaDeviation*:LigandBond*:LigandPlanarity*'`
Expected: FAIL in the tests above other than the valence and non-finite ones, with messages such as `Which is: 0` for `finding.kind` where 1 (`BOND`) was expected.

- [ ] **Step 4: Set kinds and roles in the assessments**

`src/assessments/geometry_outliers.cpp`, after `finding.severity = severity;`:

```cpp
        // Two-atom terms are bonds and three-atom terms are angles, as measured above.
        finding.kind = atoms.size() == 2 ? FindingKind::BOND : FindingKind::ANGLE;
```

`src/assessments/clashes.cpp`, after `finding.severity = clash.severity;`: `finding.kind = FindingKind::CONTACT;`

`src/assessments/valence.cpp`, before `finding.atoms = {make_atom_ref(atom)};`: `finding.kind = FindingKind::ATOM;`

`src/assessments/ramachandran.cpp`, after `finding.severity = Severity::WARNING;` (inside the outlier branch): `finding.kind = FindingKind::RESIDUE;`

`src/assessments/missing_atoms.cpp`, replace

```cpp
        const AtomRef first = make_atom_ref(residue.atoms.front());
        finding.atoms.push_back(first);
```

with

```cpp
        finding.kind = FindingKind::RESIDUE;
        AtomRef first = make_atom_ref(residue.atoms.front());
        first.role = AtomRole::CONTEXT;
        finding.atoms.push_back(first);
```

`src/assessments/atom_integrity.cpp`: after `finding.severity = Severity::ERROR;` in the `nonfinite_coordinates` block add `finding.kind = FindingKind::ATOM;`; in the `duplicate_atom_name` and `coincident_atoms` blocks add `finding.kind = FindingKind::GROUP;` at the same place.

`src/assessments/chain_breaks.cpp`, before `finding.atoms = {make_atom_ref(carbon), make_atom_ref(nitrogen)};`: `finding.kind = FindingKind::LINK;`

`src/assessments/peptide_omega.cpp`, before `finding.atoms = {make_atom_ref(alpha_i), ...`: `finding.kind = FindingKind::TORSION;`

`src/assessments/ca_chirality.cpp`, replace the `finding.atoms = {...};` statement with:

```cpp
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(nitrogen), make_atom_ref(alpha), make_atom_ref(carbon),
                         make_atom_ref(beta)};
        // CA is the inverted centre; N, C and CB only define its chiral volume.
        finding.atoms[0].role = AtomRole::CONTEXT;
        finding.atoms[2].role = AtomRole::CONTEXT;
        finding.atoms[3].role = AtomRole::CONTEXT;
```

`src/assessments/cbeta_deviation.cpp`, replace `finding.atoms = {make_atom_ref(alpha), make_atom_ref(beta)};` with:

```cpp
        finding.kind = FindingKind::ATOM;
        finding.atoms = {make_atom_ref(alpha), make_atom_ref(beta)};
        finding.atoms[0].role = AtomRole::CONTEXT;
```

`src/assessments/buried_unsatisfied_hbonds.cpp`, before `finding.atoms = {make_atom_ref(atom)};`: `finding.kind = FindingKind::ATOM;`

`src/assessments/ligand_bond_lengths.cpp`, before `finding.atoms = {make_atom_ref(first), make_atom_ref(second)};`: `finding.kind = FindingKind::BOND;`

`src/assessments/ligand_planarity.cpp`, before the `for (const OEChem::OEAtomBase* atom : group.members)` loop that fills `finding.atoms`: `finding.kind = FindingKind::GROUP;`

Messages are built from `finding.atoms` with `atom_path` and `residue_label`, which read names and residues only, so roles do not change any message.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_brief=1`
Expected: every test passes.

- [ ] **Step 6: Format and commit**

```bash
clang-format -i src/assessments/*.cpp tests/cpp/test_helpers.h tests/cpp/test_*.cpp
git add src/assessments tests/cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: record the kind of every finding and the role of each atom"
```

---

### Task 3: Partner atom, missing names and the ideal CB point

**Risk tier:** standard — changes the buried-atom partner loop, whose distance detail must stay identical.

**Depends on:** Task 2

**Files:**
- Modify: `src/assessments/buried_unsatisfied_hbonds.cpp:221-275`
- Modify: `src/assessments/missing_atoms.cpp` (the block edited in Task 2)
- Modify: `src/assessments/cbeta_deviation.cpp` (the block edited in Task 2)
- Test: `tests/cpp/test_buried_unsatisfied_hbonds.cpp`, `tests/cpp/test_missing_atoms.cpp`, `tests/cpp/test_cbeta_deviation.cpp`

**Interfaces:**
- Consumes: `AtomRole::PARTNER`, `Finding::missing_atom_names`, `Finding::points`, `Point` from Task 1; kinds from Task 2.
- Produces: buried findings list the nearest candidate partner as a second atom with role `PARTNER` exactly when `nearest_partner_distance` is present (ties to the lower atom index); `missing_atoms` fills `missing_atom_names` in message order; `cbeta_deviation` adds the point `ideal_cb`.

**Mirror:** `tests/cpp/test_buried_unsatisfied_hbonds.cpp:215-232` (constructed carbonyl fragments) and `:307-332` (pinned crambin labels).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/test_buried_unsatisfied_hbonds.cpp`, after `TEST(BuriedUnsatisfiedHBondAssessment, CrambinPinned)` add:

```cpp
TEST(BuriedUnsatisfiedHBondAssessment, CrambinPartnersSitAtTheNearestDistance) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = assess(mol);
    ASSERT_EQ(result.findings.size(), 5U);
    std::vector<std::string> partners;
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.kind, FindingKind::ATOM);
        ASSERT_FALSE(finding.atoms.empty());
        EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
        if (finding.details.empty()) {
            EXPECT_EQ(finding.atoms.size(), 1U);
            partners.push_back("none");
            continue;
        }
        ASSERT_EQ(finding.atoms.size(), 2U);
        const AtomRef& partner = finding.atoms[1];
        EXPECT_EQ(partner.role, AtomRole::PARTNER);
        const auto a = coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(finding.atoms[0].atom_idx)));
        const auto b = coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(partner.atom_idx)));
        const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                                   (a[2] - b[2]) * (a[2] - b[2]));
        EXPECT_NEAR(d, finding.details[0].value, 1e-9);
        partners.push_back(residue_label(partner) + " " + partner.atom_name);
    }
    // THR 39 N has no candidate within 3.9 A, so it lists no partner.
    EXPECT_EQ(partners, (std::vector<std::string>{"A CYS 4 O", "A SER 6 O", "none", "A ASN 46 N",
                                                  "A CYS 4 O"}));
}

TEST(BuriedUnsatisfiedHBondAssessment, WeakPartnerIsListed) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* water = carbonyl.AddWater(3.7);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.kind, FindingKind::ATOM);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_idx, carbonyl.oxygen->GetIdx());
    EXPECT_EQ(finding.atoms[0].role, AtomRole::SUBJECT);
    EXPECT_EQ(finding.atoms[1].atom_idx, water->GetIdx());
    EXPECT_EQ(finding.atoms[1].role, AtomRole::PARTNER);
    EXPECT_EQ(finding.atoms[1].residue_name, "HOH");
}

TEST(BuriedUnsatisfiedHBondAssessment, MetalOutOfReachIsThePartner) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* zinc = add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {3.5, 0, 0});
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    ASSERT_EQ(result.findings[0].atoms.size(), 2U);
    EXPECT_EQ(result.findings[0].atoms[1].atom_idx, zinc->GetIdx());
    EXPECT_EQ(result.findings[0].atoms[1].role, AtomRole::PARTNER);
}

TEST(BuriedUnsatisfiedHBondAssessment, TiedPartnersGoToTheLowerAtomIndex) {
    // Two waters 3.7 A from the O, along +y and +x: neither is a standard bond.
    for (const bool y_first : {true, false}) {
        SCOPED_TRACE(y_first ? "y first" : "x first");
        Carbonyl carbonyl;
        const Vec first_xyz = y_first ? Vec{0, 3.7, 0} : Vec{3.7, 0, 0};
        const Vec second_xyz = y_first ? Vec{3.7, 0, 0} : Vec{0, 3.7, 0};
        OEChem::OEAtomBase* first =
            add(carbonyl.mol, OEChem::OEElemNo::O, "O", "HOH", 2, first_xyz);
        add(carbonyl.mol, OEChem::OEElemNo::O, "O", "HOH", 3, second_xyz);
        const AssessmentResult result = assess(carbonyl.mol, everything_buried());
        ASSERT_EQ(result.findings.size(), 1U);
        ASSERT_EQ(result.findings[0].atoms.size(), 2U);
        EXPECT_EQ(result.findings[0].atoms[1].atom_idx, first->GetIdx());
    }
}
```

In `tests/cpp/test_missing_atoms.cpp`, in `TEST(MissingAtomAssessment, DeletedSideChainGivesOneFinding)` after `EXPECT_EQ(finding.atoms[0].role, AtomRole::CONTEXT);` (added in Task 2) add:

```cpp
    EXPECT_EQ(finding.missing_atom_names,
              (std::vector<std::string>{"CD1", "CE1", "CD2", "CE2", "CZ", "OH"}));
    EXPECT_TRUE(finding.points.empty());
```

and after that test add:

```cpp
TEST(MissingAtomAssessment, MissingNamesFollowTheMessage) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    for (const char* name : {"CZ", "NH1", "NH2"}) {
        delete_atom(mol, 10, name);
    }
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].message, "A ARG 10 missing CZ, NH1, NH2");
    EXPECT_EQ(result.findings[0].missing_atom_names,
              (std::vector<std::string>{"CZ", "NH1", "NH2"}));
}
```

In `tests/cpp/test_cbeta_deviation.cpp`, in `TEST(CbetaDeviationAssessment, StretchedCbetaIsAnOutlier)` after the `roles_of` assertion added in Task 2 add:

```cpp
    ASSERT_EQ(finding.points.size(), 1U);
    EXPECT_EQ(finding.points[0].name, "ideal_cb");
    const std::array<double, 3> cb_xyz = coords(mol, cb);
    const double dx = finding.points[0].x - cb_xyz[0];
    const double dy = finding.points[0].y - cb_xyz[1];
    const double dz = finding.points[0].z - cb_xyz[2];
    EXPECT_NEAR(std::sqrt(dx * dx + dy * dy + dz * dz), finding.deviation, 1e-9);
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='BuriedUnsatisfiedHBondAssessment.*Partner*:MissingAtomAssessment.*:CbetaDeviationAssessment.StretchedCbetaIsAnOutlier'`
Expected: FAIL; the partner tests report `finding.atoms.size()` 1 where 2 was expected, `missing_atom_names` is empty, and `finding.points.size()` is 0.

- [ ] **Step 3: Track the partner in the buried assessment**

In `src/assessments/buried_unsatisfied_hbonds.cpp`, after `double nearest = std::numeric_limits<double>::infinity();` add:

```cpp
        const OEChem::OEAtomBase* nearest_atom = nullptr;
        // Grid candidates come in cell order, so a tie goes to the lower atom
        // index to keep the reported partner independent of the grid layout.
        const auto consider = [&nearest, &nearest_atom](double d,
                                                        const OEChem::OEAtomBase* candidate) {
            if (d < nearest || (d == nearest && candidate->GetIdx() < nearest_atom->GetIdx())) {
                nearest = d;
                nearest_atom = candidate;
            }
        };
```

Replace both `nearest = std::min(nearest, d);` statements (the metal branch and the typed-atom branch) with `consider(d, partner.atom);`. Replace `if (std::isfinite(nearest)) {` with `if (nearest_atom != nullptr) {`. After the `finding.message = ...;` statement add:

```cpp
        // The partner is appended after the message, which names the buried atom only.
        if (nearest_atom != nullptr) {
            AtomRef partner = make_atom_ref(nearest_atom);
            partner.role = AtomRole::PARTNER;
            finding.atoms.push_back(partner);
        }
```

The candidate rules are unchanged: `consider` is called exactly where `nearest` was updated before.

- [ ] **Step 4: Record missing names and the ideal CB**

In `src/assessments/missing_atoms.cpp`, after `finding.atoms.push_back(first);` add `finding.missing_atom_names = missing;` (`missing` already holds the names in the order the message joins them).

In `src/assessments/cbeta_deviation.cpp`, after `finding.atoms[0].role = AtomRole::CONTEXT;` add:

```cpp
        finding.points = {{"ideal_cb", ideal[0], ideal[1], ideal[2]}};
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_brief=1`
Expected: every test passes, including the unchanged `CrambinPinned` distances `3.47`, `3.53`, `none`, `3.50`, `3.32`.

- [ ] **Step 6: Format and commit**

```bash
clang-format -i src/assessments/buried_unsatisfied_hbonds.cpp src/assessments/missing_atoms.cpp src/assessments/cbeta_deviation.cpp tests/cpp/test_buried_unsatisfied_hbonds.cpp tests/cpp/test_missing_atoms.cpp tests/cpp/test_cbeta_deviation.cpp
git add src/assessments tests/cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: record buried atoms' partners, missing atom names and the ideal CB"
```

---

### Task 4: FindingIndex

**Risk tier:** standard — new public class with ordering and rollup rules.

**Depends on:** Task 3

**Files:**
- Create: `include/oehealth/index.h`, `src/index.cpp`, `tests/cpp/test_index.cpp`
- Modify: `CMakeLists.txt:112` (source list), `tests/cpp/CMakeLists.txt:23` (test list), `include/oehealth/oehealth.h:24`

**Interfaces:**
- Consumes: `Finding::kind`, `AtomRef::role` (Tasks 1-2) and the partner and `missing_atoms` atoms (Tasks 2-3), which the crambin tests pin.
- Produces: `struct LocatedFinding { std::string assessment; Finding finding; }`; `struct AtomSeverity { AtomRef atom; Severity severity; }`; `struct ResidueSeverity { std::string chain_id; int residue_number; std::string insert_code; std::string residue_name; Severity severity; }`; `class FindingIndex { explicit FindingIndex(const AssessmentResult&); std::vector<LocatedFinding> Findings() const; std::vector<LocatedFinding> ForAtom(unsigned int atom_idx) const; std::vector<LocatedFinding> ForResidue(const std::string& chain_id, int residue_number, const std::string& insert_code = "") const; std::vector<AtomSeverity> AtomSeverities() const; std::vector<ResidueSeverity> ResidueSeverities() const; }`.

**Mirror:** `src/json.cpp:94-117` (recursive walk over a result and its children).

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_index.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/oehealth.h"
#include "test_helpers.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

AtomRef ref(unsigned int atom_idx, int residue_number, AtomRole role = AtomRole::SUBJECT,
            const std::string& insert_code = "") {
    AtomRef atom;
    atom.atom_idx = atom_idx;
    atom.atom_name = "CA";
    atom.residue_name = "ALA";
    atom.chain_id = "A";
    atom.residue_number = residue_number;
    atom.insert_code = insert_code;
    atom.role = role;
    return atom;
}

Finding finding(const std::string& code, Severity severity, std::vector<AtomRef> atoms,
                FindingKind kind = FindingKind::ATOM) {
    Finding result;
    result.code = code;
    result.severity = severity;
    result.atoms = std::move(atoms);
    result.kind = kind;
    return result;
}

std::vector<std::string> codes(const std::vector<LocatedFinding>& found) {
    std::vector<std::string> names;
    for (const LocatedFinding& located : found) {
        names.push_back(located.assessment + ":" + located.finding.code);
    }
    return names;
}

/// Crambin with ARG 10 cut back to CD and residue 25 removed: one missing_atoms
/// finding, whose only atom is ARG 10 N as CONTEXT, and one chain break.
void read_damaged_crambin(OEChem::OEGraphMol& mol) {
    read_crambin(mol);
    for (const char* name : {"CZ", "NH1", "NH2"}) {
        delete_atom(mol, 10, name);
    }
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == 25) {
            mol.DeleteAtom(atom);
        }
    }
    OEChem::OEAssignMDLHydrogens(mol);
}

std::vector<unsigned int> atom_indices(const std::vector<AtomSeverity>& severities) {
    std::vector<unsigned int> indices;
    for (const AtomSeverity& entry : severities) {
        indices.push_back(entry.atom.atom_idx);
    }
    return indices;
}

std::vector<int> residue_numbers(const std::vector<ResidueSeverity>& severities) {
    std::vector<int> numbers;
    for (const ResidueSeverity& entry : severities) {
        numbers.push_back(entry.residue_number);
    }
    return numbers;
}

} // namespace

TEST(FindingIndex, FindingsAreDepthFirst) {
    AssessmentResult grandchild;
    grandchild.assessment = "grandchild";
    grandchild.findings = {finding("g", Severity::INFO, {ref(4, 4)})};
    AssessmentResult first;
    first.assessment = "first";
    first.findings = {finding("f", Severity::INFO, {ref(2, 2)})};
    first.children = {grandchild};
    AssessmentResult second;
    second.assessment = "second";
    second.findings = {finding("s", Severity::INFO, {ref(3, 3)})};
    AssessmentResult root;
    root.assessment = "root";
    root.findings = {finding("r", Severity::INFO, {ref(1, 1)})};
    root.children = {first, second};

    const FindingIndex index(root);
    EXPECT_EQ(codes(index.Findings()),
              (std::vector<std::string>{"root:r", "first:f", "grandchild:g", "second:s"}));
}

TEST(FindingIndex, OutlivesTheResult) {
    std::unique_ptr<FindingIndex> index;
    {
        AssessmentResult result;
        result.assessment = "temporary";
        result.findings = {finding("t", Severity::ERROR, {ref(7, 7)})};
        index = std::make_unique<FindingIndex>(result);
    }
    ASSERT_EQ(index->Findings().size(), 1U);
    EXPECT_EQ(index->Findings()[0].finding.atoms[0].atom_idx, 7U);
}

TEST(FindingIndex, CrambinForAtomFindsAPartner) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // bond_lengths 2, bond_angles 3, buried_unsatisfied_hbonds 5.
    ASSERT_EQ(index.Findings().size(), 10U);
    EXPECT_EQ(index.Findings()[0].assessment, "bond_lengths");
    EXPECT_EQ(index.Findings()[9].assessment, "buried_unsatisfied_hbonds");
    // CYS 4 O is the PARTNER of the buried SER 6 N and ALA 45 N, and no subject.
    const std::vector<LocatedFinding> found = index.ForAtom(find_atom(mol, 4, "O")->GetIdx());
    ASSERT_EQ(found.size(), 2U);
    EXPECT_EQ(found[0].finding.atoms[0].residue_number, 6);
    EXPECT_EQ(found[1].finding.atoms[0].residue_number, 45);
    // ALA 45 N is the subject of a bond angle and a buried finding, in index
    // order.
    EXPECT_EQ(codes(index.ForAtom(find_atom(mol, 45, "N")->GetIdx())),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForAtom(find_atom(mol, 45, "C")->GetIdx()).empty());
}

TEST(FindingIndex, CrambinForResidue) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // CYS 4 holds only partner atoms, which ForResidue counts in any role.
    EXPECT_EQ(index.ForResidue("A", 4).size(), 2U);
    EXPECT_EQ(codes(index.ForResidue("A", 45)),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForResidue("B", 45).empty());
    EXPECT_TRUE(index.ForResidue("A", 1).empty());
}

TEST(FindingIndex, ForResidueComparesTheInsertionCode) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("plain", Severity::INFO, {ref(1, 52)}),
                       finding("inserted", Severity::INFO, {ref(2, 52, AtomRole::SUBJECT, "A")})};
    const FindingIndex index(result);
    EXPECT_EQ(codes(index.ForResidue("A", 52)), (std::vector<std::string>{"test:plain"}));
    EXPECT_EQ(codes(index.ForResidue("A", 52, "A")), (std::vector<std::string>{"test:inserted"}));
    EXPECT_TRUE(index.ForResidue("A", 52, "B").empty());
}

TEST(FindingIndex, SeveritiesCountSubjectsAndResidueFindings) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {
        // Atom 1 is a subject twice; the worse severity wins. Atom 2 is context.
        finding("warn", Severity::WARNING, {ref(1, 1), ref(2, 2, AtomRole::CONTEXT)}),
        finding("err", Severity::ERROR, {ref(1, 1)}),
        // A partner's residue is not counted.
        finding("buried", Severity::INFO, {ref(3, 3), ref(9, 9, AtomRole::PARTNER)}),
        // A RESIDUE finding counts its residue even through a CONTEXT atom.
        finding("missing", Severity::WARNING, {ref(5, 5, AtomRole::CONTEXT)}, FindingKind::RESIDUE),
    };
    const FindingIndex index(result);

    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    EXPECT_EQ(atom_indices(atoms), (std::vector<unsigned int>{1, 3}));
    EXPECT_EQ(atoms[0].severity, Severity::ERROR);
    EXPECT_EQ(atoms[0].atom.role, AtomRole::SUBJECT);
    EXPECT_EQ(atoms[1].severity, Severity::INFO);

    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues), (std::vector<int>{1, 3, 5}));
    EXPECT_EQ(residues[0].severity, Severity::ERROR);
    EXPECT_EQ(residues[0].residue_name, "ALA");
    EXPECT_EQ(residues[0].chain_id, "A");
    EXPECT_EQ(residues[1].severity, Severity::INFO);
    EXPECT_EQ(residues[2].severity, Severity::WARNING);
}

TEST(FindingIndex, ResidueSeveritiesSortByChainNumberAndInsertion) {
    AtomRef b1 = ref(1, 1);
    b1.chain_id = "B";
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("x", Severity::INFO,
                               {b1, ref(2, 10, AtomRole::SUBJECT, "A"), ref(3, 10), ref(4, 2)})};
    const std::vector<ResidueSeverity> residues = FindingIndex(result).ResidueSeverities();
    ASSERT_EQ(residues.size(), 4U);
    EXPECT_EQ(residues[0].residue_number, 2);
    EXPECT_EQ(residues[1].residue_number, 10);
    EXPECT_EQ(residues[1].insert_code, "");
    EXPECT_EQ(residues[2].insert_code, "A");
    EXPECT_EQ(residues[3].chain_id, "B");
}

TEST(FindingIndex, CrambinSeverities) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    // Seven bond and angle atoms (ALA 45 N counted once) and five buried atoms;
    // the partners CYS 4 O, SER 6 O and ASN 46 N are not listed.
    EXPECT_EQ(atom_indices(atoms),
              (std::vector<unsigned int>{33, 47, 66, 67, 69, 166, 167, 204, 205, 206, 260, 261, 269,
                                         304, 313, 314, 317}));
    for (const AtomSeverity& entry : atoms) {
        EXPECT_EQ(entry.severity, Severity::WARNING);
    }
    EXPECT_EQ(residue_numbers(index.ResidueSeverities()),
              (std::vector<int>{6, 8, 10, 23, 29, 37, 39, 44, 45}));
}

TEST(FindingIndex, DamagedCrambinSeveritiesIncludeTheMissingAtomsResidue) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const unsigned int arg10_n = find_atom(mol, 10, "N")->GetIdx();
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    for (const AtomSeverity& entry : atoms) {
        EXPECT_NE(entry.atom.atom_idx, arg10_n) << "ARG 10 N is only context";
    }
    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues),
              (std::vector<int>{6, 8, 10, 23, 24, 26, 29, 37, 39, 44, 45}));
    std::map<int, Severity> by_number;
    for (const ResidueSeverity& entry : residues) {
        by_number[entry.residue_number] = entry.severity;
    }
    EXPECT_EQ(by_number[10], Severity::WARNING);
    // TYR 29 N is a weak buried atom (INFO), but TYR 29 also has a WARNING angle.
    EXPECT_EQ(by_number[29], Severity::WARNING);
    const unsigned int tyr29_n = find_atom(mol, 29, "N")->GetIdx();
    for (const AtomSeverity& entry : atoms) {
        if (entry.atom.atom_idx == tyr29_n) {
            EXPECT_EQ(entry.severity, Severity::INFO);
        }
    }
}

} // namespace OEHEALTH::test
```

Add `test_index.cpp` to `add_executable(oehealth_tests ...)` in `tests/cpp/CMakeLists.txt`, after `test_hbond_criteria.cpp`.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake -S . -B build/debug && cmake --build build/debug -j 10 --target oehealth_tests`
Expected: compile error `'oehealth/index.h' file not found` (through `oehealth.h` once Step 3 adds the include) or `use of undeclared identifier 'FindingIndex'`.

- [ ] **Step 3: Write the header and implementation**

Create `include/oehealth/index.h`:

```cpp
#ifndef OEHEALTH_INDEX_H
#define OEHEALTH_INDEX_H

#include "oehealth/result.h"

#include <string>
#include <vector>

namespace OEHEALTH {

/// \brief A finding with the name of the assessment that produced it.
struct LocatedFinding {
    std::string assessment; ///< `assessment` of the result node holding it, e.g.
                            ///< "bond_lengths".
    Finding finding;
};

/// \brief The worst severity of the findings that name an atom as a subject.
struct AtomSeverity {
    AtomRef atom; ///< The first reference seen for this atom index, with role
                  ///< SUBJECT.
    Severity severity = Severity::INFO;
};

/// \brief The worst severity of the findings located in a residue.
struct ResidueSeverity {
    std::string chain_id;
    int residue_number = 0;
    std::string insert_code;
    std::string residue_name;
    Severity severity = Severity::INFO;
};

/// \brief Findings of a result tree, looked up by location.
///
/// The index copies the findings of the result and of every descendant in
/// depth-first order (a node's own findings, then each child's in order), so it
/// outlives the result. Every method returns findings in that order.
class FindingIndex {
public:
    explicit FindingIndex(const AssessmentResult& result);

    /// \brief Every finding, in depth-first order.
    std::vector<LocatedFinding> Findings() const;

    /// \brief The findings that list the atom index in any role.
    std::vector<LocatedFinding> ForAtom(unsigned int atom_idx) const;

    /// \brief The findings that list any atom of the residue in any role.
    ///
    /// A residue is identified by chain, residue number and insertion code;
    /// the residue name is not compared.
    std::vector<LocatedFinding> ForResidue(const std::string& chain_id, int residue_number,
                                           const std::string& insert_code = "") const;

    /// \brief One entry per atom that is a SUBJECT of some finding, with the
    /// worst severity among those findings, sorted by atom index.
    std::vector<AtomSeverity> AtomSeverities() const;

    /// \brief One entry per residue that holds a SUBJECT atom of some finding
    /// or any atom of a RESIDUE finding, with the worst severity among those
    /// findings, sorted by chain, residue number and insertion code.
    std::vector<ResidueSeverity> ResidueSeverities() const;

private:
    std::vector<LocatedFinding> findings_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_INDEX_H
```

Create `src/index.cpp`:

```cpp
#include "oehealth/index.h"

#include "common.h"

#include <algorithm>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

using ResidueKey = std::tuple<std::string, int, std::string>;

ResidueKey residue_key(const AtomRef& atom) {
    return {atom.chain_id, atom.residue_number, atom.insert_code};
}

Severity worse(Severity a, Severity b) { return static_cast<int>(a) < static_cast<int>(b) ? b : a; }

void collect(const AssessmentResult& result, std::vector<LocatedFinding>& out) {
    for (const Finding& finding : result.findings) {
        out.push_back({result.assessment, finding});
    }
    for (const AssessmentResult& child : result.children) {
        collect(child, out);
    }
}

/// The residues a finding counts toward: those of its SUBJECT atoms, and for a
/// RESIDUE finding those of all its atoms. The value is the first atom seen in
/// each residue, which supplies the residue name.
std::map<ResidueKey, AtomRef> counted_residues(const Finding& finding) {
    std::map<ResidueKey, AtomRef> residues;
    for (const AtomRef& atom : finding.atoms) {
        if (atom.role == AtomRole::SUBJECT || finding.kind == FindingKind::RESIDUE) {
            residues.emplace(residue_key(atom), atom);
        }
    }
    return residues;
}

} // namespace

FindingIndex::FindingIndex(const AssessmentResult& result) { collect(result, findings_); }

std::vector<LocatedFinding> FindingIndex::Findings() const { return findings_; }

std::vector<LocatedFinding> FindingIndex::ForAtom(unsigned int atom_idx) const {
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [atom_idx](const AtomRef& atom) { return atom.atom_idx == atom_idx; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<LocatedFinding> FindingIndex::ForResidue(const std::string& chain_id,
                                                     int residue_number,
                                                     const std::string& insert_code) const {
    const ResidueKey key{chain_id, residue_number, insert_code};
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [&key](const AtomRef& atom) { return residue_key(atom) == key; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<AtomSeverity> FindingIndex::AtomSeverities() const {
    std::map<unsigned int, AtomSeverity> by_atom;
    for (const LocatedFinding& located : findings_) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role != AtomRole::SUBJECT) {
                continue;
            }
            const auto [it, inserted] =
                by_atom.emplace(atom.atom_idx, AtomSeverity{atom, located.finding.severity});
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<AtomSeverity> severities;
    severities.reserve(by_atom.size());
    for (const auto& entry : by_atom) {
        severities.push_back(entry.second);
    }
    return severities;
}

std::vector<ResidueSeverity> FindingIndex::ResidueSeverities() const {
    std::map<ResidueKey, ResidueSeverity> by_residue;
    for (const LocatedFinding& located : findings_) {
        for (const auto& [key, atom] : counted_residues(located.finding)) {
            const ResidueSeverity entry{atom.chain_id, atom.residue_number, atom.insert_code,
                                        atom.residue_name, located.finding.severity};
            const auto [it, inserted] = by_residue.emplace(key, entry);
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<ResidueSeverity> severities;
    severities.reserve(by_residue.size());
    for (const auto& entry : by_residue) {
        severities.push_back(entry.second);
    }
    return severities;
}

} // namespace OEHEALTH
```

Add `src/index.cpp` to `OEHEALTH_SOURCES` in `CMakeLists.txt`, after `src/hbond/polar_atoms.cpp`. Add `#include "oehealth/index.h"` to `include/oehealth/oehealth.h`, after `#include "oehealth/context.h"`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake -S . -B build/debug && cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='FindingIndex.*'`
Expected: PASS (9 tests).

- [ ] **Step 5: Format and commit**

```bash
clang-format -i include/oehealth/index.h src/index.cpp tests/cpp/test_index.cpp
git add include/oehealth/index.h include/oehealth/oehealth.h src/index.cpp CMakeLists.txt tests/cpp/test_index.cpp tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add FindingIndex for lookup by atom and residue"
```

---

### Task 5: annotate_molecule

**Risk tier:** standard — writes onto the caller's molecule; the all-or-nothing check must hold.

**Depends on:** Task 4

**Files:**
- Modify: `include/oehealth/index.h`, `src/index.cpp`, `tests/cpp/test_index.cpp`

**Interfaces:**
- Consumes: `FindingIndex`, `ResidueKey` helpers and `counted_residues` from Task 4 (`src/index.cpp`), `make_atom_ref` and `atom_path` from `src/common.h`.
- Produces: `struct AnnotationOptions { bool by_residue = false; bool write_bfactor = true; bool write_data = true; }`; `void annotate_molecule(OEChem::OEMolBase& mol, const AssessmentResult& result, const AnnotationOptions& options = {})`, which throws `std::invalid_argument` with a message containing the field name (`atom_name`, `residue_name`, `chain_id`, `residue_number`, `insert_code`, `alt_loc`) or `is not in the molecule`.

**Mirror:** `src/index.cpp` as left by Task 4 (anonymous-namespace helpers, `ResidueKey`).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/test_index.cpp`, add `#include <stdexcept>` after `#include <memory>`. In the anonymous namespace, before `std::vector<int> residue_numbers(`, add:

```cpp
int severity_tag_of(const OEChem::OEAtomBase* atom) {
    return atom->GetIntData(OESystem::OEGetTag("oehealth_severity"));
}

bool has_codes(const OEChem::OEAtomBase* atom) {
    return atom->HasData(OESystem::OEGetTag("oehealth_codes"));
}

std::string codes_tag_of(const OEChem::OEAtomBase* atom) {
    return atom->GetStringData(OESystem::OEGetTag("oehealth_codes"));
}

float bfactor_of(const OEChem::OEAtomBase* atom) {
    return OEChem::OEAtomGetResidue(atom).GetBFactor();
}
```

Before the closing `} // namespace OEHEALTH::test`, add:

```cpp
TEST(AnnotateMolecule, CrambinBfactorsAndTags) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    annotate_molecule(mol, result);
    const OEChem::OEAtomBase* ala45_n = find_atom(mol, 45, "N");
    EXPECT_EQ(bfactor_of(ala45_n), 2.0F);
    EXPECT_EQ(severity_tag_of(ala45_n), 2);
    EXPECT_EQ(codes_tag_of(ala45_n), "bond_angle_outlier,buried_highly_unsatisfied");
    // A partner is not at fault.
    const OEChem::OEAtomBase* cys4_o = find_atom(mol, 4, "O");
    EXPECT_EQ(bfactor_of(cys4_o), 0.0F);
    EXPECT_EQ(severity_tag_of(cys4_o), 0);
    EXPECT_FALSE(has_codes(cys4_o));
    // Without by_residue, an atom with no finding of its own stays at 0.
    const OEChem::OEAtomBase* ala45_c = find_atom(mol, 45, "C");
    EXPECT_EQ(bfactor_of(ala45_c), 0.0F);
    EXPECT_FALSE(has_codes(ala45_c));
}

TEST(AnnotateMolecule, ByResidueSpreadsSeverityAndCodes) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    AnnotationOptions options;
    options.by_residue = true;
    annotate_molecule(mol, result, options);
    const OEChem::OEAtomBase* ala45_c = find_atom(mol, 45, "C");
    EXPECT_EQ(bfactor_of(ala45_c), 2.0F);
    EXPECT_EQ(codes_tag_of(ala45_c), "bond_angle_outlier,buried_highly_unsatisfied");
    // ARG 10's only finding is missing_atoms, a RESIDUE finding with a CONTEXT atom.
    const OEChem::OEAtomBase* arg10_ca = find_atom(mol, 10, "CA");
    EXPECT_EQ(severity_tag_of(arg10_ca), 2);
    EXPECT_EQ(codes_tag_of(arg10_ca), "missing_atoms");
    // TYR 29 N is INFO itself and takes TYR 29's WARNING; both codes are listed.
    const OEChem::OEAtomBase* tyr29_n = find_atom(mol, 29, "N");
    EXPECT_EQ(severity_tag_of(tyr29_n), 2);
    EXPECT_EQ(codes_tag_of(tyr29_n), "bond_angle_outlier,buried_unsatisfied");
}

TEST(AnnotateMolecule, SwitchesLimitWhatIsWritten) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    const OEChem::OEAtomBase* ala45_n = find_atom(mol, 45, "N");
    const float original = bfactor_of(ala45_n);
    ASSERT_NE(original, 2.0F);

    AnnotationOptions data_only;
    data_only.write_bfactor = false;
    annotate_molecule(mol, result, data_only);
    EXPECT_EQ(bfactor_of(ala45_n), original);
    EXPECT_EQ(severity_tag_of(ala45_n), 2);

    OEChem::OEGraphMol fresh;
    read_crambin(fresh);
    AnnotationOptions bfactor_only;
    bfactor_only.write_data = false;
    annotate_molecule(fresh, result, bfactor_only);
    const OEChem::OEAtomBase* fresh_n = find_atom(fresh, 45, "N");
    EXPECT_EQ(bfactor_of(fresh_n), 2.0F);
    EXPECT_FALSE(fresh_n->HasData(OESystem::OEGetTag("oehealth_severity")));
    EXPECT_FALSE(has_codes(fresh_n));
}

TEST(AnnotateMolecule, AnnotatingAgainReplacesTags) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    AnnotationOptions by_residue;
    by_residue.by_residue = true;
    annotate_molecule(mol, result, by_residue);
    annotate_molecule(mol, result);
    OEChem::OEGraphMol once;
    read_damaged_crambin(once);
    annotate_molecule(once, result);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = once.GetAtoms(); atom; ++atom) {
        const OEChem::OEAtomBase* twice = mol.GetAtom(OEChem::OEHasAtomIdx(atom->GetIdx()));
        EXPECT_EQ(severity_tag_of(twice), severity_tag_of(atom)) << atom->GetIdx();
        EXPECT_EQ(bfactor_of(twice), bfactor_of(atom)) << atom->GetIdx();
        ASSERT_EQ(has_codes(twice), has_codes(atom)) << atom->GetIdx();
        if (has_codes(atom)) {
            EXPECT_EQ(codes_tag_of(twice), codes_tag_of(atom)) << atom->GetIdx();
        }
    }
    // ARG 10 CA had codes only through by_residue; they are gone.
    EXPECT_FALSE(has_codes(find_atom(mol, 10, "CA")));
}

TEST(AnnotateMolecule, NoFindingsGivesZeroEverywhere) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    AssessmentResult empty;
    empty.assessment = "empty";
    annotate_molecule(mol, empty);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_EQ(bfactor_of(atom), 0.0F);
        EXPECT_EQ(severity_tag_of(atom), 0);
        EXPECT_FALSE(has_codes(atom));
    }
}

TEST(AnnotateMolecule, MismatchThrowsAndLeavesTheMoleculeUnchanged) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    // The last finding is ALA 45 N's buried finding; change its partner, CYS 4 O,
    // so that the check must reach past the subject atoms.
    const std::vector<std::pair<std::string, void (*)(AtomRef&)>> edits = {
        {"atom_name", [](AtomRef& atom) { atom.atom_name = "OXT"; }},
        {"residue_name", [](AtomRef& atom) { atom.residue_name = "SER"; }},
        {"chain_id", [](AtomRef& atom) { atom.chain_id = "B"; }},
        {"residue_number", [](AtomRef& atom) { atom.residue_number += 100; }},
        {"insert_code", [](AtomRef& atom) { atom.insert_code = "A"; }},
        {"alt_loc", [](AtomRef& atom) { atom.alt_loc = "A"; }},
        {"is not in the molecule", [](AtomRef& atom) { atom.atom_idx = 100000; }},
    };
    std::vector<float> bfactors;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        bfactors.push_back(bfactor_of(atom));
    }
    for (const auto& [field, edit] : edits) {
        SCOPED_TRACE(field);
        AssessmentResult changed = result;
        AssessmentResult& buried = changed.children.back();
        ASSERT_EQ(buried.assessment, "buried_unsatisfied_hbonds");
        AtomRef& partner = buried.findings.back().atoms.at(1);
        ASSERT_EQ(partner.role, AtomRole::PARTNER);
        edit(partner);
        try {
            annotate_molecule(mol, changed);
            ADD_FAILURE() << "no exception";
        } catch (const std::invalid_argument& error) {
            EXPECT_NE(std::string(error.what()).find(field), std::string::npos) << error.what();
        }
        std::size_t i = 0;
        for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom, ++i) {
            EXPECT_EQ(bfactor_of(atom), bfactors[i]);
            EXPECT_FALSE(atom->HasData(OESystem::OEGetTag("oehealth_severity")));
        }
    }
}
```

Leave a blank line after each inserted block.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build/debug -j 10 --target oehealth_tests`
Expected: compile errors `use of undeclared identifier 'annotate_molecule'` and `unknown type name 'AnnotationOptions'`.

- [ ] **Step 3: Declare and implement annotation**

Replace `include/oehealth/index.h` with:

```cpp
#ifndef OEHEALTH_INDEX_H
#define OEHEALTH_INDEX_H

#include "oehealth/result.h"

#include <oechem.h>

#include <string>
#include <vector>

namespace OEHEALTH {

/// \brief A finding with the name of the assessment that produced it.
struct LocatedFinding {
    std::string assessment; ///< `assessment` of the result node holding it, e.g.
                            ///< "bond_lengths".
    Finding finding;
};

/// \brief The worst severity of the findings that name an atom as a subject.
struct AtomSeverity {
    AtomRef atom; ///< The first reference seen for this atom index, with role
                  ///< SUBJECT.
    Severity severity = Severity::INFO;
};

/// \brief The worst severity of the findings located in a residue.
struct ResidueSeverity {
    std::string chain_id;
    int residue_number = 0;
    std::string insert_code;
    std::string residue_name;
    Severity severity = Severity::INFO;
};

/// \brief Findings of a result tree, looked up by location.
///
/// The index copies the findings of the result and of every descendant in
/// depth-first order (a node's own findings, then each child's in order), so it
/// outlives the result. Every method returns findings in that order.
class FindingIndex {
public:
    explicit FindingIndex(const AssessmentResult& result);

    /// \brief Every finding, in depth-first order.
    std::vector<LocatedFinding> Findings() const;

    /// \brief The findings that list the atom index in any role.
    std::vector<LocatedFinding> ForAtom(unsigned int atom_idx) const;

    /// \brief The findings that list any atom of the residue in any role.
    ///
    /// A residue is identified by chain, residue number and insertion code;
    /// the residue name is not compared.
    std::vector<LocatedFinding> ForResidue(const std::string& chain_id, int residue_number,
                                           const std::string& insert_code = "") const;

    /// \brief One entry per atom that is a SUBJECT of some finding, with the
    /// worst severity among those findings, sorted by atom index.
    std::vector<AtomSeverity> AtomSeverities() const;

    /// \brief One entry per residue that holds a SUBJECT atom of some finding
    /// or any atom of a RESIDUE finding, with the worst severity among those
    /// findings, sorted by chain, residue number and insertion code.
    std::vector<ResidueSeverity> ResidueSeverities() const;

private:
    std::vector<LocatedFinding> findings_;
};

/// \brief What annotate_molecule writes.
struct AnnotationOptions {
    bool by_residue = false;   ///< Give every atom its residue's worst severity too.
    bool write_bfactor = true; ///< Write the severity code to the B-factor.
    bool write_data = true;    ///< Write the oehealth_severity and oehealth_codes tags.
};

/// \brief Write per-atom severity from a result onto the molecule it came from.
///
/// The code is 0 for an atom that is the SUBJECT of no finding, else 1, 2 or 3
/// for the worst of INFO, WARNING and ERROR. Every atom reference in the result
/// is checked against mol before anything is written; atoms the result does not
/// reference are not checked.
///
/// \throws std::invalid_argument if a referenced atom is missing from mol or
///         does not match the result.
void annotate_molecule(OEChem::OEMolBase& mol, const AssessmentResult& result,
                       const AnnotationOptions& options = {});

} // namespace OEHEALTH

#endif // OEHEALTH_INDEX_H
```

Replace `src/index.cpp` with:

```cpp
#include "oehealth/index.h"

#include "common.h"

#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

using ResidueKey = std::tuple<std::string, int, std::string>;

ResidueKey residue_key(const AtomRef& atom) {
    return {atom.chain_id, atom.residue_number, atom.insert_code};
}

Severity worse(Severity a, Severity b) { return static_cast<int>(a) < static_cast<int>(b) ? b : a; }

void collect(const AssessmentResult& result, std::vector<LocatedFinding>& out) {
    for (const Finding& finding : result.findings) {
        out.push_back({result.assessment, finding});
    }
    for (const AssessmentResult& child : result.children) {
        collect(child, out);
    }
}

/// The residues a finding counts toward: those of its SUBJECT atoms, and for a
/// RESIDUE finding those of all its atoms. The value is the first atom seen in
/// each residue, which supplies the residue name.
std::map<ResidueKey, AtomRef> counted_residues(const Finding& finding) {
    std::map<ResidueKey, AtomRef> residues;
    for (const AtomRef& atom : finding.atoms) {
        if (atom.role == AtomRole::SUBJECT || finding.kind == FindingKind::RESIDUE) {
            residues.emplace(residue_key(atom), atom);
        }
    }
    return residues;
}

/// A severity and the finding codes behind it, for one atom or one residue.
struct Rollup {
    Severity severity = Severity::INFO;
    std::set<std::string> codes;

    void Add(const Finding& finding) {
        severity = codes.empty() ? finding.severity : worse(severity, finding.severity);
        codes.insert(finding.code);
    }
};

std::string describe(const AtomRef& ref) {
    std::string text = "atom_idx " + std::to_string(ref.atom_idx) + " (" + atom_path({ref});
    if (!ref.alt_loc.empty()) {
        text += " altloc " + ref.alt_loc;
    }
    return text + ")";
}

void check_field(const AtomRef& ref, const char* field, const std::string& in_result,
                 const std::string& in_mol) {
    if (in_result != in_mol) {
        throw std::invalid_argument("annotate_molecule: " + describe(ref) + " has " + field + " '" +
                                    in_mol + "' in the molecule but '" + in_result +
                                    "' in the result");
    }
}

void check_reference(const std::vector<OEChem::OEAtomBase*>& by_idx, const AtomRef& ref) {
    if (ref.atom_idx >= by_idx.size() || by_idx[ref.atom_idx] == nullptr) {
        throw std::invalid_argument("annotate_molecule: " + describe(ref) +
                                    " is not in the molecule");
    }
    const AtomRef actual = make_atom_ref(by_idx[ref.atom_idx]);
    check_field(ref, "atom_name", ref.atom_name, actual.atom_name);
    check_field(ref, "residue_name", ref.residue_name, actual.residue_name);
    check_field(ref, "chain_id", ref.chain_id, actual.chain_id);
    check_field(ref, "residue_number", std::to_string(ref.residue_number),
                std::to_string(actual.residue_number));
    check_field(ref, "insert_code", ref.insert_code, actual.insert_code);
    check_field(ref, "alt_loc", ref.alt_loc, actual.alt_loc);
}

std::string join(const std::set<std::string>& codes) {
    std::string text;
    for (const std::string& code : codes) {
        text += (text.empty() ? "" : ",") + code;
    }
    return text;
}

} // namespace

FindingIndex::FindingIndex(const AssessmentResult& result) { collect(result, findings_); }

std::vector<LocatedFinding> FindingIndex::Findings() const { return findings_; }

std::vector<LocatedFinding> FindingIndex::ForAtom(unsigned int atom_idx) const {
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [atom_idx](const AtomRef& atom) { return atom.atom_idx == atom_idx; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<LocatedFinding> FindingIndex::ForResidue(const std::string& chain_id,
                                                     int residue_number,
                                                     const std::string& insert_code) const {
    const ResidueKey key{chain_id, residue_number, insert_code};
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [&key](const AtomRef& atom) { return residue_key(atom) == key; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<AtomSeverity> FindingIndex::AtomSeverities() const {
    std::map<unsigned int, AtomSeverity> by_atom;
    for (const LocatedFinding& located : findings_) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role != AtomRole::SUBJECT) {
                continue;
            }
            const auto [it, inserted] =
                by_atom.emplace(atom.atom_idx, AtomSeverity{atom, located.finding.severity});
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<AtomSeverity> severities;
    severities.reserve(by_atom.size());
    for (const auto& entry : by_atom) {
        severities.push_back(entry.second);
    }
    return severities;
}

std::vector<ResidueSeverity> FindingIndex::ResidueSeverities() const {
    std::map<ResidueKey, ResidueSeverity> by_residue;
    for (const LocatedFinding& located : findings_) {
        for (const auto& [key, atom] : counted_residues(located.finding)) {
            const ResidueSeverity entry{atom.chain_id, atom.residue_number, atom.insert_code,
                                        atom.residue_name, located.finding.severity};
            const auto [it, inserted] = by_residue.emplace(key, entry);
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<ResidueSeverity> severities;
    severities.reserve(by_residue.size());
    for (const auto& entry : by_residue) {
        severities.push_back(entry.second);
    }
    return severities;
}

void annotate_molecule(OEChem::OEMolBase& mol, const AssessmentResult& result,
                       const AnnotationOptions& options) {
    std::vector<OEChem::OEAtomBase*> by_idx(mol.GetMaxAtomIdx(), nullptr);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        by_idx[atom->GetIdx()] = atom;
    }
    const std::vector<LocatedFinding> findings = FindingIndex(result).Findings();
    // Every reference is checked before anything is written, so a mismatch
    // leaves the molecule unchanged.
    for (const LocatedFinding& located : findings) {
        for (const AtomRef& ref : located.finding.atoms) {
            check_reference(by_idx, ref);
        }
    }

    std::map<unsigned int, Rollup> atom_rollups;
    std::map<ResidueKey, Rollup> residue_rollups;
    for (const LocatedFinding& located : findings) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role == AtomRole::SUBJECT) {
                atom_rollups[atom.atom_idx].Add(located.finding);
            }
        }
        if (options.by_residue) {
            for (const auto& entry : counted_residues(located.finding)) {
                residue_rollups[entry.first].Add(located.finding);
            }
        }
    }

    const unsigned int severity_tag = OESystem::OEGetTag("oehealth_severity");
    const unsigned int codes_tag = OESystem::OEGetTag("oehealth_codes");
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        int code = 0;
        std::set<std::string> codes;
        const auto add = [&code, &codes](const Rollup& rollup) {
            code = std::max(code, static_cast<int>(rollup.severity) + 1);
            codes.insert(rollup.codes.begin(), rollup.codes.end());
        };
        if (const auto found = atom_rollups.find(atom->GetIdx()); found != atom_rollups.end()) {
            add(found->second);
        }
        if (options.by_residue) {
            const auto found = residue_rollups.find(residue_key(make_atom_ref(atom)));
            if (found != residue_rollups.end()) {
                add(found->second);
            }
        }
        if (options.write_bfactor) {
            OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
            residue.SetBFactor(static_cast<float>(code));
            OEChem::OEAtomSetResidue(atom, residue);
        }
        if (options.write_data) {
            atom->SetIntData(severity_tag, code);
            if (code == 0) {
                atom->DeleteData(codes_tag);
            } else {
                atom->SetStringData(codes_tag, join(codes));
            }
        }
    }
}

} // namespace OEHEALTH
```

The check runs over every reference before the first write, so a mismatch leaves the molecule unchanged. Tags are set through `OESystem::OEGetTag`, and `oehealth_codes` is deleted from atoms whose code is 0 so that a second annotation gives the same tags.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build build/debug -j 10 --target oehealth_tests && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='FindingIndex.*:AnnotateMolecule.*'`
Expected: PASS (15 tests). Then `./build/debug/tests/cpp/oehealth_tests --gtest_brief=1`: every test passes.

- [ ] **Step 5: Format and commit**

```bash
clang-format -i include/oehealth/index.h src/index.cpp tests/cpp/test_index.cpp
git add include/oehealth/index.h src/index.cpp tests/cpp/test_index.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add annotate_molecule to write per-atom severity onto a molecule"
```

---

### Task 6: Python bindings for locations, the index and annotation

**Risk tier:** standard — SWIG ownership rules; a missing copy typemap gives views that read freed memory.

**Depends on:** Task 5

**Files:**
- Modify: `swig/oehealth.i` (forward declarations, `OEHEALTH_RETURN_COPY` list, templates, includes)
- Modify: `python/oehealth/__init__.py:604-700`
- Create: `tests/python/test_locations.py`

**Interfaces:**
- Consumes: everything in `include/oehealth/result.h` and `include/oehealth/index.h` from Tasks 1-5.
- Produces (Python): `oehealth.FindingKind_ATOM` ... `FindingKind_RESIDUE` (0-7), `AtomRole_SUBJECT`, `AtomRole_CONTEXT`, `AtomRole_PARTNER` (0-2), `Point`, `LocatedFinding`, `AtomSeverity`, `ResidueSeverity`, `FindingIndex` (methods return tuples of owning copies), `AnnotationOptions`, `annotate_molecule(mol, result, options=AnnotationOptions())` raising `ValueError` on a mismatch. `Finding.missing_atom_names` reads as a tuple of str and `Finding.points` as a tuple of `Point`.

**Mirror:** `tests/python/test_oehealth.py:36-56` (values survive `gc.collect()` and own their memory).

- [ ] **Step 1: Write the failing tests**

Create `tests/python/test_locations.py`:

```python
"""Tests for finding locations, the finding index and annotation in the Python bindings."""

import gc

import pytest

import oehealth
from oehealth import _build_info

# Generic data written by the extension is visible to openeye.oechem only when both
# use the same OpenEye libraries, as wheels do; a static development build keeps its
# own tag table.
SHARED_RUNTIME = getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") == "SHARED"


def atom_named(mol, residue_number, name):
    """Return the atom of a residue with a trimmed name."""
    from openeye import oechem

    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


class TestDataModel:
    """Kinds, roles, points and missing names read by value."""

    def test_enums_are_exposed(self):
        kinds = [
            oehealth.FindingKind_ATOM,
            oehealth.FindingKind_BOND,
            oehealth.FindingKind_ANGLE,
            oehealth.FindingKind_TORSION,
            oehealth.FindingKind_CONTACT,
            oehealth.FindingKind_LINK,
            oehealth.FindingKind_GROUP,
            oehealth.FindingKind_RESIDUE,
        ]
        assert kinds == list(range(8))
        roles = [oehealth.AtomRole_SUBJECT, oehealth.AtomRole_CONTEXT, oehealth.AtomRole_PARTNER]
        assert roles == [0, 1, 2]

    def test_defaults(self):
        finding = oehealth.Finding()
        assert finding.kind == oehealth.FindingKind_ATOM
        assert finding.missing_atom_names == ()
        assert finding.points == ()
        atom = oehealth.AtomRef()
        assert atom.alt_loc == ""
        assert atom.role == oehealth.AtomRole_SUBJECT

    def test_point_is_a_value_type(self):
        point = oehealth.Point()
        point.name = "ideal_cb"
        point.x, point.y, point.z = 1.0, 2.0, 3.0
        assert (point.name, point.x, point.y, point.z) == ("ideal_cb", 1.0, 2.0, 3.0)

    def test_partner_and_kind_survive_collection(self, crambin):
        findings = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).findings
        gc.collect()
        first = findings[0]
        assert first.kind == oehealth.FindingKind_ATOM
        assert isinstance(first.atoms, tuple)
        assert [atom.role for atom in first.atoms] == [
            oehealth.AtomRole_SUBJECT,
            oehealth.AtomRole_PARTNER,
        ]
        assert (first.atoms[1].residue_name, first.atoms[1].atom_name) == ("CYS", "O")

    def test_missing_atom_names_and_points(self, crambin):
        from openeye import oechem

        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        finding = oehealth.MissingAtomAssessment().Run(crambin).findings[0]
        assert finding.kind == oehealth.FindingKind_RESIDUE
        assert finding.missing_atom_names == ("CZ", "NH1", "NH2")
        assert finding.atoms[0].role == oehealth.AtomRole_CONTEXT

        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = oechem.OEFloatArray(3)
        beta = oechem.OEFloatArray(3)
        cb = atom_named(crambin, 45, "CB")
        crambin.GetCoords(atom_named(crambin, 45, "CA"), alpha)
        crambin.GetCoords(cb, beta)
        length = sum((beta[k] - alpha[k]) ** 2 for k in range(3)) ** 0.5
        moved = [beta[k] + 0.3 * (beta[k] - alpha[k]) / length for k in range(3)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        found = oehealth.CbetaDeviationAssessment().Run(crambin).findings
        assert len(found) == 1
        assert [point.name for point in found[0].points] == ["ideal_cb"]

    def test_json_has_the_new_fields(self, crambin):
        data = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).to_dict()
        assert oehealth.JSON_SCHEMA_VERSION == 2
        finding = data["findings"][0]
        assert finding["kind"] == "atom"
        assert [atom["role"] for atom in finding["atoms"]] == ["subject", "partner"]
        assert finding["atoms"][1]["alt_loc"] == ""
        assert finding["missing_atom_names"] == []
        assert finding["points"] == []


class TestFindingIndex:
    """FindingIndex looks findings up by atom and residue."""

    def test_located_values_are_owning_copies(self, crambin):
        # LocatedFinding.finding and AtomSeverity.atom are struct members; without the
        # copy typemaps they would be views into a parent that is already collected.
        result = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        finding = oehealth.FindingIndex(result).Findings()[0].finding
        atom = oehealth.FindingIndex(result).AtomSeverities()[0].atom
        gc.collect()
        assert finding.this.own()
        assert atom.this.own()
        assert len(finding.atoms) == 2
        assert (atom.residue_number, atom.atom_name) == (6, "N")

    def test_lookup_on_crambin(self, crambin):
        index = oehealth.FindingIndex(oehealth.make_protein_health_suite().Run(crambin))
        gc.collect()
        findings = index.Findings()
        assert isinstance(findings, tuple)
        assert len(findings) == 10
        assert findings[0].assessment == "bond_lengths"
        partner = atom_named(crambin, 4, "O").GetIdx()
        assert [located.finding.atoms[0].residue_number for located in index.ForAtom(partner)] == [
            6,
            45,
        ]
        assert len(index.ForResidue("A", 45)) == 2
        assert len(index.ForResidue("A", 45, "")) == 2
        assert all(entry.severity == oehealth.Severity_WARNING for entry in index.AtomSeverities())
        assert [entry.residue_number for entry in index.ResidueSeverities()] == [
            6, 8, 10, 23, 29, 37, 39, 44, 45,
        ]  # fmt: skip


class TestAnnotateMolecule:
    """annotate_molecule writes severity onto the molecule."""

    def test_bfactors(self, crambin):
        from openeye import oechem

        result = oehealth.make_protein_health_suite().Run(crambin)
        annotated = oechem.OEGraphMol(crambin)
        oehealth.annotate_molecule(annotated, result)
        assert oechem.OEAtomGetResidue(atom_named(annotated, 45, "N")).GetBFactor() == 2.0
        assert oechem.OEAtomGetResidue(atom_named(annotated, 4, "O")).GetBFactor() == 0.0
        # The original is untouched.
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "N")).GetBFactor() != 2.0

    def test_by_residue_option(self, crambin):
        from openeye import oechem

        options = oehealth.AnnotationOptions()
        assert (options.by_residue, options.write_bfactor, options.write_data) == (
            False,
            True,
            True,
        )
        options.by_residue = True
        result = oehealth.make_protein_health_suite().Run(crambin)
        oehealth.annotate_molecule(crambin, result, options)
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "C")).GetBFactor() == 2.0

    @pytest.mark.skipif(not SHARED_RUNTIME, reason="needs the shared OpenEye libraries")
    def test_tags(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        oehealth.annotate_molecule(crambin, result)
        atom = atom_named(crambin, 45, "N")
        assert atom.GetIntData("oehealth_severity") == 2
        assert atom.GetStringData("oehealth_codes") == (
            "bond_angle_outlier,buried_highly_unsatisfied"
        )

    def test_mismatch_raises_value_error(self, crambin):
        from openeye import oechem

        result = oehealth.make_protein_health_suite().Run(crambin)
        other = oechem.OEGraphMol()
        oechem.OESmilesToMol(other, "CCO")
        with pytest.raises(ValueError, match="is not in the molecule"):
            oehealth.annotate_molecule(other, result)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_locations.py -v`
Expected: FAIL with `AttributeError: module 'oehealth' has no attribute 'FindingKind_ATOM'` (the names are not exported yet).

- [ ] **Step 3: Extend the SWIG interface**

In `swig/oehealth.i`, add to the forward declarations after `class Assessment;`:

```
struct LocatedFinding;
struct AtomSeverity;
struct ResidueSeverity;
```

After `OEHEALTH_RETURN_COPY(OEHEALTH::LigandPlanarityOptions)` add:

```
// LocatedFinding::finding and AtomSeverity::atom are struct members, which SWIG
// would return as views into a parent that Python may collect first.
OEHEALTH_RETURN_COPY(OEHEALTH::Finding)
OEHEALTH_RETURN_COPY(OEHEALTH::AtomRef)
```

After `%template(AssessmentVector) std::vector<std::shared_ptr<OEHEALTH::Assessment>>;` add:

```
%template(LocatedFindingVector) std::vector<OEHEALTH::LocatedFinding>;
%template(AtomSeverityVector) std::vector<OEHEALTH::AtomSeverity>;
%template(ResidueSeverityVector) std::vector<OEHEALTH::ResidueSeverity>;
```

After `%include "oehealth/json.h"` add `%include "oehealth/index.h"`. The header is already in the wrapper's `%{ #include "oehealth/oehealth.h" %}` block through the umbrella header.

- [ ] **Step 4: Export the names**

In `python/oehealth/__init__.py`, add these names to the `from .oehealth import (...)` block and, quoted, to `__all__`, each in the sorted position ruff's isort order gives (the block and the list are sorted the same way):

`AnnotationOptions` (after `THRESHOLD_TOLERANCE`); `AtomRole_CONTEXT`, `AtomRole_PARTNER`, `AtomRole_SUBJECT`, `AtomSeverity` (after `AtomRef`); `FindingIndex`, `FindingKind_ANGLE`, `FindingKind_ATOM`, `FindingKind_BOND`, `FindingKind_CONTACT`, `FindingKind_GROUP`, `FindingKind_LINK`, `FindingKind_RESIDUE`, `FindingKind_TORSION` (after `Finding`); `LocatedFinding` (after `LigandPlanarityOptions`); `Point` (after `PeptideOmegaAssessment`); `ResidueSeverity` (after `RamachandranAssessment`); `annotate_molecule` (after `ValenceAssessment` in the import block, after `"__version_info__"` in `__all__`).

- [ ] **Step 5: Build and run the tests**

Run: `cmake --build build/debug -j 10 && PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_locations.py -v -rs`
Expected: 11 passed, 1 skipped (`test_tags`: "needs the shared OpenEye libraries", because the debug build links OpenEye statically). Then run `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q` and expect no failures.

- [ ] **Step 6: Lint, type-check and commit**

```bash
ruff check python/oehealth/__init__.py tests/python/test_locations.py
ruff format --check python/oehealth/__init__.py tests/python/test_locations.py
mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python
git add swig/oehealth.i python/oehealth/__init__.py tests/python/test_locations.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: expose finding locations, FindingIndex and annotate_molecule to Python"
```

---

### Task 7: oehealth.view.show_3d and the view extra

**Risk tier:** standard — new module whose selections must name the right atoms in another project's viewer.

**Depends on:** Task 6

Before starting: the third correction under "Corrections to decision 7" (serials taken from the numbered copy) must be approved by the user; the first two already are. If it is not approved, stop and report back.

**Files:**
- Create: `python/oehealth/view.py`, `tests/python/test_view.py`
- Modify: `pyproject.toml:27-28` (extra), `pyproject.toml:143-146` (mypy override), `python/pyproject.toml:9-12`

**Interfaces:**
- Consumes (Python): `oehealth.FindingIndex`, `FindingKind_*`, `AtomRole_*`, `Severity_*`, `AtomRef` fields, `Finding.points`, `Finding.missing_atom_names` from Task 6; `cnotebook.C3D` (`add_molecule`, `add_style`, `set_color`, `measure_distance`, `label_residues`, `zoom_to`) and `cnotebook.core.convert.convert_molecule`.
- Produces: `oehealth.view.SEVERITY_COLORS: dict[int, str]`; `show_3d(mol, result, *, min_severity=oehealth.Severity_INFO, viewer=None, name=None) -> C3D`; private helpers `_findings(result, min_severity)` and `_residue_key_of(atom)` that Task 8 reuses.

- [ ] **Step 1: Write the failing tests**

Create `tests/python/test_view.py`:

```python
"""Tests for oehealth.view, which draws findings with cnotebook and OEDepict."""

import importlib
import re
import sys
from pathlib import Path

import pytest

pytest.importorskip("cnotebook")

from openeye import oechem

import oehealth
from oehealth import view

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
INDEX = re.compile(r"index (\d+)")


def read(file_name, flavor=None):
    """Read a file from tests/data, optionally with a PDB input flavor."""
    stream = oechem.oemolistream(str(DATA_DIR / file_name))
    if flavor is not None:
        stream.SetFlavor(oechem.OEFormat_PDB, flavor)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def read_pdb_text(text):
    stream = oechem.oemolistream()
    stream.SetFormat(oechem.OEFormat_PDB)
    assert stream.openstring(text)
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


def atom_named(mol, residue_number, name):
    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


def records(viewer, entry):
    """Map serial to (chain, residue number, residue name, atom name, altloc, x) for an entry."""
    data = next(mol for mol in viewer._molecules if mol.name == entry).data
    table = {}
    for line in data.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            table[int(line[6:11])] = (
                line[21:22].strip(),
                int(line[22:26]),
                line[17:20].strip(),
                line[12:16].strip(),
                line[16:17].strip(),
                float(line[30:38]),
            )
    return table


def operations(viewer, op):
    return [operation for operation in viewer._operations if operation["op"] == op]


def serials(selection):
    return {int(number) for number in INDEX.findall(selection)}


def distorted_imatinib():
    """STI_ideal.sdf with atom 0 moved 0.5 A: bonds 0-1 and 0-5 become ERROR outliers."""
    mol = read("STI_ideal.sdf")
    atom = mol.GetAtom(oechem.OEHasAtomIdx(0))
    x, y, z = mol.GetCoords(atom)
    mol.SetCoords(atom, oechem.OEFloatArray([x + 0.5, y, z]))
    return mol


class TestShow3d:
    """show_3d records selections that name the right atoms."""

    def test_colors_distances_and_zoom_on_crambin(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result)
        table = records(viewer, "CRAMBIN")
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for located in oehealth.FindingIndex(result).Findings()
            for atom in located.finding.atoms
            if atom.role == oehealth.AtomRole_SUBJECT
        }
        colors = operations(viewer, "color")
        assert [operation["color"] for operation in colors] == [
            view.SEVERITY_COLORS[oehealth.Severity_WARNING]
        ]
        assert colors[0]["selection"].startswith("entry CRAMBIN and (index ")
        colored = {table[serial][:4] for serial in serials(colors[0]["selection"])}
        assert colored == subjects
        # Four buried atoms have a partner; THR 39 N has none.
        distances = operations(viewer, "distance")
        assert len(distances) == 4
        pairs = {
            (table[serials(op["a"]).pop()][:4], table[serials(op["b"]).pop()][:4])
            for op in distances
        }
        assert (("A", 6, "SER", "N"), ("A", 4, "CYS", "O")) in pairs
        assert viewer._zoom_to.startswith("entry CRAMBIN and (index ")

    def test_residue_findings_are_labelled(self, crambin):
        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        oechem.OEAssignMDLHydrogens(crambin)
        result = oehealth.MissingAtomAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="damaged")
        labels = operations(viewer, "label")
        assert [label["template"] for label in labels] == ["ARG10 missing CZ, NH1, NH2"]
        anchor = serials(labels[0]["selection"]).pop()
        assert records(viewer, "damaged")[anchor][1:4] == (10, "ARG", "N")
        # The only atom is CONTEXT, so nothing is coloured.
        assert operations(viewer, "color") == []

    def test_points_entry(self, crambin):
        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = crambin.GetCoords(atom_named(crambin, 45, "CA"))
        cb = atom_named(crambin, 45, "CB")
        beta = crambin.GetCoords(cb)
        length = sum((b - a) ** 2 for a, b in zip(alpha, beta, strict=True)) ** 0.5
        moved = [b + 0.3 * (b - a) / length for a, b in zip(alpha, beta, strict=True)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        result = oehealth.CbetaDeviationAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="cb")
        assert [mol.name for mol in viewer._molecules] == ["cb", "cb_points"]
        assert viewer._molecules[1].format == "sdf"
        assert viewer._molecules[1].num_atoms == 1

    def test_no_points_entry_without_points(self, crambin):
        viewer = view.show_3d(crambin, oehealth.BondLengthAssessment().Run(crambin))
        assert [mol.name for mol in viewer._molecules] == ["CRAMBIN"]

    def test_alternate_locations(self):
        flavor = (
            oechem.OEIFlavor_Generic_Default
            | oechem.OEIFlavor_PDB_Default
            | oechem.OEIFlavor_PDB_ALTLOC
        )
        mol = read("1A6M.pdb", flavor)
        # GLU 4 has CB in conformers A and B; a finding names both.
        betas = [
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
            and atom.GetName().strip() == "CB"
        ]
        finding = oehealth.Finding()
        finding.code = "test"
        finding.kind = oehealth.FindingKind_GROUP
        refs = []
        for atom in betas:
            ref = oehealth.AtomRef()
            ref.atom_idx = atom.GetIdx()
            ref.atom_name = "CB"
            ref.residue_name = "GLU"
            ref.chain_id = "A"
            ref.residue_number = 4
            ref.alt_loc = oechem.OEAtomGetResidue(atom).GetAlternateLocation().strip()
            refs.append(ref)
        finding.atoms = refs
        result = oehealth.AssessmentResult()
        result.findings = [finding]
        # 3Dmol.js loads conformer A only, so the B atom is reported as not drawn.
        with pytest.warns(UserWarning, match="1 atom reference"):
            viewer = view.show_3d(mol, result, name="myoglobin")
        table = records(viewer, "myoglobin")
        colored = serials(operations(viewer, "color")[0]["selection"])
        assert [table[serial][3:5] for serial in colored] == [("CB", "A")]

    def test_alternate_location_mismatch_is_not_drawn(self):
        flavor = (
            oechem.OEIFlavor_Generic_Default
            | oechem.OEIFlavor_PDB_Default
            | oechem.OEIFlavor_PDB_ALTLOC
        )
        mol = read("1A6M.pdb", flavor)
        # GLU 4 CB of conformer A, referenced with a blank alternate location: the
        # index, name and residue number match its record but the conformer does not.
        beta = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 4
            and atom.GetName().strip() == "CB"
            and oechem.OEAtomGetResidue(atom).GetAlternateLocation() == "A"
        )
        ref = oehealth.AtomRef()
        ref.atom_idx = beta.GetIdx()
        ref.atom_name = "CB"
        ref.residue_name = "GLU"
        ref.chain_id = "A"
        ref.residue_number = 4
        ref.alt_loc = ""
        finding = oehealth.Finding()
        finding.code = "test"
        finding.kind = oehealth.FindingKind_ATOM
        finding.atoms = [ref]
        result = oehealth.AssessmentResult()
        result.findings = [finding]
        with pytest.warns(UserWarning, match="1 atom reference"):
            viewer = view.show_3d(mol, result, name="mismatch")
        assert operations(viewer, "color") == []

    def test_duplicate_atom_names_get_their_own_serials(self):
        lines = (DATA_DIR / "1crn.pdb").read_text().splitlines(keepends=True)
        text = []
        for line in lines:
            text.append(line)
            if line.startswith("ATOM  ") and int(line[22:26]) == 10 and line[12:16] == " CA ":
                text.append(f"{line[:30]}{float(line[30:38]) + 1.0:8.3f}{line[38:]}")
        mol = read_pdb_text("".join(text))
        result = oehealth.AtomIntegrityAssessment().Run(mol)
        assert [finding.code for finding in result.findings] == ["duplicate_atom_name"]
        viewer = view.show_3d(mol, result, name="copy")
        table = records(viewer, "copy")
        colored = sorted(serials(operations(viewer, "color")[0]["selection"]))
        assert len(colored) == 2
        for ref, serial in zip(result.findings[0].atoms, colored, strict=True):
            atom = mol.GetAtom(oechem.OEHasAtomIdx(ref.atom_idx))
            assert table[serial][5] == pytest.approx(mol.GetCoords(atom)[0], abs=1e-3)

    def test_extended_chain_ids(self, crambin):
        # A PDB record keeps one character of an extended chain id: cnotebook
        # writes "AA" and "AB" as "A" and "B". Serials must still find every atom.
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID("AA" if residue.GetResidueNumber() < 20 else "AB")
            oechem.OEAtomSetResidue(atom, residue)
        result = oehealth.make_protein_health_suite().Run(crambin)
        located = oehealth.FindingIndex(result).Findings()
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for item in located
            for atom in item.finding.atoms
            if atom.role == oehealth.AtomRole_SUBJECT
        }
        assert {chain for chain, *_ in subjects} == {"AA", "AB"}
        viewer = view.show_3d(crambin, result, name="chains")
        table = records(viewer, "chains")
        colored = {
            table[serial][1:4]
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        assert colored == {subject[1:] for subject in subjects}
        partners = sum(
            any(atom.role == oehealth.AtomRole_PARTNER for atom in item.finding.atoms)
            for item in located
        )
        assert len(operations(viewer, "distance")) == partners

    def test_small_molecule_uses_sdf_positions(self):
        mol = distorted_imatinib()
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        viewer = view.show_3d(mol, result, name="sti")
        assert viewer._molecules[0].format == "sdf"
        # SDF serials are 0-based positions; atoms 0, 1 and 5 are the subjects.
        assert serials(operations(viewer, "color")[0]["selection"]) == {0, 1, 5}
        assert operations(viewer, "style")[0]["selection"] == "entry sti"

    def test_min_severity(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result, min_severity=oehealth.Severity_ERROR)
        assert operations(viewer, "color") == []
        assert viewer._zoom_to is None


class TestEntryNames:
    """Entry names are safe and never reused within one viewer."""

    def test_title_is_made_safe(self, crambin):
        crambin.SetTitle("my protein (v2)")
        viewer = view.show_3d(crambin, oehealth.AssessmentResult())
        assert viewer._molecules[0].name == "my_protein__v2_"

    def test_two_entries_on_one_viewer(self, crambin):
        result = oehealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result, name="first")
        view.show_3d(crambin, result, viewer=viewer, name="second")
        selections = [operation["selection"] for operation in operations(viewer, "color")]
        assert selections[0].startswith("entry first and ")
        assert selections[1].startswith("entry second and ")

    def test_repeated_name_raises(self, crambin):
        viewer = view.show_3d(crambin, oehealth.AssessmentResult(), name="one")
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, oehealth.AssessmentResult(), viewer=viewer, name="one")

    @pytest.mark.parametrize(("first", "second"), [("a", "a_points"), ("a_points", "a")])
    def test_points_name_collision_raises_before_adding(self, crambin, first, second):
        viewer = view.show_3d(crambin, oehealth.AssessmentResult(), name=first)
        count = len(viewer._molecules)
        with pytest.raises(ValueError, match="already added"):
            view.show_3d(crambin, oehealth.AssessmentResult(), viewer=viewer, name=second)
        assert len(viewer._molecules) == count


def test_import_without_cnotebook_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "cnotebook", None)
    monkeypatch.setitem(sys.modules, "cnotebook.core.convert", None)
    monkeypatch.delitem(sys.modules, "oehealth.view")
    with pytest.raises(ImportError, match=r'pip install "oehealth\[view\]"'):
        importlib.import_module("oehealth.view")
```

The tests read C3D's recorded `_operations` and `_molecules`; `records()` parses the entry's PDB text, so every selection is checked against the text the viewer will load.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_view.py -v`
Expected: collection error `ImportError: cannot import name 'view' from 'oehealth'`.

- [ ] **Step 3: Write the module**

Create `python/oehealth/view.py`:

```python
"""Draw oehealth findings in cnotebook's 3D viewer.

Install the optional dependencies with ``pip install "oehealth[view]"``.
"""

from __future__ import annotations

import re
import warnings
import weakref
from collections import defaultdict
from collections.abc import Iterable

try:
    from cnotebook import C3D
    from cnotebook.core.convert import convert_molecule
except ImportError as error:
    raise ImportError(
        'oehealth.view needs cnotebook; install it with: pip install "oehealth[view]"'
    ) from error

from openeye import oechem

import oehealth

__all__ = ["SEVERITY_COLORS", "show_3d"]

SEVERITY_COLORS: dict[int, str] = {
    oehealth.Severity_INFO: "#4C78A8",
    oehealth.Severity_WARNING: "#F58518",
    oehealth.Severity_ERROR: "#E45756",
}

# Severities in drawing order, so that a later (worse) colour wins on an atom.
_SEVERITY_ORDER = (oehealth.Severity_INFO, oehealth.Severity_WARNING, oehealth.Severity_ERROR)

_UNSAFE_ENTRY_CHARS = re.compile(r"[^A-Za-z0-9_.-]")

# Entry names each viewer has been given by show_3d. C3D renames a repeated entry
# without saying so, and selections would then name the wrong entry.
_ENTRIES: weakref.WeakKeyDictionary[C3D, set[str]] = weakref.WeakKeyDictionary()

# (chain, residue number, insertion code)
_ResidueKey = tuple[str, int, str]
# (atom name, residue number, alternate location) of one PDB record
_Record = tuple[str, int, str]


def _findings(result: oehealth.AssessmentResult, min_severity: int) -> list[oehealth.Finding]:
    """Return the findings of a result tree at or above a severity, depth first."""
    return [
        located.finding
        for located in oehealth.FindingIndex(result).Findings()
        if located.finding.severity >= min_severity
    ]


def _entry_name(name: str | None, mol: oechem.OEMolBase) -> str:
    """Return an entry name the selection language accepts unquoted."""
    entry = _UNSAFE_ENTRY_CHARS.sub("_", name or mol.GetTitle() or "structure")
    return entry or "structure"


def _residue_key_of(atom: oechem.OEAtomBase) -> _ResidueKey:
    residue = oechem.OEAtomGetResidue(atom)
    return (
        residue.GetExtChainID().strip(),
        residue.GetResidueNumber(),
        residue.GetInsertCode().strip(),
    )


def _pdb_records(text: str) -> dict[int, _Record]:
    """Map the serial of each ATOM and HETATM record to what the record holds."""
    records: dict[int, _Record] = {}
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            records[int(line[6:11])] = (
                line[12:16].strip(),
                int(line[22:26]),
                line[16:17].strip(),
            )
    return records


def _serials(numbered: oechem.OEMolBase) -> dict[int, tuple[int, _Record | None]]:
    """Map each atom index of a numbered copy to its serial in cnotebook's text.

    The copy's atoms carry serials 1 to N in atom order (see ``_numbered_copy``),
    so each atom's serial is known without matching identifiers. The PDB text is
    read only to confirm that a record with that serial is there and to learn
    what it holds; chains are never compared, because a PDB record keeps one
    character of an extended chain id. In SDF text an atom's serial is its
    0-based position, and the value holds no record.
    """
    data = convert_molecule(numbered, generate_3d=False)
    atoms = list(numbered.GetAtoms())
    if data.format != "pdb":
        return {atom.GetIdx(): (position, None) for position, atom in enumerate(atoms)}
    records = _pdb_records(data.data)
    return {
        atom.GetIdx(): (serial, records[serial])
        for serial, atom in enumerate(atoms, start=1)
        if serial in records
    }


def _numbered_copy(mol: oechem.OEMolBase) -> oechem.OEGraphMol:
    """Return a copy of mol whose atoms carry serial numbers 1 to N in atom order.

    OEChem's PDB writer writes each atom's stored serial number, which is 0 for
    atoms made in memory and repeats for copied records, and an ``index`` term
    selects every atom with that serial. Renumbering a copy makes each serial
    name one atom without changing the caller's molecule.
    """
    copy = oechem.OEGraphMol(mol)
    for serial, atom in enumerate(copy.GetAtoms(), start=1):
        residue = oechem.OEAtomGetResidue(atom)
        residue.SetSerialNumber(serial)
        oechem.OEAtomSetResidue(atom, residue)
    return copy


def _selection(entry: str, serials: Iterable[int]) -> str:
    terms = " or ".join(f"index {serial}" for serial in sorted(set(serials)))
    return f"entry {entry} and ({terms})"


def _points_molecule(points: list[oehealth.Point], title: str) -> oechem.OEGraphMol:
    """Return a molecule with one unbonded atom at each point."""
    mol = oechem.OEGraphMol()
    mol.SetTitle(title)
    for point in points:
        atom = mol.NewAtom(oechem.OEElemNo_C)
        atom.SetName(point.name)
        mol.SetCoords(atom, oechem.OEFloatArray([point.x, point.y, point.z]))
    mol.SetDimension(3)
    return mol


def show_3d(
    mol: oechem.OEMolBase,
    result: oehealth.AssessmentResult,
    *,
    min_severity: int = oehealth.Severity_INFO,
    viewer: C3D | None = None,
    name: str | None = None,
) -> C3D:
    """Draw the findings of a result on its molecule in a cnotebook 3D viewer.

    The molecule is added as one entry, the residues holding any referenced atom
    are shown as sticks and the rest of a protein as cartoon, and subject atoms
    are coloured by severity (worst on top). Contacts and links are joined by a
    dashed distance, as are buried atoms and their partners. Residue findings are
    labelled, and named points (such as ``ideal_cb``) are added as a second
    entry, ``<entry>_points``, of small spheres.

    :param mol: The molecule the result was computed on.
    :param result: An assessment or suite result.
    :param min_severity: Draw only findings at or above this severity.
    :param viewer: A viewer to add to. Give a ``name`` for which neither
        ``<name>`` nor ``<name>_points`` is already an entry in it.
    :param name: Entry name; defaults to the molecule's title, then
        ``"structure"``. Characters outside ``A-Z a-z 0-9 _ . -`` become ``_``.
    :returns: The viewer, still open to further changes.
    :raises ValueError: If an earlier ``show_3d`` call on this viewer used the
        entry name or its points entry name.
    """
    viewer = C3D() if viewer is None else viewer
    entry = _entry_name(name, mol)
    names = {entry, f"{entry}_points"}
    used = _ENTRIES.setdefault(viewer, set())
    if names & used:
        raise ValueError(
            f"entry {entry!r} or {entry + '_points'!r} was already added to this viewer; "
            "pass a different name"
        )
    used |= names

    numbered = _numbered_copy(mol)
    viewer.add_molecule(numbered, name=entry, generate_3d=False)
    findings = _findings(result, min_severity)
    serial_of = _serials(numbered)
    # The copy keeps the atom order of mol, so positions translate indices.
    index_of = {
        atom.GetIdx(): copy_atom.GetIdx()
        for atom, copy_atom in zip(mol.GetAtoms(), numbered.GetAtoms(), strict=True)
    }

    unmatched = 0

    def serial(ref: oehealth.AtomRef) -> int | None:
        nonlocal unmatched
        found = serial_of.get(index_of.get(ref.atom_idx, -1))
        record = None if found is None else found[1]
        # A record that does not hold the referenced atom (name, residue number
        # and alternate location) means the result came from another molecule.
        # 3Dmol.js reads only blank and "A" alternate locations from PDB text, so
        # an atom of any other conformer is not in the viewer.
        if (
            found is None
            or (record is not None and record != (ref.atom_name, ref.residue_number, ref.alt_loc))
            or (record is not None and ref.alt_loc not in ("", "A"))
        ):
            unmatched += 1
            return None
        return found[0]

    referenced: set[int] = set()
    residues: set[_ResidueKey] = set()
    colored: dict[int, set[int]] = defaultdict(set)
    distances: list[tuple[int, int]] = []
    labels: list[tuple[int, str]] = []
    points: list[oehealth.Point] = []
    for finding in findings:
        mapped = [(ref, serial(ref)) for ref in finding.atoms]
        for ref, number in mapped:
            if number is None:
                continue
            referenced.add(number)
            residues.add((ref.chain_id, ref.residue_number, ref.insert_code))
            if ref.role == oehealth.AtomRole_SUBJECT:
                colored[finding.severity].add(number)
        kind = finding.kind
        numbers = [number for _, number in mapped]
        if kind in (oehealth.FindingKind_CONTACT, oehealth.FindingKind_LINK):
            ends = [number for number in numbers if number is not None]
            if len(numbers) == 2 and len(ends) == 2:
                distances.append((ends[0], ends[1]))
        elif kind == oehealth.FindingKind_ATOM:
            subject = next(
                (n for r, n in mapped if r.role == oehealth.AtomRole_SUBJECT and n is not None),
                None,
            )
            partner = next(
                (n for r, n in mapped if r.role == oehealth.AtomRole_PARTNER and n is not None),
                None,
            )
            if subject is not None and partner is not None:
                distances.append((subject, partner))
        elif kind == oehealth.FindingKind_RESIDUE:
            anchor = next((n for r, n in mapped if r.atom_name == "CA" and n is not None), None)
            if anchor is None:
                anchor = numbers[0] if numbers else None
            if anchor is not None and finding.atoms:
                first = finding.atoms[0]
                text = f"{first.residue_name}{first.residue_number}{first.insert_code}"
                if finding.code == "missing_atoms":
                    text += " missing " + ", ".join(finding.missing_atom_names)
                elif finding.code == "ramachandran_outlier":
                    text += " Ramachandran outlier"
                labels.append((anchor, text))
        points.extend(finding.points)

    if unmatched:
        warnings.warn(
            f"{unmatched} atom reference(s) matched no atom in the viewer and are not drawn",
            stacklevel=2,
        )

    is_protein = oechem.OECount(mol, oechem.OEIsStandardAminoAcid()) > 0
    if is_protein:
        viewer.add_style("cartoon", f"entry {entry}")
        residue_serials = [
            found[0]
            for atom in mol.GetAtoms()
            if _residue_key_of(atom) in residues
            and (found := serial_of.get(index_of[atom.GetIdx()])) is not None
        ]
        if residue_serials:
            viewer.add_style("stick", _selection(entry, residue_serials))
    else:
        viewer.add_style("stick", f"entry {entry}")
    for severity in _SEVERITY_ORDER:
        if colored[severity]:
            viewer.set_color(_selection(entry, colored[severity]), SEVERITY_COLORS[severity])
    for first_serial, second_serial in distances:
        viewer.measure_distance(
            _selection(entry, [first_serial]), _selection(entry, [second_serial])
        )
    for anchor, text in labels:
        viewer.label_residues(_selection(entry, [anchor]), text)
    if points:
        viewer.add_molecule(
            _points_molecule(points, f"{entry}_points"), name=f"{entry}_points", generate_3d=False
        )
        viewer.add_style({"sphere": {"radius": 0.3}}, f"entry {entry}_points")
    if referenced:
        viewer.zoom_to(_selection(entry, referenced))
    return viewer
```

- [ ] **Step 4: Add the extra and the mypy override**

In `pyproject.toml`, after `dev = ["pytest>=7.0", "vrzn>=0.1.0"]` add `view = ["cnotebook>=4.0"]`. Before the `[[tool.mypy.overrides]]` table that lists `generate_engh_huber` add:

```toml
# cnotebook ships type information but is installed only with the view extra.
[[tool.mypy.overrides]]
module = ["cnotebook", "cnotebook.*"]
ignore_missing_imports = true
```

In `python/pyproject.toml`, after the `dependencies = [...]` list add:

```toml
[project.optional-dependencies]
view = ["cnotebook>=4.0"]
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_view.py -v`
Expected: PASS (16 tests).

- [ ] **Step 6: Lint, type-check and commit**

```bash
ruff check python/oehealth/view.py tests/python/test_view.py
ruff format --check python/oehealth/view.py tests/python/test_view.py
mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python
git add python/oehealth/view.py tests/python/test_view.py pyproject.toml python/pyproject.toml
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add oehealth.view.show_3d for cnotebook's 3D viewer"
```

---

### Task 8: oehealth.view.depict_2d

**Risk tier:** standard — maps atoms of an extracted copy back to the result and draws through OEDepict.

**Depends on:** Task 7

**Files:**
- Modify: `python/oehealth/view.py`, `tests/python/test_view.py`

**Interfaces:**
- Consumes: `_findings`, `_residue_key_of`, `SEVERITY_COLORS`, `_SEVERITY_ORDER` from Task 7 (`python/oehealth/view.py`).
- Produces: `depict_2d(mol, result, *, residue=None, min_severity=oehealth.Severity_INFO, width=400, height=300) -> oedepict.OE2DMolDisplay`, raising `ValueError` for a protein without `residue=` and for an unknown residue.

**Mirror:** `/Users/johnss51/Development/python/cnotebook/cnotebook/core/helpers.py:166-209` (prepare, build the display, add highlights).

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_view.py`, change `from openeye import oechem` to `from openeye import oechem, oedepict`. Before `def distorted_imatinib():` add:

```python
def svg(display):
    image = oedepict.OEImage(display.GetWidth(), display.GetHeight())
    oedepict.OERenderMolecule(image, display)
    return oedepict.OEWriteImageToString("svg", image).decode().lower()
```

Before `def test_import_without_cnotebook_names_the_extra(monkeypatch):` add:

```python
class TestDepict2d:
    """depict_2d highlights findings on a small molecule or one residue."""

    def test_stretched_bonds_are_highlighted(self):
        mol = distorted_imatinib()
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        drawing = svg(view.depict_2d(mol, result))
        assert view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower() in drawing
        assert mol.GetDimension() == 3  # the caller's molecule keeps its coordinates
        plain = svg(view.depict_2d(mol, oehealth.AssessmentResult()))
        assert view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower() not in plain

    def test_residue_of_a_complex(self):
        mol = read("1IEP.pdb")
        # Move the first atom of STI A 201, C1, so that two of its bonds are outliers.
        atom = next(
            atom
            for atom in mol.GetAtoms()
            if oechem.OEAtomGetResidue(atom).GetName().strip() == "STI"
            and oechem.OEAtomGetResidue(atom).GetChainID() == "A"
        )
        x, y, z = mol.GetCoords(atom)
        mol.SetCoords(atom, oechem.OEFloatArray([x + 0.5, y, z]))
        result = oehealth.make_ligand_geometry_suite().Run(mol)
        error = view.SEVERITY_COLORS[oehealth.Severity_ERROR].lower()
        assert error in svg(view.depict_2d(mol, result, residue=("A", 201)))
        assert error not in svg(view.depict_2d(mol, result, residue=("B", 202, "")))

    def test_protein_needs_a_residue(self, crambin):
        with pytest.raises(ValueError, match="residue="):
            view.depict_2d(crambin, oehealth.AssessmentResult())
        with pytest.raises(ValueError, match="no residue"):
            view.depict_2d(crambin, oehealth.AssessmentResult(), residue=("A", 999))
```

Leave two blank lines between each inserted block and the definition after it.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_view.py -v -k Depict2d`
Expected: FAIL with `AttributeError: module 'oehealth.view' has no attribute 'depict_2d'`.

- [ ] **Step 3: Add depict_2d**

In `python/oehealth/view.py`: change the module docstring's first line to `"""Draw oehealth findings in cnotebook's 3D viewer and in 2D depictions.`; change `from openeye import oechem` to `from openeye import oechem, oedepict`; change `__all__` to `["SEVERITY_COLORS", "depict_2d", "show_3d"]`. Append at the end of the file:

```python
def _subset(
    mol: oechem.OEMolBase, residue: tuple[str, int] | tuple[str, int, str] | None
) -> tuple[oechem.OEGraphMol, dict[int, oechem.OEAtomBase]]:
    """Return a copy of mol, or of one residue, and a map from atom index in mol
    to the copied atom.
    """
    if residue is None:
        if oechem.OECount(mol, oechem.OEIsStandardAminoAcid()) > 0:
            raise ValueError(
                "mol contains amino-acid residues; pass residue=(chain_id, residue_number) "
                "to depict one residue"
            )
        key = None
    else:
        key = (residue[0], residue[1], residue[2] if len(residue) == 3 else "")
    depicted = oechem.OEGraphMol(mol)
    atom_of: dict[int, oechem.OEAtomBase] = {}
    # A copy keeps the atom order of mol, so positions pair the atoms up.
    for atom, copied in zip(list(mol.GetAtoms()), list(depicted.GetAtoms()), strict=True):
        if key is None or _residue_key_of(atom) == key:
            atom_of[atom.GetIdx()] = copied
        else:
            depicted.DeleteAtom(copied)
    if not atom_of:
        raise ValueError(f"no residue {residue!r} in mol")
    return depicted, atom_of


def _color(severity: int) -> oechem.OEColor:
    hex_color = SEVERITY_COLORS[severity].lstrip("#")
    red, green, blue = (int(hex_color[i : i + 2], 16) for i in (0, 2, 4))
    return oechem.OEColor(red, green, blue)


def depict_2d(
    mol: oechem.OEMolBase,
    result: oehealth.AssessmentResult,
    *,
    residue: tuple[str, int] | tuple[str, int, str] | None = None,
    min_severity: int = oehealth.Severity_INFO,
    width: float = 400,
    height: float = 300,
) -> oedepict.OE2DMolDisplay:
    """Depict a small molecule, or one residue of a complex, with its findings.

    Bond findings highlight their bond, group findings their atoms and the bonds
    between them, and atom findings their atom, each in its severity's colour
    (worst on top). A finding is drawn when all of its subject atoms are
    depicted. The molecule is not changed.

    :param mol: The molecule the result was computed on.
    :param result: An assessment or suite result.
    :param residue: ``(chain_id, residue_number)`` or
        ``(chain_id, residue_number, insert_code)`` of the residue to depict;
        required when mol contains amino-acid residues.
    :param min_severity: Draw only findings at or above this severity.
    :param width: Image width.
    :param height: Image height.
    :returns: The display, ready for ``oedepict.OERenderMolecule``.
    :raises ValueError: If mol contains amino-acid residues and no residue is
        given, or the residue is not in mol.
    """
    depicted, atom_of = _subset(mol, residue)
    oedepict.OEPrepareDepiction(depicted)
    opts = oedepict.OE2DMolDisplayOptions(width, height, oedepict.OEScale_AutoScale)
    display = oedepict.OE2DMolDisplay(depicted, opts)
    # The display refers to the molecule rather than copying it, and rendering a
    # display whose molecule was collected hangs, so the display keeps it alive.
    display._oehealth_molecule = depicted
    findings = _findings(result, min_severity)
    for severity in _SEVERITY_ORDER:
        for finding in findings:
            if finding.severity != severity:
                continue
            subjects = [ref for ref in finding.atoms if ref.role == oehealth.AtomRole_SUBJECT]
            if not subjects or any(ref.atom_idx not in atom_of for ref in subjects):
                continue
            atoms = [atom_of[ref.atom_idx] for ref in subjects]
            highlight = oechem.OEAtomBondSet()
            if finding.kind == oehealth.FindingKind_BOND and len(atoms) == 2:
                bond = depicted.GetBond(atoms[0], atoms[1])
                if bond is not None:
                    highlight.AddBond(bond)
                    highlight.AddAtoms(atoms)
            elif finding.kind == oehealth.FindingKind_GROUP:
                highlight.AddAtoms(atoms)
                for i, first in enumerate(atoms):
                    for second in atoms[i + 1 :]:
                        bond = depicted.GetBond(first, second)
                        if bond is not None:
                            highlight.AddBond(bond)
            elif finding.kind == oehealth.FindingKind_ATOM:
                highlight.AddAtom(atoms[0])
            else:
                continue
            oedepict.OEAddHighlighting(
                display, _color(severity), oedepict.OEHighlightStyle_BallAndStick, highlight
            )
    return display
```

Leave two blank lines between `show_3d`'s `return viewer` and `def _subset(`.

The depicted molecule is a copy, so the caller's molecule keeps its 3D coordinates; the display keeps that copy alive because rendering a display whose molecule was collected hangs.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_view.py -v`
Expected: PASS (19 tests).

- [ ] **Step 5: Lint, type-check and commit**

```bash
ruff format python/oehealth/view.py tests/python/test_view.py
ruff check python/oehealth/view.py tests/python/test_view.py
ruff format --check python/oehealth/view.py tests/python/test_view.py
mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python
git add python/oehealth/view.py tests/python/test_view.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add oehealth.view.depict_2d for OEDepict highlighting"
```

---

### Task 9: README

**Risk tier:** low — single-file documentation whose complete text is in this plan.

**Depends on:** Task 8

**Files:**
- Modify: `README.md:228` (insert before the paragraph that starts "The `OEGraphMol` object passes directly"), `README.md:240` and `README.md:257` (project structure)

**Interfaces:**
- Consumes: the names and behaviour from Tasks 1-8.
- Produces: documentation only.

- [ ] **Step 1: Add the section**

In `README.md`, insert before the paragraph that starts "The `OEGraphMol` object passes directly from Python to C++":

````markdown
### Locating findings

Every finding says what it refers to and why each atom is listed.
`finding.kind` is one of `FindingKind_ATOM`, `BOND`, `ANGLE`, `TORSION`,
`CONTACT`, `LINK`, `GROUP` and `RESIDUE`. Each atom reference has a `role`:
`AtomRole_SUBJECT` for an atom at fault, `AtomRole_CONTEXT` for an atom that
locates the problem without being at fault (N, C and CB of an inverted CA, the
CA of a deviating CB, the first atom of a residue with missing atoms), and
`AtomRole_PARTNER` for the nearest candidate partner of a buried unsatisfied
atom. Atom references also carry `alt_loc`; `missing_atoms` findings list the
absent names in `missing_atom_names`, and `cbeta_deviation` findings give the
ideal CB position as the point `ideal_cb` in `points`. The JSON report
(schema version 2) has the same fields.

`FindingIndex` collects the findings of a result tree and looks them up by
location:

```python
index = oehealth.FindingIndex(result)
for located in index.ForResidue("A", 45):
    print(located.assessment, located.finding.message)
worst_atoms = index.AtomSeverities()      # one entry per subject atom
worst_residues = index.ResidueSeverities()
```

`annotate_molecule` writes each atom's worst severity onto the molecule the
result came from: 0 for an atom that is the subject of no finding, else 1, 2 or
3 for INFO, WARNING or ERROR. The code goes to the B-factor and to the generic
data tags `oehealth_severity` (an integer) and `oehealth_codes` (the finding
codes, comma-separated). `AnnotationOptions` turns either off, or with
`by_residue` gives every atom its residue's worst severity. Every atom the
result names is checked against the molecule first, and a mismatch raises
`ValueError` without writing anything.

```python
oehealth.annotate_molecule(mol, result)
oechem.OEWriteMolecule(oechem.oemolostream("annotated.pdb"), mol)
```

In PyMOL, `spectrum b, blue_white_red, minimum=0, maximum=3` colours the
written file by severity. The generic data tags are visible to
`openeye.oechem` only when oehealth is linked against the shared OpenEye
libraries, as the wheels are; a build with static OpenEye libraries keeps its
own tag table, and only the B-factors are visible from Python.

The optional `oehealth.view` module draws findings in cnotebook's 3D viewer
and in OEDepict depictions. It needs cnotebook, which the `view` extra
installs:

```bash
pip install "oehealth[view]"
```

```python
from oehealth import view

view.show_3d(mol, result)                  # C3D viewer, coloured by severity
view.depict_2d(ligand, ligand_result)      # OE2DMolDisplay with highlights
view.depict_2d(complex_mol, result, residue=("A", 201))
```

`show_3d` colours subject atoms by severity (`view.SEVERITY_COLORS`), joins
contacts, chain breaks and buried atoms with their partners by a dashed
distance, labels residue findings, and shows named points as small spheres.
`depict_2d` depicts a small molecule, or one residue of a complex, and
highlights the bonds and atoms its findings name.
````

In the Project Structure block, change `result.h, context.h, assessment.h, suite.h, json.h` to `result.h, context.h, assessment.h, suite.h, json.h, index.h`, and after the `__init__.py` line add:

```
            view.py                 # Optional 3D and 2D drawing (oehealth[view])
```

- [ ] **Step 2: Check that the documented calls run**

From the repository root run:

```bash
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python - <<'PY'
import os
import tempfile

from openeye import oechem

import oehealth
from oehealth import view

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)
result = oehealth.make_protein_health_suite().Run(mol)
index = oehealth.FindingIndex(result)
print([located.finding.code for located in index.ForResidue("A", 45)])
oehealth.annotate_molecule(mol, result)
path = os.path.join(tempfile.mkdtemp(), "annotated.pdb")
oechem.OEWriteMolecule(oechem.oemolostream(path), mol)
print(type(view.show_3d(mol, result)).__name__)
ligand = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/STI_ideal.sdf"), ligand)
ligand_result = oehealth.make_ligand_geometry_suite().Run(ligand)
print(type(view.depict_2d(ligand, ligand_result)).__name__)
PY
```

Expected output, three lines: `['bond_angle_outlier', 'buried_highly_unsatisfied']`, `C3D`, `OE2DMolDisplay`. The annotated file goes to a fresh temporary directory, so nothing is left in the worktree.

- [ ] **Step 3: Commit**

```bash
git add README.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: describe finding locations, FindingIndex, annotate_molecule and oehealth.view"
```

---

### Task 10: Demo notebook section and visual check (not committed)

**Risk tier:** standard — the deliverable is an untracked notebook plus a visual check that closes the view assumptions; nothing in it is transcribed from this plan.

**Depends on:** Task 8

**Files:**
- Modify: `examples/oehealth_demo.py` (untracked; never staged or committed)

**Interfaces:**
- Consumes: `oehealth.view.show_3d`, `oehealth.view.depict_2d`, `oehealth.view.SEVERITY_COLORS` (Tasks 7 and 8); `oehealth.FindingIndex`, `ResidueSeverities()`, `oehealth.annotate_molecule`, `oehealth.AnnotationOptions` (Tasks 4 to 6). The notebook already defines `read_mol(path, altloc=False)`, `delete_atoms(mol, predicate)`, `crambin`, `health_result`, `DATA_DIR`, `SEVERITY`, `imatinib`, `distort_ring_atom(mol, outward, out_of_plane)`, `outward_slider` and `normal_slider`.
- Produces: nothing other tasks use.

This task commits nothing. The task reviewer judges it from the notebook diff (`git diff --no-index` against a copy taken before the edit) and from the command output and visual-check notes in the implementer's report.

- [ ] **Step 1: Copy the notebook before editing**

Run: `cp examples/oehealth_demo.py "$TMPDIR/oehealth_demo.before.py"`

- [ ] **Step 2: Add the section**

Insert a section `## 5. Findings in the structure` before the `## Cheat sheet` cell, as marimo cells (one `mo.md` cell per subsection heading, code cells returning the names later cells use, no `_`-prefixed names except one-off locals, no `if` guards around outputs). The cells:

```python
@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Findings in the structure

    Every finding records what it refers to (`finding.kind`: an atom, bond,
    angle, torsion, contact, link, group or residue) and why each atom is
    listed (`atom.role`: `SUBJECT` atoms are at fault, `CONTEXT` atoms locate
    the problem, a `PARTNER` is the other end of a missing interaction).
    `oehealth.view` draws them with cnotebook; install it with
    `pip install "oehealth[view]"`.
    """)
    return


@app.cell
def _(crambin, health_result):
    from oehealth import view

    crambin_view = view.show_3d(crambin, health_result, name="crambin")
    crambin_view
    return (view,)


@app.cell
def _(DATA_DIR, delete_atoms, oechem, oehealth, read_mol, view):
    # Section 2.7's cell does not export its structures, so build the dry copy here.
    dry_myoglobin = delete_atoms(
        read_mol(DATA_DIR / "1A6M.pdb"),
        lambda atom: oechem.OEGetResidueIndex(atom) == oechem.OEResidueIndex_HOH,
    )
    myoglobin_view = view.show_3d(
        dry_myoglobin, oehealth.make_protein_health_suite().Run(dry_myoglobin), name="myoglobin"
    )
    myoglobin_view
    return


@app.cell
def _(distort_ring_atom, imatinib, normal_slider, oehealth, outward_slider, view):
    distorted_imatinib = distort_ring_atom(imatinib, outward_slider.value, normal_slider.value)
    view.depict_2d(distorted_imatinib, oehealth.make_ligand_geometry_suite().Run(distorted_imatinib))
    return


@app.cell
def _(SEVERITY, health_result, mo, oehealth):
    mo.ui.table(
        [
            {
                "residue": f"{r.chain_id} {r.residue_name} {r.residue_number}{r.insert_code}",
                "worst severity": SEVERITY[r.severity],
            }
            for r in oehealth.FindingIndex(health_result).ResidueSeverities()
        ],
        selection=None,
        label="Worst severity per residue",
    )
    return


@app.cell
def _(crambin, health_result, mo, oechem, oehealth):
    import tempfile
    from pathlib import Path

    annotated = oechem.OEGraphMol(crambin)
    options = oehealth.AnnotationOptions()
    options.by_residue = True
    oehealth.annotate_molecule(annotated, health_result, options)
    annotated_path = Path(tempfile.mkdtemp()) / "crambin_health.pdb"
    oechem.OEWriteMolecule(oechem.oemolostream(str(annotated_path)), annotated)
    mo.md(
        f"Wrote `{annotated_path}` with each atom's severity (0 to 3) in the B-factor "
        "column. In PyMOL: `spectrum b, blue_white_red, minimum=0, maximum=3`."
    )
    return
```

Add one more code cell that draws 1A6M read with every alternate location: `view.show_3d(read_mol(DATA_DIR / "1A6M.pdb", altloc=True), <its protein health result>, name="myoglobin_altloc")`. Add the new calls to the cheat sheet cell: `oehealth.FindingIndex(result)`, `oehealth.annotate_molecule(copy, result, options)`, `view.show_3d(mol, result)`, `view.depict_2d(mol, result, residue=None)`.

- [ ] **Step 3: Check and run the notebook**

Run: `/Users/johnss51/Applications/micromamba/envs/main/bin/marimo check examples/oehealth_demo.py`
Expected: no output, exit 0.

Run: `PYTHONPATH=python MPLCONFIGDIR="$TMPDIR/mpl" /Users/johnss51/Applications/micromamba/envs/main/bin/python examples/oehealth_demo.py`
Expected: exit 0 (a `UserWarning` from the altloc cell about atom references not drawn is expected).

- [ ] **Step 4: Visual check**

Open the notebook with `/Users/johnss51/Applications/micromamba/envs/main/bin/marimo edit examples/oehealth_demo.py` (or export it with `marimo export html` and render it) and check, recording each answer in the report:

1. In the crambin view, the five buried atoms (SER 6 N, VAL 8 N, THR 39 N, TYR 44 O, ALA 45 N) are orange, and four dashed lines join them to CYS 4 O, SER 6 O, ASN 46 N and CYS 4 O (THR 39 N has none).
2. In the 1A6M alternate-location view, the coloured atoms are the conformer A or blank atoms the findings name, and no conformer B atom is coloured. This confirms the first and second Assumptions in the rendered viewer.
3. The imatinib depiction highlights the stretched C1-C2 and C1-C6 bonds when the in-plane slider is at 0.25 or more, and the pyridine ring group when the out-of-plane slider is at 0.2 or more.

If the environment cannot open a browser, say so in the report and give the exported HTML path for the user to check.

- [ ] **Step 5: Confirm nothing is staged**

Run: `git status --short`
Expected: `?? examples/` and nothing else from this task.
