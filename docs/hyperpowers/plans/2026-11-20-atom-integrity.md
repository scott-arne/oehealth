# Atom Integrity and Undefined Measurements Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-19-protein-health-design.md`

**Goal:** Implement the spec's decision 11: a new `atom_integrity` assessment (coincident atoms, duplicated atom names within a residue, non-finite coordinates) in the `protein_health` suite, and skip undefined measurements in `bond_lengths`, `bond_angles` and `ramachandran`, with the NOT_APPLICABLE wording, documentation and test gaps that go with it.

**Architecture:** Decisions 1 to 10 are implemented on this branch; this plan adds only decision 11 and its amendments. A new private helper, `geometry::angle_defined`, sits beside `torsion_defined` in `src/geometry/measure.{h,cpp}` and lets the shared `assess_geometry_terms` skip an angle at a coincident atom; a finiteness test skips every non-finite term. `ramachandran` checks phi and psi with `torsion_defined` before trusting OEBio. `AtomIntegrityAssessment` examines every atom: a name test per residue entry, then `OEGetNearestNbrs` at the cutoff with a strict double-precision distance test and a union-find that joins close pairs into groups. The suite gains it as its third child, and the SWIG module and Python package export it.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem, OEBio), GoogleTest 1.15.2, SWIG 4 through cmake-openeye, Python 3.11+ with pytest, ruff and mypy, clang-format and clang-tidy.

## Global Constraints

- `atom_integrity` examines every atom of the molecule: any element (hydrogens, metals and atomic number 0 included) in any residue, standard or not.
- An atom's alternate location code is `OEAtomGetResidue(atom).GetAlternateLocation()`; a space is blank (OEChem's default), and so is NUL. Two atoms conflict unless both codes are non-blank and they differ.
- Every `atom_integrity` finding has severity ERROR. Codes: `nonfinite_coordinates`, `duplicate_atom_name`, `coincident_atoms`. Findings are ordered by code in that order, then by the index of the group's first atom.
- `AtomIntegrityOptions { double coincident_distance = 0.5; }`, in Å. The constructor throws `std::invalid_argument` for a NaN, infinite, zero or negative value. A pair of atoms exactly `coincident_distance` apart is not close.
- Messages, exactly: `<atom path> has non-finite coordinates`; `<residue label> has <n> atoms named <name> (largest separation <d> A)`, or `... (separation undefined)` when no conflicting pair of the group has finite coordinates; `<atom path> within <coincident_distance> A (closest <d> A)`, both numbers with 3 decimals.
- `atom_integrity` metrics, in order: `n_atoms_checked`, `n_nonfinite_atoms`, `n_duplicate_names`, `n_coincident_groups`. An empty molecule is NOT_APPLICABLE with message "no atoms to check" and every count 0.
- A measurement that cannot be computed is skipped like a residue missing an atom: no finding, not counted. A distance is defined whenever its coordinates are finite, so a bond length of zero stays a `bond_lengths` outlier.
- NOT_APPLICABLE messages: `bond_lengths`/`bond_angles` "no standard amino-acid terms could be measured" when every term is skipped; `chain_breaks` "no consecutive standard amino-acid residues with a finite C-N distance"; `peptide_omega` "no linked standard amino-acid residues with a defined omega torsion"; `ca_chirality` "no standard amino-acid residues with a finite CA chiral volume"; `cbeta_deviation` "no standard amino-acid residues with a finite CB deviation". Each check keeps its existing missing-atom message when no candidate had the atoms.
- `protein_health` children, in order: `protein_geometry`, `missing_atoms`, `atom_integrity`, `chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`. Description: "Protein structure health: protein_geometry plus completeness, atom integrity, and backbone checks."
- `AtomIntegrityAssessment::GetName()` is `atom_integrity`; `GetDescription()` is "Reports coincident atoms, duplicated atom names within a residue, and non-finite coordinates."
- Invalid options throw `std::invalid_argument`; the SWIG `%exception` block turns it into `ValueError`. Options are returned by value in Python.
- The JSON format does not change. Version strings are managed by vrzn and are not edited.
- Naming: classes and methods PascalCase, free functions and variables lower_snake_case, constants CAPITAL_SNAKE_CASE. Doxygen `///` comments with `\brief`. Comments explain why, not what.
- New and changed C++ passes `clang-format --dry-run --Werror` and clang-tidy with the committed `.clang-tidy`. Python passes `ruff check`, `ruff format --check` on the files it changes, and mypy.
- Commit only the files a task names, staged by explicit path. The working tree holds the owner's untracked `examples/` directory: never stage, revert, stash or reformat it, so `git add -A`, `git add .`, `git commit -a` and `git stash` are not used. `CMakeUserPresets.json` is local and ignored; never commit it.
- Commit messages are one imperative sentence in the repository's style, with no trailers.
- **Merge-expected files:** none. Tasks that can run side by side touch disjoint files.

## Grounding

- `include/oehealth/assessments/cbeta_deviation.h:8-38`: an options struct with a `///<` comment and a class with an `explicit` constructor taking `const Options& = Options()`, a `\throws std::invalid_argument` comment, `GetOptions()` and a private `options_`. `AtomIntegrityOptions` and `AtomIntegrityAssessment` follow it.
- `src/assessments/cbeta_deviation.cpp:13-18`: error handling: a finite-and-positive option check that throws `std::invalid_argument` naming the check and the option.
- `src/assessments/clashes.cpp:16-19,120-155`: `SEARCH_MARGIN`, the `OEGetNearestNbrs` loop, the double-precision distance through `geometry::distance`, and findings sorted by atom index. The coincident-atom search mirrors it.
- `src/assessments/chain_breaks.cpp:43-52` and `src/assessments/peptide_omega.cpp:52-60`: an undefined measurement skipped like a missing atom, with a comment saying why.
- `src/assessments/chain_breaks.cpp:66-79`: the metrics and NOT_APPLICABLE block whose message Task 3 makes conditional.
- `src/assessments/geometry_outliers.cpp:12-70`: `assess_geometry_terms`, shared by `bond_lengths` and `bond_angles`.
- `src/assessments/ramachandran.cpp:26-40`: the residue loop Task 2 changes.
- `src/geometry/measure.h:28-30,40-59` and `src/geometry/measure.cpp:37-44,64-79`: `angle_degrees`, `torsion_defined` (finite check, then a geometric test against a 1e-6 limit) and `place_atom`. `angle_defined` mirrors `torsion_defined`.
- `src/common.h:19-53`: `trimmed_atom_name`, `make_atom_ref`, `residue_label`, `atom_path`, `format_fixed`, `status_from_findings`.
- `include/oehealth/context.h:12-24` and `src/context.cpp:34-81`: `ResidueInfo::atoms` in molecule order, grouped by OEChem residue identity (not contiguity), so a copied atom record appended anywhere joins its residue's entry.
- `src/suite.cpp:80-97` and `include/oehealth/suite.h:43-56`: `make_protein_health_suite` and its comment.
- `include/oehealth/oehealth.h:9-19`, `CMakeLists.txt:61-79` and `tests/cpp/CMakeLists.txt:11-30`: the registration lists, all in alphabetical order.
- `tests/cpp/test_helpers.h:61-70,134-151`: `coords`, `set_coords`, `metric`, `mentions_atom`, inline in `OEHEALTH::test`.
- `tests/cpp/test_cbeta_deviation.cpp:73-88`: the defaults-and-name and invalid-options test shape. `tests/cpp/test_cbeta_deviation.cpp:168-180`: a threshold boundary on an `OEMol(OEMCMolType::DoubleCartesian)`.
- `tests/cpp/test_ramachandran.cpp:17-41,94-125`: PDB text edited line by line and read back, with and without the ALTLOC flavor.
- `tests/cpp/test_chain_breaks.cpp:124-137`: a NaN coordinate test. `tests/cpp/test_chain_breaks.cpp:160-167`: the empty-molecule test Task 3 tightens.
- `tests/cpp/test_protein_suite.cpp:58-84,87-160`: `crambin_text_without`, `child_named` and the suite tests.
- `tests/cpp/test_missing_atoms.cpp:71-83`: the hydrogen test Task 5 complements.
- `swig/oehealth.i:398-402,435-437,460-464`: the `%shared_ptr` lines, `OEHEALTH_RETURN_COPY` and the `%include` lines.
- `python/oehealth/__init__.py:559-637`: the extension import list and `__all__`, both alphabetical.
- `tests/python/test_protein_health.py:9-17,77-108`: the assessment table, the options test shape and the suite tests.
- `README.md:134-151`: the paragraphs Task 6 extends.
- Scaling measurement: none committed. The first round timed crambin copies of about 2,000 and 20,000 residues with a scratch script; Task 6 repeats that for the six new health checks and the three first-round checks this plan changes.

## How to run things

Run every command from the repository root (the worktree root when working in one).

- Configure once per build directory: `cmake --preset debug`, which builds into `build/debug`. The preset is defined in the ignored `CMakeUserPresets.json`, which holds this machine's OpenEye and Python paths; in a fresh worktree, copy that file from the main checkout first. A new build directory downloads cmake-openeye, GoogleTest and nlohmann/json from GitHub.
- Build: `cmake --build build/debug -j8`. `OEHEALTH_BUILD_PYTHON` is on by default, so this also builds the SWIG module into `python/oehealth/` (ignored by git). If the first build after adding a test file stops with "Error running test executable" from `GoogleTestAddTests.cmake`, run the build again.
- One C++ test group: `./build/debug/tests/cpp/oehealth_tests --gtest_filter='AtomIntegrityAssessment.*'`. All C++ tests: `ctest --test-dir build/debug --output-on-failure -j8`. There are 153 before Task 1 and 182 after Task 5, which waits for Tasks 1 to 4.
- Python commands run the interpreter the build was configured with (it has the OpenEye toolkits and pytest; there is no `python` on `PATH`). Each Bash call starts a fresh shell, so every command reads it from the CMake cache in place: `"$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`.
- Python tests: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python -q`. Before Task 6 this reports 77 passed and 1 skipped; after it, 80 passed and 1 skipped.
- clang-format: `clang-format --dry-run --Werror <files>`; `clang-format -i <files>` fixes them.
- clang-tidy: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" <.cpp files>`. Pass the file names directly. A clean run prints nothing, or only "N warnings generated" lines.
- Python lint: `ruff check tests/python python/oehealth/__init__.py`, `ruff format --check tests/python`, and `mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" tests/python/test_protein_health.py`. (`python/oehealth/__init__.py` was not `ruff format`-clean before this plan; leave its formatting alone apart from the added lines.)

## Design notes beyond the spec

These are plan-level choices. None of them changes a spec decision.

1. The four measurement checks count candidates that had the atoms (`n_with_atoms`) only to choose between their two NOT_APPLICABLE messages. It is not a metric.
2. `atom_integrity` queries `OEGetNearestNbrs` at `coincident_distance + 0.01` (`SEARCH_MARGIN`, as `clashes` does) so a pair at the cutoff is a candidate whether or not the toolkit's cutoff is inclusive; the strict double-precision test `d < coincident_distance` decides. It also skips a neighbour pair with a non-finite atom, although OpenEye 2026.1 never returns one, so a later toolkit cannot change the result.
3. Close pairs are joined with a small union-find, `DisjointSets`, over atom indices. `Join` links the larger root under the smaller, so each root is its group's smallest atom index and a `std::map` keyed by root yields groups in first-atom order without a sort.
4. A duplicate group's `observed` is the largest distance over its conflicting pairs with finite coordinates. The pairs are few (atoms of one name in one residue), so the double loop is cheap.
5. `ramachandran`'s helper returns "defined" when N, CA or C is missing, leaving that residue to OEBio as before (OEBio then returns Unknown).
6. `peptide_successor` treats a NaN C-N distance as linked, because `NaN >= PEPTIDE_BOND_CUTOFF` is false. This plan does not change that: every caller that follows a link then tests its torsion with `torsion_defined`, which rejects non-finite points, so the result is the spec's (the measurement is skipped).

---

### Task 1: Skip undefined bond lengths and angles

**Risk tier:** standard (a new shared geometry helper and a change to how two first-round checks count terms)

**Depends on:** none

**Files:**
- Modify: `src/geometry/measure.h:28-30` (add `angle_defined` after `angle_degrees`), `src/geometry/measure.h:52-56` (the `place_atom` comment)
- Modify: `src/geometry/measure.cpp:37-44` (add `angle_defined` after `angle_degrees`)
- Modify: `src/assessments/geometry_outliers.cpp:24-70`
- Modify: `tests/cpp/test_helpers.h:67-70` (add two helpers after `set_coords`)
- Test: `tests/cpp/test_measure.cpp`, `tests/cpp/test_assessments_geometry.cpp`

**Interfaces:**
- Consumes: `geometry::coordinates`, `geometry::distance`, `geometry::angle_degrees` (`src/geometry/measure.h`); `GeometryTerm` and `GeometryOutlierSettings` (`src/assessments/geometry_outliers.h`).
- Produces: `bool OEHEALTH::geometry::angle_defined(const std::array<double, 3>& a, const std::array<double, 3>& b, const std::array<double, 3>& c);` in `src/geometry/measure.h`. Test helpers in `OEHEALTH::test`: `void set_x_nan(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom);` and `void set_all_x_nan(OEChem::OEMolBase& mol);`, used by Tasks 3, 4 and 5.

**Mirror:** `src/geometry/measure.cpp:64-79` (`torsion_defined`), `tests/cpp/test_measure.cpp:84-97`.

- [ ] **Step 1: Add the test helpers**

In `tests/cpp/test_helpers.h`, insert after `set_coords` (which ends at line 70):

```cpp
/// Set an atom's x coordinate to NaN, keeping y and z.
inline void set_x_nan(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom) {
    std::array<double, 3> xyz = coords(mol, atom);
    xyz[0] = std::nan("");
    set_coords(mol, atom, xyz);
}

/// Set every atom's x coordinate to NaN, so that no measurement is defined.
inline void set_all_x_nan(OEChem::OEMolBase& mol) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        set_x_nan(mol, atom);
    }
}
```

`test_helpers.h` already includes `<array>` and `<cmath>`.

- [ ] **Step 2: Write the failing tests**

In `tests/cpp/test_measure.cpp`, add `#include <limits>` after `#include <cmath>`, and append before the closing `} // namespace OEHEALTH::test`:

```cpp
TEST(Measure, AngleDefinedRejectsCoincidentAndNonFinitePoints) {
    const std::array<double, 3> a{1.0, 0.0, 0.0};
    const std::array<double, 3> b{0.0, 0.0, 0.0};
    const std::array<double, 3> c{0.0, 1.0, 0.0};
    EXPECT_TRUE(geometry::angle_defined(a, b, c));
    // Collinear arms give a defined angle of 180 degrees.
    EXPECT_TRUE(geometry::angle_defined(a, b, {-1.0, 0.0, 0.0}));
    // An arm of zero length, at either end.
    EXPECT_FALSE(geometry::angle_defined(b, b, c));
    EXPECT_FALSE(geometry::angle_defined(a, b, b));
    EXPECT_FALSE(geometry::angle_defined(a, b, {std::nan(""), 1.0, 0.0}));
    EXPECT_FALSE(
        geometry::angle_defined(a, {0.0, std::numeric_limits<double>::infinity(), 0.0}, c));
}
```

In `tests/cpp/test_assessments_geometry.cpp`, append before the closing `} // namespace OEHEALTH::test` (the file already includes `<cmath>`):

```cpp
TEST(GeometryAssessments, CoincidentAtomsKeepTheirBondButLoseTheirAngles) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* beta = find_atom(mol, 10, "CB");
    ASSERT_NE(alpha, nullptr);
    ASSERT_NE(beta, nullptr);
    set_coords(mol, beta, coords(mol, alpha));

    // A bond length of zero is a real measurement and stays an outlier.
    const AssessmentResult lengths = BondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(lengths, "n_assessed"), 337.0);
    bool zero_bond_reported = false;
    for (const Finding& finding : lengths.findings) {
        if (mentions_atom(finding, alpha) && mentions_atom(finding, beta)) {
            zero_bond_reported = true;
            EXPECT_EQ(finding.severity, Severity::ERROR);
            EXPECT_DOUBLE_EQ(finding.observed, 0.0);
        }
    }
    EXPECT_TRUE(zero_bond_reported);

    // N-CA-CB, CB-CA-C, and CA-CB-CG each have an arm of zero length.
    const AssessmentResult angles = BondAngleAssessment().Run(mol);
    EXPECT_EQ(metric(angles, "n_assessed"), 455.0);
    for (const Finding& finding : angles.findings) {
        EXPECT_FALSE(mentions_atom(finding, alpha) && mentions_atom(finding, beta))
            << finding.message;
    }
    EXPECT_TRUE(std::isfinite(metric(angles, "rmsz")));
}

TEST(GeometryAssessments, NonFiniteCoordinatesAreSkipped) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* beta = find_atom(mol, 21, "CB");
    ASSERT_NE(beta, nullptr);
    set_x_nan(mol, beta);

    // CA-CB, CB-OG1, and CB-CG2 of THR 21.
    const AssessmentResult lengths = BondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(lengths, "n_assessed"), 334.0);
    // N-CA-CB, CB-CA-C, CA-CB-OG1, CA-CB-CG2, and OG1-CB-CG2.
    const AssessmentResult angles = BondAngleAssessment().Run(mol);
    EXPECT_EQ(metric(angles, "n_assessed"), 453.0);
    for (const AssessmentResult* result : {&lengths, &angles}) {
        EXPECT_TRUE(std::isfinite(metric(*result, "rmsz"))) << result->assessment;
        EXPECT_TRUE(std::isfinite(metric(*result, "max_abs_z"))) << result->assessment;
        for (const Finding& finding : result->findings) {
            EXPECT_FALSE(mentions_atom(finding, beta)) << finding.message;
        }
    }
}

TEST(GeometryAssessments, NoMeasurableTermIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    for (const AssessmentResult& result :
         {BondLengthAssessment().Run(mol), BondAngleAssessment().Run(mol)}) {
        EXPECT_EQ(result.status, Status::NOT_APPLICABLE) << result.assessment;
        EXPECT_EQ(result.message, "no standard amino-acid terms could be measured");
        EXPECT_EQ(metric(result, "n_assessed"), 0.0);
        EXPECT_EQ(metric(result, "n_outliers"), 0.0);
        EXPECT_TRUE(result.findings.empty());
    }
}
```

- [ ] **Step 3: Run the build to verify it fails**

Run: `cmake --build build/debug -j8`
Expected: FAIL compiling `test_measure.cpp`: no member named `angle_defined` in namespace `OEHEALTH::geometry`.

- [ ] **Step 4: Add `angle_defined` and the `place_atom` precondition**

In `src/geometry/measure.h`, insert after the `angle_degrees` declaration (line 30):

```cpp
/// \brief Whether the angle a-b-c, with b as the vertex, is defined.
///
/// False when any coordinate is not finite, or when a or c lies within
/// 1e-6 A of b: an arm of zero length has no direction, and atan2(0, 0)
/// would return an arbitrary 0 or 180 degrees depending on signed zeros.
bool angle_defined(const std::array<double, 3>& a, const std::array<double, 3>& b,
                   const std::array<double, 3>& c);
```

In the same file, the `place_atom` comment ends with the line `/// construction is the one cctbx's cbetadev.py uses to build an ideal C-beta.`; add two lines after it:

```cpp
/// It needs b and c apart and a, b, c not collinear; otherwise there is no
/// direction to build in and the result is NaN, which callers skip.
```

In `src/geometry/measure.cpp`, insert after the `angle_degrees` definition (line 44):

```cpp
bool angle_defined(const Vec3& a, const Vec3& b, const Vec3& c) {
    for (const Vec3* point : {&a, &b, &c}) {
        for (const double value : *point) {
            if (!std::isfinite(value)) {
                return false;
            }
        }
    }
    // The shortest real bond is about 0.8 A, so 1e-6 only rejects coincident points.
    constexpr double MIN_ARM_LENGTH = 1e-6;
    return norm(subtract(a, b)) >= MIN_ARM_LENGTH && norm(subtract(c, b)) >= MIN_ARM_LENGTH;
}
```

- [ ] **Step 5: Skip undefined terms in `assess_geometry_terms`**

In `src/assessments/geometry_outliers.cpp`, replace

```cpp
    double sum_z2 = 0.0;
    double max_abs_z = 0.0;
    for (const geometry::GeometryTerm& term : terms) {
        const auto& atoms = term.atoms;
        const double observed = atoms.size() == 2
                                    ? geometry::distance(mol, atoms[0], atoms[1])
                                    : geometry::angle_degrees(mol, atoms[0], atoms[1], atoms[2]);
```

with

```cpp
    std::size_t n_assessed = 0;
    double sum_z2 = 0.0;
    double max_abs_z = 0.0;
    for (const geometry::GeometryTerm& term : terms) {
        const auto& atoms = term.atoms;
        double observed = 0.0;
        if (atoms.size() == 2) {
            observed = geometry::distance(mol, atoms[0], atoms[1]);
        } else {
            // An angle with a zero-length arm (coincident atoms) has no value;
            // atan2(0, 0) would report an arbitrary 0 or 180 degrees.
            if (!geometry::angle_defined(geometry::coordinates(mol, atoms[0]),
                                         geometry::coordinates(mol, atoms[1]),
                                         geometry::coordinates(mol, atoms[2]))) {
                continue;
            }
            observed = geometry::angle_degrees(mol, atoms[0], atoms[1], atoms[2]);
        }
        // A non-finite value (from non-finite coordinates) is not a measurement:
        // skip it like a missing atom rather than count it and make rmsz NaN.
        // A bond length of zero is a real measurement and stays an outlier.
        if (!std::isfinite(observed)) {
            continue;
        }
        ++n_assessed;
```

and replace

```cpp
    const auto n_assessed = static_cast<double>(terms.size());
    result.metrics = {
        {"n_assessed", n_assessed},
        {"n_outliers", static_cast<double>(result.findings.size())},
        {"rmsz", std::sqrt(sum_z2 / n_assessed)},
```

with

```cpp
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid terms could be measured";
        result.metrics = {{"n_assessed", 0.0}, {"n_outliers", 0.0}};
        return result;
    }
    const auto total = static_cast<double>(n_assessed);
    result.metrics = {
        {"n_assessed", total},
        {"n_outliers", static_cast<double>(result.findings.size())},
        {"rmsz", std::sqrt(sum_z2 / total)},
```

The `max_abs_z` line and the rest of the function stay as they are.

- [ ] **Step 6: Run the tests to verify they pass**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='Measure.*:GeometryAssessments.*:BondLengthAssessment.*:BondAngleAssessment.*'`
Expected: PASS, every test in the four groups.

Run: `ctest --test-dir build/debug --output-on-failure -j8`
Expected: every test passes (157 tests when Task 1 is merged first; Task 2 can merge before it and adds one).

- [ ] **Step 7: Format and lint**

Run: `clang-format --dry-run --Werror src/geometry/measure.h src/geometry/measure.cpp src/assessments/geometry_outliers.cpp tests/cpp/test_helpers.h tests/cpp/test_measure.cpp tests/cpp/test_assessments_geometry.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/geometry/measure.cpp src/assessments/geometry_outliers.cpp`
Expected: no output from either.

- [ ] **Step 8: Commit**

```bash
git add src/geometry/measure.h src/geometry/measure.cpp src/assessments/geometry_outliers.cpp tests/cpp/test_helpers.h tests/cpp/test_measure.cpp tests/cpp/test_assessments_geometry.cpp
git commit -m "Skip undefined bond lengths and angles in the geometry checks"
```

---

### Task 2: Leave residues with an undefined phi or psi out of `ramachandran`

**Risk tier:** standard (changes which residues an existing check classifies and counts)

**Depends on:** Task 1

Task 2 uses only functions that already exist in `src/geometry/measure.h`; it waits for Task 1 because Task 1 edits that header.

**Files:**
- Modify: `src/assessments/ramachandran.cpp:1-16` (include and helper), `src/assessments/ramachandran.cpp:33-40` (the loop)
- Modify: `include/oehealth/assessments/ramachandran.h:8-13`
- Test: `tests/cpp/test_ramachandran.cpp`

**Interfaces:**
- Consumes: `geometry::coordinates`, `geometry::torsion_defined`, `geometry::peptide_predecessor`, `geometry::peptide_successor` (`src/geometry/measure.h`, all existing); test helpers `read_crambin`, `find_atom`, `coords`, `set_coords`, `metric`, `mentions_atom` (existing).
- Produces: nothing new for other tasks.

**Mirror:** `src/assessments/peptide_omega.cpp:52-60` (an undefined torsion skipped like a missing atom).

- [ ] **Step 1: Write the failing test**

Append to `tests/cpp/test_ramachandran.cpp`, before the closing `} // namespace OEHEALTH::test`:

```cpp
TEST(RamachandranAssessment, UndefinedTorsionIsNotClassified) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = RamachandranAssessment().Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // N on top of CA leaves the phi of ARG 10 undefined.
    OEChem::OEAtomBase* nitrogen = find_atom(mol, 10, "N");
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    ASSERT_NE(nitrogen, nullptr);
    ASSERT_NE(alpha, nullptr);
    set_coords(mol, nitrogen, coords(mol, alpha));
    // OEBio still classifies the residue, reading the undefined phi as 0 degrees.
    ASSERT_NE(OEBio::OERamachandranAnalysis(alpha).GetRamaCategory(),
              OEBio::OERamaCategory::Unknown);

    const AssessmentResult result = RamachandranAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), metric(baseline, "n_assessed") - 1.0);
    for (const Finding& finding : result.findings) {
        EXPECT_FALSE(mentions_atom(finding, alpha)) << finding.message;
    }
}
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='RamachandranAssessment.UndefinedTorsionIsNotClassified'`
Expected: FAIL: `n_assessed` is 44, expected 43.

- [ ] **Step 3: Check phi and psi before trusting OEBio**

In `src/assessments/ramachandran.cpp`, add `#include "geometry/measure.h"` after `#include "common.h"`, and insert into the anonymous namespace, after `RADIANS_TO_DEGREES`:

```cpp
// Whether residue i's phi and psi are defined, checking each torsion whose atoms
// are found. OEBio reads an undefined torsion (coincident or collinear atoms) as
// 0 degrees, which would place the residue at an arbitrary point of the plot.
// A torsion whose atoms are not found is left to OEBio, which then returns
// Unknown, as before.
bool backbone_torsions_defined(const StructureContext& ctx, std::size_t i) {
    const auto& residues = ctx.GetResidues();
    const ResidueInfo& residue = residues[i];
    const OEChem::OEAtomBase* nitrogen = residue.FindAtom("N");
    const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
    const OEChem::OEAtomBase* carbon = residue.FindAtom("C");
    if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr) {
        return true;
    }
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const auto n_xyz = geometry::coordinates(mol, nitrogen);
    const auto ca_xyz = geometry::coordinates(mol, alpha);
    const auto c_xyz = geometry::coordinates(mol, carbon);
    // peptide_predecessor and peptide_successor guarantee C(h) and N(j) exist.
    if (const auto h = geometry::peptide_predecessor(ctx, i)) {
        const auto prev_c = geometry::coordinates(mol, residues[*h].FindAtom("C"));
        if (!geometry::torsion_defined(prev_c, n_xyz, ca_xyz, c_xyz)) {
            return false;
        }
    }
    if (const auto j = geometry::peptide_successor(ctx, i)) {
        const auto next_n = geometry::coordinates(mol, residues[*j].FindAtom("N"));
        if (!geometry::torsion_defined(n_xyz, ca_xyz, c_xyz, next_n)) {
            return false;
        }
    }
    return true;
}
```

In `RamachandranAssessment::Assess`, replace

```cpp
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        if (alpha == nullptr) {
            continue;
        }
```

with

```cpp
    const auto& residues = ctx.GetResidues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const ResidueInfo& residue = residues[i];
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        if (alpha == nullptr || !backbone_torsions_defined(ctx, i)) {
            continue;
        }
```

In `include/oehealth/assessments/ramachandran.h`, replace

```cpp
/// Residues without a CA atom, and residues OEBio cannot classify (termini
/// and chain breaks), are not assessed. Each Outlier is a WARNING finding,
```

with

```cpp
/// Residues without a CA atom, residues whose phi or psi is undefined
/// (coincident or collinear backbone atoms, or non-finite coordinates, which
/// OEBio would read as 0 degrees), and residues OEBio cannot classify (termini
/// and chain breaks) are not assessed. Each Outlier is a WARNING finding,
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='RamachandranAssessment.*'`
Expected: PASS, 6 tests.

- [ ] **Step 5: Format and lint**

Run: `clang-format --dry-run --Werror src/assessments/ramachandran.cpp include/oehealth/assessments/ramachandran.h tests/cpp/test_ramachandran.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/ramachandran.cpp`
Expected: no output from either.

- [ ] **Step 6: Commit**

```bash
git add src/assessments/ramachandran.cpp include/oehealth/assessments/ramachandran.h tests/cpp/test_ramachandran.cpp
git commit -m "Leave residues with an undefined phi or psi out of the Ramachandran check"
```

---

### Task 3: Say when a measurement check had the atoms but nothing measurable

**Risk tier:** standard (one pattern applied across four checks and their tests)

**Depends on:** Task 1

**Files:**
- Modify: `src/assessments/chain_breaks.cpp:28-79`, `src/assessments/peptide_omega.cpp:33-107`, `src/assessments/ca_chirality.cpp:22-67`, `src/assessments/cbeta_deviation.cpp:33-90`
- Test: `tests/cpp/test_chain_breaks.cpp`, `tests/cpp/test_peptide_omega.cpp`, `tests/cpp/test_ca_chirality.cpp`, `tests/cpp/test_cbeta_deviation.cpp`

**Interfaces:**
- Consumes: `set_all_x_nan` (Task 1); `read_crambin`, `metric` (existing).
- Produces: nothing new for other tasks.

**Mirror:** `src/assessments/chain_breaks.cpp:66-79`.

- [ ] **Step 1: Write the failing tests**

In each of the four test files, the `EmptyMoleculeIsNotApplicable` test has the line `    EXPECT_FALSE(result.message.empty());`. Replace it with the exact missing-atom message:

- `tests/cpp/test_chain_breaks.cpp`:

```cpp
    EXPECT_EQ(result.message,
              "no consecutive standard amino-acid residues with C and N atoms to check");
```

- `tests/cpp/test_peptide_omega.cpp`:

```cpp
    EXPECT_EQ(result.message, "no linked standard amino-acid residues with CA atoms to measure");
```

- `tests/cpp/test_ca_chirality.cpp` and `tests/cpp/test_cbeta_deviation.cpp`:

```cpp
    EXPECT_EQ(result.message, "no standard amino-acid residues with N, CA, C, and CB atoms");
```

Then append one test to each file, before its closing `} // namespace OEHEALTH::test`.

`tests/cpp/test_chain_breaks.cpp`:

```cpp
TEST(ChainBreakAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message,
              "no consecutive standard amino-acid residues with a finite C-N distance");
    EXPECT_EQ(metric(result, "n_links_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}
```

`tests/cpp/test_peptide_omega.cpp`:

```cpp
TEST(PeptideOmegaAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message,
              "no linked standard amino-acid residues with a defined omega torsion");
    EXPECT_EQ(metric(result, "n_peptides"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}
```

`tests/cpp/test_ca_chirality.cpp`:

```cpp
TEST(CaChiralityAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with a finite CA chiral volume");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}
```

`tests/cpp/test_cbeta_deviation.cpp`:

```cpp
TEST(CbetaDeviationAssessment, NoMeasurableCandidateIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_all_x_nan(mol);
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues with a finite CB deviation");
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_outliers"), 0.0);
}
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='*NoMeasurableCandidateIsNotApplicable:*EmptyMoleculeIsNotApplicable'`
Expected: the four `NoMeasurableCandidateIsNotApplicable` tests FAIL (each check still gives its missing-atom message); every `EmptyMoleculeIsNotApplicable` test passes.

- [ ] **Step 3: Count candidates that had the atoms and choose the message**

The same three edits go into each check: declare `std::size_t n_with_atoms = 0;` before the loop, increment it right after the missing-atom `continue`, and choose the message from it.

`src/assessments/chain_breaks.cpp`: replace `    std::size_t n_checked = 0;` (before the loop) with

```cpp
    std::size_t n_with_atoms = 0;
    std::size_t n_checked = 0;
```

replace

```cpp
        if (carbon == nullptr || nitrogen == nullptr) {
            continue;
        }
        const double gap
```

with

```cpp
        if (carbon == nullptr || nitrogen == nullptr) {
            continue;
        }
        ++n_with_atoms;
        const double gap
```

and replace `        result.message = "no consecutive standard amino-acid residues with C and N atoms to check";` with

```cpp
        // Say which was missing, the atoms or a measurable distance between them.
        result.message =
            n_with_atoms == 0
                ? "no consecutive standard amino-acid residues with C and N atoms to check"
                : "no consecutive standard amino-acid residues with a finite C-N distance";
```

`src/assessments/peptide_omega.cpp`: replace `    std::size_t n_peptides = 0;` with

```cpp
    std::size_t n_with_atoms = 0;
    std::size_t n_peptides = 0;
```

replace

```cpp
        if (alpha_i == nullptr || alpha_j == nullptr) {
            continue;
        }
```

with

```cpp
        if (alpha_i == nullptr || alpha_j == nullptr) {
            continue;
        }
        ++n_with_atoms;
```

and replace `        result.message = "no linked standard amino-acid residues with CA atoms to measure";` with

```cpp
        // Say which was missing, the atoms or a defined torsion through them.
        result.message =
            n_with_atoms == 0
                ? "no linked standard amino-acid residues with CA atoms to measure"
                : "no linked standard amino-acid residues with a defined omega torsion";
```

`src/assessments/ca_chirality.cpp` and `src/assessments/cbeta_deviation.cpp`: in each, replace `    std::size_t n_assessed = 0;` with

```cpp
    std::size_t n_with_atoms = 0;
    std::size_t n_assessed = 0;
```

replace

```cpp
        if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr || beta == nullptr) {
            continue;
        }
```

with

```cpp
        if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr || beta == nullptr) {
            continue;
        }
        ++n_with_atoms;
```

and replace `        result.message = "no standard amino-acid residues with N, CA, C, and CB atoms";` with, in `ca_chirality.cpp`,

```cpp
        // Say which was missing, the atoms or a measurable value from them.
        result.message = n_with_atoms == 0
                             ? "no standard amino-acid residues with N, CA, C, and CB atoms"
                             : "no standard amino-acid residues with a finite CA chiral volume";
```

and in `cbeta_deviation.cpp`,

```cpp
        // Say which was missing, the atoms or a measurable value from them.
        result.message = n_with_atoms == 0
                             ? "no standard amino-acid residues with N, CA, C, and CB atoms"
                             : "no standard amino-acid residues with a finite CB deviation";
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ChainBreakAssessment.*:PeptideOmegaAssessment.*:CaChiralityAssessment.*:CbetaDeviationAssessment.*'`
Expected: PASS, 41 tests.

- [ ] **Step 5: Format and lint**

Run: `clang-format --dry-run --Werror src/assessments/chain_breaks.cpp src/assessments/peptide_omega.cpp src/assessments/ca_chirality.cpp src/assessments/cbeta_deviation.cpp tests/cpp/test_chain_breaks.cpp tests/cpp/test_peptide_omega.cpp tests/cpp/test_ca_chirality.cpp tests/cpp/test_cbeta_deviation.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/chain_breaks.cpp src/assessments/peptide_omega.cpp src/assessments/ca_chirality.cpp src/assessments/cbeta_deviation.cpp`
Expected: no output from either.

- [ ] **Step 6: Commit**

```bash
git add src/assessments/chain_breaks.cpp src/assessments/peptide_omega.cpp src/assessments/ca_chirality.cpp src/assessments/cbeta_deviation.cpp tests/cpp/test_chain_breaks.cpp tests/cpp/test_peptide_omega.cpp tests/cpp/test_ca_chirality.cpp tests/cpp/test_cbeta_deviation.cpp
git commit -m "Say when a measurement check had the atoms but nothing measurable"
```

---

### Task 4: The `atom_integrity` assessment

**Risk tier:** standard (a new public assessment across header, source, registration and tests)

**Depends on:** Task 1

**Files:**
- Create: `include/oehealth/assessments/atom_integrity.h`, `src/assessments/atom_integrity.cpp`
- Modify: `CMakeLists.txt:62` (source list), `include/oehealth/oehealth.h:10` (umbrella include)
- Create: `tests/cpp/test_atom_integrity.cpp`
- Modify: `tests/cpp/CMakeLists.txt:12` (test list)

**Interfaces:**
- Consumes: `geometry::coordinates`, `geometry::point_distance` (`src/geometry/measure.h`); `make_atom_ref`, `residue_label`, `atom_path`, `format_fixed`, `status_from_findings`, `trimmed_atom_name` (`src/common.h`); `StructureContext::GetResidues()`; test helpers `set_x_nan` (Task 1), `read_crambin`, `find_atom`, `add_atom`, `coords`, `set_coords`, `trimmed`, `metric`, `mentions_atom` (existing).
- Produces, in `namespace OEHEALTH`: `struct AtomIntegrityOptions { double coincident_distance = 0.5; };` and `class AtomIntegrityAssessment : public Assessment` with `explicit AtomIntegrityAssessment(const AtomIntegrityOptions& options = AtomIntegrityOptions());`, `const AtomIntegrityOptions& GetOptions() const;`, `GetName()` returning `"atom_integrity"`. Finding codes `nonfinite_coordinates`, `duplicate_atom_name`, `coincident_atoms`; metrics `n_atoms_checked`, `n_nonfinite_atoms`, `n_duplicate_names`, `n_coincident_groups`. Header path `oehealth/assessments/atom_integrity.h`, used by Tasks 5 and 6.

**Mirror:** `include/oehealth/assessments/cbeta_deviation.h:8-38`, `src/assessments/clashes.cpp:16-19,120-155`, `tests/cpp/test_cbeta_deviation.cpp:73-88`, `tests/cpp/test_ramachandran.cpp:17-41,94-125`.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_atom_integrity.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/assessments/atom_integrity.h"
#include "test_helpers.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

/// Return crambin PDB text with one atom line followed by a copy of itself.
///
/// The original gets alternate location original_altloc and the copy
/// copy_altloc (a space is blank); the copy's x is shifted by dx angstroms.
std::string crambin_with_copy(int residue_number, const std::string& name, char original_altloc,
                              char copy_altloc, double dx) {
    std::ifstream file(std::string(OEHEALTH_TEST_DATA_DIR) + "/1crn.pdb");
    std::string text;
    std::string line;
    while (std::getline(file, line)) {
        const bool is_target = line.compare(0, 6, "ATOM  ") == 0 && line.size() >= 54 &&
                               trimmed(line.substr(12, 4)) == name &&
                               std::stoi(line.substr(22, 4)) == residue_number;
        if (!is_target) {
            text.append(line).append("\n");
            continue;
        }
        std::string original = line;
        original[16] = original_altloc;
        std::string copy = original;
        copy[16] = copy_altloc;
        // Columns 31-38 hold x.
        std::array<char, 9> x{};
        std::snprintf(x.data(), x.size(), "%8.3f", std::stod(line.substr(30, 8)) + dx);
        copy.replace(30, 8, x.data());
        text.append(original).append("\n").append(copy).append("\n");
    }
    return text;
}

/// Read PDB text, keeping every alternate location when altloc is true.
void read_pdb_text(const std::string& text, OEChem::OEMolBase& mol, bool altloc = false) {
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    if (altloc) {
        stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                    OEChem::OEIFlavor::PDB::Default |
                                                    OEChem::OEIFlavor::PDB::ALTLOC);
    }
    if (!stream.openstring(text) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read PDB text");
    }
}

/// Return the atoms of one residue with a given trimmed name, in molecule order.
std::vector<OEChem::OEAtomBase*> atoms_named(OEChem::OEMolBase& mol, int residue_number,
                                             const std::string& name) {
    std::vector<OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == residue_number &&
            trimmed(atom->GetName()) == name) {
            found.push_back(atom);
        }
    }
    return found;
}

std::size_t count_code(const AssessmentResult& result, const std::string& code) {
    std::size_t n = 0;
    for (const Finding& finding : result.findings) {
        n += finding.code == code ? 1 : 0;
    }
    return n;
}

} // namespace

TEST(AtomIntegrityAssessment, DefaultsAndName) {
    const AtomIntegrityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "atom_integrity");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports coincident atoms, duplicated atom names within "
              "a residue, and non-finite coordinates.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().coincident_distance, 0.5);
}

TEST(AtomIntegrityAssessment, RejectsInvalidOptions) {
    for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::infinity(), 0.0, -0.1}) {
        AtomIntegrityOptions options;
        options.coincident_distance = value;
        EXPECT_THROW(AtomIntegrityAssessment{options}, std::invalid_argument) << value;
    }
}

TEST(AtomIntegrityAssessment, CrambinPasses) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_EQ(result.metrics[0].name, "n_atoms_checked");
    EXPECT_EQ(result.metrics[1].name, "n_nonfinite_atoms");
    EXPECT_EQ(result.metrics[2].name, "n_duplicate_names");
    EXPECT_EQ(result.metrics[3].name, "n_coincident_groups");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 327.0);
    EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 0.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 0.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

TEST(AtomIntegrityAssessment, CopiedAtomRecordIsADuplicateName) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "duplicate_atom_name");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    EXPECT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.observed, 0.0);
    EXPECT_EQ(finding.message, "A ARG 10 has 2 atoms named CA (largest separation 0.000 A)");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 328.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 1.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

TEST(AtomIntegrityAssessment, MovedCopyIsStillADuplicateName) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 1.0), mol);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "duplicate_atom_name");
    EXPECT_NEAR(result.findings[0].observed, 1.0, 1e-4);
    EXPECT_EQ(result.findings[0].message,
              "A ARG 10 has 2 atoms named CA (largest separation 1.000 A)");
}

TEST(AtomIntegrityAssessment, AtomMovedOntoAnotherIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* beta = find_atom(mol, 10, "CB");
    set_coords(mol, beta, coords(mol, alpha));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "coincident_atoms");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_idx, alpha->GetIdx());
    EXPECT_EQ(finding.atoms[1].atom_idx, beta->GetIdx());
    EXPECT_EQ(finding.observed, 0.0);
    EXPECT_EQ(finding.message, "A ARG 10 CA-CB within 0.500 A (closest 0.000 A)");
    EXPECT_EQ(metric(result, "n_coincident_groups"), 1.0);
}

TEST(AtomIntegrityAssessment, ThreeAtomsAtOnePointAreOneGroup) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    set_coords(mol, find_atom(mol, 10, "CB"), point);
    set_coords(mol, find_atom(mol, 10, "CG"), point);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_EQ(result.findings[0].atoms.size(), 3U);
    EXPECT_EQ(result.findings[0].message, "A ARG 10 CA-CB-CG within 0.500 A (closest 0.000 A)");
}

TEST(AtomIntegrityAssessment, DistanceExactlyAtCutoffIsNotCoincident) {
    OEChem::OEMol under(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(under, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(under, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.499, 0.0, 0.0);
    const AssessmentResult close = AtomIntegrityAssessment().Run(under);
    ASSERT_EQ(close.findings.size(), 1U);
    EXPECT_EQ(close.findings[0].code, "coincident_atoms");
    EXPECT_DOUBLE_EQ(close.findings[0].observed, 0.499);

    OEChem::OEMol at(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(at, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(at, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.5, 0.0, 0.0);
    const AssessmentResult apart = AtomIntegrityAssessment().Run(at);
    EXPECT_EQ(apart.status, Status::PASS);
    EXPECT_TRUE(apart.findings.empty());
}

TEST(AtomIntegrityAssessment, DifferentAlternateLocationsDoNotConflict) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", 'A', 'B', 0.0), mol, true);
    const std::vector<OEChem::OEAtomBase*> copies = atoms_named(mol, 10, "CA");
    ASSERT_EQ(copies.size(), 2U);
    EXPECT_EQ(OEChem::OEAtomGetResidue(copies[0]).GetAlternateLocation(), 'A');
    EXPECT_EQ(OEChem::OEAtomGetResidue(copies[1]).GetAlternateLocation(), 'B');
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
}

TEST(AtomIntegrityAssessment, BlankCopyBesideAnAlternateConflicts) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", 'A', ' ', 0.0), mol, true);
    ASSERT_EQ(atoms_named(mol, 10, "CA").size(), 2U);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "duplicate_atom_name");
    EXPECT_EQ(result.findings[0].observed, 0.0);
}

TEST(AtomIntegrityAssessment, NonFiniteCoordinateIsReported) {
    for (const double bad :
         {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        OEChem::OEGraphMol mol;
        read_crambin(mol);
        OEChem::OEAtomBase* beta = find_atom(mol, 21, "CB");
        std::array<double, 3> xyz = coords(mol, beta);
        xyz[0] = bad;
        set_coords(mol, beta, xyz);
        const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
        EXPECT_EQ(result.status, Status::FAIL) << bad;
        ASSERT_EQ(result.findings.size(), 1U) << bad;
        EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
        EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
        EXPECT_TRUE(std::isnan(result.findings[0].observed));
        EXPECT_EQ(result.findings[0].message, "A THR 21 CB has non-finite coordinates");
        EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 1.0);
    }
}

TEST(AtomIntegrityAssessment, NonFiniteAtomIsLeftOutOfCoincidentGroups) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    OEChem::OEAtomBase* beta = find_atom(mol, 10, "CB");
    OEChem::OEAtomBase* gamma = find_atom(mol, 10, "CG");
    set_coords(mol, beta, point);
    set_coords(mol, gamma, point);
    set_x_nan(mol, gamma);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 2U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_TRUE(mentions_atom(result.findings[0], gamma));
    EXPECT_EQ(result.findings[1].code, "coincident_atoms");
    EXPECT_EQ(result.findings[1].atoms.size(), 2U);
    EXPECT_FALSE(mentions_atom(result.findings[1], gamma));
}

TEST(AtomIntegrityAssessment, CopyWithNonFiniteCoordinateIsStillADuplicate) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    const std::vector<OEChem::OEAtomBase*> copies = atoms_named(mol, 10, "CA");
    ASSERT_EQ(copies.size(), 2U);
    set_x_nan(mol, copies[1]);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 2U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_TRUE(mentions_atom(result.findings[0], copies[1]));
    const Finding& duplicate = result.findings[1];
    EXPECT_EQ(duplicate.code, "duplicate_atom_name");
    EXPECT_EQ(duplicate.atoms.size(), 2U);
    EXPECT_TRUE(std::isnan(duplicate.observed));
    EXPECT_EQ(duplicate.message, "A ARG 10 has 2 atoms named CA (separation undefined)");
}

TEST(AtomIntegrityAssessment, FindingsAreOrderedByCodeThenFirstAtom) {
    OEChem::OEGraphMol mol;
    read_pdb_text(crambin_with_copy(10, "CA", ' ', ' ', 0.0), mol);
    // A coincident pair in residue 5 and a duplicate in residue 10 come
    // after a non-finite atom in residue 40, whatever their atom indices.
    set_coords(mol, find_atom(mol, 5, "CB"), coords(mol, find_atom(mol, 5, "CA")));
    set_coords(mol, find_atom(mol, 30, "CB"), coords(mol, find_atom(mol, 30, "CA")));
    set_x_nan(mol, find_atom(mol, 40, "CA"));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 4U);
    EXPECT_EQ(result.findings[0].code, "nonfinite_coordinates");
    EXPECT_EQ(result.findings[1].code, "duplicate_atom_name");
    EXPECT_EQ(result.findings[2].code, "coincident_atoms");
    EXPECT_EQ(result.findings[2].atoms[0].residue_number, 5);
    EXPECT_EQ(result.findings[3].code, "coincident_atoms");
    EXPECT_EQ(result.findings[3].atoms[0].residue_number, 30);
}

TEST(AtomIntegrityAssessment, EmptyNamesAreNeverDuplicates) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    add_atom(mol, OEChem::OEElemNo::C, "", "UNL", 1, 0.0, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "", "UNL", 1, 1.5, 0.0, 0.0);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_atoms_checked"), 2.0);
}

TEST(AtomIntegrityAssessment, WaterOnAProteinAtomIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const std::array<double, 3> point = coords(mol, find_atom(mol, 10, "CA"));
    add_atom(mol, OEChem::OEElemNo::O, "O", "HOH", 100, point[0], point[1], point[2]);
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_EQ(result.findings[0].message,
              "A ARG 10 CA-A HOH 100 O within 0.500 A (closest 0.000 A)");
}

TEST(AtomIntegrityAssessment, HydrogenOnItsHeavyAtomIsCoincident) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    ASSERT_TRUE(OEChem::OEAddExplicitHydrogens(mol, false, true));
    ASSERT_TRUE(AtomIntegrityAssessment().Run(mol).findings.empty());

    OEChem::OEAtomBase* alpha = find_atom(mol, 10, "CA");
    OEChem::OEAtomBase* hydrogen = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = alpha->GetAtoms(); nbr; ++nbr) {
        if (nbr->IsHydrogen()) {
            hydrogen = nbr;
        }
    }
    ASSERT_NE(hydrogen, nullptr);
    set_coords(mol, hydrogen, coords(mol, alpha));
    const AssessmentResult result = AtomIntegrityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "coincident_atoms");
    EXPECT_TRUE(mentions_atom(result.findings[0], alpha));
    EXPECT_TRUE(mentions_atom(result.findings[0], hydrogen));
}

TEST(AtomIntegrityAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = AtomIntegrityAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no atoms to check");
    EXPECT_EQ(metric(result, "n_atoms_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_nonfinite_atoms"), 0.0);
    EXPECT_EQ(metric(result, "n_duplicate_names"), 0.0);
    EXPECT_EQ(metric(result, "n_coincident_groups"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `    test_atom_integrity.cpp` after `    test_assessments_geometry.cpp` (line 12).

- [ ] **Step 2: Run the build to verify it fails**

Run: `cmake --build build/debug -j8`
Expected: FAIL: `oehealth/assessments/atom_integrity.h` file not found.

- [ ] **Step 3: Write the header**

Create `include/oehealth/assessments/atom_integrity.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H
#define OEHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for AtomIntegrityAssessment, in angstroms.
struct AtomIntegrityOptions {
    /// Two atoms closer than this are coincident. The shortest real bond, H-H
    /// at 0.74 A, is well above it, so only misplaced or copied atoms fall under.
    double coincident_distance = 0.5;
};

/// \brief Reports atoms that cannot all be real: copies, overlaps, and bad coordinates.
///
/// Every atom of the molecule is examined, whatever its element or residue.
/// Two atoms conflict, meaning both can be present at once, unless both have
/// a non-blank alternate location code and the codes differ. Every finding is
/// an ERROR:
///
/// - "nonfinite_coordinates": one atom with a NaN or infinite coordinate.
/// - "duplicate_atom_name": the conflicting atoms of one residue entry that
///   share a non-empty trimmed name, as an accidentally copied atom record
///   gives; observed is the largest distance between two of them with finite
///   coordinates, and is left unset when there is no such pair.
/// - "coincident_atoms": conflicting atoms closer than coincident_distance,
///   joined into one group when close pairs share an atom; observed is the
///   group's smallest distance. A pair already reported as a duplicated name
///   is left out, and so is any atom with a non-finite coordinate.
///
/// Findings are ordered by code in the order above, then by the index of the
/// group's first atom.
class AtomIntegrityAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if coincident_distance is NaN, infinite,
    ///         zero, or negative.
    explicit AtomIntegrityAssessment(const AtomIntegrityOptions& options = AtomIntegrityOptions());

    const AtomIntegrityOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    AtomIntegrityOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_ATOM_INTEGRITY_H
```

- [ ] **Step 4: Write the implementation**

Create `src/assessments/atom_integrity.cpp`:

```cpp
#include "oehealth/assessments/atom_integrity.h"

#include "common.h"
#include "geometry/measure.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

// Margin added to the neighbor-search cutoff so pairs exactly at
// coincident_distance are candidates whether or not OENearestNbrs treats its
// cutoff as inclusive. The strict distance test decides which are close.
constexpr double SEARCH_MARGIN = 0.01;

constexpr std::size_t NO_GROUP = std::numeric_limits<std::size_t>::max();

bool is_blank(char code) { return code == ' ' || code == '\0'; }

char alternate_location(const OEChem::OEAtomBase* atom) {
    return OEChem::OEAtomGetResidue(atom).GetAlternateLocation();
}

// Conformer A and conformer B are never present at once; any other pair can be.
bool conflict(char a, char b) { return is_blank(a) || is_blank(b) || a == b; }

bool is_finite(const std::array<double, 3>& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

/// Union-find over atom indices. Join links the larger root under the
/// smaller, so each root is the smallest index in its group.
class DisjointSets {
public:
    explicit DisjointSets(std::size_t size) : parent_(size) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }

    std::size_t Find(std::size_t i) {
        while (parent_[i] != i) {
            parent_[i] = parent_[parent_[i]];
            i = parent_[i];
        }
        return i;
    }

    void Join(std::size_t a, std::size_t b) {
        const std::size_t root_a = Find(a);
        const std::size_t root_b = Find(b);
        parent_[std::max(root_a, root_b)] = std::min(root_a, root_b);
    }

private:
    std::vector<std::size_t> parent_;
};

/// One finding before it is built, keyed for ordering by its first atom.
struct Group {
    std::vector<const OEChem::OEAtomBase*> atoms; ///< In molecule order.
    double observed = std::nan("");
    std::string name; ///< The shared name, for duplicate_atom_name only.
};

bool by_first_atom(const Group& x, const Group& y) {
    return x.atoms.front()->GetIdx() < y.atoms.front()->GetIdx();
}

std::vector<AtomRef> atom_refs(const std::vector<const OEChem::OEAtomBase*>& atoms) {
    std::vector<AtomRef> refs;
    refs.reserve(atoms.size());
    for (const OEChem::OEAtomBase* atom : atoms) {
        refs.push_back(make_atom_ref(atom));
    }
    return refs;
}

} // namespace

AtomIntegrityAssessment::AtomIntegrityAssessment(const AtomIntegrityOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.coincident_distance) || options_.coincident_distance <= 0.0) {
        throw std::invalid_argument(
            "atom_integrity coincident_distance must be finite and positive");
    }
}

const AtomIntegrityOptions& AtomIntegrityAssessment::GetOptions() const { return options_; }

std::string AtomIntegrityAssessment::GetName() const { return "atom_integrity"; }

std::string AtomIntegrityAssessment::GetDescription() const {
    return "Reports coincident atoms, duplicated atom names within a residue, and non-finite "
           "coordinates.";
}

AssessmentResult AtomIntegrityAssessment::Assess(const StructureContext& ctx) const {
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    AssessmentResult result;
    result.assessment = GetName();

    const std::size_t max_idx = mol.GetMaxAtomIdx();
    std::vector<std::array<double, 3>> xyz(max_idx);
    std::vector<bool> finite(max_idx, false);
    std::vector<char> altloc(max_idx, ' ');
    std::vector<const OEChem::OEAtomBase*> by_index(max_idx, nullptr);
    std::size_t n_atoms = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const std::size_t i = atom->GetIdx();
        by_index[i] = atom;
        xyz[i] = geometry::coordinates(mol, atom);
        finite[i] = is_finite(xyz[i]);
        altloc[i] = alternate_location(atom);
        ++n_atoms;
    }

    if (n_atoms == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no atoms to check";
        result.metrics = {{"n_atoms_checked", 0.0},
                          {"n_nonfinite_atoms", 0.0},
                          {"n_duplicate_names", 0.0},
                          {"n_coincident_groups", 0.0}};
        return result;
    }

    std::vector<const OEChem::OEAtomBase*> nonfinite;
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom != nullptr && !finite[atom->GetIdx()]) {
            nonfinite.push_back(atom);
        }
    }

    // Name test, per residue entry. Coordinates play no part in who belongs,
    // so a copy with a non-finite coordinate is still a duplicate.
    std::vector<Group> duplicates;
    std::vector<std::size_t> duplicate_group(max_idx, NO_GROUP);
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        std::map<std::string, std::vector<const OEChem::OEAtomBase*>> by_name;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            std::string name = trimmed_atom_name(atom);
            if (!name.empty()) {
                by_name[name].push_back(atom);
            }
        }
        for (auto& [name, atoms] : by_name) {
            Group group;
            group.name = name;
            for (const OEChem::OEAtomBase* atom : atoms) {
                const bool has_conflict =
                    std::any_of(atoms.begin(), atoms.end(), [&](const OEChem::OEAtomBase* other) {
                        return other != atom &&
                               conflict(altloc[atom->GetIdx()], altloc[other->GetIdx()]);
                    });
                if (has_conflict) {
                    group.atoms.push_back(atom);
                }
            }
            if (group.atoms.empty()) {
                continue;
            }
            double largest = -1.0;
            for (std::size_t a = 0; a < group.atoms.size(); ++a) {
                for (std::size_t b = a + 1; b < group.atoms.size(); ++b) {
                    const std::size_t i = group.atoms[a]->GetIdx();
                    const std::size_t j = group.atoms[b]->GetIdx();
                    if (finite[i] && finite[j] && conflict(altloc[i], altloc[j])) {
                        largest = std::max(largest, geometry::point_distance(xyz[i], xyz[j]));
                    }
                }
            }
            if (largest >= 0.0) {
                group.observed = largest;
            }
            for (const OEChem::OEAtomBase* atom : group.atoms) {
                duplicate_group[atom->GetIdx()] = duplicates.size();
            }
            duplicates.push_back(std::move(group));
        }
    }

    // Distance test. OEGetNearestNbrs never pairs an atom with a non-finite
    // coordinate (probed on OpenEye 2026.1); the finite check keeps that true
    // whatever a later toolkit does.
    DisjointSets sets(max_idx);
    std::vector<std::pair<std::size_t, double>> close_pairs; // first atom, distance
    const double cutoff = options_.coincident_distance;
    for (OESystem::OEIter<OEChem::OENbrs> pair =
             OEChem::OEGetNearestNbrs(mol, cutoff + SEARCH_MARGIN);
         pair; ++pair) {
        const std::size_t i = pair->GetBgn()->GetIdx();
        const std::size_t j = pair->GetEnd()->GetIdx();
        if (!finite[i] || !finite[j] || !conflict(altloc[i], altloc[j])) {
            continue;
        }
        if (duplicate_group[i] != NO_GROUP && duplicate_group[i] == duplicate_group[j]) {
            continue;
        }
        // Double-precision coordinates and a strict test: a pair exactly at
        // coincident_distance is not close.
        const double d = geometry::point_distance(xyz[i], xyz[j]);
        if (d >= cutoff) {
            continue;
        }
        sets.Join(i, j);
        close_pairs.emplace_back(i, d);
    }
    std::map<std::size_t, Group> coincident_by_root;
    for (const auto& [i, d] : close_pairs) {
        Group& group = coincident_by_root[sets.Find(i)];
        group.observed = std::isnan(group.observed) ? d : std::min(group.observed, d);
    }
    for (const OEChem::OEAtomBase* atom : by_index) {
        if (atom == nullptr || !finite[atom->GetIdx()]) {
            continue;
        }
        const auto found = coincident_by_root.find(sets.Find(atom->GetIdx()));
        if (found != coincident_by_root.end()) {
            found->second.atoms.push_back(atom);
        }
    }

    std::sort(duplicates.begin(), duplicates.end(), by_first_atom);
    for (const OEChem::OEAtomBase* atom : nonfinite) {
        Finding finding;
        finding.code = "nonfinite_coordinates";
        finding.severity = Severity::ERROR;
        finding.atoms = {make_atom_ref(atom)};
        finding.message = atom_path(finding.atoms) + " has non-finite coordinates";
        result.findings.push_back(std::move(finding));
    }
    for (const Group& group : duplicates) {
        Finding finding;
        finding.code = "duplicate_atom_name";
        finding.severity = Severity::ERROR;
        finding.atoms = atom_refs(group.atoms);
        finding.observed = group.observed;
        finding.message = residue_label(finding.atoms.front()) + " has " +
                          std::to_string(group.atoms.size()) + " atoms named " + group.name +
                          (std::isnan(group.observed)
                               ? std::string(" (separation undefined)")
                               : " (largest separation " + format_fixed(group.observed, 3) + " A)");
        result.findings.push_back(std::move(finding));
    }
    // Roots are each group's smallest index, so map order is first-atom order.
    for (const auto& [root, group] : coincident_by_root) {
        Finding finding;
        finding.code = "coincident_atoms";
        finding.severity = Severity::ERROR;
        finding.atoms = atom_refs(group.atoms);
        finding.observed = group.observed;
        finding.message = atom_path(finding.atoms) + " within " + format_fixed(cutoff, 3) +
                          " A (closest " + format_fixed(group.observed, 3) + " A)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_atoms_checked", static_cast<double>(n_atoms)},
        {"n_nonfinite_atoms", static_cast<double>(nonfinite.size())},
        {"n_duplicate_names", static_cast<double>(duplicates.size())},
        {"n_coincident_groups", static_cast<double>(coincident_by_root.size())},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `    src/assessments/atom_integrity.cpp` after `    src/assessment.cpp` (line 62). In `include/oehealth/oehealth.h`, add `#include "oehealth/assessments/atom_integrity.h"` before `#include "oehealth/assessments/bond_angles.h"` (line 10).

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='AtomIntegrityAssessment.*'`
Expected: PASS, 18 tests. (If the build stops with "Error running test executable" from `GoogleTestAddTests.cmake`, run it again.)

- [ ] **Step 6: Check that the tests guard the rules**

Each mutation below breaks one rule; build and run `AtomIntegrityAssessment.*` after each, confirm the named test fails, then restore the file (`git diff src/assessments/atom_integrity.cpp` is empty against your saved copy; the file is new, so keep a copy with `cp src/assessments/atom_integrity.cpp "$TMPDIR/atom_integrity.cpp"` before starting and copy it back after each mutation):

- `conflict` returning `true`: `DifferentAlternateLocationsDoNotConflict` fails.
- The duplicate-group condition in the distance loop replaced by `false`: `CopiedAtomRecordIsADuplicateName` fails.
- `if (d >= cutoff)` changed to `if (d > cutoff)`: `DistanceExactlyAtCutoffIsNotCoincident` fails.
- `if (!name.empty())` changed to `if (!name.empty() && finite[atom->GetIdx()])`: `CopyWithNonFiniteCoordinateIsStillADuplicate` fails.

Rebuild after the last restore and confirm all 18 pass.

- [ ] **Step 7: Format and lint**

Run: `clang-format --dry-run --Werror include/oehealth/assessments/atom_integrity.h src/assessments/atom_integrity.cpp tests/cpp/test_atom_integrity.cpp include/oehealth/oehealth.h`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/atom_integrity.cpp tests/cpp/test_atom_integrity.cpp`
Expected: no output from either.

- [ ] **Step 8: Commit**

```bash
git add include/oehealth/assessments/atom_integrity.h src/assessments/atom_integrity.cpp CMakeLists.txt include/oehealth/oehealth.h tests/cpp/test_atom_integrity.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the atom_integrity assessment"
```

---

### Task 5: Add `atom_integrity` to the suite and close three test gaps

**Risk tier:** standard (changes the suite's children and the tests that pin them)

**Depends on:** Task 1, Task 2, Task 3, Task 4

Task 5 runs the full C++ suite as the integration check for Tasks 1 to 4, so it waits for all of them; only `AtomIntegrityAssessment` (Task 4) and `set_x_nan` (Task 1) are used in its code.

**Files:**
- Modify: `src/suite.cpp:1-12` (include), `src/suite.cpp:80-97`
- Modify: `include/oehealth/suite.h:43-44`
- Test: `tests/cpp/test_protein_suite.cpp`, `tests/cpp/test_missing_atoms.cpp`

**Interfaces:**
- Consumes: `AtomIntegrityAssessment` (Task 4); `set_x_nan` (Task 1); `crambin_text_without` and `child_named` (in `tests/cpp/test_protein_suite.cpp`); `delete_atom` (existing).
- Produces: `make_protein_health_suite` with seven children, `atom_integrity` third.

**Mirror:** `tests/cpp/test_protein_suite.cpp:87-160`.

- [ ] **Step 1: Update the suite tests and add the new ones**

In `tests/cpp/test_protein_suite.cpp`:

Add `#include <cmath>` after `#include <algorithm>`.

Replace the test `NestsGeometryThenTheFiveHealthChecks` with:

```cpp
TEST(ProteinHealthSuite, NestsGeometryThenTheSixHealthChecks) {
    const auto suite = make_protein_health_suite();
    EXPECT_EQ(suite->GetName(), "protein_health");
    EXPECT_EQ(suite->GetDescription(),
              "Protein structure health: protein_geometry plus "
              "completeness, atom integrity, and backbone checks.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names, (std::vector<std::string>{"protein_geometry", "missing_atoms",
                                               "atom_integrity", "chain_breaks", "peptide_omega",
                                               "ca_chirality", "cbeta_deviation"}));
}
```

In `CompletenessSeverityReachesBothChecks`, change `suite->GetChildren().at(2)` (the `ChainBreakAssessment` cast) to `suite->GetChildren().at(3)`.

In `CrambinHealthChecksPass`, `TruncatedSideChainReadFromFileKeepsInfoPromise` and `EmptyMoleculeIsNotApplicableEverywhere`, change each `children.size(), 6U` to `children.size(), 7U`.

In `TruncatedSideChainReadFromFileKeepsInfoPromise`, insert after the loop that checks `validation.children[i].status` (before the `valence` line):

```cpp
    // PASS alone would also hold if the finding were dropped; it must stay listed, as INFO.
    const AssessmentResult& listed = child_named(validation, "missing_atoms");
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
```

Append before the closing `} // namespace OEHEALTH::test`:

```cpp
TEST(ProteinHealthSuite, NonFiniteCoordinateIsReportedOnceAndBreaksNothing) {
    OEChem::OEGraphMol plain;
    read_crambin(plain);
    const AssessmentResult baseline = make_protein_health_suite()->Run(plain);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_x_nan(mol, find_atom(mol, 21, "CB"));
    const AssessmentResult result = make_protein_health_suite()->Run(mol);

    const AssessmentResult& integrity = child_named(result, "atom_integrity");
    EXPECT_EQ(integrity.status, Status::FAIL);
    ASSERT_EQ(integrity.findings.size(), 1U);
    EXPECT_EQ(integrity.findings[0].code, "nonfinite_coordinates");

    const AssessmentResult& geometry = result.children[0];
    const AssessmentResult& clashes = child_named(geometry, "clashes");
    const AssessmentResult& baseline_clashes = child_named(baseline.children[0], "clashes");
    EXPECT_EQ(clashes.status, baseline_clashes.status);
    EXPECT_EQ(clashes.findings.size(), baseline_clashes.findings.size());
    EXPECT_TRUE(clashes.findings.empty());
    for (const char* name : {"bond_lengths", "bond_angles"}) {
        EXPECT_TRUE(std::isfinite(metric(child_named(geometry, name), "rmsz"))) << name;
    }
}
```

In `tests/cpp/test_missing_atoms.cpp`, insert before `TEST(MissingAtomAssessment, NonStandardResiduesAreLeftOut)`:

```cpp
TEST(MissingAtomAssessment, HydrogenNamedLikeAMissingAtomDoesNotCount) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(find_atom(mol, 45, "CA"));
    delete_atom(mol, 45, "CB");
    // Only the atomic number tells this atom from a real CB.
    OEChem::OEAtomBase* impostor = mol.NewAtom(OEChem::OEElemNo::H);
    impostor->SetName(" CB ");
    OEChem::OEAtomSetResidue(impostor, residue);
    set_coords(mol, impostor, {30.0, 30.0, 30.0});
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].message, "A ALA 45 missing CB");
}
```

- [ ] **Step 2: Run the tests to verify the suite tests fail**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProteinHealthSuite.*:MissingAtomAssessment.*'`
Expected: the `ProteinHealthSuite` tests FAIL (six children, no `atom_integrity` child). `HydrogenNamedLikeAMissingAtomDoesNotCount` passes, because `missing_atoms` already ignores hydrogens; Step 4 shows it would catch a regression.

- [ ] **Step 3: Add the child**

In `src/suite.cpp`, add `#include "oehealth/assessments/atom_integrity.h"` before `#include "oehealth/assessments/bond_angles.h"`. In `make_protein_health_suite`, add `        std::make_shared<AtomIntegrityAssessment>(),` after the `MissingAtomAssessment` line, and replace the return statement with:

```cpp
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness, atom integrity, and "
        "backbone checks.",
        std::move(children));
```

In `include/oehealth/suite.h`, replace

```cpp
/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, chain breaks, peptide omega, CA chirality, and C-beta deviation.
```

with

```cpp
/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, atom integrity, chain breaks, peptide omega, CA chirality, and
/// C-beta deviation.
```

- [ ] **Step 4: Run the tests to verify they pass, and that the hydrogen test guards its rule**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProteinHealthSuite.*:ProteinGeometrySuite.*:MissingAtomAssessment.*'`
Expected: PASS, 17 tests.

Then copy `src/assessments/missing_atoms.cpp` to `$TMPDIR`, change `if (atom->GetAtomicNum() > 1) {` to `if (atom->GetAtomicNum() > 0) {`, build, and run `MissingAtomAssessment.*`: `HydrogenNamedLikeAMissingAtomDoesNotCount` fails (the existing `HydrogensAndUnknownNamesAreIgnored` does not). Copy the file back, rebuild, and confirm `git diff src/assessments/missing_atoms.cpp` prints nothing.

Run: `ctest --test-dir build/debug --output-on-failure -j8`
Expected: 182 tests, all pass (Tasks 1 to 4 are merged before this task starts).

- [ ] **Step 5: Format and lint**

Run: `clang-format --dry-run --Werror src/suite.cpp include/oehealth/suite.h tests/cpp/test_protein_suite.cpp tests/cpp/test_missing_atoms.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/suite.cpp`
Expected: no output from either.

- [ ] **Step 6: Commit**

```bash
git add src/suite.cpp include/oehealth/suite.h tests/cpp/test_protein_suite.cpp tests/cpp/test_missing_atoms.cpp
git commit -m "Add atom_integrity to the protein_health suite and close three test gaps"
```

---

### Task 6: Python bindings, README, and the scaling measurement

**Risk tier:** standard (SWIG interface, Python package exports, documentation, and a measurement)

**Depends on:** Task 4, Task 5

**Files:**
- Modify: `swig/oehealth.i:398` (`%shared_ptr`), `swig/oehealth.i:435` (`OEHEALTH_RETURN_COPY`), `swig/oehealth.i:460` (`%include`)
- Modify: `python/oehealth/__init__.py:559-637`
- Test: `tests/python/test_protein_health.py`
- Modify: `README.md:134-151`

**Interfaces:**
- Consumes: `AtomIntegrityAssessment`, `AtomIntegrityOptions` (Task 4); the seven-child suite (Task 5).
- Produces (Python, module `oehealth`): `AtomIntegrityAssessment` and `AtomIntegrityOptions`, each in `__all__`; `GetOptions()` returns an owning copy.

**Mirror:** `swig/oehealth.i:398-402,435-437,460-464`, `python/oehealth/__init__.py:559-637`, `tests/python/test_protein_health.py:77-90`.

Assumption: `README.md` has no uncommitted changes when this task starts, validate via `git status --short README.md` printing nothing in Step 1, before Task 6. If it prints ` M README.md`, stop and report it: those edits are not this plan's, and the owner decides how to set them aside.

- [ ] **Step 1: Check the README assumption**

Run: `git status --short README.md`
Expected: no output.

- [ ] **Step 2: Write the failing Python tests**

In `tests/python/test_protein_health.py`:

Add `from pathlib import Path` after `import gc`.

In `HEALTH_ASSESSMENTS`, add `    (oehealth.AtomIntegrityAssessment, "atom_integrity"),` after the `MissingAtomAssessment` row.

After the `SUITE_CHILDREN` line, add:

```python

CRAMBIN_PDB = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


def crambin_without(residue_number, atom_name):
    """Read crambin from its PDB text with one atom line left out.

    :param residue_number: Residue number of the atom to leave out.
    :param atom_name: Trimmed name of the atom to leave out.
    :returns: The molecule, as a structure deposited without that atom reads.
    """
    from openeye import oechem

    kept = [
        line
        for line in CRAMBIN_PDB.read_text().splitlines(keepends=True)
        if not (
            line.startswith("ATOM  ")
            and int(line[22:26]) == residue_number
            and line[12:16].strip() == atom_name
        )
    ]
    stream = oechem.oemolistream()
    stream.SetFormat(oechem.OEFormat_PDB)
    assert stream.openstring("".join(kept))
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol
```

In `test_counts_on_crambin`, add after the `MissingAtomAssessment` line:

```python
        assert metrics(oehealth.AtomIntegrityAssessment())["n_atoms_checked"] == 327
```

In `TestHealthOptions`, add after `test_cbeta_deviation_options`:

```python
    def test_atom_integrity_options(self):
        assessment = oehealth.AtomIntegrityAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.coincident_distance == pytest.approx(0.5)
        options.coincident_distance = 0.3
        assert assessment.GetOptions().coincident_distance == pytest.approx(0.5)
        assert oehealth.AtomIntegrityAssessment(options).GetOptions().coincident_distance == (
            pytest.approx(0.3)
        )
        options.coincident_distance = 0.0
        with pytest.raises(ValueError):
            oehealth.AtomIntegrityAssessment(options)
```

In `TestProteinHealthSuite`, change the docstring to `"""make_protein_health_suite nests protein_geometry and the six checks."""`, change `assert len(data["children"]) == 6` to `assert len(data["children"]) == 7`, and add after `test_run_on_crambin`:

```python
    def test_info_severity_reaches_missing_atoms(self):
        mol = crambin_without(1, "OG1")
        result = oehealth.make_protein_health_suite(oehealth.Severity_INFO).Run(mol)
        (missing,) = (child for child in result.children if child.assessment == "missing_atoms")
        assert missing.status == oehealth.Status_PASS
        assert [finding.severity for finding in missing.findings] == [oehealth.Severity_INFO]
```

- [ ] **Step 3: Run the tests to verify they fail**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_protein_health.py -q`
Expected: FAIL at collection: `module 'oehealth' has no attribute 'AtomIntegrityAssessment'`.

- [ ] **Step 4: Wrap and export the new classes**

In `swig/oehealth.i`, add `%shared_ptr(OEHEALTH::AtomIntegrityAssessment)` after `%shared_ptr(OEHEALTH::MissingAtomAssessment)`, `OEHEALTH_RETURN_COPY(OEHEALTH::AtomIntegrityOptions)` after `OEHEALTH_RETURN_COPY(OEHEALTH::MissingAtomOptions)`, and `%include "oehealth/assessments/atom_integrity.h"` after `%include "oehealth/assessments/missing_atoms.h"`.

In `python/oehealth/__init__.py`, add `    AtomIntegrityAssessment,` and `    AtomIntegrityOptions,` before `    AtomRef,` in the `from .oehealth import (...)` list, and `    "AtomIntegrityAssessment",` and `    "AtomIntegrityOptions",` before `    "AtomRef",` in `__all__`.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build build/debug -j8 && PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python -q`
Expected: 80 passed, 1 skipped.

- [ ] **Step 6: Update the README**

In `README.md`, replace

```markdown
settings (`BondLengthOptions`, `BondAngleOptions`, `ClashOptions`,
`MissingAtomOptions`, `ChainBreakOptions`, `CbetaDeviationOptions`).
```

with

```markdown
settings (`BondLengthOptions`, `BondAngleOptions`, `ClashOptions`,
`MissingAtomOptions`, `AtomIntegrityOptions`, `ChainBreakOptions`,
`CbetaDeviationOptions`).
```

replace

```markdown
`make_protein_health_suite()` runs the `protein_geometry` suite and then five
health checks: `missing_atoms`, `chain_breaks`, `peptide_omega` (cis and
```

with

```markdown
`make_protein_health_suite()` runs the `protein_geometry` suite and then six
health checks: `missing_atoms`, `atom_integrity` (atoms closer than 0.5
angstroms, atom names repeated within a residue as a copied atom record gives,
and non-finite coordinates, all errors), `chain_breaks`, `peptide_omega` (cis and
```

and replace

```markdown
first, or the valence check reports the atom where a truncated side chain now
ends.
```

with

```markdown
first, or the valence check reports the atom where a truncated side chain now
ends. A measurement that cannot be computed, such as an angle at two coincident
atoms or any value from a non-finite coordinate, is skipped and not counted;
`atom_integrity` reports its cause.
```

- [ ] **Step 7: Lint the Python**

Run: `ruff check tests/python python/oehealth/__init__.py && ruff format --check tests/python`
Run: `mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" tests/python/test_protein_health.py`
Expected: "All checks passed!", "N files already formatted", and "Success: no issues found in 1 source file".

- [ ] **Step 8: Measure scaling**

This is a measurement, not a test, and nothing from this step is committed. Write the script below to `$TMPDIR/time_integrity_checks.py` (outside the repository) and run it with `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" "$TMPDIR/time_integrity_checks.py" tests/data/1crn.pdb`:

```python
"""Time the new health checks and the changed geometry checks on crambin copies."""

import sys
import time

from openeye import oechem

import oehealth


def tiled(path, copies):
    """Return one molecule holding copies of crambin, 40 A apart, renumbered by copy."""
    base = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(path), base)
    mol = oechem.OEGraphMol()
    for k in range(copies):
        part = oechem.OEGraphMol(base)
        dx, dy = 40.0 * (k % 25), 40.0 * (k // 25)
        for atom in part.GetAtoms():
            x, y, z = part.GetCoords(atom)
            part.SetCoords(atom, (x + dx, y + dy, z))
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetResidueNumber(residue.GetResidueNumber() + 100 * k)
            oechem.OEAtomSetResidue(atom, residue)
        oechem.OEAddMols(mol, part)
    mol.SetDimension(3)
    return mol


checks = {
    "missing_atoms": oehealth.MissingAtomAssessment(),
    "atom_integrity": oehealth.AtomIntegrityAssessment(),
    "chain_breaks": oehealth.ChainBreakAssessment(),
    "peptide_omega": oehealth.PeptideOmegaAssessment(),
    "ca_chirality": oehealth.CaChiralityAssessment(),
    "cbeta_deviation": oehealth.CbetaDeviationAssessment(),
    "bond_lengths": oehealth.BondLengthAssessment(),
    "bond_angles": oehealth.BondAngleAssessment(),
    "ramachandran": oehealth.RamachandranAssessment(),
}
times = {}
for copies in (43, 435):
    mol = tiled(sys.argv[1], copies)
    for name, check in checks.items():
        start = time.perf_counter()
        result = check.Run(mol)
        times[(name, copies)] = time.perf_counter() - start
        assert result.status != oehealth.Status_ERROR, (name, result.message)
    print(f"{copies * 46} residues, {mol.NumAtoms()} atoms")
for name in checks:
    small, large = times[(name, 43)], times[(name, 435)]
    print(f"{name:16s} {small * 1000:8.1f} ms {large * 1000:9.1f} ms  ratio {large / small:5.1f}")
```

The script times the spec's six new health checks (`missing_atoms`, `atom_integrity`, `chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`) and the three first-round checks whose loops this plan changes (`bond_lengths`, `bond_angles`, `ramachandran`).

Expected: each ratio is roughly 10 (between about 8 and 16), not about 100. On the debug build the prototype measured `missing_atoms` 12.4, `atom_integrity` 12.7, `chain_breaks` 13.9, `peptide_omega` 13.1, `ca_chirality` 13.5, `cbeta_deviation` 13.3, `bond_lengths` 12.3, `bond_angles` 11.9 and `ramachandran` 13.1. Report the table in the task report. A ratio near 100 is a finding to report, not something to fix in this task.

- [ ] **Step 9: Commit**

```bash
git add swig/oehealth.i python/oehealth/__init__.py tests/python/test_protein_health.py README.md
git commit -m "Expose atom_integrity in Python and document it"
```
