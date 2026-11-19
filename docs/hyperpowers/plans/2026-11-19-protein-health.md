# Protein Health Checks Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-19-protein-health-design.md`

**Goal:** Add five protein health assessments (`missing_atoms`, `chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`) and a `protein_health` suite that nests `protein_geometry`, in C++ with SWIG bindings, tested against MolProbity output for crambin.

**Architecture:** Each check is an `Assessment` subclass that makes one pass over the `StructureContext` residue table, reads atoms with `ResidueInfo::FindAtom`, and builds its result the way `RamachandranAssessment` does. Shared geometry (a torsion through four points, point distance, placing an atom from three reference points, the signed chiral volume) goes into `src/geometry/measure.{h,cpp}`. Two new private helpers supply the expected heavy atoms of each residue, from the generated Engh & Huber bond table, and the ideal C-beta position, from cctbx's cbetadev construction. `make_protein_health_suite` puts `make_protein_geometry_suite()` first and the five checks after it.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem, OEBio), GoogleTest 1.15.2, SWIG 4 through cmake-openeye, Python 3.11+ with pytest, ruff and mypy, clang-format and clang-tidy. Reference output comes from CCP4 9's `molprobity.cbetadev` and `molprobity.omegalyze`.

## Global Constraints

- Only the 20 standard amino acids (`ResidueInfo::is_standard_amino_acid`) are assessed. Atoms are read with `ResidueInfo::FindAtom`, which returns the first atom of a name, so under alternate locations the first-listed atom is used.
- The four measurement checks (`chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`) skip a residue or residue pair missing an atom their measurement needs. `missing_atoms` examines every standard residue.
- An assessment that assessed nothing returns NOT_APPLICABLE, with every count metric 0 and a non-empty `message`. Otherwise its status comes from `status_from_findings` (FAIL on any ERROR finding, WARN on any WARNING, otherwise PASS).
- Every check makes one pass over the residue table and uses no pairwise search.
- Messages write units as "A", "deg" and "A^3", as the existing checks do.
- The cctbx reference revision is commit 2855008840fbd4dffc0e3a583132aa1f5873598a (`mmtbx/validation/omegalyze.py` and `mmtbx/validation/cbetadev.py`).
- Invalid options throw `std::invalid_argument`; the SWIG `%exception` block turns it into `ValueError`.
- Naming: classes and methods PascalCase, free functions and variables lower_snake_case, constants CAPITAL_SNAKE_CASE. Doxygen `///` comments with `\brief`. Comments explain why, not what.
- New and changed C++ passes `clang-format --dry-run --Werror` and clang-tidy with the committed `.clang-tidy`. Python passes `ruff check`, `ruff format --check` and mypy.
- The JSON format does not change. Version strings are managed by vrzn and are not edited.
- Commit only the files a task names, staged by explicit path. The working tree holds the owner's untracked `examples/` directory, and can hold other changes that are not this plan's: never stage, revert, stash or reformat them, so `git add -A`, `git add .`, `git commit -a` and `git stash` are not used. `CMakeUserPresets.json` is local and ignored; never commit it. (The owner's earlier uncommitted `README.md` edit was committed as caab9e7 before execution, so `README.md` starts clean.)
- Commit messages are one imperative sentence in the repository's style ("Add the missing_atoms assessment"), with no trailers.
- Tasks 2 to 6 each add lines to the same three alphabetical registration lists, so those files are merge-expected:
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `include/oehealth/oehealth.h`

## Grounding

- `include/oehealth/assessments/clashes.h:8-47`: an options struct with defaults and `///<` comments, then a class with an `explicit` constructor taking `const Options& = Options()`, a `\throws std::invalid_argument` comment, `GetOptions()`, and a private `options_` member. `MissingAtomOptions`, `ChainBreakOptions` and `CbetaDeviationOptions` follow it.
- `include/oehealth/assessments/ramachandran.h:8-21`: an assessment without options: a class comment that states scope, codes and severities, and a defaulted constructor. `PeptideOmegaAssessment` and `CaChiralityAssessment` follow it.
- `src/assessments/ramachandran.cpp:17-96`: the implementation shape: `result.assessment = GetName()`, one loop over `ctx.GetResidues()` that skips non-standard residues and residues missing an atom, a `Finding` built field by field with `make_atom_ref`, a message built from `residue_label` and `format_fixed`, the NOT_APPLICABLE block, and `status_from_findings`.
- `src/common.h:36-62`: `residue_label`, `atom_path`, `format_fixed`, `status_from_findings`, `meets_threshold`, `validate_thresholds`, the helpers every new check uses.
- `src/common.cpp:112-123`: error handling: `validate_thresholds` throws `std::invalid_argument` whose message starts with the option's name. `validate_severity` follows it.
- `src/geometry/measure.h:14-45` and `src/geometry/measure.cpp:7-24,46-82`: `PEPTIDE_BOND_CUTOFF`, the `Vec3` helpers in an anonymous namespace, `torsion_degrees` (IUPAC sign, range (-180, 180]) and `peptide_successor`. The new geometry functions sit beside them and reuse the helpers.
- `src/data/engh_huber_2001.h:14-26,61-72`: the generated `ResidueBond` rows and `residue_bonds()`, the source of the expected heavy atoms.
- `include/oehealth/suite.h:39-41` and `src/suite.cpp:63-73`: `make_protein_geometry_suite`, which `make_protein_health_suite` mirrors.
- `include/oehealth/oehealth.h:9-18`, `CMakeLists.txt:62-78` and `tests/cpp/CMakeLists.txt:11-24`: the registration lists, all in alphabetical order.
- `CMakeLists.txt:105-107`: the library compiles with `NOGDI` on Windows, so library sources may name `Severity::ERROR`.
- `tests/cpp/test_helpers.h:15-90`: test helpers (`read_crambin`, `find_atom`, `add_atom`, `coords`, `set_coords`, `metric`) as inline functions in `OEHEALTH::test`.
- `tests/cpp/test_ramachandran.cpp:45-49,127-168`: test shape: a name test, an edit of one crambin residue that produces exactly one finding with every field checked, and a NOT_APPLICABLE test.
- `tests/cpp/test_assessments_geometry.cpp:178-186`: a threshold boundary tested on an `OEMol(OEMCMolType::DoubleCartesian)` built with `add_atom`.
- `tests/cpp/test_result.cpp:52-61`: tests of a validation helper with `EXPECT_THROW(..., std::invalid_argument)`.
- `tests/cpp/test_protein_suite.cpp:17-51`: suite tests: child names in order, a crambin run, and an empty molecule.
- `swig/oehealth.i:391-397`, `swig/oehealth.i:422-429` and `swig/oehealth.i:444-452`: the `%shared_ptr` lines, `OEHEALTH_RETURN_COPY` for options returned by value, and the `%include` lines.
- `python/oehealth/__init__.py:559-619`: the extension import list and `__all__`, both alphabetical (uppercase names first, then lowercase).
- `tests/python/test_oehealth.py:67-108` and `tests/python/conftest.py:12-20`: Python options tests (owning copies, `ValueError`) and the `crambin` fixture.
- `README.md:9-11`, `README.md:133-137` and `README.md:183`: the paragraphs Task 8 extends.
- Scaling measurement: none committed. The first round's scaling check (`docs/hyperpowers/decisions/2026-11-18-ramachandran-analysis-starts-from-each-residue-s-ca-atom.md`) timed crambin copies of about 20,000 residues; Task 8 repeats that with a scratch script.

## How to run things

Run every command from the repository root (the worktree root when working in one).

- Configure once per build directory: `cmake --preset debug`, which builds into `build/debug`. The preset is defined in the ignored `CMakeUserPresets.json`, which holds this machine's OpenEye and Python paths; in a fresh worktree, copy that file from the main checkout first. A new build directory downloads cmake-openeye, GoogleTest and nlohmann/json from GitHub.
- Build: `cmake --build build/debug -j8`. `OEHEALTH_BUILD_PYTHON` is on by default, so this also builds the SWIG module into `python/oehealth/` (ignored by git).
- One C++ test group: `./build/debug/tests/cpp/oehealth_tests --gtest_filter='MissingAtomAssessment.*'`. All C++ tests: `ctest --test-dir build/debug --output-on-failure`. There are 94 before Task 1.
- Python commands run the interpreter the build was configured with (it has the OpenEye toolkits and pytest; there is no `python` on `PATH`). Each Bash call starts a fresh shell, so every command reads it from the CMake cache in place: `"$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`.
- Python tests: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python -q`. Before Task 8 this reports 63 passed and 1 skipped.
- clang-format: `clang-format --dry-run --Werror <files>`; `clang-format -i <files>` fixes them.
- clang-tidy: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" <.cpp files>`. Pass the file names directly. A clean run prints nothing, or only "N warnings generated" lines.
- Python lint: `ruff check .`, `ruff format --check scripts tests/python`, and `mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`.

## Design notes beyond the spec

These are plan-level choices. None of them changes a spec decision.

1. `MissingAtomAssessment` and `ChainBreakAssessment` reject a `finding_severity` other than INFO, WARNING or ERROR with `std::invalid_argument`, through a new `validate_severity` in `src/common.h`. Python passes enum values as plain integers, so `options.finding_severity = 7` would otherwise reach C++ and serialize as "UNKNOWN".
2. The new geometry functions go in `src/geometry/measure.{h,cpp}`: `torsion_degrees` on four points (the atom overload now calls it, with the same arithmetic), `point_distance`, `place_atom` (the spec's `place`), and `chiral_volume`. The ideal C-beta has its own private file, `src/geometry/ideal_cbeta.{h,cpp}`, so a test can put a CB exactly 0.25 A from it.
3. `chain_breaks` compares the C-N distance with `PEPTIDE_BOND_CUTOFF` without `THRESHOLD_TOLERANCE`, exactly as `peptide_successor` does, so no pair is both linked and broken. `peptide_omega` and `cbeta_deviation` use `THRESHOLD_TOLERANCE` for their inclusive limits (twisted includes 30 and 150 degrees; a deviation of 0.25 A is an outlier), as the other checks' inclusive thresholds do.
4. Expected-atom order follows the table's row order, which puts CA first and O and N last (LYS: CA, CB, C, CG, CD, CE, NZ, O, N). Messages list missing names in that order, for example "A THR 1 missing CG2, OG1" and "A TYR 44 missing CD1, CE1, CD2, CE2, CZ, OH".
5. Each new check reports every count metric in a NOT_APPLICABLE result too, at 0, as the spec's common rules require. (`ramachandran` reports only `n_assessed` there.)
6. The MolProbity comparison runs `cbeta_deviation` with `warning_deviation = 1e-9`, which turns every assessed residue into a finding and exposes each deviation and dihedral through the public API.
7. Test edits use residues that can be changed without disturbing a disulfide ring: the TYR 44 - ALA 45 peptide for omega edits (the Ramachandran test edits residue 44 for the same reason), CYS 40 - PRO 41 for cis-proline, ALA 45 for CB edits and the MSE rename.
8. The SWIG wrapping and Python re-exports of all five assessments are one task (Task 8), after the suite, so Tasks 2 to 6 are C++ only.
9. Scaling: a prototype of this plan timed each check at about 0.04 s for 1,978 residues and 0.43 to 0.47 s for 20,010 (debug build, best of three runs), a ratio of 11.7 to 12.1.

---

### Task 1: Geometry, expected-atom and validation helpers

**Risk tier:** standard (new geometry functions and a new data helper across several files)

**Depends on:** none

**Files:**
- Modify: `src/geometry/measure.h:32-35` (add declarations after `torsion_degrees`)
- Modify: `src/geometry/measure.cpp:46-59` (atom `torsion_degrees` delegates; add new functions after it)
- Create: `src/geometry/expected_atoms.h`, `src/geometry/expected_atoms.cpp`
- Modify: `src/common.h:62`, `src/common.cpp:123` (`validate_severity`)
- Modify: `CMakeLists.txt:72-73` (register `src/geometry/expected_atoms.cpp`)
- Modify: `tests/cpp/test_helpers.h:70` (four helpers after `set_coords`)
- Create: `tests/cpp/test_measure.cpp`, `tests/cpp/test_expected_atoms.cpp`
- Modify: `tests/cpp/test_result.cpp:61` (a `ValidateSeverity` test)
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `OEHEALTH::data::residue_bonds()` and `data::ResidueBond{residue, atom1, atom2, variant, ideal, sigma}` from `src/data/engh_huber_2001.h`; `geometry::coordinates(const OEChem::OEMolBase&, const OEChem::OEAtomBase*)`.
- Produces, in `namespace OEHEALTH::geometry` (`src/geometry/measure.h`):
  - `double torsion_degrees(const std::array<double, 3>& a, const std::array<double, 3>& b, const std::array<double, 3>& c, const std::array<double, 3>& d);`
  - `double point_distance(const std::array<double, 3>& a, const std::array<double, 3>& b);`
  - `std::array<double, 3> place_atom(const std::array<double, 3>& a, const std::array<double, 3>& b, const std::array<double, 3>& c, double bond, double angle, double torsion);` (angles in degrees)
  - `double chiral_volume(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* center, const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c);`
- Produces, in `namespace OEHEALTH::geometry` (`src/geometry/expected_atoms.h`): `const std::vector<std::string>& expected_heavy_atoms(const std::string& residue_name);` (empty for a non-standard name).
- Produces, in `namespace OEHEALTH` (`src/common.h`): `void validate_severity(const std::string& what, Severity severity);`
- Produces, in `namespace OEHEALTH::test` (`tests/cpp/test_helpers.h`): `void delete_atom(OEChem::OEMolBase& mol, int residue_number, const std::string& name);`, `void rename_residue(OEChem::OEMolBase& mol, int residue_number, const std::string& name);`, `std::array<double, 3> mirrored_cbeta(const OEChem::OEMolBase& mol, int residue_number);`, `OEChem::OEAtomBase* add_alternate_cbeta(OEChem::OEMolBase& mol, int residue_number, const std::array<double, 3>& xyz);`

**Mirror:** `src/geometry/measure.cpp:46-59` for the vector arithmetic; `src/common.cpp:112-123` for the validation helper; `tests/cpp/test_result.cpp:52-61` for its test.

- [ ] **Step 1: Write the failing tests**

Add these four helpers to `tests/cpp/test_helpers.h`, after `set_coords` and before `metric`:

```cpp
/// Delete an atom found by residue number and trimmed name; throws if there is none.
inline void delete_atom(OEChem::OEMolBase& mol, int residue_number, const std::string& name) {
    OEChem::OEAtomBase* atom = find_atom(mol, residue_number, name);
    if (atom == nullptr) {
        throw std::runtime_error("no atom " + name + " in residue " +
                                 std::to_string(residue_number));
    }
    mol.DeleteAtom(atom);
}

/// Give every atom of one residue a new residue name, e.g. MSE to make it non-standard.
inline void rename_residue(OEChem::OEMolBase& mol, int residue_number, const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        if (residue.GetResidueNumber() == residue_number) {
            residue.SetName(name.c_str());
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

/// Return CB of a residue reflected through the plane of its N, CA, and C atoms.
///
/// The reflection inverts the CA chirality, turning an L residue into a D one.
inline std::array<double, 3> mirrored_cbeta(const OEChem::OEMolBase& mol, int residue_number) {
    const auto n = coords(mol, find_atom(mol, residue_number, "N"));
    const auto ca = coords(mol, find_atom(mol, residue_number, "CA"));
    const auto c = coords(mol, find_atom(mol, residue_number, "C"));
    const auto cb = coords(mol, find_atom(mol, residue_number, "CB"));
    const std::array<double, 3> u{n[0] - ca[0], n[1] - ca[1], n[2] - ca[2]};
    const std::array<double, 3> v{c[0] - ca[0], c[1] - ca[1], c[2] - ca[2]};
    std::array<double, 3> normal{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                                 u[0] * v[1] - u[1] * v[0]};
    const double length =
        std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
    for (double& component : normal) {
        component /= length;
    }
    const double height =
        (cb[0] - ca[0]) * normal[0] + (cb[1] - ca[1]) * normal[1] + (cb[2] - ca[2]) * normal[2];
    return {cb[0] - 2.0 * height * normal[0], cb[1] - 2.0 * height * normal[1],
            cb[2] - 2.0 * height * normal[2]};
}

/// Add a second CB to a residue, after its atoms, as alternate location B at xyz.
///
/// The first CB becomes alternate location A, as a PDB reader would leave it.
inline OEChem::OEAtomBase* add_alternate_cbeta(OEChem::OEMolBase& mol, int residue_number,
                                               const std::array<double, 3>& xyz) {
    OEChem::OEAtomBase* first = find_atom(mol, residue_number, "CB");
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(first);
    residue.SetAlternateLocation('A');
    OEChem::OEAtomSetResidue(first, residue);
    OEChem::OEAtomBase* second = mol.NewAtom(OEChem::OEElemNo::C);
    second->SetName(first->GetName());
    residue.SetAlternateLocation('B');
    OEChem::OEAtomSetResidue(second, residue);
    set_coords(mol, second, xyz);
    return second;
}
```

Create `tests/cpp/test_measure.cpp`:

```cpp
#include <gtest/gtest.h>

#include "geometry/measure.h"
#include "test_helpers.h"

#include <array>
#include <cmath>

namespace OEHEALTH::test {

namespace {

using Point = std::array<double, 3>;

constexpr double DEGREES_PER_RADIAN = 180.0 / 3.14159265358979323846;

double angle_at(const Point& a, const Point& vertex, const Point& c) {
    const Point u{a[0] - vertex[0], a[1] - vertex[1], a[2] - vertex[2]};
    const Point v{c[0] - vertex[0], c[1] - vertex[1], c[2] - vertex[2]};
    const double dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    return std::acos(dot / (std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) *
                            std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]))) *
           DEGREES_PER_RADIAN;
}

} // namespace

TEST(Measure, PointTorsionMatchesAtomTorsion) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const auto* c9 = find_atom(mol, 9, "C");
    const auto* n10 = find_atom(mol, 10, "N");
    const auto* ca10 = find_atom(mol, 10, "CA");
    const auto* c10 = find_atom(mol, 10, "C");
    EXPECT_DOUBLE_EQ(geometry::torsion_degrees(
                         geometry::coordinates(mol, c9), geometry::coordinates(mol, n10),
                         geometry::coordinates(mol, ca10), geometry::coordinates(mol, c10)),
                     geometry::torsion_degrees(mol, c9, n10, ca10, c10));
}

TEST(Measure, PointDistance) {
    EXPECT_DOUBLE_EQ(geometry::point_distance({1.0, 2.0, 3.0}, {4.0, 6.0, 3.0}), 5.0);
}

TEST(Measure, PlacedAtomHasTheRequestedGeometry) {
    const Point a{0.3, -1.2, 0.8};
    const Point b{1.1, 0.4, -0.2};
    const Point c{2.4, 0.9, 0.5};
    for (const double torsion : {122.9, -122.6, 0.0, 180.0, 60.0}) {
        const Point d = geometry::place_atom(a, b, c, 1.536, 110.1, torsion);
        EXPECT_NEAR(geometry::point_distance(c, d), 1.536, 1e-12) << torsion;
        EXPECT_NEAR(angle_at(b, c, d), 110.1, 1e-9) << torsion;
        EXPECT_NEAR(std::fabs(geometry::torsion_degrees(a, b, c, d)), std::fabs(torsion), 1e-9)
            << torsion;
        if (std::fabs(torsion) > 1.0 && std::fabs(torsion) < 179.0) {
            EXPECT_NEAR(geometry::torsion_degrees(a, b, c, d), torsion, 1e-9) << torsion;
        }
    }
}

TEST(Measure, ChiralVolumeSign) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    const auto* center = add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, 0.0, 0.0, 0.0);
    const auto* x = add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, 2.0, 0.0, 0.0);
    const auto* y = add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 0.0, 1.5, 0.0);
    const auto* z = add_atom(mol, OEChem::OEElemNo::C, "CB", "ALA", 1, 0.0, 0.0, 0.5);
    EXPECT_DOUBLE_EQ(geometry::chiral_volume(mol, center, x, y, z), 1.5);
    EXPECT_DOUBLE_EQ(geometry::chiral_volume(mol, center, x, z, y), -1.5);
}

TEST(Measure, MirroredCbetaInvertsTheChiralVolume) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const auto* n = find_atom(mol, 45, "N");
    const auto* ca = find_atom(mol, 45, "CA");
    const auto* c = find_atom(mol, 45, "C");
    OEChem::OEAtomBase* cb = find_atom(mol, 45, "CB");
    const double before = geometry::chiral_volume(mol, ca, n, c, cb);
    EXPECT_GT(before, 2.0);
    set_coords(mol, cb, mirrored_cbeta(mol, 45));
    EXPECT_NEAR(geometry::chiral_volume(mol, ca, n, c, cb), -before, 1e-3);
}

} // namespace OEHEALTH::test
```

Create `tests/cpp/test_expected_atoms.cpp`:

```cpp
#include <gtest/gtest.h>

#include "geometry/expected_atoms.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

namespace OEHEALTH::test {

TEST(ExpectedAtoms, HeavyAtomCountsOfTheTwentyResidues) {
    const std::map<std::string, std::size_t> counts = {
        {"ALA", 5}, {"ARG", 11}, {"ASN", 8}, {"ASP", 8},  {"CYS", 6},  {"GLN", 9}, {"GLU", 9},
        {"GLY", 4}, {"HIS", 10}, {"ILE", 8}, {"LEU", 8},  {"LYS", 9},  {"MET", 8}, {"PHE", 11},
        {"PRO", 7}, {"SER", 6},  {"THR", 7}, {"TRP", 14}, {"TYR", 12}, {"VAL", 7}};
    for (const auto& [name, count] : counts) {
        EXPECT_EQ(geometry::expected_heavy_atoms(name).size(), count) << name;
    }
    EXPECT_TRUE(geometry::expected_heavy_atoms("MSE").empty());
    EXPECT_TRUE(geometry::expected_heavy_atoms("HOH").empty());
}

TEST(ExpectedAtoms, OrderOfFirstAppearanceWithoutOxt) {
    EXPECT_EQ(geometry::expected_heavy_atoms("LYS"),
              (std::vector<std::string>{"CA", "CB", "C", "CG", "CD", "CE", "NZ", "O", "N"}));
    EXPECT_EQ(
        geometry::expected_heavy_atoms("HIS"),
        (std::vector<std::string>{"CA", "CB", "C", "CG", "CD2", "NE2", "CE1", "ND1", "O", "N"}));
}

TEST(ExpectedAtoms, EveryCrambinResidueMatchesItsList) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 46U);
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        std::vector<std::string> names;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            // ASN 46 ends the chain with OXT, which the lists leave out.
            if (trimmed(atom->GetName()) != "OXT") {
                names.push_back(trimmed(atom->GetName()));
            }
        }
        std::vector<std::string> expected = geometry::expected_heavy_atoms(residue.name);
        std::sort(names.begin(), names.end());
        std::sort(expected.begin(), expected.end());
        EXPECT_EQ(names, expected) << residue.name << " " << residue.number;
    }
}

} // namespace OEHEALTH::test
```

In `tests/cpp/test_result.cpp`, add after the `ValidateThresholds.RejectsInvalidPairs` test:

```cpp
TEST(ValidateSeverity, AcceptsTheThreeSeveritiesOnly) {
    EXPECT_NO_THROW(validate_severity("x", Severity::INFO));
    EXPECT_NO_THROW(validate_severity("x", Severity::WARNING));
    EXPECT_NO_THROW(validate_severity("x", Severity::ERROR));
    EXPECT_THROW(validate_severity("x", static_cast<Severity>(3)), std::invalid_argument);
    EXPECT_THROW(validate_severity("x", static_cast<Severity>(-1)), std::invalid_argument);
}
```

In `tests/cpp/CMakeLists.txt`, add `test_expected_atoms.cpp` and `test_measure.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails: `'geometry/expected_atoms.h' file not found`, and no matching function for `place_atom`, `point_distance`, `chiral_volume`, `validate_severity` and the four-point `torsion_degrees`.

- [ ] **Step 3: Implement the helpers**

In `src/geometry/measure.h`, add after the atom `torsion_degrees` declaration (before `peptide_successor`):

```cpp
/// \brief Torsion through four points in degrees, in (-180, 180], IUPAC sign convention.
double torsion_degrees(const std::array<double, 3>& a, const std::array<double, 3>& b,
                       const std::array<double, 3>& c, const std::array<double, 3>& d);

/// \brief Distance between two points, in angstroms.
double point_distance(const std::array<double, 3>& a, const std::array<double, 3>& b);

/// \brief Place a point d from three reference points.
///
/// d is \p bond from c, the angle b-c-d is \p angle, and the torsion a-b-c-d
/// is \p torsion (degrees, the sign convention of torsion_degrees). The
/// construction is the one cctbx's cbetadev.py uses to build an ideal C-beta.
std::array<double, 3> place_atom(const std::array<double, 3>& a, const std::array<double, 3>& b,
                                 const std::array<double, 3>& c, double bond, double angle,
                                 double torsion);

/// \brief Signed volume (a - center) . [(b - center) x (c - center)], in cubic angstroms.
double chiral_volume(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* center,
                     const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b,
                     const OEChem::OEAtomBase* c);
```

In `src/geometry/measure.cpp`, replace the atom `torsion_degrees` definition (lines 46-59) with the following, which keeps `peptide_successor` and everything after it unchanged:

```cpp
double torsion_degrees(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* a,
                       const OEChem::OEAtomBase* b, const OEChem::OEAtomBase* c,
                       const OEChem::OEAtomBase* d) {
    return torsion_degrees(coordinates(mol, a), coordinates(mol, b), coordinates(mol, c),
                           coordinates(mol, d));
}

double torsion_degrees(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    const Vec3 b1 = subtract(b, a);
    const Vec3 b2 = subtract(c, b);
    const Vec3 b3 = subtract(d, c);
    const double y = norm(b2) * dot(b1, cross(b2, b3));
    const double x = dot(cross(b1, b2), cross(b2, b3));
    const double degrees = std::atan2(y, x) * RADIANS_TO_DEGREES;
    // atan2 returns -pi for y == -0.0 and x < 0 (planar trans); the range is (-180, 180].
    return degrees <= -180.0 ? 180.0 : degrees;
}

double point_distance(const Vec3& a, const Vec3& b) { return norm(subtract(a, b)); }

Vec3 place_atom(const Vec3& a, const Vec3& b, const Vec3& c, double bond, double angle,
                double torsion) {
    const Vec3 bc = subtract(c, b);
    const double bc_length = norm(bc);
    const Vec3 u{bc[0] / bc_length, bc[1] / bc_length, bc[2] / bc_length};
    const Vec3 normal = cross(subtract(b, a), u);
    const double normal_length = norm(normal);
    const Vec3 n{normal[0] / normal_length, normal[1] / normal_length, normal[2] / normal_length};
    const Vec3 m = cross(n, u);
    const double theta = angle / RADIANS_TO_DEGREES;
    const double phi = torsion / RADIANS_TO_DEGREES;
    const double along = -std::cos(theta);
    const double across_m = std::sin(theta) * std::cos(phi);
    const double across_n = std::sin(theta) * std::sin(phi);
    Vec3 d{};
    for (std::size_t k = 0; k < 3; ++k) {
        d[k] = c[k] + bond * (along * u[k] + across_m * m[k] + across_n * n[k]);
    }
    return d;
}

double chiral_volume(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* center,
                     const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b,
                     const OEChem::OEAtomBase* c) {
    const Vec3 origin = coordinates(mol, center);
    return dot(subtract(coordinates(mol, a), origin),
               cross(subtract(coordinates(mol, b), origin), subtract(coordinates(mol, c), origin)));
}
```

Create `src/geometry/expected_atoms.h`:

```cpp
#ifndef OEHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H
#define OEHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H

#include <string>
#include <vector>

namespace OEHEALTH::geometry {

/// \brief The heavy atoms a standard amino-acid residue should have, without OXT.
///
/// The names are those in the residue's rows of the generated Engh & Huber
/// bond table, in order of first appearance (row order, then atom1 before
/// atom2). Rows of a named variant count only for the residue's first variant
/// in the table, so the HIS tautomers share one list. The lists are built once.
///
/// \returns An empty list for a name that is not one of the 20 standard residues.
const std::vector<std::string>& expected_heavy_atoms(const std::string& residue_name);

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_EXPECTED_ATOMS_H
```

Create `src/geometry/expected_atoms.cpp`:

```cpp
#include "geometry/expected_atoms.h"

#include "data/engh_huber_2001.h"

#include <algorithm>
#include <map>
#include <string>

namespace OEHEALTH::geometry {

namespace {

using AtomLists = std::map<std::string, std::vector<std::string>>;

AtomLists build_atom_lists() {
    AtomLists lists;
    std::map<std::string, std::string> first_variant;
    for (const data::ResidueBond& row : data::residue_bonds()) {
        const std::string residue = row.residue;
        const std::string variant = row.variant;
        if (variant != ".") {
            const auto inserted = first_variant.emplace(residue, variant);
            if (inserted.first->second != variant) {
                continue;
            }
        }
        std::vector<std::string>& names = lists[residue];
        for (const char* atom : {row.atom1, row.atom2}) {
            const std::string name = atom;
            if (name != "OXT" && std::find(names.begin(), names.end(), name) == names.end()) {
                names.push_back(name);
            }
        }
    }
    return lists;
}

} // namespace

const std::vector<std::string>& expected_heavy_atoms(const std::string& residue_name) {
    static const AtomLists LISTS = build_atom_lists();
    static const std::vector<std::string> NONE;
    const auto found = LISTS.find(residue_name);
    return found == LISTS.end() ? NONE : found->second;
}

} // namespace OEHEALTH::geometry
```

In `src/common.h`, add after the `validate_thresholds` declaration:

```cpp
/// \brief Throw std::invalid_argument unless a severity is INFO, WARNING, or ERROR.
///
/// Python passes enum values as plain integers, so any integer can reach an
/// options struct. ``what`` names the option in the exception message.
void validate_severity(const std::string& what, Severity severity);
```

In `src/common.cpp`, add after `validate_thresholds`, before the closing `} // namespace OEHEALTH`:

```cpp
void validate_severity(const std::string& what, Severity severity) {
    if (severity != Severity::INFO && severity != Severity::WARNING &&
        severity != Severity::ERROR) {
        throw std::invalid_argument(what + " must be INFO, WARNING, or ERROR");
    }
}
```

In `CMakeLists.txt`, add `src/geometry/expected_atoms.cpp` to `OEHEALTH_SOURCES` in alphabetical position (after `src/data/engh_huber_2001.cpp`).

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='Measure.*:ExpectedAtoms.*:ValidateSeverity.*'`
Expected: `[  PASSED  ] 12 tests.` (the three existing `Measure` tests in `test_targets.cpp` and nine new ones).

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: `100% tests passed out of 103`.

Run: `clang-format --dry-run --Werror src/geometry/measure.h src/geometry/measure.cpp src/geometry/expected_atoms.h src/geometry/expected_atoms.cpp src/common.h src/common.cpp tests/cpp/test_helpers.h tests/cpp/test_measure.cpp tests/cpp/test_expected_atoms.cpp tests/cpp/test_result.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/geometry/measure.cpp src/geometry/expected_atoms.cpp src/common.cpp tests/cpp/test_measure.cpp tests/cpp/test_expected_atoms.cpp tests/cpp/test_result.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add src/geometry/measure.h src/geometry/measure.cpp src/geometry/expected_atoms.h src/geometry/expected_atoms.cpp src/common.h src/common.cpp CMakeLists.txt tests/cpp/test_helpers.h tests/cpp/test_measure.cpp tests/cpp/test_expected_atoms.cpp tests/cpp/test_result.cpp tests/cpp/CMakeLists.txt
git commit -m "Add geometry, expected-atom and severity helpers for the health checks"
```

---

### Task 2: The `missing_atoms` assessment

**Risk tier:** standard (a new public assessment across header, source, registration and tests)

**Depends on:** Task 1

**Files:**
- Create: `include/oehealth/assessments/missing_atoms.h`, `src/assessments/missing_atoms.cpp`
- Modify: `CMakeLists.txt:62-78`, `include/oehealth/oehealth.h:9-18`
- Create: `tests/cpp/test_missing_atoms.cpp`
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `geometry::expected_heavy_atoms`, `validate_severity` (Task 1); `trimmed_atom_name`, `make_atom_ref`, `residue_label`, `status_from_findings` (`src/common.h`); test helpers `delete_atom`, `rename_residue` (Task 1).
- Produces, in `namespace OEHEALTH`: `struct MissingAtomOptions { Severity finding_severity = Severity::WARNING; };` and `class MissingAtomAssessment : public Assessment` with `explicit MissingAtomAssessment(const MissingAtomOptions& options = MissingAtomOptions());`, `const MissingAtomOptions& GetOptions() const;`, `GetName()` returning `"missing_atoms"`. Finding code `"missing_atoms"`; metrics `n_residues_checked`, `n_residues_incomplete`, `n_atoms_missing`.

**Mirror:** `include/oehealth/assessments/clashes.h:8-47` (options and constructor), `src/assessments/ramachandran.cpp:26-96` (Assess), `tests/cpp/test_ramachandran.cpp:127-168` (tests).

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_missing_atoms.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/assessments/missing_atoms.h"
#include "test_helpers.h"

#include <oebio.h>

#include <stdexcept>

namespace OEHEALTH::test {

TEST(MissingAtomAssessment, DefaultsAndName) {
    const MissingAtomAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "missing_atoms");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports heavy atoms missing from standard amino-acid residues.");
    EXPECT_EQ(assessment.GetOptions().finding_severity, Severity::WARNING);
}

TEST(MissingAtomAssessment, RejectsAnInvalidSeverity) {
    MissingAtomOptions options;
    options.finding_severity = static_cast<Severity>(7);
    EXPECT_THROW(MissingAtomAssessment{options}, std::invalid_argument);
}

TEST(MissingAtomAssessment, CrambinIsComplete) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 3U);
    EXPECT_EQ(result.metrics[0].name, "n_residues_checked");
    EXPECT_EQ(result.metrics[1].name, "n_residues_incomplete");
    EXPECT_EQ(result.metrics[2].name, "n_atoms_missing");
    EXPECT_EQ(metric(result, "n_residues_checked"), 46.0);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 0.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 0.0);
}

TEST(MissingAtomAssessment, DeletedSideChainGivesOneFinding) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // Residue 44 is TYR; remove its ring beyond CG.
    for (const char* name : {"CD1", "CD2", "CE1", "CE2", "CZ", "OH"}) {
        delete_atom(mol, 44, name);
    }
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "missing_atoms");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.message, "A TYR 44 missing CD1, CE1, CD2, CE2, CZ, OH");
    ASSERT_EQ(finding.atoms.size(), 1U);
    EXPECT_EQ(finding.atoms[0].residue_number, 44);
    EXPECT_EQ(finding.observed, 6.0);
    EXPECT_EQ(finding.expected, 12.0);
    EXPECT_EQ(finding.deviation, 6.0);
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 1.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 6.0);

    MissingAtomOptions options;
    options.finding_severity = Severity::INFO;
    const AssessmentResult listed = MissingAtomAssessment(options).Run(mol);
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
    EXPECT_EQ(listed.status, Status::PASS);
}

TEST(MissingAtomAssessment, HydrogensAndUnknownNamesAreIgnored) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    ASSERT_TRUE(OEBio::OEPlaceHydrogens(mol));
    // An extra carbon with a name ALA does not have, in residue 45 itself.
    OEChem::OEAtomBase* extra = mol.NewAtom(OEChem::OEElemNo::C);
    extra->SetName("CX");
    OEChem::OEAtomSetResidue(extra, OEChem::OEAtomGetResidue(find_atom(mol, 45, "CA")));
    set_coords(mol, extra, {30.0, 30.0, 30.0});
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(result.status, Status::PASS);
}

TEST(MissingAtomAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = MissingAtomAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_residues_checked"), 45.0);
    EXPECT_TRUE(result.findings.empty());
}

TEST(MissingAtomAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = MissingAtomAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_residues_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_residues_incomplete"), 0.0);
    EXPECT_EQ(metric(result, "n_atoms_missing"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `test_missing_atoms.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails with `'oehealth/assessments/missing_atoms.h' file not found`.

- [ ] **Step 3: Implement the assessment**

Create `include/oehealth/assessments/missing_atoms.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H
#define OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for MissingAtomAssessment.
struct MissingAtomOptions {
    /// Severity of each finding. WARNING suits screening a structure before
    /// use; INFO lists missing atoms without changing the status, for
    /// validating a model.
    Severity finding_severity = Severity::WARNING;
};

/// \brief Reports heavy atoms missing from standard amino-acid residues.
///
/// A residue's expected heavy atoms are the atom names of its Engh & Huber
/// (2001) bond targets, without OXT. Each residue with any of them absent
/// gives one finding, code "missing_atoms", naming the absent atoms; observed,
/// expected, and deviation hold the counts present, expected, and missing.
/// Hydrogens, atoms with atomic number 0, and unrecognized names are ignored.
class MissingAtomAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if finding_severity is not INFO, WARNING, or ERROR.
    explicit MissingAtomAssessment(const MissingAtomOptions& options = MissingAtomOptions());

    const MissingAtomOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    MissingAtomOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_MISSING_ATOMS_H
```

Create `src/assessments/missing_atoms.cpp`:

```cpp
#include "oehealth/assessments/missing_atoms.h"

#include "common.h"
#include "geometry/expected_atoms.h"

#include <algorithm>
#include <utility>

namespace OEHEALTH {

MissingAtomAssessment::MissingAtomAssessment(const MissingAtomOptions& options)
    : options_(options) {
    validate_severity("missing_atoms finding_severity", options_.finding_severity);
}

const MissingAtomOptions& MissingAtomAssessment::GetOptions() const { return options_; }

std::string MissingAtomAssessment::GetName() const { return "missing_atoms"; }

std::string MissingAtomAssessment::GetDescription() const {
    return "Reports heavy atoms missing from standard amino-acid residues.";
}

AssessmentResult MissingAtomAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    std::size_t n_checked = 0;
    std::size_t n_incomplete = 0;
    std::size_t n_missing = 0;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        ++n_checked;
        std::vector<std::string> present;
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            if (atom->GetAtomicNum() > 1) {
                present.push_back(trimmed_atom_name(atom));
            }
        }
        const std::vector<std::string>& expected = geometry::expected_heavy_atoms(residue.name);
        std::vector<std::string> missing;
        for (const std::string& name : expected) {
            if (std::find(present.begin(), present.end(), name) == present.end()) {
                missing.push_back(name);
            }
        }
        if (missing.empty()) {
            continue;
        }
        ++n_incomplete;
        n_missing += missing.size();

        Finding finding;
        finding.code = "missing_atoms";
        finding.severity = options_.finding_severity;
        const AtomRef first = make_atom_ref(residue.atoms.front());
        finding.atoms.push_back(first);
        finding.observed = static_cast<double>(expected.size() - missing.size());
        finding.expected = static_cast<double>(expected.size());
        finding.deviation = static_cast<double>(missing.size());
        std::string names;
        for (const std::string& name : missing) {
            names += (names.empty() ? "" : ", ") + name;
        }
        finding.message = residue_label(first) + " missing " + names;
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_residues_checked", static_cast<double>(n_checked)},
        {"n_residues_incomplete", static_cast<double>(n_incomplete)},
        {"n_atoms_missing", static_cast<double>(n_missing)},
    };
    if (n_checked == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues to check";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `src/assessments/missing_atoms.cpp` to `OEHEALTH_SOURCES`, and in `include/oehealth/oehealth.h` add `#include "oehealth/assessments/missing_atoms.h"`, each in alphabetical position.

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='MissingAtomAssessment.*'`
Expected: `[  PASSED  ] 7 tests.`

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every test passes (110 when Tasks 1 and 2 are the only ones in).

Run: `clang-format --dry-run --Werror include/oehealth/assessments/missing_atoms.h src/assessments/missing_atoms.cpp include/oehealth/oehealth.h tests/cpp/test_missing_atoms.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/missing_atoms.cpp tests/cpp/test_missing_atoms.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add include/oehealth/assessments/missing_atoms.h src/assessments/missing_atoms.cpp CMakeLists.txt include/oehealth/oehealth.h tests/cpp/test_missing_atoms.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the missing_atoms assessment"
```

---

### Task 3: The `chain_breaks` assessment

**Risk tier:** standard (a new public assessment across header, source, registration and tests)

**Depends on:** Task 1, Task 2

**Files:**
- Create: `include/oehealth/assessments/chain_breaks.h`, `src/assessments/chain_breaks.cpp`
- Modify: `CMakeLists.txt:62-78`, `include/oehealth/oehealth.h:9-18`
- Create: `tests/cpp/test_chain_breaks.cpp`
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `validate_severity` (Task 1); `geometry::distance`, `geometry::PEPTIDE_BOND_CUTOFF` (`src/geometry/measure.h`); `make_atom_ref`, `atom_path`, `format_fixed`, `status_from_findings`; `MissingAtomAssessment` (Task 2, used by one test to show the missing N is reported once); test helpers `delete_atom`, `rename_residue` (Task 1).
- Produces, in `namespace OEHEALTH`: `struct ChainBreakOptions { Severity finding_severity = Severity::WARNING; };` and `class ChainBreakAssessment : public Assessment` with `explicit ChainBreakAssessment(const ChainBreakOptions& options = ChainBreakOptions());`, `const ChainBreakOptions& GetOptions() const;`, `GetName()` returning `"chain_breaks"`. Finding code `"chain_break"`; metrics `n_links_checked`, `n_breaks`.

**Mirror:** `src/geometry/measure.cpp:61-82` (`peptide_successor`, whose pair rule this check shares), `src/assessments/ramachandran.cpp:26-96`.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_chain_breaks.cpp`:

```cpp
#include <gtest/gtest.h>

#include "common.h"
#include "geometry/measure.h"
#include "oehealth/assessments/chain_breaks.h"
#include "oehealth/assessments/missing_atoms.h"
#include "test_helpers.h"

#include <array>
#include <stdexcept>
#include <string>

namespace OEHEALTH::test {

namespace {

/// Apply a change to every atom whose residue number is at least first_number.
template <typename Change>
void for_residues_from(OEChem::OEMolBase& mol, int first_number, Change change) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() >= first_number) {
            change(atom);
        }
    }
}

void shift_residues_from(OEChem::OEMolBase& mol, int first_number, double dx) {
    for_residues_from(mol, first_number, [&mol, dx](OEChem::OEAtomBase* atom) {
        std::array<double, 3> xyz = coords(mol, atom);
        xyz[0] += dx;
        set_coords(mol, atom, xyz);
    });
}

} // namespace

TEST(ChainBreakAssessment, DefaultsAndName) {
    const ChainBreakAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "chain_breaks");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports consecutive standard amino-acid residues of a chain whose C and N atoms "
              "are not linked.");
    EXPECT_EQ(assessment.GetOptions().finding_severity, Severity::WARNING);
}

TEST(ChainBreakAssessment, RejectsAnInvalidSeverity) {
    ChainBreakOptions options;
    options.finding_severity = static_cast<Severity>(-1);
    EXPECT_THROW(ChainBreakAssessment{options}, std::invalid_argument);
}

TEST(ChainBreakAssessment, CrambinHasNoBreaks) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 2U);
    EXPECT_EQ(result.metrics[0].name, "n_links_checked");
    EXPECT_EQ(result.metrics[1].name, "n_breaks");
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}

TEST(ChainBreakAssessment, MovedResiduesGiveOneBreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    shift_residues_from(mol, 21, 10.0);
    const double gap = geometry::distance(mol, find_atom(mol, 20, "C"), find_atom(mol, 21, "N"));
    ASSERT_GT(gap, 2.5);
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "chain_break");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].residue_number, 20);
    EXPECT_EQ(finding.atoms[0].atom_name, "C");
    EXPECT_EQ(finding.atoms[1].residue_number, 21);
    EXPECT_EQ(finding.atoms[1].atom_name, "N");
    EXPECT_NEAR(finding.observed, gap, 1e-5);
    EXPECT_EQ(finding.message, "A GLY 20 C-A THR 21 N " + format_fixed(finding.observed, 3) +
                                   " A apart (chain break)");
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
    EXPECT_EQ(metric(result, "n_breaks"), 1.0);

    ChainBreakOptions options;
    options.finding_severity = Severity::INFO;
    const AssessmentResult listed = ChainBreakAssessment(options).Run(mol);
    ASSERT_EQ(listed.findings.size(), 1U);
    EXPECT_EQ(listed.findings[0].severity, Severity::INFO);
    EXPECT_EQ(listed.status, Status::PASS);
}

TEST(ChainBreakAssessment, ResiduesOfAnotherChainAreNotChecked) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    shift_residues_from(mol, 21, 10.0);
    for_residues_from(mol, 21, [](OEChem::OEAtomBase* atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        residue.SetExtChainID("B");
        OEChem::OEAtomSetResidue(atom, residue);
    });
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 44.0);
}

TEST(ChainBreakAssessment, MissingNitrogenIsNotABreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    delete_atom(mol, 21, "N");
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 44.0);
    // The absent atom is reported once, by missing_atoms.
    const AssessmentResult missing = MissingAtomAssessment().Run(mol);
    ASSERT_EQ(missing.findings.size(), 1U);
    EXPECT_EQ(missing.findings[0].message, "A THR 21 missing N");
}

TEST(ChainBreakAssessment, NumberingGapAloneIsNotABreak) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    for_residues_from(mol, 21, [](OEChem::OEAtomBase* atom) {
        OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
        residue.SetResidueNumber(residue.GetResidueNumber() + 100);
        OEChem::OEAtomSetResidue(atom, residue);
    });
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 45.0);
}

TEST(ChainBreakAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = ChainBreakAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_links_checked"), 43.0);
}

TEST(ChainBreakAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = ChainBreakAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_links_checked"), 0.0);
    EXPECT_EQ(metric(result, "n_breaks"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `test_chain_breaks.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails with `'oehealth/assessments/chain_breaks.h' file not found`.

- [ ] **Step 3: Implement the assessment**

Create `include/oehealth/assessments/chain_breaks.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_CHAIN_BREAKS_H
#define OEHEALTH_ASSESSMENTS_CHAIN_BREAKS_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for ChainBreakAssessment.
struct ChainBreakOptions {
    /// Severity of each finding. WARNING suits screening a structure before
    /// use; INFO lists breaks without changing the status, for validating a
    /// model.
    Severity finding_severity = Severity::WARNING;
};

/// \brief Reports consecutive standard residues of a chain that are not linked.
///
/// Each pair of consecutive residue-table entries that are standard amino
/// acids with the same chain id, and whose C(i) and N(i+1) atoms are both
/// present, is checked. The pair is a break, code "chain_break", when the C-N
/// distance is at least 2.5 angstroms, the cutoff the geometry checks use to
/// decide that two residues are linked. Pairs with C(i) or N(i+1) missing are
/// not judged; MissingAtomAssessment reports the atom. A numbering gap alone
/// is not a break.
class ChainBreakAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if finding_severity is not INFO, WARNING, or ERROR.
    explicit ChainBreakAssessment(const ChainBreakOptions& options = ChainBreakOptions());

    const ChainBreakOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    ChainBreakOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_CHAIN_BREAKS_H
```

Create `src/assessments/chain_breaks.cpp`:

```cpp
#include "oehealth/assessments/chain_breaks.h"

#include "common.h"
#include "geometry/measure.h"

#include <utility>

namespace OEHEALTH {

ChainBreakAssessment::ChainBreakAssessment(const ChainBreakOptions& options) : options_(options) {
    validate_severity("chain_breaks finding_severity", options_.finding_severity);
}

const ChainBreakOptions& ChainBreakAssessment::GetOptions() const { return options_; }

std::string ChainBreakAssessment::GetName() const { return "chain_breaks"; }

std::string ChainBreakAssessment::GetDescription() const {
    return "Reports consecutive standard amino-acid residues of a chain whose C and N atoms are "
           "not linked.";
}

AssessmentResult ChainBreakAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const auto& residues = ctx.GetResidues();
    std::size_t n_checked = 0;
    std::size_t n_breaks = 0;
    for (std::size_t i = 0; i + 1 < residues.size(); ++i) {
        const ResidueInfo& first = residues[i];
        const ResidueInfo& second = residues[i + 1];
        if (!first.is_standard_amino_acid || !second.is_standard_amino_acid ||
            first.chain_id != second.chain_id) {
            continue;
        }
        const OEChem::OEAtomBase* carbon = first.FindAtom("C");
        const OEChem::OEAtomBase* nitrogen = second.FindAtom("N");
        if (carbon == nullptr || nitrogen == nullptr) {
            continue;
        }
        ++n_checked;
        const double gap = geometry::distance(ctx.GetMolecule(), carbon, nitrogen);
        // A plain comparison, without THRESHOLD_TOLERANCE, keeps this the exact
        // complement of peptide_successor, so no pair is both linked and broken.
        if (gap < geometry::PEPTIDE_BOND_CUTOFF) {
            continue;
        }
        ++n_breaks;
        Finding finding;
        finding.code = "chain_break";
        finding.severity = options_.finding_severity;
        finding.atoms = {make_atom_ref(carbon), make_atom_ref(nitrogen)};
        finding.observed = gap;
        finding.message =
            atom_path(finding.atoms) + " " + format_fixed(gap, 3) + " A apart (chain break)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_links_checked", static_cast<double>(n_checked)},
        {"n_breaks", static_cast<double>(n_breaks)},
    };
    if (n_checked == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no consecutive standard amino-acid residues with C and N atoms to check";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `src/assessments/chain_breaks.cpp` to `OEHEALTH_SOURCES`, and in `include/oehealth/oehealth.h` add `#include "oehealth/assessments/chain_breaks.h"`, each in alphabetical position.

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ChainBreakAssessment.*'`
Expected: `[  PASSED  ] 9 tests.`

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every test passes (119 when Tasks 1 to 3 are the only ones in).

Run: `clang-format --dry-run --Werror include/oehealth/assessments/chain_breaks.h src/assessments/chain_breaks.cpp include/oehealth/oehealth.h tests/cpp/test_chain_breaks.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/chain_breaks.cpp tests/cpp/test_chain_breaks.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add include/oehealth/assessments/chain_breaks.h src/assessments/chain_breaks.cpp CMakeLists.txt include/oehealth/oehealth.h tests/cpp/test_chain_breaks.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the chain_breaks assessment"
```

---

### Task 4: The `peptide_omega` assessment

**Risk tier:** standard (a new public assessment across header, source, registration and tests)

**Depends on:** Task 1

**Files:**
- Create: `include/oehealth/assessments/peptide_omega.h`, `src/assessments/peptide_omega.cpp`
- Modify: `CMakeLists.txt:62-78`, `include/oehealth/oehealth.h:9-18`
- Create: `tests/cpp/test_peptide_omega.cpp`
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `geometry::peptide_successor`, the atom `geometry::torsion_degrees` (`src/geometry/measure.h`); `meets_threshold`, `THRESHOLD_TOLERANCE`, `make_atom_ref`, `atom_path`, `format_fixed`, `status_from_findings`; test helpers `delete_atom`, `rename_residue` (Task 1).
- Produces, in `namespace OEHEALTH`: `class PeptideOmegaAssessment : public Assessment` with a default constructor and `GetName()` returning `"peptide_omega"`. Finding codes `"cis_proline"` (INFO), `"cis_peptide"` (WARNING), `"twisted_peptide"` (ERROR); metrics `n_peptides`, `n_cis_proline`, `n_cis_general`, `n_twisted`.

**Mirror:** `include/oehealth/assessments/ramachandran.h:8-21` (header without options), `src/assessments/ramachandran.cpp:26-96`, `tests/cpp/test_assessments_geometry.cpp:178-186` (double-precision boundary).

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_peptide_omega.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/assessments/peptide_omega.h"
#include "test_helpers.h"

#include <cmath>
#include <string>

namespace OEHEALTH::test {

namespace {

constexpr double PI = 3.14159265358979323846;

/// Build CA(1)-C(1)-N(2)-CA(2) of two residues with |omega| = omega_degrees, in double precision.
void make_peptide(OEChem::OEMol& mol, double omega_degrees, const std::string& second = "ALA") {
    const double omega = omega_degrees * PI / 180.0;
    add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, -0.5, 1.4, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, 0.0, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::N, "N", second, 2, 1.33, 0.0, 0.0);
    add_atom(mol, OEChem::OEElemNo::C, "CA", second, 2, 1.83, 1.4 * std::cos(omega),
             1.4 * std::sin(omega));
}

AssessmentResult omega_at(double omega_degrees) {
    OEChem::OEMol mol(OEChem::OEMCMolType::DoubleCartesian);
    make_peptide(mol, omega_degrees);
    return PeptideOmegaAssessment().Run(mol);
}

void set_omega(OEChem::OEMolBase& mol, int residue_i, double degrees) {
    ASSERT_TRUE(OEChem::OESetTorsion(mol, find_atom(mol, residue_i, "CA"),
                                     find_atom(mol, residue_i, "C"),
                                     find_atom(mol, residue_i + 1, "N"),
                                     find_atom(mol, residue_i + 1, "CA"), degrees * PI / 180.0));
}

} // namespace

TEST(PeptideOmegaAssessment, Name) {
    const PeptideOmegaAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "peptide_omega");
    EXPECT_EQ(assessment.GetDescription(),
              "Classifies peptide omega torsions as trans, cis, or twisted.");
}

TEST(PeptideOmegaAssessment, CrambinMatchesOmegalyze) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_EQ(result.metrics[0].name, "n_peptides");
    EXPECT_EQ(result.metrics[1].name, "n_cis_proline");
    EXPECT_EQ(result.metrics[2].name, "n_cis_general");
    EXPECT_EQ(result.metrics[3].name, "n_twisted");
    // molprobity.omegalyze (CCP4 9) reports 5 peptides before a proline and 40
    // others, none cis or twisted.
    EXPECT_EQ(metric(result, "n_peptides"), 45.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}

TEST(PeptideOmegaAssessment, CisNonProlinePeptideIsAWarning) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 44, 0.0); // TYR 44 - ALA 45
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "cis_peptide");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 4U);
    EXPECT_EQ(finding.atoms[0].atom_name, "CA");
    EXPECT_EQ(finding.atoms[1].atom_name, "C");
    EXPECT_EQ(finding.atoms[2].atom_name, "N");
    EXPECT_EQ(finding.atoms[3].atom_name, "CA");
    EXPECT_NEAR(finding.observed, 0.0, 0.01);
    EXPECT_EQ(finding.message.rfind("A TYR 44 CA-C-A ALA 45 N-CA omega ", 0), 0U)
        << finding.message;
    EXPECT_NE(finding.message.find(" deg (cis peptide)"), std::string::npos) << finding.message;
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_cis_general"), 1.0);
}

TEST(PeptideOmegaAssessment, CisProlineIsInformational) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 40, 0.0); // CYS 40 - PRO 41
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "cis_proline");
    EXPECT_EQ(result.findings[0].severity, Severity::INFO);
    EXPECT_NE(result.findings[0].message.find(" deg (cis proline)"), std::string::npos);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_EQ(metric(result, "n_cis_proline"), 1.0);
}

TEST(PeptideOmegaAssessment, TwistedPeptideIsAnError) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_omega(mol, 44, 90.0);
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "twisted_peptide");
    EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
    EXPECT_NEAR(result.findings[0].observed, 90.0, 0.01);
    EXPECT_EQ(result.findings[0].message,
              "A TYR 44 CA-C-A ALA 45 N-CA omega 90.0 deg (twisted peptide)");
    EXPECT_EQ(result.status, Status::FAIL);
    EXPECT_EQ(metric(result, "n_twisted"), 1.0);
}

TEST(PeptideOmegaAssessment, BoundariesBelongToTwisted) {
    const AssessmentResult at_30 = omega_at(30.0);
    ASSERT_EQ(at_30.findings.size(), 1U);
    EXPECT_EQ(at_30.findings[0].code, "twisted_peptide");
    EXPECT_NEAR(std::fabs(at_30.findings[0].observed), 30.0, 1e-9);

    const AssessmentResult under_30 = omega_at(29.999);
    ASSERT_EQ(under_30.findings.size(), 1U);
    EXPECT_EQ(under_30.findings[0].code, "cis_peptide");

    const AssessmentResult at_150 = omega_at(150.0);
    ASSERT_EQ(at_150.findings.size(), 1U);
    EXPECT_EQ(at_150.findings[0].code, "twisted_peptide");
    EXPECT_NEAR(std::fabs(at_150.findings[0].observed), 150.0, 1e-9);

    const AssessmentResult over_150 = omega_at(150.001);
    EXPECT_TRUE(over_150.findings.empty());
    EXPECT_EQ(metric(over_150, "n_peptides"), 1.0);
    EXPECT_EQ(over_150.status, Status::PASS);
}

TEST(PeptideOmegaAssessment, LinkWithoutCaIsNotCounted) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    delete_atom(mol, 45, "CA");
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    // Both peptides that involve residue 45 lose a torsion atom.
    EXPECT_EQ(metric(result, "n_peptides"), 43.0);
}

TEST(PeptideOmegaAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = PeptideOmegaAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_peptides"), 43.0);
}

TEST(PeptideOmegaAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = PeptideOmegaAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_peptides"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_proline"), 0.0);
    EXPECT_EQ(metric(result, "n_cis_general"), 0.0);
    EXPECT_EQ(metric(result, "n_twisted"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `test_peptide_omega.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails with `'oehealth/assessments/peptide_omega.h' file not found`.

- [ ] **Step 3: Implement the assessment**

Create `include/oehealth/assessments/peptide_omega.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H
#define OEHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Classifies peptide omega torsions as trans, cis, or twisted.
///
/// Omega is CA(i)-C(i)-N(j)-CA(j) for a residue i and its peptide successor
/// j, measured when both CA atoms are present. The classes follow MolProbity's
/// omegalyze: cis is -30 < omega < 30 degrees, trans is |omega| > 150, and
/// anything else is twisted. A cis peptide before a proline is an INFO
/// finding ("cis_proline"), any other cis peptide a WARNING ("cis_peptide"),
/// and a twisted peptide an ERROR ("twisted_peptide").
class PeptideOmegaAssessment : public Assessment {
public:
    PeptideOmegaAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_PEPTIDE_OMEGA_H
```

Create `src/assessments/peptide_omega.cpp`:

```cpp
#include "oehealth/assessments/peptide_omega.h"

#include "common.h"
#include "geometry/measure.h"

#include <cmath>
#include <utility>

namespace OEHEALTH {

namespace {

// Class limits from cctbx mmtbx/validation/omegalyze.py at commit
// 2855008840fbd4dffc0e3a583132aa1f5873598a.
constexpr double CIS_LIMIT = 30.0;
constexpr double TRANS_LIMIT = 150.0;

} // namespace

PeptideOmegaAssessment::PeptideOmegaAssessment() = default;

std::string PeptideOmegaAssessment::GetName() const { return "peptide_omega"; }

std::string PeptideOmegaAssessment::GetDescription() const {
    return "Classifies peptide omega torsions as trans, cis, or twisted.";
}

AssessmentResult PeptideOmegaAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const auto& residues = ctx.GetResidues();
    std::size_t n_peptides = 0;
    std::size_t n_cis_proline = 0;
    std::size_t n_cis_general = 0;
    std::size_t n_twisted = 0;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const auto j = geometry::peptide_successor(ctx, i);
        if (!j) {
            continue;
        }
        const ResidueInfo& first = residues[i];
        const ResidueInfo& second = residues[*j];
        const OEChem::OEAtomBase* alpha_i = first.FindAtom("CA");
        const OEChem::OEAtomBase* alpha_j = second.FindAtom("CA");
        if (alpha_i == nullptr || alpha_j == nullptr) {
            continue;
        }
        const OEChem::OEAtomBase* carbon = first.FindAtom("C");
        const OEChem::OEAtomBase* nitrogen = second.FindAtom("N");
        ++n_peptides;
        const double omega =
            geometry::torsion_degrees(ctx.GetMolecule(), alpha_i, carbon, nitrogen, alpha_j);
        const double magnitude = std::fabs(omega);
        // Twisted includes both limits, within THRESHOLD_TOLERANCE as the other
        // checks' inclusive thresholds do: cis is strictly under 30 degrees and
        // trans strictly over 150.
        Finding finding;
        const char* label = nullptr;
        if (!meets_threshold(magnitude, CIS_LIMIT)) {
            if (second.name == "PRO") {
                ++n_cis_proline;
                finding.code = "cis_proline";
                finding.severity = Severity::INFO;
                label = "cis proline";
            } else {
                ++n_cis_general;
                finding.code = "cis_peptide";
                finding.severity = Severity::WARNING;
                label = "cis peptide";
            }
        } else if (magnitude <= TRANS_LIMIT + THRESHOLD_TOLERANCE) {
            ++n_twisted;
            finding.code = "twisted_peptide";
            finding.severity = Severity::ERROR;
            label = "twisted peptide";
        } else {
            continue;
        }
        finding.atoms = {make_atom_ref(alpha_i), make_atom_ref(carbon), make_atom_ref(nitrogen),
                         make_atom_ref(alpha_j)};
        finding.observed = omega;
        finding.message =
            atom_path(finding.atoms) + " omega " + format_fixed(omega, 1) + " deg (" + label + ")";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_peptides", static_cast<double>(n_peptides)},
        {"n_cis_proline", static_cast<double>(n_cis_proline)},
        {"n_cis_general", static_cast<double>(n_cis_general)},
        {"n_twisted", static_cast<double>(n_twisted)},
    };
    if (n_peptides == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no linked standard amino-acid residues with CA atoms to measure";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `src/assessments/peptide_omega.cpp` to `OEHEALTH_SOURCES`, and in `include/oehealth/oehealth.h` add `#include "oehealth/assessments/peptide_omega.h"`, each in alphabetical position.

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='PeptideOmegaAssessment.*'`
Expected: `[  PASSED  ] 9 tests.`

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every test passes (128 when Tasks 1 to 4 are the only ones in).

Run: `clang-format --dry-run --Werror include/oehealth/assessments/peptide_omega.h src/assessments/peptide_omega.cpp include/oehealth/oehealth.h tests/cpp/test_peptide_omega.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/peptide_omega.cpp tests/cpp/test_peptide_omega.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add include/oehealth/assessments/peptide_omega.h src/assessments/peptide_omega.cpp CMakeLists.txt include/oehealth/oehealth.h tests/cpp/test_peptide_omega.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the peptide_omega assessment"
```

---

### Task 5: The `ca_chirality` assessment

**Risk tier:** standard (a new public assessment across header, source, registration and tests)

**Depends on:** Task 1

**Files:**
- Create: `include/oehealth/assessments/ca_chirality.h`, `src/assessments/ca_chirality.cpp`
- Modify: `CMakeLists.txt:62-78`, `include/oehealth/oehealth.h:9-18`
- Create: `tests/cpp/test_ca_chirality.cpp`
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `geometry::chiral_volume` (Task 1); `make_atom_ref`, `residue_label`, `format_fixed`, `status_from_findings`; test helpers `rename_residue`, `mirrored_cbeta`, `add_alternate_cbeta` (Task 1).
- Produces, in `namespace OEHEALTH`: `class CaChiralityAssessment : public Assessment` with a default constructor and `GetName()` returning `"ca_chirality"`. Finding code `"ca_chirality_inverted"` (ERROR); metrics `n_assessed`, `n_inverted`.

**Mirror:** `include/oehealth/assessments/ramachandran.h:8-21`, `src/assessments/ramachandran.cpp:26-96`.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_ca_chirality.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/assessments/ca_chirality.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <string>

namespace OEHEALTH::test {

TEST(CaChiralityAssessment, Name) {
    const CaChiralityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ca_chirality");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports CA atoms of standard amino acids modeled with inverted (D) chirality.");
}

TEST(CaChiralityAssessment, CrambinIsAllL) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    ASSERT_EQ(result.metrics.size(), 2U);
    EXPECT_EQ(result.metrics[0].name, "n_assessed");
    EXPECT_EQ(result.metrics[1].name, "n_inverted");
    // 46 residues, 4 of them GLY.
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}

TEST(CaChiralityAssessment, MirroredCbetaIsInverted) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    set_coords(mol, find_atom(mol, 45, "CB"), mirrored_cbeta(mol, 45));
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "ca_chirality_inverted");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    ASSERT_EQ(finding.atoms.size(), 4U);
    EXPECT_EQ(finding.atoms[0].atom_name, "N");
    EXPECT_EQ(finding.atoms[1].atom_name, "CA");
    EXPECT_EQ(finding.atoms[2].atom_name, "C");
    EXPECT_EQ(finding.atoms[3].atom_name, "CB");
    EXPECT_EQ(finding.atoms[1].residue_number, 45);
    EXPECT_LT(finding.observed, -2.0);
    EXPECT_EQ(finding.message.rfind("A ALA 45 CA chiral volume -", 0), 0U) << finding.message;
    EXPECT_NE(finding.message.find(" A^3 is negative (D form modeled for an L amino acid)"),
              std::string::npos)
        << finding.message;
    EXPECT_EQ(result.status, Status::FAIL);
    EXPECT_EQ(metric(result, "n_inverted"), 1.0);
}

TEST(CaChiralityAssessment, FirstAlternateCbetaIsMeasured) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    add_alternate_cbeta(mol, 45, mirrored_cbeta(mol, 45));
    // Both CB atoms belong to the one residue 45 of the context.
    const StructureContext ctx(mol);
    std::size_t cbeta_count = 0;
    for (const OEChem::OEAtomBase* atom : ctx.GetResidues()[44].atoms) {
        cbeta_count += trimmed(atom->GetName()) == "CB" ? 1 : 0;
    }
    ASSERT_EQ(cbeta_count, 2U);
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
}

TEST(CaChiralityAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = CaChiralityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 41.0);
}

TEST(CaChiralityAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = CaChiralityAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_inverted"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `test_ca_chirality.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails with `'oehealth/assessments/ca_chirality.h' file not found`.

- [ ] **Step 3: Implement the assessment**

Create `include/oehealth/assessments/ca_chirality.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_CA_CHIRALITY_H
#define OEHEALTH_ASSESSMENTS_CA_CHIRALITY_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Reports CA atoms of standard amino acids modeled in the D form.
///
/// For each standard residue other than GLY with N, CA, C, and CB present,
/// the chiral volume V = (N - CA) . [(C - CA) x (CB - CA)] is positive for
/// the L form. A negative V is an ERROR finding, code "ca_chirality_inverted".
class CaChiralityAssessment : public Assessment {
public:
    CaChiralityAssessment();

    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_CA_CHIRALITY_H
```

Create `src/assessments/ca_chirality.cpp`:

```cpp
#include "oehealth/assessments/ca_chirality.h"

#include "common.h"
#include "geometry/measure.h"

#include <utility>

namespace OEHEALTH {

CaChiralityAssessment::CaChiralityAssessment() = default;

std::string CaChiralityAssessment::GetName() const { return "ca_chirality"; }

std::string CaChiralityAssessment::GetDescription() const {
    return "Reports CA atoms of standard amino acids modeled with inverted (D) chirality.";
}

AssessmentResult CaChiralityAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    std::size_t n_assessed = 0;
    std::size_t n_inverted = 0;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid || residue.name == "GLY") {
            continue;
        }
        const OEChem::OEAtomBase* nitrogen = residue.FindAtom("N");
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        const OEChem::OEAtomBase* carbon = residue.FindAtom("C");
        const OEChem::OEAtomBase* beta = residue.FindAtom("CB");
        if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr || beta == nullptr) {
            continue;
        }
        ++n_assessed;
        const double volume =
            geometry::chiral_volume(ctx.GetMolecule(), alpha, nitrogen, carbon, beta);
        if (volume >= 0.0) {
            continue;
        }
        ++n_inverted;
        Finding finding;
        finding.code = "ca_chirality_inverted";
        finding.severity = Severity::ERROR;
        finding.atoms = {make_atom_ref(nitrogen), make_atom_ref(alpha), make_atom_ref(carbon),
                         make_atom_ref(beta)};
        finding.observed = volume;
        finding.message = residue_label(finding.atoms[1]) + " CA chiral volume " +
                          format_fixed(volume, 2) +
                          " A^3 is negative (D form modeled for an L amino acid)";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_inverted", static_cast<double>(n_inverted)},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues with N, CA, C, and CB atoms";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `src/assessments/ca_chirality.cpp` to `OEHEALTH_SOURCES`, and in `include/oehealth/oehealth.h` add `#include "oehealth/assessments/ca_chirality.h"`, each in alphabetical position.

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='CaChiralityAssessment.*'`
Expected: `[  PASSED  ] 6 tests.`

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every test passes (134 when Tasks 1 to 5 are the only ones in).

Run: `clang-format --dry-run --Werror include/oehealth/assessments/ca_chirality.h src/assessments/ca_chirality.cpp include/oehealth/oehealth.h tests/cpp/test_ca_chirality.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/assessments/ca_chirality.cpp tests/cpp/test_ca_chirality.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add include/oehealth/assessments/ca_chirality.h src/assessments/ca_chirality.cpp CMakeLists.txt include/oehealth/oehealth.h tests/cpp/test_ca_chirality.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the ca_chirality assessment"
```

---

### Task 6: The `cbeta_deviation` assessment and its MolProbity fixture

**Risk tier:** standard (a new public assessment, a geometry helper and a reference fixture)

**Depends on:** Task 1

**Files:**
- Create: `src/geometry/ideal_cbeta.h`, `src/geometry/ideal_cbeta.cpp`
- Create: `include/oehealth/assessments/cbeta_deviation.h`, `src/assessments/cbeta_deviation.cpp`
- Modify: `CMakeLists.txt:62-78`, `include/oehealth/oehealth.h:9-18`
- Create: `tests/data/1crn_cbetadev.txt`, `tests/cpp/test_cbeta_deviation.cpp`
- Modify: `tests/cpp/CMakeLists.txt:11-24`

**Interfaces:**
- Consumes: `geometry::place_atom`, `geometry::point_distance`, the four-point `geometry::torsion_degrees` (Task 1); `geometry::coordinates`; `meets_threshold`, `make_atom_ref`, `residue_label`, `format_fixed`, `status_from_findings`; test helpers `rename_residue`, `mirrored_cbeta`, `add_alternate_cbeta` (Task 1).
- Produces, in `namespace OEHEALTH::geometry` (`src/geometry/ideal_cbeta.h`): `std::array<double, 3> ideal_cbeta(const std::string& residue_name, const std::array<double, 3>& nitrogen, const std::array<double, 3>& alpha, const std::array<double, 3>& carbon);`
- Produces, in `namespace OEHEALTH`: `struct CbetaDeviationOptions { double warning_deviation = 0.25; };` and `class CbetaDeviationAssessment : public Assessment` with `explicit CbetaDeviationAssessment(const CbetaDeviationOptions& options = CbetaDeviationOptions());`, `const CbetaDeviationOptions& GetOptions() const;`, `GetName()` returning `"cbeta_deviation"`. Finding code `"cbeta_deviation"` (WARNING) with `details = {{"dihedral", ...}}`; metrics `n_assessed`, `n_outliers`.

**Mirror:** `include/oehealth/assessments/clashes.h:8-47` (options with a validating constructor), `src/assessments/ramachandran.cpp:26-96`.

- [ ] **Step 1: Add the fixture and write the failing tests**

Create `tests/data/1crn_cbetadev.txt` with exactly these 44 lines. They are the table of CCP4 9's `molprobity.cbetadev 1crn.pdb` run on `tests/data/1crn.pdb`: the header line, the 42 residue rows and the SUMMARY line, without the run banner (which names the user, the date and local paths).

```text
pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:
1crn : :thr: A:   1 :  0.164:  44.12:   1.00: :
1crn : :thr: A:   2 :  0.066: -46.56:   1.00: :
1crn : :cys: A:   3 :  0.079:  66.13:   1.00: :
1crn : :cys: A:   4 :  0.031: -72.25:   1.00: :
1crn : :pro: A:   5 :  0.097:-134.24:   1.00: :
1crn : :ser: A:   6 :  0.049: 168.51:   1.00: :
1crn : :ile: A:   7 :  0.147:   2.27:   1.00: :
1crn : :val: A:   8 :  0.045:   7.83:   1.00: :
1crn : :ala: A:   9 :  0.098: -76.80:   1.00: :
1crn : :arg: A:  10 :  0.035:  60.94:   1.00: :
1crn : :ser: A:  11 :  0.039:  53.07:   1.00: :
1crn : :asn: A:  12 :  0.085:-105.81:   1.00: :
1crn : :phe: A:  13 :  0.074: -23.15:   1.00: :
1crn : :asn: A:  14 :  0.067: -64.26:   1.00: :
1crn : :val: A:  15 :  0.101: -68.85:   1.00: :
1crn : :cys: A:  16 :  0.106: -17.36:   1.00: :
1crn : :arg: A:  17 :  0.084:-113.90:   1.00: :
1crn : :leu: A:  18 :  0.174: -97.87:   1.00: :
1crn : :pro: A:  19 :  0.089:-148.44:   1.00: :
1crn : :thr: A:  21 :  0.120:  72.02:   1.00: :
1crn : :pro: A:  22 :  0.034: 112.57:   1.00: :
1crn : :glu: A:  23 :  0.060:  80.52:   1.00: :
1crn : :ala: A:  24 :  0.042:  10.89:   1.00: :
1crn : :ile: A:  25 :  0.054: -83.08:   1.00: :
1crn : :cys: A:  26 :  0.145: -98.49:   1.00: :
1crn : :ala: A:  27 :  0.080: -63.11:   1.00: :
1crn : :thr: A:  28 :  0.102:-105.38:   1.00: :
1crn : :tyr: A:  29 :  0.103:  48.36:   1.00: :
1crn : :thr: A:  30 :  0.054:  45.17:   1.00: :
1crn : :cys: A:  32 :  0.041:-134.91:   1.00: :
1crn : :ile: A:  33 :  0.086: -85.77:   1.00: :
1crn : :ile: A:  34 :  0.066:  50.62:   1.00: :
1crn : :ile: A:  35 :  0.063: -41.50:   1.00: :
1crn : :pro: A:  36 :  0.048: 136.86:   1.00: :
1crn : :ala: A:  38 :  0.009: -72.47:   1.00: :
1crn : :thr: A:  39 :  0.089:  19.49:   1.00: :
1crn : :cys: A:  40 :  0.047:  56.76:   1.00: :
1crn : :pro: A:  41 :  0.037:-156.34:   1.00: :
1crn : :asp: A:  43 :  0.199: -96.17:   1.00: :
1crn : :tyr: A:  44 :  0.043: 112.62:   1.00: :
1crn : :ala: A:  45 :  0.163:  25.47:   1.00: :
1crn : :asn: A:  46 :  0.095: -61.29:   1.00: :
SUMMARY: 0 C-beta deviations >= 0.25 Angstrom (Goal: 0)
```

Create `tests/cpp/test_cbeta_deviation.cpp`:

```cpp
#include <gtest/gtest.h>

#include "common.h"
#include "geometry/ideal_cbeta.h"
#include "oehealth/assessments/cbeta_deviation.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace OEHEALTH::test {

namespace {

/// One residue row of molprobity.cbetadev output.
struct CbetadevRow {
    double deviation;
    double dihedral;
};

/// Read tests/data/1crn_cbetadev.txt, keyed by residue number.
std::map<int, CbetadevRow> read_cbetadev_fixture() {
    std::ifstream file(std::string(OEHEALTH_TEST_DATA_DIR) + "/1crn_cbetadev.txt");
    if (!file) {
        throw std::runtime_error("cannot read 1crn_cbetadev.txt");
    }
    std::map<int, CbetadevRow> rows;
    std::string line;
    while (std::getline(file, line)) {
        if (line.rfind("1crn", 0) != 0) {
            continue; // the header line and the SUMMARY line
        }
        // pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ':')) {
            fields.push_back(field);
        }
        rows[std::stoi(fields.at(4))] = {std::stod(fields.at(5)), std::stod(fields.at(6))};
    }
    return rows;
}

double angle_difference(double a, double b) {
    const double difference = std::fmod(std::fabs(a - b), 360.0);
    return std::min(difference, 360.0 - difference);
}

/// Build N, CA, C, and CB of one ALA, with CB offset from its ideal position, in double precision.
void make_ala_with_offset(OEChem::OEMol& mol, double offset) {
    const std::array<double, 3> n{1.458, 0.0, 0.0};
    const std::array<double, 3> ca{0.0, 0.0, 0.0};
    const std::array<double, 3> c{-0.551, 1.420, 0.0};
    const std::array<double, 3> ideal = geometry::ideal_cbeta("ALA", n, ca, c);
    add_atom(mol, OEChem::OEElemNo::N, "N", "ALA", 1, n[0], n[1], n[2]);
    add_atom(mol, OEChem::OEElemNo::C, "CA", "ALA", 1, ca[0], ca[1], ca[2]);
    add_atom(mol, OEChem::OEElemNo::C, "C", "ALA", 1, c[0], c[1], c[2]);
    add_atom(mol, OEChem::OEElemNo::C, "CB", "ALA", 1, ideal[0], ideal[1], ideal[2] + offset);
}

} // namespace

TEST(CbetaDeviationAssessment, DefaultsAndName) {
    const CbetaDeviationAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "cbeta_deviation");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports CB atoms that deviate from their ideal position given the backbone.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_deviation, 0.25);
}

TEST(CbetaDeviationAssessment, RejectsInvalidOptions) {
    for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::infinity(), 0.0, -0.1}) {
        CbetaDeviationOptions options;
        options.warning_deviation = value;
        EXPECT_THROW(CbetaDeviationAssessment{options}, std::invalid_argument) << value;
    }
}

TEST(CbetaDeviationAssessment, CrambinMatchesMolProbity) {
    const std::map<int, CbetadevRow> reference = read_cbetadev_fixture();
    ASSERT_EQ(reference.size(), 42U);

    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // A threshold just above zero turns every assessed residue into a finding,
    // which exposes each deviation and dihedral.
    CbetaDeviationOptions options;
    options.warning_deviation = 1e-9;
    const AssessmentResult result = CbetaDeviationAssessment(options).Run(mol);
    ASSERT_EQ(result.findings.size(), 42U);
    for (const Finding& finding : result.findings) {
        const int number = finding.atoms.at(1).residue_number;
        const auto row = reference.find(number);
        ASSERT_NE(row, reference.end()) << number;
        EXPECT_NEAR(finding.deviation, row->second.deviation, 0.001) << number;
        ASSERT_EQ(finding.details.size(), 1U);
        EXPECT_EQ(finding.details[0].name, "dihedral");
        EXPECT_LE(angle_difference(finding.details[0].value, row->second.dihedral), 0.02) << number;
    }

    const AssessmentResult defaults = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(defaults.status, Status::PASS);
    EXPECT_TRUE(defaults.findings.empty());
    ASSERT_EQ(defaults.metrics.size(), 2U);
    EXPECT_EQ(defaults.metrics[0].name, "n_assessed");
    EXPECT_EQ(defaults.metrics[1].name, "n_outliers");
    EXPECT_EQ(metric(defaults, "n_assessed"), 42.0);
    EXPECT_EQ(metric(defaults, "n_outliers"), 0.0);
}

TEST(CbetaDeviationAssessment, StretchedCbetaIsAnOutlier) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    // Moving CB 0.3 A further from CA along the bond puts it at least
    // 0.3 - (1.536 - |CA-CB|) A from the ideal point, which lies 1.536 A or
    // less from CA.
    OEChem::OEAtomBase* cb = find_atom(mol, 45, "CB");
    const auto ca = coords(mol, find_atom(mol, 45, "CA"));
    auto xyz = coords(mol, cb);
    const std::array<double, 3> bond{xyz[0] - ca[0], xyz[1] - ca[1], xyz[2] - ca[2]};
    const double length = std::sqrt(bond[0] * bond[0] + bond[1] * bond[1] + bond[2] * bond[2]);
    for (std::size_t k = 0; k < 3; ++k) {
        xyz[k] += 0.3 * bond[k] / length;
    }
    set_coords(mol, cb, xyz);

    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "cbeta_deviation");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 2U);
    EXPECT_EQ(finding.atoms[0].atom_name, "CA");
    EXPECT_EQ(finding.atoms[1].atom_name, "CB");
    EXPECT_GE(finding.deviation, 0.25);
    EXPECT_EQ(finding.message, "A ALA 45 CB deviates " + format_fixed(finding.deviation, 3) +
                                   " A from its ideal position");
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_outliers"), 1.0);
}

TEST(CbetaDeviationAssessment, DeviationExactlyAtThresholdIsAnOutlier) {
    OEChem::OEMol at(OEChem::OEMCMolType::DoubleCartesian);
    make_ala_with_offset(at, 0.25);
    const AssessmentResult result = CbetaDeviationAssessment().Run(at);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_NEAR(result.findings[0].deviation, 0.25, 1e-12);

    OEChem::OEMol under(OEChem::OEMCMolType::DoubleCartesian);
    make_ala_with_offset(under, 0.249);
    const AssessmentResult none = CbetaDeviationAssessment().Run(under);
    EXPECT_TRUE(none.findings.empty());
    EXPECT_EQ(metric(none, "n_assessed"), 1.0);
}

TEST(CbetaDeviationAssessment, FirstAlternateCbetaIsMeasured) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    add_alternate_cbeta(mol, 45, mirrored_cbeta(mol, 45));
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 42.0);
}

TEST(CbetaDeviationAssessment, NonStandardResiduesAreLeftOut) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    rename_residue(mol, 45, "MSE");
    const AssessmentResult result = CbetaDeviationAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_assessed"), 41.0);
}

TEST(CbetaDeviationAssessment, EmptyMoleculeIsNotApplicable) {
    const OEChem::OEGraphMol empty;
    const AssessmentResult result = CbetaDeviationAssessment().Run(empty);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_FALSE(result.message.empty());
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
    EXPECT_EQ(metric(result, "n_outliers"), 0.0);
}

} // namespace OEHEALTH::test
```

In `tests/cpp/CMakeLists.txt`, add `test_cbeta_deviation.cpp` to the `oehealth_tests` sources in alphabetical position.

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails with `'geometry/ideal_cbeta.h' file not found`.

- [ ] **Step 3: Implement the ideal C-beta and the assessment**

Create `src/geometry/ideal_cbeta.h`:

```cpp
#ifndef OEHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H
#define OEHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H

#include <array>
#include <string>

namespace OEHEALTH::geometry {

/// \brief The ideal C-beta position of a residue, given its backbone.
///
/// Follows cctbx mmtbx/validation/cbetadev.py at commit
/// 2855008840fbd4dffc0e3a583132aa1f5873598a: the midpoint of the "NCAB" point
/// place_atom(N, C, CA; dist, angleCAB, dihedralNCAB) and the "CNAB" point
/// place_atom(C, N, CA; dist, angleNAB, dihedralCNAB), with constants for ALA,
/// PRO, the beta-branched VAL, THR, and ILE, and every other residue.
std::array<double, 3> ideal_cbeta(const std::string& residue_name,
                                  const std::array<double, 3>& nitrogen,
                                  const std::array<double, 3>& alpha,
                                  const std::array<double, 3>& carbon);

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_IDEAL_CBETA_H
```

Create `src/geometry/ideal_cbeta.cpp`:

```cpp
#include "geometry/ideal_cbeta.h"

#include "geometry/measure.h"

namespace OEHEALTH::geometry {

namespace {

/// Bond length (angstroms), angles and dihedrals (degrees) of idealized_calpha_angles.
struct CbetaConstants {
    double dist;
    double angle_cab;
    double dihedral_ncab;
    double angle_nab;
    double dihedral_cnab;
};

CbetaConstants constants_for(const std::string& residue_name) {
    if (residue_name == "ALA") {
        return {1.536, 110.1, 122.9, 110.6, -122.6};
    }
    if (residue_name == "PRO") {
        return {1.530, 112.2, 115.1, 103.0, -120.7};
    }
    if (residue_name == "VAL" || residue_name == "THR" || residue_name == "ILE") {
        return {1.540, 109.1, 123.4, 111.5, -122.0};
    }
    return {1.530, 110.1, 122.8, 110.5, -122.6};
}

} // namespace

std::array<double, 3> ideal_cbeta(const std::string& residue_name,
                                  const std::array<double, 3>& nitrogen,
                                  const std::array<double, 3>& alpha,
                                  const std::array<double, 3>& carbon) {
    const CbetaConstants k = constants_for(residue_name);
    const std::array<double, 3> from_carbon =
        place_atom(nitrogen, carbon, alpha, k.dist, k.angle_cab, k.dihedral_ncab);
    const std::array<double, 3> from_nitrogen =
        place_atom(carbon, nitrogen, alpha, k.dist, k.angle_nab, k.dihedral_cnab);
    return {(from_carbon[0] + from_nitrogen[0]) / 2.0, (from_carbon[1] + from_nitrogen[1]) / 2.0,
            (from_carbon[2] + from_nitrogen[2]) / 2.0};
}

} // namespace OEHEALTH::geometry
```

Create `include/oehealth/assessments/cbeta_deviation.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_CBETA_DEVIATION_H
#define OEHEALTH_ASSESSMENTS_CBETA_DEVIATION_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for CbetaDeviationAssessment, in angstroms.
struct CbetaDeviationOptions {
    double warning_deviation = 0.25; ///< MolProbity's C-beta outlier cutoff.
};

/// \brief Reports CB atoms far from the position their backbone implies.
///
/// For each standard residue other than GLY with N, CA, C, and CB present,
/// the ideal C-beta is built from N, CA, and C as MolProbity's cbetadev builds
/// it, and the deviation is the distance from CB to that point. A deviation of
/// at least warning_deviation is a WARNING finding, code "cbeta_deviation",
/// with the N-CA-ideal-CB dihedral in its details. A residue with an inverted
/// CA also deviates strongly; CaChiralityAssessment names that cause.
class CbetaDeviationAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if warning_deviation is NaN, infinite,
    ///         zero, or negative.
    explicit CbetaDeviationAssessment(
        const CbetaDeviationOptions& options = CbetaDeviationOptions());

    const CbetaDeviationOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    CbetaDeviationOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_CBETA_DEVIATION_H
```

Create `src/assessments/cbeta_deviation.cpp`:

```cpp
#include "oehealth/assessments/cbeta_deviation.h"

#include "common.h"
#include "geometry/ideal_cbeta.h"
#include "geometry/measure.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace OEHEALTH {

CbetaDeviationAssessment::CbetaDeviationAssessment(const CbetaDeviationOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.warning_deviation) || options_.warning_deviation <= 0.0) {
        throw std::invalid_argument(
            "cbeta_deviation warning_deviation must be finite and positive");
    }
}

const CbetaDeviationOptions& CbetaDeviationAssessment::GetOptions() const { return options_; }

std::string CbetaDeviationAssessment::GetName() const { return "cbeta_deviation"; }

std::string CbetaDeviationAssessment::GetDescription() const {
    return "Reports CB atoms that deviate from their ideal position given the backbone.";
}

AssessmentResult CbetaDeviationAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    std::size_t n_assessed = 0;
    std::size_t n_outliers = 0;
    for (const ResidueInfo& residue : ctx.GetResidues()) {
        if (!residue.is_standard_amino_acid || residue.name == "GLY") {
            continue;
        }
        const OEChem::OEAtomBase* nitrogen = residue.FindAtom("N");
        const OEChem::OEAtomBase* alpha = residue.FindAtom("CA");
        const OEChem::OEAtomBase* carbon = residue.FindAtom("C");
        const OEChem::OEAtomBase* beta = residue.FindAtom("CB");
        if (nitrogen == nullptr || alpha == nullptr || carbon == nullptr || beta == nullptr) {
            continue;
        }
        ++n_assessed;
        const std::array<double, 3> n_xyz = geometry::coordinates(mol, nitrogen);
        const std::array<double, 3> ca_xyz = geometry::coordinates(mol, alpha);
        const std::array<double, 3> cb_xyz = geometry::coordinates(mol, beta);
        const std::array<double, 3> ideal =
            geometry::ideal_cbeta(residue.name, n_xyz, ca_xyz, geometry::coordinates(mol, carbon));
        const double deviation = geometry::point_distance(cb_xyz, ideal);
        if (!meets_threshold(deviation, options_.warning_deviation)) {
            continue;
        }
        ++n_outliers;
        Finding finding;
        finding.code = "cbeta_deviation";
        finding.severity = Severity::WARNING;
        finding.atoms = {make_atom_ref(alpha), make_atom_ref(beta)};
        finding.deviation = deviation;
        finding.details = {{"dihedral", geometry::torsion_degrees(n_xyz, ca_xyz, ideal, cb_xyz)}};
        finding.message = residue_label(finding.atoms[0]) + " CB deviates " +
                          format_fixed(deviation, 3) + " A from its ideal position";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_outliers", static_cast<double>(n_outliers)},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues with N, CA, C, and CB atoms";
        return result;
    }
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

In `CMakeLists.txt`, add `src/assessments/cbeta_deviation.cpp` and `src/geometry/ideal_cbeta.cpp` to `OEHEALTH_SOURCES`, and in `include/oehealth/oehealth.h` add `#include "oehealth/assessments/cbeta_deviation.h"`, each in alphabetical position.

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='CbetaDeviationAssessment.*'`
Expected: `[  PASSED  ] 8 tests.` If `CrambinMatchesMolProbity` fails, compare `place_atom` with the formula in the spec's `cbeta_deviation` section before touching the tolerances: the prototype of this plan matched every row to 0.00086 A and 0.005 deg.

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: every test passes (142 when Tasks 1 to 6 are in).

Run: `clang-format --dry-run --Werror src/geometry/ideal_cbeta.h src/geometry/ideal_cbeta.cpp include/oehealth/assessments/cbeta_deviation.h src/assessments/cbeta_deviation.cpp include/oehealth/oehealth.h tests/cpp/test_cbeta_deviation.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/geometry/ideal_cbeta.cpp src/assessments/cbeta_deviation.cpp tests/cpp/test_cbeta_deviation.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add src/geometry/ideal_cbeta.h src/geometry/ideal_cbeta.cpp include/oehealth/assessments/cbeta_deviation.h src/assessments/cbeta_deviation.cpp CMakeLists.txt include/oehealth/oehealth.h tests/data/1crn_cbetadev.txt tests/cpp/test_cbeta_deviation.cpp tests/cpp/CMakeLists.txt
git commit -m "Add the cbeta_deviation assessment with MolProbity reference output"
```

---

### Task 7: The `protein_health` suite

**Risk tier:** standard (a new public factory and suite tests across three files)

**Depends on:** Task 2, Task 3, Task 4, Task 5, Task 6

**Files:**
- Modify: `include/oehealth/suite.h:39-41` (declaration after `make_protein_geometry_suite`)
- Modify: `src/suite.cpp:3-7` (includes) and `src/suite.cpp:73` (definition after `make_protein_geometry_suite`)
- Modify: `tests/cpp/test_protein_suite.cpp`

**Interfaces:**
- Consumes: the five assessments and `MissingAtomOptions`, `ChainBreakOptions` (Tasks 2 to 6); `make_protein_geometry_suite()`; `AssessmentSuite`.
- Produces, in `namespace OEHEALTH` (`include/oehealth/suite.h`): `std::shared_ptr<AssessmentSuite> make_protein_health_suite(Severity completeness_severity = Severity::WARNING);` named `"protein_health"`, children in the order `protein_geometry`, `missing_atoms`, `chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`.

**Mirror:** `src/suite.cpp:63-73`, `tests/cpp/test_protein_suite.cpp:17-51`.

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/test_protein_suite.cpp`, replace the include block after `#include "test_helpers.h"` (`#include <string>` and `#include <vector>`) with:

```cpp
#include <algorithm>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
```

Then add the following after the `ProteinGeometrySuite.EmptyMoleculeIsNotApplicableEverywhere` test, before the closing `} // namespace OEHEALTH::test`. The truncated THR 1 is built from PDB text on purpose: deleting OG1 and CG2 in memory leaves CB's implicit hydrogen count stale, and the nested `valence` check then reports CB.

```cpp
namespace {

/// Return crambin PDB text without the named atoms of one residue.
std::string crambin_text_without(int residue_number, const std::vector<std::string>& names) {
    std::ifstream file(std::string(OEHEALTH_TEST_DATA_DIR) + "/1crn.pdb");
    std::string text;
    std::string line;
    while (std::getline(file, line)) {
        const bool is_atom = line.compare(0, 6, "ATOM  ") == 0 && line.size() >= 26;
        if (is_atom && std::stoi(line.substr(22, 4)) == residue_number) {
            const std::string name = trimmed(line.substr(12, 4));
            if (std::find(names.begin(), names.end(), name) != names.end()) {
                continue;
            }
        }
        text.append(line).append("\n");
    }
    return text;
}

const AssessmentResult& child_named(const AssessmentResult& result, const std::string& name) {
    for (const AssessmentResult& child : result.children) {
        if (child.assessment == name) {
            return child;
        }
    }
    throw std::runtime_error("no child named " + name);
}

} // namespace

TEST(ProteinHealthSuite, NestsGeometryThenTheFiveHealthChecks) {
    const auto suite = make_protein_health_suite();
    EXPECT_EQ(suite->GetName(), "protein_health");
    EXPECT_EQ(suite->GetDescription(),
              "Protein structure health: protein_geometry plus completeness and backbone checks.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names,
              (std::vector<std::string>{"protein_geometry", "missing_atoms", "chain_breaks",
                                        "peptide_omega", "ca_chirality", "cbeta_deviation"}));
}

TEST(ProteinHealthSuite, CompletenessSeverityReachesBothChecks) {
    for (const Severity severity : {Severity::WARNING, Severity::INFO}) {
        const auto suite = severity == Severity::WARNING ? make_protein_health_suite()
                                                         : make_protein_health_suite(severity);
        const auto missing =
            std::dynamic_pointer_cast<MissingAtomAssessment>(suite->GetChildren().at(1));
        const auto breaks =
            std::dynamic_pointer_cast<ChainBreakAssessment>(suite->GetChildren().at(2));
        ASSERT_TRUE(missing && breaks);
        EXPECT_EQ(missing->GetOptions().finding_severity, severity);
        EXPECT_EQ(breaks->GetOptions().finding_severity, severity);
    }
}

TEST(ProteinHealthSuite, CrambinHealthChecksPass) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    ASSERT_EQ(result.children.size(), 6U);
    EXPECT_EQ(result.children[0].assessment, "protein_geometry");
    EXPECT_EQ(result.children[0].children.size(), 5U);
    for (std::size_t i = 1; i < result.children.size(); ++i) {
        EXPECT_EQ(result.children[i].status, Status::PASS) << result.children[i].assessment;
    }
    // protein_geometry is WARN on crambin today (bond-length and bond-angle
    // outliers at |Z| >= 4); the health checks add nothing worse.
    EXPECT_EQ(result.status, result.children[0].status);
    EXPECT_EQ(result.status, make_protein_geometry_suite()->Run(mol).status);
}

TEST(ProteinHealthSuite, TruncatedSideChainReadFromFileKeepsInfoPromise) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    ASSERT_TRUE(stream.openstring(crambin_text_without(1, {"OG1", "CG2"})));
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));

    const AssessmentResult screening = make_protein_health_suite()->Run(mol);
    const AssessmentResult& missing = child_named(screening, "missing_atoms");
    EXPECT_EQ(missing.status, Status::WARN);
    ASSERT_EQ(missing.findings.size(), 1U);
    EXPECT_EQ(missing.findings[0].message, "A THR 1 missing CG2, OG1");

    const AssessmentResult validation = make_protein_health_suite(Severity::INFO)->Run(mol);
    ASSERT_EQ(validation.children.size(), 6U);
    for (std::size_t i = 1; i < validation.children.size(); ++i) {
        EXPECT_EQ(validation.children[i].status, Status::PASS) << validation.children[i].assessment;
    }
    EXPECT_EQ(child_named(validation.children[0], "valence").status, Status::PASS);
    EXPECT_EQ(validation.status, validation.children[0].status);
}

TEST(ProteinHealthSuite, EmptyMoleculeIsNotApplicableEverywhere) {
    const OEChem::OEGraphMol mol;
    const AssessmentResult result = make_protein_health_suite()->Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    ASSERT_EQ(result.children.size(), 6U);
    for (const AssessmentResult& child : result.children) {
        EXPECT_EQ(child.status, Status::NOT_APPLICABLE) << child.assessment;
    }
}
```

- [ ] **Step 2: Build and confirm the tests fail to compile**

Run: `cmake --build build/debug -j8`
Expected: the build fails: `use of undeclared identifier 'make_protein_health_suite'`.

- [ ] **Step 3: Implement the factory**

In `include/oehealth/suite.h`, add after the `make_protein_geometry_suite` declaration:

```cpp
/// \brief The protein health suite: the protein geometry suite, then missing
/// atoms, chain breaks, peptide omega, CA chirality, and C-beta deviation.
///
/// \p completeness_severity is the finding severity of the missing-atom and
/// chain-break checks: WARNING to screen a structure before use, INFO to list
/// gaps in a model without changing its status. Every other child uses its
/// default options; build an AssessmentSuite by hand for other settings.
///
/// The nested valence check needs implicit hydrogen counts. Structures read
/// from files have them; after deleting atoms in memory, call
/// OEChem::OEAssignImplicitHydrogens before running the suite, or the atom
/// where a truncated side chain now ends is reported as under-valent.
std::shared_ptr<AssessmentSuite> make_protein_health_suite(
    Severity completeness_severity = Severity::WARNING);
```

In `src/suite.cpp`, replace the assessment includes with:

```cpp
#include "oehealth/assessments/bond_angles.h"
#include "oehealth/assessments/bond_lengths.h"
#include "oehealth/assessments/ca_chirality.h"
#include "oehealth/assessments/cbeta_deviation.h"
#include "oehealth/assessments/chain_breaks.h"
#include "oehealth/assessments/clashes.h"
#include "oehealth/assessments/missing_atoms.h"
#include "oehealth/assessments/peptide_omega.h"
#include "oehealth/assessments/ramachandran.h"
#include "oehealth/assessments/valence.h"
```

and add after `make_protein_geometry_suite`, before the closing `} // namespace OEHEALTH`:

```cpp
std::shared_ptr<AssessmentSuite> make_protein_health_suite(Severity completeness_severity) {
    MissingAtomOptions missing_atom_options;
    missing_atom_options.finding_severity = completeness_severity;
    ChainBreakOptions chain_break_options;
    chain_break_options.finding_severity = completeness_severity;
    std::vector<std::shared_ptr<Assessment>> children = {
        make_protein_geometry_suite(),
        std::make_shared<MissingAtomAssessment>(missing_atom_options),
        std::make_shared<ChainBreakAssessment>(chain_break_options),
        std::make_shared<PeptideOmegaAssessment>(),
        std::make_shared<CaChiralityAssessment>(),
        std::make_shared<CbetaDeviationAssessment>(),
    };
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness and backbone checks.",
        std::move(children));
}
```

- [ ] **Step 4: Build and run the new tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProteinHealthSuite.*:ProteinGeometrySuite.*'`
Expected: `[  PASSED  ] 8 tests.` (five new, three existing).

- [ ] **Step 5: Run every C++ test and the format checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: `100% tests passed out of 147`.

Run: `clang-format --dry-run --Werror include/oehealth/suite.h src/suite.cpp tests/cpp/test_protein_suite.cpp`
Run: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" src/suite.cpp tests/cpp/test_protein_suite.cpp`
Expected: no output from clang-format; no warnings from clang-tidy.

- [ ] **Step 6: Commit**

```bash
git add include/oehealth/suite.h src/suite.cpp tests/cpp/test_protein_suite.cpp
git commit -m "Add the protein_health suite"
```

---

### Task 8: Python bindings, README, and the scaling measurement

**Risk tier:** standard (SWIG interface, Python package exports, documentation, and a measurement)

**Depends on:** Task 7

**Files:**
- Modify: `swig/oehealth.i:397` (`%shared_ptr`), `swig/oehealth.i:429` (`OEHEALTH_RETURN_COPY`), `swig/oehealth.i:451` (`%include`)
- Modify: `python/oehealth/__init__.py:559-619`
- Create: `tests/python/test_protein_health.py`
- Modify: `README.md:9-11`, `README.md:133-137`, `README.md:183`

**Interfaces:**
- Consumes: every class, options struct and factory from Tasks 2 to 7.
- Produces (Python, module `oehealth`): `MissingAtomAssessment`, `MissingAtomOptions`, `ChainBreakAssessment`, `ChainBreakOptions`, `PeptideOmegaAssessment`, `CaChiralityAssessment`, `CbetaDeviationAssessment`, `CbetaDeviationOptions`, `make_protein_health_suite` (callable with no argument or with `Severity_INFO`), each in `__all__`. `GetOptions()` returns an owning copy.

**Mirror:** `swig/oehealth.i:391-452`, `python/oehealth/__init__.py:559-619`, `tests/python/test_oehealth.py:67-108`.

Assumption: `README.md` has no uncommitted changes when this task starts (the owner's build-path edit was committed as caab9e7 before execution), validate via `git status --short README.md` printing nothing in Step 1, before Task 8. If it prints ` M README.md`, stop and report it: those edits are not this plan's, and the owner decides how to set them aside.

- [ ] **Step 1: Check the README assumption**

Run: `git status --short README.md`
Expected: no output.

- [ ] **Step 2: Write the failing Python tests**

Create `tests/python/test_protein_health.py`:

```python
"""Tests for the protein health assessments and suite in the Python bindings."""

import gc

import pytest

import oehealth

HEALTH_ASSESSMENTS = [
    (oehealth.MissingAtomAssessment, "missing_atoms"),
    (oehealth.ChainBreakAssessment, "chain_breaks"),
    (oehealth.PeptideOmegaAssessment, "peptide_omega"),
    (oehealth.CaChiralityAssessment, "ca_chirality"),
    (oehealth.CbetaDeviationAssessment, "cbeta_deviation"),
]

SUITE_CHILDREN = ["protein_geometry", *(name for _, name in HEALTH_ASSESSMENTS)]


class TestHealthAssessments:
    """Each health assessment runs on crambin and passes."""

    @pytest.mark.parametrize(("factory", "name"), HEALTH_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().Run(crambin)
        assert result.assessment == name
        assert result.status == oehealth.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.Run(crambin).metrics}

        assert metrics(oehealth.MissingAtomAssessment())["n_residues_checked"] == 46
        assert metrics(oehealth.ChainBreakAssessment())["n_links_checked"] == 45
        assert metrics(oehealth.PeptideOmegaAssessment())["n_peptides"] == 45
        assert metrics(oehealth.CaChiralityAssessment())["n_assessed"] == 42
        assert metrics(oehealth.CbetaDeviationAssessment())["n_assessed"] == 42


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_finding_severity(self, factory, options_type):
        assert factory().GetOptions().finding_severity == oehealth.Severity_WARNING
        options = options_type()
        options.finding_severity = oehealth.Severity_INFO
        assessment = factory(options)
        returned = assessment.GetOptions()
        gc.collect()
        assert returned.this.own()
        assert returned.finding_severity == oehealth.Severity_INFO
        returned.finding_severity = oehealth.Severity_ERROR
        assert assessment.GetOptions().finding_severity == oehealth.Severity_INFO

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_invalid_severity_raises_value_error(self, factory, options_type):
        options = options_type()
        options.finding_severity = 7
        with pytest.raises(ValueError):
            factory(options)

    def test_cbeta_deviation_options(self):
        assessment = oehealth.CbetaDeviationAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_deviation == pytest.approx(0.25)
        options.warning_deviation = 0.3
        assert assessment.GetOptions().warning_deviation == pytest.approx(0.25)
        assert oehealth.CbetaDeviationAssessment(options).GetOptions().warning_deviation == (
            pytest.approx(0.3)
        )
        options.warning_deviation = 0.0
        with pytest.raises(ValueError):
            oehealth.CbetaDeviationAssessment(options)


class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the five checks."""

    def test_children(self):
        suite = oehealth.make_protein_health_suite()
        assert suite.GetName() == "protein_health"
        assert [child.GetName() for child in suite.GetChildren()] == SUITE_CHILDREN

    @pytest.mark.parametrize("severity", [oehealth.Severity_WARNING, oehealth.Severity_INFO])
    def test_run_on_crambin(self, crambin, severity):
        result = oehealth.make_protein_health_suite(severity).Run(crambin)
        assert [child.assessment for child in result.children] == SUITE_CHILDREN
        assert all(child.status == oehealth.Status_PASS for child in result.children[1:])
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 6
        assert len(data["children"][0]["children"]) == 5
```

- [ ] **Step 3: Run the tests and confirm they fail**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_protein_health.py -q`
Expected: collection fails with `AttributeError: module 'oehealth' has no attribute 'MissingAtomAssessment'`.

- [ ] **Step 4: Wrap and export the new API**

In `swig/oehealth.i`, add after `%shared_ptr(OEHEALTH::RamachandranAssessment)`:

```text
%shared_ptr(OEHEALTH::MissingAtomAssessment)
%shared_ptr(OEHEALTH::ChainBreakAssessment)
%shared_ptr(OEHEALTH::PeptideOmegaAssessment)
%shared_ptr(OEHEALTH::CaChiralityAssessment)
%shared_ptr(OEHEALTH::CbetaDeviationAssessment)
```

after `OEHEALTH_RETURN_COPY(OEHEALTH::ClashOptions)`:

```text
OEHEALTH_RETURN_COPY(OEHEALTH::MissingAtomOptions)
OEHEALTH_RETURN_COPY(OEHEALTH::ChainBreakOptions)
OEHEALTH_RETURN_COPY(OEHEALTH::CbetaDeviationOptions)
```

and after `%include "oehealth/assessments/ramachandran.h"`:

```text
%include "oehealth/assessments/missing_atoms.h"
%include "oehealth/assessments/chain_breaks.h"
%include "oehealth/assessments/peptide_omega.h"
%include "oehealth/assessments/ca_chirality.h"
%include "oehealth/assessments/cbeta_deviation.h"
```

`make_protein_health_suite` needs no line of its own: `suite.h` is already included, and SWIG turns its default argument into two overloads.

In `python/oehealth/__init__.py`, the import list from `.oehealth` becomes (new names in alphabetical position, the rest unchanged):

```python
from .oehealth import (
    JSON_SCHEMA_VERSION,
    THRESHOLD_TOLERANCE,
    Assessment,
    AssessmentResult,
    AssessmentSuite,
    AtomRef,
    BondAngleAssessment,
    BondAngleOptions,
    BondLengthAssessment,
    BondLengthOptions,
    CaChiralityAssessment,
    CbetaDeviationAssessment,
    CbetaDeviationOptions,
    ChainBreakAssessment,
    ChainBreakOptions,
    ClashAssessment,
    ClashOptions,
    Finding,
    Metric,
    MissingAtomAssessment,
    MissingAtomOptions,
    PeptideOmegaAssessment,
    RamachandranAssessment,
    Severity_ERROR,
    Severity_INFO,
    Severity_WARNING,
    Status_ERROR,
    Status_FAIL,
    Status_NOT_APPLICABLE,
    Status_PASS,
    Status_WARN,
    ValenceAssessment,
    make_protein_geometry_suite,
    make_protein_health_suite,
    to_json,
    worst_status,
)
```

and `__all__` becomes:

```python
__all__ = [
    "JSON_SCHEMA_VERSION",
    "THRESHOLD_TOLERANCE",
    "Assessment",
    "AssessmentResult",
    "AssessmentSuite",
    "AtomRef",
    "BondAngleAssessment",
    "BondAngleOptions",
    "BondLengthAssessment",
    "BondLengthOptions",
    "CaChiralityAssessment",
    "CbetaDeviationAssessment",
    "CbetaDeviationOptions",
    "ChainBreakAssessment",
    "ChainBreakOptions",
    "ClashAssessment",
    "ClashOptions",
    "Finding",
    "Metric",
    "MissingAtomAssessment",
    "MissingAtomOptions",
    "PeptideOmegaAssessment",
    "RamachandranAssessment",
    "Severity_ERROR",
    "Severity_INFO",
    "Severity_WARNING",
    "Status_ERROR",
    "Status_FAIL",
    "Status_NOT_APPLICABLE",
    "Status_PASS",
    "Status_WARN",
    "ValenceAssessment",
    "__version__",
    "__version_info__",
    "make_protein_geometry_suite",
    "make_protein_health_suite",
    "to_json",
    "worst_status",
]
```

- [ ] **Step 5: Build and run the Python tests and lint**

Run: `cmake --build build/debug -j8 && PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python -q`
Expected: `77 passed, 1 skipped` (14 new).

Run: `ruff check . && ruff format --check scripts tests/python && mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`
Expected: `All checks passed!`, no files to reformat, and `Success: no issues found`.

- [ ] **Step 6: Update the README**

In `README.md`, replace the paragraph at lines 9-11:

```markdown
The first assessments check protein structures: bond lengths and bond angles
against Engh & Huber (2001) targets, atom clashes, valence, and Ramachandran
outliers. Assessments combine into suites, and every result serializes to JSON.
```

with:

```markdown
The first assessments check protein structures: bond lengths and bond angles
against Engh & Huber (2001) targets, atom clashes, valence, and Ramachandran
outliers. Health checks report missing heavy atoms, chain breaks, cis and
twisted peptides, CA atoms modeled in the D form, and C-beta deviation.
Assessments combine into suites, and every result serializes to JSON.
```

Replace the paragraph at lines 133-137:

```markdown
Each assessment can also run on its own, for example
`oehealth.ClashAssessment().Run(mol)`, and takes an options struct where it has
thresholds (`BondLengthOptions`, `BondAngleOptions`, `ClashOptions`).
Molecules are assessed as given: nothing is added or changed. The valence check
needs implicit hydrogen counts, which OpenEye's readers assign by default.
```

with:

```markdown
Each assessment can also run on its own, for example
`oehealth.ClashAssessment().Run(mol)`, and takes an options struct where it has
settings (`BondLengthOptions`, `BondAngleOptions`, `ClashOptions`,
`MissingAtomOptions`, `ChainBreakOptions`, `CbetaDeviationOptions`).
Molecules are assessed as given: nothing is added or changed. The valence check
needs implicit hydrogen counts, which OpenEye's readers assign by default.

`make_protein_health_suite()` runs the `protein_geometry` suite and then five
health checks: `missing_atoms`, `chain_breaks`, `peptide_omega` (cis and
twisted peptides, classified as MolProbity's omegalyze does), `ca_chirality`,
and `cbeta_deviation` (MolProbity's cbetadev construction and its 0.25 angstrom
cutoff). Missing atoms and chain breaks are warnings by default, for screening
a structure before docking or simulation.
`make_protein_health_suite(oehealth.Severity_INFO)` lists them without changing
the status, for validating a model. A structure read from a file can be passed
as is; after deleting atoms in memory, call `oechem.OEAssignImplicitHydrogens`
first, or the valence check reports the atom where a truncated side chain now
ends.
```

and in the project structure, replace line 183:

```text
        data/                       # 1crn.pdb and a standard_geometry.cif excerpt
```

with:

```text
        data/                       # 1crn.pdb, a standard_geometry.cif excerpt, MolProbity output
```

- [ ] **Step 7: Measure scaling**

This is a measurement, not a test, and nothing from this step is committed. Write the script below to `$TMPDIR/time_health_checks.py` (outside the repository) and run it:

```python
"""Time each protein health check on crambin copied to about 2,000 and 20,000 residues."""

import sys
import time

from openeye import oechem

import oehealth


def crambin_copies(path, copies):
    """Return one molecule holding copies of crambin, each in its own chain."""
    base = oechem.OEGraphMol()
    if not oechem.OEReadMolecule(oechem.oemolistream(path), base):
        raise SystemExit(f"cannot read {path}")
    mol = oechem.OEGraphMol()
    for index in range(copies):
        copy = oechem.OEGraphMol(base)
        for atom in copy.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID(f"C{index}")
            oechem.OEAtomSetResidue(atom, residue)
        oechem.OEAddMols(mol, copy)
    return mol


def main(path):
    checks = [
        oehealth.MissingAtomAssessment(),
        oehealth.ChainBreakAssessment(),
        oehealth.PeptideOmegaAssessment(),
        oehealth.CaChiralityAssessment(),
        oehealth.CbetaDeviationAssessment(),
    ]
    timings = {}
    for copies in (43, 435):
        mol = crambin_copies(path, copies)
        for check in checks:
            # The fastest of three runs, so one-off allocation costs do not count.
            seconds = float("inf")
            for _ in range(3):
                start = time.perf_counter()
                result = check.Run(mol)
                seconds = min(seconds, time.perf_counter() - start)
            first_metric = result.metrics[0]
            timings.setdefault(check.GetName(), []).append(seconds)
            print(
                f"{46 * copies:6d} residues  {check.GetName():16s} {seconds:8.3f} s  "
                f"{first_metric.name}={first_metric.value:.0f}"
            )
    for name, (small, large) in timings.items():
        print(f"{name:16s} ratio {large / small:5.1f}")


if __name__ == "__main__":
    main(sys.argv[1])
```

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" "$TMPDIR/time_health_checks.py" tests/data/1crn.pdb`
Expected: ten timing lines and five ratio lines. Each ratio between 20,010 and 1,978 residues is roughly 10 (the prototype measured 11.7 to 12.1); a ratio near 100 means a check is quadratic, which is a defect to report, not to record. Put the ten timings and five ratios in the task report.

- [ ] **Step 8: Run the full checks**

Run: `ctest --test-dir build/debug --output-on-failure`
Expected: `100% tests passed out of 147`.

Run: `find include src tests/cpp -name '*.h' -o -name '*.cpp' | sort | xargs clang-format --dry-run --Werror`
Expected: no output.

- [ ] **Step 9: Commit**

```bash
git add swig/oehealth.i python/oehealth/__init__.py tests/python/test_protein_health.py README.md
git commit -m "Expose the protein health checks to Python and document them"
```
