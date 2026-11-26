# Ligand Geometry Assessments Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md

**Goal:** Add the `ligand_bond_lengths` and `ligand_planarity` assessments and the `ligand_geometry` suite, matching on a working copy that QuacPac normalizes (decision 14), with Python bindings and README.

**Architecture:** Plan 1 (merged) built the Allen table, the small-molecule selection, the working copy and the first-match matcher. This plan first draws the working copy with QuacPac's `OEHypervalentNormalization` and rewrites the 19 Allen rows that the normalized drawing breaks, then adds a Jacobi plane fit, planar-group perception on the working copy, the two assessments, the suite, the SWIG and Python exports and the README. Every number pinned below was measured on a prototype of this exact code on 2026-11-24.

**Tech Stack:** C++17, OpenEye OEChem, OEBio and OEQuacPac (CMake target `OpenEye::OEQuacpac`), GoogleTest, SWIG 4, pytest, Python 3.11+.

## Global Constraints

- C++17; classes and methods `PascalCase`, free functions and variables `lower_snake_case`, constants and enumerators `CAPITAL_SNAKE_CASE`; Doxygen comments in the style of the existing headers.
- No new third-party dependency beyond OEQuacPac (decision 14). The plane fit is "a self-contained Jacobi eigenvalue routine (no new dependency)".
- Options: `LigandBondLengthOptions { slop = 0.02; warning_z = 4.0; error_z = 10.0; }`, `LigandPlanarityOptions { warning_distance = 0.10; error_distance = 0.25; }`. "NaN, infinite or negative values throw `std::invalid_argument`, as does `error_z < warning_z`" (and `error_distance < warning_distance`).
- Codes `ligand_bond_length_outlier` and `ligand_planarity_outlier`. Names and descriptions exactly as the spec's table: `ligand_bond_lengths` "Compares small-molecule bond lengths with the mean values of Allen et al. (1987).", `ligand_planarity` "Reports aromatic rings and conjugated groups of small molecules that are not planar.", suite `ligand_geometry` "Small-molecule geometry: bond lengths and planarity."
- Metrics: bond lengths `n_ligands`, `n_bonds`, `n_assessed`, `n_unmatched`, `n_outliers`, `rmsz`; planarity `n_ligands`, `n_groups`, `n_assessed`, `n_outliers`, `max_distance`. When NOT_APPLICABLE the summary metric is left out.
- NOT_APPLICABLE messages exactly: "no small-molecule residues"; "no small-molecule bonds matched an Allen (1987) row"; "no matched small-molecule bonds could be measured"; "no planar groups in the small molecules"; "no planar groups could be measured".
- The input molecule is never modified. Heavy atoms only; metals (`IsMetal()`) never in an assessed bond or a planar group; non-finite measurements skipped and not counted.
- The CSV `reviewed` column holds the review date (`YYYY-MM-DD`), written by someone other than the pattern's author (Plan 1's convention, cited under Grounding).
- Commit messages carry no attribution or `Co-Authored-By` line. Never stage the untracked `examples/` directory or `CMakeUserPresets.json`.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `include/oehealth/oehealth.h`

### Spec readings this plan adopts

These settle details the spec's Design section leaves open or states by example. None changes a numbered decision.

- Decision 14 names the rows its Python probe found (41, 42, 49, 51, 162, 360, 368, 371, 620, 621, 625, 626, 627, 634, 738, and row 548's negative). The C++ prototype found three more under the same rule: row 711 (the silatrane Si-N becomes Si=N), and rows 515 and 652 (Ph3P=N+=PPh3, which QuacPac redraws from the charge-separated input as Ph3P=N-P+Ph3, so the row must accept both). Row 41 also needed a pyrazabole exclusion, because the normalized pyrazabole ring is no longer aromatic and has an N=C bond. Task 2 rewrites all 19; Task 3 adds ring exclusions to row 41 (see the correction there).
- Messages use the project's existing residue label (`atom_path` in `src/common.cpp`), so the spec's example `A:LIG401 C12-N3 1.412 A, ...` reads `A LIG 401 C12-N3 1.412 A, expected 1.334 (Allen row 412: Car-N(3) in anilines), sigma_eff 0.025, Z 3.1`. The row description is the row's bond label, a space, and its substructure text. An atom without a name (SDF, SMILES input) is shown in messages as its element symbol and index plus one (`C12`); the finding's `AtomRef` keeps the empty name.
- `amide_like` applies when the double bond's carbon is double-bonded to O, N or S and single-bonded to at least one N. Read literally, the rule would also relabel every ketone and carboxylate as amide-like with nothing taken in; the spec's list (amides, ureas, carbamates, amidines, guanidinium) all have that N.
- "Neither has a second double bond" counts triple bonds too. After normalization an azide is `N=N#N`, and the spec names azides among the groups that give no `double_bond` group.
- The spec's parenthesis "azulene gives one, for its five-membered ring" does not hold under the OpenEye aromaticity model (decision 1), which leaves azulene's fusion bond non-aromatic, so no five- or six-atom cycle of azulene has only aromatic bonds. The rule governs; the test pins that azulene gives no group, and indole gives two.
- `n_groups` counts distinct groups with at least four members; a group of three members is not a planar group for the check.
- Ring distortion test: the least-squares plane tilts toward a moved atom, which ends up about three quarters of the move from the refitted plane. On STI ring atom 18, the spec's 0.15 A and 0.30 A moves give 0.117 A and 0.230 A, both WARNING; the test adds a 0.40 A move (0.305 A) for the ERROR.
- The speed test the spec asks for (`WorkingCopy.FixtureSizes` and `WorkingCopy.SizeDoesNotGrowWithUnbondedProtein`) and the selection tests (`tests/cpp/test_small_molecules.cpp`) were delivered by Plan 1; normalization does not change the pinned working-copy sizes, so they stay as they are and run in every task's full suite.

## Grounding

- Assessment header and options struct: `include/oehealth/assessments/bond_lengths.h:8-33`.
- Options validation through the shared helper: `src/assessments/bond_lengths.cpp:9-11`, helper `src/common.cpp:112-123`; a single positive option validated inline: `src/assessments/cbeta_deviation.cpp:13-19`.
- Z score, thresholds with `meets_threshold`, finding fields, skipping non-finite values: `src/assessments/geometry_outliers.cpp:42-74`.
- Metrics, NOT_APPLICABLE status and message chosen by cause: `src/assessments/cbeta_deviation.cpp:83-96`.
- Suite factory: `src/suite.cpp:69-79`, declaration `include/oehealth/suite.h:50-52`.
- Working copy's final drawing step, replaced in Task 1: `src/ligand/working_copy.cpp:184-187`; deterministic pointer sort with NOLINT: `src/ligand/working_copy.cpp:150-156`.
- Matcher and its OpenEye aromaticity helper: `src/ligand/allen_matcher.h:21-36`, `src/ligand/allen_matcher.cpp:29-32`.
- Per-row tests and the full-molecule cross-check: `tests/cpp/test_allen_matcher.cpp:35-80`, `225-261`, `271-301`.
- Generated example table shape: `tests/cpp/allen_1987_examples.h:1-25`; generator command: `src/data/allen_1987.cpp:12-14`.
- Reviewed-row rules: `tests/python/test_allen_table.py:31-60` (ranges) and `173-180` (date check); pattern rules including the two-bond reach: `tests/python/test_allen_table.py:468-510`. Plan 1 recorded the date convention for `reviewed` (Plan 1 Global Constraints, `git show 8d019e8^:docs/hyperpowers/plans/2026-11-21-ligand-allen-table.md`, line 64).
- C++ test helpers (`read_test_molecule`, `make_residue`, `coords`, `set_coords`, `set_x_nan`, `set_all_x_nan`, `metric`, `mentions_atom`): `tests/cpp/test_helpers.h:24-46`, `85-108`, `171-189`.
- Suite test shape: `tests/cpp/test_protein_suite.cpp:22-32`.
- SWIG: `%shared_ptr` list `swig/oehealth.i:390-403`, options returned by copy `swig/oehealth.i:432-439`, `%include` list `swig/oehealth.i:454-468`; shared-library list `swig/CMakeLists.txt:14-16`.
- Python re-exports: `python/oehealth/__init__.py:559-641`; Python options test shape: `tests/python/test_protein_health.py:108-120`; fixtures: `tests/python/conftest.py:1-20`.
- CMake link line: `CMakeLists.txt:103-109`; source list `CMakeLists.txt:61-91`; test list `tests/cpp/CMakeLists.txt:11-36`.
- README sections changed in Task 8: intro `README.md:8-14`, Usage `README.md:106-175`, Project Structure `README.md:177-213`, Reference Data `README.md:243-258`.
- Plane fit: none: no existing eigen or plane-fitting code in the repository.
- Planar groups: none: no existing ring or conjugation perception in the repository.

## Commands used by every task

```bash
PY=$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)
cmake --build build/debug -j8
./build/debug/tests/cpp/oehealth_tests --gtest_filter='<Suite>.*'
ctest --test-dir build/debug --output-on-failure -j8          # about 5 minutes
PYTHONPATH=python "$PY" -m pytest tests/python -q
mypy --python-executable "$PY"
find include src tests/cpp -name '*.h' -o -name '*.cpp' | sort | xargs clang-format --dry-run --Werror
clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" <changed .cpp files>
```

Run from the repository root. `ctest` includes the per-row Allen tests, which take about 45 seconds by themselves. Before each commit run the leak scan: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py`, expecting `hits: 0`.

---

### Task 1: Draw the working copy with QuacPac's hypervalent normalization

**Risk tier:** standard — links a new OpenEye library and changes the drawing every match sees.

**Depends on:** none

**Files:**
- Modify: `CMakeLists.txt:103-109` (link `OpenEye::OEQuacpac`)
- Modify: `swig/CMakeLists.txt:14-16` (shared-library list)
- Modify: `src/ligand/working_copy.h`, `src/ligand/working_copy.cpp:1-12`, `184-187`
- Modify: `tests/cpp/test_allen_matcher.cpp:238`
- Create: `tests/cpp/test_normalization.cpp`
- Modify: `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `void OEHEALTH::ligand::prepare_for_matching(OEChem::OEMolBase& mol)` in `src/ligand/working_copy.h`: QuacPac `OEProton::OEHypervalentNormalization(mol)`, then `OEClearAromaticFlags` and `OEAssignAromaticFlags(mol, OEChem::OEAroModel::OpenEye)`. The working copy calls it after `OEFindRingAtomsAndBonds`. Tasks 2, 5 and 7 rely on it.
- `ligand::assign_openeye_aromaticity` stays in this task (the per-row tests still call it); Task 2 removes it.

**Mirror:** `src/ligand/working_copy.cpp:184-187` (the step this replaces).

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_normalization.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/working_copy.h"
#include "oehealth/context.h"

#include <oechem.h>

#include <array>
#include <string>

namespace OEHEALTH::test {

namespace {

struct Drawing {
    const char* input;
    const char* normalized;
};

// The drawings QuacPac's OEHypervalentNormalization gave on 2026-11-24
// (decision 14), as OEMolToSmiles writes them after prepare_for_matching. A
// QuacPac release that draws any of these differently fails here, before it
// can change which Allen rows match.
// clang-format off
constexpr std::array<Drawing, 20> DRAWINGS{{
    {"CS(=O)C", "CS(=O)C"},
    {"C[S+](C)[O-]", "CS(=O)C"},
    {"CS(=O)(=O)C", "CS(=O)(=O)C"},
    {"C[S+2]([O-])([O-])C", "CS(=O)(=O)C"},
    {"C[N+](=O)[O-]", "CN(=O)=O"},
    {"CN(=O)=O", "CN(=O)=O"},
    {"[O-][n+]1ccccc1", "c1ccn(=O)cc1"},
    {"O=N1=CC=CC=C1", "c1ccn(=O)cc1"},
    {"CN=[N+]=[N-]", "CN=N#N"},
    {"CN=N#N", "CN=N#N"},
    {"CC(=O)[O-]", "CC(=O)[O-]"},
    {"C[NH3+]", "C[NH3+]"},
    {"[O-]S(=O)(=O)[O-]", "[O-]S(=O)(=O)[O-]"},
    {"CN=[S+][S-]", "CN=S=S"},
    {"C[P+](C)(C)[O-]", "CP(=O)(C)C"},
    {"[O-][Cl+3]([O-])([O-])[O-]", "[O-]Cl(=O)(=O)=O"},
    {"C=[N+]=[N-]", "C=N#N"},
    {"C[N+](C)(C)[BH3-]", "[BH3]=N(C)(C)C"},
    {"C[S+](C)[CH2-]", "CS(=C)C"},
    {"C[N+](C)(C)C", "C[N+](C)(C)C"},
}};
// clang-format on

} // namespace

TEST(Normalization, PinsTheQuacPacDrawings) {
    for (const Drawing& drawing : DRAWINGS) {
        SCOPED_TRACE(drawing.input);
        OEChem::OEGraphMol mol;
        ASSERT_TRUE(OEChem::OESmilesToMol(mol, drawing.input));
        ligand::prepare_for_matching(mol);
        EXPECT_EQ(OEChem::OEMolToSmiles(mol), drawing.normalized);
    }
}

TEST(Normalization, WorkingCopyIsNormalizedAndTheInputIsNot) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "C[S+](C)[O-]"));
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(OEChem::OEMolToSmiles(copy.GetMolecule()), "CS(=O)C");
    EXPECT_EQ(OEChem::OEMolToSmiles(mol), "C[S+](C)[O-]");
}

} // namespace OEHEALTH::test
```

Add `test_normalization.cpp` to `tests/cpp/CMakeLists.txt` after `test_missing_atoms.cpp`.

- [ ] **Step 2: Run it to see it fail.** `cmake --build build/debug -j8` fails to compile: `prepare_for_matching` is not declared.

- [ ] **Step 3: Implement.** In `CMakeLists.txt`, add `OpenEye::OEQuacpac` to the PRIVATE link libraries:

```cmake
target_link_libraries(oehealth
    PUBLIC
        OpenEye::OEBio
        OpenEye::OEChem
    PRIVATE
        OpenEye::OEQuacpac
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
)
```

The target name is `OpenEye::OEQuacpac` (lower-case `pac`, as cmake-openeye defines it); it brings OESzybki, OEMMFF, OEFF, OESmirnoff, OEAmber, OEAM1BCC, OEAM1, OEMolPotential and OEOpt with it. A shared OpenEye build records the runtime libraries the extension needs, so extend `EXPECTED_LIB_VARS` in `swig/CMakeLists.txt`:

```cmake
    EXPECTED_LIB_VARS
        OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
        OEMATH_LIBRARY OEZSTD_LIBRARY OEBIO_LIBRARY OEGRID_LIBRARY
        OEQUACPAC_LIBRARY OESZYBKI_LIBRARY OEMMFF_LIBRARY OEFF_LIBRARY
        OESMIRNOFF_LIBRARY OEAMBER_LIBRARY OEAM1BCC_LIBRARY OEAM1_LIBRARY
        OEMOLPOTENTIAL_LIBRARY OEOPT_LIBRARY
```

In `src/ligand/working_copy.h`, declare the function above the class, inside `namespace OEHEALTH::ligand`:

```cpp
/// \brief Draw a molecule as the Allen patterns expect it.
///
/// QuacPac's OEHypervalentNormalization redraws charge-separated groups in
/// their hypervalent form (decision 14), then OEChem's OpenEye model
/// replaces the aromaticity (decision 1).
void prepare_for_matching(OEChem::OEMolBase& mol);
```

In `src/ligand/working_copy.cpp`, add `#include <oequacpac.h>` after the project includes (a blank line before and after it), replace the last two statements of the constructor and define the function after it:

```cpp
    OEChem::OEFindRingAtomsAndBonds(mol_);
    prepare_for_matching(mol_);
}

void prepare_for_matching(OEChem::OEMolBase& mol) {
    OEProton::OEHypervalentNormalization(mol);
    OEChem::OEClearAromaticFlags(mol);
    OEChem::OEAssignAromaticFlags(mol, OEChem::OEAroModel::OpenEye);
}
```

In `tests/cpp/test_allen_matcher.cpp`, `AllenMatcher.WorkingCopyMatchesTheFullMolecule` compares the copy with the full molecule; the full molecule must be drawn the same way. Replace line 238 (`ligand::assign_openeye_aromaticity(full);`):

```cpp
        ligand::prepare_for_matching(full);
```

- [ ] **Step 4: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='Normalization.*:AllenMatcher.*:WorkingCopy.*:AllenRows.*'`. Expected: all pass. The fixture match counts `{32, 38, 22, 142, 19}` and the working-copy sizes do not change (no fixture ligand has a group the normalization redraws), and the per-row tests still pass because they do not normalize yet. Then run the full `ctest` and the Python suite.

- [ ] **Step 5: Commit.**

```bash
git add CMakeLists.txt swig/CMakeLists.txt src/ligand/working_copy.h src/ligand/working_copy.cpp tests/cpp/test_allen_matcher.cpp tests/cpp/test_normalization.cpp tests/cpp/CMakeLists.txt
git commit -m "Draw the ligand working copy with QuacPac's hypervalent normalization"
```

---

### Task 2: Rewrite the Allen rows for the normalized drawing

**Risk tier:** standard — curated reference data; every row's selection is retested.

**Depends on:** Task 1

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (19 rows, by the one-off script below; not committed)
- Regenerate: `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/cpp/test_allen_matcher.cpp`
- Create: `tests/cpp/allen_1987_other_drawings.h`
- Modify: `src/ligand/allen_matcher.h:21-25`, `src/ligand/allen_matcher.cpp:29-32` (remove `assign_openeye_aromaticity`)

**Interfaces:**
- Consumes: `ligand::prepare_for_matching` (Task 1).
- Produces: the table every later task matches against; `ALLEN_CHARGE_SEPARATED_EXAMPLES` (76 entries) in `tests/cpp/allen_1987_other_drawings.h`. Removes `ligand::assign_openeye_aromaticity`; nothing else uses it after this task.
- The `reviewed` column of the 19 rows keeps its old date in this task; Task 3 re-reviews them.

**Mirror:** `tests/cpp/test_allen_matcher.cpp:271-301` (per-row test shape).

- [ ] **Step 1: Route the per-row tests through the normalization.** In `tests/cpp/test_allen_matcher.cpp`, change `smiles_molecule`:

```cpp
/// Parse SMILES and draw it as the working copy is drawn.
void smiles_molecule(OEChem::OEGraphMol& mol, const std::string& smiles) {
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, smiles)) << smiles;
    ligand::prepare_for_matching(mol);
}
```

- [ ] **Step 2: Run it to see it fail.** `./build/debug/tests/cpp/oehealth_tests --gtest_filter='AllenRows.*'` after building. Expected: `AllenRows.EveryUsableRowWinsForItsExample` fails for rows 41, 42, 49, 51, 162, 360, 368, 371, 620, 621, 625, 626, 627, 634, 711 and 738, each "won by row 0", with and without explicit hydrogens. `NegativeExamplesDoNotWin` passes.

- [ ] **Step 3: Add the both-drawings tests.** Create `tests/cpp/allen_1987_other_drawings.h`:

```cpp
// The usable Allen et al. (1987) rows whose example is drawn hypervalent,
// each with the same molecule drawn charge-separated, for tests only.
//
// Drawn once on 2026-11-24 (decision 14): each S, P, As, Se, Te, N, B or
// halogen atom of an example with more bonds than its neutral valence had one
// double bond to a terminal neighbour made single, with charges +1 and -1,
// until the valence fit its charge. A row added to the table with a
// hypervalent example needs an entry here.

#ifndef OEHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H
#define OEHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H

#include <array>

namespace OEHEALTH::test {

/// \brief A row's example molecule drawn the other way; atoms mapped 1 and 2 are the bond.
struct AllenOtherDrawing {
    int row;
    const char* smiles;
};

// clang-format off
inline constexpr std::array<AllenOtherDrawing, 76> ALLEN_CHARGE_SEPARATED_EXAMPLES{{
    {5, "C[As+:1](C)([CH3:2])[O-]"},
    {7, "c1ccc(cc1)[As+:1](c2ccccc2)([c:2]3ccccc3)[O-]"},
    {15, "C[As+:1](C)([OH:2])[O-]"},
    {17, "C[As+:1](C)(C)[O-:2]"},
    {21, "C[As+:1](C)(C)[S-:2]"},
    {446, "[CH3:1][O:2][S+2](C)([O-])[O-]"},
    {507, "C[P+:2](C)([CH3:1])[O-]"},
    {508, "CC[P+:2](CC)([CH2:1]C)[O-]"},
    {509, "CC(C)[P+:2](C(C)C)([CH:1](C)C)[O-]"},
    {510, "CC(C)(C)[P+:2](C(C)(C)C)([C:1](C)(C)C)[O-]"},
    {514, "c1ccc(cc1)[P+:2](c2ccccc2)([c:1]3ccccc3)[O-]"},
    {515, "c1ccc(cc1)[P+:2](c2ccccc2)([c:1]3ccccc3)[N-][P+](c4ccccc4)(c5ccccc5)c6ccccc6"},
    {517, "c1ccc(cc1)[P+]2([N-][P+]([N-][P+:2]([N-]2)(c3ccccc3)[c:1]4ccccc4)(c5ccccc5)c6ccccc6)c7ccccc7"},
    {518, "CC[S+2:2]([CH2:1]C)([O-])[O-]"},
    {519, "C[S+2:2]([CH3:1])([O-])[O-]"},
    {520, "CO[S+2:2]([CH3:1])([O-])[O-]"},
    {521, "[CH3:1][S+2:2](N)([O-])[O-]"},
    {522, "CC[S+:2]([CH2:1]C)[O-]"},
    {523, "C[S+:2]([CH3:1])[O-]"},
    {544, "C[S+2:2]([c:1]1ccccc1)([O-])[O-]"},
    {545, "CO[S+2:2]([c:1]1ccccc1)([O-])[O-]"},
    {546, "c1cc[c:1](cc1)[S+2:2](N)([O-])[O-]"},
    {547, "C[S+:2]([c:1]1ccccc1)[O-]"},
    {576, "[O-][Cl+3:1]([O-])([O-])[O-:2]"},
    {577, "[N-]1[P+]([N-][P+]([N-][P+:2]1(Cl)[Cl:1])(Cl)Cl)(Cl)Cl"},
    {588, "[N-]1[P+]([N-][P+]([N-][P+:2]1(F)[F:1])(F)F)(F)F"},
    {590, "c1ccc(cc1)[N-][S+2:2]([O-])(F)[F:1]"},
    {644, "CO[P+:2]([NH2:1])(OC)[S-]"},
    {645, "CN(C)[P+:2](c1ccccc1)([N:1](C)C)[S-]"},
    {646, "CN(C)[P+:2]([N:1](C)C)(OC)[S-]"},
    {647, "N[P+:2](N)([NH2:1])[O-]"},
    {643, "c1ccc(cc1)[P+:2](c2ccccc2)([NH2:1])[O-]"},
    {649, "C[N:1]1[P+:2](N([P+]1(C)[S-])C)(C)[S-]"},
    {650, "N[P+:2]1([N-][P+]([N-][P+]([N-]1)(N)N)(N)N)[NH2:1]"},
    {651, "C1CN1[P+]2([N-][P+]([N-][P+:2]([N-]2)([N:1]3CC3)N4CC4)(N5CC5)N6CC6)N7CC7"},
    {652, "c1ccc(cc1)[P+:2](c2ccccc2)(c3ccccc3)[N-:1][P+](c4ccccc4)(c5ccccc5)c6ccccc6"},
    {653, "C[N-:1][P+:2](c1ccccc1)(c2ccccc2)c3ccccc3"},
    {654, "[N-:1]1[P+]([N-][P+]([N-][P+:2]1(Cl)Cl)(Cl)Cl)(Cl)Cl"},
    {655, "[N-]1[P+:2]([N-:1][S+]([N-][P+]1(Cl)Cl)Cl)(Cl)Cl"},
    {656, "C[S+2:2]([NH2:1])([O-])[O-]"},
    {657, "C[NH:1][S+2:2](C)([O-])[O-]"},
    {658, "C[N:1](C)[S+2:2](C)([O-])[O-]"},
    {663, "c1ccc(cc1)[P+]2([N-:1][S:2][N-][S+]=N2)c3ccccc3"},
    {664, "CC(C)(C)[N-:1][S+:2]=NC(C)(C)C"},
    {684, "C[O:1][P+:2]([O-])([O-])[O-]"},
    {685, "O[P+:2]([OH:1])([O-])[O-]"},
    {686, "CO[P+:2]([O-])([O-])[O:1]C"},
    {687, "CO[P+:2]([O-])(OC)[O:1]C"},
    {688, "c1ccc(cc1)O[P+:2]([O-])(Oc2ccccc2)[O:1]c3ccccc3"},
    {689, "C[P+:2](C)([OH:1])[O-]"},
    {690, "CO[P+:2](C)([O-])[O:1]C"},
    {691, "CO[P+]1([N-][P+]([N-][P+:2]([N-]1)([O:1]C)OC)(OC)OC)OC"},
    {692, "CO[P+:2]([O-:1])([O-])[O-]"},
    {693, "O[P+:2](O)([O-:1])[O-]"},
    {694, "CO[P+:2]([O-:1])([O-])OC"},
    {695, "CO[P+:2]([O-:1])(OC)OC"},
    {696, "C[P+:2](C)(C)[O-:1]"},
    {697, "N[P+:2](N)(N)[O-:1]"},
    {698, "c1ccc(cc1)[P+:2](c2ccccc2)(N)[O-:1]"},
    {699, "C[P+:2](C)(O)[O-:1]"},
    {700, "CO[P+:2](C)([O-:1])OC"},
    {702, "C[O:1][S+2:2](C)([O-])[O-]"},
    {703, "C[O:1][S+2:2](c1ccccc1)([O-])[O-]"},
    {701, "C[O:1][S+2:2](C(F)(F)F)([O-])[O-]"},
    {704, "C[S+2:2](C)([O-])[O-:1]"},
    {706, "C[S+2:2](N)([O-])[O-:1]"},
    {705, "N[S+2:2](N)([O-])[O-:1]"},
    {707, "CO[S+2:2](C)([O-])[O-:1]"},
    {708, "[O-][S+2:2]([O-:1])([O-])[O-]"},
    {709, "C[S+:2](C)[O-:1]"},
    {718, "C[P+:1](C)([P+:2](C)(C)[S-])[S-]"},
    {723, "C[P+:1](C)(C)[S-:2]"},
    {724, "CO[P+:1](C)(OC)[S-:2]"},
    {725, "CO[P+:1](OC)(OC)[S-:2]"},
    {726, "C[P+:1](C)(C)[Se-:2]"},
    {733, "CC(C)(C)c1cc(c(c(c1)C(C)(C)C)N=[S+:1][S-:2])C(C)(C)C"},
}};
// clang-format on

} // namespace OEHEALTH::test

#endif // OEHEALTH_TESTS_ALLEN_1987_OTHER_DRAWINGS_H
```

In `tests/cpp/test_allen_matcher.cpp`, add `#include "allen_1987_other_drawings.h"` after `#include "allen_1987_examples.h"`, and add these two tests before `TEST(AllenMatcher, FixtureMatchCountsWithTheCuratedTable)`:

```cpp
TEST(AllenRows, ChargeSeparatedDrawingsNameUsableRowsInTableOrder) {
    std::size_t next = 0;
    for (const AllenOtherDrawing& drawing : ALLEN_CHARGE_SEPARATED_EXAMPLES) {
        while (next < ALLEN_EXAMPLES.size() && ALLEN_EXAMPLES.at(next).row != drawing.row) {
            ++next;
        }
        ASSERT_LT(next, ALLEN_EXAMPLES.size())
            << "row " << drawing.row << " out of order or unusable";
        EXPECT_NE(std::string(drawing.smiles), ALLEN_EXAMPLES.at(next).example_smiles);
        ++next;
    }
}

TEST(AllenRows, EveryRedrawnRowWinsForTheOtherDrawing) {
    // Decision 14: a group drawn charge-separated or hypervalent gives the same
    // row. Examples the normalization redraws are tried in their normalized
    // drawing; examples drawn hypervalent are tried charge-separated.
    std::vector<std::pair<int, std::string>> drawings;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        OEChem::OEGraphMol as_written;
        ASSERT_TRUE(OEChem::OESmilesToMol(as_written, example.example_smiles));
        OEChem::OEGraphMol normalized(as_written);
        ligand::prepare_for_matching(normalized);
        OEChem::OEAssignAromaticFlags(as_written, OEChem::OEAroModel::OpenEye);
        const std::string redrawn = OEChem::OEMolToSmiles(normalized);
        if (redrawn != OEChem::OEMolToSmiles(as_written)) {
            drawings.emplace_back(example.row, redrawn);
        }
    }
    for (const AllenOtherDrawing& drawing : ALLEN_CHARGE_SEPARATED_EXAMPLES) {
        drawings.emplace_back(drawing.row, drawing.smiles);
    }
    std::vector<std::string> failures;
    for (const auto& [row, smiles] : drawings) {
        for (const bool explicit_hydrogens : {false, true}) {
            const int winner = winning_row_for(smiles, explicit_hydrogens);
            if (winner != row) {
                failures.push_back("row " + std::to_string(row) + " drawn " + smiles +
                                   (explicit_hydrogens ? " (explicit H)" : "") + ": won by row " +
                                   std::to_string(winner));
            }
        }
    }
    EXPECT_EQ(drawings.size(), 107U);
    EXPECT_TRUE(failures.empty()) << ::testing::PrintToString(failures);
}
```

The 107 drawings are the 31 examples the normalization redraws plus the 76 charge-separated drawings. Build and run `AllenRows.*`. Expected: `EveryRedrawnRowWinsForTheOtherDrawing` also fails, for rows 515 and 652 drawn charge-separated ("won by row 0"), besides the failures of Step 2.

- [ ] **Step 4: Rewrite the rows.** Save this one-off script outside the repository (for example `$TMPDIR/rewrite_decision_14.py`) and run it once: `python3 "$TMPDIR/rewrite_decision_14.py" src/data/allen_1987_organic_bonds.csv`. It replaces each old field by exact text and stops if any old text is not found exactly once. Fields with commas are quoted, as CSV requires.

```python
"""Replace SMARTS (and one negative) of rows rewritten for decision 14, by exact text."""
import sys
path = sys.argv[1]
REPLACEMENTS = [
    (",41,[#5X4:1]-[#7X3:2]=[#6],", ",41,[#5X4:1]~[#7X3;!$([#7]~[#7]~[#5X4]):2]=[#6],"),
    (",42,[#5X4:1]1-[#7X3:2]:[#7X3]-[#5X4]-[#7X3]:[#7X3]-1,", ",42,[#5X4:1]1~[#7X3:2]~[#7X3]~[#5X4]~[#7X3]~[#7X3]~1,"),
    (",49,[#5X4:1]-[#15:2],", ",49,[#5X4:1]~[#15:2],"),
    (",51,[#5X4:1]-[#16X3:2],", ",51,[#5X4:1]~[#16X3:2],"),
    (",162,[c;x2:1]1:[c;x2:2]:[nX2;x2]:[o;x2]:[nX3+;x2](-[OX1-]):1,", ",162,[c;x2:1]1:[c;x2:2]:[nX2;x2]:[o;x2]:[nX3;x2](~[OX1]):1,"),
    (",360,[c;!$(c1aaaaa1):1]1:[#7X3+:2](-[OX1-]):[#8X2]:[nX2]:[c;!$(c1aaaaa1)]:1,", ",360,[c;!$(c1aaaaa1):1]1:[#7X3:2](~[OX1]):[#8X2]:[nX2]:[c;!$(c1aaaaa1)]:1,"),
    (",368,[c;!$(c1aaaaa1):1]1:[nX2:2]:[#8X2]:[#7X3+]:[c;!$(c1aaaaa1)]:1,", ",368,[c;!$(c1aaaaa1):1]1:[nX2:2]:[#8X2]:[#7X3]:[c;!$(c1aaaaa1)]:1,"),
    (",371,[c:1]:[#7X3+;$([#7+]1:c:n:c:c:c:1):2]-[OX1-],", ",371,[c:1]:[#7X3;$([#7]1:c:n:c:c:c:1):2]~[OX1],"),
    (",515,[c;$(c1ccccc1):1]-[PX4:2](-[c;$(c1ccccc1)])(-[c;$(c1ccccc1)])=[NX2+]=[PX4],", ',515,"[c;$(c1ccccc1):1]-[PX4:2](-[c;$(c1ccccc1)])(-[c;$(c1ccccc1)])~[NX2;$([#7+](=[PX4])=[PX4]),$([#7+0](=[PX4])-[PX4+])]",'),
    (",548,[c;$(c1aaaaa1):1]-[SX3+;!$([#16]-[OX1-]):2],c1ccc(cc1)[S+:2](c1ccccc1)[c:1]1ccccc1,C[S+:2]([O-])[c:1]1ccccc1,", ",548,[c;$(c1aaaaa1):1]-[SX3+:2],c1ccc(cc1)[S+:2](c1ccccc1)[c:1]1ccccc1,C[S:2](=O)[c:1]1ccccc1,"),
    (",620,[#7X2:1]~[#7X2+:2]~[#7X1],", ",620,[#7X2:1]~[#7X2:2]~[#7X1],"),
    (",621,[#7X2+:1](~[#7X2])~[#7X1:2],", ",621,[#7X2:1](~[#7X2])~[#7X1:2],"),
    (",625,[#7X3+:1]1(-[OX1-]):[#8X2:2]:[nX2]:c:[c;!$(c1aaaaa1)]:1,", ",625,[#7X3:1]1(~[OX1]):[#8X2:2]:[nX2]:c:[c;!$(c1aaaaa1)]:1,"),
    (",626,[nX3+;$(n1ccccc1):1]-[OX1-:2],", ",626,[nX3;$(n1ccccc1):1]~[OX1:2],"),
    (",627,[#7X3+:1]1(-[OX1-:2]):[#8X2]:[nX2]:c:[c;!$(c1aaaaa1)]:1,", ",627,[#7X3:1]1(~[OX1:2]):[#8X2]:[nX2]:c:[c;!$(c1aaaaa1)]:1,"),
    (",634,[nX2:1]1:[o:2]:[#7X3+](-[OX1-]):c:[c;!$(c1aaaaa1)]:1,", ",634,[nX2:1]1:[o:2]:[#7X3](~[OX1]):c:[c;!$(c1aaaaa1)]:1,"),
    (",652,[NX2+:1](=[PX4:2](-[c;$(c1ccccc1)])(-[c;$(c1ccccc1)])-[c;$(c1ccccc1)])=[PX4],", ',652,"[NX2;$([#7+](=[PX4])=[PX4]),$([#7+0](=[PX4])-[PX4+]):1]~[PX4:2](-[c;$(c1ccccc1)])(-[c;$(c1ccccc1)])-[c;$(c1ccccc1)]",'),
    (",711,[OX2:1]-[SiX5:2](-[OX2])(-[OX2])(-[#7])-[#6],", ",711,[OX2:1]-[SiX5:2](-[OX2])(-[OX2])(~[#7])-[#6],"),
    (",738,[SX2:1](=[!#1])-[#52:2],", ",738,[SX2:1](=[!#1])~[#52:2],"),
]
with open(path, encoding="utf-8", newline="") as handle:
    text = handle.read()
for old, new in REPLACEMENTS:
    if text.count(old) != 1:
        sys.exit(f"expected exactly one {old!r}")
    text = text.replace(old, new)
with open(path, "w", encoding="utf-8", newline="") as handle:
    handle.write(text)
```

What each change does, for the reviewer in Task 3:

| Row | Change |
|---|---|
| 41 | B-N bond `~` (the adduct is now `B=N`); N excludes the pyrazabole N, which after normalization also has an `N=C` bond |
| 42 | pyrazabole ring bonds `~`: the normalized ring is no longer aromatic |
| 49, 51 | B-P and B-S bonds `~` (now `B=P`, `B=S`) |
| 162, 360, 625, 627, 634 | furoxan N-oxide N without charge, its O by `~[OX1]` (now `n(=O)`) |
| 368 | furoxan N-oxide N without charge; its O is three bonds from the bond, beyond the reach rule, so it is not written |
| 371 | pyrimidine N-oxide without charges, O by `~` |
| 515, 652 | Ph3P=N+=PPh3 accepts both drawings: `N+` with two `=P`, or neutral N with `=P` and `-P+` |
| 548 | the dead `!$([#16]-[OX1-])` dropped (a charge-separated sulfoxide never reaches the patterns); the negative is the sulfoxide in its normalized drawing |
| 620, 621 | azide N without charge (now `N=N#N`) |
| 626 | pyridine N-oxide without charges, O by `~` |
| 711 | silatrane Si-N bond `~` (now `Si=N`) |
| 738 | S-Te bond `~` (now `S=Te`) |

Then regenerate:

```bash
python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h
```

- [ ] **Step 5: Remove the old aromaticity helper.** Nothing calls `ligand::assign_openeye_aromaticity` any more. Delete its declaration and comment from `src/ligand/allen_matcher.h` and its definition from `src/ligand/allen_matcher.cpp`, and change the sentence in the `first_matching_rows` comment that says ``mol`` must carry OpenEye aromaticity to:

```cpp
/// and 2 on the bond's two atoms, in either order. ``mol`` must be drawn by
/// prepare_for_matching. Throws std::logic_error when any row's SMARTS does
/// not parse, which is a defect in the generated table; every row is compiled
/// before matching starts, so the error does not depend on the molecule.
```

- [ ] **Step 6: Run the tests.** Build, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='AllenRows.*:AllenMatcher.*:Normalization.*'`: all pass, and `FixtureMatchCountsWithTheCuratedTable` still gives `{32, 38, 22, 142, 19}`. Then the Python suite: `test_allen_table.py::test_usable_rows_follow_the_pattern_rules` and `test_generate_allen_1987.py` must pass. Then the full `ctest`.

- [ ] **Step 7: Commit.**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/cpp/allen_1987_other_drawings.h tests/cpp/test_allen_matcher.cpp src/ligand/allen_matcher.h src/ligand/allen_matcher.cpp
git commit -m "Rewrite 19 Allen rows for the normalized drawing and test both drawings"
```

---

### Task 3: Review the rewritten rows

**Risk tier:** high — writes the `reviewed` dates, the durable record that each pattern had an independent review, and corrects row 41.

**Depends on:** Task 2

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (row 41's `smarts` and `negative_smiles`, Part A; `reviewed` of 19 rows, Part B)
- Regenerate: `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h` (Part A only)
- Modify: `tests/python/test_allen_table.py` (Part B)

**Interfaces:**
- Consumes: the rows rewritten in Task 2.
- Produces: the corrected row 41; `DECISION_14_ROWS` in `tests/python/test_allen_table.py`.

**Mirror:** `tests/python/test_allen_table.py:173-180`.

Correction (2026-11-25): the first independent review of this task (BLOCKED, ledger) found that Task 2's row 41 pattern also matches B-N bonds of heteroaromatic borane and BF3 adducts (pyridine, DMAP, imidazole, benzimidazole, pyrazole, thiazole). QuacPac redraws such an adduct as B=N, which takes away the ring's aromaticity, so the ring's C=N matches `=[#6]`. The old pipeline matched none of these bonds, and the paper gives azole B-N bonds their own row (42) with a shorter mean. The human partner chose to correct the pattern. Part A adds three single-ring exclusions on row 41's N: a six-membered ring with three double bonds (pyridine-like), and two five-membered rings with two double bonds and an NH, O or S in the ring (imidazole, oxazole, thiazole and pyrazole types). The controller checked on a prototype that the corrected pattern passes `pattern_problems`, leaves pyridine, DMAP, quinoline, pyrimidine, imidazole, 1-methylimidazole, benzimidazole, oxazole, pyrazole and thiazole adducts unmatched, still matches the row's example, an aryl imine adduct, two oxazolines and BODIPY, and leaves every per-row test and fixture count unchanged. This does not alter decision 14.

The task runs as two dispatches. Part A (Steps A1-A3) is a transcription by a fresh implementer. Part B (Steps 1-5) is the review, by a different fresh subagent. The replacement patterns, including the corrected row 41, were written by the author of this plan, and Tasks 2 and 3A only transcribe them. The reviewer must be independent of all of them: Part B's implementer is a fresh subagent that is neither the plan's author nor the implementer of Task 2 or Part A, and its report states that it wrote none of the 19 patterns. The controller records that statement in the ledger before the task is approved.

- [ ] **Step A1: Correct row 41.** Run this one-off script once, saved outside the repository (for example `$TMPDIR/correct_row_41.py`), as `python3 "$TMPDIR/correct_row_41.py" src/data/allen_1987_organic_bonds.csv`. It replaces row 41's SMARTS (quoted, because it contains commas) and adds a pyridine-BF3 negative; it stops if the old text is not found exactly once.

```python
"""Add ring exclusions to Allen row 41 and give it a negative example."""
import sys

path = sys.argv[1]
OLD = ",41,[#5X4:1]~[#7X3;!$([#7]~[#7]~[#5X4]):2]=[#6],CC=[N+:2](C)[B-:1](F)(F)F,,"
NEW = (
    ',41,"[#5X4:1]~[#7X3;!$([#7]~[#7]~[#5X4])'
    ";!$([#7]1=[#6]-,:[#6,#7]=,:[#6,#7]-,:[#6,#7]=,:[#6,#7]-,:1)"
    ";!$([#7]1=[#6,#7]-,:[#7X3,#8X2,#16X2]-,:[#6,#7]=,:[#6,#7]-,:1)"
    ";!$([#7]1=[#6,#7]-,:[#6,#7]=,:[#6,#7]-,:[#7X3,#8X2,#16X2]-,:1)"
    ':2]=[#6]",CC=[N+:2](C)[B-:1](F)(F)F,F[B-:1](F)(F)[n+:2]1ccccc1,'
)
with open(path, encoding="utf-8", newline="") as handle:
    text = handle.read()
if text.count(OLD) != 1:
    sys.exit("expected exactly one row 41 with the Task 2 pattern")
with open(path, "w", encoding="utf-8", newline="") as handle:
    handle.write(text.replace(OLD, NEW))
```

Then regenerate:

```bash
python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h
```

`git diff --stat` shows the CSV and the two generated files only; the CSV diff is the one row 41 line.

- [ ] **Step A2: Run the tests.** Build, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='AllenRows.*:AllenMatcher.*:Normalization.*'`: 12 pass, including `NegativeExamplesDoNotWin` on the new negative, and `FixtureMatchCountsWithTheCuratedTable` still gives `{32, 38, 22, 142, 19}`. Then `PYTHONPATH=python "$PY" -m pytest tests/python/test_allen_table.py tests/python/test_generate_allen_1987.py -q`: all pass. Then the full `ctest`.

- [ ] **Step A3: Commit.**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h
git commit -m "Exclude heteroaromatic borane adducts from Allen row 41"
```

Part B starts here.

- [ ] **Step 1: Write the failing test.** In `tests/python/test_allen_table.py`, after `REVIEWED_ROWS`, add:

```python
# Rows rewritten for decision 14 (the working copy is drawn with QuacPac's
# hypervalent normalization), re-reviewed after the rewrite.
DECISION_14_ROWS = {
    "41", "42", "49", "51", "162", "360", "368", "371", "515", "548",
    "620", "621", "625", "626", "627", "634", "652", "711", "738",
}
DECISION_14_REVIEW = "2026-11-25"
```

and after `test_reviewed_rows_carry_a_review_date`:

```python
def test_decision_14_rows_were_reviewed_after_the_rewrite() -> None:
    rows = {row["row"]: row for row in load_rows()}
    for number in sorted(DECISION_14_ROWS, key=int):
        assert rows[number]["reviewed"] >= DECISION_14_REVIEW, number
```

Run `PYTHONPATH=python "$PY" -m pytest tests/python/test_allen_table.py -q -k decision_14`. Expected: FAIL on row 41 (reviewed `2026-11-22`). If ruff's formatter wants the set on one item per line, accept its layout.

- [ ] **Step 2: Review each row.** For each of the 19 rows, read the row's `Bond` and `Substructure` and its SMARTS, run the example through the normalization and confirm the pattern describes the row's bonds in that drawing and nothing broader than the row's description. A one-off way to see the drawings (not committed):

```bash
PYTHONPATH=python "$PY" - <<'EOF'
import csv
from openeye import oechem, oequacpac
for row in csv.DictReader(open("src/data/allen_1987_organic_bonds.csv", encoding="utf-8")):
    if row["row"] in {"41","42","49","51","162","360","368","371","515","548","620","621","625","626","627","634","652","711","738"}:
        for column in ("example_smiles", "negative_smiles"):
            if row[column]:
                mol = oechem.OEGraphMol(); oechem.OESmilesToMol(mol, row[column])
                oequacpac.OEHypervalentNormalization(mol)
                print(row["row"], row["Bond"], row["Substructure"], column[:3], oechem.OEMolToSmiles(mol), row["smarts"])
EOF
```

A row whose pattern does not fit its description is a finding: stop and report it (BLOCKED) with the row and the reason, rather than editing the pattern.

- [ ] **Step 3: Set the review date.** Set `reviewed` to today's date (`YYYY-MM-DD`, at least `2026-11-25`) on the 19 rows, editing only that field.

- [ ] **Step 4: Run the tests.** The Python suite passes, including `test_generate_allen_1987.py` (the generated files do not change: `git status` shows only the CSV and the test file).

- [ ] **Step 5: Commit.**

```bash
git add tests/python/test_allen_table.py src/data/allen_1987_organic_bonds.csv
git commit -m "Review the Allen rows rewritten for the normalized drawing"
```

---

### Task 4: Least-squares plane fit

**Risk tier:** standard — new numerical code that the planarity check trusts.

**Depends on:** none

**Files:**
- Create: `src/geometry/plane_fit.h`, `src/geometry/plane_fit.cpp`
- Create: `tests/cpp/test_plane_fit.cpp`
- Modify: `CMakeLists.txt` (source list), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces, in `namespace OEHEALTH::geometry`: `struct SymmetricEigen { std::array<double, 3> values; std::array<std::array<double, 3>, 3> vectors; }`; `SymmetricEigen symmetric_eigen(const std::array<std::array<double, 3>, 3>& matrix)`; `struct PlaneDistances { double max_distance = 0.0; double rms_distance = 0.0; }`; `PlaneDistances plane_distances(const std::vector<std::array<double, 3>>& points)`. Task 7 uses `plane_distances`.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_plane_fit.cpp`:

```cpp
#include <gtest/gtest.h>

#include "geometry/plane_fit.h"

#include <array>
#include <cmath>
#include <vector>

namespace OEHEALTH::test {

using Matrix = std::array<std::array<double, 3>, 3>;

TEST(SymmetricEigen, DiagonalMatrixGivesSortedValuesAndAxes) {
    const auto eigen =
        geometry::symmetric_eigen(Matrix{{{3.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 2.0}}});
    EXPECT_DOUBLE_EQ(eigen.values[0], 1.0);
    EXPECT_DOUBLE_EQ(eigen.values[1], 2.0);
    EXPECT_DOUBLE_EQ(eigen.values[2], 3.0);
    EXPECT_DOUBLE_EQ(std::fabs(eigen.vectors[0][1]), 1.0);
    EXPECT_DOUBLE_EQ(std::fabs(eigen.vectors[2][0]), 1.0);
}

TEST(SymmetricEigen, VectorsSatisfyTheEigenEquation) {
    const Matrix m{{{4.0, 1.0, 2.0}, {1.0, 3.0, 0.5}, {2.0, 0.5, 5.0}}};
    const auto eigen = geometry::symmetric_eigen(m);
    EXPECT_LE(eigen.values[0], eigen.values[1]);
    EXPECT_LE(eigen.values[1], eigen.values[2]);
    EXPECT_NEAR(eigen.values[0] + eigen.values[1] + eigen.values[2], 12.0, 1e-12);
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& v = eigen.vectors[i];
        EXPECT_NEAR(v[0] * v[0] + v[1] * v[1] + v[2] * v[2], 1.0, 1e-12);
        for (std::size_t row = 0; row < 3; ++row) {
            const double mv = m[row][0] * v[0] + m[row][1] * v[1] + m[row][2] * v[2];
            EXPECT_NEAR(mv, eigen.values[i] * v[row], 1e-10);
        }
    }
}

TEST(PlaneDistances, PointsInAPlaneAreAtZero) {
    const std::vector<std::array<double, 3>> points{
        {0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {1.0, 1.0, 1.0}, {0.0, 1.0, 1.0}, {0.5, 0.3, 1.0}};
    const auto fit = geometry::plane_distances(points);
    EXPECT_NEAR(fit.max_distance, 0.0, 1e-12);
    EXPECT_NEAR(fit.rms_distance, 0.0, 1e-12);
}

TEST(PlaneDistances, OnePointAboveASquare) {
    // Four corners at z = 0 and the centre at z = h: the plane sits at
    // z = h / 5, so the centre is 4h / 5 away and each corner h / 5.
    const double h = 0.5;
    const std::vector<std::array<double, 3>> points{
        {-1.0, -1.0, 0.0}, {1.0, -1.0, 0.0}, {1.0, 1.0, 0.0}, {-1.0, 1.0, 0.0}, {0.0, 0.0, h}};
    const auto fit = geometry::plane_distances(points);
    EXPECT_NEAR(fit.max_distance, 0.8 * h, 1e-12);
    EXPECT_NEAR(fit.rms_distance, std::sqrt((4.0 * 0.01 + 0.16) / 5.0), 1e-12);
}

TEST(PlaneDistances, CollinearAndCoincidentPointsAreAtZero) {
    const std::vector<std::array<double, 3>> line{
        {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0}, {3.5, 3.5, 3.5}};
    EXPECT_NEAR(geometry::plane_distances(line).max_distance, 0.0, 1e-12);
    const std::vector<std::array<double, 3>> same(4, {1.0, 2.0, 3.0});
    EXPECT_EQ(geometry::plane_distances(same).max_distance, 0.0);
}

} // namespace OEHEALTH::test
```

Add `test_plane_fit.cpp` to `tests/cpp/CMakeLists.txt` after `test_peptide_omega.cpp`.

- [ ] **Step 2: Run it to see it fail.** The build fails: `geometry/plane_fit.h` not found.

- [ ] **Step 3: Implement.** Create `src/geometry/plane_fit.h`:

```cpp
#ifndef OEHEALTH_SRC_GEOMETRY_PLANE_FIT_H
#define OEHEALTH_SRC_GEOMETRY_PLANE_FIT_H

#include <array>
#include <vector>

namespace OEHEALTH::geometry {

/// \brief Eigenvalues of a symmetric 3x3 matrix, ascending, with unit eigenvectors.
struct SymmetricEigen {
    std::array<double, 3> values;
    std::array<std::array<double, 3>, 3> vectors; ///< vectors[i] belongs to values[i].
};

/// \brief Diagonalize a symmetric 3x3 matrix with cyclic Jacobi rotations.
///
/// Self-contained so that no linear-algebra dependency is added and the
/// result depends only on the input. Only the upper triangle is read.
SymmetricEigen symmetric_eigen(const std::array<std::array<double, 3>, 3>& matrix);

/// \brief Distances of points from their least-squares plane.
struct PlaneDistances {
    double max_distance = 0.0;
    double rms_distance = 0.0;
};

/// \brief Fit the least-squares plane through points and measure their distances from it.
///
/// The plane passes through the centroid, normal to the eigenvector of the
/// smallest eigenvalue of the points' covariance matrix. Collinear or
/// coincident points lie in that plane, so every distance is 0. Points must
/// be finite and there must be at least one.
PlaneDistances plane_distances(const std::vector<std::array<double, 3>>& points);

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_PLANE_FIT_H
```

Create `src/geometry/plane_fit.cpp`:

```cpp
#include "geometry/plane_fit.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace OEHEALTH::geometry {

namespace {

/// Sweeps of the three off-diagonal rotations. A 3x3 matrix converges in
/// well under ten; the cap only guards against a pathological input.
constexpr int MAX_SWEEPS = 50;

} // namespace

SymmetricEigen symmetric_eigen(const std::array<std::array<double, 3>, 3>& matrix) {
    std::array<std::array<double, 3>, 3> a{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = i; j < 3; ++j) {
            a[i][j] = matrix[i][j];
            a[j][i] = matrix[i][j];
        }
    }
    std::array<std::array<double, 3>, 3> v{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    for (int sweep = 0; sweep < MAX_SWEEPS; ++sweep) {
        const double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if (off == 0.0) {
            break;
        }
        for (std::size_t p = 0; p < 2; ++p) {
            for (std::size_t q = p + 1; q < 3; ++q) {
                if (a[p][q] == 0.0) {
                    continue;
                }
                // The rotation that zeroes a[p][q] (Numerical Recipes, section 11.1).
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                                 (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < 3; ++k) {
                    const double akp = a[k][p];
                    const double akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const double apk = a[p][k];
                    const double aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const double vkp = v[k][p];
                    const double vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::array<std::size_t, 3> order{0, 1, 2};
    std::sort(order.begin(), order.end(),
              [&a](std::size_t x, std::size_t y) { return a[x][x] < a[y][y]; });
    SymmetricEigen result{};
    for (std::size_t i = 0; i < 3; ++i) {
        result.values[i] = a[order[i]][order[i]];
        for (std::size_t k = 0; k < 3; ++k) {
            result.vectors[i][k] = v[k][order[i]];
        }
    }
    return result;
}

PlaneDistances plane_distances(const std::vector<std::array<double, 3>>& points) {
    std::array<double, 3> centroid{0.0, 0.0, 0.0};
    for (const auto& point : points) {
        for (std::size_t k = 0; k < 3; ++k) {
            centroid[k] += point[k];
        }
    }
    for (double& component : centroid) {
        component /= static_cast<double>(points.size());
    }
    std::array<std::array<double, 3>, 3> covariance{};
    for (const auto& point : points) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = i; j < 3; ++j) {
                covariance[i][j] += (point[i] - centroid[i]) * (point[j] - centroid[j]);
            }
        }
    }
    const std::array<double, 3> normal = symmetric_eigen(covariance).vectors[0];
    PlaneDistances result;
    double sum_squares = 0.0;
    for (const auto& point : points) {
        const double distance =
            std::fabs((point[0] - centroid[0]) * normal[0] + (point[1] - centroid[1]) * normal[1] +
                      (point[2] - centroid[2]) * normal[2]);
        result.max_distance = std::max(result.max_distance, distance);
        sum_squares += distance * distance;
    }
    result.rms_distance = std::sqrt(sum_squares / static_cast<double>(points.size()));
    return result;
}

} // namespace OEHEALTH::geometry
```

Add `src/geometry/plane_fit.cpp` to `OEHEALTH_SOURCES` in `CMakeLists.txt` after `src/geometry/measure.cpp`.

- [ ] **Step 4: Run the tests.** `--gtest_filter='SymmetricEigen.*:PlaneDistances.*'`: 5 pass. Then clang-format and clang-tidy on the new files, and the full `ctest`.

- [ ] **Step 5: Commit.**

```bash
git add src/geometry/plane_fit.h src/geometry/plane_fit.cpp tests/cpp/test_plane_fit.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Add a self-contained Jacobi plane fit"
```

---

### Task 5: Planar groups of the small molecules

**Risk tier:** standard — new perception code that defines what the planarity check measures.

**Depends on:** Task 1

**Files:**
- Create: `src/ligand/planar_groups.h`, `src/ligand/planar_groups.cpp`
- Create: `tests/cpp/test_planar_groups.cpp`
- Modify: `CMakeLists.txt` (source list), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `ligand::WorkingCopy` (`GetMolecule`, `GetOriginalAtom`, `IsSmallMoleculeAtom`), normalized by Task 1.
- Produces, in `namespace OEHEALTH::ligand`: `enum class PlanarGroupKind { AROMATIC_RING, DOUBLE_BOND, AMIDE_LIKE }`; `const char* planar_group_kind_name(PlanarGroupKind kind)` returning `"aromatic_ring"`, `"double_bond"`, `"amide_like"`; `struct PlanarGroup { PlanarGroupKind kind; std::vector<const OEChem::OEAtomBase*> core; std::vector<const OEChem::OEAtomBase*> members; }` (atoms of the original molecule; members start with the core); `std::vector<PlanarGroup> find_planar_groups(const WorkingCopy& copy)`. Task 7 uses all of these.

**Mirror:** `src/ligand/working_copy.cpp:150-156` (index-ordered pointer sort with its NOLINT comment).

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_planar_groups.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

struct GroupSummary {
    std::string kind;
    std::size_t core;
    std::size_t members;

    bool operator==(const GroupSummary& other) const {
        return kind == other.kind && core == other.core && members == other.members;
    }
};

std::ostream& operator<<(std::ostream& out, const GroupSummary& group) {
    return out << group.kind << "/" << group.core << "/" << group.members;
}

/// The groups of a SMILES molecule, which is one small molecule (no residue data).
std::vector<GroupSummary> groups_of(const std::string& smiles) {
    OEChem::OEGraphMol mol;
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    std::vector<GroupSummary> out;
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        out.push_back(
            {ligand::planar_group_kind_name(group.kind), group.core.size(), group.members.size()});
    }
    return out;
}

} // namespace

TEST(PlanarGroups, BenzeneRingWithItsSubstituent) {
    EXPECT_EQ(groups_of("Cc1ccccc1"), (std::vector<GroupSummary>{{"aromatic_ring", 6, 7}}));
}

TEST(PlanarGroups, FusedRingsGiveOneGroupPerFiveOrSixRing) {
    // Naphthalene: each ring's members are its six atoms and the two atoms of
    // the other ring bonded to the fusion atoms.
    EXPECT_EQ(groups_of("c1ccc2ccccc2c1"),
              (std::vector<GroupSummary>{{"aromatic_ring", 6, 8}, {"aromatic_ring", 6, 8}}));
    // Indole: the five- and the six-membered ring.
    EXPECT_EQ(groups_of("c1ccc2[nH]ccc2c1"),
              (std::vector<GroupSummary>{{"aromatic_ring", 6, 8}, {"aromatic_ring", 5, 7}}));
    // Azulene: the OpenEye model leaves the fusion bond non-aromatic, so no
    // cycle of five or six atoms has only aromatic bonds.
    EXPECT_TRUE(groups_of("c1ccc2cccc2cc1").empty());
}

TEST(PlanarGroups, AmideReplacesItsDoubleBondGroup) {
    // N-methylacetamide: C=O core, members C, O, CH3, N and the N-methyl.
    EXPECT_EQ(groups_of("CC(=O)NC"), (std::vector<GroupSummary>{{"amide_like", 2, 5}}));
    // Guanidinium takes in the neighbours of both single-bonded nitrogens.
    EXPECT_EQ(groups_of("CN=C(NC)NC"), (std::vector<GroupSummary>{{"amide_like", 2, 7}}));
}

TEST(PlanarGroups, KetonesAndAlkenesAreDoubleBondGroups) {
    EXPECT_EQ(groups_of("CC(=O)CC"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
    EXPECT_EQ(groups_of("CC=CC"), (std::vector<GroupSummary>{{"double_bond", 2, 4}}));
}

TEST(PlanarGroups, SmallAndExcludedDoubleBondsGiveNoGroup) {
    EXPECT_TRUE(groups_of("CC=O").empty());        // three members
    EXPECT_TRUE(groups_of("CS(=O)C").empty());     // S with three heavy neighbours
    EXPECT_TRUE(groups_of("CC=C=CC").empty());     // allene: a second double bond
    EXPECT_TRUE(groups_of("CCP(=O)(C)C").empty()); // double bond to P
    EXPECT_TRUE(groups_of("CN=N#N").empty());      // azide after normalization
}

TEST(PlanarGroups, MetalsAreNeverMembers) {
    // A metal bonded to a ring atom is left out of the ring's members.
    for (const GroupSummary& group : groups_of("[Zn]c1ccccc1")) {
        EXPECT_EQ(group.members, 6U) << group;
    }
}

TEST(PlanarGroups, MembersMayLieOutsideTheSmallMolecules) {
    // 6LU7's inhibitor is bonded to Cys145 SG; the SG is a member of the
    // former double bond's group although it is a protein atom.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    bool protein_member = false;
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        for (const OEChem::OEAtomBase* atom : group.core) {
            EXPECT_TRUE(copy.IsSmallMoleculeAtom(atom));
        }
        for (const OEChem::OEAtomBase* atom : group.members) {
            protein_member = protein_member || !copy.IsSmallMoleculeAtom(atom);
        }
    }
    EXPECT_TRUE(protein_member);
}

} // namespace OEHEALTH::test
```

Add `test_planar_groups.cpp` to `tests/cpp/CMakeLists.txt` after `test_peptide_omega.cpp` (before `test_plane_fit.cpp` if Task 4 is merged).

- [ ] **Step 2: Run it to see it fail.** The build fails: `ligand/planar_groups.h` not found.

- [ ] **Step 3: Implement.** Create `src/ligand/planar_groups.h`:

```cpp
#ifndef OEHEALTH_SRC_LIGAND_PLANAR_GROUPS_H
#define OEHEALTH_SRC_LIGAND_PLANAR_GROUPS_H

#include "ligand/working_copy.h"

#include <oechem.h>

#include <vector>

namespace OEHEALTH::ligand {

/// \brief The kinds of planar group, named as in findings.
enum class PlanarGroupKind { AROMATIC_RING, DOUBLE_BOND, AMIDE_LIKE };

/// \brief The name of a kind in messages: "aromatic_ring", "double_bond" or "amide_like".
const char* planar_group_kind_name(PlanarGroupKind kind);

/// \brief A set of atoms that should lie in one plane.
struct PlanarGroup {
    PlanarGroupKind kind;
    /// Atoms of the original molecule that define the group, all small-molecule atoms.
    std::vector<const OEChem::OEAtomBase*> core;
    /// Atoms of the original molecule that are fitted: the core first, then the
    /// other members in index order. Heavy atoms that are not metals; they may
    /// lie outside the small molecules.
    std::vector<const OEChem::OEAtomBase*> members;
};

/// \brief The planar groups of the small molecules, each with at least four members.
///
/// Built on the working copy, so aromaticity and bond orders are the copy's
/// (decisions 1 and 14):
///
/// - aromatic_ring: each simple cycle of five or six atoms all of whose
///   bonds are aromatic; members are the cycle and every heavy atom bonded
///   to it.
/// - double_bond: each non-aromatic double bond between C, N, O, or S with at
///   most two heavy neighbours, where neither atom has another double or
///   triple bond; members are the two atoms and their heavy neighbours.
/// - amide_like: a double_bond group whose carbon is double-bonded to O, N or
///   S and single-bonded to at least one N, which also takes in the heavy
///   neighbours of every such N. It replaces the double_bond group, so a
///   ketone or a carboxylate stays a double_bond group.
///
/// A group whose members are the same atoms as an earlier group's is left
/// out. Aromatic rings come first, in order of their lowest atom index, then
/// the double-bond groups in bond-index order.
std::vector<PlanarGroup> find_planar_groups(const WorkingCopy& copy);

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_PLANAR_GROUPS_H
```

Create `src/ligand/planar_groups.cpp`:

```cpp
#include "ligand/planar_groups.h"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <set>

namespace OEHEALTH::ligand {

namespace {

/// Planar-group atoms are heavy atoms that are not metals.
bool is_member_element(const OEChem::OEAtomBase* atom) {
    return !atom->IsHydrogen() && !atom->IsMetal();
}

/// Whether a copy atom may be a core atom: a heavy, non-metal small-molecule atom.
bool is_core_atom(const WorkingCopy& copy, const OEChem::OEAtomBase* copy_atom) {
    return is_member_element(copy_atom) &&
           copy.IsSmallMoleculeAtom(copy.GetOriginalAtom(copy_atom));
}

std::size_t heavy_degree(const OEChem::OEAtomBase* copy_atom) {
    std::size_t count = 0;
    for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = copy_atom->GetAtoms(); nbr; ++nbr) {
        count += nbr->IsHydrogen() ? 0U : 1U;
    }
    return count;
}

/// Double and triple bonds: after normalization an azide is N=N#N, and the
/// spec keeps azides out with allenes and ketenes.
std::size_t multiple_bond_count(const OEChem::OEAtomBase* copy_atom) {
    std::size_t count = 0;
    for (OESystem::OEIter<const OEChem::OEBondBase> bond = copy_atom->GetBonds(); bond; ++bond) {
        count += bond->GetOrder() >= 2 ? 1U : 0U;
    }
    return count;
}

/// C, N and O, and S with at most two heavy neighbours (not a sulfoxide or sulfone).
bool is_double_bond_atom(const OEChem::OEAtomBase* copy_atom) {
    switch (copy_atom->GetAtomicNum()) {
        case OEChem::OEElemNo::C:
        case OEChem::OEElemNo::N:
        case OEChem::OEElemNo::O:
            return true;
        case OEChem::OEElemNo::S:
            return heavy_degree(copy_atom) <= 2;
        default:
            return false;
    }
}

/// The group's members: core atoms first, then the other atoms in original index order.
std::vector<const OEChem::OEAtomBase*> members_of(
    const WorkingCopy& copy, const std::vector<const OEChem::OEAtomBase*>& core_copy,
    const std::vector<const OEChem::OEAtomBase*>& extra_copy) {
    std::vector<const OEChem::OEAtomBase*> members;
    std::set<unsigned int> seen;
    for (const OEChem::OEAtomBase* atom : core_copy) {
        members.push_back(copy.GetOriginalAtom(atom));
        seen.insert(atom->GetIdx());
    }
    std::vector<const OEChem::OEAtomBase*> others;
    for (const OEChem::OEAtomBase* atom : extra_copy) {
        if (is_member_element(atom) && seen.insert(atom->GetIdx()).second) {
            others.push_back(copy.GetOriginalAtom(atom));
        }
    }
    // The comparator orders by atom index, not by address, so the order is deterministic.
    // NOLINTNEXTLINE(bugprone-nondeterministic-pointer-iteration-order)
    std::sort(others.begin(), others.end(),
              [](const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
                  return a->GetIdx() < b->GetIdx();
              });
    members.insert(members.end(), others.begin(), others.end());
    return members;
}

void add_neighbours(const OEChem::OEAtomBase* copy_atom,
                    std::vector<const OEChem::OEAtomBase*>& out) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = copy_atom->GetAtoms(); nbr; ++nbr) {
        out.push_back(nbr);
    }
}

/// Simple cycles of five or six core atoms joined by aromatic bonds, each once,
/// in order of their lowest copy index.
std::vector<std::vector<const OEChem::OEAtomBase*>> aromatic_cycles(const WorkingCopy& copy) {
    std::vector<std::vector<const OEChem::OEAtomBase*>> cycles;
    std::vector<const OEChem::OEAtomBase*> path;
    // Paths start at their lowest-index atom and only visit higher indices, and
    // a cycle is kept in the direction whose second atom has the lower index,
    // so each cycle is found once.
    std::function<void(const OEChem::OEAtomBase*)> extend = [&](const OEChem::OEAtomBase* atom) {
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            if (!bond->IsAromatic()) {
                continue;
            }
            const OEChem::OEAtomBase* nbr = bond->GetNbr(atom);
            if (nbr == path.front()) {
                if (path.size() >= 5 && path[1]->GetIdx() < path.back()->GetIdx()) {
                    cycles.push_back(path);
                }
                continue;
            }
            if (path.size() == 6 || nbr->GetIdx() < path.front()->GetIdx() ||
                !is_core_atom(copy, nbr) ||
                std::find(path.begin(), path.end(), nbr) != path.end()) {
                continue;
            }
            path.push_back(nbr);
            extend(nbr);
            path.pop_back();
        }
    };
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom;
         ++atom) {
        if (!atom->IsAromatic() || !is_core_atom(copy, atom)) {
            continue;
        }
        path.assign(1, atom);
        extend(atom);
    }
    return cycles;
}

} // namespace

const char* planar_group_kind_name(PlanarGroupKind kind) {
    switch (kind) {
        case PlanarGroupKind::AROMATIC_RING:
            return "aromatic_ring";
        case PlanarGroupKind::DOUBLE_BOND:
            return "double_bond";
        case PlanarGroupKind::AMIDE_LIKE:
            return "amide_like";
    }
    return "unknown";
}

std::vector<PlanarGroup> find_planar_groups(const WorkingCopy& copy) {
    std::vector<PlanarGroup> groups;
    std::set<std::vector<unsigned int>> member_sets;
    auto keep = [&](PlanarGroupKind kind, const std::vector<const OEChem::OEAtomBase*>& core_copy,
                    const std::vector<const OEChem::OEAtomBase*>& extra_copy) {
        PlanarGroup group{kind, {}, members_of(copy, core_copy, extra_copy)};
        if (group.members.size() < 4) {
            return;
        }
        std::vector<unsigned int> key;
        key.reserve(group.members.size());
        for (const OEChem::OEAtomBase* atom : group.members) {
            key.push_back(atom->GetIdx());
        }
        std::sort(key.begin(), key.end());
        if (!member_sets.insert(key).second) {
            return;
        }
        for (const OEChem::OEAtomBase* atom : core_copy) {
            group.core.push_back(copy.GetOriginalAtom(atom));
        }
        groups.push_back(std::move(group));
    };

    for (const auto& cycle : aromatic_cycles(copy)) {
        std::vector<const OEChem::OEAtomBase*> extra;
        for (const OEChem::OEAtomBase* atom : cycle) {
            add_neighbours(atom, extra);
        }
        keep(PlanarGroupKind::AROMATIC_RING, cycle, extra);
    }

    for (OESystem::OEIter<const OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond;
         ++bond) {
        if (bond->GetOrder() != 2 || bond->IsAromatic()) {
            continue;
        }
        const OEChem::OEAtomBase* a = bond->GetBgn();
        const OEChem::OEAtomBase* b = bond->GetEnd();
        if (!is_core_atom(copy, a) || !is_core_atom(copy, b) || !is_double_bond_atom(a) ||
            !is_double_bond_atom(b) || multiple_bond_count(a) != 1 || multiple_bond_count(b) != 1) {
            continue;
        }
        std::vector<const OEChem::OEAtomBase*> core{a, b};
        // Ordered by original atom index, so the order is deterministic.
        // NOLINTNEXTLINE(bugprone-nondeterministic-pointer-iteration-order)
        std::sort(core.begin(), core.end(),
                  [&copy](const OEChem::OEAtomBase* x, const OEChem::OEAtomBase* y) {
                      return copy.GetOriginalAtom(x)->GetIdx() < copy.GetOriginalAtom(y)->GetIdx();
                  });
        std::vector<const OEChem::OEAtomBase*> extra;
        add_neighbours(a, extra);
        add_neighbours(b, extra);
        const OEChem::OEAtomBase* carbon = a->GetAtomicNum() == OEChem::OEElemNo::C   ? a
                                           : b->GetAtomicNum() == OEChem::OEElemNo::C ? b
                                                                                      : nullptr;
        const OEChem::OEAtomBase* partner = carbon == a ? b : a;
        bool amide_like = false;
        if (carbon != nullptr && (partner->GetAtomicNum() == OEChem::OEElemNo::O ||
                                  partner->GetAtomicNum() == OEChem::OEElemNo::N ||
                                  partner->GetAtomicNum() == OEChem::OEElemNo::S)) {
            for (OESystem::OEIter<const OEChem::OEBondBase> single = carbon->GetBonds(); single;
                 ++single) {
                const OEChem::OEAtomBase* nbr = single->GetNbr(carbon);
                if (single->GetOrder() == 1 && !single->IsAromatic() &&
                    nbr->GetAtomicNum() == OEChem::OEElemNo::N) {
                    add_neighbours(nbr, extra);
                    amide_like = true;
                }
            }
        }
        keep(amide_like ? PlanarGroupKind::AMIDE_LIKE : PlanarGroupKind::DOUBLE_BOND, core, extra);
    }
    return groups;
}

} // namespace OEHEALTH::ligand
```

Add `src/ligand/planar_groups.cpp` to `OEHEALTH_SOURCES` after `src/ligand/allen_matcher.cpp`.

- [ ] **Step 4: Run the tests.** `--gtest_filter='PlanarGroups.*'`: 7 pass. clang-tidy on `planar_groups.cpp` must be clean (the two NOLINT lines cover the index-ordered sorts). Then the full `ctest`.

- [ ] **Step 5: Commit.**

```bash
git add src/ligand/planar_groups.h src/ligand/planar_groups.cpp tests/cpp/test_planar_groups.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Find the planar groups of small molecules on the working copy"
```

Correction (2026-11-25), decision 8 (Planar groups come from three graph rules, judged by distance to the best plane): the final whole-branch review found that the normalization of decision 14 draws amine N-oxides, aminimides and ammonium ylides with a four-coordinate nitrogen carrying a double bond (`C[N+](C)(C)[O-]` becomes `CN(=O)(C)C`, `C[N+](C)(C)[N-]C(=O)C` becomes `CC(=O)N=N(C)(C)C`, `C[N+](C)(C)[CH2-]` becomes `CN(=C)(C)C`). The `double_bond` rule accepted any N, so the tetrahedral nitrogen was fitted to a plane: an ideal trimethylamine N-oxide gave `ligand_planarity` FAIL at 1.386 A. The human partner chose to limit the rule: a `double_bond` atom that is N has at most three connections, counting heavy neighbours and hydrogens, as an S atom has at most two heavy neighbours. An iminium N (`C=[NH+]C`, three connections) still forms a group. Nitro groups (`N(=O)=O`) and nitrones (`C=N(=O)C`) have two double bonds at N after normalization and give no group under the existing second-double-bond rule; that is recorded, not changed. The spec's decision 8 item and its `double_bond` rule under `ligand_planarity` say this, and the final fix wave adds the three molecules to `PlanarGroups.SmallAndExcludedDoubleBondsGiveNoGroup` and the wording to the README.

Correction (2026-11-25), decision 8 (Planar groups come from three graph rules, judged by distance to the best plane): after the finish, the human partner asked for correct behaviour for nitro groups and nitrones, which are planar but gave no group. The `double_bond` condition "neither has a second double bond" is replaced: neither core atom may be a cumulated atom, one with two or more double or triple bonds (an aromatic bond counts by its Kekulé order) and at most two connections (heavy neighbours and hydrogens). Allenes, ketenes, isocyanates, azides and diazo compounds still give no group. A normalized nitro group gives one `double_bond` group of four members (its two N=O groups have the same members and count once), nitrones and azoxy groups give groups, and the N=O of a normalized pyridine N-oxide gives a four-member group, which Task 5's review had declined to add. The spec's `double_bond` rule, the README and `PlanarGroups` tests say this.

---

### Task 6: `ligand_bond_lengths`

**Risk tier:** standard — a new public assessment.

**Depends on:** Task 3

**Files:**
- Create: `include/oehealth/assessments/ligand_bond_lengths.h`, `src/assessments/ligand_bond_lengths.cpp`
- Create: `src/ligand/atom_labels.h`, `src/ligand/atom_labels.cpp`
- Create: `tests/cpp/test_ligand_bond_lengths.cpp`
- Modify: `include/oehealth/oehealth.h`, `CMakeLists.txt` (source list), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: the table rewritten in Task 2 and reviewed in Task 3; `ligand::WorkingCopy`, `ligand::match_allen_rows`, `ligand::BondMatch`, `data::AllenRow`; `geometry::distance`; `validate_thresholds`, `meets_threshold`, `make_atom_ref`, `atom_path`, `format_fixed`, `status_from_findings` from `src/common.h`.
- Produces: `struct OEHEALTH::LigandBondLengthOptions { double slop = 0.02; double warning_z = 4.0; double error_z = 10.0; }`; `class OEHEALTH::LigandBondLengthAssessment : public Assessment` with `explicit LigandBondLengthAssessment(const LigandBondLengthOptions& = LigandBondLengthOptions())` and `const LigandBondLengthOptions& GetOptions() const`. `std::vector<AtomRef> OEHEALTH::ligand::message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms)` in `src/ligand/atom_labels.h`, which Task 7 also uses.

**Mirror:** `src/assessments/geometry_outliers.cpp:42-74` (Z, thresholds, finding) and `src/assessments/cbeta_deviation.cpp:83-96` (metrics and NOT_APPLICABLE).

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_ligand_bond_lengths.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/allen_matcher.h"
#include "ligand/working_copy.h"
#include "oehealth/assessments/ligand_bond_lengths.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

struct FixtureCounts {
    const char* file;
    double ligands;
    double bonds;
    double assessed;
    double unmatched;
    double outliers;
};

// Measured 2026-11-24. 6LU7's three warnings are real: the inhibitor's
// isoxazole O1-N, its amide to ALA 2 and its ester C-O are long or short
// in the deposited coordinates.
constexpr std::array<FixtureCounts, 5> FIXTURES{{
    {"1A6M.pdb", 4, 55, 32, 23, 0},
    {"1IEP.pdb", 2, 82, 38, 44, 0},
    {"6LU7.pdb", 3, 33, 22, 11, 3},
    {"1IGT.pdb", 18, 238, 142, 96, 0},
    {"STI_ideal.sdf", 1, 41, 19, 22, 0},
}};

/// Move ``moved`` along the bond from ``fixed`` so that the bond's Z is ``z``.
void set_bond_z(OEChem::OEMolBase& mol, const OEChem::OEAtomBase* fixed, OEChem::OEAtomBase* moved,
                double d, double sigma_eff, double z) {
    const auto a = coords(mol, fixed);
    const auto b = coords(mol, moved);
    std::array<double, 3> unit{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double length = std::sqrt(unit[0] * unit[0] + unit[1] * unit[1] + unit[2] * unit[2]);
    const double target = d + z * sigma_eff;
    set_coords(mol, moved,
               {a[0] + unit[0] / length * target, a[1] + unit[1] / length * target,
                a[2] + unit[2] / length * target});
}

/// The findings whose two atoms are exactly ``a`` and ``b``.
std::vector<Finding> findings_for(const AssessmentResult& result, const OEChem::OEAtomBase* a,
                                  const OEChem::OEAtomBase* b) {
    std::vector<Finding> out;
    for (const Finding& finding : result.findings) {
        if (finding.atoms.size() == 2 && mentions_atom(finding, a) && mentions_atom(finding, b)) {
            out.push_back(finding);
        }
    }
    return out;
}

} // namespace

TEST(LigandBondLengths, NameAndDescription) {
    const LigandBondLengthAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ligand_bond_lengths");
    EXPECT_EQ(assessment.GetDescription(),
              "Compares small-molecule bond lengths with the mean values of Allen et al. (1987).");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().slop, 0.02);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_z, 4.0);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().error_z, 10.0);
}

TEST(LigandBondLengths, InvalidOptionsThrow) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const LigandBondLengthOptions& options :
         {LigandBondLengthOptions{nan, 4.0, 10.0}, LigandBondLengthOptions{inf, 4.0, 10.0},
          LigandBondLengthOptions{-0.01, 4.0, 10.0}, LigandBondLengthOptions{0.02, nan, 10.0},
          LigandBondLengthOptions{0.02, 4.0, inf}, LigandBondLengthOptions{0.02, -1.0, 10.0},
          LigandBondLengthOptions{0.02, 5.0, 4.0}}) {
        EXPECT_THROW(LigandBondLengthAssessment{options}, std::invalid_argument);
    }
    EXPECT_NO_THROW(LigandBondLengthAssessment(LigandBondLengthOptions{0.0, 4.0, 4.0}));
}

TEST(LigandBondLengths, FixtureCounts) {
    for (const FixtureCounts& fixture : FIXTURES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
        EXPECT_EQ(metric(result, "n_ligands"), fixture.ligands);
        EXPECT_EQ(metric(result, "n_bonds"), fixture.bonds);
        EXPECT_EQ(metric(result, "n_assessed"), fixture.assessed);
        EXPECT_EQ(metric(result, "n_unmatched"), fixture.unmatched);
        EXPECT_EQ(metric(result, "n_outliers"), fixture.outliers);
        EXPECT_GT(metric(result, "rmsz"), 0.0);
        EXPECT_EQ(result.status, fixture.outliers > 0 ? Status::WARN : Status::PASS);
    }
}

TEST(LigandBondLengths, FindingCarriesTheRowAndTheMessageNamesIt) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 3U);
    const Finding& finding = result.findings[1];
    EXPECT_EQ(finding.code, "ligand_bond_length_outlier");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    EXPECT_EQ(finding.message,
              "C 02J 1 C-C ALA 2 N 1.465 A, expected 1.334 (Allen row 323: Csp2-N(3) Csp2-Nsp2 "
              "(N planar) in: acyclic amides C*-NH-C=O), sigma_eff 0.023, Z 5.7");
    EXPECT_DOUBLE_EQ(finding.expected, 1.334);
    EXPECT_NEAR(finding.observed, 1.465, 0.0005);
    ASSERT_EQ(finding.details.size(), 4U);
    EXPECT_EQ(finding.details[0].name, "sigma");
    EXPECT_EQ(finding.details[1].name, "sigma_eff");
    EXPECT_EQ(finding.details[2].name, "n");
    EXPECT_EQ(finding.details[3].name, "allen_row");
    EXPECT_EQ(finding.details[3].value, 323.0);
    EXPECT_NEAR(finding.details[1].value,
                std::sqrt(finding.details[0].value * finding.details[0].value + 0.02 * 0.02),
                1e-12);
    EXPECT_NEAR(finding.deviation, (finding.observed - finding.expected) / finding.details[1].value,
                1e-12);
}

TEST(LigandBondLengths, StretchedBondWarnsThenErrs) {
    // STI_ideal.sdf atom 36 is the methyl carbon on ring atom 14, and its only
    // heavy neighbour, so moving it changes no other assessed bond.
    for (const auto& [z, severity] :
         {std::pair{6.0, Severity::WARNING}, std::pair{12.0, Severity::ERROR}}) {
        SCOPED_TRACE(z);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "STI_ideal.sdf");
        const OEChem::OEAtomBase* ring = mol.GetAtom(OEChem::OEHasAtomIdx(14));
        OEChem::OEAtomBase* methyl = mol.GetAtom(OEChem::OEHasAtomIdx(36));
        ASSERT_EQ(methyl->GetHvyDegree(), 1U);
        // Row 129 (Car-CH3): d 1.506, sigma 0.011.
        const double sigma_eff = std::sqrt(0.011 * 0.011 + 0.02 * 0.02);
        set_bond_z(mol, ring, methyl, 1.506, sigma_eff, z);
        const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
        ASSERT_EQ(result.findings.size(), 1U);
        const Finding& finding = result.findings.front();
        EXPECT_EQ(finding.severity, severity);
        EXPECT_TRUE(mentions_atom(finding, ring) && mentions_atom(finding, methyl));
        EXPECT_NEAR(finding.deviation, z, 1e-3); // coordinates are single precision
        EXPECT_EQ(finding.details[3].value, 129.0);
        EXPECT_EQ(result.status, severity == Severity::ERROR ? Status::FAIL : Status::WARN);
    }
}

TEST(LigandBondLengths, CrambinHasNoSmallMolecules) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule residues");
    ASSERT_EQ(result.metrics.size(), 5U);
    EXPECT_EQ(metric(result, "n_ligands"), 0.0);
    EXPECT_EQ(metric(result, "n_bonds"), 0.0);
    EXPECT_THROW(metric(result, "rmsz"), std::runtime_error);
}

TEST(LigandBondLengths, NoMatchedBondIsNotApplicable) {
    OEChem::OEGraphMol mol;
    make_residue(mol, "BrBr", "BR2"); // no Allen row describes Br-Br
    set_coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(1)), {2.28, 0.0, 0.0});
    mol.SetDimension(3);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule bonds matched an Allen (1987) row");
    EXPECT_EQ(metric(result, "n_bonds"), 1.0);
    EXPECT_EQ(metric(result, "n_unmatched"), 1.0);
    EXPECT_EQ(metric(result, "n_assessed"), 0.0);
}

TEST(LigandBondLengths, NonFiniteCoordinatesAreSkipped) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    OEChem::OEAtomBase* ring = mol.GetAtom(OEChem::OEHasAtomIdx(14));
    // Bonds to atom 14 that a row matches: they are skipped, and stay in n_bonds.
    std::size_t touching = 0;
    {
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
            touching += match.row != nullptr &&
                                (match.bond->GetBgn() == ring || match.bond->GetEnd() == ring)
                            ? 1U
                            : 0U;
        }
    }
    ASSERT_GT(touching, 0U);
    set_x_nan(mol, ring);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_bonds"), 41.0);
    EXPECT_EQ(metric(result, "n_assessed"), 19.0 - static_cast<double>(touching));
    EXPECT_TRUE(std::isfinite(metric(result, "rmsz")));

    set_all_x_nan(mol);
    const AssessmentResult none = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(none.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(none.message, "no matched small-molecule bonds could be measured");
    EXPECT_EQ(metric(none, "n_assessed"), 0.0);
}

TEST(LigandBondLengths, ZeroLengthBondIsAnError) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    OEChem::OEAtomBase* methyl = mol.GetAtom(OEChem::OEHasAtomIdx(36));
    set_coords(mol, methyl, coords(mol, mol.GetAtom(OEChem::OEHasAtomIdx(14))));
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    ASSERT_FALSE(result.findings.empty());
    EXPECT_EQ(result.status, Status::FAIL);
}

TEST(LigandBondLengths, DuplicateNamedAtomsAreNotAssessed) {
    // A second copy of an STI atom, as an alternate location the reader kept,
    // placed far out: were its bond assessed, it would be an error.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IEP.pdb");
    const AssessmentResult before = LigandBondLengthAssessment().Run(mol);
    OEChem::OEAtomBase* original = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (trimmed(OEChem::OEAtomGetResidue(atom).GetName()) == "STI" &&
            atom->GetHvyDegree() == 1 && atom->IsCarbon()) {
            original = atom;
            break;
        }
    }
    ASSERT_NE(original, nullptr);
    OEChem::OEAtomBase* neighbour = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = original->GetAtoms(); nbr; ++nbr) {
        if (!nbr->IsHydrogen()) {
            neighbour = nbr;
        }
    }
    OEChem::OEAtomBase* duplicate = mol.NewAtom(OEChem::OEElemNo::C);
    duplicate->SetName(original->GetName());
    OEChem::OEAtomSetResidue(duplicate, OEChem::OEAtomGetResidue(original));
    const auto xyz = coords(mol, neighbour);
    set_coords(mol, duplicate, {xyz[0] + 3.0, xyz[1], xyz[2]});
    mol.NewBond(neighbour, duplicate, 1);
    const AssessmentResult after = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(metric(after, "n_bonds"), metric(before, "n_bonds"));
    EXPECT_EQ(metric(after, "n_outliers"), metric(before, "n_outliers"));
    for (const Finding& finding : after.findings) {
        EXPECT_FALSE(mentions_atom(finding, duplicate));
    }
}

TEST(LigandBondLengths, MetalBondsAreNeverAssessed) {
    // 1A6M's heme iron is bonded to the four pyrrole nitrogens.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
        EXPECT_FALSE(match.bond->GetBgn()->IsMetal() || match.bond->GetEnd()->IsMetal());
    }
    std::size_t iron_bonds = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetAtomicNum() == OEChem::OEElemNo::Fe) {
            iron_bonds += atom->GetDegree();
        }
    }
    EXPECT_GT(iron_bonds, 0U);
}

TEST(LigandBondLengths, BondBetweenTwoSugarsGivesOneFinding) {
    // 1IGT's N-glycans: stretch a glycosidic bond between two NAG residues.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    OEChem::OEAtomBase* first = nullptr;
    OEChem::OEAtomBase* second = nullptr;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond && first == nullptr;
         ++bond) {
        const OEChem::OEResidue& a = OEChem::OEAtomGetResidue(bond->GetBgn());
        const OEChem::OEResidue& b = OEChem::OEAtomGetResidue(bond->GetEnd());
        if (trimmed(a.GetName()) == "NAG" && trimmed(b.GetName()) == "NAG" &&
            a.GetResidueNumber() != b.GetResidueNumber()) {
            first = bond->GetBgn();
            second = bond->GetEnd();
        }
    }
    ASSERT_NE(first, nullptr);
    set_bond_z(mol, first, second, 1.43, 0.02, 30.0);
    const AssessmentResult result = LigandBondLengthAssessment().Run(mol);
    EXPECT_EQ(findings_for(result, first, second).size(), 1U);
}

} // namespace OEHEALTH::test
```

Add `test_ligand_bond_lengths.cpp` to `tests/cpp/CMakeLists.txt` after `test_json.cpp`.

- [ ] **Step 2: Run it to see it fail.** The build fails: `oehealth/assessments/ligand_bond_lengths.h` not found.

- [ ] **Step 3: Implement.** Create `include/oehealth/assessments/ligand_bond_lengths.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H
#define OEHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for LigandBondLengthAssessment.
struct LigandBondLengthOptions {
    double slop = 0.02; ///< Angstroms, added to sigma in quadrature.
    double warning_z = 4.0;
    double error_z = 10.0;
};

/// \brief Compares small-molecule bond lengths with the mean values of
/// Allen et al. (1987).
///
/// A bond is eligible when at least one atom is in a small-molecule residue
/// and neither atom is a metal or a hydrogen. The first usable row of the
/// Allen table whose pattern matches the bond gives d and sigma;
/// sigma_eff = sqrt(sigma^2 + slop^2) and Z = (observed - d) / sigma_eff.
/// |Z| >= warning_z gives a WARNING finding and |Z| >= error_z an ERROR
/// finding, code "ligand_bond_length_outlier". An eligible bond that no row
/// matches is counted in n_unmatched and not reported.
class LigandBondLengthAssessment : public Assessment {
public:
    /// \throws std::invalid_argument for a NaN, infinite or negative value,
    ///         or error_z < warning_z.
    explicit LigandBondLengthAssessment(
        const LigandBondLengthOptions& options = LigandBondLengthOptions());

    const LigandBondLengthOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    LigandBondLengthOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_LIGAND_BOND_LENGTHS_H
```

Create `src/ligand/atom_labels.h`:

```cpp
#ifndef OEHEALTH_SRC_LIGAND_ATOM_LABELS_H
#define OEHEALTH_SRC_LIGAND_ATOM_LABELS_H

#include "oehealth/result.h"

#include <oechem.h>

#include <vector>

namespace OEHEALTH::ligand {

/// \brief Copies of atom references for messages, with a name for every atom.
///
/// SDF and SMILES input leaves atoms unnamed, so an unnamed atom is shown as
/// its element symbol and its index plus one (C12). Findings keep the real,
/// empty name; only messages use these.
std::vector<AtomRef> message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms);

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_ATOM_LABELS_H
```

Create `src/ligand/atom_labels.cpp`:

```cpp
#include "ligand/atom_labels.h"

#include "common.h"

#include <string>

namespace OEHEALTH::ligand {

std::vector<AtomRef> message_refs(const std::vector<const OEChem::OEAtomBase*>& atoms) {
    std::vector<AtomRef> refs;
    refs.reserve(atoms.size());
    for (const OEChem::OEAtomBase* atom : atoms) {
        AtomRef ref = make_atom_ref(atom);
        if (ref.atom_name.empty()) {
            ref.atom_name = std::string(OEChem::OEGetAtomicSymbol(atom->GetAtomicNum())) +
                            std::to_string(atom->GetIdx() + 1);
        }
        refs.push_back(std::move(ref));
    }
    return refs;
}

} // namespace OEHEALTH::ligand
```

Create `src/assessments/ligand_bond_lengths.cpp`:

```cpp
#include "oehealth/assessments/ligand_bond_lengths.h"

#include "common.h"
#include "geometry/measure.h"
#include "ligand/allen_matcher.h"
#include "ligand/atom_labels.h"
#include "ligand/working_copy.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace OEHEALTH {

LigandBondLengthAssessment::LigandBondLengthAssessment(const LigandBondLengthOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.slop) || options_.slop < 0.0) {
        throw std::invalid_argument("ligand bond length slop must be finite and not negative");
    }
    validate_thresholds("ligand bond length", options_.warning_z, options_.error_z);
}

const LigandBondLengthOptions& LigandBondLengthAssessment::GetOptions() const { return options_; }

std::string LigandBondLengthAssessment::GetName() const { return "ligand_bond_lengths"; }

std::string LigandBondLengthAssessment::GetDescription() const {
    return "Compares small-molecule bond lengths with the mean values of Allen et al. (1987).";
}

AssessmentResult LigandBondLengthAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const ligand::WorkingCopy copy(ctx);
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    std::size_t n_bonds = 0;
    std::size_t n_unmatched = 0;
    std::size_t n_assessed = 0;
    double sum_z2 = 0.0;
    for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
        ++n_bonds;
        if (match.row == nullptr) {
            ++n_unmatched;
            continue;
        }
        const OEChem::OEAtomBase* first = match.bond->GetBgn();
        const OEChem::OEAtomBase* second = match.bond->GetEnd();
        const double observed = geometry::distance(mol, first, second);
        // A non-finite coordinate is not a measurement: skip the bond, as the
        // protein checks do. A length of zero is measured and stays an outlier.
        if (!std::isfinite(observed)) {
            continue;
        }
        ++n_assessed;
        const data::AllenRow& row = *match.row;
        const double sigma_eff = std::sqrt(row.sigma * row.sigma + options_.slop * options_.slop);
        const double z = (observed - row.d) / sigma_eff;
        sum_z2 += z * z;
        if (!meets_threshold(std::fabs(z), options_.warning_z)) {
            continue;
        }
        Finding finding;
        finding.code = "ligand_bond_length_outlier";
        finding.severity =
            meets_threshold(std::fabs(z), options_.error_z) ? Severity::ERROR : Severity::WARNING;
        finding.atoms = {make_atom_ref(first), make_atom_ref(second)};
        finding.observed = observed;
        finding.expected = row.d;
        finding.deviation = z;
        finding.details = {
            {"sigma", row.sigma},
            {"sigma_eff", sigma_eff},
            {"n", static_cast<double>(row.n)},
            {"allen_row", static_cast<double>(row.row)},
        };
        std::string description = row.bond;
        if (row.substructure[0] != '\0') {
            description += std::string(" ") + row.substructure;
        }
        finding.message = atom_path(ligand::message_refs({first, second})) + " " +
                          format_fixed(observed, 3) + " A, expected " + format_fixed(row.d, 3) +
                          " (Allen row " + std::to_string(row.row) + ": " + description +
                          "), sigma_eff " + format_fixed(sigma_eff, 3) + ", Z " +
                          format_fixed(z, 1);
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_ligands", static_cast<double>(copy.GetSmallMoleculeResidues().size())},
        {"n_bonds", static_cast<double>(n_bonds)},
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_unmatched", static_cast<double>(n_unmatched)},
        {"n_outliers", static_cast<double>(result.findings.size())},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        if (copy.GetSmallMoleculeResidues().empty()) {
            result.message = "no small-molecule residues";
        } else if (n_unmatched == n_bonds) {
            result.message = "no small-molecule bonds matched an Allen (1987) row";
        } else {
            result.message = "no matched small-molecule bonds could be measured";
        }
        return result;
    }
    result.metrics.push_back({"rmsz", std::sqrt(sum_z2 / static_cast<double>(n_assessed))});
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

Add `#include "oehealth/assessments/ligand_bond_lengths.h"` to `include/oehealth/oehealth.h` after the `clashes.h` include. Add `src/assessments/ligand_bond_lengths.cpp` to `OEHEALTH_SOURCES` after `src/assessments/geometry_outliers.cpp`, and `src/ligand/atom_labels.cpp` after `src/ligand/allen_matcher.cpp`.

- [ ] **Step 4: Run the tests.** `--gtest_filter='LigandBondLengths.*'`: 12 pass. The fixture counts are the ones pinned in the test; 6LU7's three warnings are the inhibitor's isoxazole O1-N (Z -5.0), its amide C to ALA 2 N (Z 5.7) and its ester C-O (Z 5.1). Then clang-format, clang-tidy and the full `ctest`.

- [ ] **Step 5: Commit.**

```bash
git add include/oehealth/assessments/ligand_bond_lengths.h src/assessments/ligand_bond_lengths.cpp src/ligand/atom_labels.h src/ligand/atom_labels.cpp tests/cpp/test_ligand_bond_lengths.cpp include/oehealth/oehealth.h CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Add the ligand_bond_lengths assessment"
```

---

### Task 7: `ligand_planarity`

**Risk tier:** standard — a new public assessment.

**Depends on:** Task 4, Task 5, Task 6

**Files:**
- Create: `include/oehealth/assessments/ligand_planarity.h`, `src/assessments/ligand_planarity.cpp`
- Create: `tests/cpp/test_ligand_planarity.cpp`
- Modify: `include/oehealth/oehealth.h`, `CMakeLists.txt` (source list), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `geometry::plane_distances` (Task 4); `ligand::find_planar_groups`, `ligand::PlanarGroup`, `ligand::planar_group_kind_name` (Task 5); `ligand::message_refs` (Task 6); `geometry::coordinates`.
- Produces: `struct OEHEALTH::LigandPlanarityOptions { double warning_distance = 0.10; double error_distance = 0.25; }`; `class OEHEALTH::LigandPlanarityAssessment : public Assessment` with `explicit LigandPlanarityAssessment(const LigandPlanarityOptions& = LigandPlanarityOptions())` and `const LigandPlanarityOptions& GetOptions() const`.

**Mirror:** `src/assessments/cbeta_deviation.cpp:29-97`.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_ligand_planarity.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"
#include "oehealth/assessments/ligand_planarity.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

struct FixtureCounts {
    const char* file;
    double ligands;
    double groups;
    double outliers;
};

// Measured 2026-11-24. 6LU7's error is the inhibitor's former C20=C21 double
// bond: after the reaction with Cys145 it is single, but the PDB template
// still draws it double, so its group is reported as not planar.
constexpr std::array<FixtureCounts, 5> FIXTURES{{
    {"1A6M.pdb", 4, 10, 0},
    {"1IEP.pdb", 2, 10, 0},
    {"6LU7.pdb", 3, 6, 1},
    {"1IGT.pdb", 18, 8, 0},
    {"STI_ideal.sdf", 1, 5, 0},
}};

using Vec = std::array<double, 3>;

Vec sub(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec unit_normal(const Vec& a, const Vec& b, const Vec& c) {
    const Vec u = sub(b, a);
    const Vec v = sub(c, a);
    Vec n{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    const double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    return {n[0] / length, n[1] / length, n[2] / length};
}

/// Move an atom by ``distance`` along a direction.
void shift(OEChem::OEMolBase& mol, OEChem::OEAtomBase* atom, const Vec& direction,
           double distance) {
    const Vec xyz = coords(mol, atom);
    set_coords(mol, atom,
               {xyz[0] + direction[0] * distance, xyz[1] + direction[1] * distance,
                xyz[2] + direction[2] * distance});
}

/// The group of a kind whose core contains ``atom``, in a molecule as it is now.
ligand::PlanarGroup group_with_core_atom(const OEChem::OEMolBase& mol, ligand::PlanarGroupKind kind,
                                         const OEChem::OEAtomBase* atom) {
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (const ligand::PlanarGroup& group : ligand::find_planar_groups(copy)) {
        for (const OEChem::OEAtomBase* core : group.core) {
            if (group.kind == kind && core == atom) {
                return group;
            }
        }
    }
    throw std::runtime_error("no such group");
}

/// The finding that names every member of a group.
const Finding* finding_for(const AssessmentResult& result, const ligand::PlanarGroup& group) {
    for (const Finding& finding : result.findings) {
        bool all = finding.atoms.size() == group.members.size();
        for (const OEChem::OEAtomBase* member : group.members) {
            all = all && mentions_atom(finding, member);
        }
        if (all) {
            return &finding;
        }
    }
    return nullptr;
}

} // namespace

TEST(LigandPlanarity, NameAndDescription) {
    const LigandPlanarityAssessment assessment;
    EXPECT_EQ(assessment.GetName(), "ligand_planarity");
    EXPECT_EQ(assessment.GetDescription(),
              "Reports aromatic rings and conjugated groups of small molecules that are not "
              "planar.");
    EXPECT_DOUBLE_EQ(assessment.GetOptions().warning_distance, 0.10);
    EXPECT_DOUBLE_EQ(assessment.GetOptions().error_distance, 0.25);
}

TEST(LigandPlanarity, InvalidOptionsThrow) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const LigandPlanarityOptions& options :
         {LigandPlanarityOptions{nan, 0.25}, LigandPlanarityOptions{0.10, inf},
          LigandPlanarityOptions{-0.1, 0.25}, LigandPlanarityOptions{0.30, 0.25}}) {
        EXPECT_THROW(LigandPlanarityAssessment{options}, std::invalid_argument);
    }
    EXPECT_NO_THROW(LigandPlanarityAssessment(LigandPlanarityOptions{0.0, 0.0}));
}

TEST(LigandPlanarity, FixtureCounts) {
    for (const FixtureCounts& fixture : FIXTURES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
        EXPECT_EQ(metric(result, "n_ligands"), fixture.ligands);
        EXPECT_EQ(metric(result, "n_groups"), fixture.groups);
        EXPECT_EQ(metric(result, "n_assessed"), fixture.groups);
        EXPECT_EQ(metric(result, "n_outliers"), fixture.outliers);
        EXPECT_EQ(result.status, fixture.outliers > 0 ? Status::FAIL : Status::PASS);
    }
}

TEST(LigandPlanarity, FindingNamesTheResidueKindAndAtoms) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings.front();
    EXPECT_EQ(finding.code, "ligand_planarity_outlier");
    EXPECT_EQ(finding.severity, Severity::ERROR);
    EXPECT_EQ(finding.message,
              "C PJE 5 double_bond C20 C21 A CYS 145 SG CA C: max distance "
              "0.272 A from plane (rms 0.208)");
    EXPECT_EQ(finding.expected, 0.0);
    EXPECT_TRUE(std::isnan(finding.deviation));
    ASSERT_EQ(finding.details.size(), 2U);
    EXPECT_EQ(finding.details[0].name, "rms_distance");
    EXPECT_EQ(finding.details[1].name, "n_atoms");
    EXPECT_EQ(finding.details[1].value, 5.0);
    EXPECT_NEAR(metric(result, "max_distance"), finding.observed, 1e-12);
}

TEST(LigandPlanarity, RingAtomOutOfPlaneWarnsThenErrs) {
    // STI_ideal.sdf atom 18 is a CH of the benzene ring 13-18, so it is a
    // member of no other group. The least-squares plane tilts toward a moved
    // atom, which ends up about three quarters of the move from the refitted
    // plane: 0.15 A gives 0.117 A, 0.30 A gives 0.230 A (both warnings), and
    // 0.40 A gives 0.305 A, an error.
    for (const auto& [distance, severity] :
         {std::pair{0.15, Severity::WARNING}, std::pair{0.30, Severity::WARNING},
          std::pair{0.40, Severity::ERROR}}) {
        SCOPED_TRACE(distance);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, "STI_ideal.sdf");
        OEChem::OEAtomBase* atom = mol.GetAtom(OEChem::OEHasAtomIdx(18));
        const ligand::PlanarGroup ring =
            group_with_core_atom(mol, ligand::PlanarGroupKind::AROMATIC_RING, atom);
        shift(mol, atom,
              unit_normal(coords(mol, ring.core[0]), coords(mol, ring.core[2]),
                          coords(mol, ring.core[4])),
              distance);
        const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
        ASSERT_EQ(result.findings.size(), 1U);
        const Finding* finding = finding_for(result, ring);
        ASSERT_NE(finding, nullptr);
        EXPECT_EQ(finding->severity, severity);
    }
}

TEST(LigandPlanarity, PyramidalAmideNitrogenErrs) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const OEChem::OEAtomBase* carbonyl = mol.GetAtom(OEChem::OEHasAtomIdx(20));
    const ligand::PlanarGroup amide =
        group_with_core_atom(mol, ligand::PlanarGroupKind::AMIDE_LIKE, carbonyl);
    OEChem::OEAtomBase* nitrogen = nullptr;
    for (const OEChem::OEAtomBase* member : amide.members) {
        if (member->GetAtomicNum() == OEChem::OEElemNo::N) {
            nitrogen = mol.GetAtom(OEChem::OEHasAtomIdx(member->GetIdx()));
        }
    }
    ASSERT_NE(nitrogen, nullptr);
    shift(mol, nitrogen,
          unit_normal(coords(mol, amide.members[0]), coords(mol, amide.members[1]),
                      coords(mol, amide.members[2])),
          0.5);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    const Finding* finding = finding_for(result, amide);
    ASSERT_NE(finding, nullptr);
    EXPECT_EQ(finding->severity, Severity::ERROR);
}

TEST(LigandPlanarity, CrambinHasNoSmallMolecules) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no small-molecule residues");
    ASSERT_EQ(result.metrics.size(), 4U);
    EXPECT_THROW(metric(result, "max_distance"), std::runtime_error);
}

TEST(LigandPlanarity, NoGroupsAndUnmeasurableGroupsAreNotApplicable) {
    OEChem::OEGraphMol cyclohexane;
    make_residue(cyclohexane, "C1CCCCC1", "CHX");
    cyclohexane.SetDimension(3);
    const AssessmentResult none = LigandPlanarityAssessment().Run(cyclohexane);
    EXPECT_EQ(none.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(none.message, "no planar groups in the small molecules");

    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    set_all_x_nan(mol);
    const AssessmentResult unmeasured = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(unmeasured.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(unmeasured.message, "no planar groups could be measured");
    EXPECT_EQ(metric(unmeasured, "n_groups"), 5.0);
    EXPECT_EQ(metric(unmeasured, "n_assessed"), 0.0);
}

TEST(LigandPlanarity, NonFiniteCoordinateSkipsItsGroups) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    // Atom 0 is a member of the pyridine ring only.
    set_x_nan(mol, mol.GetAtom(OEChem::OEHasAtomIdx(0)));
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_groups"), 5.0);
    EXPECT_EQ(metric(result, "n_assessed"), 4.0);
}

TEST(LigandPlanarity, HemeIronIsNeverAMember) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    const auto groups = ligand::find_planar_groups(copy);
    ASSERT_FALSE(groups.empty());
    for (const ligand::PlanarGroup& group : groups) {
        for (const OEChem::OEAtomBase* atom : group.members) {
            EXPECT_FALSE(atom->IsMetal());
        }
    }
}

TEST(LigandPlanarity, GroupSpanningTwoResiduesGivesOneFinding) {
    // N-methylacetamide split over two small-molecule residues, LGA (the
    // acetyl) and LGB (the N-methylamine), with the nitrogen lifted 0.5 A
    // out of the amide plane.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CC(=O)NC"));
    const std::array<const char*, 5> names{"C1", "C2", "O1", "N1", "C3"};
    const std::array<Vec, 5> xyz{
        {{0.0, 0.0, 0.0}, {1.5, 0.0, 0.0}, {2.1, 1.05, 0.0}, {2.2, -1.15, 0.5}, {3.65, -1.2, 0.0}}};
    std::size_t i = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom, ++i) {
        atom->SetName(names.at(i));
        OEChem::OEResidue residue;
        residue.SetName(i < 3 ? "LGA" : "LGB");
        residue.SetChainID('A');
        residue.SetResidueNumber(i < 3 ? 1 : 2);
        OEChem::OEAtomSetResidue(atom, residue);
        set_coords(mol, atom, xyz.at(i));
    }
    mol.SetDimension(3);
    const AssessmentResult result = LigandPlanarityAssessment().Run(mol);
    EXPECT_EQ(metric(result, "n_ligands"), 2.0);
    EXPECT_EQ(metric(result, "n_groups"), 1.0);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings.front().message.rfind("A LGA 1 amide_like C2 O1 ", 0), 0U)
        << result.findings.front().message;
}

} // namespace OEHEALTH::test
```

Add `test_ligand_planarity.cpp` to `tests/cpp/CMakeLists.txt` after `test_ligand_bond_lengths.cpp`.

- [ ] **Step 2: Run it to see it fail.** The build fails: `oehealth/assessments/ligand_planarity.h` not found.

- [ ] **Step 3: Implement.** Create `include/oehealth/assessments/ligand_planarity.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H
#define OEHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H

#include "oehealth/assessment.h"

namespace OEHEALTH {

/// \brief Settings for LigandPlanarityAssessment, in angstroms.
struct LigandPlanarityOptions {
    double warning_distance = 0.10; ///< Angstroms from the best plane.
    double error_distance = 0.25;
};

/// \brief Reports aromatic rings and conjugated groups of small molecules that are not planar.
///
/// Groups are aromatic rings of five or six atoms, non-aromatic double bonds
/// between C, N, O and S, and amide-like groups (amides, ureas, carbamates,
/// amidines, guanidinium), each with the heavy atoms bonded to it. A double
/// bond gives no group when either atom has another multiple bond (allenes,
/// ketenes, azides) or is an S with more than two heavy neighbours
/// (sulfoxides, sulfones). Metals are never members. For each
/// group with at least four atoms, the largest atom distance from the
/// least-squares plane at or above warning_distance gives a WARNING finding,
/// and at or above error_distance an ERROR finding, code
/// "ligand_planarity_outlier".
class LigandPlanarityAssessment : public Assessment {
public:
    /// \throws std::invalid_argument for a NaN, infinite or negative distance,
    ///         or error_distance < warning_distance.
    explicit LigandPlanarityAssessment(
        const LigandPlanarityOptions& options = LigandPlanarityOptions());

    const LigandPlanarityOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    LigandPlanarityOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_LIGAND_PLANARITY_H
```

Create `src/assessments/ligand_planarity.cpp`:

```cpp
#include "oehealth/assessments/ligand_planarity.h"

#include "common.h"
#include "geometry/measure.h"
#include "geometry/plane_fit.h"
#include "ligand/atom_labels.h"
#include "ligand/planar_groups.h"
#include "ligand/working_copy.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

/// "A LIG 401 aromatic_ring C1 C2 C3": the first atom's residue, the kind, then
/// the atom names, each prefixed with its residue when that differs from the first.
std::string group_label(const std::vector<AtomRef>& atoms, const char* kind) {
    const std::string first_residue = residue_label(atoms.front());
    std::string label = first_residue + " " + kind;
    for (const AtomRef& atom : atoms) {
        const std::string residue = residue_label(atom);
        label += " " + (residue == first_residue ? atom.atom_name : residue + " " + atom.atom_name);
    }
    return label;
}

} // namespace

LigandPlanarityAssessment::LigandPlanarityAssessment(const LigandPlanarityOptions& options)
    : options_(options) {
    validate_thresholds("ligand planarity", options_.warning_distance, options_.error_distance);
}

const LigandPlanarityOptions& LigandPlanarityAssessment::GetOptions() const { return options_; }

std::string LigandPlanarityAssessment::GetName() const { return "ligand_planarity"; }

std::string LigandPlanarityAssessment::GetDescription() const {
    return "Reports aromatic rings and conjugated groups of small molecules that are not planar.";
}

AssessmentResult LigandPlanarityAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();

    const ligand::WorkingCopy copy(ctx);
    const OEChem::OEMolBase& mol = ctx.GetMolecule();
    const std::vector<ligand::PlanarGroup> groups = ligand::find_planar_groups(copy);
    std::size_t n_assessed = 0;
    double max_distance = 0.0;
    for (const ligand::PlanarGroup& group : groups) {
        std::vector<std::array<double, 3>> points;
        points.reserve(group.members.size());
        for (const OEChem::OEAtomBase* atom : group.members) {
            points.push_back(geometry::coordinates(mol, atom));
        }
        // A non-finite coordinate is not a measurement: skip the group.
        const bool finite = std::all_of(points.begin(), points.end(), [](const auto& point) {
            return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
        });
        if (!finite) {
            continue;
        }
        ++n_assessed;
        const geometry::PlaneDistances fit = geometry::plane_distances(points);
        max_distance = std::max(max_distance, fit.max_distance);
        if (!meets_threshold(fit.max_distance, options_.warning_distance)) {
            continue;
        }
        Finding finding;
        finding.code = "ligand_planarity_outlier";
        finding.severity = meets_threshold(fit.max_distance, options_.error_distance)
                               ? Severity::ERROR
                               : Severity::WARNING;
        for (const OEChem::OEAtomBase* atom : group.members) {
            finding.atoms.push_back(make_atom_ref(atom));
        }
        finding.observed = fit.max_distance;
        finding.expected = 0.0;
        finding.details = {
            {"rms_distance", fit.rms_distance},
            {"n_atoms", static_cast<double>(group.members.size())},
        };
        finding.message = group_label(ligand::message_refs(group.members),
                                      ligand::planar_group_kind_name(group.kind)) +
                          ": max distance " + format_fixed(fit.max_distance, 3) +
                          " A from plane (rms " + format_fixed(fit.rms_distance, 3) + ")";
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_ligands", static_cast<double>(copy.GetSmallMoleculeResidues().size())},
        {"n_groups", static_cast<double>(groups.size())},
        {"n_assessed", static_cast<double>(n_assessed)},
        {"n_outliers", static_cast<double>(result.findings.size())},
    };
    if (n_assessed == 0) {
        result.status = Status::NOT_APPLICABLE;
        if (copy.GetSmallMoleculeResidues().empty()) {
            result.message = "no small-molecule residues";
        } else if (groups.empty()) {
            result.message = "no planar groups in the small molecules";
        } else {
            result.message = "no planar groups could be measured";
        }
        return result;
    }
    result.metrics.push_back({"max_distance", max_distance});
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

Add `#include "oehealth/assessments/ligand_planarity.h"` to `include/oehealth/oehealth.h` after the `ligand_bond_lengths.h` include, and `src/assessments/ligand_planarity.cpp` to `OEHEALTH_SOURCES` after `src/assessments/ligand_bond_lengths.cpp`.

- [ ] **Step 4: Run the tests.** `--gtest_filter='LigandPlanarity.*'`: 11 pass. Then clang-format, clang-tidy and the full `ctest`.

- [ ] **Step 5: Commit.**

```bash
git add include/oehealth/assessments/ligand_planarity.h src/assessments/ligand_planarity.cpp tests/cpp/test_ligand_planarity.cpp include/oehealth/oehealth.h CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Add the ligand_planarity assessment"
```

---

### Task 8: `ligand_geometry` suite, Python bindings and README

**Risk tier:** standard — public API, bindings and documentation across several files.

**Depends on:** Task 6, Task 7

**Files:**
- Modify: `include/oehealth/suite.h`, `src/suite.cpp`
- Create: `tests/cpp/test_ligand_suite.cpp`
- Modify: `swig/oehealth.i`, `python/oehealth/__init__.py`
- Create: `tests/python/test_ligand_geometry.py`
- Modify: `README.md`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `LigandBondLengthAssessment`, `LigandPlanarityAssessment` and their options.
- Produces: `std::shared_ptr<AssessmentSuite> OEHEALTH::make_ligand_geometry_suite()`; Python names `LigandBondLengthAssessment`, `LigandBondLengthOptions`, `LigandPlanarityAssessment`, `LigandPlanarityOptions`, `make_ligand_geometry_suite`.

**Mirror:** `src/suite.cpp:69-79`; `swig/oehealth.i:390-468`; `tests/python/test_protein_health.py:108-120`.

- [ ] **Step 1: Write the failing C++ test.** Create `tests/cpp/test_ligand_suite.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oehealth/oehealth.h"
#include "test_helpers.h"

#include <string>
#include <vector>

namespace OEHEALTH::test {

TEST(LigandGeometrySuite, HasTheTwoAssessmentsInOrder) {
    const auto suite = make_ligand_geometry_suite();
    EXPECT_EQ(suite->GetName(), "ligand_geometry");
    EXPECT_EQ(suite->GetDescription(), "Small-molecule geometry: bond lengths and planarity.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names, (std::vector<std::string>{"ligand_bond_lengths", "ligand_planarity"}));
}

TEST(LigandGeometrySuite, StatusIsTheWorseOfTheChildren) {
    // 6LU7: bond lengths WARN, planarity FAIL.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const AssessmentResult result = make_ligand_geometry_suite()->Run(mol);
    ASSERT_EQ(result.children.size(), 2U);
    EXPECT_EQ(result.children[0].status, Status::WARN);
    EXPECT_EQ(result.children[1].status, Status::FAIL);
    EXPECT_EQ(result.status, Status::FAIL);

    OEChem::OEGraphMol sti;
    read_test_molecule(sti, "STI_ideal.sdf");
    EXPECT_EQ(make_ligand_geometry_suite()->Run(sti).status, Status::PASS);
}

TEST(LigandGeometrySuite, CrambinIsNotApplicable) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = make_ligand_geometry_suite()->Run(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    for (const AssessmentResult& child : result.children) {
        EXPECT_EQ(child.message, "no small-molecule residues");
    }
}

} // namespace OEHEALTH::test
```

Add `test_ligand_suite.cpp` to `tests/cpp/CMakeLists.txt` after `test_ligand_planarity.cpp`. The build fails: `make_ligand_geometry_suite` is not declared.

- [ ] **Step 2: Implement the suite.** In `include/oehealth/suite.h`, before the namespace closes:

```cpp
/// \brief The ligand geometry suite: ligand bond lengths and ligand planarity,
/// each with default options.
std::shared_ptr<AssessmentSuite> make_ligand_geometry_suite();
```

In `src/suite.cpp`, include `oehealth/assessments/ligand_bond_lengths.h` and `oehealth/assessments/ligand_planarity.h` after `clashes.h`, and add at the end of the namespace:

```cpp
std::shared_ptr<AssessmentSuite> make_ligand_geometry_suite() {
    std::vector<std::shared_ptr<Assessment>> children = {
        std::make_shared<LigandBondLengthAssessment>(),
        std::make_shared<LigandPlanarityAssessment>(),
    };
    return std::make_shared<AssessmentSuite>("ligand_geometry",
                                             "Small-molecule geometry: bond lengths and planarity.",
                                             std::move(children));
}
```

Build and run `--gtest_filter='LigandGeometrySuite.*'`: 3 pass.

- [ ] **Step 3: Write the failing Python test.** Create `tests/python/test_ligand_geometry.py`:

```python
"""Tests for the ligand geometry assessments and suite in the Python bindings."""

import json
from pathlib import Path

import pytest

import oehealth

DATA_DIR = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture
def covalent_complex():
    """Read PDB entry 6LU7 (SARS-CoV-2 main protease with the covalent inhibitor N3)."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    stream = oechem.oemolistream(str(DATA_DIR / "6LU7.pdb"))
    assert oechem.OEReadMolecule(stream, mol)
    return mol


class TestLigandAssessments:
    """Each assessment runs on 6LU7 and reports what the C++ tests pin."""

    def test_bond_lengths(self, covalent_complex):
        result = oehealth.LigandBondLengthAssessment().Run(covalent_complex)
        assert result.assessment == "ligand_bond_lengths"
        assert result.status == oehealth.Status_WARN
        metrics = {metric.name: metric.value for metric in result.metrics}
        assert metrics["n_ligands"] == 3
        assert metrics["n_bonds"] == 33
        assert metrics["n_assessed"] == 22
        assert metrics["n_unmatched"] == 11
        assert metrics["n_outliers"] == 3
        assert {finding.code for finding in result.findings} == {"ligand_bond_length_outlier"}
        names = [detail.name for detail in result.findings[0].details]
        assert names == ["sigma", "sigma_eff", "n", "allen_row"]

    def test_planarity(self, covalent_complex):
        result = oehealth.LigandPlanarityAssessment().Run(covalent_complex)
        assert result.assessment == "ligand_planarity"
        assert result.status == oehealth.Status_FAIL
        metrics = {metric.name: metric.value for metric in result.metrics}
        assert metrics["n_groups"] == 6
        assert metrics["n_outliers"] == 1
        assert metrics["max_distance"] == pytest.approx(0.272, abs=0.0005)
        assert result.findings[0].code == "ligand_planarity_outlier"

    def test_crambin_is_not_applicable(self, crambin):
        for factory in (oehealth.LigandBondLengthAssessment, oehealth.LigandPlanarityAssessment):
            result = factory().Run(crambin)
            assert result.status == oehealth.Status_NOT_APPLICABLE
            assert result.message == "no small-molecule residues"

    def test_json_carries_the_new_metrics(self, covalent_complex):
        report = json.loads(
            oehealth.to_json(oehealth.LigandPlanarityAssessment().Run(covalent_complex))
        )
        assert set(report["metrics"]) == {
            "n_ligands",
            "n_groups",
            "n_assessed",
            "n_outliers",
            "max_distance",
        }
        assert report["findings"][0]["code"] == "ligand_planarity_outlier"


class TestLigandOptions:
    """Ligand options come back by value and are validated in C++."""

    def test_bond_length_options(self):
        assessment = oehealth.LigandBondLengthAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.slop == pytest.approx(0.02)
        assert options.warning_z == pytest.approx(4.0)
        assert options.error_z == pytest.approx(10.0)
        options.slop = 0.05
        assert assessment.GetOptions().slop == pytest.approx(0.02)
        assert oehealth.LigandBondLengthAssessment(options).GetOptions().slop == pytest.approx(0.05)
        options.slop = -0.01
        with pytest.raises(ValueError):
            oehealth.LigandBondLengthAssessment(options)

    def test_planarity_options(self):
        assessment = oehealth.LigandPlanarityAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_distance == pytest.approx(0.10)
        assert options.error_distance == pytest.approx(0.25)
        options.warning_distance = 0.3
        with pytest.raises(ValueError):
            oehealth.LigandPlanarityAssessment(options)


class TestLigandGeometrySuite:
    """make_ligand_geometry_suite builds the two-check suite."""

    def test_children(self):
        suite = oehealth.make_ligand_geometry_suite()
        assert suite.GetName() == "ligand_geometry"
        assert [child.GetName() for child in suite.GetChildren()] == [
            "ligand_bond_lengths",
            "ligand_planarity",
        ]

    def test_status_is_the_worse_child(self, covalent_complex):
        result = oehealth.make_ligand_geometry_suite().Run(covalent_complex)
        assert [child.status for child in result.children] == [
            oehealth.Status_WARN,
            oehealth.Status_FAIL,
        ]
        assert result.status == oehealth.Status_FAIL
```

Run `PYTHONPATH=python "$PY" -m pytest tests/python/test_ligand_geometry.py -q`. Expected: FAIL with `AttributeError: module 'oehealth' has no attribute 'LigandBondLengthAssessment'`.

- [ ] **Step 4: Expose the bindings.** In `swig/oehealth.i`, add after `%shared_ptr(OEHEALTH::CbetaDeviationAssessment)`:

```
%shared_ptr(OEHEALTH::LigandBondLengthAssessment)
%shared_ptr(OEHEALTH::LigandPlanarityAssessment)
```

after `OEHEALTH_RETURN_COPY(OEHEALTH::CbetaDeviationOptions)`:

```
OEHEALTH_RETURN_COPY(OEHEALTH::LigandBondLengthOptions)
OEHEALTH_RETURN_COPY(OEHEALTH::LigandPlanarityOptions)
```

and after `%include "oehealth/assessments/cbeta_deviation.h"`:

```
%include "oehealth/assessments/ligand_bond_lengths.h"
%include "oehealth/assessments/ligand_planarity.h"
```

In `python/oehealth/__init__.py`, add `LigandBondLengthAssessment`, `LigandBondLengthOptions`, `LigandPlanarityAssessment`, `LigandPlanarityOptions` to the `from .oehealth import (...)` list after `Finding`, and `make_ligand_geometry_suite` before `make_protein_geometry_suite`; add the same five names, as strings, at the same places in `__all__`.

Build (`cmake --build build/debug -j8` regenerates the wrapper and writes `python/oehealth/_oehealth.so`), then run the Python suite: all pass, including the 8 new tests. Run ruff (the PostToolUse hook does) and `mypy --python-executable "$PY"`.

- [ ] **Step 5: Update the README.** Apply these replacements to `README.md` (each old text occurs once):

````python
import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
def rep(old, new):
    global s
    assert s.count(old) == 1, old[:70]
    s = s.replace(old, new)
rep('''atoms modeled in the D form, and C-beta deviation.
Assessments combine into suites, and every result serializes to JSON.''', '''atoms modeled in the D form, and C-beta deviation. Ligand checks compare
small-molecule bond lengths with Allen et al. (1987) and report aromatic rings
and conjugated groups that are not planar.
Assessments combine into suites, and every result serializes to JSON.''')
rep('''`MissingAtomOptions`, `AtomIntegrityOptions`, `ChainBreakOptions`,
`CbetaDeviationOptions`).''', '''`MissingAtomOptions`, `AtomIntegrityOptions`, `ChainBreakOptions`,
`CbetaDeviationOptions`, `LigandBondLengthOptions`, `LigandPlanarityOptions`).''')
rep('''The clash check treats a hydrogen bonded to N or O''', '''`make_ligand_geometry_suite()` runs two checks on the small molecules of a
structure: every residue that is not a standard amino acid, not an amino acid
or nucleic acid in OEBio's residue categories (MSE, DA, PSU), and has at least
two heavy atoms that are not metals. Ligands, cofactors, glycans, buffer
molecules and covalent ligands are all included; a ligand read from SDF is one
small molecule. `ligand_bond_lengths` compares each bond with the first
matching row of the Allen et al. (1987) table, with
Z = (observed - d) / sqrt(sigma^2 + slop^2), slop 0.02 angstroms, a warning at
|Z| 4 and an error at 10; bonds no row describes are counted in `n_unmatched`.
`ligand_planarity` fits a least-squares plane to each aromatic ring of five or
six atoms, each non-aromatic double bond between C, N, O and S, and each
amide-like group (amides, ureas, carbamates, amidines, guanidinium), each with
the heavy atoms bonded to it, and warns at 0.10 and errs at 0.25 angstroms from
the plane. A double bond gives no group when either atom has another multiple
bond (allenes, ketenes, azides) or is a sulfur with more than two heavy
neighbours (sulfoxides, sulfones), and a group of fewer than four atoms is not
fitted. Bonds to
metals and hydrogens are never assessed. Both checks match on a copy of the
small molecules and their surroundings, drawn with QuacPac's
`OEHypervalentNormalization` so that a sulfoxide, nitro group or N-oxide gives
the same result drawn charge-separated or hypervalent; the input molecule is
not changed. oehealth therefore links OEQuacPac and needs a licence that
covers it.

The clash check treats a hydrogen bonded to N or O''')
rep('''        geometry/                   # Measurements and Engh & Huber target selection
        data/engh_huber_2001.cpp    # Generated reference tables; do not edit''', '''        geometry/                   # Measurements, Engh & Huber target selection, plane fit
        ligand/                     # Small molecules, working copy, Allen matching, planar groups
        data/engh_huber_2001.cpp    # Generated reference tables; do not edit
        data/allen_1987.cpp         # Generated from data/allen_1987_organic_bonds.csv''')
rep('''        generate_engh_huber.py      # Regenerate src/data/engh_huber_2001.cpp''', '''        generate_engh_huber.py      # Regenerate src/data/engh_huber_2001.cpp
        generate_allen_1987.py      # Regenerate src/data/allen_1987.cpp from the curated CSV
        check_allen_1987.py         # Check the curated CSV against the paper's PDF''')
rep('''        data/                       # 1crn.pdb, a standard_geometry.cif excerpt, MolProbity output''', '''        data/                       # 1crn.pdb, ligand fixtures (1A6M, 1IEP, 1IGT, 6LU7,
                                    # STI_ideal.sdf), a standard_geometry.cif excerpt,
                                    # MolProbity output''')
rep('''recorded one.

## Building Wheels''', '''recorded one.

`src/data/allen_1987.cpp` is generated from
`src/data/allen_1987_organic_bonds.csv`, a curated copy of the tables of
Allen, F.H., Kennard, O., Watson, D.G., Brammer, L., Orpen, A.G. & Taylor, R.
(1987). Tables of bond lengths determined by X-ray and neutron diffraction.
Part 1. Bond lengths in organic compounds. J. Chem. Soc., Perkin Trans. 2,
S1-S19. doi:10.1039/P298700000S1. Each usable row carries a SMARTS pattern
whose atoms mapped 1 and 2 are the bond, an example molecule, and the date of
its independent review; the file order is the matching order. To regenerate
the C++ table and the test examples after editing the CSV:

```bash
python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h
```

`tests/python/test_generate_allen_1987.py` requires a byte-for-byte match.
`scripts/check_allen_1987.py` compares every row's numbers with the paper's
text layer; its test runs when `OEHEALTH_ALLEN_PDF` names the PDF and fails
when the variable names a missing file.

## Building Wheels''')
open(p, "w", encoding="utf-8").write(s)
````

Save that as a one-off script outside the repository and run `python3 <script> README.md`, or make the same edits by hand.

- [ ] **Step 6: Run everything.** The full `ctest`, the Python suite, mypy, clang-format over `include src tests/cpp`, clang-tidy on `src/suite.cpp` and `tests/cpp/test_ligand_suite.cpp`.

- [ ] **Step 7: Commit.**

```bash
git add include/oehealth/suite.h src/suite.cpp tests/cpp/test_ligand_suite.cpp tests/cpp/CMakeLists.txt swig/oehealth.i python/oehealth/__init__.py tests/python/test_ligand_geometry.py README.md
git commit -m "Add the ligand_geometry suite, Python bindings and README"
```
