# Buried Unsatisfied Hydrogen Bonds Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md

**Goal:** Add the `buried_unsatisfied_hbonds` assessment to `protein_health`: buried polar atoms of standard residues that make no hydrogen bond under the HBPLUS criteria, in two severity tiers.

**Architecture:** Four internal units under `src/` (a neighbor grid and Shrake-Rupley SASA in `geometry/`, the ProtOr radii in `data/`, polar-atom typing and hydrogen placement plus the pair test in `hbond/`) feed one assessment class. Alternate locations are handled by conformer views everywhere, so no test mixes conformer A with conformer B. The assessment joins `protein_health` as its last child and is exposed through SWIG like the other checks.

**Tech Stack:** C++17, OpenEye OEChem and OEBio, GoogleTest, SWIG 4, pytest, Python 3.11+. FreeSASA 2.2.1 only in a throwaway virtual environment, to generate test reference data.

## Global Constraints

- C++ naming: classes and methods `PascalCase`, free functions `lower_snake_case`, constants and enums `CAPITAL_SNAKE_CASE`, variables `lower_snake_case`. Doxygen comments with `\brief`, as the neighboring headers use.
- Distances in angstroms, areas in square angstroms, angles in degrees. Every distance, area and angle limit is inclusive and compared with `meets_threshold` (spec, "Every distance, area and angle limit is inclusive and compared with `meets_threshold`").
- No new runtime dependency. FreeSASA is installed only in a throwaway virtual environment, never in a shared or global Python environment, and only to regenerate `tests/data/freesasa_protor_*.csv`.
- Molecules are assessed as given: nothing is added to or changed in the input.
- Commit messages carry no `Co-Authored-By` line and nothing implying AI assistance. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Never stage `examples/` or `CMakeUserPresets.json`.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

## Deviations from the spec's text

Four implementation details differ from the spec's wording; none changes a numbered decision.

- The SASA unit takes each sphere's alternate-location code (`SasaSphere::alternate_location`) instead of a callback. The spec's Units list was corrected to match in commit 0c06cec.
- `src/data/protor_radii` also holds `sasa_radius(atom)`, the ProtOr-else-Bondi-else-2.0 rule, so the Bondi fallback test can call it directly. Also in 0c06cec.
- The radii and FreeSASA comparison tests live in `tests/cpp/test_sasa_reference.cpp`, separate from the SASA unit tests in `test_sasa.cpp`, so Task 1 and Task 2 each own one test file. Also in 0c06cec.
- `within_three_bonds(a, a)` returns true (an atom is within zero bonds of itself). `clashes` never calls it with one atom twice, so its behavior does not change.

## Measurements the pinned values come from

All values below were measured on the prototype that this plan transcribes, built in Debug on macOS arm64. Each task was replayed onto master in order and built and tested at each step: master has 266 C++ tests; after Task 3 alone 285; then Task 1, 294; Task 2, 299; Task 4, 311; Task 5, 327; after Task 6, 327 C++ and 172 Python tests (2 skipped).

- Burial agrees with FreeSASA: 49 of crambin's 114 assessed atoms are at or below 1.0 Å² in both; 1A6M gives 229 against FreeSASA's 220, because oehealth's spheres include the heme, which the reference input leaves out.
- Crambin (no waters in the file): 5 findings, all highly unsatisfied: SER 6 N, VAL 8 N, THR 39 N, TYR 44 O, ALA 45 N. Checked by hand: every polar atom in range is within three bonds or fails the relaxed limits (ASN 46 N's calculated hydrogen is 3.1 Å from TYR 44 O, past the relaxed 3.0 Å). The high rate against McDonald & Thornton's 1-2% comes from the missing waters: 1A6M goes from 0 to 2 highly unsatisfied atoms when its waters are removed.
- 1IGT (2.8 Å, no waters): 3630 polar, 1800 buried, 491 unsatisfied, 240 highly; without hydrogens 475 and 226. About 0.75 s in Debug.
- Hydrogen directions against 1IGT's deposited hydrogens (median, 95th percentile by linear interpolation): backbone N 2.3°, 4.6°; TRP NE1 2.1°, 4.1°; ARG NE 0.4°, 1.1°; ARG NH1/NH2 0.4°, 1.1°; ASN ND2 3.1°, 8.6°; GLN NE2 3.1°, 6.4°; TYR OH 4.5°, 16.1°.
- 1A6M's HIS 93 NE2 is not bonded to the heme iron as OEChem's default reader reads the file (the LINK record does not become a bond), and NE2 stays satisfied without the iron, so the metal tests use constructed fragments.

## Grounding

- Assessment header and options struct: `include/oehealth/assessments/cbeta_deviation.h:6-40`; implementation shape (name, description, metrics, NOT_APPLICABLE, `status_from_findings`): `src/assessments/cbeta_deviation.cpp:11-99`.
- A configurable severity validated with the shared helper: `include/oehealth/assessments/missing_atoms.h:9-14`, `src/assessments/missing_atoms.cpp:11-14`; helper declared at `src/common.h:68`.
- `meets_threshold` and `status_from_findings`: `src/common.h:53-56`. `make_atom_ref`, `residue_label`, `format_fixed`: `src/common.h:34-47`. `trim`, `is_standard_amino_acid`, `trimmed_atom_name`: `src/common.h:14-20`.
- Generated or transcribed data table read through `RowSpan`: `src/data/row_span.h:10-17`, `src/data/engh_huber_2001.h:19-64`.
- Double-precision coordinates and angle helpers: `src/geometry/measure.h:22` (`coordinates`), `:37` (`angle_defined`), `:58` (`point_distance`).
- Residue list from the context: `include/oehealth/context.h:13-19` (`ResidueInfo`), `:38` (`GetResidues`).
- Code moved into `common`: `within_three_bonds` from `src/assessments/clashes.cpp:39-59`; `alternate_location` from `src/assessments/atom_integrity.cpp:30-32`.
- Neighbor search: none: no uniform grid exists in the repository; `clashes` uses OEChem's `OEGetNearestNbrs` (`src/assessments/clashes.cpp:125`), which returns atom pairs of one molecule within a cutoff and cannot query an arbitrary point.
- SASA: none: no surface-area code exists in the repository.
- C++ test helpers (`read_crambin`, `read_test_molecule`, `trimmed`, `find_atom`, `add_atom`, `coords`, `set_coords`, `set_x_nan`, `metric`): `tests/cpp/test_helpers.h:16-189`.
- Reading a PDB with every alternate location: `tests/cpp/test_atom_integrity.cpp:50-61`. Reading a text fixture from `tests/data`: `tests/cpp/test_cbeta_deviation.cpp:30-52`.
- Suite factory: `src/suite.cpp:83-102`; suite tests: `tests/cpp/test_protein_suite.cpp:89-170`.
- SWIG: `%shared_ptr` list `swig/oehealth.i:391-405`, options returned by copy `swig/oehealth.i:433-445`, `%include` list `swig/oehealth.i:458-474`.
- Python re-exports: `python/oehealth/__init__.py:604-696`; Python test shape: `tests/python/test_protein_health.py:10-19` (lists), `108-135` (options), `137-160` (suite).
- Reference-data generator style (module docstring with the command, `argparse`, `main(argv) -> int`): `scripts/generate_engh_huber.py:1-24`, `368-387`. Lint lists the generator must join: `pyproject.toml:109-117` (ruff) and `pyproject.toml:137` (mypy).

## Commands used by every task

Run from the worktree root. Configure once per worktree, reusing the main checkout's downloaded dependencies so no network is needed:

```bash
MAIN=$(git worktree list --porcelain | sed -n '1s/^worktree //p')
cmake -S . -B build/debug -G Ninja -DCMAKE_BUILD_TYPE=Debug -DOEHEALTH_BUILD_PYTHON=ON \
  -DOPENEYE_ROOT="$(sed -n 's/^OPENEYE_ROOT:[A-Z]*=//p' "$MAIN/build/debug/CMakeCache.txt")" \
  -DPython3_EXECUTABLE="$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' "$MAIN/build/debug/CMakeCache.txt")" \
  -DFETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE="$MAIN/build/debug/_deps/cmake_openeye-src" \
  -DFETCHCONTENT_SOURCE_DIR_GOOGLETEST="$MAIN/build/debug/_deps/googletest-src" \
  -DFETCHCONTENT_SOURCE_DIR_NLOHMANN_JSON="$MAIN/build/debug/_deps/nlohmann_json-src"
```

Passing `Python3_EXECUTABLE` matters: without it CMake may pick another Python (a Homebrew one, without pytest or the OpenEye toolkits) and record it only as an internal cache entry, which leaves `PY` below empty. Check that `echo "$PY"` prints the main checkout's interpreter.

Then:

```bash
PY=$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)
cmake --build build/debug -j8
./build/debug/tests/cpp/oehealth_tests --gtest_filter='<Suite>.*'
./build/debug/tests/cpp/oehealth_tests                      # all C++ tests, about a minute in Debug
PYTHONPATH=python "$PY" -m pytest tests/python -q -p no:cacheprovider
mypy --python-executable "$PY"
ruff check && ruff format --check scripts tests/python
clang-format --dry-run --Werror <changed .h and .cpp files>
clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" <changed .cpp files>
```

Run pytest without `-I`: the main environment has the main checkout's `python/` installed in editable mode, and `-I` ignores `PYTHONPATH`, so the tests would import master's module instead of this worktree's.

`ruff format --check` on the whole tree also reports `python/oehealth/__init__.py`, which master already fails (a ruff version difference); leave that file's formatting alone. Every new `.cpp` file, tests included, must pass clang-tidy with no warnings.

---

### Task 1: Neighbor grid and Shrake-Rupley SASA

**Risk tier:** standard — a new geometric algorithm whose results every burial decision depends on.

**Depends on:** none

**Files:**
- Create: `src/geometry/neighbor_grid.h`, `src/geometry/neighbor_grid.cpp`
- Create: `src/geometry/sasa.h`, `src/geometry/sasa.cpp`
- Create: `tests/cpp/test_sasa.cpp`
- Modify: `CMakeLists.txt` (source list, `src/geometry/` block)
- Modify: `tests/cpp/CMakeLists.txt` (test list)

**Interfaces:**
- Produces, in `src/geometry/neighbor_grid.h`: `class OEHEALTH::geometry::NeighborGrid` with `NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size)` (throws `std::invalid_argument` for a cell size that is not finite and positive) and `std::vector<std::size_t> Candidates(const std::array<double, 3>& center, double reach) const` (indices in increasing order; a superset of the points within `reach`; non-finite points never returned). Task 5 uses it for the partner search.
- Produces, in `src/geometry/sasa.h`: `constexpr std::size_t SASA_POINT_COUNT = 960`; `struct SasaSphere { std::array<double, 3> center; double radius; char alternate_location; }`; `std::array<double, 3> spiral_point(std::size_t k, std::size_t n)`; `bool sphere_covers(const std::array<double, 3>& center, double radius, const std::array<double, 3>& point)`; `std::vector<double> solvent_accessible_areas(const std::vector<SasaSphere>& spheres, const std::vector<std::size_t>& targets, double probe_radius, std::size_t point_count = SASA_POINT_COUNT)`. Tasks 2 and 5 use them.

The SASA views follow the spec's Conformer views section with the shielding candidates as the dependencies: a target with code c is measured once against blank spheres and spheres of code c; a blank target is measured once per non-blank code found among all spheres and takes the largest area; when no sphere that could shield it carries a code, every view sees the same shields and one measurement serves.

Correction (2026-11-30), decision 10 (Alternate locations use `atom_integrity`'s rule): a blank target's SASA views are the non-blank codes among the spheres whose probe-expanded spheres overlap its own, not every code in the structure. With codes taken from the whole file, one atom with a new code anywhere (an altloc C carbon 500 Å from the protein in 1A6M) left every nearby A/B atom out of view C and made 25 buried polar atoms look exposed. The final whole-branch review found it, and the local rule was chosen. A blank atom between an A/B site and an A/B/C site is still measured without the A/B copies in view C.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_sasa.cpp`:

```cpp
#include <gtest/gtest.h>

#include "geometry/sasa.h"

#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace OEHEALTH::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using geometry::SasaSphere;

double sphere_area(double radius) { return 4.0 * PI * radius * radius; }

} // namespace

TEST(Sasa, SpiralPointsAreUnitVectorsSpreadOverBothPoles) {
    double z_sum = 0.0;
    for (std::size_t k = 0; k < geometry::SASA_POINT_COUNT; ++k) {
        const auto p = geometry::spiral_point(k, geometry::SASA_POINT_COUNT);
        EXPECT_NEAR(p[0] * p[0] + p[1] * p[1] + p[2] * p[2], 1.0, 1e-12);
        z_sum += p[2];
    }
    EXPECT_NEAR(z_sum, 0.0, 1e-9);
    const auto first = geometry::spiral_point(0, 4);
    EXPECT_DOUBLE_EQ(first[2], 0.75);
    EXPECT_DOUBLE_EQ(first[0], std::sqrt(1.0 - 0.75 * 0.75));
    EXPECT_DOUBLE_EQ(first[1], 0.0);
    const auto last = geometry::spiral_point(3, 4);
    const double last_r = std::sqrt(1.0 - 0.75 * 0.75);
    const double last_phi = 3.0 * PI * (3.0 - std::sqrt(5.0));
    EXPECT_DOUBLE_EQ(last[2], -0.75);
    EXPECT_NEAR(last[0], last_r * std::cos(last_phi), 1e-12);
    EXPECT_NEAR(last[1], last_r * std::sin(last_phi), 1e-12);
}

TEST(Sasa, CoveringIsStrict) {
    const std::array<double, 3> center{0.0, 0.0, 0.0};
    EXPECT_TRUE(geometry::sphere_covers(center, 2.0, {1.999, 0.0, 0.0}));
    EXPECT_FALSE(geometry::sphere_covers(center, 2.0, {2.0, 0.0, 0.0}));
    EXPECT_FALSE(geometry::sphere_covers(center, 2.0, {0.0, 2.5, 0.0}));
}

TEST(Sasa, IsolatedSphereIsFullyExposed) {
    const std::vector<SasaSphere> spheres{{{1.0, 2.0, 3.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    ASSERT_EQ(areas.size(), 1U);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, SphereInsideAnotherIsBuried) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.1, 0.0, 0.0}, 3.0, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_DOUBLE_EQ(areas[0], 0.0);
    EXPECT_GT(areas[1], 0.9 * sphere_area(4.4));
}

TEST(Sasa, TwoOverlappingSpheresMatchTheCapFormula) {
    // Expanded radii 3 and 3 with centers 3 apart: each loses a cap of height
    // 1.5, so each keeps 3/4 of its area. The spiral is not mirror-symmetric,
    // so the two point counts differ slightly.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1}, 1.4);
    EXPECT_NEAR(areas[0], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
    EXPECT_NEAR(areas[1], 0.75 * sphere_area(3.0), 0.01 * sphere_area(3.0));
}

TEST(Sasa, SpheresThatOnlyTouchDoNotShield) {
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '}, {{6.0, 0.0, 0.0}, 1.6, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    EXPECT_NEAR(areas[0], sphere_area(3.0), 1e-9);
}

TEST(Sasa, NonFiniteSpheresGiveNanAndNeverShield) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<SasaSphere> spheres{
        {{0.0, 0.0, 0.0}, 1.0, ' '}, {{nan, 0.0, 0.0}, 3.0, ' '}, {{0.0, 0.0, 0.0}, nan, ' '}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 1, 2}, 1.4);
    EXPECT_NEAR(areas[0], sphere_area(2.4), 1e-9);
    EXPECT_TRUE(std::isnan(areas[1]));
    EXPECT_TRUE(std::isnan(areas[2]));
}

TEST(Sasa, AlternateLocationsNeverShieldAcrossConformers) {
    // Target 0 is blank. Conformer A buries it; conformer B leaves it exposed.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.0, ' '},
                                          {{0.1, 0.0, 0.0}, 3.0, 'A'},
                                          {{20.0, 0.0, 0.0}, 3.0, 'B'},
                                          {{0.2, 0.0, 0.0}, 1.0, 'B'}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0, 3}, 1.4);
    // The blank target takes the largest area over views A and B; in view B
    // sphere 3 covers part of it.
    const auto in_b = geometry::solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.0, ' '}, {{0.2, 0.0, 0.0}, 1.0, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], in_b[0], 1e-9);
    EXPECT_GT(areas[0], 0.0);
    // Target 3 (code B) is never shielded by sphere 1 (code A).
    const auto alone = geometry::solvent_accessible_areas(
        {{{0.2, 0.0, 0.0}, 1.0, ' '}, {{0.0, 0.0, 0.0}, 1.0, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[1], alone[0], 1e-9);
}

TEST(Sasa, BlankTargetUsesCodesFromAnySphere) {
    // The only coded spheres are far from the target, so every view sees the
    // same blank shield and the area is the blank-only area.
    const std::vector<SasaSphere> spheres{{{0.0, 0.0, 0.0}, 1.6, ' '},
                                          {{3.0, 0.0, 0.0}, 1.6, ' '},
                                          {{50.0, 0.0, 0.0}, 1.6, 'A'},
                                          {{60.0, 0.0, 0.0}, 1.6, 'B'}};
    const auto areas = geometry::solvent_accessible_areas(spheres, {0}, 1.4);
    const auto blank_only = geometry::solvent_accessible_areas(
        {{{0.0, 0.0, 0.0}, 1.6, ' '}, {{3.0, 0.0, 0.0}, 1.6, ' '}}, {0}, 1.4);
    EXPECT_NEAR(areas[0], blank_only[0], 1e-9);
}

} // namespace OEHEALTH::test
```

Register it in `tests/cpp/CMakeLists.txt`, after `test_ramachandran.cpp`:

```cmake
    test_ramachandran.cpp
    test_sasa.cpp
```

- [ ] **Step 2: Run the build to verify it fails.** `cmake --build build/debug -j8`. Expected: FAIL, `'geometry/sasa.h' file not found`.

- [ ] **Step 3: Write the neighbor grid.** Create `src/geometry/neighbor_grid.h`:

```cpp
#ifndef OEHEALTH_SRC_GEOMETRY_NEIGHBOR_GRID_H
#define OEHEALTH_SRC_GEOMETRY_NEIGHBOR_GRID_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace OEHEALTH::geometry {

/// \brief A uniform grid of cubic cells over a set of points, for neighbor search.
///
/// Points with a non-finite coordinate are left out. Candidates() returns
/// every point in the cells that overlap a query cube, so callers still test
/// the exact distance; the grid only limits how many points they test.
class NeighborGrid {
public:
    /// \throws std::invalid_argument if cell_size is not finite and positive.
    NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size);

    /// \brief Indices of the points in cells overlapping the cube center +/- reach.
    ///
    /// Every point within reach of center is included; others may be too.
    /// Indices are in increasing order.
    std::vector<std::size_t> Candidates(const std::array<double, 3>& center, double reach) const;

private:
    std::int64_t CellIndex(double coordinate) const;
    static std::uint64_t Key(std::int64_t x, std::int64_t y, std::int64_t z);

    double cell_size_;
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;
};

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_NEIGHBOR_GRID_H
```

Create `src/geometry/neighbor_grid.cpp`:

```cpp
#include "geometry/neighbor_grid.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace OEHEALTH::geometry {

namespace {

// Each axis index is packed into 21 bits, offset so that negative indices fit.
constexpr std::int64_t AXIS_OFFSET = 1'048'576; // 2^20
constexpr std::uint64_t AXIS_MASK = (std::uint64_t{1} << 21U) - 1U;

bool is_finite(const std::array<double, 3>& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

} // namespace

NeighborGrid::NeighborGrid(const std::vector<std::array<double, 3>>& points, double cell_size)
    : cell_size_(cell_size) {
    if (!std::isfinite(cell_size) || cell_size <= 0.0) {
        throw std::invalid_argument("neighbor grid cell size must be finite and positive");
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!is_finite(points[i])) {
            continue;
        }
        cells_[Key(CellIndex(points[i][0]), CellIndex(points[i][1]), CellIndex(points[i][2]))]
            .push_back(i);
    }
}

std::int64_t NeighborGrid::CellIndex(double coordinate) const {
    return static_cast<std::int64_t>(std::floor(coordinate / cell_size_));
}

std::uint64_t NeighborGrid::Key(std::int64_t x, std::int64_t y, std::int64_t z) {
    const auto pack = [](std::int64_t value) {
        return static_cast<std::uint64_t>(value + AXIS_OFFSET) & AXIS_MASK;
    };
    return (pack(x) << 42U) | (pack(y) << 21U) | pack(z);
}

std::vector<std::size_t> NeighborGrid::Candidates(const std::array<double, 3>& center,
                                                  double reach) const {
    std::vector<std::size_t> found;
    if (!is_finite(center) || !std::isfinite(reach) || reach < 0.0) {
        return found;
    }
    const std::int64_t x0 = CellIndex(center[0] - reach);
    const std::int64_t x1 = CellIndex(center[0] + reach);
    const std::int64_t y0 = CellIndex(center[1] - reach);
    const std::int64_t y1 = CellIndex(center[1] + reach);
    const std::int64_t z0 = CellIndex(center[2] - reach);
    const std::int64_t z1 = CellIndex(center[2] + reach);
    for (std::int64_t x = x0; x <= x1; ++x) {
        for (std::int64_t y = y0; y <= y1; ++y) {
            for (std::int64_t z = z0; z <= z1; ++z) {
                const auto cell = cells_.find(Key(x, y, z));
                if (cell != cells_.end()) {
                    found.insert(found.end(), cell->second.begin(), cell->second.end());
                }
            }
        }
    }
    std::sort(found.begin(), found.end());
    return found;
}

} // namespace OEHEALTH::geometry
```

- [ ] **Step 4: Write the SASA unit.** Create `src/geometry/sasa.h`:

```cpp
#ifndef OEHEALTH_SRC_GEOMETRY_SASA_H
#define OEHEALTH_SRC_GEOMETRY_SASA_H

#include <array>
#include <cstddef>
#include <vector>

namespace OEHEALTH::geometry {

/// \brief Test points per sphere in solvent_accessible_areas.
constexpr std::size_t SASA_POINT_COUNT = 960;

/// \brief One atom's sphere for a solvent-accessible surface calculation.
struct SasaSphere {
    std::array<double, 3> center{0.0, 0.0, 0.0};
    double radius = 0.0;           ///< Atomic radius in angstroms, without the probe.
    char alternate_location = ' '; ///< Blank (' ' or '\0') or one conformer code.
};

/// \brief Point k (0 <= k < n) of the golden-section spiral on the unit sphere.
///
/// z = 1 - (2k + 1)/n, r = sqrt(1 - z^2), phi = k * pi * (3 - sqrt(5)), and the
/// point is (r cos phi, r sin phi, z).
std::array<double, 3> spiral_point(std::size_t k, std::size_t n);

/// \brief Whether a sphere covers a point: strictly closer than the radius.
///
/// A point exactly on the sphere's surface is not covered.
bool sphere_covers(const std::array<double, 3>& center, double radius,
                   const std::array<double, 3>& point);

/// \brief Shrake-Rupley solvent-accessible areas of selected spheres, in square angstroms.
///
/// Each target's sphere, of radius plus probe_radius, carries point_count
/// spiral points. A point is exposed when no other sphere's expanded sphere
/// covers it, and the area is the exposed fraction times the expanded
/// sphere's area. A sphere never shields itself, and spheres with non-finite
/// centers or radii never shield.
///
/// Alternate locations: two spheres can shield each other only when either
/// code is blank or both codes are equal. A target with a non-blank code c is
/// measured once, against blank spheres and spheres of code c. A blank target
/// is measured once per non-blank code found among the other spheres, each
/// time against blank spheres and spheres of that code, and its area is the
/// largest of those; with no non-blank code it is measured once against the
/// blank spheres. So no measurement mixes conformer A with conformer B.
///
/// \returns One area per entry of targets, in the same order; NaN for a
///          target whose center or radius is not finite.
std::vector<double> solvent_accessible_areas(const std::vector<SasaSphere>& spheres,
                                             const std::vector<std::size_t>& targets,
                                             double probe_radius,
                                             std::size_t point_count = SASA_POINT_COUNT);

} // namespace OEHEALTH::geometry

#endif // OEHEALTH_SRC_GEOMETRY_SASA_H
```

Create `src/geometry/sasa.cpp`:

```cpp
#include "geometry/sasa.h"

#include "geometry/neighbor_grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

namespace OEHEALTH::geometry {

namespace {

constexpr double PI = 3.14159265358979323846;

bool is_blank(char code) { return code == ' ' || code == '\0'; }

bool usable(const SasaSphere& sphere) {
    return std::isfinite(sphere.center[0]) && std::isfinite(sphere.center[1]) &&
           std::isfinite(sphere.center[2]) && std::isfinite(sphere.radius);
}

// Exposed area of one target against one set of shielding spheres.
double exposed_area(const SasaSphere& target, double expanded,
                    const std::vector<SasaSphere>& spheres, const std::vector<std::size_t>& shields,
                    double probe_radius, const std::vector<std::array<double, 3>>& unit_points) {
    std::size_t exposed = 0;
    // The shield that covered the previous point usually covers the next one
    // too, since consecutive spiral points are close; testing it first skips
    // most of the list.
    std::size_t last = std::numeric_limits<std::size_t>::max();
    for (const std::array<double, 3>& unit : unit_points) {
        const std::array<double, 3> point{target.center[0] + expanded * unit[0],
                                          target.center[1] + expanded * unit[1],
                                          target.center[2] + expanded * unit[2]};
        bool covered = false;
        if (last != std::numeric_limits<std::size_t>::max()) {
            const SasaSphere& shield = spheres[last];
            covered = sphere_covers(shield.center, shield.radius + probe_radius, point);
        }
        if (!covered) {
            for (const std::size_t j : shields) {
                const SasaSphere& shield = spheres[j];
                if (sphere_covers(shield.center, shield.radius + probe_radius, point)) {
                    covered = true;
                    last = j;
                    break;
                }
            }
        }
        if (!covered) {
            ++exposed;
            last = std::numeric_limits<std::size_t>::max();
        }
    }
    return static_cast<double>(exposed) / static_cast<double>(unit_points.size()) * 4.0 * PI *
           expanded * expanded;
}

} // namespace

std::array<double, 3> spiral_point(std::size_t k, std::size_t n) {
    const double z = 1.0 - (2.0 * static_cast<double>(k) + 1.0) / static_cast<double>(n);
    const double r = std::sqrt(1.0 - z * z);
    const double phi = static_cast<double>(k) * PI * (3.0 - std::sqrt(5.0));
    return {r * std::cos(phi), r * std::sin(phi), z};
}

bool sphere_covers(const std::array<double, 3>& center, double radius,
                   const std::array<double, 3>& point) {
    const double dx = point[0] - center[0];
    const double dy = point[1] - center[1];
    const double dz = point[2] - center[2];
    return dx * dx + dy * dy + dz * dz < radius * radius;
}

std::vector<double> solvent_accessible_areas(const std::vector<SasaSphere>& spheres,
                                             const std::vector<std::size_t>& targets,
                                             double probe_radius, std::size_t point_count) {
    std::vector<double> areas(targets.size(), std::numeric_limits<double>::quiet_NaN());

    std::vector<std::array<double, 3>> unit_points(point_count);
    for (std::size_t k = 0; k < point_count; ++k) {
        unit_points[k] = spiral_point(k, point_count);
    }

    // Centers of spheres that can shield, and the conformer codes among them.
    std::vector<std::array<double, 3>> centers(spheres.size());
    double max_expanded = 0.0;
    std::set<char> codes;
    for (std::size_t i = 0; i < spheres.size(); ++i) {
        if (!usable(spheres[i])) {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            centers[i] = {nan, nan, nan};
            continue;
        }
        centers[i] = spheres[i].center;
        max_expanded = std::max(max_expanded, spheres[i].radius + probe_radius);
        if (!is_blank(spheres[i].alternate_location)) {
            codes.insert(spheres[i].alternate_location);
        }
    }
    if (max_expanded <= 0.0) {
        max_expanded = 1.0;
    }
    // Two expanded spheres overlap only when their centers are closer than
    // the sum of their radii, at most the largest expanded diameter.
    const NeighborGrid grid(centers, 2.0 * max_expanded);

    for (std::size_t t = 0; t < targets.size(); ++t) {
        const std::size_t i = targets[t];
        const SasaSphere& target = spheres[i];
        if (!usable(target)) {
            continue;
        }
        const double expanded = target.radius + probe_radius;
        std::vector<std::size_t> nearby;
        bool nearby_has_code = false;
        for (const std::size_t j : grid.Candidates(target.center, expanded + max_expanded)) {
            if (j == i) {
                continue;
            }
            const double reach = expanded + spheres[j].radius + probe_radius;
            const double dx = spheres[j].center[0] - target.center[0];
            const double dy = spheres[j].center[1] - target.center[1];
            const double dz = spheres[j].center[2] - target.center[2];
            if (dx * dx + dy * dy + dz * dz >= reach * reach) {
                continue;
            }
            nearby.push_back(j);
            nearby_has_code = nearby_has_code || !is_blank(spheres[j].alternate_location);
        }

        const auto shields_in_view = [&](char view) {
            std::vector<std::size_t> shields;
            for (const std::size_t j : nearby) {
                const char code = spheres[j].alternate_location;
                if (is_blank(code) || code == view) {
                    shields.push_back(j);
                }
            }
            return shields;
        };

        if (!is_blank(target.alternate_location)) {
            areas[t] =
                exposed_area(target, expanded, spheres, shields_in_view(target.alternate_location),
                             probe_radius, unit_points);
        } else if (codes.empty() || !nearby_has_code) {
            // Every view sees the same blank shields, so one measurement serves.
            areas[t] = exposed_area(target, expanded, spheres, shields_in_view(' '), probe_radius,
                                    unit_points);
        } else {
            double largest = 0.0;
            for (const char view : codes) {
                largest =
                    std::max(largest, exposed_area(target, expanded, spheres, shields_in_view(view),
                                                   probe_radius, unit_points));
            }
            areas[t] = largest;
        }
    }
    return areas;
}

} // namespace OEHEALTH::geometry
```

Add both sources to `CMakeLists.txt`, in the `src/geometry/` block:

```cmake
    src/geometry/measure.cpp
    src/geometry/neighbor_grid.cpp
    src/geometry/plane_fit.cpp
    src/geometry/sasa.cpp
    src/geometry/targets.cpp
```

- [ ] **Step 5: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='Sasa.*'`. Expected: 9 tests pass. Then the full C++ binary: every test passes (275 when this task is applied alone on master).

- [ ] **Step 6: Format and lint.** clang-format and clang-tidy (commands above) on the five new files: no output.

- [ ] **Step 7: Commit.**

```bash
git add src/geometry/neighbor_grid.h src/geometry/neighbor_grid.cpp src/geometry/sasa.h src/geometry/sasa.cpp tests/cpp/test_sasa.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add a neighbor grid and Shrake-Rupley SASA with conformer views"
```

---

### Task 2: ProtOr radii and the FreeSASA reference

**Risk tier:** high — a new generator script whose committed output (the FreeSASA reference CSVs) the SASA tests trust as their oracle, plus a transcribed data table.

**Depends on:** Task 1

**Files:**
- Create: `src/data/protor_radii.h`, `src/data/protor_radii.cpp`
- Create: `scripts/generate_freesasa_reference.py`
- Create: `tests/data/freesasa_protor_reference.csv`, `tests/data/freesasa_protor_radii.csv` (generated in Step 5)
- Create: `tests/cpp/test_sasa_reference.cpp`
- Modify: `CMakeLists.txt` (source list, after `src/data/allen_1987.cpp`)
- Modify: `tests/cpp/CMakeLists.txt` (after `test_sasa.cpp`)
- Modify: `pyproject.toml:109-117` and `pyproject.toml:137` (ruff and mypy lists)

**Interfaces:**
- Consumes: `geometry::SasaSphere` and `geometry::solvent_accessible_areas` from Task 1.
- Produces, in `src/data/protor_radii.h`: `struct OEHEALTH::data::ProtorRadius { const char* residue; const char* atom; double radius; }`; `RowSpan<ProtorRadius> protor_radii()` (187 rows, ordered by residue then atom name); `std::optional<double> protor_radius(const std::string& residue, const std::string& atom)` (exact, case-sensitive match); `double sasa_radius(const OEChem::OEAtomBase* atom)` (ProtOr for a standard residue after trimming names, else `OEGetBondiVdWRadius`, else 2.0). Task 5 uses `sasa_radius`.

`OEGetBondiVdWRadius` returns 2.0 itself for most elements it has no value for; only element 0 (a dummy atom) returns 0, so that is the case the fallback test uses.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_sasa_reference.cpp`:

```cpp
#include <gtest/gtest.h>

#include "data/protor_radii.h"
#include "geometry/sasa.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace OEHEALTH::test {

namespace {

using geometry::SasaSphere;

/// Split one CSV line on commas; the reference files never quote fields.
std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) {
        fields.push_back(field);
    }
    if (!line.empty() && line.back() == ',') {
        fields.emplace_back();
    }
    return fields;
}

/// Data rows of a tests/data CSV, without its # comments and header line.
std::vector<std::vector<std::string>> read_csv(const std::string& file_name) {
    std::ifstream file(std::string(OEHEALTH_TEST_DATA_DIR) + "/" + file_name);
    std::vector<std::vector<std::string>> rows;
    std::string line;
    bool header = true;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        if (header) {
            header = false;
            continue;
        }
        rows.push_back(split_csv(line));
    }
    return rows;
}

// Chain, residue number, insert code, atom name.
using AtomKey = std::tuple<std::string, int, std::string, std::string>;

struct Reference {
    double radius;
    double area;
};

/// Compare per-atom areas with the FreeSASA reference for one structure.
///
/// The spheres are the structure as the reference saw it: ATOM records of
/// standard residues, heavy atoms only, ProtOr radii.
void expect_matches_freesasa(const std::string& pdb) {
    std::map<AtomKey, Reference> reference;
    for (const auto& row : read_csv("freesasa_protor_reference.csv")) {
        if (row[0] == pdb) {
            reference[{row[1], std::stoi(row[2]), row[3], row[5]}] = {std::stod(row[6]),
                                                                      std::stod(row[7])};
        }
    }
    ASSERT_FALSE(reference.empty()) << pdb;

    OEChem::OEGraphMol mol;
    read_test_molecule(mol, pdb);
    std::vector<SasaSphere> spheres;
    std::vector<std::size_t> targets;
    std::vector<AtomKey> keys;
    std::vector<double> radii;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        const std::string residue_name = trimmed(residue.GetName());
        if (residue.IsHetAtom() || atom->GetAtomicNum() == OEChem::OEElemNo::H) {
            continue;
        }
        const auto radius = data::protor_radius(residue_name, trimmed(atom->GetName()));
        if (!radius) {
            continue;
        }
        std::array<double, 3> xyz{};
        mol.GetCoords(atom, xyz.data());
        const char insert = residue.GetInsertCode();
        const AtomKey key{std::string(1, residue.GetChainID()), residue.GetResidueNumber(),
                          insert == ' ' ? "" : std::string(1, insert), trimmed(atom->GetName())};
        if (reference.count(key) != 0) {
            targets.push_back(spheres.size());
            keys.push_back(key);
            radii.push_back(*radius);
        }
        spheres.push_back({xyz, *radius, ' '});
    }
    ASSERT_EQ(targets.size(), reference.size()) << pdb;

    const std::vector<double> areas = geometry::solvent_accessible_areas(spheres, targets, 1.4);
    double ours = 0.0;
    double theirs = 0.0;
    for (std::size_t t = 0; t < targets.size(); ++t) {
        const Reference& expected = reference.at(keys[t]);
        SCOPED_TRACE(pdb + " " + std::get<0>(keys[t]) + " " + std::to_string(std::get<1>(keys[t])) +
                     std::get<2>(keys[t]) + " " + std::get<3>(keys[t]));
        EXPECT_NEAR(radii[t], expected.radius, 1e-6);
        EXPECT_NEAR(areas[t], expected.area, 1.5);
        if (expected.area == 0.0) {
            EXPECT_LE(areas[t], 1.0);
        }
        ours += areas[t];
        theirs += expected.area;
    }
    EXPECT_NEAR(ours, theirs, 0.01 * theirs) << pdb;
}

} // namespace

TEST(ProtorRadii, MatchEveryFreesasaEntry) {
    const auto rows = read_csv("freesasa_protor_radii.csv");
    ASSERT_EQ(rows.size(), data::protor_radii().size());
    for (const auto& row : rows) {
        SCOPED_TRACE(row[0] + " " + row[1]);
        const auto radius = data::protor_radius(row[0], row[1]);
        ASSERT_TRUE(radius.has_value());
        EXPECT_NEAR(*radius, std::stod(row[2]), 1e-6);
    }
}

TEST(ProtorRadii, SortedAndExactLookup) {
    std::vector<std::pair<std::string, std::string>> keys;
    for (const data::ProtorRadius& row : data::protor_radii()) {
        keys.emplace_back(row.residue, row.atom);
    }
    EXPECT_TRUE(std::is_sorted(keys.begin(), keys.end()));
    EXPECT_EQ(std::adjacent_find(keys.begin(), keys.end()), keys.end());
    EXPECT_FALSE(data::protor_radius("ALA", "CG").has_value());
    EXPECT_FALSE(data::protor_radius("HOH", "O").has_value());
    EXPECT_FALSE(data::protor_radius("ala", "N").has_value());
    EXPECT_EQ(data::protor_radius("TYR", "OH"), std::optional<double>(1.46));
}

TEST(ProtorRadii, SasaRadiusFallsBackToBondi) {
    OEChem::OEGraphMol mol;
    // Padded names, as the PDB reader stores them, still find ProtOr entries.
    OEChem::OEAtomBase* og = add_atom(mol, OEChem::OEElemNo::O, " OG ", "SER", 1, 0, 0, 0);
    // A standard residue atom the table lacks takes the Bondi radius.
    OEChem::OEAtomBase* odd = add_atom(mol, OEChem::OEElemNo::S, "SX", "SER", 1, 0, 0, 0);
    // An atom of a non-standard residue takes the Bondi radius too.
    OEChem::OEAtomBase* ligand_o = add_atom(mol, OEChem::OEElemNo::O, "OG", "LIG", 2, 0, 0, 0);
    // OEGetBondiVdWRadius returns 2.0 for most elements it lacks; only element 0
    // (a dummy atom) returns 0, which takes the 2.0 fallback.
    OEChem::OEAtomBase* metal = add_atom(mol, 0U, "XX", "LIG", 2, 0, 0, 0);
    EXPECT_EQ(std::optional<double>(data::sasa_radius(og)), data::protor_radius("SER", "OG"));
    EXPECT_DOUBLE_EQ(data::sasa_radius(odd), OEChem::OEGetBondiVdWRadius(OEChem::OEElemNo::S));
    EXPECT_DOUBLE_EQ(data::sasa_radius(ligand_o), OEChem::OEGetBondiVdWRadius(OEChem::OEElemNo::O));
    ASSERT_DOUBLE_EQ(OEChem::OEGetBondiVdWRadius(0U), 0.0);
    EXPECT_DOUBLE_EQ(data::sasa_radius(metal), 2.0);
}

TEST(SasaReference, CrambinMatchesFreesasa) { expect_matches_freesasa("1crn.pdb"); }

TEST(SasaReference, MyoglobinMatchesFreesasa) { expect_matches_freesasa("1A6M.pdb"); }

} // namespace OEHEALTH::test
```

Register it in `tests/cpp/CMakeLists.txt`, after `test_sasa.cpp`:

```cmake
    test_sasa.cpp
    test_sasa_reference.cpp
```

- [ ] **Step 2: Run the build to verify it fails.** `cmake --build build/debug -j8`. Expected: FAIL, `'data/protor_radii.h' file not found`.

- [ ] **Step 3: Write the radii table.** Create `src/data/protor_radii.h`:

```cpp
#ifndef OEHEALTH_DATA_PROTOR_RADII_H
#define OEHEALTH_DATA_PROTOR_RADII_H

#include "data/row_span.h"

#include <oechem.h>

#include <optional>
#include <string>

namespace OEHEALTH::data {

/// \brief One ProtOr united-atom radius (Tsai et al., 1999), in angstroms.
struct ProtorRadius {
    const char* residue;
    const char* atom;
    double radius;
};

/// \brief The ProtOr radii of the 20 standard residues, ordered by residue and atom name.
RowSpan<ProtorRadius> protor_radii();

/// \brief The ProtOr radius for a residue and atom name, both compared exactly.
/// \returns The radius, or nothing when the table has no such entry.
std::optional<double> protor_radius(const std::string& residue, const std::string& atom);

/// \brief An atom's radius for burial: the ProtOr radius for an atom of a
///        standard residue, otherwise OEGetBondiVdWRadius of its element, and
///        2.0 A for an element without a Bondi radius.
///
/// Residue and atom names are trimmed before the ProtOr lookup.
double sasa_radius(const OEChem::OEAtomBase* atom);

} // namespace OEHEALTH::data

#endif // OEHEALTH_DATA_PROTOR_RADII_H
```

Create `src/data/protor_radii.cpp`:

```cpp
// ProtOr radii (Tsai et al., 1999) for the 20 standard amino acids.
//
// Transcribed from FreeSASA 2.2.1, lib/src/classifier_protor.c (generated by
// FreeSASA from its share/protor.config), keeping the 20 standard residues and
// sorting each residue's atoms by name.
// Source SHA-256: b269d23c59fbdd30d278a92138a772c042d86d49d1702faf61d317d1db341688
// Reference: Tsai, J., Taylor, R., Chothia, C. & Gerstein, M. (1999). The
// packing density in proteins: standard radii and volumes. J. Mol. Biol. 290,
// 253-266.

#include "data/protor_radii.h"

#include "common.h"

#include <algorithm>
#include <array>
#include <cstring>
#include <utility>

namespace OEHEALTH::data {
namespace {

// Radius for an element OEGetBondiVdWRadius has no value for.
constexpr double FALLBACK_RADIUS = 2.0;

// clang-format off
constexpr std::array<ProtorRadius, 187> PROTOR_RADII{{
    {"ALA", "C", 1.61},
    {"ALA", "CA", 1.88},
    {"ALA", "CB", 1.88},
    {"ALA", "N", 1.64},
    {"ALA", "O", 1.42},
    {"ALA", "OXT", 1.46},
    {"ARG", "C", 1.61},
    {"ARG", "CA", 1.88},
    {"ARG", "CB", 1.88},
    {"ARG", "CD", 1.88},
    {"ARG", "CG", 1.88},
    {"ARG", "CZ", 1.61},
    {"ARG", "N", 1.64},
    {"ARG", "NE", 1.64},
    {"ARG", "NH1", 1.64},
    {"ARG", "NH2", 1.64},
    {"ARG", "O", 1.42},
    {"ARG", "OXT", 1.46},
    {"ASN", "C", 1.61},
    {"ASN", "CA", 1.88},
    {"ASN", "CB", 1.88},
    {"ASN", "CG", 1.61},
    {"ASN", "N", 1.64},
    {"ASN", "ND2", 1.64},
    {"ASN", "O", 1.42},
    {"ASN", "OD1", 1.42},
    {"ASN", "OXT", 1.46},
    {"ASP", "C", 1.61},
    {"ASP", "CA", 1.88},
    {"ASP", "CB", 1.88},
    {"ASP", "CG", 1.61},
    {"ASP", "N", 1.64},
    {"ASP", "O", 1.42},
    {"ASP", "OD1", 1.42},
    {"ASP", "OD2", 1.46},
    {"ASP", "OXT", 1.46},
    {"CYS", "C", 1.61},
    {"CYS", "CA", 1.88},
    {"CYS", "CB", 1.88},
    {"CYS", "N", 1.64},
    {"CYS", "O", 1.42},
    {"CYS", "OXT", 1.46},
    {"CYS", "SG", 1.77},
    {"GLN", "C", 1.61},
    {"GLN", "CA", 1.88},
    {"GLN", "CB", 1.88},
    {"GLN", "CD", 1.61},
    {"GLN", "CG", 1.88},
    {"GLN", "N", 1.64},
    {"GLN", "NE2", 1.64},
    {"GLN", "O", 1.42},
    {"GLN", "OE1", 1.42},
    {"GLN", "OXT", 1.46},
    {"GLU", "C", 1.61},
    {"GLU", "CA", 1.88},
    {"GLU", "CB", 1.88},
    {"GLU", "CD", 1.61},
    {"GLU", "CG", 1.88},
    {"GLU", "N", 1.64},
    {"GLU", "O", 1.42},
    {"GLU", "OE1", 1.42},
    {"GLU", "OE2", 1.46},
    {"GLU", "OXT", 1.46},
    {"GLY", "C", 1.61},
    {"GLY", "CA", 1.88},
    {"GLY", "N", 1.64},
    {"GLY", "O", 1.42},
    {"GLY", "OXT", 1.46},
    {"HIS", "C", 1.61},
    {"HIS", "CA", 1.88},
    {"HIS", "CB", 1.88},
    {"HIS", "CD2", 1.76},
    {"HIS", "CE1", 1.76},
    {"HIS", "CG", 1.61},
    {"HIS", "N", 1.64},
    {"HIS", "ND1", 1.64},
    {"HIS", "NE2", 1.64},
    {"HIS", "O", 1.42},
    {"HIS", "OXT", 1.46},
    {"ILE", "C", 1.61},
    {"ILE", "CA", 1.88},
    {"ILE", "CB", 1.88},
    {"ILE", "CD1", 1.88},
    {"ILE", "CG1", 1.88},
    {"ILE", "CG2", 1.88},
    {"ILE", "N", 1.64},
    {"ILE", "O", 1.42},
    {"ILE", "OXT", 1.46},
    {"LEU", "C", 1.61},
    {"LEU", "CA", 1.88},
    {"LEU", "CB", 1.88},
    {"LEU", "CD1", 1.88},
    {"LEU", "CD2", 1.88},
    {"LEU", "CG", 1.88},
    {"LEU", "N", 1.64},
    {"LEU", "O", 1.42},
    {"LEU", "OXT", 1.46},
    {"LYS", "C", 1.61},
    {"LYS", "CA", 1.88},
    {"LYS", "CB", 1.88},
    {"LYS", "CD", 1.88},
    {"LYS", "CE", 1.88},
    {"LYS", "CG", 1.88},
    {"LYS", "N", 1.64},
    {"LYS", "NZ", 1.64},
    {"LYS", "O", 1.42},
    {"LYS", "OXT", 1.46},
    {"MET", "C", 1.61},
    {"MET", "CA", 1.88},
    {"MET", "CB", 1.88},
    {"MET", "CE", 1.88},
    {"MET", "CG", 1.88},
    {"MET", "N", 1.64},
    {"MET", "O", 1.42},
    {"MET", "OXT", 1.46},
    {"MET", "SD", 1.77},
    {"PHE", "C", 1.61},
    {"PHE", "CA", 1.88},
    {"PHE", "CB", 1.88},
    {"PHE", "CD1", 1.76},
    {"PHE", "CD2", 1.76},
    {"PHE", "CE1", 1.76},
    {"PHE", "CE2", 1.76},
    {"PHE", "CG", 1.61},
    {"PHE", "CZ", 1.76},
    {"PHE", "N", 1.64},
    {"PHE", "O", 1.42},
    {"PHE", "OXT", 1.46},
    {"PRO", "C", 1.61},
    {"PRO", "CA", 1.88},
    {"PRO", "CB", 1.88},
    {"PRO", "CD", 1.88},
    {"PRO", "CG", 1.88},
    {"PRO", "N", 1.64},
    {"PRO", "O", 1.42},
    {"PRO", "OXT", 1.46},
    {"SER", "C", 1.61},
    {"SER", "CA", 1.88},
    {"SER", "CB", 1.88},
    {"SER", "N", 1.64},
    {"SER", "O", 1.42},
    {"SER", "OG", 1.46},
    {"SER", "OXT", 1.46},
    {"THR", "C", 1.61},
    {"THR", "CA", 1.88},
    {"THR", "CB", 1.88},
    {"THR", "CG2", 1.88},
    {"THR", "N", 1.64},
    {"THR", "O", 1.42},
    {"THR", "OG1", 1.46},
    {"THR", "OXT", 1.46},
    {"TRP", "C", 1.61},
    {"TRP", "CA", 1.88},
    {"TRP", "CB", 1.88},
    {"TRP", "CD1", 1.76},
    {"TRP", "CD2", 1.61},
    {"TRP", "CE2", 1.61},
    {"TRP", "CE3", 1.76},
    {"TRP", "CG", 1.61},
    {"TRP", "CH2", 1.76},
    {"TRP", "CZ2", 1.76},
    {"TRP", "CZ3", 1.76},
    {"TRP", "N", 1.64},
    {"TRP", "NE1", 1.64},
    {"TRP", "O", 1.42},
    {"TRP", "OXT", 1.46},
    {"TYR", "C", 1.61},
    {"TYR", "CA", 1.88},
    {"TYR", "CB", 1.88},
    {"TYR", "CD1", 1.76},
    {"TYR", "CD2", 1.76},
    {"TYR", "CE1", 1.76},
    {"TYR", "CE2", 1.76},
    {"TYR", "CG", 1.61},
    {"TYR", "CZ", 1.61},
    {"TYR", "N", 1.64},
    {"TYR", "O", 1.42},
    {"TYR", "OH", 1.46},
    {"TYR", "OXT", 1.46},
    {"VAL", "C", 1.61},
    {"VAL", "CA", 1.88},
    {"VAL", "CB", 1.88},
    {"VAL", "CG1", 1.88},
    {"VAL", "CG2", 1.88},
    {"VAL", "N", 1.64},
    {"VAL", "O", 1.42},
    {"VAL", "OXT", 1.46},
}};
// clang-format on

bool row_less(const ProtorRadius& row, const std::pair<const char*, const char*>& key) {
    const int residue = std::strcmp(row.residue, key.first);
    return residue < 0 || (residue == 0 && std::strcmp(row.atom, key.second) < 0);
}

} // namespace

RowSpan<ProtorRadius> protor_radii() { return {PROTOR_RADII.data(), PROTOR_RADII.size()}; }

std::optional<double> protor_radius(const std::string& residue, const std::string& atom) {
    const std::pair<const char*, const char*> key{residue.c_str(), atom.c_str()};
    const auto found = std::lower_bound(PROTOR_RADII.begin(), PROTOR_RADII.end(), key, row_less);
    if (found == PROTOR_RADII.end() || residue != found->residue || atom != found->atom) {
        return std::nullopt;
    }
    return found->radius;
}

double sasa_radius(const OEChem::OEAtomBase* atom) {
    const std::string residue = trim(OEChem::OEAtomGetResidue(atom).GetName());
    if (is_standard_amino_acid(residue)) {
        if (const auto radius = protor_radius(residue, trimmed_atom_name(atom))) {
            return *radius;
        }
    }
    const double radius = OEChem::OEGetBondiVdWRadius(atom->GetAtomicNum());
    return radius > 0.0 ? radius : FALLBACK_RADIUS;
}

} // namespace OEHEALTH::data
```

Add the source to `CMakeLists.txt`:

```cmake
    src/data/allen_1987.cpp
    src/data/protor_radii.cpp
```

- [ ] **Step 4: Write the generator.** Create `scripts/generate_freesasa_reference.py`:

```python
"""Generate the FreeSASA reference files for the buried hydrogen-bond tests.

Two outputs, both under ``tests/data``:

``freesasa_protor_reference.csv``
    Per-atom solvent-accessible areas of the assessed polar atoms of 1crn and
    1A6M. Each structure is filtered first: ATOM records of the 20 standard
    residues only (no HETATM, so no waters, heme or sulfate), no hydrogens, and
    alternate locations blank or A only. FreeSASA then runs on the filtered
    file with its default ProtOr classifier, a 1.4 A probe, and Lee & Richards
    at 100 slices per atom.

``freesasa_protor_radii.csv``
    FreeSASA's ProtOr radius for every atom of the 20 standard residues in
    FreeSASA's built-in ProtOr table, read from ``lib/src/classifier_protor.c``
    of the FreeSASA 2.2.1 source distribution and checked against the
    installed classifier.

Run it in a throwaway virtual environment, with FreeSASA 2.2.1 installed from
its source tarball once the tarball's SHA-256 matches
5630e65d619cf6a062028d7c6297afe8c5b18c677c75f1c32a0938399f4f6850::

    curl -fLO https://files.pythonhosted.org/packages/source/f/freesasa/freesasa-2.2.1.tar.gz
    shasum -a 256 freesasa-2.2.1.tar.gz
    uv venv /tmp/fsvenv && uv pip install -p /tmp/fsvenv/bin/python freesasa-2.2.1.tar.gz
    tar xzf freesasa-2.2.1.tar.gz
    /tmp/fsvenv/bin/python -I scripts/generate_freesasa_reference.py \\
        --protor-source freesasa-2.2.1/lib/src/classifier_protor.c
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import tempfile
from importlib import metadata
from pathlib import Path

import freesasa  # type: ignore[import-not-found]

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data"
STRUCTURES = ("1crn.pdb", "1A6M.pdb")
FREESASA_VERSION = "2.2.1"
N_SLICES = 100
PROBE_RADIUS = 1.4

STANDARD_RESIDUES = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
)  # fmt: skip

# The spec's roles table: backbone atoms of every residue, then side chains.
BACKBONE_POLAR = ("N", "O", "OXT")
SIDE_CHAIN_POLAR = {
    "SER": ("OG",),
    "THR": ("OG1",),
    "TYR": ("OH",),
    "ASN": ("OD1", "ND2"),
    "GLN": ("OE1", "NE2"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
    "LYS": ("NZ",),
    "ARG": ("NE", "NH1", "NH2"),
    "TRP": ("NE1",),
    "HIS": ("ND1", "NE2"),
}


def is_assessed(residue: str, atom: str) -> bool:
    """Return whether the spec assesses this atom of a standard residue."""
    if atom == "N" and residue == "PRO":
        return False
    return atom in BACKBONE_POLAR or atom in SIDE_CHAIN_POLAR.get(residue, ())


def filter_structure(source: Path) -> list[str]:
    """Keep standard-residue ATOM records without hydrogens, altloc blank or A."""
    kept = []
    for line in source.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[17:20] not in STANDARD_RESIDUES or line[16] not in (" ", "A"):
            continue
        element = line[76:78].strip()
        name = line[12:16].strip()
        if element in ("H", "D") or (not element and name.startswith(("H", "D"))):
            continue
        kept.append(line)
    kept.append("END")
    return kept


def reference_rows(pdb: str) -> list[list[str]]:
    """Run FreeSASA on one filtered structure and return its assessed-atom rows."""
    lines = filter_structure(DATA / pdb)
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / pdb
        path.write_text("\n".join(lines) + "\n")
        structure = freesasa.Structure(str(path))
        result = freesasa.calc(
            structure,
            freesasa.Parameters(
                {
                    "algorithm": freesasa.LeeRichards,
                    "n-slices": N_SLICES,
                    "probe-radius": PROBE_RADIUS,
                }
            ),
        )
    rows = []
    for i in range(structure.nAtoms()):
        residue = structure.residueName(i).strip()
        atom = structure.atomName(i).strip()
        if not is_assessed(residue, atom):
            continue
        number = structure.residueNumber(i).strip()
        insert = number[-1] if number and not number[-1].isdigit() else ""
        number = number[:-1] if insert else number
        rows.append(
            [
                pdb,
                structure.chainLabel(i).strip(),
                number,
                insert,
                residue,
                atom,
                f"{structure.radius(i):.4f}",
                f"{result.atomArea(i):.4f}",
            ]
        )
    return rows


def protor_rows(source: Path) -> list[list[str]]:
    """Read FreeSASA's ProtOr table for the 20 standard residues."""
    text = source.read_text()
    classifier = freesasa.Classifier()
    rows = []
    for residue in STANDARD_RESIDUES:
        names = re.search(rf"protor_{residue}_atom_name\[\] = \{{([^}}]*)\}}", text)
        radii = re.search(rf"protor_{residue}_atom_radius\[\] = \{{([^}}]*)\}}", text)
        if names is None or radii is None:
            raise SystemExit(f"no ProtOr entry for {residue} in {source}")
        atom_names = [n.strip().strip('"') for n in names.group(1).split(",") if n.strip()]
        atom_radii = [float(r) for r in radii.group(1).split(",") if r.strip()]
        for atom, radius in sorted(zip(atom_names, atom_radii, strict=True)):
            if abs(classifier.radius(residue, atom) - radius) > 1e-9:
                raise SystemExit(f"{residue} {atom}: source and classifier disagree")
            rows.append([residue, atom, f"{radius:.2f}"])
    return rows


def write_csv(
    path: Path, header_lines: list[str], fields: list[str], rows: list[list[str]]
) -> None:
    """Write a CSV whose comment lines record how it was made."""
    with path.open("w", newline="") as handle:
        for line in header_lines:
            handle.write(f"# {line}\n")
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    """Write both reference files."""
    parser = argparse.ArgumentParser(description="Generate the FreeSASA reference files.")
    parser.add_argument(
        "--protor-source",
        type=Path,
        required=True,
        help="lib/src/classifier_protor.c from the FreeSASA 2.2.1 source distribution",
    )
    args = parser.parse_args(argv)
    installed = metadata.version("freesasa")
    if installed != FREESASA_VERSION:
        raise SystemExit(f"FreeSASA {FREESASA_VERSION} is required, found {installed}")

    area_rows = [row for pdb in STRUCTURES for row in reference_rows(pdb)]
    write_csv(
        DATA / "freesasa_protor_reference.csv",
        [
            f"FreeSASA {FREESASA_VERSION}, default ProtOr classifier, Lee & Richards, "
            f"{N_SLICES} slices per atom, probe {PROBE_RADIUS} A.",
            "Input: ATOM records of standard residues, no hydrogens, altloc blank or A.",
            "Made by scripts/generate_freesasa_reference.py.",
        ],
        ["pdb", "chain", "residue_number", "insert_code", "residue", "atom", "radius", "area"],
        area_rows,
    )
    radius_rows = protor_rows(args.protor_source)
    write_csv(
        DATA / "freesasa_protor_radii.csv",
        [
            f"FreeSASA {FREESASA_VERSION} built-in ProtOr radii, 20 standard residues.",
            "Made by scripts/generate_freesasa_reference.py from lib/src/classifier_protor.c.",
        ],
        ["residue", "atom", "radius"],
        radius_rows,
    )
    print(f"{len(area_rows)} area rows, {len(radius_rows)} radius rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
```

Add it to both lint lists in `pyproject.toml`. In `[tool.ruff]` `include`, after `"scripts/generate_allen_1987.py",`:

```toml
    "scripts/generate_freesasa_reference.py",
```

In `[tool.mypy]`, replace the `files` line with:

```toml
files = ["python/oehealth", "scripts/generate_engh_huber.py", "scripts/check_allen_1987.py", "scripts/generate_allen_1987.py", "scripts/generate_freesasa_reference.py", "tests/python"]
```

- [ ] **Step 5: Generate the reference files.** Run this block from the worktree root as one command. It works in a new `mktemp -d` directory and stops at the first failure. It downloads the FreeSASA 2.2.1 source tarball and enforces its SHA-256 before anything else touches it, checks that every path in it stays under `freesasa-2.2.1/`, and only then installs FreeSASA into a throwaway virtual environment from that verified tarball (the build backend it needs still comes from the package index, as for any source install). It then checks that `classifier_protor.c` hashes to the value `src/data/protor_radii.cpp` records, runs the generator with `python -I`, and checks that the two generated CSVs hash to the values below.

```bash
(
set -euo pipefail
WORK=$(mktemp -d "${TMPDIR:-/tmp}/freesasa.XXXXXX")
SDIST="$WORK/sdist/freesasa-2.2.1.tar.gz"
PROTOR="$WORK/sdist/freesasa-2.2.1/lib/src/classifier_protor.c"
uv venv "$WORK/venv"
mkdir "$WORK/sdist"
curl -fsSL -o "$SDIST" https://files.pythonhosted.org/packages/source/f/freesasa/freesasa-2.2.1.tar.gz
echo "5630e65d619cf6a062028d7c6297afe8c5b18c677c75f1c32a0938399f4f6850  $SDIST" | shasum -a 256 -c -
if tar -tzf "$SDIST" | grep -v '^freesasa-2\.2\.1/'; then echo "unexpected path in the archive" >&2; exit 1; fi
uv pip install -p "$WORK/venv/bin/python" "$SDIST"
tar -xzf "$SDIST" -C "$WORK/sdist"
echo "b269d23c59fbdd30d278a92138a772c042d86d49d1702faf61d317d1db341688  $PROTOR" | shasum -a 256 -c -
"$WORK/venv/bin/python" -I scripts/generate_freesasa_reference.py --protor-source "$PROTOR"
shasum -a 256 -c - <<'SUMS'
fda4fafa63cd72274e82d9cc3eaad0821d4e03372aed0fada8acd0abf97a70bb  tests/data/freesasa_protor_reference.csv
6048e3e895d9d23e517fb430c384aa9fcb2b0b28a1bbb1a32f143919a536c10f  tests/data/freesasa_protor_radii.csv
SUMS
)
```

Expected: two `OK` lines for the downloads, `536 area rows, 187 radius rows`, and two `OK` lines for `tests/data/freesasa_protor_reference.csv` and `tests/data/freesasa_protor_radii.csv`; exit status 0. The first data row of the reference is `1crn.pdb,A,1,,THR,N,1.6400,21.4022`. A checksum failure on either download or either CSV is a plan conflict: stop and report it rather than editing any file.

- [ ] **Step 6: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProtorRadii.*:SasaReference.*'`. Expected: 5 tests pass. Then the full C++ binary: every test passes. Then `ruff check scripts/generate_freesasa_reference.py`, `ruff format --check scripts/generate_freesasa_reference.py` and `mypy --python-executable "$PY"`: no issues.

- [ ] **Step 7: Format and lint.** clang-format and clang-tidy on `src/data/protor_radii.h`, `src/data/protor_radii.cpp` and `tests/cpp/test_sasa_reference.cpp`: no output.

- [ ] **Step 8: Commit.**

```bash
git add src/data/protor_radii.h src/data/protor_radii.cpp scripts/generate_freesasa_reference.py tests/data/freesasa_protor_reference.csv tests/data/freesasa_protor_radii.csv tests/cpp/test_sasa_reference.cpp CMakeLists.txt tests/cpp/CMakeLists.txt pyproject.toml
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add ProtOr radii and check SASA against FreeSASA 2.2.1"
```

---

### Task 3: Shared helpers and polar-atom typing

**Risk tier:** standard — moves two helpers that `clashes` and `atom_integrity` use, and adds the roles table and hydrogen placement rules.

**Depends on:** none

**Files:**
- Modify: `src/common.h` (after `chain_id_of`, line 31), `src/common.cpp` (after `chain_id_of`, line 43)
- Modify: `src/assessments/clashes.cpp:39-59` (remove the local `within_three_bonds`)
- Modify: `src/assessments/atom_integrity.cpp:30-32` (remove the local `alternate_location`)
- Create: `src/hbond/polar_atoms.h`, `src/hbond/polar_atoms.cpp`
- Create: `tests/cpp/test_polar_atoms.cpp`
- Modify: `CMakeLists.txt` (after `src/geometry/targets.cpp`), `tests/cpp/CMakeLists.txt` (after `test_planar_groups.cpp`)

**Interfaces:**
- Produces, in `src/common.h`: `char alternate_location(const OEChem::OEAtomBase* atom)`; `bool is_blank_altloc(char code)` (space or NUL); `bool altlocs_compatible(char a, char b)`; `bool within_three_bonds(const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b)` (true when `a` is `b`, too).
- Produces, in `src/hbond/polar_atoms.h` (namespace `OEHEALTH::hbond`): `enum Role : unsigned { NO_ROLE, DONOR = 1, ACCEPTOR = 2, DONOR_AND_ACCEPTOR = 3 }`; `enum class Placement { FIXED_ONE, PLANAR, ROTATABLE, LINE }`; `struct PolarType` (fields `base_roles`, `assessed`, `histidine_ring`, `donates_with_hydrogen`, `placement`, `backbone_nitrogen`, `first_name`, `second_name`, `planar_angle`, `planar_single`); `std::optional<PolarType> classify(const OEChem::OEAtomBase*)`; `bool available_in_view(const OEChem::OEAtomBase*, char view)`; `unsigned roles_in_view(const OEChem::OEAtomBase*, const PolarType&, char view)`; `std::vector<const OEChem::OEAtomBase*> role_dependencies(const OEChem::OEAtomBase*, const PolarType&)`; `std::vector<const OEChem::OEAtomBase*> defining_atoms(const OEChem::OEAtomBase* donor, const PolarType&)`; `std::vector<const OEChem::OEAtomBase*> explicit_hydrogens(const OEChem::OEMolBase&, const OEChem::OEAtomBase* donor, char view)`; `std::vector<std::array<double, 3>> calculated_hydrogens(const OEChem::OEMolBase&, const OEChem::OEAtomBase* donor, const PolarType&, char view, const std::array<double, 3>& acceptor)`; `std::vector<std::array<double, 3>> donor_hydrogens(...)` (same parameters). Tasks 4 and 5 use all of them.

The 1IGT test prints each group's median and 95th percentile; the values are listed under "Measurements the pinned values come from" above.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_polar_atoms.cpp`:

```cpp
#include <gtest/gtest.h>

#include "common.h"
#include "hbond/polar_atoms.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using hbond::ACCEPTOR;
using hbond::DONOR;
using hbond::DONOR_AND_ACCEPTOR;
using hbond::Placement;
using Vec = std::array<double, 3>;

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

/// The atom's type; throws when classify() gives none, so tests never read an empty optional.
hbond::PolarType typed(const OEChem::OEAtomBase* atom) {
    const auto type = hbond::classify(atom);
    if (!type) {
        throw std::runtime_error("atom has no hydrogen-bond type");
    }
    return *type;
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, const Vec& xyz, int number = 1) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

void bond(OEChem::OEMolBase& mol, OEChem::OEAtomBase* a, OEChem::OEAtomBase* b) {
    mol.NewBond(a, b, 1);
}

double angle_at(const Vec& a, const Vec& b, const Vec& c) {
    const Vec u{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    const Vec v{c[0] - b[0], c[1] - b[1], c[2] - b[2]};
    const double cosine = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) /
                          std::sqrt((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) *
                                    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
    return std::acos(std::clamp(cosine, -1.0, 1.0)) * 180.0 / PI;
}

double distance(const Vec& a, const Vec& b) {
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                     (a[2] - b[2]) * (a[2] - b[2]));
}

void expect_vec_near(const Vec& actual, const Vec& expected, double tolerance = 1e-9) {
    EXPECT_NEAR(actual[0], expected[0], tolerance);
    EXPECT_NEAR(actual[1], expected[1], tolerance);
    EXPECT_NEAR(actual[2], expected[2], tolerance);
}

double radians(double degrees) { return degrees * PI / 180.0; }

/// A HIS ring fragment, ND1-CE1-NE2, with optional hydrogens.
struct HisRing {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd1;
    OEChem::OEAtomBase* ce1;
    OEChem::OEAtomBase* ne2;

    HisRing() {
        nd1 = add(mol, OEChem::OEElemNo::N, "ND1", "HIS", {0.0, 0.0, 0.0});
        ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "HIS", {1.1, 0.8, 0.0});
        ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", {2.2, 0.0, 0.0});
        bond(mol, nd1, ce1);
        bond(mol, ce1, ne2);
    }

    OEChem::OEAtomBase* AddHydrogen(OEChem::OEAtomBase* to, const std::string& name) {
        OEChem::OEAtomBase* hydrogen = add(mol, OEChem::OEElemNo::H, name, "HIS", {0.0, -1.0, 0.0});
        bond(mol, to, hydrogen);
        return hydrogen;
    }
};

unsigned roles(const OEChem::OEAtomBase* atom, char view = ' ') {
    const auto type = hbond::classify(atom);
    return type ? hbond::roles_in_view(atom, *type, view) : hbond::NO_ROLE;
}

} // namespace

TEST(CommonHelpers, AlternateLocationsAndBondDistance) {
    OEChem::OEGraphMol mol;
    // A chain a-b-c-d-e: d is three bonds from a, e is four.
    std::vector<OEChem::OEAtomBase*> chain;
    for (int i = 0; i < 5; ++i) {
        chain.push_back(
            add(mol, OEChem::OEElemNo::C, "C" + std::to_string(i), "LIG", {1.5 * i, 0.0, 0.0}));
        if (i > 0) {
            bond(mol, chain[i - 1], chain[i]);
        }
    }
    EXPECT_TRUE(within_three_bonds(chain[0], chain[0]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[1]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[2]));
    EXPECT_TRUE(within_three_bonds(chain[0], chain[3]));
    EXPECT_TRUE(within_three_bonds(chain[3], chain[0]));
    EXPECT_FALSE(within_three_bonds(chain[0], chain[4]));

    set_altloc(chain[1], 'A');
    EXPECT_EQ(alternate_location(chain[1]), 'A');
    EXPECT_TRUE(is_blank_altloc(alternate_location(chain[0])));
    EXPECT_TRUE(is_blank_altloc(' '));
    EXPECT_TRUE(is_blank_altloc('\0'));
    EXPECT_FALSE(is_blank_altloc('A'));
    EXPECT_TRUE(altlocs_compatible(' ', 'A'));
    EXPECT_TRUE(altlocs_compatible('B', '\0'));
    EXPECT_TRUE(altlocs_compatible('A', 'A'));
    EXPECT_FALSE(altlocs_compatible('A', 'B'));
}

TEST(PolarAtoms, ClassifiesEveryRowOfTheRolesTable) {
    struct Row {
        const char* residue;
        const char* atom;
        unsigned int element;
        unsigned roles;
    };
    const std::vector<Row> rows{
        {"ALA", "N", OEChem::OEElemNo::N, DONOR},
        {"GLY", "O", OEChem::OEElemNo::O, ACCEPTOR},
        {"LEU", "OXT", OEChem::OEElemNo::O, ACCEPTOR},
        {"SER", "OG", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"THR", "OG1", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"TYR", "OH", OEChem::OEElemNo::O, DONOR_AND_ACCEPTOR},
        {"ASN", "OD1", OEChem::OEElemNo::O, ACCEPTOR},
        {"ASN", "ND2", OEChem::OEElemNo::N, DONOR},
        {"GLN", "OE1", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLN", "NE2", OEChem::OEElemNo::N, DONOR},
        {"ASP", "OD1", OEChem::OEElemNo::O, ACCEPTOR},
        {"ASP", "OD2", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLU", "OE1", OEChem::OEElemNo::O, ACCEPTOR},
        {"GLU", "OE2", OEChem::OEElemNo::O, ACCEPTOR},
        {"LYS", "NZ", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NE", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NH1", OEChem::OEElemNo::N, DONOR},
        {"ARG", "NH2", OEChem::OEElemNo::N, DONOR},
        {"TRP", "NE1", OEChem::OEElemNo::N, DONOR},
        {"HIS", "ND1", OEChem::OEElemNo::N, DONOR_AND_ACCEPTOR},
        {"HIS", "NE2", OEChem::OEElemNo::N, DONOR_AND_ACCEPTOR},
    };
    for (const Row& row : rows) {
        SCOPED_TRACE(std::string(row.residue) + " " + row.atom);
        OEChem::OEGraphMol mol;
        // Padded, as the PDB reader stores names.
        OEChem::OEAtomBase* atom =
            add(mol, row.element, std::string(" ") + row.atom + " ", row.residue, {0, 0, 0});
        const auto type = hbond::classify(atom);
        ASSERT_TRUE(type.has_value());
        EXPECT_TRUE(type->assessed);
        EXPECT_EQ(type->base_roles, row.roles);
        EXPECT_EQ(hbond::roles_in_view(atom, *type, ' '), row.roles);
    }
}

TEST(PolarAtoms, LeavesOutProlineNAndNonPolarAtoms) {
    OEChem::OEGraphMol mol;
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::N, "N", "PRO", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::C, "CA", "ALA", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::O, "OD1", "SER", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::S, "SG", "CYS", {0, 0, 0})));
    EXPECT_FALSE(hbond::classify(add(mol, OEChem::OEElemNo::H, "H", "ALA", {0, 0, 0})));
}

TEST(PolarAtoms, OtherResiduesAndWatersAreUnassessedDonorAndAcceptor) {
    OEChem::OEGraphMol mol;
    for (const auto& [residue, element] :
         std::vector<std::pair<std::string, unsigned int>>{{"HOH", OEChem::OEElemNo::O},
                                                           {"HEM", OEChem::OEElemNo::N},
                                                           {"SO4", OEChem::OEElemNo::O}}) {
        SCOPED_TRACE(residue);
        const auto type = hbond::classify(add(mol, element, "X1", residue, {0, 0, 0}));
        ASSERT_TRUE(type.has_value());
        EXPECT_FALSE(type->assessed);
        EXPECT_EQ(type->base_roles, DONOR_AND_ACCEPTOR);
        EXPECT_EQ(type->placement, Placement::LINE);
    }
}

TEST(PolarAtoms, BackboneNitrogenPlacementDependsOnThePrecedingCarbon) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.0, 1.0, 0.0}, 1);
    OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0.0, 0.0, 0.0}, 2);
    OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {-1.0, -1.0, 0.0}, 2);
    bond(mol, n, ca);
    const auto terminal = hbond::classify(n);
    ASSERT_TRUE(terminal.has_value());
    EXPECT_EQ(terminal->placement, Placement::ROTATABLE);
    EXPECT_FALSE(terminal->backbone_nitrogen);
    EXPECT_EQ(terminal->first_name, "CA");
    bond(mol, c, n);
    const auto peptide = hbond::classify(n);
    ASSERT_TRUE(peptide.has_value());
    EXPECT_EQ(peptide->placement, Placement::FIXED_ONE);
    EXPECT_TRUE(peptide->backbone_nitrogen);
}

TEST(PolarAtoms, HistidineRolesFollowRingHydrogens) {
    {
        HisRing his;
        EXPECT_EQ(roles(his.nd1), DONOR_AND_ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR_AND_ACCEPTOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.nd1, "HD1");
        EXPECT_EQ(roles(his.nd1), DONOR);
        EXPECT_EQ(roles(his.ne2), ACCEPTOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.ne2, "HE2");
        EXPECT_EQ(roles(his.nd1), ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR);
    }
    {
        HisRing his;
        his.AddHydrogen(his.nd1, "HD1");
        his.AddHydrogen(his.ne2, "HE2");
        EXPECT_EQ(roles(his.nd1), DONOR);
        EXPECT_EQ(roles(his.ne2), DONOR);
    }
    {
        // A hydrogen on a ring carbon does not count.
        HisRing his;
        his.AddHydrogen(his.ce1, "HE1");
        EXPECT_EQ(roles(his.nd1), DONOR_AND_ACCEPTOR);
        EXPECT_EQ(roles(his.ne2), DONOR_AND_ACCEPTOR);
    }
}

TEST(PolarAtoms, HistidineRolesAreDecidedPerView) {
    HisRing his;
    OEChem::OEAtomBase* hd1 = his.AddHydrogen(his.nd1, "HD1");
    OEChem::OEAtomBase* he2 = his.AddHydrogen(his.ne2, "HE2");
    set_altloc(hd1, 'A');
    set_altloc(he2, 'B');
    EXPECT_EQ(roles(his.nd1, 'A'), DONOR);
    EXPECT_EQ(roles(his.ne2, 'A'), ACCEPTOR);
    EXPECT_EQ(roles(his.nd1, 'B'), ACCEPTOR);
    EXPECT_EQ(roles(his.ne2, 'B'), DONOR);
    EXPECT_EQ(roles(his.nd1, ' '), DONOR_AND_ACCEPTOR);

    const hbond::PolarType type = typed(his.nd1);
    const auto dependencies = hbond::role_dependencies(his.nd1, type);
    for (const OEChem::OEAtomBase* atom : {static_cast<const OEChem::OEAtomBase*>(hd1),
                                           static_cast<const OEChem::OEAtomBase*>(his.ne2),
                                           static_cast<const OEChem::OEAtomBase*>(he2)}) {
        EXPECT_NE(std::find(dependencies.begin(), dependencies.end(), atom), dependencies.end());
    }
}

TEST(PolarAtoms, ProtonatedCarboxylateDonates) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* od2 = add(mol, OEChem::OEElemNo::O, "OD2", "ASP", {0, 0, 0});
    EXPECT_EQ(roles(od2), ACCEPTOR);
    OEChem::OEAtomBase* hd2 = add(mol, OEChem::OEElemNo::H, "HD2", "ASP", {0.97, 0, 0});
    bond(mol, od2, hd2);
    EXPECT_EQ(roles(od2), DONOR_AND_ACCEPTOR);
    set_altloc(hd2, 'B');
    EXPECT_EQ(roles(od2, 'A'), ACCEPTOR);
    EXPECT_EQ(roles(od2, 'B'), DONOR_AND_ACCEPTOR);
    const hbond::PolarType type = typed(od2);
    EXPECT_EQ(hbond::role_dependencies(od2, type), std::vector<const OEChem::OEAtomBase*>{hd2});
}

TEST(PolarAtoms, ViewsHoldBlankAtomsAndTheirOwnCode) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* blank = add(mol, OEChem::OEElemNo::O, "O", "ALA", {0, 0, 0});
    OEChem::OEAtomBase* a = add(mol, OEChem::OEElemNo::O, "O", "GLY", {0, 0, 0});
    set_altloc(a, 'A');
    EXPECT_TRUE(hbond::available_in_view(blank, ' '));
    EXPECT_TRUE(hbond::available_in_view(blank, 'A'));
    EXPECT_FALSE(hbond::available_in_view(a, ' '));
    EXPECT_TRUE(hbond::available_in_view(a, 'A'));
    EXPECT_FALSE(hbond::available_in_view(a, 'B'));
}

TEST(PolarAtoms, FixedDonorTakesTheExternalBisector) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
    OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0});
    OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
    bond(mol, ne1, cd1);
    bond(mol, ne1, ce2);
    const hbond::PolarType type = typed(ne1);
    const auto h = hbond::calculated_hydrogens(mol, ne1, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {1.0, 0.0, 0.0});
}

TEST(PolarAtoms, BackboneHydrogenLeansFourDegreesTowardCalpha) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.0, 1.0, 0.0}, 1);
    OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0.0, 0.0, 0.0}, 2);
    OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {-1.0, -1.0, 0.0}, 2);
    bond(mol, c, n);
    bond(mol, n, ca);
    const hbond::PolarType type = typed(n);
    const auto h = hbond::calculated_hydrogens(mol, n, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(2.0)), -std::sin(radians(2.0)), 0.0});
    const Vec n_xyz{0, 0, 0};
    EXPECT_NEAR(angle_at(coords(mol, c), n_xyz, h[0]) - angle_at(coords(mol, ca), n_xyz, h[0]), 4.0,
                1e-9);
    EXPECT_NEAR(distance(h[0], n_xyz), 1.0, 1e-12);
}

TEST(PolarAtoms, PlanarAmideCarriesTwoHydrogensAt120Degrees) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
    OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
    OEChem::OEAtomBase* od1 = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, 1.1, 0});
    bond(mol, nd2, cg);
    bond(mol, cg, od1);
    const hbond::PolarType type = typed(nd2);
    const auto h = hbond::calculated_hydrogens(mol, nd2, type, ' ', {0, 5, 0});
    ASSERT_EQ(h.size(), 2U);
    expect_vec_near(h[0], {0.5, std::sqrt(3.0) / 2.0, 0.0});
    expect_vec_near(h[1], {0.5, -std::sqrt(3.0) / 2.0, 0.0});
    for (const Vec& position : h) {
        EXPECT_NEAR(angle_at(coords(mol, cg), {0, 0, 0}, position), 120.0, 1e-9);
    }
}

TEST(PolarAtoms, TyrosineTakesTheCandidateNearerTheAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* oh = add(mol, OEChem::OEElemNo::O, "OH", "TYR", {0, 0, 0});
    OEChem::OEAtomBase* cz = add(mol, OEChem::OEElemNo::C, "CZ", "TYR", {-1.36, 0, 0});
    OEChem::OEAtomBase* ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "TYR", {-2.06, 1.2, 0});
    bond(mol, oh, cz);
    bond(mol, cz, ce1);
    const hbond::PolarType type = typed(oh);
    const Vec plus{std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0};
    const Vec minus{std::cos(radians(70.0)), -std::sin(radians(70.0)), 0.0};
    auto h = hbond::calculated_hydrogens(mol, oh, type, ' ', {0, -3, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], minus);
    h = hbond::calculated_hydrogens(mol, oh, type, ' ', {0, 3, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], plus);
    // Equidistant: the first candidate.
    h = hbond::calculated_hydrogens(mol, oh, type, ' ', {3, 0, 0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], plus);
    EXPECT_NEAR(angle_at(coords(mol, cz), {0, 0, 0}, h[0]), 110.0, 1e-9);
}

TEST(PolarAtoms, RotatableDonorPointsAt110DegreesTowardTheAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", {0, 0, 0});
    OEChem::OEAtomBase* cb = add(mol, OEChem::OEElemNo::C, "CB", "SER", {-1.43, 0, 0});
    bond(mol, og, cb);
    const hbond::PolarType type = typed(og);
    auto h = hbond::calculated_hydrogens(mol, og, type, ' ', {1.0, 2.0, 0.0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0});
    EXPECT_NEAR(angle_at(coords(mol, cb), {0, 0, 0}, h[0]), 110.0, 1e-9);
    // The acceptor on the O-CB axis: a = +x, so e = +y (the first axis with
    // the smallest |a| component) and a x e = +z.
    h = hbond::calculated_hydrogens(mol, og, type, ' ', {3.0, 0.0, 0.0});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), 0.0, std::sin(radians(70.0))});
}

TEST(PolarAtoms, OtherDonorsUseTheDonorAcceptorLine) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", {1, 1, 1});
    const hbond::PolarType type = typed(water);
    const auto h = hbond::calculated_hydrogens(mol, water, type, ' ', {1, 1, 4});
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {1, 1, 2});
    // An acceptor on top of the donor gives no direction and no hydrogen.
    EXPECT_TRUE(hbond::calculated_hydrogens(mol, water, type, ' ', {1, 1, 1}).empty());
}

TEST(PolarAtoms, UnusableDefiningAtomsFallBackToTheLine) {
    const Vec acceptor{0.0, 3.0, 0.0};
    const Vec line{0.0, 1.0, 0.0};
    {
        // CE2 missing.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        const auto h = hbond::calculated_hydrogens(mol, ne1, typed(ne1), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // CE2 present but not finite.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
        bond(mol, ne1, ce2);
        set_x_nan(mol, ce2);
        const auto h = hbond::calculated_hydrogens(mol, ne1, typed(ne1), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // CE2 only in conformer B; view A cannot use it, view B can.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", {0, 0, 0});
        bond(mol, ne1, add(mol, OEChem::OEElemNo::C, "CD1", "TRP", {-1.0, 1.0, 0}));
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", {-1.0, -1.0, 0});
        bond(mol, ne1, ce2);
        set_altloc(ce2, 'B');
        const auto type = typed(ne1);
        auto h = hbond::calculated_hydrogens(mol, ne1, type, 'A', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
        h = hbond::calculated_hydrogens(mol, ne1, type, 'B', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], {1.0, 0.0, 0.0});
    }
    {
        // C, N and CA collinear: the bisector is degenerate.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* c = add(mol, OEChem::OEElemNo::C, "C", "GLY", {-1.33, 0, 0}, 1);
        OEChem::OEAtomBase* n = add(mol, OEChem::OEElemNo::N, "N", "ALA", {0, 0, 0}, 2);
        OEChem::OEAtomBase* ca = add(mol, OEChem::OEElemNo::C, "CA", "ALA", {1.46, 0, 0}, 2);
        bond(mol, c, n);
        bond(mol, n, ca);
        const auto h = hbond::calculated_hydrogens(mol, n, typed(n), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // R on the C-D axis: the plane is undefined.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
        OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
        bond(mol, nd2, cg);
        bond(mol, cg, add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.56, 0, 0}));
        const auto h = hbond::calculated_hydrogens(mol, nd2, typed(nd2), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
    {
        // A rotatable donor without its X.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", {0, 0, 0});
        const auto h = hbond::calculated_hydrogens(mol, nz, typed(nz), ' ', acceptor);
        ASSERT_EQ(h.size(), 1U);
        expect_vec_near(h[0], line);
    }
}

TEST(PolarAtoms, DefiningAtomsIncludeEveryConformerCopy) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", {0, 0, 0});
    OEChem::OEAtomBase* cg = add(mol, OEChem::OEElemNo::C, "CG", "ASN", {-1.33, 0, 0});
    OEChem::OEAtomBase* od1_a = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, 1.1, 0});
    OEChem::OEAtomBase* od1_b = add(mol, OEChem::OEElemNo::O, "OD1", "ASN", {-2.0, -1.1, 0});
    set_altloc(od1_a, 'A');
    set_altloc(od1_b, 'B');
    bond(mol, nd2, cg);
    bond(mol, cg, od1_a);
    bond(mol, cg, od1_b);
    const auto type = typed(nd2);
    const auto defining = hbond::defining_atoms(nd2, type);
    EXPECT_EQ(defining, (std::vector<const OEChem::OEAtomBase*>{cg, od1_a, od1_b}));
    // Each view builds its hydrogens from its own OD1: the same two positions,
    // swapped.
    const auto in_a = hbond::calculated_hydrogens(mol, nd2, type, 'A', {0, 5, 0});
    const auto in_b = hbond::calculated_hydrogens(mol, nd2, type, 'B', {0, 5, 0});
    ASSERT_EQ(in_a.size(), 2U);
    ASSERT_EQ(in_b.size(), 2U);
    expect_vec_near(in_a[0], in_b[1]);
    expect_vec_near(in_a[1], in_b[0]);
}

TEST(PolarAtoms, ExplicitHydrogensTakePrecedenceInTheirView) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", {0, 0, 0});
    bond(mol, og, add(mol, OEChem::OEElemNo::C, "CB", "SER", {-1.43, 0, 0}));
    OEChem::OEAtomBase* hg = add(mol, OEChem::OEElemNo::H, "HG", "SER", {0.3, -0.9, 0.3});
    bond(mol, og, hg);
    set_altloc(hg, 'A');
    const auto type = typed(og);
    const Vec acceptor{1.0, 2.0, 0.0};
    auto h = hbond::donor_hydrogens(mol, og, type, 'A', acceptor);
    ASSERT_EQ(h.size(), 1U);
    // OEGraphMol stores coordinates in single precision.
    expect_vec_near(h[0], {0.3, -0.9, 0.3}, 1e-6);
    // In view B the hydrogen is unavailable, so the rotatable rule applies.
    h = hbond::donor_hydrogens(mol, og, type, 'B', acceptor);
    ASSERT_EQ(h.size(), 1U);
    expect_vec_near(h[0], {std::cos(radians(70.0)), std::sin(radians(70.0)), 0.0});
    // A non-finite hydrogen does not count either.
    set_altloc(hg, ' ');
    set_x_nan(mol, hg);
    EXPECT_TRUE(hbond::explicit_hydrogens(mol, og, ' ').empty());
}

TEST(PolarAtoms, CalculatedHydrogensMatchDepositedOnesIn1IGT) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    std::map<std::string, std::vector<double>> angles;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const auto type = hbond::classify(atom);
        if (!type || !type->assessed || type->histidine_ring ||
            (type->placement != Placement::FIXED_ONE && type->placement != Placement::PLANAR)) {
            continue;
        }
        // The default reader keeps one conformer, so view A sees everything kept.
        const char view = 'A';
        const auto deposited = hbond::explicit_hydrogens(mol, atom, view);
        if (deposited.empty()) {
            continue;
        }
        hbond::PolarType both = *type;
        both.planar_single = false; // Tyr: compare against the nearer candidate.
        const std::size_t expected = type->placement == Placement::PLANAR ? 2U : 1U;
        if (hbond::defining_atoms(atom, both).size() < 2U) {
            continue;
        }
        const Vec d = coords(mol, atom);
        const Vec far{d[0] + 10.0, d[1], d[2]};
        const auto calculated = hbond::calculated_hydrogens(mol, atom, both, view, far);
        ASSERT_EQ(calculated.size(), expected);
        const std::string residue = trimmed(OEChem::OEAtomGetResidue(atom).GetName());
        const std::string name = trimmed(atom->GetName());
        std::string group = residue;
        group.append(" ").append(name);
        if (type->backbone_nitrogen) {
            group = "backbone N";
        } else if (residue == "ARG" && name != "NE") {
            group = "ARG NH1/NH2";
        }
        for (const OEChem::OEAtomBase* hydrogen : deposited) {
            double best = std::numeric_limits<double>::infinity();
            for (const Vec& h : calculated) {
                best = std::min(best, angle_at(h, d, coords(mol, hydrogen)));
            }
            angles[group].push_back(best);
        }
    }
    const std::vector<std::string> fixed_groups{"backbone N",  "TRP NE1", "ARG NE",
                                                "ARG NH1/NH2", "ASN ND2", "GLN NE2"};
    for (const std::string& group : fixed_groups) {
        ASSERT_EQ(angles.count(group), 1U) << group;
    }
    ASSERT_EQ(angles.count("TYR OH"), 1U);
    for (auto& [group, values] : angles) {
        std::sort(values.begin(), values.end());
        const std::size_t n = values.size();
        const double median =
            n % 2 == 1 ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
        // Linear interpolation between order statistics (NumPy's default).
        const double rank = 0.95 * static_cast<double>(n - 1);
        const auto low = static_cast<std::size_t>(std::floor(rank));
        const std::size_t high = std::min(low + 1, n - 1);
        const double p95 =
            values[low] + (rank - static_cast<double>(low)) * (values[high] - values[low]);
        std::cout << group << ": n=" << n << " median=" << median << " p95=" << p95 << "\n";
        const bool tyrosine = group == "TYR OH";
        EXPECT_LE(median, tyrosine ? 6.0 : 5.0) << group;
        EXPECT_LE(p95, tyrosine ? 20.0 : 10.0) << group;
    }
}

} // namespace OEHEALTH::test
```

Register it in `tests/cpp/CMakeLists.txt`, after `test_planar_groups.cpp`:

```cmake
    test_planar_groups.cpp
    test_polar_atoms.cpp
```

- [ ] **Step 2: Run the build to verify it fails.** `cmake --build build/debug -j8`. Expected: FAIL, `'hbond/polar_atoms.h' file not found`.

- [ ] **Step 3: Move the shared helpers into `common`.** In `src/common.h`, after the `chain_id_of` declaration, add:

```cpp
/// \brief The alternate-location code of an atom's residue record.
char alternate_location(const OEChem::OEAtomBase* atom);

/// \brief Whether an alternate-location code is blank (space or NUL).
bool is_blank_altloc(char code);

/// \brief Whether atoms with these alternate-location codes can be present together.
///
/// True when either code is blank or both are equal: conformer A and
/// conformer B are never present at once.
bool altlocs_compatible(char a, char b);

/// \brief Whether atom b is atom a, or is reached from a within three bonds.
bool within_three_bonds(const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b);
```

In `src/common.cpp`, after the `chain_id_of` definition, add:

```cpp
char alternate_location(const OEChem::OEAtomBase* atom) {
    return OEChem::OEAtomGetResidue(atom).GetAlternateLocation();
}

bool is_blank_altloc(char code) { return code == ' ' || code == '\0'; }

bool altlocs_compatible(char a, char b) {
    return is_blank_altloc(a) || is_blank_altloc(b) || a == b;
}

bool within_three_bonds(const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
    if (a->GetIdx() == b->GetIdx()) {
        return true;
    }
    for (OESystem::OEIter<OEChem::OEAtomBase> first = a->GetAtoms(); first; ++first) {
        if (first->GetIdx() == b->GetIdx()) {
            return true;
        }
        for (OESystem::OEIter<OEChem::OEAtomBase> second = first->GetAtoms(); second; ++second) {
            if (second->GetIdx() == a->GetIdx()) {
                continue;
            }
            if (second->GetIdx() == b->GetIdx()) {
                return true;
            }
            for (OESystem::OEIter<OEChem::OEAtomBase> third = second->GetAtoms(); third; ++third) {
                if (third->GetIdx() == b->GetIdx()) {
                    return true;
                }
            }
        }
    }
    return false;
}
```

In `src/assessments/clashes.cpp`, delete the whole local `within_three_bonds` function (lines 39-59, from `bool within_three_bonds(` through its closing `}` and the blank line after it). `clashes.cpp` already includes `common.h`, so its call at line 129 now reaches the shared one.

In `src/assessments/atom_integrity.cpp`, delete the local function and the blank line after it:

```cpp
char alternate_location(const OEChem::OEAtomBase* atom) {
    return OEChem::OEAtomGetResidue(atom).GetAlternateLocation();
}
```

Leave its `is_blank` and `conflict` helpers as they are.

- [ ] **Step 4: Write the typing and hydrogen placement.** Create `src/hbond/polar_atoms.h`:

```cpp
#ifndef OEHEALTH_SRC_HBOND_POLAR_ATOMS_H
#define OEHEALTH_SRC_HBOND_POLAR_ATOMS_H

#include <oechem.h>

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace OEHEALTH::hbond {

/// \brief Hydrogen-bond roles as bit flags.
enum Role : unsigned { NO_ROLE = 0U, DONOR = 1U, ACCEPTOR = 2U, DONOR_AND_ACCEPTOR = 3U };

/// \brief How a donor's hydrogens are calculated when the file gives none.
///
/// FIXED_ONE, PLANAR and ROTATABLE are the spec's rules 2, 3 and 4; LINE is
/// rule 5, the point on the donor-acceptor line.
enum class Placement { FIXED_ONE, PLANAR, ROTATABLE, LINE };

/// \brief The typing of one atom that can donate or accept a hydrogen bond.
struct PolarType {
    unsigned base_roles = NO_ROLE;      ///< Roles before the hydrogen-dependent rules.
    bool assessed = false;              ///< A polar atom of a standard residue, typed by name.
    bool histidine_ring = false;        ///< HIS ND1 or NE2: roles come from ring hydrogens.
    bool donates_with_hydrogen = false; ///< An assessed oxygen that donates when it has an H.
    Placement placement = Placement::LINE;
    bool backbone_nitrogen =
        false;              ///< FIXED_ONE: tilt the hydrogen 2 degrees toward first_name's partner.
    std::string first_name; ///< FIXED_ONE: X1; PLANAR: C; ROTATABLE: X.
    std::string second_name;     ///< FIXED_ONE: X2; PLANAR: R, bonded to C.
    double planar_angle = 120.0; ///< PLANAR: the C-D-H angle in degrees.
    bool planar_single = false;  ///< PLANAR: one hydrogen, the candidate nearer the acceptor.
};

/// \brief Type an atom by the spec's roles table, or return nothing.
///
/// Standard residues are typed by residue and atom name (a proline N is not
/// typed); an N or O atom of any other residue, waters included, is donor
/// and acceptor with LINE placement. A backbone N
/// bonded to an atom named C is FIXED_ONE; one without is the N terminus,
/// ROTATABLE about CA.
std::optional<PolarType> classify(const OEChem::OEAtomBase* atom);

/// \brief Whether an atom is available in a conformer view.
///
/// The blank view (' ') holds only blank-code atoms; view c holds blank-code
/// atoms and atoms of code c.
bool available_in_view(const OEChem::OEAtomBase* atom, char view);

/// \brief The atom's roles in one conformer view.
///
/// A HIS ring N is a donor when it has a hydrogen in the view and an acceptor
/// when only the other ring N has one; when neither has one, it is donor and
/// acceptor. An assessed oxygen with a hydrogen in the view also donates.
unsigned roles_in_view(const OEChem::OEAtomBase* atom, const PolarType& type, char view);

/// \brief The atoms whose presence decides the atom's roles: its hydrogens and,
///        for a HIS ring N, the other ring N and that N's hydrogens.
std::vector<const OEChem::OEAtomBase*> role_dependencies(const OEChem::OEAtomBase* atom,
                                                         const PolarType& type);

/// \brief Every bonded atom any placement rule names for the donor, all
///        conformer copies included (rule 3's R is bonded to C, not D).
std::vector<const OEChem::OEAtomBase*> defining_atoms(const OEChem::OEAtomBase* donor,
                                                      const PolarType& type);

/// \brief Hydrogens bonded to the donor that are available in the view and
///        have finite coordinates.
std::vector<const OEChem::OEAtomBase*> explicit_hydrogens(const OEChem::OEMolBase& mol,
                                                          const OEChem::OEAtomBase* donor,
                                                          char view);

/// \brief Calculated hydrogen positions for a donor in a view (rules 2-5).
///
/// The donor's own placement rule applies when its defining atoms are bonded,
/// available in the view and finite, and its construction is not degenerate
/// (a vector shorter than 1e-6 A before normalizing); otherwise the hydrogen
/// is on the donor-acceptor line. Every position is 1.0 A from the donor. An
/// acceptor on the donor yields no position.
std::vector<std::array<double, 3>> calculated_hydrogens(const OEChem::OEMolBase& mol,
                                                        const OEChem::OEAtomBase* donor,
                                                        const PolarType& type, char view,
                                                        const std::array<double, 3>& acceptor);

/// \brief The donor's hydrogens in a view: explicit ones (rule 1) when it has
///        any, otherwise calculated_hydrogens().
std::vector<std::array<double, 3>> donor_hydrogens(const OEChem::OEMolBase& mol,
                                                   const OEChem::OEAtomBase* donor,
                                                   const PolarType& type, char view,
                                                   const std::array<double, 3>& acceptor);

} // namespace OEHEALTH::hbond

#endif // OEHEALTH_SRC_HBOND_POLAR_ATOMS_H
```

Create `src/hbond/polar_atoms.cpp`:

```cpp
#include "hbond/polar_atoms.h"

#include "common.h"
#include "geometry/measure.h"

#include <array>
#include <cmath>
#include <cstring>

namespace OEHEALTH::hbond {

namespace {

constexpr double HYDROGEN_DISTANCE = 1.0;
constexpr double DEGENERATE_LENGTH = 1e-6;
constexpr double PI = 3.14159265358979323846;

using Vec = std::array<double, 3>;

struct NameRule {
    const char* residue; // "*" matches every standard residue.
    const char* atom;
    unsigned roles;
    Placement placement;
    const char* first;
    const char* second;
    double planar_angle;
    bool planar_single;
    bool donates_with_hydrogen;
    bool histidine_ring;
};

// The spec's roles table, with each donor's placement rule and defining atoms.
constexpr std::array<NameRule, 21> NAME_RULES{{
    {"*", "N", DONOR, Placement::FIXED_ONE, "C", "CA", 0.0, false, false, false},
    {"*", "O", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"*", "OXT", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"SER", "OG", DONOR_AND_ACCEPTOR, Placement::ROTATABLE, "CB", "", 0.0, false, false, false},
    {"THR", "OG1", DONOR_AND_ACCEPTOR, Placement::ROTATABLE, "CB", "", 0.0, false, false, false},
    {"TYR", "OH", DONOR_AND_ACCEPTOR, Placement::PLANAR, "CZ", "CE1", 110.0, true, false, false},
    {"ASN", "OD1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"ASN", "ND2", DONOR, Placement::PLANAR, "CG", "OD1", 120.0, false, false, false},
    {"GLN", "OE1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLN", "NE2", DONOR, Placement::PLANAR, "CD", "OE1", 120.0, false, false, false},
    {"ASP", "OD1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"ASP", "OD2", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLU", "OE1", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"GLU", "OE2", ACCEPTOR, Placement::LINE, "", "", 0.0, false, true, false},
    {"LYS", "NZ", DONOR, Placement::ROTATABLE, "CE", "", 0.0, false, false, false},
    {"ARG", "NE", DONOR, Placement::FIXED_ONE, "CD", "CZ", 0.0, false, false, false},
    {"ARG", "NH1", DONOR, Placement::PLANAR, "CZ", "NE", 120.0, false, false, false},
    {"ARG", "NH2", DONOR, Placement::PLANAR, "CZ", "NE", 120.0, false, false, false},
    {"TRP", "NE1", DONOR, Placement::FIXED_ONE, "CD1", "CE2", 0.0, false, false, false},
    {"HIS", "ND1", DONOR_AND_ACCEPTOR, Placement::FIXED_ONE, "CG", "CE1", 0.0, false, false, true},
    {"HIS", "NE2", DONOR_AND_ACCEPTOR, Placement::FIXED_ONE, "CD2", "CE1", 0.0, false, false, true},
}};

Vec subtract(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec add(const Vec& a, const Vec& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
Vec scale(const Vec& a, double s) { return {a[0] * s, a[1] * s, a[2] * s}; }
double dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec cross(const Vec& a, const Vec& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double length(const Vec& a) { return std::sqrt(dot(a, a)); }

// unit(v), or nothing when v is too short to have a direction.
std::optional<Vec> unit(const Vec& v) {
    const double norm = length(v);
    if (!std::isfinite(norm) || norm < DEGENERATE_LENGTH) {
        return std::nullopt;
    }
    return scale(v, 1.0 / norm);
}

double radians(double degrees) { return degrees * PI / 180.0; }

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

bool is_hydrogen(const OEChem::OEAtomBase* atom) {
    return atom->GetAtomicNum() == OEChem::OEElemNo::H;
}

std::vector<const OEChem::OEAtomBase*> bonded_named(const OEChem::OEAtomBase* atom,
                                                    const std::string& name) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
        if (trimmed_atom_name(nbr) == name) {
            found.push_back(nbr);
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> bonded_hydrogens(const OEChem::OEAtomBase* atom) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
        if (is_hydrogen(nbr)) {
            found.push_back(nbr);
        }
    }
    return found;
}

// The first atom of a list that is available in the view with finite coordinates.
std::optional<Vec> position_in_view(const OEChem::OEMolBase& mol,
                                    const std::vector<const OEChem::OEAtomBase*>& atoms,
                                    char view) {
    for (const OEChem::OEAtomBase* atom : atoms) {
        if (!available_in_view(atom, view)) {
            continue;
        }
        const Vec xyz = geometry::coordinates(mol, atom);
        if (is_finite(xyz)) {
            return xyz;
        }
    }
    return std::nullopt;
}

bool has_hydrogen_in_view(const OEChem::OEAtomBase* atom, char view) {
    for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(atom)) {
        if (available_in_view(hydrogen, view)) {
            return true;
        }
    }
    return false;
}

// The other ring nitrogen of a HIS, reached through CE1, all conformer copies.
std::vector<const OEChem::OEAtomBase*> other_ring_nitrogens(const OEChem::OEAtomBase* atom) {
    const std::string other = trimmed_atom_name(atom) == "ND1" ? "NE2" : "ND1";
    std::vector<const OEChem::OEAtomBase*> found;
    for (const OEChem::OEAtomBase* ce1 : bonded_named(atom, "CE1")) {
        for (const OEChem::OEAtomBase* nitrogen : bonded_named(ce1, other)) {
            found.push_back(nitrogen);
        }
    }
    return found;
}

std::optional<Vec> fixed_one(const Vec& d, const Vec& x1, const Vec& x2, bool backbone) {
    const auto u1 = unit(subtract(d, x1));
    const auto u2 = unit(subtract(d, x2));
    if (!u1 || !u2) {
        return std::nullopt;
    }
    const auto b = unit(add(*u1, *u2));
    if (!b) {
        return std::nullopt;
    }
    if (!backbone) {
        return add(d, scale(*b, HYDROGEN_DISTANCE));
    }
    // From the C side toward the CA side, in the plane: rotating the bisector
    // 2 degrees this way makes C-N-H exceed CA-N-H by 4 degrees.
    const auto q = unit(subtract(*u1, *u2));
    if (!q) {
        return std::nullopt;
    }
    const Vec direction = add(scale(*b, std::cos(radians(2.0))), scale(*q, std::sin(radians(2.0))));
    return add(d, scale(direction, HYDROGEN_DISTANCE));
}

std::vector<Vec> planar(const Vec& d, const Vec& c, const Vec& r, double angle, bool single,
                        const Vec& acceptor) {
    const auto a = unit(subtract(d, c));
    if (!a) {
        return {};
    }
    const Vec rc = subtract(r, c);
    const auto p = unit(subtract(rc, scale(*a, dot(rc, *a))));
    if (!p) {
        return {};
    }
    const double tilt = radians(180.0 - angle);
    const Vec along = scale(*a, std::cos(tilt));
    const Vec across = scale(*p, std::sin(tilt));
    const Vec first = add(d, scale(add(along, across), HYDROGEN_DISTANCE));
    const Vec second = add(d, scale(subtract(along, across), HYDROGEN_DISTANCE));
    if (!single) {
        return {first, second};
    }
    const double to_first = length(subtract(first, acceptor));
    const double to_second = length(subtract(second, acceptor));
    return {to_second < to_first ? second : first};
}

std::optional<Vec> rotatable(const Vec& d, const Vec& x, const Vec& acceptor) {
    const auto a = unit(subtract(d, x));
    if (!a) {
        return std::nullopt;
    }
    const Vec ad = subtract(acceptor, d);
    auto w = unit(subtract(ad, scale(*a, dot(ad, *a))));
    if (!w) {
        // The acceptor is on the D-X axis: every point of the cone is equally
        // close, so take a fixed perpendicular built from the coordinate axis
        // least aligned with a.
        std::size_t axis = 0;
        for (std::size_t i = 1; i < 3; ++i) {
            if (std::fabs((*a)[i]) < std::fabs((*a)[axis])) {
                axis = i;
            }
        }
        Vec e{0.0, 0.0, 0.0};
        e[axis] = 1.0;
        w = unit(cross(*a, e));
        if (!w) {
            return std::nullopt;
        }
    }
    const double tilt = radians(70.0);
    const Vec direction = add(scale(*a, std::cos(tilt)), scale(*w, std::sin(tilt)));
    return add(d, scale(direction, HYDROGEN_DISTANCE));
}

} // namespace

std::optional<PolarType> classify(const OEChem::OEAtomBase* atom) {
    const unsigned int element = atom->GetAtomicNum();
    if (element != OEChem::OEElemNo::N && element != OEChem::OEElemNo::O) {
        return std::nullopt;
    }
    const std::string residue = trim(OEChem::OEAtomGetResidue(atom).GetName());
    const std::string name = trimmed_atom_name(atom);
    if (!is_standard_amino_acid(residue)) {
        PolarType type;
        type.base_roles = DONOR_AND_ACCEPTOR;
        return type;
    }
    for (const NameRule& rule : NAME_RULES) {
        if (name != rule.atom || (std::strcmp(rule.residue, "*") != 0 && residue != rule.residue)) {
            continue;
        }
        if (name == "N" && residue == "PRO") {
            return std::nullopt;
        }
        PolarType type;
        type.base_roles = rule.roles;
        type.assessed = true;
        type.histidine_ring = rule.histidine_ring;
        type.donates_with_hydrogen = rule.donates_with_hydrogen;
        type.placement = rule.placement;
        type.first_name = rule.first;
        type.second_name = rule.second;
        type.planar_angle = rule.planar_angle;
        type.planar_single = rule.planar_single;
        if (name == "N") {
            type.backbone_nitrogen = true;
            if (bonded_named(atom, "C").empty()) {
                // The N terminus: NH3+, rotatable about N-CA.
                type.backbone_nitrogen = false;
                type.placement = Placement::ROTATABLE;
                type.first_name = "CA";
                type.second_name = "";
            }
        }
        return type;
    }
    return std::nullopt;
}

bool available_in_view(const OEChem::OEAtomBase* atom, char view) {
    const char code = alternate_location(atom);
    return is_blank_altloc(code) || (!is_blank_altloc(view) && code == view);
}

unsigned roles_in_view(const OEChem::OEAtomBase* atom, const PolarType& type, char view) {
    unsigned roles = type.base_roles;
    if (type.histidine_ring) {
        const bool own = has_hydrogen_in_view(atom, view);
        bool other = false;
        for (const OEChem::OEAtomBase* nitrogen : other_ring_nitrogens(atom)) {
            if (available_in_view(nitrogen, view) && has_hydrogen_in_view(nitrogen, view)) {
                other = true;
            }
        }
        if (own) {
            roles = DONOR;
        } else if (other) {
            roles = ACCEPTOR;
        } else {
            roles = DONOR_AND_ACCEPTOR;
        }
    }
    if (type.donates_with_hydrogen && has_hydrogen_in_view(atom, view)) {
        roles |= DONOR;
    }
    return roles;
}

std::vector<const OEChem::OEAtomBase*> role_dependencies(const OEChem::OEAtomBase* atom,
                                                         const PolarType& type) {
    std::vector<const OEChem::OEAtomBase*> found;
    if (!type.histidine_ring && !type.donates_with_hydrogen) {
        return found;
    }
    found = bonded_hydrogens(atom);
    if (type.histidine_ring) {
        for (const OEChem::OEAtomBase* nitrogen : other_ring_nitrogens(atom)) {
            found.push_back(nitrogen);
            for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(nitrogen)) {
                found.push_back(hydrogen);
            }
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> defining_atoms(const OEChem::OEAtomBase* donor,
                                                      const PolarType& type) {
    std::vector<const OEChem::OEAtomBase*> found;
    if (type.placement == Placement::LINE) {
        return found;
    }
    found = bonded_named(donor, type.first_name);
    if (type.placement == Placement::FIXED_ONE) {
        for (const OEChem::OEAtomBase* atom : bonded_named(donor, type.second_name)) {
            found.push_back(atom);
        }
    } else if (type.placement == Placement::PLANAR) {
        const std::vector<const OEChem::OEAtomBase*> carbons = found;
        for (const OEChem::OEAtomBase* carbon : carbons) {
            for (const OEChem::OEAtomBase* atom : bonded_named(carbon, type.second_name)) {
                found.push_back(atom);
            }
        }
    }
    return found;
}

std::vector<const OEChem::OEAtomBase*> explicit_hydrogens(const OEChem::OEMolBase& mol,
                                                          const OEChem::OEAtomBase* donor,
                                                          char view) {
    std::vector<const OEChem::OEAtomBase*> found;
    for (const OEChem::OEAtomBase* hydrogen : bonded_hydrogens(donor)) {
        if (available_in_view(hydrogen, view) && is_finite(geometry::coordinates(mol, hydrogen))) {
            found.push_back(hydrogen);
        }
    }
    return found;
}

std::vector<Vec> calculated_hydrogens(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                                      const PolarType& type, char view, const Vec& acceptor) {
    const Vec d = geometry::coordinates(mol, donor);
    if (type.placement == Placement::FIXED_ONE) {
        const auto x1 = position_in_view(mol, bonded_named(donor, type.first_name), view);
        const auto x2 = position_in_view(mol, bonded_named(donor, type.second_name), view);
        if (x1 && x2) {
            if (const auto h = fixed_one(d, *x1, *x2, type.backbone_nitrogen)) {
                return {*h};
            }
        }
    } else if (type.placement == Placement::PLANAR) {
        // C and the R bonded to that same C, both in the view.
        for (const OEChem::OEAtomBase* carbon : bonded_named(donor, type.first_name)) {
            if (!available_in_view(carbon, view)) {
                continue;
            }
            const Vec c = geometry::coordinates(mol, carbon);
            const auto r = position_in_view(mol, bonded_named(carbon, type.second_name), view);
            if (!is_finite(c) || !r) {
                continue;
            }
            std::vector<Vec> positions =
                planar(d, c, *r, type.planar_angle, type.planar_single, acceptor);
            if (!positions.empty()) {
                return positions;
            }
            break;
        }
    } else if (type.placement == Placement::ROTATABLE) {
        const auto x = position_in_view(mol, bonded_named(donor, type.first_name), view);
        if (x) {
            if (const auto h = rotatable(d, *x, acceptor)) {
                return {*h};
            }
        }
    }
    const auto toward = unit(subtract(acceptor, d));
    if (!toward) {
        return {};
    }
    return {add(d, scale(*toward, HYDROGEN_DISTANCE))};
}

std::vector<Vec> donor_hydrogens(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                                 const PolarType& type, char view, const Vec& acceptor) {
    const std::vector<const OEChem::OEAtomBase*> hydrogens = explicit_hydrogens(mol, donor, view);
    if (hydrogens.empty()) {
        return calculated_hydrogens(mol, donor, type, view, acceptor);
    }
    std::vector<Vec> positions;
    positions.reserve(hydrogens.size());
    for (const OEChem::OEAtomBase* hydrogen : hydrogens) {
        positions.push_back(geometry::coordinates(mol, hydrogen));
    }
    return positions;
}

} // namespace OEHEALTH::hbond
```

Add the source to `CMakeLists.txt`:

```cmake
    src/geometry/targets.cpp
    src/hbond/polar_atoms.cpp
```

- [ ] **Step 5: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='CommonHelpers.*:PolarAtoms.*'`. Expected: 19 tests pass, and `PolarAtoms.CalculatedHydrogensMatchDepositedOnesIn1IGT` prints the seven groups with the medians and 95th percentiles listed above. Then the full C++ binary: every test passes, `Clash*` and `AtomIntegrity*` included (285 when this task is applied alone on master).

- [ ] **Step 6: Format and lint.** clang-format on `src/common.h`, `src/common.cpp`, `src/assessments/clashes.cpp`, `src/assessments/atom_integrity.cpp`, `src/hbond/polar_atoms.h`, `src/hbond/polar_atoms.cpp`, `tests/cpp/test_polar_atoms.cpp`; clang-tidy on the `.cpp` files among them: no output.

- [ ] **Step 7: Commit.**

```bash
git add src/common.h src/common.cpp src/assessments/clashes.cpp src/assessments/atom_integrity.cpp src/hbond/polar_atoms.h src/hbond/polar_atoms.cpp tests/cpp/test_polar_atoms.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: type polar atoms and place hydrogens as HBPLUS does"
```

---

### Task 4: The hydrogen-bond pair test

**Risk tier:** standard — the criteria and conformer-view logic that decide every finding.

**Depends on:** Task 3

**Files:**
- Create: `src/hbond/criteria.h`, `src/hbond/criteria.cpp`
- Create: `tests/cpp/test_hbond_criteria.cpp`
- Modify: `CMakeLists.txt` (after `src/geometry/targets.cpp`, before `src/hbond/polar_atoms.cpp`), `tests/cpp/CMakeLists.txt` (after `test_expected_atoms.cpp`)

**Interfaces:**
- Consumes: everything Task 3 produces in `src/hbond/polar_atoms.h` and `src/common.h`.
- Produces, in `src/hbond/criteria.h` (namespace `OEHEALTH::hbond`): `struct HBondLimits { double max_hydrogen_acceptor = 2.5; double min_angle = 90.0; }`; `struct HBondCriteria { double max_donor_acceptor = 3.9; HBondLimits standard; HBondLimits relaxed{3.0, 60.0}; }`; `enum class BondStrength { NONE, WEAK, STANDARD }`; `std::vector<char> conformer_views(const std::vector<const OEChem::OEAtomBase*>& anchors, const std::vector<const OEChem::OEAtomBase*>& dependencies)`; `BondStrength hbond_strength(const OEChem::OEMolBase&, const OEChem::OEAtomBase* donor, const PolarType& donor_type, const OEChem::OEAtomBase* acceptor, const PolarType& acceptor_type, const HBondCriteria&)`; `bool metal_satisfies(const OEChem::OEMolBase&, const OEChem::OEAtomBase* acceptor, const PolarType& acceptor_type, const OEChem::OEAtomBase* metal, double max_distance)`. Task 5 uses all of them.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_hbond_criteria.cpp`:

```cpp
#include <gtest/gtest.h>

#include "hbond/criteria.h"
#include "hbond/polar_atoms.h"
#include "test_helpers.h"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

constexpr double PI = 3.14159265358979323846;

using hbond::BondStrength;
using Vec = std::array<double, 3>;

double radians(double degrees) { return degrees * PI / 180.0; }

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

/// The atom's type; throws when classify() gives none, so tests never read an empty optional.
hbond::PolarType typed(const OEChem::OEAtomBase* atom) {
    const auto type = hbond::classify(atom);
    if (!type) {
        throw std::runtime_error("atom has no hydrogen-bond type");
    }
    return *type;
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

Vec unit(const Vec& v) {
    const double norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return {v[0] / norm, v[1] / norm, v[2] / norm};
}

Vec minus(const Vec& a, const Vec& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Vec along(const Vec& from, const Vec& direction, double length) {
    return {from[0] + length * direction[0], from[1] + length * direction[1],
            from[2] + length * direction[2]};
}

double angle_between(const Vec& u, const Vec& v) {
    const Vec a = unit(u);
    const Vec b = unit(v);
    return std::acos(std::clamp(a[0] * b[0] + a[1] * b[1] + a[2] * b[2], -1.0, 1.0)) * 180.0 / PI;
}

/// Rotate an xy-plane direction by degrees, turning away from `away_from`.
Vec rotate_away(const Vec& direction, double degrees, const Vec& away_from) {
    const double t = radians(degrees);
    const Vec plus{direction[0] * std::cos(t) - direction[1] * std::sin(t),
                   direction[0] * std::sin(t) + direction[1] * std::cos(t), 0.0};
    const Vec minus_turn{direction[0] * std::cos(t) + direction[1] * std::sin(t),
                         -direction[0] * std::sin(t) + direction[1] * std::cos(t), 0.0};
    return angle_between(plus, away_from) >= angle_between(minus_turn, away_from) ? plus
                                                                                  : minus_turn;
}

/// A water donor with an explicit hydrogen, and a backbone carbonyl O acceptor
/// with its carbon as the one AA. All in the xy plane.
struct Pair {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* donor;
    OEChem::OEAtomBase* hydrogen;
    OEChem::OEAtomBase* acceptor;
    OEChem::OEAtomBase* carbon = nullptr;

    Pair(const Vec& d, const Vec& h, const Vec& a) {
        donor = add(mol, OEChem::OEElemNo::O, "O", "HOH", 1, d);
        hydrogen = add(mol, OEChem::OEElemNo::H, "H1", "HOH", 1, h);
        mol.NewBond(donor, hydrogen, 1);
        acceptor = add(mol, OEChem::OEElemNo::O, "O", "GLY", 2, a);
    }

    OEChem::OEAtomBase* AddNeighbor(const Vec& xyz) {
        OEChem::OEAtomBase* atom = add(mol, OEChem::OEElemNo::C, "C", "GLY", 2, xyz);
        mol.NewBond(acceptor, atom, 1);
        carbon = carbon == nullptr ? atom : carbon;
        return atom;
    }

    // The carbon straight behind A, so both AA angles are large.
    void AddNeighborBehind() {
        const Vec a = coords(mol, acceptor);
        AddNeighbor(along(a, unit(minus(a, coords(mol, donor))), 1.23));
    }

    BondStrength Strength(const hbond::HBondCriteria& criteria = {}) const {
        return hbond::hbond_strength(mol, donor, typed(donor), acceptor, typed(acceptor), criteria);
    }
};

} // namespace

TEST(HBondCriteria, ConformerViews) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* blank = add(mol, OEChem::OEElemNo::O, "O", "ALA", 1, {0, 0, 0});
    OEChem::OEAtomBase* a = add(mol, OEChem::OEElemNo::O, "O", "ALA", 2, {0, 0, 0});
    OEChem::OEAtomBase* b = add(mol, OEChem::OEElemNo::O, "O", "ALA", 3, {0, 0, 0});
    OEChem::OEAtomBase* b2 = add(mol, OEChem::OEElemNo::O, "O", "ALA", 4, {0, 0, 0});
    set_altloc(a, 'A');
    set_altloc(b, 'B');
    set_altloc(b2, 'B');
    EXPECT_EQ(hbond::conformer_views({blank}, {}), std::vector<char>{' '});
    EXPECT_EQ(hbond::conformer_views({blank}, {blank}), std::vector<char>{' '});
    EXPECT_EQ(hbond::conformer_views({blank}, {b, a, b2}), (std::vector<char>{'A', 'B'}));
    EXPECT_EQ(hbond::conformer_views({a, blank}, {b}), std::vector<char>{'A'});
    EXPECT_EQ(hbond::conformer_views({b, b2}, {a}), std::vector<char>{'B'});
    EXPECT_TRUE(hbond::conformer_views({a, b}, {}).empty());
}

TEST(HBondCriteria, DonorAcceptorDistanceLimit) {
    for (const auto& [distance, expected] : std::vector<std::pair<double, BondStrength>>{
             {3.899, BondStrength::STANDARD}, {3.901, BondStrength::NONE}}) {
        SCOPED_TRACE(distance);
        // H...A 2.4 either way: only D...A changes.
        Pair pair({0, 0, 0}, {distance - 2.4, 0, 0}, {distance, 0, 0});
        pair.AddNeighborBehind();
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, HydrogenAcceptorLimitsOfBothSets) {
    // D at the origin, A at 3.4 A, H 1.0 A from D and turned off the axis so
    // that H...A takes the wanted value; D-H...A stays above 90 degrees.
    const Vec d{0, 0, 0};
    const Vec a{3.4, 0, 0};
    for (const auto& [ha, expected] :
         std::vector<std::pair<double, BondStrength>>{{2.499, BondStrength::STANDARD},
                                                      {2.501, BondStrength::WEAK},
                                                      {2.999, BondStrength::WEAK},
                                                      {3.001, BondStrength::NONE}}) {
        SCOPED_TRACE(ha);
        const double cosine = (1.0 + 3.4 * 3.4 - ha * ha) / (2.0 * 3.4);
        const Vec h{cosine, std::sqrt(1.0 - cosine * cosine), 0.0};
        Pair pair(d, h, a);
        pair.AddNeighborBehind();
        ASSERT_GT(angle_between(minus(d, h), minus(a, h)), 90.0);
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, DonorHydrogenAcceptorAngleLimitsOfBothSets) {
    // H at the origin, D 1 A along -x, A 2 A away at the wanted D-H...A angle.
    const Vec h{0, 0, 0};
    const Vec d{-1, 0, 0};
    for (const auto& [angle, expected] :
         std::vector<std::pair<double, BondStrength>>{{90.1, BondStrength::STANDARD},
                                                      {89.9, BondStrength::WEAK},
                                                      {60.1, BondStrength::WEAK},
                                                      {59.9, BondStrength::NONE}}) {
        SCOPED_TRACE(angle);
        const double phi = radians(180.0 - angle);
        const Vec a{2.0 * std::cos(phi), 2.0 * std::sin(phi), 0.0};
        Pair pair(d, h, a);
        // AA straight away from H, so the AA angles stay large.
        pair.AddNeighbor(along(a, unit(minus(a, h)), 1.23));
        EXPECT_EQ(pair.Strength(), expected);
    }
}

TEST(HBondCriteria, AcceptorAngleLimitsOfBothSets) {
    // H is off the D-A line, so D-A-AA and H-A-AA differ by about 18 degrees;
    // turning AA away from the other arm makes the named angle the smaller one.
    const Vec d{0, 0, 0};
    const Vec h{0.6, 0.8, 0};
    const Vec a{2.5, 0.8, 0};
    for (const bool d_a_aa : {true, false}) {
        for (const auto& [angle, expected] :
             std::vector<std::pair<double, BondStrength>>{{90.1, BondStrength::STANDARD},
                                                          {89.9, BondStrength::WEAK},
                                                          {60.1, BondStrength::WEAK},
                                                          {59.9, BondStrength::NONE}}) {
            SCOPED_TRACE(std::string(d_a_aa ? "D-A-AA " : "H-A-AA ") + std::to_string(angle));
            const Vec arm = unit(minus(d_a_aa ? d : h, a));
            const Vec other = unit(minus(d_a_aa ? h : d, a));
            const Vec direction = rotate_away(arm, angle, other);
            Pair pair(d, h, a);
            pair.AddNeighbor(along(a, direction, 1.23));
            ASSERT_GT(angle_between(direction, other), angle);
            EXPECT_EQ(pair.Strength(), expected);
        }
    }
}

TEST(HBondCriteria, AcceptorWithoutHeavyNeighborsSkipsTheAcceptorAngles) {
    Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
    EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
    // An AA folded back toward the donor fails both sets.
    pair.AddNeighbor({2.0, 0.3, 0});
    EXPECT_EQ(pair.Strength(), BondStrength::NONE);
}

TEST(HBondCriteria, RolesMustMatch) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 1, {0, 0, 0});
    OEChem::OEAtomBase* nd2 = add(mol, OEChem::OEElemNo::N, "ND2", "ASN", 2, {2.9, 0, 0});
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 3, {0, 2.9, 0});
    // Two donors.
    EXPECT_EQ(hbond::hbond_strength(mol, nz, typed(nz), nd2, typed(nd2), {}), BondStrength::NONE);
    // A donor-only atom cannot accept.
    EXPECT_EQ(hbond::hbond_strength(mol, water, typed(water), nz, typed(nz), {}),
              BondStrength::NONE);
    // The water accepts from NZ, whose hydrogen is on the line without its CE.
    EXPECT_EQ(hbond::hbond_strength(mol, nz, typed(nz), water, typed(water), {}),
              BondStrength::STANDARD);
}

TEST(HBondCriteria, HistidineAcceptsOnlyInViewsWhereItIsAnAcceptor) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* nd1 = add(mol, OEChem::OEElemNo::N, "ND1", "HIS", 1, {-2.2, 0, 0});
    OEChem::OEAtomBase* ce1 = add(mol, OEChem::OEElemNo::C, "CE1", "HIS", 1, {-1.1, -0.8, 0});
    OEChem::OEAtomBase* ne2 = add(mol, OEChem::OEElemNo::N, "NE2", "HIS", 1, {0, 0, 0});
    mol.NewBond(nd1, ce1, 1);
    mol.NewBond(ce1, ne2, 1);
    OEChem::OEAtomBase* he2 = add(mol, OEChem::OEElemNo::H, "HE2", "HIS", 1, {0.5, -0.86, 0});
    mol.NewBond(ne2, he2, 1);
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {0, 2.9, 0});
    const auto strength = [&]() {
        return hbond::hbond_strength(mol, water, typed(water), ne2, typed(ne2), {});
    };
    // HE2 on NE2 in every view: NE2 donates only.
    EXPECT_EQ(strength(), BondStrength::NONE);
    // HE2 in conformer B and HD1 in conformer A: NE2 accepts in view A.
    set_altloc(he2, 'B');
    OEChem::OEAtomBase* hd1 = add(mol, OEChem::OEElemNo::H, "HD1", "HIS", 1, {-2.7, 0.86, 0});
    mol.NewBond(nd1, hd1, 1);
    set_altloc(hd1, 'A');
    EXPECT_EQ(strength(), BondStrength::STANDARD);
}

TEST(HBondCriteria, ExplicitHydrogensTakePrecedenceUnlessFromAnotherConformer) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* og = add(mol, OEChem::OEElemNo::O, "OG", "SER", 1, {0, 0, 0});
    OEChem::OEAtomBase* cb = add(mol, OEChem::OEElemNo::C, "CB", "SER", 1, {-1.43, 0, 0});
    mol.NewBond(og, cb, 1);
    OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {0.9, 2.7, 0});
    const auto strength = [&]() {
        return hbond::hbond_strength(mol, og, typed(og), water, typed(water), {});
    };
    // The calculated hydrogen turns toward the water.
    EXPECT_EQ(strength(), BondStrength::STANDARD);
    // An explicit hydrogen pointing away replaces it.
    OEChem::OEAtomBase* hg = add(mol, OEChem::OEElemNo::H, "HG", "SER", 1, {0.33, -0.94, 0});
    mol.NewBond(og, hg, 1);
    EXPECT_EQ(strength(), BondStrength::NONE);
    // The same hydrogen in conformer B, with the pair in conformer A: ignored.
    set_altloc(hg, 'B');
    set_altloc(og, 'A');
    set_altloc(cb, 'A');
    EXPECT_EQ(strength(), BondStrength::STANDARD);
}

TEST(HBondCriteria, DefiningAtomsAndAcceptorNeighborsFromAnotherConformerAreIgnored) {
    {
        // TRP NE1 whose bisector points away from the water; CE2 in conformer B.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", 1, {0, 0, 0});
        OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", 1, {-1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2 = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {-1.0, -1.0, 0});
        mol.NewBond(ne1, cd1, 1);
        mol.NewBond(ne1, ce2, 1);
        OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {-2.9, 0, 0});
        const auto strength = [&]() {
            return hbond::hbond_strength(mol, ne1, typed(ne1), water, typed(water), {});
        };
        EXPECT_EQ(strength(), BondStrength::NONE);
        set_altloc(ce2, 'B');
        set_altloc(ne1, 'A');
        // In view A the rule lacks CE2, so the hydrogen goes on the N...O line.
        EXPECT_EQ(strength(), BondStrength::STANDARD);
    }
    {
        // An AA folded toward the donor, in conformer B; the pair is in A.
        Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
        OEChem::OEAtomBase* bad = pair.AddNeighbor({2.0, 0.3, 0});
        EXPECT_EQ(pair.Strength(), BondStrength::NONE);
        set_altloc(bad, 'B');
        set_altloc(pair.acceptor, 'A');
        EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
    }
}

TEST(HBondCriteria, BlankPairIsTestedOncePerConformerOfItsDependencies) {
    {
        // Acceptor neighbor in conformers A (folded back) and B (behind).
        Pair pair({0, 0, 0}, {1, 0, 0}, {2.8, 0, 0});
        OEChem::OEAtomBase* bad = pair.AddNeighbor({2.0, 0.3, 0});
        OEChem::OEAtomBase* good = pair.AddNeighbor({4.0, 0.2, 0});
        set_altloc(bad, 'A');
        set_altloc(good, 'B');
        EXPECT_EQ(pair.Strength(), BondStrength::STANDARD);
        // Both conformers folded back: never tested with neither neighbor.
        set_coords(pair.mol, good, {2.0, -0.3, 0});
        EXPECT_EQ(pair.Strength(), BondStrength::NONE);
    }
    {
        // Donor defining atoms in conformers: CE2 in A points the bisector away,
        // CE2 in B points it at the water.
        OEChem::OEGraphMol mol;
        OEChem::OEAtomBase* ne1 = add(mol, OEChem::OEElemNo::N, "NE1", "TRP", 1, {0, 0, 0});
        OEChem::OEAtomBase* cd1 = add(mol, OEChem::OEElemNo::C, "CD1", "TRP", 1, {-1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2_a = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {1.0, 1.0, 0});
        OEChem::OEAtomBase* ce2_b = add(mol, OEChem::OEElemNo::C, "CE2", "TRP", 1, {-1.0, -1.0, 0});
        mol.NewBond(ne1, cd1, 1);
        mol.NewBond(ne1, ce2_a, 1);
        mol.NewBond(ne1, ce2_b, 1);
        set_altloc(ce2_a, 'A');
        set_altloc(ce2_b, 'B');
        OEChem::OEAtomBase* water = add(mol, OEChem::OEElemNo::O, "O", "HOH", 2, {2.9, 0, 0});
        const auto strength = [&]() {
            return hbond::hbond_strength(mol, ne1, typed(ne1), water, typed(water), {});
        };
        EXPECT_EQ(strength(), BondStrength::STANDARD);
        set_coords(mol, ce2_b, {1.0, 1.0, 0});
        EXPECT_EQ(strength(), BondStrength::NONE);
    }
}

TEST(HBondCriteria, MetalsSatisfyAcceptorsWithinTheirDistance) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* o = add(mol, OEChem::OEElemNo::O, "OD1", "ASP", 1, {0, 0, 0});
    OEChem::OEAtomBase* zn = add(mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {2.1, 0, 0});
    OEChem::OEAtomBase* nz = add(mol, OEChem::OEElemNo::N, "NZ", "LYS", 3, {0, 2.1, 0});
    const auto type = typed(o);
    EXPECT_TRUE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
    EXPECT_FALSE(hbond::metal_satisfies(mol, o, type, zn, 2.0));
    // A bond between them changes nothing.
    mol.NewBond(o, zn, 1);
    EXPECT_TRUE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
    // A donor-only atom is not satisfied by a metal.
    EXPECT_FALSE(hbond::metal_satisfies(mol, nz, typed(nz), zn, 2.8));
    // A metal in another conformer does not count.
    set_altloc(o, 'A');
    set_altloc(zn, 'B');
    EXPECT_FALSE(hbond::metal_satisfies(mol, o, type, zn, 2.8));
}

} // namespace OEHEALTH::test
```

Register it in `tests/cpp/CMakeLists.txt`, after `test_expected_atoms.cpp`:

```cmake
    test_expected_atoms.cpp
    test_hbond_criteria.cpp
```

- [ ] **Step 2: Run the build to verify it fails.** `cmake --build build/debug -j8`. Expected: FAIL, `'hbond/criteria.h' file not found`.

- [ ] **Step 3: Write the pair test.** Create `src/hbond/criteria.h`:

```cpp
#ifndef OEHEALTH_SRC_HBOND_CRITERIA_H
#define OEHEALTH_SRC_HBOND_CRITERIA_H

#include "hbond/polar_atoms.h"

#include <oechem.h>

#include <vector>

namespace OEHEALTH::hbond {

/// \brief One set of hydrogen-bond limits: H...A at most, every angle at least (degrees).
struct HBondLimits {
    double max_hydrogen_acceptor = 2.5;
    double min_angle = 90.0;
};

/// \brief The standard and relaxed limits, sharing one D...A limit.
struct HBondCriteria {
    double max_donor_acceptor = 3.9;
    HBondLimits standard;
    HBondLimits relaxed{3.0, 60.0};
};

/// \brief The strongest criteria set a pair passes.
enum class BondStrength { NONE, WEAK, STANDARD };

/// \brief The conformer views for a test whose anchors are given.
///
/// When an anchor has a non-blank code, that code is the only view (no view
/// when two anchors have different non-blank codes). Otherwise there is one
/// view per distinct non-blank code among the dependencies, in increasing
/// order, or the blank view (' ') when they have none.
std::vector<char> conformer_views(const std::vector<const OEChem::OEAtomBase*>& anchors,
                                  const std::vector<const OEChem::OEAtomBase*>& dependencies);

/// \brief The strongest criteria set the donor-acceptor pair passes in any view.
///
/// In a view, the donor must have the DONOR role and the acceptor the
/// ACCEPTOR role (roles_in_view), D...A must be at most max_donor_acceptor,
/// and some hydrogen position H from donor_hydrogens must give H...A at most
/// the set's limit and D-H...A, D-A-AA and H-A-AA each at least its angle,
/// for every heavy atom AA bonded to the acceptor that is available in the
/// view with finite coordinates. An angle that is undefined (an arm shorter
/// than 1e-6 A) fails. Limits are inclusive (meets_threshold).
BondStrength hbond_strength(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                            const PolarType& donor_type, const OEChem::OEAtomBase* acceptor,
                            const PolarType& acceptor_type, const HBondCriteria& criteria);

/// \brief Whether a metal within max_distance satisfies the acceptor.
///
/// The atom must have the ACCEPTOR role in a view that holds the metal. Bonds
/// between them do not matter.
bool metal_satisfies(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* acceptor,
                     const PolarType& acceptor_type, const OEChem::OEAtomBase* metal,
                     double max_distance);

} // namespace OEHEALTH::hbond

#endif // OEHEALTH_SRC_HBOND_CRITERIA_H
```

Create `src/hbond/criteria.cpp`:

```cpp
#include "hbond/criteria.h"

#include "common.h"
#include "geometry/measure.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <set>

namespace OEHEALTH::hbond {

namespace {

using Vec = std::array<double, 3>;

constexpr double PI = 3.14159265358979323846;

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

// The angle a-b-c in degrees, or nothing when it is undefined.
std::optional<double> angle_at(const Vec& a, const Vec& b, const Vec& c) {
    if (!geometry::angle_defined(a, b, c)) {
        return std::nullopt;
    }
    const Vec u{a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    const Vec v{c[0] - b[0], c[1] - b[1], c[2] - b[2]};
    const Vec w{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
    const double sine = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    const double cosine = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    return std::atan2(sine, cosine) * 180.0 / PI;
}

bool at_least(const std::optional<double>& angle, double limit) {
    return angle && meets_threshold(*angle, limit);
}

std::vector<Vec> acceptor_neighbors(const OEChem::OEMolBase& mol,
                                    const OEChem::OEAtomBase* acceptor, char view) {
    std::vector<Vec> found;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = acceptor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() == OEChem::OEElemNo::H || !available_in_view(nbr, view)) {
            continue;
        }
        const Vec xyz = geometry::coordinates(mol, nbr);
        if (is_finite(xyz)) {
            found.push_back(xyz);
        }
    }
    return found;
}

bool passes(const Vec& d, const Vec& h, const Vec& a, const std::vector<Vec>& neighbors,
            const HBondLimits& limits) {
    if (!meets_threshold(limits.max_hydrogen_acceptor, geometry::point_distance(h, a)) ||
        !at_least(angle_at(d, h, a), limits.min_angle)) {
        return false;
    }
    for (const Vec& aa : neighbors) {
        if (!at_least(angle_at(d, a, aa), limits.min_angle) ||
            !at_least(angle_at(h, a, aa), limits.min_angle)) {
            return false;
        }
    }
    return true;
}

void append(std::vector<const OEChem::OEAtomBase*>& to,
            const std::vector<const OEChem::OEAtomBase*>& from) {
    to.insert(to.end(), from.begin(), from.end());
}

} // namespace

std::vector<char> conformer_views(const std::vector<const OEChem::OEAtomBase*>& anchors,
                                  const std::vector<const OEChem::OEAtomBase*>& dependencies) {
    char fixed = ' ';
    for (const OEChem::OEAtomBase* anchor : anchors) {
        const char code = alternate_location(anchor);
        if (is_blank_altloc(code)) {
            continue;
        }
        if (!is_blank_altloc(fixed) && code != fixed) {
            return {};
        }
        fixed = code;
    }
    if (!is_blank_altloc(fixed)) {
        return {fixed};
    }
    std::set<char> codes;
    for (const OEChem::OEAtomBase* atom : dependencies) {
        const char code = alternate_location(atom);
        if (!is_blank_altloc(code)) {
            codes.insert(code);
        }
    }
    if (codes.empty()) {
        return {' '};
    }
    return {codes.begin(), codes.end()};
}

BondStrength hbond_strength(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                            const PolarType& donor_type, const OEChem::OEAtomBase* acceptor,
                            const PolarType& acceptor_type, const HBondCriteria& criteria) {
    const Vec d = geometry::coordinates(mol, donor);
    const Vec a = geometry::coordinates(mol, acceptor);
    if (!is_finite(d) || !is_finite(a) ||
        !meets_threshold(criteria.max_donor_acceptor, geometry::point_distance(d, a))) {
        return BondStrength::NONE;
    }

    std::vector<const OEChem::OEAtomBase*> dependencies;
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = donor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() == OEChem::OEElemNo::H) {
            dependencies.push_back(nbr);
        }
    }
    append(dependencies, defining_atoms(donor, donor_type));
    for (OESystem::OEIter<OEChem::OEAtomBase> nbr = acceptor->GetAtoms(); nbr; ++nbr) {
        if (nbr->GetAtomicNum() != OEChem::OEElemNo::H) {
            dependencies.push_back(nbr);
        }
    }
    append(dependencies, role_dependencies(donor, donor_type));
    append(dependencies, role_dependencies(acceptor, acceptor_type));

    BondStrength best = BondStrength::NONE;
    for (const char view : conformer_views({donor, acceptor}, dependencies)) {
        if ((roles_in_view(donor, donor_type, view) & DONOR) == 0U ||
            (roles_in_view(acceptor, acceptor_type, view) & ACCEPTOR) == 0U) {
            continue;
        }
        const std::vector<Vec> neighbors = acceptor_neighbors(mol, acceptor, view);
        for (const Vec& h : donor_hydrogens(mol, donor, donor_type, view, a)) {
            if (passes(d, h, a, neighbors, criteria.standard)) {
                return BondStrength::STANDARD;
            }
            if (passes(d, h, a, neighbors, criteria.relaxed)) {
                best = BondStrength::WEAK;
            }
        }
    }
    return best;
}

bool metal_satisfies(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* acceptor,
                     const PolarType& acceptor_type, const OEChem::OEAtomBase* metal,
                     double max_distance) {
    const Vec a = geometry::coordinates(mol, acceptor);
    const Vec m = geometry::coordinates(mol, metal);
    if (!is_finite(a) || !is_finite(m) ||
        !meets_threshold(max_distance, geometry::point_distance(a, m))) {
        return false;
    }
    for (const char view :
         conformer_views({acceptor, metal}, role_dependencies(acceptor, acceptor_type))) {
        if ((roles_in_view(acceptor, acceptor_type, view) & ACCEPTOR) != 0U) {
            return true;
        }
    }
    return false;
}

} // namespace OEHEALTH::hbond
```

Add the source to `CMakeLists.txt`:

```cmake
    src/geometry/targets.cpp
    src/hbond/criteria.cpp
    src/hbond/polar_atoms.cpp
```

- [ ] **Step 4: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='HBondCriteria.*'`. Expected: 12 tests pass. Then the full C++ binary: every test passes.

- [ ] **Step 5: Format and lint.** clang-format and clang-tidy on the three new files: no output.

- [ ] **Step 6: Commit.**

```bash
git add src/hbond/criteria.h src/hbond/criteria.cpp tests/cpp/test_hbond_criteria.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the HBPLUS pair test with relaxed criteria and conformer views"
```

---

### Task 5: The `buried_unsatisfied_hbonds` assessment

**Risk tier:** standard — the public options struct, validation, findings and metrics, and the pinned results on three structures.

**Depends on:** Task 2, Task 4

**Files:**
- Create: `include/oehealth/assessments/buried_unsatisfied_hbonds.h`
- Create: `src/assessments/buried_unsatisfied_hbonds.cpp`
- Create: `tests/cpp/test_buried_unsatisfied_hbonds.cpp`
- Modify: `CMakeLists.txt` (after `src/assessments/bond_lengths.cpp`), `tests/cpp/CMakeLists.txt` (after `test_atom_integrity.cpp`)

**Interfaces:**
- Consumes: `geometry::NeighborGrid`, `geometry::SasaSphere`, `geometry::solvent_accessible_areas` (Task 1); `data::sasa_radius` (Task 2); `alternate_location`, `altlocs_compatible`, `within_three_bonds` (Task 3); `hbond::classify`, `hbond::roles_in_view`, `hbond::role_dependencies`, `hbond::PolarType` and the `Role` flags (Task 3); `hbond::conformer_views`, `hbond::hbond_strength`, `hbond::metal_satisfies`, `hbond::HBondCriteria`, `hbond::BondStrength` (Task 4).
- Produces, in `include/oehealth/assessments/buried_unsatisfied_hbonds.h`: `struct OEHEALTH::BuriedUnsatisfiedHBondOptions` with the spec's ten fields and defaults, and `class OEHEALTH::BuriedUnsatisfiedHBondAssessment : public Assessment` with `explicit BuriedUnsatisfiedHBondAssessment(const BuriedUnsatisfiedHBondOptions& = {})`, `const BuriedUnsatisfiedHBondOptions& GetOptions() const`, `GetName()` returning `"buried_unsatisfied_hbonds"`, `GetDescription()`, `Assess(const StructureContext&)`. Task 6 wires it into the suite and the bindings.

- [ ] **Step 1: Write the failing test.** Create `tests/cpp/test_buried_unsatisfied_hbonds.cpp`:

```cpp
#include <gtest/gtest.h>

#include "common.h"
#include "oehealth/assessments/buried_unsatisfied_hbonds.h"
#include "test_helpers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace OEHEALTH::test {

namespace {

using Vec = std::array<double, 3>;

void set_altloc(OEChem::OEAtomBase* atom, char code) {
    OEChem::OEResidue residue = OEChem::OEAtomGetResidue(atom);
    residue.SetAlternateLocation(code);
    OEChem::OEAtomSetResidue(atom, residue);
}

OEChem::OEAtomBase* add(OEChem::OEMolBase& mol, unsigned int element, const std::string& name,
                        const std::string& residue, int number, const Vec& xyz) {
    return add_atom(mol, element, name, residue, number, xyz[0], xyz[1], xyz[2]);
}

AssessmentResult assess(const OEChem::OEMolBase& mol,
                        const BuriedUnsatisfiedHBondOptions& options = {}) {
    const StructureContext ctx(mol);
    return BuriedUnsatisfiedHBondAssessment(options).Assess(ctx);
}

/// Options that bury every atom, so constructed fragments test only the bonds.
BuriedUnsatisfiedHBondOptions everything_buried() {
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 1.0e6;
    return options;
}

/// A backbone carbonyl, GLY 1 C=O along +x with O at the origin.
struct Carbonyl {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* carbon;
    OEChem::OEAtomBase* oxygen;

    Carbonyl() {
        carbon = add(mol, OEChem::OEElemNo::C, "C", "GLY", 1, {-1.23, 0, 0});
        oxygen = add(mol, OEChem::OEElemNo::O, "O", "GLY", 1, {0, 0, 0});
        mol.NewBond(carbon, oxygen, 2);
    }

    // A water straight out from the O; its hydrogen goes on the O...O line.
    OEChem::OEAtomBase* AddWater(double distance, int number = 2) {
        return add(mol, OEChem::OEElemNo::O, "O", "HOH", number, {distance, 0, 0});
    }
};

std::vector<std::string> finding_labels(const AssessmentResult& result) {
    std::vector<std::string> labels;
    labels.reserve(result.findings.size());
    for (const Finding& finding : result.findings) {
        labels.push_back(residue_label(finding.atoms.at(0)) + " " + finding.atoms.at(0).atom_name);
    }
    return labels;
}

void expect_counts_match_findings(const AssessmentResult& result) {
    const auto highly = std::count_if(
        result.findings.begin(), result.findings.end(),
        [](const Finding& finding) { return finding.code == "buried_highly_unsatisfied"; });
    EXPECT_EQ(metric(result, "n_unsatisfied"), static_cast<double>(result.findings.size()));
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), static_cast<double>(highly));
}

void read_without_waters(OEChem::OEMolBase& mol, const std::string& file_name) {
    read_test_molecule(mol, file_name);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (trimmed(OEChem::OEAtomGetResidue(atom).GetName()) == "HOH") {
            mol.DeleteAtom(atom);
        }
    }
}

} // namespace

TEST(BuriedUnsatisfiedHBondAssessment, DefaultsAndName) {
    const BuriedUnsatisfiedHBondAssessment assessment;
    const BuriedUnsatisfiedHBondOptions& options = assessment.GetOptions();
    EXPECT_EQ(assessment.GetName(), "buried_unsatisfied_hbonds");
    EXPECT_EQ(assessment.GetDescription(),
              "Buried polar atoms of standard residues that make no hydrogen bond.");
    EXPECT_DOUBLE_EQ(options.max_buried_sasa, 1.0);
    EXPECT_DOUBLE_EQ(options.probe_radius, 1.4);
    EXPECT_DOUBLE_EQ(options.max_donor_acceptor_distance, 3.9);
    EXPECT_DOUBLE_EQ(options.max_hydrogen_acceptor_distance, 2.5);
    EXPECT_DOUBLE_EQ(options.min_hbond_angle, 90.0);
    EXPECT_DOUBLE_EQ(options.relaxed_max_hydrogen_acceptor_distance, 3.0);
    EXPECT_DOUBLE_EQ(options.relaxed_min_hbond_angle, 60.0);
    EXPECT_DOUBLE_EQ(options.max_metal_distance, 2.8);
    EXPECT_EQ(options.highly_unsatisfied_severity, Severity::WARNING);
    EXPECT_EQ(options.unsatisfied_severity, Severity::INFO);
}

TEST(BuriedUnsatisfiedHBondAssessment, RejectsInvalidOptions) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto rejects = [](const BuriedUnsatisfiedHBondOptions& options) {
        EXPECT_THROW(BuriedUnsatisfiedHBondAssessment{options}, std::invalid_argument);
    };
    for (double BuriedUnsatisfiedHBondOptions::* field :
         {&BuriedUnsatisfiedHBondOptions::probe_radius,
          &BuriedUnsatisfiedHBondOptions::max_donor_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::max_hydrogen_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::relaxed_max_hydrogen_acceptor_distance,
          &BuriedUnsatisfiedHBondOptions::max_metal_distance}) {
        for (const double value : {nan, inf, 0.0, -1.0}) {
            BuriedUnsatisfiedHBondOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    for (const double value : {nan, inf, -0.5}) {
        BuriedUnsatisfiedHBondOptions options;
        options.max_buried_sasa = value;
        rejects(options);
    }
    for (double BuriedUnsatisfiedHBondOptions::* field :
         {&BuriedUnsatisfiedHBondOptions::min_hbond_angle,
          &BuriedUnsatisfiedHBondOptions::relaxed_min_hbond_angle}) {
        for (const double value : {nan, inf, 0.0, -10.0, 180.5}) {
            BuriedUnsatisfiedHBondOptions options;
            options.*field = value;
            rejects(options);
        }
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.relaxed_max_hydrogen_acceptor_distance = 2.4;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.relaxed_min_hbond_angle = 95.0;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.highly_unsatisfied_severity = Severity::INFO;
        options.unsatisfied_severity = Severity::WARNING;
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.highly_unsatisfied_severity = static_cast<Severity>(7);
        rejects(options);
    }
    {
        BuriedUnsatisfiedHBondOptions options;
        options.unsatisfied_severity = static_cast<Severity>(-1);
        rejects(options);
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, AcceptsBoundaryOptions) {
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 0.0;
    options.min_hbond_angle = 180.0;
    options.relaxed_min_hbond_angle = 180.0;
    options.relaxed_max_hydrogen_acceptor_distance = options.max_hydrogen_acceptor_distance;
    options.highly_unsatisfied_severity = Severity::ERROR;
    options.unsatisfied_severity = Severity::ERROR;
    EXPECT_NO_THROW(BuriedUnsatisfiedHBondAssessment{options});
}

TEST(BuriedUnsatisfiedHBondAssessment, NotApplicableWithoutStandardResidues) {
    OEChem::OEGraphMol mol;
    add(mol, OEChem::OEElemNo::O, "O", "HOH", 1, {0, 0, 0});
    add(mol, OEChem::OEElemNo::N, "N1", "LIG", 2, {3, 0, 0});
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(result.status, Status::NOT_APPLICABLE);
    EXPECT_EQ(result.message, "no standard amino-acid residues");
    EXPECT_TRUE(result.findings.empty());
}

TEST(BuriedUnsatisfiedHBondAssessment, HighlyUnsatisfiedAtomWarns) {
    Carbonyl carbonyl;
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::WARN);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
    EXPECT_EQ(finding.severity, Severity::WARNING);
    ASSERT_EQ(finding.atoms.size(), 1U);
    EXPECT_EQ(finding.atoms[0].atom_idx, carbonyl.oxygen->GetIdx());
    EXPECT_GT(finding.observed, 0.0);
    EXPECT_TRUE(std::isnan(finding.expected));
    EXPECT_TRUE(std::isnan(finding.deviation));
    // Nothing within 3.9 A could take the other role.
    EXPECT_TRUE(finding.details.empty());
    EXPECT_EQ(finding.message, "A GLY 1 O (acceptor) is buried (" +
                                   format_fixed(finding.observed, 1) +
                                   " A^2) and makes no hydrogen bond, even under relaxed criteria");
    EXPECT_EQ(metric(result, "n_polar_atoms"), 1.0);
    EXPECT_EQ(metric(result, "n_buried"), 1.0);
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, WeaklyBondedAtomIsInfoAndPasses) {
    Carbonyl carbonyl;
    // On the line, H...A = 2.7: above 2.5, within the relaxed 3.0.
    carbonyl.AddWater(3.7);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::PASS);
    ASSERT_EQ(result.findings.size(), 1U);
    const Finding& finding = result.findings[0];
    EXPECT_EQ(finding.code, "buried_unsatisfied");
    EXPECT_EQ(finding.severity, Severity::INFO);
    ASSERT_EQ(finding.details.size(), 1U);
    EXPECT_EQ(finding.details[0].name, "nearest_partner_distance");
    EXPECT_NEAR(finding.details[0].value, 3.7, 1e-6);
    EXPECT_EQ(finding.message, "A GLY 1 O (acceptor) is buried (" +
                                   format_fixed(finding.observed, 1) +
                                   " A^2) and makes only a weak hydrogen bond");
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, StandardBondSatisfies) {
    Carbonyl carbonyl;
    carbonyl.AddWater(2.9);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(result.status, Status::PASS);
    EXPECT_TRUE(result.findings.empty());
    EXPECT_EQ(metric(result, "n_buried"), 1.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 0.0);
}

TEST(BuriedUnsatisfiedHBondAssessment, ConfiguredSeveritiesApply) {
    Carbonyl carbonyl;
    carbonyl.AddWater(3.7);
    BuriedUnsatisfiedHBondOptions options = everything_buried();
    options.unsatisfied_severity = Severity::ERROR;
    options.highly_unsatisfied_severity = Severity::ERROR;
    const AssessmentResult result = assess(carbonyl.mol, options);
    EXPECT_EQ(result.status, Status::FAIL);
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].severity, Severity::ERROR);
}

TEST(BuriedUnsatisfiedHBondAssessment, MetalSatisfiesAcceptorWithOrWithoutBond) {
    for (const bool bonded : {false, true}) {
        SCOPED_TRACE(bonded ? "bonded" : "not bonded");
        Carbonyl carbonyl;
        OEChem::OEAtomBase* zinc =
            add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {2.1, 0, 0});
        if (bonded) {
            carbonyl.mol.NewBond(carbonyl.oxygen, zinc, 1);
        }
        EXPECT_TRUE(assess(carbonyl.mol, everything_buried()).findings.empty());
    }
    // Beyond max_metal_distance the metal only sets the nearest distance.
    Carbonyl carbonyl;
    add(carbonyl.mol, OEChem::OEElemNo::Zn, "ZN", "ZN", 2, {3.5, 0, 0});
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "buried_highly_unsatisfied");
    ASSERT_EQ(result.findings[0].details.size(), 1U);
    EXPECT_NEAR(result.findings[0].details[0].value, 3.5, 1e-6);
}

TEST(BuriedUnsatisfiedHBondAssessment, PartnersFromAnotherConformerDoNotCount) {
    Carbonyl carbonyl;
    OEChem::OEAtomBase* water = carbonyl.AddWater(2.9);
    set_altloc(carbonyl.oxygen, 'A');
    set_altloc(water, 'B');
    AssessmentResult result = assess(carbonyl.mol, everything_buried());
    ASSERT_EQ(result.findings.size(), 1U);
    EXPECT_EQ(result.findings[0].code, "buried_highly_unsatisfied");
    EXPECT_TRUE(result.findings[0].details.empty());
    set_altloc(water, 'A');
    result = assess(carbonyl.mol, everything_buried());
    EXPECT_TRUE(result.findings.empty());
}

TEST(BuriedUnsatisfiedHBondAssessment, PartnersWithinThreeBondsDoNotCount) {
    // GLY 1 C=O and the next residue's N, bonded to that C: the N...O geometry
    // passes (N has no CA, so its hydrogen goes on the N...O line), but they
    // are two bonds apart.
    Carbonyl carbonyl;
    OEChem::OEAtomBase* n = add(carbonyl.mol, OEChem::OEElemNo::N, "N", "ALA", 2, {-1.8, 1.2, 0});
    carbonyl.mol.NewBond(carbonyl.carbon, n, 1);
    const AssessmentResult result = assess(carbonyl.mol, everything_buried());
    EXPECT_EQ(metric(result, "n_polar_atoms"), 2.0);
    ASSERT_EQ(result.findings.size(), 2U);
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
        EXPECT_TRUE(finding.details.empty());
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, CrambinPinned) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(result.status, Status::WARN);
    EXPECT_EQ(metric(result, "n_polar_atoms"), 114.0);
    EXPECT_EQ(metric(result, "n_buried"), 49.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 5.0);
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), 5.0);
    expect_counts_match_findings(result);
    // Checked by hand: each partner in range is within three bonds or fails the
    // relaxed limits (ASN 46 N's hydrogen is 3.1 A from TYR 44 O). Crambin's
    // file has no waters.
    EXPECT_EQ(finding_labels(result),
              (std::vector<std::string>{"A SER 6 N", "A VAL 8 N", "A THR 39 N", "A TYR 44 O",
                                        "A ALA 45 N"}));
    std::vector<std::string> nearest;
    for (const Finding& finding : result.findings) {
        EXPECT_LE(finding.observed, 1.0);
        EXPECT_EQ(finding.severity, Severity::WARNING);
        nearest.push_back(finding.details.empty() ? "none"
                                                  : format_fixed(finding.details.at(0).value, 2));
    }
    // THR 39 N has no candidate: every polar atom in range is within three bonds.
    EXPECT_EQ(nearest, (std::vector<std::string>{"3.47", "3.53", "none", "3.50", "3.32"}));
}

TEST(BuriedUnsatisfiedHBondAssessment, ZeroMaxBuriedSasaBuriesOnlyFullyCoveredAtoms) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    BuriedUnsatisfiedHBondOptions options;
    options.max_buried_sasa = 0.0;
    const AssessmentResult result = assess(mol, options);
    EXPECT_LT(metric(result, "n_buried"), 49.0);
    EXPECT_GT(metric(result, "n_buried"), 0.0);
    for (const Finding& finding : result.findings) {
        EXPECT_EQ(finding.observed, 0.0);
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, MyoglobinPinnedWithAndWithoutWaters) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1A6M.pdb");
    const AssessmentResult with_waters = assess(mol);
    EXPECT_EQ(with_waters.status, Status::PASS);
    EXPECT_EQ(metric(with_waters, "n_polar_atoms"), 422.0);
    EXPECT_EQ(metric(with_waters, "n_buried"), 229.0);
    EXPECT_EQ(metric(with_waters, "n_unsatisfied"), 8.0);
    EXPECT_EQ(metric(with_waters, "n_highly_unsatisfied"), 0.0);
    expect_counts_match_findings(with_waters);
    for (const Finding& finding : with_waters.findings) {
        EXPECT_EQ(finding.code, "buried_unsatisfied");
        EXPECT_EQ(finding.severity, Severity::INFO);
    }

    OEChem::OEGraphMol dry;
    read_without_waters(dry, "1A6M.pdb");
    const AssessmentResult without_waters = assess(dry);
    EXPECT_EQ(without_waters.status, Status::WARN);
    // Waters never shield, so burial does not change.
    EXPECT_EQ(metric(without_waters, "n_polar_atoms"), 422.0);
    EXPECT_EQ(metric(without_waters, "n_buried"), 229.0);
    EXPECT_EQ(metric(without_waters, "n_unsatisfied"), 14.0);
    EXPECT_EQ(metric(without_waters, "n_highly_unsatisfied"), 2.0);
    expect_counts_match_findings(without_waters);
    // Waters can only remove findings.
    const auto wet = finding_labels(with_waters);
    const auto dry_labels = finding_labels(without_waters);
    const std::set<std::string> dry_set(dry_labels.begin(), dry_labels.end());
    for (const std::string& label : wet) {
        EXPECT_EQ(dry_set.count(label), 1U) << label;
    }
}

TEST(BuriedUnsatisfiedHBondAssessment, MyoglobinWithAlternateLocations) {
    OEChem::OEGraphMol mol;
    OEChem::oemolistream stream;
    ASSERT_TRUE(stream.open(std::string(OEHEALTH_TEST_DATA_DIR) + "/1A6M.pdb"));
    stream.SetFlavor(OEChem::OEFormat::PDB, OEChem::OEIFlavor::Generic::Default |
                                                OEChem::OEIFlavor::PDB::Default |
                                                OEChem::OEIFlavor::PDB::ALTLOC);
    ASSERT_TRUE(OEChem::OEReadMolecule(stream, mol));
    const AssessmentResult result = assess(mol);
    EXPECT_EQ(metric(result, "n_polar_atoms"), 458.0);
    EXPECT_EQ(metric(result, "n_buried"), 229.0);
    EXPECT_EQ(metric(result, "n_unsatisfied"), 7.0);
    EXPECT_EQ(metric(result, "n_highly_unsatisfied"), 0.0);
    expect_counts_match_findings(result);
}

TEST(BuriedUnsatisfiedHBondAssessment, AntibodyPinnedWithAndWithoutHydrogens) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IGT.pdb");
    const AssessmentResult with_hydrogens = assess(mol);
    EXPECT_EQ(with_hydrogens.status, Status::WARN);
    EXPECT_EQ(metric(with_hydrogens, "n_polar_atoms"), 3630.0);
    EXPECT_EQ(metric(with_hydrogens, "n_buried"), 1800.0);
    EXPECT_EQ(metric(with_hydrogens, "n_unsatisfied"), 491.0);
    EXPECT_EQ(metric(with_hydrogens, "n_highly_unsatisfied"), 240.0);
    expect_counts_match_findings(with_hydrogens);

    OEChem::OESuppressHydrogens(mol);
    const AssessmentResult without_hydrogens = assess(mol);
    // Hydrogens never shield, so burial does not change.
    EXPECT_EQ(metric(without_hydrogens, "n_polar_atoms"), 3630.0);
    EXPECT_EQ(metric(without_hydrogens, "n_buried"), 1800.0);
    EXPECT_EQ(metric(without_hydrogens, "n_unsatisfied"), 475.0);
    EXPECT_EQ(metric(without_hydrogens, "n_highly_unsatisfied"), 226.0);
    expect_counts_match_findings(without_hydrogens);
}

} // namespace OEHEALTH::test
```

Register it in `tests/cpp/CMakeLists.txt`, after `test_atom_integrity.cpp`:

```cmake
    test_atom_integrity.cpp
    test_buried_unsatisfied_hbonds.cpp
```

- [ ] **Step 2: Run the build to verify it fails.** `cmake --build build/debug -j8`. Expected: FAIL, `'oehealth/assessments/buried_unsatisfied_hbonds.h' file not found`.

- [ ] **Step 3: Write the assessment.** Create `include/oehealth/assessments/buried_unsatisfied_hbonds.h`:

```cpp
#ifndef OEHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H
#define OEHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H

#include "oehealth/assessment.h"
#include "oehealth/result.h"

namespace OEHEALTH {

/// \brief Settings for BuriedUnsatisfiedHBondAssessment. Distances in
///        angstroms, areas in square angstroms, angles in degrees.
struct BuriedUnsatisfiedHBondOptions {
    double max_buried_sasa = 1.0; ///< An atom at or below this area is buried.
    double probe_radius = 1.4;
    double max_donor_acceptor_distance = 3.9;    ///< HBPLUS D...A limit, both criteria sets.
    double max_hydrogen_acceptor_distance = 2.5; ///< HBPLUS H...A limit.
    double min_hbond_angle = 90.0;               ///< HBPLUS D-H...A, D-A-AA, H-A-AA limit.
    /// H...A limit of the relaxed criteria (McDonald & Thornton, 1994, Table 4).
    double relaxed_max_hydrogen_acceptor_distance = 3.0;
    double relaxed_min_hbond_angle = 60.0; ///< Angle limit of the relaxed criteria.
    double max_metal_distance = 2.8;       ///< A metal this close satisfies an acceptor.
    /// Severity when no hydrogen bond passes even the relaxed criteria.
    Severity highly_unsatisfied_severity = Severity::WARNING;
    /// Severity when a hydrogen bond passes only the relaxed criteria.
    Severity unsatisfied_severity = Severity::INFO;
};

/// \brief Reports buried polar atoms of standard residues that make no hydrogen bond.
///
/// Burial is per-atom Shrake-Rupley SASA (960 points, ProtOr radii for
/// standard residues and Bondi radii otherwise, waters and hydrogens left
/// out); an atom is buried at max_buried_sasa or less. A buried atom is
/// satisfied by one hydrogen bond under the HBPLUS criteria in any role it
/// has, with hydrogens from the file or calculated as HBPLUS places them, or,
/// as an acceptor, by a metal within max_metal_distance. An unsatisfied atom
/// gives one finding: "buried_highly_unsatisfied" when no bond passes even the
/// relaxed criteria, otherwise "buried_unsatisfied". Alternate locations are
/// never mixed: each test runs in one conformer view.
class BuriedUnsatisfiedHBondAssessment : public Assessment {
public:
    /// \throws std::invalid_argument if a distance or radius is NaN, infinite,
    ///         zero, or negative; if max_buried_sasa is NaN, infinite, or
    ///         negative; if an angle limit is NaN, infinite, or outside
    ///         (0, 180]; if the relaxed criteria are stricter than the standard
    ///         ones; if a severity is not INFO, WARNING, or ERROR; or if
    ///         highly_unsatisfied_severity is less severe than unsatisfied_severity.
    explicit BuriedUnsatisfiedHBondAssessment(
        const BuriedUnsatisfiedHBondOptions& options = BuriedUnsatisfiedHBondOptions());

    const BuriedUnsatisfiedHBondOptions& GetOptions() const;
    std::string GetName() const override;
    std::string GetDescription() const override;
    AssessmentResult Assess(const StructureContext& ctx) const override;

private:
    BuriedUnsatisfiedHBondOptions options_;
};

} // namespace OEHEALTH

#endif // OEHEALTH_ASSESSMENTS_BURIED_UNSATISFIED_HBONDS_H
```

Create `src/assessments/buried_unsatisfied_hbonds.cpp`:

```cpp
#include "oehealth/assessments/buried_unsatisfied_hbonds.h"

#include "common.h"
#include "data/protor_radii.h"
#include "geometry/measure.h"
#include "geometry/neighbor_grid.h"
#include "geometry/sasa.h"
#include "hbond/criteria.h"
#include "hbond/polar_atoms.h"

#include <oebio.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

using Vec = std::array<double, 3>;

bool is_finite(const Vec& xyz) {
    return std::isfinite(xyz[0]) && std::isfinite(xyz[1]) && std::isfinite(xyz[2]);
}

void require_positive(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::invalid_argument("buried_unsatisfied_hbonds " + name +
                                    " must be finite and positive");
    }
}

void require_angle(const std::string& name, double value) {
    if (!std::isfinite(value) || value <= 0.0 || value > 180.0) {
        throw std::invalid_argument("buried_unsatisfied_hbonds " + name +
                                    " must be finite and in (0, 180]");
    }
}

int severity_rank(Severity severity) {
    switch (severity) {
        case Severity::INFO:
            return 0;
        case Severity::WARNING:
            return 1;
        case Severity::ERROR:
            return 2;
    }
    return -1;
}

const char* role_text(unsigned roles) {
    if (roles == hbond::DONOR_AND_ACCEPTOR) {
        return "donor and acceptor";
    }
    return roles == hbond::DONOR ? "donor" : "acceptor";
}

// The atom's roles over all of its conformer views.
unsigned all_roles(const OEChem::OEAtomBase* atom, const hbond::PolarType& type) {
    unsigned roles = hbond::NO_ROLE;
    for (const char view : hbond::conformer_views({atom}, hbond::role_dependencies(atom, type))) {
        roles |= hbond::roles_in_view(atom, type, view);
    }
    return roles;
}

struct Partner {
    const OEChem::OEAtomBase* atom;
    std::optional<hbond::PolarType> type; ///< Empty for a metal.
};

} // namespace

BuriedUnsatisfiedHBondAssessment::BuriedUnsatisfiedHBondAssessment(
    const BuriedUnsatisfiedHBondOptions& options)
    : options_(options) {
    if (!std::isfinite(options_.max_buried_sasa) || options_.max_buried_sasa < 0.0) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds max_buried_sasa must be finite and not negative");
    }
    require_positive("probe_radius", options_.probe_radius);
    require_positive("max_donor_acceptor_distance", options_.max_donor_acceptor_distance);
    require_positive("max_hydrogen_acceptor_distance", options_.max_hydrogen_acceptor_distance);
    require_positive("relaxed_max_hydrogen_acceptor_distance",
                     options_.relaxed_max_hydrogen_acceptor_distance);
    require_positive("max_metal_distance", options_.max_metal_distance);
    require_angle("min_hbond_angle", options_.min_hbond_angle);
    require_angle("relaxed_min_hbond_angle", options_.relaxed_min_hbond_angle);
    if (options_.relaxed_max_hydrogen_acceptor_distance < options_.max_hydrogen_acceptor_distance ||
        options_.relaxed_min_hbond_angle > options_.min_hbond_angle) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds relaxed criteria must not be stricter than the standard "
            "criteria");
    }
    validate_severity("buried_unsatisfied_hbonds highly_unsatisfied_severity",
                      options_.highly_unsatisfied_severity);
    validate_severity("buried_unsatisfied_hbonds unsatisfied_severity",
                      options_.unsatisfied_severity);
    if (severity_rank(options_.highly_unsatisfied_severity) <
        severity_rank(options_.unsatisfied_severity)) {
        throw std::invalid_argument(
            "buried_unsatisfied_hbonds highly_unsatisfied_severity must not be less severe than "
            "unsatisfied_severity");
    }
}

const BuriedUnsatisfiedHBondOptions& BuriedUnsatisfiedHBondAssessment::GetOptions() const {
    return options_;
}

std::string BuriedUnsatisfiedHBondAssessment::GetName() const {
    return "buried_unsatisfied_hbonds";
}

std::string BuriedUnsatisfiedHBondAssessment::GetDescription() const {
    return "Buried polar atoms of standard residues that make no hydrogen bond.";
}

AssessmentResult BuriedUnsatisfiedHBondAssessment::Assess(const StructureContext& ctx) const {
    AssessmentResult result;
    result.assessment = GetName();
    const OEChem::OEMolBase& mol = ctx.GetMolecule();

    const std::vector<ResidueInfo>& residues = ctx.GetResidues();
    const bool any_standard =
        std::any_of(residues.begin(), residues.end(),
                    [](const ResidueInfo& residue) { return residue.is_standard_amino_acid; });
    if (!any_standard) {
        result.status = Status::NOT_APPLICABLE;
        result.message = "no standard amino-acid residues";
        return result;
    }

    // Spheres for burial: heavy, non-water atoms with finite coordinates.
    const OEBio::OEIsWater is_water;
    std::vector<geometry::SasaSphere> spheres;
    std::vector<std::size_t> sphere_of(mol.GetMaxAtomIdx(),
                                       std::numeric_limits<std::size_t>::max());
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const unsigned int element = atom->GetAtomicNum();
        if (element <= OEChem::OEElemNo::H || is_water(*atom)) {
            continue;
        }
        const Vec xyz = geometry::coordinates(mol, atom);
        if (!is_finite(xyz)) {
            continue;
        }
        sphere_of[atom->GetIdx()] = spheres.size();
        spheres.push_back({xyz, data::sasa_radius(atom), alternate_location(atom)});
    }

    // Assessed atoms, in residue order, and their areas.
    std::vector<std::pair<const OEChem::OEAtomBase*, hbond::PolarType>> assessed;
    std::vector<std::size_t> targets;
    for (const ResidueInfo& residue : residues) {
        if (!residue.is_standard_amino_acid) {
            continue;
        }
        for (const OEChem::OEAtomBase* atom : residue.atoms) {
            const auto type = hbond::classify(atom);
            if (!type || !type->assessed || !is_finite(geometry::coordinates(mol, atom))) {
                continue;
            }
            assessed.emplace_back(atom, *type);
            targets.push_back(sphere_of[atom->GetIdx()]);
        }
    }
    const std::vector<double> areas =
        geometry::solvent_accessible_areas(spheres, targets, options_.probe_radius);

    // Partners: every typed polar atom and every metal with finite coordinates.
    std::vector<Partner> partners;
    std::vector<Vec> partner_xyz;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        const Vec xyz = geometry::coordinates(mol, atom);
        if (!is_finite(xyz)) {
            continue;
        }
        if (atom->IsMetal()) {
            partners.push_back({atom, std::nullopt});
            partner_xyz.push_back(xyz);
        } else if (const auto type = hbond::classify(atom)) {
            partners.push_back({atom, type});
            partner_xyz.push_back(xyz);
        }
    }
    const double reach =
        std::max(options_.max_donor_acceptor_distance, options_.max_metal_distance);
    const geometry::NeighborGrid grid(partner_xyz, reach);

    const hbond::HBondCriteria criteria{
        options_.max_donor_acceptor_distance,
        {options_.max_hydrogen_acceptor_distance, options_.min_hbond_angle},
        {options_.relaxed_max_hydrogen_acceptor_distance, options_.relaxed_min_hbond_angle}};

    std::size_t n_buried = 0;
    std::size_t n_highly_unsatisfied = 0;
    for (std::size_t i = 0; i < assessed.size(); ++i) {
        const OEChem::OEAtomBase* atom = assessed[i].first;
        const hbond::PolarType& type = assessed[i].second;
        const double area = areas[i];
        if (!meets_threshold(options_.max_buried_sasa, area)) {
            continue;
        }
        ++n_buried;

        const Vec xyz = geometry::coordinates(mol, atom);
        const char code = alternate_location(atom);
        const unsigned roles = all_roles(atom, type);
        bool satisfied = false;
        hbond::BondStrength strength = hbond::BondStrength::NONE;
        double nearest = std::numeric_limits<double>::infinity();
        for (const std::size_t j : grid.Candidates(xyz, reach)) {
            const Partner& partner = partners[j];
            if (partner.atom == atom ||
                !altlocs_compatible(code, alternate_location(partner.atom))) {
                continue;
            }
            const double d = geometry::point_distance(xyz, partner_xyz[j]);
            if (!partner.type) {
                if ((roles & hbond::ACCEPTOR) != 0U &&
                    meets_threshold(options_.max_donor_acceptor_distance, d)) {
                    nearest = std::min(nearest, d);
                }
                satisfied = satisfied || hbond::metal_satisfies(mol, atom, type, partner.atom,
                                                                options_.max_metal_distance);
                continue;
            }
            if (within_three_bonds(atom, partner.atom) ||
                !meets_threshold(options_.max_donor_acceptor_distance, d)) {
                continue;
            }
            const unsigned partner_roles = all_roles(partner.atom, *partner.type);
            if (((roles & hbond::DONOR) != 0U && (partner_roles & hbond::ACCEPTOR) != 0U) ||
                ((roles & hbond::ACCEPTOR) != 0U && (partner_roles & hbond::DONOR) != 0U)) {
                nearest = std::min(nearest, d);
            }
            strength = std::max(
                {strength,
                 hbond::hbond_strength(mol, atom, type, partner.atom, *partner.type, criteria),
                 hbond::hbond_strength(mol, partner.atom, *partner.type, atom, type, criteria)});
        }
        if (satisfied || strength == hbond::BondStrength::STANDARD) {
            continue;
        }

        const bool highly = strength == hbond::BondStrength::NONE;
        if (highly) {
            ++n_highly_unsatisfied;
        }
        Finding finding;
        finding.code = highly ? "buried_highly_unsatisfied" : "buried_unsatisfied";
        finding.severity =
            highly ? options_.highly_unsatisfied_severity : options_.unsatisfied_severity;
        finding.atoms = {make_atom_ref(atom)};
        finding.observed = area;
        if (std::isfinite(nearest)) {
            finding.details = {{"nearest_partner_distance", nearest}};
        }
        finding.message = residue_label(finding.atoms[0]) + " " + finding.atoms[0].atom_name +
                          " (" + role_text(roles) + ") is buried (" + format_fixed(area, 1) +
                          " A^2) and makes " +
                          (highly ? "no hydrogen bond, even under relaxed criteria"
                                  : "only a weak hydrogen bond");
        result.findings.push_back(std::move(finding));
    }

    result.metrics = {
        {"n_polar_atoms", static_cast<double>(assessed.size())},
        {"n_buried", static_cast<double>(n_buried)},
        {"n_unsatisfied", static_cast<double>(result.findings.size())},
        {"n_highly_unsatisfied", static_cast<double>(n_highly_unsatisfied)},
    };
    result.status = status_from_findings(result.findings);
    return result;
}

} // namespace OEHEALTH
```

Add the source to `CMakeLists.txt`:

```cmake
    src/assessments/bond_lengths.cpp
    src/assessments/buried_unsatisfied_hbonds.cpp
```

- [ ] **Step 4: Run the tests.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='BuriedUnsatisfiedHBondAssessment.*'`. Expected: 16 tests pass, with the pinned counts in the test (crambin 114/49/5/5; 1A6M 422/229/8/0, without waters 422/229/14/2, with alternate locations 458/229/7/0; 1IGT 3630/1800/491/240, without hydrogens 3630/1800/475/226). Then the full C++ binary: every test passes.

- [ ] **Step 5: Format and lint.** clang-format and clang-tidy on the three new files: no output.

- [ ] **Step 6: Commit.**

```bash
git add include/oehealth/assessments/buried_unsatisfied_hbonds.h src/assessments/buried_unsatisfied_hbonds.cpp tests/cpp/test_buried_unsatisfied_hbonds.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the buried_unsatisfied_hbonds assessment"
```

---

### Task 6: Suite, bindings and README

**Risk tier:** standard — multi-file integration across the suite, the SWIG interface, the Python package and the documentation.

**Depends on:** Task 5

**Files:**
- Modify: `include/oehealth/oehealth.h:12` (umbrella include)
- Modify: `src/suite.cpp:5` (include), `src/suite.cpp:95-101` (child and description)
- Modify: `swig/oehealth.i:403`, `:441`, `:471`
- Modify: `python/oehealth/__init__.py:616`, `:662`
- Modify: `tests/cpp/test_protein_suite.cpp:89-165`
- Modify: `tests/python/test_protein_health.py:19`, `:137-153`
- Modify: `README.md:140-152`, `:232-235`, `:248-252`, `:325-326`

**Interfaces:**
- Consumes: `BuriedUnsatisfiedHBondAssessment` and `BuriedUnsatisfiedHBondOptions` from Task 5.
- Produces: `make_protein_health_suite()` with eight children, `buried_unsatisfied_hbonds` last, and the description `Protein structure health: protein_geometry plus completeness, atom integrity, backbone checks, and buried polar atoms without hydrogen bonds.`; Python names `oehealth.BuriedUnsatisfiedHBondAssessment` and `oehealth.BuriedUnsatisfiedHBondOptions`.

On crambin the new child is WARN (five highly unsatisfied atoms, no waters in the file). `protein_geometry` is already WARN on crambin, so the suite's status does not change; the tests that required every health child to pass now exclude the last child and check it separately.

- [ ] **Step 1: Update the C++ suite tests.** In `tests/cpp/test_protein_suite.cpp`, replace:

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

with:

```cpp
TEST(ProteinHealthSuite, NestsGeometryThenTheSevenHealthChecks) {
    const auto suite = make_protein_health_suite();
    EXPECT_EQ(suite->GetName(), "protein_health");
    EXPECT_EQ(suite->GetDescription(),
              "Protein structure health: protein_geometry plus completeness, atom integrity, "
              "backbone checks, and buried polar atoms without hydrogen bonds.");
    std::vector<std::string> names;
    for (const auto& child : suite->GetChildren()) {
        names.push_back(child->GetName());
    }
    EXPECT_EQ(names,
              (std::vector<std::string>{"protein_geometry", "missing_atoms", "atom_integrity",
                                        "chain_breaks", "peptide_omega", "ca_chirality",
                                        "cbeta_deviation", "buried_unsatisfied_hbonds"}));
}
```

In `CrambinHealthChecksPass`, replace:

```cpp
    ASSERT_EQ(result.children.size(), 7U);
    EXPECT_EQ(result.children[0].assessment, "protein_geometry");
    EXPECT_EQ(result.children[0].children.size(), 5U);
    for (std::size_t i = 1; i < result.children.size(); ++i) {
        EXPECT_EQ(result.children[i].status, Status::PASS) << result.children[i].assessment;
    }
```

with:

```cpp
    ASSERT_EQ(result.children.size(), 8U);
    EXPECT_EQ(result.children[0].assessment, "protein_geometry");
    EXPECT_EQ(result.children[0].children.size(), 5U);
    for (std::size_t i = 1; i + 1 < result.children.size(); ++i) {
        EXPECT_EQ(result.children[i].status, Status::PASS) << result.children[i].assessment;
    }
    // Crambin's file has no waters, so five buried backbone atoms are highly
    // unsatisfied (see test_buried_unsatisfied_hbonds.cpp).
    EXPECT_EQ(child_named(result, "buried_unsatisfied_hbonds").status, Status::WARN);
```

In `TruncatedSideChainReadFromFileKeepsInfoPromise`, replace:

```cpp
    ASSERT_EQ(validation.children.size(), 7U);
    for (std::size_t i = 1; i < validation.children.size(); ++i) {
```

with:

```cpp
    ASSERT_EQ(validation.children.size(), 8U);
    // The completeness severity does not reach buried_unsatisfied_hbonds, the last child.
    for (std::size_t i = 1; i + 1 < validation.children.size(); ++i) {
```

In `EmptyMoleculeIsNotApplicableEverywhere`, replace `ASSERT_EQ(result.children.size(), 7U);` with `ASSERT_EQ(result.children.size(), 8U);`.

- [ ] **Step 2: Update the Python tests.** In `tests/python/test_protein_health.py`, replace:

```python
SUITE_CHILDREN = ["protein_geometry", *(name for _, name in HEALTH_ASSESSMENTS)]
```

with:

```python
SUITE_CHILDREN = [
    "protein_geometry",
    *(name for _, name in HEALTH_ASSESSMENTS),
    "buried_unsatisfied_hbonds",
]
```

Replace the `TestProteinHealthSuite` class header:

```python
class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the six checks."""
```

with the new `TestBuriedUnsatisfiedHBonds` class followed by the renamed header:

```python
class TestBuriedUnsatisfiedHBonds:
    """The buried hydrogen-bond check runs from Python and keeps its options by value."""

    def test_run_on_crambin(self, crambin):
        result = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        assert result.assessment == "buried_unsatisfied_hbonds"
        # Crambin's file has no waters: five buried backbone atoms find no partner.
        assert result.status == oehealth.Status_WARN
        metrics = {m.name: m.value for m in result.metrics}
        assert metrics == {
            "n_polar_atoms": 114,
            "n_buried": 49,
            "n_unsatisfied": 5,
            "n_highly_unsatisfied": 5,
        }
        assert {finding.code for finding in result.findings} == {"buried_highly_unsatisfied"}

    def test_options(self):
        assessment = oehealth.BuriedUnsatisfiedHBondAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.max_buried_sasa == pytest.approx(1.0)
        assert options.relaxed_max_hydrogen_acceptor_distance == pytest.approx(3.0)
        assert options.highly_unsatisfied_severity == oehealth.Severity_WARNING
        assert options.unsatisfied_severity == oehealth.Severity_INFO
        options.max_buried_sasa = 0.0
        assert assessment.GetOptions().max_buried_sasa == pytest.approx(1.0)
        assert oehealth.BuriedUnsatisfiedHBondAssessment(options).GetOptions().max_buried_sasa == (
            pytest.approx(0.0)
        )

    def test_invalid_options_raise_value_error(self):
        options = oehealth.BuriedUnsatisfiedHBondOptions()
        options.relaxed_min_hbond_angle = 120.0
        with pytest.raises(ValueError):
            oehealth.BuriedUnsatisfiedHBondAssessment(options)
        options = oehealth.BuriedUnsatisfiedHBondOptions()
        options.highly_unsatisfied_severity = oehealth.Severity_INFO
        options.unsatisfied_severity = oehealth.Severity_WARNING
        with pytest.raises(ValueError):
            oehealth.BuriedUnsatisfiedHBondAssessment(options)


class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the seven checks."""
```

In `TestProteinHealthSuite.test_run_on_crambin`, replace:

```python
        assert all(child.status == oehealth.Status_PASS for child in result.children[1:])
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 7
```

with:

```python
        assert all(child.status == oehealth.Status_PASS for child in result.children[1:-1])
        assert result.children[-1].status == oehealth.Status_WARN
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 8
```

- [ ] **Step 3: Run the tests to verify they fail.** `cmake --build build/debug -j8`, then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProteinHealthSuite.*'`. Expected: FAIL in `NestsGeometryThenTheSevenHealthChecks` (seven children, old description) and the three tests that expect eight children. `PYTHONPATH=python "$PY" -m pytest tests/python/test_protein_health.py -q -p no:cacheprovider`. Expected: FAIL with `AttributeError: module 'oehealth' has no attribute 'BuriedUnsatisfiedHBondAssessment'`.

- [ ] **Step 4: Wire the assessment in.** In `include/oehealth/oehealth.h`, after `#include "oehealth/assessments/bond_lengths.h"`:

```cpp
#include "oehealth/assessments/buried_unsatisfied_hbonds.h"
```

In `src/suite.cpp`, add the same include after `#include "oehealth/assessments/bond_lengths.h"`, and in `make_protein_health_suite` replace:

```cpp
        std::make_shared<CbetaDeviationAssessment>(),
    };
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness, atom integrity, and "
        "backbone checks.",
```

with:

```cpp
        std::make_shared<CbetaDeviationAssessment>(),
        std::make_shared<BuriedUnsatisfiedHBondAssessment>(),
    };
    return std::make_shared<AssessmentSuite>(
        "protein_health",
        "Protein structure health: protein_geometry plus completeness, atom integrity, "
        "backbone checks, and buried polar atoms without hydrogen bonds.",
```

In `swig/oehealth.i`, add one line after each `CbetaDeviation` line:

```
%shared_ptr(OEHEALTH::CbetaDeviationAssessment)
%shared_ptr(OEHEALTH::BuriedUnsatisfiedHBondAssessment)
```

```
OEHEALTH_RETURN_COPY(OEHEALTH::CbetaDeviationOptions)
OEHEALTH_RETURN_COPY(OEHEALTH::BuriedUnsatisfiedHBondOptions)
```

```
%include "oehealth/assessments/cbeta_deviation.h"
%include "oehealth/assessments/buried_unsatisfied_hbonds.h"
```

In `python/oehealth/__init__.py`, add after `BondLengthOptions,` in the `from .oehealth import (...)` list:

```python
    BuriedUnsatisfiedHBondAssessment,
    BuriedUnsatisfiedHBondOptions,
```

and after `"BondLengthOptions",` in `__all__`:

```python
    "BuriedUnsatisfiedHBondAssessment",
    "BuriedUnsatisfiedHBondOptions",
```

- [ ] **Step 5: Update the README.** In `README.md`, replace:

```markdown
`CbetaDeviationOptions`, `LigandBondLengthOptions`, `LigandPlanarityOptions`).
```

with:

```markdown
`CbetaDeviationOptions`, `BuriedUnsatisfiedHBondOptions`,
`LigandBondLengthOptions`, `LigandPlanarityOptions`).
```

Replace `` `make_protein_health_suite()` runs the `protein_geometry` suite and then six `` with `` `make_protein_health_suite()` runs the `protein_geometry` suite and then seven ``. Replace:

```markdown
and `cbeta_deviation` (MolProbity's cbetadev construction and its 0.25 angstrom
cutoff). Missing atoms and chain breaks are warnings by default, for screening
```

with:

```markdown
`cbeta_deviation` (MolProbity's cbetadev construction and its 0.25 angstrom
cutoff), and `buried_unsatisfied_hbonds`. That last check finds buried polar
atoms of standard residues (solvent-accessible area of 1.0 square angstrom or
less, with ProtOr radii and waters left out of the burial calculation) that
make no hydrogen bond under the HBPLUS criteria of McDonald & Thornton (1994).
An atom with no bond even under their relaxed criteria is a warning; one with
only a relaxed bond is listed as information. Waters in the file count as
partners, so a structure deposited without waters reports more atoms.
Missing atoms and chain breaks are warnings by default, for screening
```

In Project Structure, replace:

```
        geometry/                   # Measurements, E&H targets, plane fit
        ligand/                     # Ligand copy, Allen matching, planar groups
        data/engh_huber_2001.cpp    # Generated reference tables; do not edit
        data/allen_1987.cpp         # Generated from the Allen CSV
```

with:

```
        geometry/                   # Measurements, E&H targets, plane fit, SASA
        hbond/                      # Polar-atom roles, hydrogen placement, bond test
        ligand/                     # Ligand copy, Allen matching, planar groups
        data/engh_huber_2001.cpp    # Generated reference tables; do not edit
        data/allen_1987.cpp         # Generated from the Allen CSV
        data/protor_radii.cpp       # ProtOr radii from FreeSASA 2.2.1
```

After `        check_allen_1987.py         # Check the curated CSV against the PDF` add:

```
        generate_freesasa_reference.py  # FreeSASA reference areas for the SASA tests
```

Replace the `tests/data` comment's last line `                                    # output` with `                                    # output, FreeSASA reference areas and radii`.

At the end of Reference Data, after the paragraph that ends `when the variable names a missing file.`, add:

````markdown
`src/data/protor_radii.cpp` holds the ProtOr radii (Tsai, J., Taylor, R.,
Chothia, C. & Gerstein, M. (1999). The packing density in proteins: standard
radii and volumes. J. Mol. Biol. 290, 253-266) of the 20 standard residues,
copied from FreeSASA 2.2.1's `lib/src/classifier_protor.c`.
`tests/data/freesasa_protor_radii.csv` and
`tests/data/freesasa_protor_reference.csv` (per-atom areas of 1crn and 1A6M)
come from FreeSASA itself; the C++ tests compare the table and oehealth's
areas with them. To regenerate both files, in a throwaway virtual environment
with `freesasa==2.2.1` and the FreeSASA 2.2.1 source unpacked:

```bash
python scripts/generate_freesasa_reference.py --protor-source freesasa-2.2.1/lib/src/classifier_protor.c
```
````

- [ ] **Step 6: Run the tests.** `cmake --build build/debug -j8` (this regenerates the SWIG module in `python/oehealth`), then `./build/debug/tests/cpp/oehealth_tests --gtest_filter='ProteinHealthSuite.*'`: all pass. Then the full C++ binary: every test passes (327). Then `PYTHONPATH=python "$PY" -m pytest tests/python -q -p no:cacheprovider`: 172 passed, 2 skipped. Then `mypy --python-executable "$PY"` and `ruff check`: no issues.

- [ ] **Step 7: Format and lint.** clang-format on `include/oehealth/oehealth.h`, `src/suite.cpp`, `tests/cpp/test_protein_suite.cpp`; clang-tidy on `src/suite.cpp` and `tests/cpp/test_protein_suite.cpp`; `ruff format --check tests/python/test_protein_health.py`: no output.

- [ ] **Step 8: Commit.**

```bash
git add include/oehealth/oehealth.h src/suite.cpp swig/oehealth.i python/oehealth/__init__.py tests/cpp/test_protein_suite.cpp tests/python/test_protein_health.py README.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add buried_unsatisfied_hbonds to protein_health and the Python bindings"
```
