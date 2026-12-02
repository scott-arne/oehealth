# oehealth

High performance assessment of molecule health

This project provides a C++ library with Python bindings built using SWIG and
[OpenEye Toolkits](https://www.eyesopen.com/). Molecules created with
`openeye.oechem` in Python pass natively to C++ without serialization.

The first assessments check protein structures: bond lengths and bond angles
against Engh & Huber (2001) targets, atom clashes, valence, and Ramachandran
outliers. Health checks report missing heavy atoms, coincident or duplicated
atoms and non-finite coordinates, chain breaks, cis and twisted peptides, CA
atoms modeled in the D form, and C-beta deviation. Ligand checks compare
small-molecule bond lengths with Allen et al. (1987) and report aromatic rings
and conjugated groups that are not planar.
Assessments combine into suites, and every result serializes to JSON.

## Prerequisites

- **OpenEye C++ SDK** -- Headers and libraries (download from
  [OpenEye](https://www.eyesopen.com/))
- **OpenEye Python Toolkits** -- `pip install openeye-toolkits`
- **CMake** >= 3.16
- **SWIG** >= 4.0
- **Python** >= 3.11

## Getting Started

### 1. Configure the OpenEye SDK Path

Set the `OPENEYE_ROOT` environment variable to point to your OpenEye C++ SDK
installation (the directory containing `include/` and `lib/`):

```bash
export OPENEYE_ROOT=/path/to/openeye/sdk
```

CMake reads this variable when it configures the build. Pass
`-DPython3_EXECUTABLE=/path/to/python` if you need a specific Python
interpreter.

To keep these settings for your machine, put them in a
`CMakeUserPresets.json`, which git ignores.

### 2. Build the C++ Library and SWIG Bindings

```bash
cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build/debug
```

This builds the static C++ library, generates the SWIG wrapper, and places the
compiled Python extension module in `python/oehealth/`.

To build in release mode:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release
cmake --build build/release
```

### 3. Install for Development

Install the Python package in editable mode so changes to the C++ code are
reflected after rebuilding:

```bash
pip install --config-settings editable_mode=compat -e python/
```

The `editable_mode=compat` flag is required because scikit-build-core's default
editable mode uses import hooks that are incompatible with compiled SWIG
extension modules. The compat mode installs the package as a traditional
`.egg-link`, which works reliably with native extensions.

### 4. Run Tests

C++ tests (built by default; `-DOEHEALTH_BUILD_TESTS=OFF` skips them):

```bash
cd build/debug && ctest --output-on-failure
```

Python tests:

```bash
pytest tests/python/ -v
```

Without an editable install, put the package on the path instead:
`PYTHONPATH=python pytest tests/python/ -v`. The Python tests run each
assessment on crambin (PDB entry 1CRN, `tests/data/1crn.pdb`) through the
bindings, and test the reference-table generator.

Lint and format checks (clang-tidy needs the build's `compile_commands.json`;
on macOS also pass `--extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)"`):

```bash
find include src tests/cpp -name '*.h' -o -name '*.cpp' | sort | xargs clang-format --dry-run --Werror
find src tests/cpp -name '*.cpp' | sort | xargs clang-tidy -p build/debug --quiet
ruff check .
mypy --python-executable <python with pytest and openeye installed>
```

mypy needs `--python-executable` when it is installed apart from pytest and
openeye, because it resolves their types from that interpreter.

## Usage

```python
from openeye import oechem
import oehealth

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)

result = oehealth.make_protein_geometry_suite().Run(mol)
for child in result.children:
    print(child.assessment, [(m.name, m.value) for m in child.metrics])
    for finding in child.findings:
        print("   ", finding.message)

report = result.to_dict()  # the same content as oehealth.to_json(result)
```

The same in C++:

```cpp
#include "oehealth/oehealth.h"

OEChem::OEGraphMol mol;
OEChem::oemolistream stream("tests/data/1crn.pdb");
OEChem::OEReadMolecule(stream, mol);
const OEHEALTH::AssessmentResult result = OEHEALTH::make_protein_geometry_suite()->Run(mol);
std::cout << OEHEALTH::to_json(result) << std::endl;
```

Each assessment can also run on its own, for example
`oehealth.ClashAssessment().Run(mol)`, and takes an options struct where it has
settings (`BondLengthOptions`, `BondAngleOptions`, `ClashOptions`,
`MissingAtomOptions`, `AtomIntegrityOptions`, `ChainBreakOptions`,
`CbetaDeviationOptions`, `BuriedUnsatisfiedHBondOptions`,
`LigandBondLengthOptions`, `LigandPlanarityOptions`).
Molecules are assessed as given: nothing is added or changed. The valence check
needs implicit hydrogen counts, which OpenEye's readers assign by default.

`make_protein_health_suite()` runs the `protein_geometry` suite and then seven
health checks: `missing_atoms`, `atom_integrity` (atoms closer than 0.5
angstroms, atom names repeated within a residue as a copied atom record gives,
and non-finite coordinates, all errors), `chain_breaks`, `peptide_omega` (cis and
twisted peptides, classified as MolProbity's omegalyze does), `ca_chirality`,
`cbeta_deviation` (MolProbity's cbetadev construction and its 0.25 angstrom
cutoff), and `buried_unsatisfied_hbonds`. That last check finds buried polar
atoms of standard residues (solvent-accessible area of 1.0 square angstrom or
less, by the Shrake-Rupley method (Shrake, A. & Rupley, J. A. (1973).
Environment and exposure to solvent of protein atoms. Lysozyme and insulin.
J. Mol. Biol. 79, 351-371), with ProtOr radii and waters left out of the
burial calculation) that make no hydrogen bond under the HBPLUS criteria
(McDonald, I. K. & Thornton, J. M. (1994). Satisfying hydrogen bonding
potential in proteins. J. Mol. Biol. 238, 777-793).
An atom with no bond even under their relaxed criteria is a warning; one with
only a relaxed bond is listed as information. Waters in the file count as
partners, so a structure deposited without waters reports more atoms.
Missing atoms and chain breaks are warnings by default, for screening
a structure before docking or simulation.
`make_protein_health_suite(oehealth.Severity_INFO)` lists them without changing
the status, for validating a model. A structure read from a file can be passed
as is; after deleting atoms in memory, call `oechem.OEAssignMDLHydrogens`
first, or the valence check reports the atom where a truncated side chain now
ends (`oechem.OEAssignImplicitHydrogens` gives that atom too many hydrogens,
for example three on the nitrogen of a truncated arginine). A measurement that cannot be computed, such as an angle at two coincident
atoms or any value from a non-finite coordinate, is skipped and not counted;
`atom_integrity` reports its cause.

`make_ligand_geometry_suite()` runs two checks on the small molecules of a
structure: every residue that is not a standard amino acid, not an amino acid
or nucleic acid in OEBio's residue categories (such residues as MSE, DA and PSU are
excluded), and has at least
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
the plane. A double bond gives no group when either atom is a cumulated atom,
one with two or more double or triple bonds (an aromatic bond counts by its
Kekulé order) and at most two connections (allenes, ketenes, isocyanates,
azides, diazo compounds), or is a sulfur with more than two heavy neighbours
(sulfoxides, sulfones) or a nitrogen with more than three connections (amine
N-oxides, aminimides, ammonium ylides), and a group of fewer than four atoms
is not fitted. Nitro groups, nitrones, azoxy groups and the N=O of pyridine
N-oxides are planar and are checked. Bonds to metals and hydrogens are never
assessed. Both checks match on a copy of the small molecules and their
surroundings, drawn with QuacPac's `OEHypervalentNormalization` so that a
sulfoxide, nitro group or N-oxide gives the same result drawn charge-separated
or hypervalent; the input molecule is not changed. oehealth therefore links
OEQuacPac and needs a licence that covers it.

The clash check treats a hydrogen bonded to N or O and an N or O atom as a
hydrogen-bond pair: it uses `hbond_contact_distance` (1.9 angstroms) instead of
Bondi radii, so ordinary hydrogen bonds are not reported as clashes. Crambin
gives no clashes without hydrogens and 17 warnings after `OEPlaceHydrogens`
(5 are hydrogen-hydrogen pairs, 11 pair a nonpolar hydrogen with a heavy atom,
and 1 pairs a polar hydrogen with a carbon, A ARG 10 CD-HH12 at 2.449 angstroms;
none pair a polar hydrogen with an N or O); before this rule it gave 60.

On Windows, OpenEye's headers pull in `windows.h`, which defines an `ERROR`
macro. oehealth's headers protect themselves from it, so including them is safe
in any order. C++ code that itself names `OEHEALTH::Status::ERROR` or
`OEHEALTH::Severity::ERROR` after including `windows.h` must define `NOGDI` or
`#undef ERROR` first. Python users are unaffected.

The Windows wheel links the DLLs of the `openeye-toolkits` wheel, as the macOS
and Linux wheels link its shared libraries. That wheel ships no import
libraries, so cmake-openeye generates one per DLL from its export table, which
needs `dumpbin` and `lib` on PATH (a Visual Studio developer environment); the
configure fails if none was made. At import, `oehealth/__init__.py` registers
the toolkit's DLL directory with `os.add_dll_directory`, because the wheel
registers nothing and `_oehealth.pyd` does not sit beside the DLLs;
`tests/python/test_dll_directory.py` covers that on every platform.
`CMakeLists.txt` pins cmake-openeye to the commit of its `v1.3.0` tag rather
than the tag itself, because a lightweight tag can be moved.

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

The `OEGraphMol` object passes directly from Python to C++ via cross-runtime
SWIG typemaps. No SMILES round-trip or manual pointer handling is needed.

## Command line

Installing the package also installs the `oehealth` command, which runs the
assessments on structure files without writing Python. `python -m
oehealth.cli` runs the same command. `oehealth list` names the suites and
assessments it can run; `oehealth check` assesses every molecule of every file
it is given, in any format OEChem reads.

```bash
oehealth check tests/data/1crn.pdb                        # summary table
oehealth check tests/data/1crn.pdb --findings             # and a table of findings
oehealth check poses.sdf --format json -o report.json     # the full JSON report
oehealth check *.pdb --format csv --min-severity error    # a CSV of ERROR findings
oehealth check tests/data/1crn.pdb --annotate annotated.pdb
```

By default each molecule runs `protein_health` and then `ligand_geometry`
under one root suite named `oehealth`. A suite with nothing to check reports
NOT_APPLICABLE, so a protein, a ligand and a complex all work without flags.
`--suite NAME` and `--assessment NAME`, each repeatable, run those instead.
`--completeness-severity info` lists missing atoms and chain breaks without
changing the status, and `--altloc` keeps every alternate location of a PDB
file.

`--format` chooses the report, written to standard output or to `-o PATH`:

- `table` (the default): one row per molecule and assessment with its status,
  finding counts (INFO/WARNING/ERROR) and metrics; `--findings` adds one row
  per finding. Colour is used only on a terminal.
- `json`: one document, `{"oehealth_version", "schema_version", "molecules"}`.
  Each molecule is `{"source", "index", "title", "result"}`, where `source` is
  the path as given, `index` the molecule's 0-based position in its file, and
  `result` the `to_json` object of the root suite.
- `jsonl`: the same molecule records, one per line, written as each molecule
  finishes.
- `csv`: one row per finding, with its residue, its subject and partner atoms
  (as `A GLU 23 CD`), and the observed, expected and deviation values.

`--min-severity` filters the findings table and the CSV; the JSON formats
always hold every finding, so giving it with `--format json` or `jsonl`, or
with the table format without `--findings`, is a usage error (exit status 2).
`--annotate PATH` also writes each molecule with
the severity code of each atom (0 to 3, as `annotate_molecule` writes it) in
the B-factor column, and `--by-residue` gives every atom its residue's worst
severity. The path must end in `.pdb`, `.ent`, `.cif` or `.oeb`, optionally
followed by `.gz`, because other formats drop the B-factor.

The exit status is 0 when no molecule's root status is FAIL or ERROR, and 1
when one is; `--fail-on warn` makes WARN fail too. It is 2 for a usage or
input problem, which takes precedence: an unknown name, an input that cannot
be read, a molecule without 3D coordinates (reported on standard error and
skipped), an output path that names an input, or a failed write.

## Project Structure

```
oehealth/
    CMakeLists.txt                  # Build configuration
    pyproject.toml                  # Package metadata + [tool.oe-build] config
    vrzn.toml                       # Version locations for vrzn
    include/oehealth/
        oehealth.h                  # Version macros; includes all headers
        result.h, context.h, assessment.h, suite.h, json.h, index.h
        assessments/                # One header per assessment
    src/
        *.cpp                       # Framework implementation
        assessments/                # Assessment implementations
        geometry/                   # Measurements, E&H targets, plane fit, SASA
        hbond/                      # Polar-atom roles, hydrogen placement, bond test
        ligand/                     # Ligand copy, Allen matching, planar groups
        data/engh_huber_2001.cpp    # Generated reference tables; do not edit
        data/allen_1987.cpp         # Generated from the Allen CSV
        data/protor_radii.cpp       # ProtOr radii from FreeSASA 2.2.1
    swig/
        oehealth.i               # SWIG interface with OEMolBase typemaps
        CMakeLists.txt              # SWIG module build rules
    python/
        pyproject.toml              # Setuptools config for editable installs
        oehealth/
            __init__.py             # Python package (imports, compat layer)
            view.py                 # Optional 3D and 2D drawing (oehealth[view])
            cli/                    # The oehealth command (check, list)
    scripts/
        build_python.py             # Build distributable wheels
        generate_engh_huber.py      # Regenerate src/data/engh_huber_2001.cpp
        generate_allen_1987.py      # Regenerate src/data/allen_1987.cpp
        check_allen_1987.py         # Check the curated CSV against the PDF
        generate_freesasa_reference.py  # FreeSASA reference areas for the SASA tests
    tests/
        data/                       # 1crn.pdb, ligand fixtures (1A6M, 1IEP,
                                    # 1IGT, 6LU7, STI_ideal.sdf), a
                                    # standard_geometry.cif excerpt, MolProbity
                                    # output, FreeSASA reference areas and radii
        cpp/
            CMakeLists.txt          # C++ test build rules
            test_*.cpp              # C++ unit tests
        python/
            conftest.py             # Pytest fixtures (crambin)
            test_*.py               # Python tests
    .github/workflows/
        build-wheels.yml            # CI: multi-platform wheel builds
```

## Adding New Assessments

**1. Declare** a class derived from `OEHEALTH::Assessment` in a new header
under `include/oehealth/assessments/`, and include it from
`include/oehealth/oehealth.h`. Override `GetName()` (a stable id),
`GetDescription()`, and `Assess(const StructureContext&)`.

**2. Implement** it in `src/assessments/`, and add the file to
`OEHEALTH_SOURCES` in `CMakeLists.txt`. Build results with the helpers in
`src/common.h` (`make_atom_ref`, `atom_path`, `status_from_findings`).

**3. Expose in SWIG** (`swig/oehealth.i`): add a `%shared_ptr(...)` line for the
class next to the others, and `%include` its header. If the class has a
`const XOptions& GetOptions() const`, also add `OEHEALTH_RETURN_COPY(OEHEALTH::XOptions)`
next to the existing ones; otherwise Python gets a non-owning proxy that dangles
once the assessment is collected.

**4. Re-export in Python** (`python/oehealth/__init__.py`): add the class to the
import list and `__all__`, and re-export its options struct the same way.

**5. Rebuild and test:**

```bash
cmake --build build/debug
ctest --test-dir build/debug --output-on-failure
pytest tests/python/ -v
```

## Reference Data

`src/data/engh_huber_2001.cpp` is generated from `standard_geometry.cif`
(NDB/wwPDB, distributed with CCP4 as `lib/data/standard_geometry.cif`). To
regenerate it:

```bash
python3 scripts/generate_engh_huber.py /path/to/standard_geometry.cif src/data/engh_huber_2001.cpp
```

The generated file records the SHA-256 of its source. A regeneration test in
`tests/python/test_generate_engh_huber.py` rebuilds the table and requires a
byte-for-byte match. It finds the source through the
`OEHEALTH_STANDARD_GEOMETRY_CIF` environment variable (or `$CCP4/lib/data/standard_geometry.cif`)
and is skipped when the file is missing or its checksum differs from the
recorded one.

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

`src/data/protor_radii.cpp` holds the ProtOr radii (Tsai, J., Taylor, R.,
Chothia, C. & Gerstein, M. (1999). The packing density in proteins: standard
radii and volumes. J. Mol. Biol. 290, 253-266) of the 20 standard residues,
copied from FreeSASA 2.2.1 (Mitternacht, S. (2016). FreeSASA: An open source C
library for solvent accessible surface area calculations. F1000Research 5, 189)
`lib/src/classifier_protor.c`.
`tests/data/freesasa_protor_radii.csv` and
`tests/data/freesasa_protor_reference.csv` (per-atom areas of 1crn and 1A6M)
come from FreeSASA itself; the C++ tests compare the table and oehealth's
areas with them. To regenerate both files, in a throwaway virtual environment
with `freesasa==2.2.1` and the FreeSASA 2.2.1 source unpacked:

```bash
python scripts/generate_freesasa_reference.py --protor-source freesasa-2.2.1/lib/src/classifier_protor.c
```

## Building Wheels

### Local Build

The `scripts/build_python.py` script builds a distributable wheel. It reads
project-specific settings from the `[tool.oe-build]` section of `pyproject.toml`,
so the script itself never needs modification.

```bash
python scripts/build_python.py --openeye-root /path/to/openeye/sdk --verbose
```

The built wheel will be placed in `dist/`. On macOS, the script automatically
runs `delocate` to bundle non-OpenEye dependencies and sets the correct RPATH
for OpenEye shared libraries.

Options:

```
--openeye-root PATH    Path to OpenEye C++ SDK (or set OPENEYE_ROOT env var)
--python PATH          Python executable to use
--clean                Clean dist/ before building
--upload               Upload to PyPI after building
--test-upload          Upload to TestPyPI instead
--verbose              Show build commands
```

If `--openeye-root` is not provided, the script checks the `OPENEYE_ROOT`
environment variable and then a `CMakeUserPresets.json`, if present.

### CI Builds

The included GitHub Actions workflow (`.github/workflows/build-wheels.yml`)
builds wheels on:

- Linux x86_64 (Rocky Linux 8, manylinux_2_28)
- Linux aarch64 (Rocky Linux 9, manylinux_2_34)
- macOS arm64 (universal2)

It triggers on version tags (`v*`) and `workflow_dispatch`. Wheels are published
to PyPI via trusted publishing on tag pushes.

**Required GitHub Variables** (configured in Settings > Variables > Actions):

| Variable | Example | Description |
|----------|---------|-------------|
| `OPENEYE_VERSION` | `2026.1.0` | OpenEye SDK version for CI |
| `SDK_BUCKET` | `openeye-sdks` | Cloud storage bucket name |
| `SDK_LINUX_X86_64` | `OpenEye-toolkits-...-x64.tar.gz` | Linux x86_64 SDK filename |
| `SDK_LINUX_AARCH64` | `OpenEye-toolkits-...-aarch64.tar.gz` | Linux aarch64 SDK filename |
| `SDK_MACOS` | `OpenEye-toolkits-...-universal.tar.gz` | macOS SDK filename |

**Required GitHub Secrets:**

| Secret | Description |
|--------|-------------|
| `GCP_WORKLOAD_IDENTITY_PROVIDER` | GCP Workload Identity Federation provider |
| `GCP_SERVICE_ACCOUNT` | GCP service account for SDK downloads |

The OpenEye C++ SDK and license file are downloaded from a GCS bucket
(`SDK_BUCKET`) during CI.

## CMake Options

| Option | Default | Description |
|--------|---------|-------------|
| `OEHEALTH_BUILD_TESTS` | ON | Build C++ tests |
| `OEHEALTH_BUILD_PYTHON` | ON | Build Python SWIG bindings |
| `OEHEALTH_UNIVERSAL2` | OFF | Build macOS universal2 binary |
| `OEHEALTH_USE_STABLE_ABI` | ON | Use Python stable ABI (abi3) |

## Tools

This project uses several tools to manage the build, packaging, and versioning:

| Tool | Purpose |
|------|---------|
| [CMake](https://cmake.org/) | Build system for the C++ library and SWIG bindings |
| [SWIG](https://www.swig.org/) | Generates Python bindings from C++ headers |
| [scikit-build-core](https://scikit-build-core.readthedocs.io/) | Python build backend that delegates to CMake |
| [cmake-openeye](https://github.com/scott-arne/cmake-openeye) | CMake modules for finding the OpenEye SDK and building SWIG targets |
| [vrzn](https://github.com/scott-arne/vrzn) | Keeps version numbers in sync across all project files |
| [delocate](https://github.com/matthew-brett/delocate) | Bundles shared libraries into macOS wheels |
| [auditwheel](https://github.com/pypa/auditwheel) | Bundles shared libraries into Linux wheels |
| [pytest](https://docs.pytest.org/) | Test framework for the Python test suite |
| [GoogleTest](https://github.com/google/googletest) | Test framework for the C++ test suite |
| [nlohmann/json](https://github.com/nlohmann/json) | JSON serialization of results (fetched by CMake) |
| [clang-format](https://clang.llvm.org/docs/ClangFormat.html), [clang-tidy](https://clang.llvm.org/extra/clang-tidy/) | C++ formatting and linting (`.clang-format`, `.clang-tidy`) |
| [ruff](https://docs.astral.sh/ruff/), [mypy](https://mypy-lang.org/) | Python linting and type checking (`pyproject.toml`) |

## Version Management

This project uses [vrzn](https://github.com/scott-arne/vrzn) to keep version
numbers consistent across all project files. The `vrzn.toml` configuration
tracks seven version locations:

| File | Location Type |
|------|---------------|
| `pyproject.toml` | `[project] version` |
| `python/pyproject.toml` | `[project] version` |
| `python/oehealth/__init__.py` | `__version__` |
| `python/oehealth/__init__.py` | `__version_info__` |
| `CMakeLists.txt` | `project(... VERSION ...)` |
| `include/oehealth/oehealth.h` | `#define` version macros |
| `swig/oehealth.i` | `#define` version macros |

Common commands:

```bash
vrzn get          # Show current version in all tracked locations
vrzn bump patch   # Bump patch version (e.g. 0.1.0 -> 0.1.1)
vrzn bump minor   # Bump minor version (e.g. 0.1.0 -> 0.2.0)
vrzn set 1.0.0    # Set an explicit version everywhere
```

Install vrzn with:

```bash
pip install vrzn
```

## License

MIT
