# Ligand Geometry Plan 1: Allen Table and Matcher Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-21-ligand-geometry-design.md`

**Goal:** Build the first of the spec's two plans: the curated Allen (1987) table with its generator and PDF check, small-molecule selection, the working copy, and the matcher that gives each eligible small-molecule bond its first matching Allen row, with the per-row pattern tests.

**Architecture:** The paper's table is committed as a CSV with curation columns. A committed script generates a C++ table of the usable rows (in matching order) and a test header of their example molecules. In C++, `ligand::small_molecule_residues` applies the spec's residue rule, `ligand::WorkingCopy` copies the small molecules and their four-bond neighbourhood with OpenEye aromaticity, and `ligand::match_allen_rows` returns every eligible bond with the first row whose SMARTS matches it. Plan 2 builds the assessments on these.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem, OEBio), GoogleTest, Python 3.11+ with pytest, ruff and mypy; `pdftotext` and `pdftoppm` (poppler) for the optional PDF check and for curation.

## Global Constraints

- C++17, CMake as configured; new library sources go in `OEHEALTH_SOURCES` in `CMakeLists.txt`, new test files in `tests/cpp/CMakeLists.txt`.
- Private code lives under `src/` in namespace `OEHEALTH::ligand` (`src/ligand/`) or `OEHEALTH::data` (`src/data/`). Nothing in this plan changes the public headers, the SWIG module or the Python package.
- Naming: classes and methods `PascalCase`, free functions and variables `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`.
- Doxygen `///` comments that explain why, not what.
- clang-format and clang-tidy clean for every new or changed C++ file; ruff and mypy clean for every new Python file, and each new script is added to `[tool.ruff] include` and `[tool.mypy] files` in `pyproject.toml`.
- No new dependencies. The PDF check needs `pdftotext` only when it runs.
- The paper's PDF is never committed. The untracked `examples/` directory is never touched or staged.
- Commit messages are plain: a subject line and, where useful, a body. No trailers.
- `src/data/allen_1987_organic_bonds.csv`: the extracted columns (`Bond`, `Substructure`, `d`, `m`, `sigma`, `q_l`, `q_u`, `n`, `Note`) are never edited; UTF-8 without a byte-order mark, LF line endings. Any change to the CSV regenerates `src/data/allen_1987.cpp` and `tests/cpp/allen_1987_examples.h` in the same commit.
- Rows move only within their bond type; bond types keep the paper's order. The CSV's file order is its matching order.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `pyproject.toml`, `src/data/allen_1987_organic_bonds.csv`, `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`, `tests/python/test_allen_table.py`

## Grounding

- `scripts/generate_engh_huber.py:1-14`: generator module docstring with a usage block. `:52-53`: `GeneratorError`. `:257-277`: C++ string quoting and one-row-per-line tables inside `clang-format off`. `:342-385`: `generate` reads the source once as bytes and records its SHA-256; `main` prints `generate_engh_huber: <error>` and writes with `newline="\n"`. The Allen generator follows all of this.
- `tests/python/test_generate_engh_huber.py:26-41`: generator tests run the script as a subprocess on a committed excerpt. `:172-184`: an environment variable that names a missing file is a `pytest.fail`, an unset one a skip. The Allen tests copy both.
- `src/data/engh_huber_2001.h:61-70`: `RowSpan`, the read-only view of a generated table, which Task 2 moves to its own header.
- `src/data/engh_huber_2001.cpp:1-20`: the generated file header (source, SHA-256, reference, command).
- `src/context.cpp:36-86`: the residue table: residues in first-atom order, atoms in molecule order, `is_standard_amino_acid`.
- `src/common.h:14-21`: `trim`, `is_standard_amino_acid`, `trimmed_atom_name`.
- `src/assessments/atom_integrity.cpp:143-153`: empty atom names are left out of the duplicate-name test.
- `src/assessments/clashes.cpp:103`: `atom->IsMetal()`, the metal test the spec names.
- `src/assessments/ramachandran.cpp:6`: `#include <oebio.h>` for OEBio in a private source file. `:62-63`: `OESystem::OEIter<const OEChem::OEAtomBase>` over a const atom's neighbours.
- `src/geometry/measure.h:1-14`: private header layout: guard `OEHEALTH_SRC_<PATH>_H`, project headers, `<oechem.h>`, standard headers, namespace.
- `tests/cpp/test_context.cpp:1-12`: GoogleTest file layout: `<gtest/gtest.h>`, project headers, standard headers, `namespace OEHEALTH::test {` with helpers in an anonymous namespace.
- `tests/cpp/test_helpers.h:15-23`: `read_crambin`, which Task 3's `read_test_molecule` generalizes.
- `tests/cpp/test_reference_data.cpp:1-20`: tests over a generated table.
- `CMakeLists.txt:62-86`: `OEHEALTH_SOURCES`. `tests/cpp/CMakeLists.txt:11-32`: the test executable's file list.
- `pyproject.toml:107-111` and `:133`: ruff `include` and mypy `files`; `:143-145`: the strict-typing override for the generator modules.
- Error handling: invalid input to a script is a `GeneratorError` turned into exit status 1 with a message on stderr (`scripts/generate_engh_huber.py:368-385`). A C++ programming error that tests must catch (an invalid SMARTS in the generated table) throws `std::logic_error`; there is no existing C++ example of `std::logic_error` in the repository.
- Curation of chemistry into SMARTS: none: no existing pattern in the repository.

## How to run things

Run every command from the repository root. `build/debug` is already configured.

- Build: `cmake --build build/debug -j8` (CMake re-runs itself when a `CMakeLists.txt` changes).
- One C++ test group: `./build/debug/tests/cpp/oehealth_tests --gtest_filter='WorkingCopy.*'`. All C++ tests: `ctest --test-dir build/debug --output-on-failure -j8`.
- Python: the interpreter is `$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)`. One file: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py -q`. All: the same with `tests/python`.
- clang-format: `clang-format --dry-run --Werror <files>`.
- clang-tidy: `clang-tidy -p build/debug --quiet --extra-arg=-isysroot --extra-arg="$(xcrun --show-sdk-path)" <.cpp files>`.
- Python lint: `ruff check .`, `ruff format --check scripts tests/python`, `mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`.
- The code in this plan is written to the project's style but not run through the formatters. Before the lint checks, run `clang-format -i` on new or changed C++ files you wrote by hand (never on the generated files: fix the generator instead) and `ruff format` on new Python files.
- Regenerate the Allen files: `python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h`.

`ALLEN_SOURCE` below is a directory outside the repository holding the paper's PDF (`p298700000s1.pdf`), its text layer one file per page (`pg1.txt` to `pg19.txt`, made with `pdftotext -layout -f N -l N`) and the extracted CSV (`allen_1987_organic_bond_lengths.csv`, UTF-8 with a byte-order mark). The controller gives its path when it dispatches a task. The table runs from page S5 to S17; the footnotes (the `Note` column) are Appendix 1 on pages S17 and S18; the ring numbering is Figure 6 on page S4. To see a page as printed: `pdftoppm -png -r 200 -f 7 -l 7 "$ALLEN_SOURCE/p298700000s1.pdf" "$TMPDIR/allen-page"`, then read `$TMPDIR/allen-page-07.png`.

## Design notes beyond the spec

- The CSV's `reviewed` column holds the date of the independent review (`YYYY-MM-DD`), not a name: the repository owner does not record authorship in file content. Independence comes from the plan: rows are written in one task and reviewed in a later task by a different implementer, and the git history shows which commit filled the column. The spec says the column records who checked; this is the one departure, and it changes no numbered decision.
- Generation writes two files: `src/data/allen_1987.cpp` (the library table) and `tests/cpp/allen_1987_examples.h` (example and negative molecules, used only by tests). The spec names only the first; the second keeps test-only SMILES out of the library.
- `RowSpan` moves from `src/data/engh_huber_2001.h` to `src/data/row_span.h` so both tables share it. The generated `engh_huber_2001.cpp` does not change.
- Working copy, made exact: (1) every atom of a small-molecule residue; (2) every atom within four bonds of one; (3) every atom of a ring system with an atom from (1) or (2), followed through ring bonds; (4) every atom bonded to a ring atom of the copy; (5) every hydrogen bonded to an atom of the copy. Step (4) goes beyond the spec's text: an exocyclic double bond (a ring carbonyl) changes aromaticity, so ring substituents must be present for the copy's aromaticity to equal the full molecule's. Ring membership comes from the original molecule's ring flags, which OEChem's readers set; the copy never runs ring perception on the whole molecule. The copy holds element, formal charge, implicit hydrogen count, isotope and bond order, and no coordinates: Plan 2 measures on the original molecule through the copy's maps.
- Repeated atom names are checked within small-molecule residues only. An attachment bond's protein atom is taken as given; the protein checks and `atom_integrity` cover its residue. Empty names, which SDF and SMILES input gives every atom, are never repeats, as in `atom_integrity`.
- `OESubSearch` stops after 1024 matches by default and prints a warning (probed 2026-11-21: a 1200-carbon chain gave 1024 of 2398 matches). The matcher sets no limit (`SetMaxMatches(0)`), and a test covers it.
- `OESubSearch` built from a SMARTS string counts `H` and `X` as totals, implicit plus explicit, so a pattern matches the same atoms with and without explicit hydrogens (probed 2026-11-21 on acetic acid).
- Patterns may use recursive SMARTS (`$(...)`) only in two bounded forms, so the reach rule still holds (see "Curating Allen rows"). The paper's `C*` (an sp3 carbon whose other neighbours are C or H) cannot be written without recursion when hydrogens are implicit.
- Expected counts below for the five fixtures (four PDB entries and one SDF ligand: small-molecule residues, working-copy atoms, eligible bonds) come from a Python probe of the same algorithm on 2026-11-21. A different count from the C++ code is a bug to explain, not a number to re-pin.

Correction (2026-11-24): the note above that repeated atom names are checked within small-molecule residues only is out of date. Since commit 18c0ab9 the working copy leaves out atoms "whose name repeats an earlier atom's name in the same residue (alternate locations the reader kept) ... with their bonds, in every residue the copy reaches, so SMARTS sees only the first-listed alternate's chemistry" (`src/ligand/working_copy.h`). Protein residues the copy reaches are included, so an attachment bond's protein atom is no longer taken as given: a protein atom that repeats a name in its residue is left out. This follows the spec's rule "Within a residue, an atom whose name repeats an earlier atom's name is left out". `WorkingCopy::IsDuplicateName` reports such atoms for the residues the copy reached, not the whole structure, and empty names are still never repeats.

---

## Curating Allen rows

Tasks 7 to 32 follow this section. Read it in full before starting one.

### What a row needs

Each row with `reason = awaiting curation` in your range gets one of:

- `use = yes`, an empty `reason`, a `smarts`, an `example_smiles`, and a `negative_smiles` when the row's description states an exclusion; or
- `use = no` and a `reason` from the list below, with `smarts`, `example_smiles` and `negative_smiles` empty.

Rows already decided by Task 1 (`no mean value: ...`, `bonds to hydrogen are out of scope`) stay as they are.

Reasons for `use = no`, used word for word, with the bracketed part filled in:

- `distinguished by geometry (<the paper's criterion>)`: the row differs from its neighbours only by a geometric condition a graph pattern cannot test, such as planar or pyramidal nitrogen, a torsion range, axial or equatorial position, or a conformation. When the paper gives an overall row for the same environment, that row stays usable.
- `needs more context than two bonds beyond the bond (<what>)`: the description depends on atoms the reach rule does not allow.
- `shadowed by row <N> (<why>)`: no molecule exists for which this row would win, because an earlier row in the bond type matches every bond this row matches and the two cannot be reordered without shadowing the other. Use this only after trying a reorder.
- `not representable as a bond in a molecule graph (<what>)`: for example a distance in a disordered or bridging arrangement.
- `no stated environment: the paper lists CSD reference codes only (<codes>)`: the row has a mean value, but its only description is CSD reference codes, so no pattern can say which bonds the value is for.
- `printed substructure contradicts the bond label (<what>)`: the paper prints a substructure whose atoms or bond cannot be the bond its label names (for example a C≡C or N≡N under a C≡N heading), so no pattern can pin the label and say what the row describes.

Correction (2026-11-22): the owner added the "no stated environment" reason during Task 7, for rows 55 and 64, whose only description is CSD reference codes.

Correction (2026-11-22): the owner decided during Task 9 that a qualifier on atoms the reach rule cannot reach, such as "C,H-subst." on ring atoms more than two bonds from the bond or the `C*` restriction on a carbon two bonds out, does not make a row `no`. Write the qualifier as far as the reach rule allows, leave the farther atoms unconstrained, and list in the task report what was left unchecked. `needs more context than two bonds beyond the bond` stays for rows whose distinguishing environment, the part that separates the row from its neighbours, lies beyond reach.

Correction (2026-11-23): the owner decided during Task 15 that a recursive part on atom 1 or atom 2 may reach two bonds from its own first atom, so that a row whose X may be hydrogen can still check a neighbouring carbon (for example `!$(C-[#6]-F)` for "omitting 1,2-difluorides"). The overall two-bond reach is unchanged.

Correction (2026-11-23): the owner added the "printed substructure contradicts the bond label" reason during Task 19, for rows 381 and 385, whose printed substructures (X-S-C≡C under Csp1≡N(2), X-N+≡N under Csp1≡N(1)) have no bond of their labelled type.

Correction (2026-11-23): the owner decided during Task 25 that rows whose printed substructure is a phosphazene ring P (aromatic P≃N, rows 517, 577, 588, 654, 655 and 691) are written with four-coordinate P (`[PX4]`, with `~` or aromatic bonds to the ring N) although the paper labels that P as P(3): real phosphazene P has four neighbours, and the rows' values match the P(4) rows. This and the next paragraph are the only exceptions to pinning the label's coordination.

Correction (2026-11-24): the owner extended that exception during Task 29: a row labelled P(3) whose printed P is clearly P(V) (a P=S or P=O, or four printed neighbours) is written with four-coordinate P (`[PX4]`), because the real compounds have four neighbours; rows 649 and 653 use it. A printed P(3) that is genuinely three-coordinate keeps `[PX3]`.

### Reading the paper's notation

Pages S3 to S5 define the notation; the main points:

- Bond labels give each atom's element and coordination number, `X(j)-Y(j)`: `N(3)` is three-coordinate nitrogen, so `[#7X3]`. Coordination counts every attached atom, hydrogens included, which is what SMARTS `X` counts.
- Carbon uses hybridization instead: `Csp3` is `[#6X4]`, `Csp1` is `[#6X2]`. `Car` is "aryl carbon in six-membered rings": an aromatic carbon in a six-membered aromatic ring, `[c;$(c1aaaaa1)]` (pyridine carbons are `Car`). `Csp2` is every other three-coordinate carbon, including the aromatic carbons of five-membered rings (furan, thiophene, pyrrole, imidazole), which the OpenEye model marks aromatic: `[#6X3;!$(c1aaaaa1)]`.
- Bond symbols: `-` single (SMARTS `-`, which excludes aromatic bonds), `=` double (`=`), `≡` triple (`#`), `≃` delocalized double or aromatic bond. Write `≃` as `:` when the OpenEye model marks the bond aromatic; when it does not (carboxylate C–O, nitro N–O, delocalized P–O), write `~` and constrain the environment so that every bond of the delocalized group matches whatever Kekulé form the molecule carries.
- `C*` is an sp3 carbon whose bonds other than those written in the formula go to C or H only. Write it as `[CX4;!$(...)]`, where the recursive part rejects one more non-C, non-H neighbour than the formula writes. For `C*-OH` (one written heteroatom neighbour): `[CX4;!$(C(~[!#6;!#1])~[!#6;!#1]):1]-[OX2H1:2]`.
- `C#` is any sp3 carbon: `[CX4]`.
- `X` unqualified is any atom, hydrogen included: count it through the central atom's `X` rather than writing neighbour atoms. `X` qualified, as in "(X = C,H,N,O)", restricts the neighbours: reject the others with a recursive part, as for `C*`.
- Hydrogens written in a formula (`CH2`, `NH`, `OH`) are hydrogen counts: `H2`, `H1`. Never write hydrogen atoms.
- Charges written in the formula (`N+`, `SO4-`) are formal charges in the pattern.
- Ring context ("in cyclohexene", "in β-lactams", "in naphthalene: C1-C2") uses ring closures within the reach rule, or ring primitives (`R`, `r<n>`, `x<n>`). Figure 6 (page S4) numbers the ring atoms.
- The `Note` column points to footnotes in Appendix 1 (pages S17 and S18). Read every footnote your rows cite; some restrict the sample (three- and four-membered rings omitted, for example).
- An extracted `Substructure` sometimes starts with a heading the paper printed on its own line ("in pyridinium cation (N+-H; C,H subst. on C): C2-C3"). The heading applies to the row.

### Pattern rules

The Python tests check every rule that can be checked mechanically.

- Atoms mapped `:1` and `:2` are the bond's two atoms; they are bonded in the pattern; no other atom carries a map number.
- Every atom of the pattern, after each `$(...)` is replaced by `*`, is at most two bonds from atom 1 or atom 2.
- A recursive part `$(...)` sits on an atom at most one bond from atom 1 or atom 2 and contains no further recursion. On atom 1 or atom 2 every atom of the part is within two bonds of its own first atom; on any other atom, within one bond. Either kind may instead be a single ring (every atom in one cycle, such as `c1aaaaa1`).
- Use `X` and `H`, never `D`, and never a hydrogen atom (`[H]`, `[#1]`). `[!#1]` is allowed.
- Pin both bond atoms' element, coordination (`X`) or aromaticity as the bond label gives them, and the bond order. Rows of different bond types then cannot match the same bond.

### Order

Within a bond type, put rows from specific to general so that each usable row wins for its own example. An "(overall)" row goes last in its bond type. When two rows overlap and neither contains the other, order them so that both examples win, or explain in `reason` why one is shadowed. Never move a row to another bond type.

### Examples

- `example_smiles`: the simplest real molecule in which the row should win, with the bond's atoms mapped `:1` and `:2` (bracket atoms keep their written hydrogen count: `C[CH2:1][Cl:2]`). Write it so that OEChem parses it (`OESmilesToMol`).
- `negative_smiles`: required when the description states an exclusion ("Omitting 1,2-dichlorides", "1,2-dinitro omitted", a footnote that omits small rings). A molecule with a mapped bond of the excluded kind, for which this row must not win: `Cl[CH2][CH2:1][Cl:2]` for row 247.

### Checking a row while you work

The C++ test `AllenRows.*` is the authority. To try molecules quickly, save this as `$TMPDIR/which_row.py` (scratch, not committed) and run it from the repository root with the Python from "How to run things": `"$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -I "$TMPDIR/which_row.py" 'C[CH2:1][Cl:2]'`. Add `--explicit-h` to repeat with explicit hydrogens.

```python
import csv
import sys

from openeye import oechem

with open("src/data/allen_1987_organic_bonds.csv", encoding="utf-8", newline="") as handle:
    rows = [row for row in csv.DictReader(handle) if row["use"] == "yes"]
mol = oechem.OEGraphMol()
if not oechem.OESmilesToMol(mol, sys.argv[1]):
    sys.exit("cannot parse the SMILES")
oechem.OEClearAromaticFlags(mol)
oechem.OEAssignAromaticFlags(mol, oechem.OEAroModel_OpenEye)
if "--explicit-h" in sys.argv[2:]:
    oechem.OEAddExplicitHydrogens(mol)
mapped = {atom.GetMapIdx(): atom for atom in mol.GetAtoms() if atom.GetMapIdx() in (1, 2)}
wanted = mapped[1].GetBond(mapped[2]).GetIdx()
for row in rows:
    search = oechem.OESubSearch(row["smarts"])
    search.SetMaxMatches(0)
    for match in search.Match(mol):
        pairs = {pair.pattern.GetMapIdx(): pair.target for pair in match.GetAtoms()}
        bond = pairs[1].GetBond(pairs[2]) if 1 in pairs and 2 in pairs else None
        if bond is not None and bond.GetIdx() == wanted:
            print(row["row"], row["Bond"], row["Substructure"], row["smarts"])
            sys.exit(0)
print("no usable row matches")
```

### Author task steps

1. Read this section, then find your rows in `$ALLEN_SOURCE/pg*.txt` and read them with their footnotes. Render the page image wherever the text layer is garbled.
2. Decide each row in your range, as above.
3. Order the rows of each bond type in your range.
4. Append your range to `CURATED_ROWS` in `tests/python/test_allen_table.py`, for example `CURATED_ROWS: list[range] = [range(1, 99)]`.
5. Regenerate the Allen files.
6. Run `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py tests/python/test_generate_allen_1987.py -q`, then `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='AllenRows.*:AllenMatcher.*:AllenTable.*'`. Expected: all pass.
7. Run `ruff check .` and `clang-format --dry-run --Werror src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h`.
8. Commit the CSV, both generated files and the test file. The commit body gives the number of rows set to `yes` and the number set to `no` for each reason.

### Review task steps

1. Read this section. For every row in your range (both `yes` and `no`), read the paper's text, the page image where the text layer is unclear, and the cited footnotes.
2. For a `yes` row, check that the SMARTS says what the description says: elements, coordination, bond order, hydrogen counts, `C*` and qualified `X` restrictions, charges, ring context, and the footnote's conditions. Try molecules with `which_row.py`, including ones the row should not match. Check the example and, where the description states an exclusion, the negative example. Check the order within each bond type.
3. For a `no` row, check that the reason is true and that no pattern within the rules could express the row.
4. Fix what you find. The commit body lists each change as `row <N>: <change> (<why>)`.
5. Set `reviewed` to today's date (`YYYY-MM-DD`) on every `yes` row in your range.
6. Append your range to `REVIEWED_ROWS` in `tests/python/test_allen_table.py`.
7. Regenerate, run the tests and lint as in author steps 5 to 7, and commit.

---

### Task 1: Commit the extracted table and the PDF check

**Risk tier:** high — the checker attests that the committed values are the paper's values, and every reference length in the ligand checks comes from this file.

**Depends on:** none

**Files:**
- Create: `src/data/allen_1987_organic_bonds.csv`
- Create: `scripts/check_allen_1987.py`
- Create: `tests/python/test_allen_table.py`
- Modify: `pyproject.toml:107-111`, `:133`, `:143-145`

**Interfaces:**
- Produces: the CSV with header `Bond,Substructure,d,m,sigma,q_l,q_u,n,Note,row,smarts,example_smiles,negative_smiles,use,reason,check,image_note,reviewed`; reasons `no mean value: the paper lists CSD reference codes only`, `bonds to hydrogen are out of scope`, `awaiting curation`.
- Produces: `check_allen_1987.tokenize_lines(text: str) -> list[list[str]]`, `check_allen_1987.text_layer_lines(pdf: Path) -> list[list[str]]`, `check_allen_1987.find_values(wanted: list[str], lines: list[list[str]], start: int) -> int | None`, `check_allen_1987.check_rows(rows: list[dict[str, str]], lines: list[list[str]]) -> CheckReport` with fields `matched: int`, `attested: int`, `failures: list[str]`.
- Produces: `CURATED_ROWS` and `REVIEWED_ROWS` in `tests/python/test_allen_table.py`, which Tasks 7 to 32 extend.

**Mirror:** `scripts/generate_engh_huber.py:1-14` and `:368-385` for the script shape; `tests/python/test_generate_engh_huber.py:172-184` for the environment-variable test.

- [ ] **Step 1: Write the failing tests**

Create `tests/python/test_allen_table.py`:

```python
"""Tests of the curated Allen (1987) table and of scripts/check_allen_1987.py."""

from __future__ import annotations

import csv
import importlib.util
import os
import re
import sys
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "src" / "data" / "allen_1987_organic_bonds.csv"
CHECKER = ROOT / "scripts" / "check_allen_1987.py"

EXTRACTED_FIELDS = ["Bond", "Substructure", "d", "m", "sigma", "q_l", "q_u", "n", "Note"]
CURATION_FIELDS = [
    "row", "smarts", "example_smiles", "negative_smiles", "use", "reason", "check",
    "image_note", "reviewed",
]  # fmt: skip
VALUE_FIELDS = ("d", "m", "sigma", "q_l", "q_u", "n")
NO_VALUES_REASON = "no mean value: the paper lists CSD reference codes only"
HYDROGEN_REASON = "bonds to hydrogen are out of scope"
PENDING_REASON = "awaiting curation"
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")

# Original row numbers whose rows have been written (CURATED_ROWS) and reviewed
# (REVIEWED_ROWS). Each curation task appends its range.
CURATED_ROWS: list[range] = []
REVIEWED_ROWS: list[range] = []


def load_rows() -> list[dict[str, str]]:
    """Read the curated table."""
    with TABLE.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def in_ranges(row: dict[str, str], ranges: list[range]) -> bool:
    """Return whether a row's original number lies in any of the ranges."""
    number = int(row["row"])
    return any(number in span for span in ranges)


def load_checker() -> ModuleType:
    """Import scripts/check_allen_1987.py as a module."""
    spec = importlib.util.spec_from_file_location("check_allen_1987", CHECKER)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    # dataclasses look up their module by name while the class is created.
    sys.modules["check_allen_1987"] = module
    spec.loader.exec_module(module)
    return module


def is_hydrogen_bond(label: str) -> bool:
    """Return whether a bond label such as "Csp3-H" or "H-N(4)" has a hydrogen atom."""
    atoms = re.split(r"[-=≡≃]", re.sub(r"\([0-9n]\)|\+", "", label))
    return "H" in atoms


def test_header_keeps_the_extracted_columns_first() -> None:
    with TABLE.open(encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle))
    assert header == EXTRACTED_FIELDS + CURATION_FIELDS


def test_file_is_utf8_without_bom_with_lf_endings() -> None:
    raw = TABLE.read_bytes()
    assert not raw.startswith(b"\xef\xbb\xbf")
    assert b"\r\n" not in raw
    raw.decode("utf-8")


def test_row_numbers_are_the_extracted_positions() -> None:
    assert sorted(int(row["row"]) for row in load_rows()) == list(range(1, 743))


def test_rows_move_only_within_their_bond_type() -> None:
    rows = load_rows()
    labels = [row["Bond"] for row in rows]
    groups = [label for i, label in enumerate(labels) if i == 0 or labels[i - 1] != label]
    assert len(groups) == len(set(groups)), "a bond type's rows are not contiguous"
    numbers: dict[str, list[int]] = {}
    for row in rows:
        numbers.setdefault(row["Bond"], []).append(int(row["row"]))
    assert groups == sorted(groups, key=lambda label: min(numbers[label]))
    for label, found in numbers.items():
        ordered = sorted(found)
        assert ordered == list(range(ordered[0], ordered[-1] + 1)), label


def test_use_and_reason_agree() -> None:
    for row in load_rows():
        assert row["use"] in ("yes", "no"), row["row"]
        if row["use"] == "no":
            assert row["reason"].strip(), row["row"]
            filled = row["smarts"] or row["example_smiles"] or row["negative_smiles"]
            assert not filled, row["row"]
        else:
            assert row["reason"] == "", row["row"]
            assert row["smarts"] and row["example_smiles"], row["row"]


def test_rows_without_values_are_not_used() -> None:
    for row in load_rows():
        if not row["d"]:
            assert all(not row[name] for name in VALUE_FIELDS), row["row"]
            assert (row["use"], row["reason"]) == ("no", NO_VALUES_REASON), row["row"]


def test_bonds_to_hydrogen_are_not_used() -> None:
    hydrogen_rows = [row for row in load_rows() if is_hydrogen_bond(row["Bond"])]
    assert len(hydrogen_rows) == 15
    for row in hydrogen_rows:
        assert row["use"] == "no", row["row"]
        assert row["reason"] in (HYDROGEN_REASON, NO_VALUES_REASON), row["row"]


def test_rows_with_values_record_how_they_were_checked() -> None:
    for row in load_rows():
        if not row["d"]:
            assert (row["check"], row["image_note"]) == ("", ""), row["row"]
        elif row["check"] == "image":
            assert row["image_note"].strip(), row["row"]
        else:
            assert (row["check"], row["image_note"]) == ("text", ""), row["row"]


def test_text_layer_and_image_counts() -> None:
    checks = [row["check"] for row in load_rows() if row["d"]]
    assert (checks.count("text"), checks.count("image")) == (672, 13)


def test_curated_rows_are_decided() -> None:
    for row in load_rows():
        if in_ranges(row, CURATED_ROWS):
            assert row["reason"] != PENDING_REASON, row["row"]


def test_reviewed_rows_carry_a_review_date() -> None:
    for row in load_rows():
        if in_ranges(row, REVIEWED_ROWS):
            assert in_ranges(row, CURATED_ROWS), row["row"]
            if row["use"] == "yes":
                assert DATE.match(row["reviewed"]), row["row"]
        else:
            assert row["reviewed"] == "", row["row"]


SAMPLE_LINE = "   Csp3-Cl   C-CH2-CI       1.790   1.790   0.0 07   1.783   1.795      13     4"


def sample_row(**changes: str) -> dict[str, str]:
    """Return row 247 as the checker sees it, with some fields replaced."""
    row = {
        "row": "247", "Bond": "Csp3-Cl", "Substructure": "C-CH2-Cl", "d": "1.790",
        "m": "1.790", "sigma": "0.007", "q_l": "1.783", "q_u": "1.795", "n": "13",
        "check": "text", "image_note": "",
    }  # fmt: skip
    row.update(changes)
    return row


def test_checker_joins_numbers_split_by_a_space() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row()], checker.tokenize_lines(SAMPLE_LINE))
    assert (report.matched, report.attested, report.failures) == (1, 0, [])


def test_checker_reports_a_text_row_it_cannot_find() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(sigma="0.008")], checker.tokenize_lines(SAMPLE_LINE))
    assert report.matched == 0
    assert len(report.failures) == 1
    assert "row 247" in report.failures[0]


def test_checker_accepts_an_image_row_with_a_matching_note() -> None:
    checker = load_checker()
    row = sample_row(
        sigma="0.008", check="image", image_note="S9: 1.790 1.790 0.008 1.783 1.795 13"
    )
    report = checker.check_rows([row], checker.tokenize_lines(SAMPLE_LINE))
    assert (report.matched, report.attested, report.failures) == (0, 1, [])


def test_checker_rejects_an_image_row_without_a_note() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(check="image")], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1
    assert "image_note" in report.failures[0]


def test_checker_rejects_an_image_note_with_other_numbers() -> None:
    checker = load_checker()
    row = sample_row(check="image", image_note="S9: 1.790 1.790 0.009 1.783 1.795 13")
    report = checker.check_rows([row], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1
    assert "differ" in report.failures[0]


def test_checker_rejects_an_unknown_check_value() -> None:
    checker = load_checker()
    report = checker.check_rows([sample_row(check="")], checker.tokenize_lines(SAMPLE_LINE))
    assert len(report.failures) == 1


def test_checker_skips_rows_without_values() -> None:
    checker = load_checker()
    empty = {name: "" for name in VALUE_FIELDS}
    report = checker.check_rows([sample_row(check="", **empty)], checker.tokenize_lines(""))
    assert (report.matched, report.attested, report.failures) == (0, 0, [])


# A made-up second row and its text-layer line, for the ordering tests.
NEXT_LINE = "   Csp3-Cl   (test row)     1.767   1.768   0.020   1.755   1.778      25"
NEXT_VALUES = {"d": "1.767", "m": "1.768", "sigma": "0.020", "q_l": "1.755", "q_u": "1.778",
               "n": "25"}  # fmt: skip


def test_checker_takes_rows_in_original_order() -> None:
    checker = load_checker()
    lines = checker.tokenize_lines(SAMPLE_LINE + "\n" + NEXT_LINE)
    rows = [sample_row(row="248", **NEXT_VALUES), sample_row()]  # file order differs
    report = checker.check_rows(rows, lines)
    assert (report.matched, report.failures) == (2, [])


def test_checker_rejects_a_row_carrying_another_rows_values() -> None:
    checker = load_checker()
    lines = checker.tokenize_lines(SAMPLE_LINE + "\n" + NEXT_LINE)
    rows = [sample_row(**NEXT_VALUES), sample_row(row="248", **NEXT_VALUES)]
    report = checker.check_rows(rows, lines)
    assert report.matched == 1
    assert len(report.failures) == 1
    assert "row 248" in report.failures[0]


def find_pdf() -> Path | None:
    """Return the paper's PDF named by OEHEALTH_ALLEN_PDF, or None when it is unset."""
    override = os.environ.get("OEHEALTH_ALLEN_PDF")
    if not override:
        return None
    path = Path(override)
    # An explicit setting that is wrong is a configuration error, not a reason to skip.
    if not path.is_file():
        pytest.fail(f"OEHEALTH_ALLEN_PDF names a missing file: {path}")
    return path


def test_unset_pdf_variable_means_no_check(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("OEHEALTH_ALLEN_PDF", raising=False)
    assert find_pdf() is None


def test_missing_pdf_is_an_error(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("OEHEALTH_ALLEN_PDF", str(tmp_path / "missing.pdf"))
    with pytest.raises(pytest.fail.Exception):
        find_pdf()


def test_committed_table_matches_the_pdf() -> None:
    pdf = find_pdf()
    if pdf is None:
        pytest.skip("set OEHEALTH_ALLEN_PDF to the paper's PDF to check the table against it")
    checker = load_checker()
    report = checker.check_rows(load_rows(), checker.text_layer_lines(pdf))
    assert report.failures == []
    assert (report.matched, report.attested) == (672, 13)
```

- [ ] **Step 2: Run the tests to see them fail**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py -q`
Expected: errors and failures: the CSV and the checker do not exist.

- [ ] **Step 3: Write the checker**

Create `scripts/check_allen_1987.py`:

```python
"""Check the curated Allen (1987) table against the paper's PDF.

Compares the six numbers (d, m, sigma, q_l, q_u, n) of every row that carries
values with the PDF's text layer, read with ``pdftotext -layout``. The text
layer splits some numbers with a single space ("0.01 1" for 0.011), so a space
between digits is removed before comparing. Rows are taken in the paper's
order (the ``row`` column) and each text row must be found on a later line
than the text row before it, so one row's numbers cannot confirm another row.
A row the text layer cannot confirm must be marked ``check = image`` with an
``image_note`` of the form ``S<page>: d m sigma q_l q_u n``, copied from the
printed page.

Usage::

    python3 scripts/check_allen_1987.py src/data/allen_1987_organic_bonds.csv paper.pdf
"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

VALUE_FIELDS = ("d", "m", "sigma", "q_l", "q_u", "n")
SPLIT_NUMBER = re.compile(r"(?<=[\d.]) (?=\d)")
IMAGE_NOTE = re.compile(r"^S(\d{1,2}): (\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$")


@dataclass
class CheckReport:
    """The outcome of checking the table against the PDF."""

    matched: int = 0
    attested: int = 0
    failures: list[str] = field(default_factory=list)


def read_rows(path: Path) -> list[dict[str, str]]:
    """Read the curated table."""
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def tokenize_lines(text: str) -> list[list[str]]:
    """Split text-layer lines into tokens, rejoining numbers split by one space."""
    return [SPLIT_NUMBER.sub("", line).split() for line in text.splitlines()]


def text_layer_lines(pdf: Path) -> list[list[str]]:
    """Return the tokenized text layer of a PDF."""
    result = subprocess.run(
        ["pdftotext", "-layout", str(pdf), "-"], capture_output=True, text=True, check=True
    )
    return tokenize_lines(result.stdout)


def find_values(wanted: list[str], lines: list[list[str]], start: int) -> int | None:
    """Return the first line at or after ``start`` holding the values as consecutive tokens."""
    width = len(wanted)
    for index in range(start, len(lines)):
        tokens = lines[index]
        if any(tokens[i : i + width] == wanted for i in range(len(tokens) - width + 1)):
            return index
    return None


def check_rows(rows: list[dict[str, str]], lines: list[list[str]]) -> CheckReport:
    """Check every row that carries values against the tokenized text layer.

    Rows are checked in original order whatever the file order, because
    curation reorders rows within a bond type.
    """
    report = CheckReport()
    cursor = 0
    for row in sorted(rows, key=lambda r: int(r["row"])):
        if not row["d"]:
            continue
        label = f"row {row['row']} ({row['Bond']}: {row['Substructure']})"
        wanted = [row[name] for name in VALUE_FIELDS]
        if row["check"] == "text":
            found = find_values(wanted, lines, cursor)
            if found is None:
                report.failures.append(
                    f"{label}: marked text but not found in the text layer after the previous row"
                )
            else:
                report.matched += 1
                cursor = found + 1
        elif row["check"] == "image":
            note = IMAGE_NOTE.match(row["image_note"])
            if note is None:
                report.failures.append(f"{label}: marked image but image_note is malformed")
            elif list(note.groups()[1:]) != wanted:
                report.failures.append(f"{label}: image_note numbers differ from the row's values")
            else:
                report.attested += 1
        else:
            report.failures.append(f"{label}: check is {row['check']!r}; expected text or image")
    return report


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Check the curated Allen (1987) table against the paper's PDF."
    )
    parser.add_argument("table", type=Path, help="path to allen_1987_organic_bonds.csv")
    parser.add_argument("pdf", type=Path, help="path to the paper's PDF")
    args = parser.parse_args(argv)
    if not args.pdf.is_file():
        print(f"check_allen_1987: no such PDF: {args.pdf}", file=sys.stderr)
        return 1
    try:
        lines = text_layer_lines(args.pdf)
    except (OSError, subprocess.CalledProcessError) as error:
        print(f"check_allen_1987: pdftotext failed: {error}", file=sys.stderr)
        return 1
    report = check_rows(read_rows(args.table), lines)
    for failure in report.failures:
        print(failure, file=sys.stderr)
    print(f"{report.matched} rows matched in the text layer; {report.attested} attested by image")
    return 1 if report.failures else 0


if __name__ == "__main__":
    sys.exit(main())
```

- [ ] **Step 4: Import the extracted CSV**

Run this once from the repository root (it is not committed). It writes the CSV with the curation columns, decides the rows without values and the bonds to hydrogen, and marks each row with values `text` or `image` from the text layer.

```bash
python3 - "$ALLEN_SOURCE" <<'EOF'
import csv
import importlib.util
import re
import sys
from pathlib import Path

source = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location("check_allen_1987", "scripts/check_allen_1987.py")
checker = importlib.util.module_from_spec(spec)
sys.modules["check_allen_1987"] = checker
spec.loader.exec_module(checker)
lines = checker.text_layer_lines(source / "p298700000s1.pdf")

with (source / "allen_1987_organic_bond_lengths.csv").open(encoding="utf-8-sig", newline="") as handle:
    extracted = list(csv.DictReader(handle))
assert len(extracted) == 742

curation = ["row", "smarts", "example_smiles", "negative_smiles", "use", "reason", "check",
            "image_note", "reviewed"]
rows = []
cursor = 0
for number, row in enumerate(extracted, start=1):
    atoms = re.split(r"[-=≡≃]", re.sub(r"\([0-9n]\)|\+", "", row["Bond"]))
    out = dict(row)
    out.update({name: "" for name in curation})
    out["row"] = str(number)
    out["use"] = "no"
    if not row["d"]:
        out["reason"] = "no mean value: the paper lists CSD reference codes only"
    elif "H" in atoms:
        out["reason"] = "bonds to hydrogen are out of scope"
    else:
        out["reason"] = "awaiting curation"
    if row["d"]:
        wanted = [row[name] for name in checker.VALUE_FIELDS]
        found = checker.find_values(wanted, lines, cursor)
        out["check"] = "text" if found is not None else "image"
        if found is not None:
            cursor = found + 1
    rows.append(out)

with open("src/data/allen_1987_organic_bonds.csv", "w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(extracted[0].keys()) + curation,
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print("text", sum(r["check"] == "text" for r in rows), "image", sum(r["check"] == "image" for r in rows))
EOF
```

Expected output: `text 672 image 13`. Any other count means the text layer or the extraction differs from what the spec records: stop and report it.

- [ ] **Step 5: Attest the 13 image rows**

List them with `grep ',image,' src/data/allen_1987_organic_bonds.csv`. They are rows 107, 109, 118, 119, 124, 129, 130, 133, 279, 312, 325, 457 and 693. For each, find its page by searching `$ALLEN_SOURCE/pg*.txt` for the substructure, render the page with `pdftoppm` (see "How to run things"), read the printed numbers, and set `image_note` to `S<page>: d m sigma q_l q_u n` as printed (for row 107: `S7: 1.506 1.505 0.016 1.495 1.516 391`). If the printed numbers differ from the CSV's values, the extraction is wrong: do not edit the extracted columns; stop and report the row.

- [ ] **Step 6: Add the scripts to the lint configuration**

In `pyproject.toml`, add `"scripts/check_allen_1987.py",` to `[tool.ruff] include` after `"scripts/generate_engh_huber.py",`; set `[tool.mypy] files` to `["python/oehealth", "scripts/generate_engh_huber.py", "scripts/check_allen_1987.py", "tests/python"]`; and set the override's module list to `["generate_engh_huber", "test_generate_engh_huber", "check_allen_1987", "test_allen_table"]`.

- [ ] **Step 7: Run the tests**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py -q`
Expected: all pass, `test_committed_table_matches_the_pdf` skipped.

Run: `OEHEALTH_ALLEN_PDF="$ALLEN_SOURCE/p298700000s1.pdf" PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py -q -k pdf`
Expected: all pass, none skipped.

Run: `python3 scripts/check_allen_1987.py src/data/allen_1987_organic_bonds.csv "$ALLEN_SOURCE/p298700000s1.pdf"`
Expected: `672 rows matched in the text layer; 13 attested by image`, exit status 0.

- [ ] **Step 8: Lint**

Run: `ruff check . && ruff format --check scripts tests/python && mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`
Expected: clean.

- [ ] **Step 9: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv scripts/check_allen_1987.py tests/python/test_allen_table.py pyproject.toml
git commit -m "Add the extracted Allen (1987) bond table and its PDF check"
```

---

### Task 2: Generate the C++ table and the example header

**Risk tier:** high — a new script whose generated table every ligand bond reference comes from.

**Depends on:** Task 1

**Files:**
- Create: `scripts/generate_allen_1987.py`
- Create: `src/data/row_span.h`
- Modify: `src/data/engh_huber_2001.h:4`, `:61-70`
- Create: `src/data/allen_1987.h`
- Create (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Create: `tests/data/allen_1987_excerpt.csv`
- Create: `tests/python/test_generate_allen_1987.py`
- Create: `tests/cpp/test_allen_table.cpp`
- Modify: `CMakeLists.txt:78`, `tests/cpp/CMakeLists.txt:11-32`, `pyproject.toml`

**Interfaces:**
- Consumes: the CSV and its header from Task 1.
- Produces: `data::RowSpan<Row>` in `src/data/row_span.h`; `struct data::AllenRow { int row; const char* bond; const char* substructure; const char* smarts; double d; double sigma; int n; }` and `data::RowSpan<data::AllenRow> data::allen_rows()` in `src/data/allen_1987.h`; `struct test::AllenExample { int row; const char* example_smiles; const char* negative_smiles; }` and `test::ALLEN_EXAMPLES` (a `std::array`) in `tests/cpp/allen_1987_examples.h`.

**Mirror:** `scripts/generate_engh_huber.py:257-385` and `tests/python/test_generate_engh_huber.py:26-41`.

- [ ] **Step 1: Write the excerpt fixture**

Create `tests/data/allen_1987_excerpt.csv` with exactly this content (LF endings, no byte-order mark):

```text
Bond,Substructure,d,m,sigma,q_l,q_u,n,Note,row,smarts,example_smiles,negative_smiles,use,reason,check,image_note,reviewed
As-B,"see CUDLOC (2.065), CUDLUI (2.041)",,,,,,,,2,,,,no,no mean value: the paper lists CSD reference codes only,,,
Csp3-Csp2,C*-C=C (endocyclic): in cyclohexene,1.506,1.505,0.016,1.495,1.516,391,,107,[CX4;R:1]-[CX3;R:2]=[CX3;R],[CH2:1]1CCCC=[CH:2]1,,yes,,image,S7: 1.506 1.505 0.016 1.495 1.516 391,2026-11-21
Car≃Car,"in phenyl rings with C*,H subst. only: C≃C (overall)",1.384,1.384,0.013,1.375,1.391,3264,,221,[c:1]:[c:2],[cH:1]1[cH:2]cccc1,,yes,,text,,2026-11-21
Csp3-Cl,"Omitting 1,2-dichlorides: C-CH2-Cl",1.790,1.790,0.007,1.783,1.795,13,4,247,[CH2X4:1](-[#6;!$(C-Cl)])-[Cl:2],C[CH2:1][Cl:2],Cl[CH2][CH2:1][Cl:2],yes,,text,,2026-11-21
Csp3-H,C-C-H3 (methyl),1.059,1.061,0.030,1.039,1.083,83,21,277,,,,no,bonds to hydrogen are out of scope,text,,
```

- [ ] **Step 2: Write the failing generator tests**

Create `tests/python/test_generate_allen_1987.py`:

```python
"""Tests for scripts/generate_allen_1987.py, run on a committed excerpt."""

from __future__ import annotations

import csv
import hashlib
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_allen_1987.py"
EXCERPT = ROOT / "tests" / "data" / "allen_1987_excerpt.csv"
TABLE_CSV = ROOT / "src" / "data" / "allen_1987_organic_bonds.csv"
COMMITTED_TABLE = ROOT / "src" / "data" / "allen_1987.cpp"
COMMITTED_EXAMPLES = ROOT / "tests" / "cpp" / "allen_1987_examples.h"


Run = tuple[subprocess.CompletedProcess[str], Path, Path]


def run_generator(source: Path, tmp_path: Path) -> Run:
    """Run the generator as a separate process, as a developer would."""
    table = tmp_path / "allen_1987.cpp"
    examples = tmp_path / "allen_1987_examples.h"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(source), str(table), str(examples)],
        capture_output=True,
        text=True,
        check=False,
    )
    return result, table, examples


def generate_excerpt(tmp_path: Path) -> tuple[str, str]:
    """Generate both outputs from the excerpt and return their text."""
    result, table, examples = run_generator(EXCERPT, tmp_path)
    assert result.returncode == 0, result.stderr
    return table.read_text(encoding="utf-8"), examples.read_text(encoding="utf-8")


def edited_excerpt(tmp_path: Path, edit: Callable[[list[dict[str, str]]], None]) -> Path:
    """Write a copy of the excerpt after an edit to its rows."""
    with EXCERPT.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    edit(rows)
    source = tmp_path / "edited.csv"
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return source


def expect_error(tmp_path: Path, source: Path, message: str) -> None:
    """Run the generator and expect exit status 1, the message, and no output files."""
    result, table, examples = run_generator(source, tmp_path)
    assert result.returncode == 1
    assert message in result.stderr
    assert not table.exists()
    assert not examples.exists()


def test_emits_usable_rows_in_file_order(tmp_path: Path) -> None:
    table, _ = generate_excerpt(tmp_path)
    assert "constexpr std::array<AllenRow, 3> ALLEN_ROWS{{" in table
    assert table.index("{107, ") < table.index("{221, ") < table.index("{247, ")
    assert "{2, " not in table
    assert "{277, " not in table


def test_escapes_non_ascii_text_as_octal(tmp_path: Path) -> None:
    table, _ = generate_excerpt(tmp_path)
    expected = (
        r'{221, "Car\342\211\203Car", "in phenyl rings with C*,H subst. only: '
        r'C\342\211\203C (overall)", "[c:1]:[c:2]", 1.384, 0.013, 3264},'
    )
    assert expected in table


def test_writes_the_examples_header(tmp_path: Path) -> None:
    _, examples = generate_excerpt(tmp_path)
    assert "inline constexpr std::array<AllenExample, 3> ALLEN_EXAMPLES{{" in examples
    assert '{247, "C[CH2:1][Cl:2]", "Cl[CH2][CH2:1][Cl:2]"},' in examples
    assert '{221, "[cH:1]1[cH:2]cccc1", ""},' in examples


def test_records_source_checksum_and_reference(tmp_path: Path) -> None:
    table, examples = generate_excerpt(tmp_path)
    digest = hashlib.sha256(EXCERPT.read_bytes()).hexdigest()
    assert f"// Source SHA-256: {digest}\n" in table
    assert f"// Source SHA-256: {digest}\n" in examples
    assert "// Source: allen_1987_excerpt.csv\n" in table
    assert "doi:10.1039/P298700000S1" in table


def test_table_without_usable_rows_is_empty(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows.__setitem__(slice(None), rows[:1]))
    result, table, examples = run_generator(source, tmp_path)
    assert result.returncode == 0, result.stderr
    assert "constexpr std::array<AllenRow, 0> ALLEN_ROWS{};" in table.read_text(encoding="utf-8")
    assert "inline constexpr std::array<AllenExample, 0> ALLEN_EXAMPLES{};" in examples.read_text(
        encoding="utf-8"
    )


def test_byte_order_mark_is_an_error(tmp_path: Path) -> None:
    source = tmp_path / "bom.csv"
    source.write_bytes(b"\xef\xbb\xbf" + EXCERPT.read_bytes())
    expect_error(tmp_path, source, "byte-order mark")


def test_unexpected_header_is_an_error(tmp_path: Path) -> None:
    source = tmp_path / "header.csv"
    source.write_text(
        EXCERPT.read_text(encoding="utf-8").replace(",reviewed\n", "\n", 1), encoding="utf-8"
    )
    expect_error(tmp_path, source, "unexpected header")


def test_unused_row_without_reason_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[0].update(reason=""))
    expect_error(tmp_path, source, "reason is empty")


def test_unknown_use_value_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(use="maybe"))
    expect_error(tmp_path, source, "use must be yes or no")


def test_usable_row_without_smarts_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(smarts=""))
    expect_error(tmp_path, source, "smarts is empty")


def test_repeated_row_number_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[2].update(row="107"))
    expect_error(tmp_path, source, "appears twice")


def test_non_positive_sigma_is_an_error(tmp_path: Path) -> None:
    source = edited_excerpt(tmp_path, lambda rows: rows[1].update(sigma="0"))
    expect_error(tmp_path, source, "sigma must be positive")


def test_committed_outputs_reproduce_from_the_committed_csv(tmp_path: Path) -> None:
    result, table, examples = run_generator(TABLE_CSV, tmp_path)
    assert result.returncode == 0, result.stderr
    assert table.read_bytes() == COMMITTED_TABLE.read_bytes()
    assert examples.read_bytes() == COMMITTED_EXAMPLES.read_bytes()
```

- [ ] **Step 3: Run the tests to see them fail**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_generate_allen_1987.py -q`
Expected: every test fails; the script does not exist.

- [ ] **Step 4: Write the generator**

Create `scripts/generate_allen_1987.py`:

```python
"""Generate the Allen et al. (1987) bond-length table from the curated CSV.

The input is ``src/data/allen_1987_organic_bonds.csv``: the paper's table as
extracted from the PDF, plus curation columns. The outputs are a C++ source
file holding the rows with ``use = yes`` in file order, which is the order the
matcher tries them, and a test header holding each of those rows' example
molecules.

Usage::

    python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv \\
        src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h

Both outputs are already clang-format clean; the tables are kept one row per
line inside ``clang-format off`` regions.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
from dataclasses import dataclass
from pathlib import Path

EXTRACTED_FIELDS = ("Bond", "Substructure", "d", "m", "sigma", "q_l", "q_u", "n", "Note")
CURATION_FIELDS = (
    "row", "smarts", "example_smiles", "negative_smiles", "use", "reason", "check",
    "image_note", "reviewed",
)  # fmt: skip
FIELDS = EXTRACTED_FIELDS + CURATION_FIELDS

REFERENCE = [
    "// Reference: Allen, F.H., Kennard, O., Watson, D.G., Brammer, L., Orpen, A.G.",
    "// & Taylor, R. (1987). Tables of bond lengths determined by X-ray and neutron",
    "// diffraction. Part 1. Bond lengths in organic compounds. J. Chem. Soc.,",
    "// Perkin Trans. 2, S1-S19. doi:10.1039/P298700000S1",
]


class GeneratorError(Exception):
    """Raised when the CSV cannot be converted faithfully."""


@dataclass(frozen=True)
class UsableRow:
    """A row with ``use = yes``, holding the fields the generated files need."""

    row: int
    bond: str
    substructure: str
    smarts: str
    d: str
    sigma: str
    n: str
    example_smiles: str
    negative_smiles: str


def c_string(text: str) -> str:
    """Return a C++ string literal for UTF-8 text.

    Bytes outside printable ASCII become three-digit octal escapes. A hex escape
    would run on into a following hex digit ("\\xe2\\x89\\x83C" reads as 0x83C),
    while an octal escape always stops after three digits.
    """
    parts = ['"']
    for byte in text.encode("utf-8"):
        if byte in (0x22, 0x5C):
            parts.append("\\" + chr(byte))
        elif 0x20 <= byte < 0x7F:
            parts.append(chr(byte))
        else:
            parts.append(f"\\{byte:03o}")
    parts.append('"')
    return "".join(parts)


def check_positive(text: str, what: str, label: str) -> None:
    """Fail unless text is a positive number."""
    try:
        value = float(text)
    except ValueError:
        raise GeneratorError(f"{label}: {what} {text!r} is not a number") from None
    if not value > 0:
        raise GeneratorError(f"{label}: {what} must be positive, got {text!r}")


def read_rows(text: str) -> list[dict[str, str]]:
    """Parse the CSV text and check its header."""
    if text.startswith("\ufeff"):
        raise GeneratorError("the CSV starts with a byte-order mark; save it as UTF-8 without one")
    reader = csv.DictReader(io.StringIO(text, newline=""))
    if tuple(reader.fieldnames or ()) != FIELDS:
        raise GeneratorError(f"unexpected header {reader.fieldnames}; expected {list(FIELDS)}")
    return list(reader)


def usable_rows(rows: list[dict[str, str]]) -> list[UsableRow]:
    """Check every row and return the usable ones in file order."""
    seen: set[int] = set()
    usable: list[UsableRow] = []
    for line, row in enumerate(rows, start=2):
        label = f"line {line} (row {row['row']!r}, {row['Bond']})"
        try:
            number = int(row["row"])
        except ValueError:
            raise GeneratorError(f"{label}: row must be an integer") from None
        if number in seen:
            raise GeneratorError(f"{label}: row {number} appears twice")
        seen.add(number)
        if row["use"] == "no":
            if not row["reason"].strip():
                raise GeneratorError(f"{label}: use is no but reason is empty")
            continue
        if row["use"] != "yes":
            raise GeneratorError(f"{label}: use must be yes or no, got {row['use']!r}")
        for name in ("smarts", "example_smiles"):
            if not row[name].strip():
                raise GeneratorError(f"{label}: use is yes but {name} is empty")
        check_positive(row["d"], "d", label)
        check_positive(row["sigma"], "sigma", label)
        if not row["n"].isdigit() or int(row["n"]) < 1:
            raise GeneratorError(f"{label}: n must be a positive integer, got {row['n']!r}")
        usable.append(
            UsableRow(
                row=number,
                bond=row["Bond"],
                substructure=row["Substructure"],
                smarts=row["smarts"],
                d=row["d"],
                sigma=row["sigma"],
                n=row["n"],
                example_smiles=row["example_smiles"],
                negative_smiles=row["negative_smiles"],
            )
        )
    return usable


def emit_array(declaration: str, type_name: str, name: str, entries: list[str]) -> list[str]:
    """Emit one ``std::array`` definition, one row per line."""
    if not entries:
        return [f"{declaration} std::array<{type_name}, 0> {name}{{}};", ""]
    # clang-format would pack several rows onto each line, which makes the
    # table hard to compare with the CSV.
    opening = f"{declaration} std::array<{type_name}, {len(entries)}> {name}{{{{"
    lines = ["// clang-format off", opening]
    lines.extend(f"    {entry}," for entry in entries)
    lines += ["}};", "// clang-format on", ""]
    return lines


def render_table(rows: list[UsableRow], source_name: str, source_sha256: str) -> str:
    """Render src/data/allen_1987.cpp."""
    entries = [
        f"{{{r.row}, {c_string(r.bond)}, {c_string(r.substructure)}, {c_string(r.smarts)}, "
        f"{r.d}, {r.sigma}, {r.n}}}"
        for r in rows
    ]
    lines = [
        "// Allen et al. (1987) mean bond lengths in organic compounds: the usable rows",
        "// of the curated table, in matching order.",
        "//",
        "// Generated by scripts/generate_allen_1987.py. Do not edit by hand.",
        "//",
        f"// Source: {source_name}",
        f"// Source SHA-256: {source_sha256}",
        *REFERENCE,
        "// Command (one line, from the repository root):",
        "//   python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv",
        "//   src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h",
        "",
        '#include "data/allen_1987.h"',
        "",
        "#include <array>",
        "",
        "namespace OEHEALTH::data {",
        "namespace {",
        "",
        *emit_array("constexpr", "AllenRow", "ALLEN_ROWS", entries),
        "} // namespace",
        "",
        "RowSpan<AllenRow> allen_rows() { return {ALLEN_ROWS.data(), ALLEN_ROWS.size()}; }",
        "",
        "} // namespace OEHEALTH::data",
        "",
    ]
    return "\n".join(lines)


def render_examples(rows: list[UsableRow], source_sha256: str) -> str:
    """Render tests/cpp/allen_1987_examples.h."""
    entries = [
        f"{{{r.row}, {c_string(r.example_smiles)}, {c_string(r.negative_smiles)}}}" for r in rows
    ]
    lines = [
        "// Example molecules for the usable Allen et al. (1987) rows, for tests only.",
        "//",
        "// Generated by scripts/generate_allen_1987.py. Do not edit by hand.",
        f"// Source SHA-256: {source_sha256}",
        "",
        "#ifndef OEHEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "#define OEHEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "",
        "#include <array>",
        "",
        "namespace OEHEALTH::test {",
        "",
        "/// \\brief The example molecules of one usable row, in the table's order.",
        "///",
        "/// Atoms mapped 1 and 2 are the bond. The row must win for the example's",
        "/// bond and must not win for the negative example's bond. negative_smiles",
        "/// is empty when the row states no exclusion.",
        "struct AllenExample {",
        "    int row;",
        "    const char* example_smiles;",
        "    const char* negative_smiles;",
        "};",
        "",
        *emit_array("inline constexpr", "AllenExample", "ALLEN_EXAMPLES", entries),
        "} // namespace OEHEALTH::test",
        "",
        "#endif // OEHEALTH_TESTS_ALLEN_1987_EXAMPLES_H",
        "",
    ]
    return "\n".join(lines)


def generate(source: Path) -> tuple[str, str]:
    """Read the curated CSV and return the generated table and examples header.

    The file is read once as bytes so that the recorded SHA-256 describes exactly
    the text that was parsed.
    """
    raw = source.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as error:
        raise GeneratorError(f"{source.name} is not UTF-8: {error}") from None
    rows = usable_rows(read_rows(text))
    digest = hashlib.sha256(raw).hexdigest()
    return render_table(rows, source.name, digest), render_examples(rows, digest)


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Generate the Allen (1987) C++ table and test examples from the curated CSV."
    )
    parser.add_argument("source", type=Path, help="path to allen_1987_organic_bonds.csv")
    parser.add_argument("table", type=Path, help="path of the C++ table to write")
    parser.add_argument("examples", type=Path, help="path of the test header to write")
    args = parser.parse_args(argv)
    try:
        table, examples = generate(args.source)
    except GeneratorError as error:
        print(f"generate_allen_1987: {error}", file=sys.stderr)
        return 1
    # Fixed LF endings keep the outputs byte-identical on Windows.
    args.table.write_text(table, encoding="utf-8", newline="\n")
    args.examples.write_text(examples, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
```

- [ ] **Step 5: Move `RowSpan` and add the table header**

Create `src/data/row_span.h` holding the `RowSpan` template moved verbatim from `src/data/engh_huber_2001.h:61-70`:

```cpp
#ifndef OEHEALTH_DATA_ROW_SPAN_H
#define OEHEALTH_DATA_ROW_SPAN_H

#include <cstddef>

namespace OEHEALTH::data {

/// \brief A read-only view of one generated table.
template <typename Row>
struct RowSpan {
    const Row* first;
    std::size_t count;

    const Row* begin() const { return first; }
    const Row* end() const { return first + count; }
    std::size_t size() const { return count; }
};

} // namespace OEHEALTH::data

#endif // OEHEALTH_DATA_ROW_SPAN_H
```

In `src/data/engh_huber_2001.h`, replace `#include <cstddef>` with `#include "data/row_span.h"` and delete the `RowSpan` comment and template (lines 61-70).

Create `src/data/allen_1987.h`:

```cpp
#ifndef OEHEALTH_DATA_ALLEN_1987_H
#define OEHEALTH_DATA_ALLEN_1987_H

#include "data/row_span.h"

namespace OEHEALTH::data {

/// \brief One usable row of the Allen et al. (1987) table.
///
/// Rows come from src/data/allen_1987_organic_bonds.csv in file order, which
/// is the order the matcher tries them: the first row whose pattern matches
/// a bond gives its reference. Text fields are UTF-8.
struct AllenRow {
    /// Position in the extracted CSV (1 to 742), stable across reordering.
    int row;
    /// The paper's bond label, e.g. "Csp3-Csp3".
    const char* bond;
    /// The paper's substructure text.
    const char* substructure;
    /// Atoms mapped 1 and 2 are the two atoms of the bond.
    const char* smarts;
    /// Mean length in angstroms.
    double d;
    /// Sample standard deviation in angstroms.
    double sigma;
    /// Number of observations.
    int n;
};

/// \brief The usable rows, in matching order.
RowSpan<AllenRow> allen_rows();

} // namespace OEHEALTH::data

#endif // OEHEALTH_DATA_ALLEN_1987_H
```

- [ ] **Step 6: Generate the committed files**

Run: `python3 scripts/generate_allen_1987.py src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h`
Expected: exit status 0. Every row is still `use = no`, so both arrays are empty (`std::array<AllenRow, 0> ALLEN_ROWS{};`).

- [ ] **Step 7: Write the C++ table test**

Create `tests/cpp/test_allen_table.cpp`:

```cpp
#include <gtest/gtest.h>

#include "data/allen_1987.h"

#include <cstring>
#include <set>
#include <string>

namespace OEHEALTH::test {

TEST(AllenTable, RowsHaveValidFields) {
    std::set<int> seen;
    for (const data::AllenRow& row : data::allen_rows()) {
        SCOPED_TRACE("Allen row " + std::to_string(row.row));
        EXPECT_GE(row.row, 1);
        EXPECT_LE(row.row, 742);
        EXPECT_TRUE(seen.insert(row.row).second) << "row appears twice";
        EXPECT_GT(std::strlen(row.bond), 0U);
        EXPECT_NE(std::strstr(row.smarts, ":1]"), nullptr);
        EXPECT_NE(std::strstr(row.smarts, ":2]"), nullptr);
        // The paper's values run from 1.124 A (N(2)-N(1)) to 2.926 A (I-Te(4)).
        EXPECT_GE(row.d, 1.0);
        EXPECT_LE(row.d, 3.0);
        // A slop of 0 is allowed because every row has sigma of at least 0.003 A.
        EXPECT_GE(row.sigma, 0.003);
        EXPECT_GE(row.n, 1);
    }
}

} // namespace OEHEALTH::test
```

Add `src/data/allen_1987.cpp` to `OEHEALTH_SOURCES` after `src/data/engh_huber_2001.cpp`, and `test_allen_table.cpp` to the test executable's list in alphabetical order.

- [ ] **Step 8: Add the generator to the lint configuration**

In `pyproject.toml`, add `"scripts/generate_allen_1987.py",` to `[tool.ruff] include` and to `[tool.mypy] files`, and add `"generate_allen_1987"` and `"test_generate_allen_1987"` to the strict override's module list.

- [ ] **Step 9: Run the tests**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python -q`
Expected: all pass.

Run: `cmake --build build/debug -j8 && ctest --test-dir build/debug --output-on-failure -j8`
Expected: all pass, including `AllenTable.RowsHaveValidFields` and the existing Engh & Huber tests.

- [ ] **Step 10: Lint**

Run: `clang-format --dry-run --Werror src/data/row_span.h src/data/engh_huber_2001.h src/data/allen_1987.h src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/cpp/test_allen_table.cpp`, then clang-tidy on `src/data/allen_1987.cpp tests/cpp/test_allen_table.cpp`, then the Python lint commands.
Expected: clean.

- [ ] **Step 11: Commit**

```bash
git add scripts/generate_allen_1987.py src/data/row_span.h src/data/engh_huber_2001.h src/data/allen_1987.h src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/data/allen_1987_excerpt.csv tests/python/test_generate_allen_1987.py tests/cpp/test_allen_table.cpp CMakeLists.txt tests/cpp/CMakeLists.txt pyproject.toml
git commit -m "Generate the Allen (1987) C++ table and test examples from the curated CSV"
```

---

### Task 3: Small-molecule selection and the fixtures

**Risk tier:** standard — a new private unit and five committed fixtures, with no effect on existing checks.

**Depends on:** none

**Files:**
- Create: `src/ligand/small_molecules.h`, `src/ligand/small_molecules.cpp`
- Create: `tests/data/1A6M.pdb`, `tests/data/1IEP.pdb`, `tests/data/6LU7.pdb`, `tests/data/1IGT.pdb`, `tests/data/STI_ideal.sdf`
- Modify: `tests/cpp/test_helpers.h:15-23`
- Create: `tests/cpp/test_small_molecules.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `StructureContext`, `ResidueInfo` (`include/oehealth/context.h`).
- Produces: `bool ligand::is_small_molecule(const ResidueInfo& residue)`; `std::vector<std::size_t> ligand::small_molecule_residues(const StructureContext& context)`; test helpers `void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name)` and `void make_residue(OEChem::OEGraphMol& mol, const std::string& smiles, const std::string& name)` in `tests/cpp/test_helpers.h`.

**Mirror:** `src/context.cpp:36-86` for residue iteration; `tests/cpp/test_context.cpp:1-40` for test shape.

- [ ] **Step 1: Add the fixtures**

Copy the five files into `tests/data/` under the names above. The controller provides them. The four PDB entries were downloaded from files.rcsb.org on 2026-11-21 and the SDF from `https://files.rcsb.org/ligands/download/STI_ideal.sdf` the same day; wwPDB data is CC0. Check them: `grep -c '^ATOM\|^HETATM' tests/data/1A6M.pdb tests/data/1IEP.pdb tests/data/6LU7.pdb tests/data/1IGT.pdb` gives 1584, 4710, 2500 and 12956, and the fourth line of `tests/data/STI_ideal.sdf` starts ` 68 72`. They hold: 1A6M, myoglobin with a heme, an O2 (OXY) and two sulfates; 1IEP, Abl kinase with two imatinib (STI) and chloride ions; 6LU7, the SARS-CoV-2 main protease with the covalent inhibitor N3 (residues 02J, PJE, 010 with LEU and ALA, bonded to Cys145); 1IGT, an IgG with two N-glycans on Asn297 (NAG, BMA, MAN, GAL, FUC, FUL) and explicit hydrogens; STI_ideal.sdf, imatinib alone with explicit hydrogens, no residue data and no atom names (68 atoms, 72 bonds, 41 bonds between heavy atoms).

- [ ] **Step 2: Add the test helpers**

In `tests/cpp/test_helpers.h`, add after `read_crambin`:

```cpp
/// Read a file from tests/data; OEChem picks the format from the extension.
inline void read_test_molecule(OEChem::OEMolBase& mol, const std::string& file_name) {
    const std::string path = std::string(OEHEALTH_TEST_DATA_DIR) + "/" + file_name;
    OEChem::oemolistream stream;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
}

/// Build a molecule from SMILES and put all its atoms in one residue, chain A, number 1.
inline void make_residue(OEChem::OEGraphMol& mol, const std::string& smiles,
                         const std::string& name) {
    if (!OEChem::OESmilesToMol(mol, smiles)) {
        throw std::runtime_error("cannot parse " + smiles);
    }
    OEChem::OEResidue residue;
    residue.SetName(name.c_str());
    residue.SetChainID('A');
    residue.SetResidueNumber(1);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEAtomSetResidue(atom, residue);
    }
}
```

- [ ] **Step 3: Write the failing tests**

Create `tests/cpp/test_small_molecules.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/small_molecules.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <cstddef>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace OEHEALTH::test {

namespace {

std::multiset<std::string> small_molecule_names(const StructureContext& ctx) {
    std::multiset<std::string> names;
    for (std::size_t index : ligand::small_molecule_residues(ctx)) {
        names.insert(ctx.GetResidues()[index].name);
    }
    return names;
}

bool single_residue_is_small_molecule(const std::string& smiles, const std::string& name) {
    OEChem::OEGraphMol mol;
    make_residue(mol, smiles, name);
    const StructureContext ctx(mol);
    EXPECT_EQ(ctx.GetResidues().size(), 1U);
    return ligand::is_small_molecule(ctx.GetResidues().front());
}

} // namespace

TEST(SmallMolecules, FixturesSelectTheExpectedResidues) {
    const std::vector<std::pair<const char*, std::multiset<std::string>>> fixtures{
        {"1A6M.pdb", {"HEM", "OXY", "SO4", "SO4"}},
        {"1IEP.pdb", {"STI", "STI"}},
        {"6LU7.pdb", {"010", "02J", "PJE"}},
        {"1IGT.pdb",
         {"BMA", "BMA", "FUC", "FUL", "GAL", "GAL", "MAN", "MAN", "MAN", "MAN", "NAG", "NAG",
          "NAG", "NAG", "NAG", "NAG", "NAG", "NAG"}},
    };
    for (const auto& [file, names] : fixtures) {
        SCOPED_TRACE(file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, file);
        const StructureContext ctx(mol);
        EXPECT_EQ(small_molecule_names(ctx), names);
    }
}

TEST(SmallMolecules, LigandReadFromSdfIsOneSmallMolecule) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 1U);
    EXPECT_EQ(ligand::small_molecule_residues(ctx), std::vector<std::size_t>{0});
}

TEST(SmallMolecules, PolymerResiduesWaterAndSingleAtomsAreLeftOut) {
    EXPECT_FALSE(single_residue_is_small_molecule("C[Se]CCC(N)C(=O)O", "MSE"));
    EXPECT_FALSE(single_residue_is_small_molecule(
        "Nc1ncnc2c1ncn2C1CC(O)C(COP(=O)(O)O)O1", "DA"));
    EXPECT_FALSE(single_residue_is_small_molecule("O", "HOH"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Zn+2]", "ZN"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Cl-]", "CL"));
    EXPECT_FALSE(single_residue_is_small_molecule("NCC(=O)O", "GLY"));
}

TEST(SmallMolecules, BuffersAndMetalCofactorsAreSmallMolecules) {
    EXPECT_TRUE(single_residue_is_small_molecule("OCC(O)CO", "GOL"));
    EXPECT_TRUE(single_residue_is_small_molecule("O=S(=O)([O-])[O-]", "SO4"));
    // The metal does not count, but the two oxygens do.
    EXPECT_TRUE(single_residue_is_small_molecule("[Zn+2].[O-][O-]", "XYZ"));
    EXPECT_FALSE(single_residue_is_small_molecule("[Zn+2].[OH-]", "XYZ"));
}

TEST(SmallMolecules, MoleculeWithoutResidueDataIsOneSmallMolecule) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "c1ccccc1C(=O)O"));
    const StructureContext ctx(mol);
    ASSERT_EQ(ctx.GetResidues().size(), 1U);
    EXPECT_EQ(ctx.GetResidues().front().name, "UNL");
    EXPECT_EQ(ligand::small_molecule_residues(ctx), std::vector<std::size_t>{0});
}

TEST(SmallMolecules, CrambinHasNone) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    EXPECT_TRUE(ligand::small_molecule_residues(ctx).empty());
}

} // namespace OEHEALTH::test
```

Add `test_small_molecules.cpp` to the test executable's list.

- [ ] **Step 4: Run the tests to see them fail**

Run: `cmake --build build/debug -j8`
Expected: compile error: `ligand/small_molecules.h` does not exist.

- [ ] **Step 5: Write the selection**

Create `src/ligand/small_molecules.h`:

```cpp
#ifndef OEHEALTH_SRC_LIGAND_SMALL_MOLECULES_H
#define OEHEALTH_SRC_LIGAND_SMALL_MOLECULES_H

#include "oehealth/context.h"

#include <cstddef>
#include <vector>

namespace OEHEALTH::ligand {

/// \brief Whether a residue is a small molecule for the ligand checks.
///
/// A residue is a small molecule unless it is a standard amino acid, its name
/// is in the AminoAcid or NucleicAcid category of OEBio's residue category
/// database (which lists polymer residues such as MSE, DA and PSU), or it has
/// fewer than two heavy atoms that are not metals (waters, single ions). The
/// rule is a name lookup and an atom count, so it takes in ligands, cofactors,
/// sugars, lipids, buffer molecules and covalent ligands however they are
/// bonded, which OEBio's complex splitter does not (it keeps N-glycans and
/// parts of covalent inhibitors in the protein).
bool is_small_molecule(const ResidueInfo& residue);

/// \brief Indices into StructureContext::GetResidues() of the small-molecule residues, in order.
std::vector<std::size_t> small_molecule_residues(const StructureContext& context);

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_SMALL_MOLECULES_H
```

Create `src/ligand/small_molecules.cpp`:

```cpp
#include "ligand/small_molecules.h"

#include <oebio.h>
#include <oechem.h>

#include <string>

namespace OEHEALTH::ligand {

namespace {

/// Built once: FoundInDB is const, so the shared object is safe to use after
/// C++11's thread-safe initialization of the static.
const OEBio::OEResidueCategoryData& residue_categories() {
    static const OEBio::OEResidueCategoryData CATEGORIES;
    return CATEGORIES;
}

bool is_polymer_residue_name(const std::string& name) {
    const OEBio::OEResidueCategoryData& categories = residue_categories();
    return categories.FoundInDB(OEBio::OEResidueDatabaseCategory::AminoAcid, name) ||
           categories.FoundInDB(OEBio::OEResidueDatabaseCategory::NucleicAcid, name);
}

} // namespace

bool is_small_molecule(const ResidueInfo& residue) {
    if (residue.is_standard_amino_acid || is_polymer_residue_name(residue.name)) {
        return false;
    }
    int heavy_non_metal = 0;
    for (const OEChem::OEAtomBase* atom : residue.atoms) {
        if (atom->GetAtomicNum() > OEChem::OEElemNo::H && !atom->IsMetal() &&
            ++heavy_non_metal == 2) {
            return true;
        }
    }
    return false;
}

std::vector<std::size_t> small_molecule_residues(const StructureContext& context) {
    std::vector<std::size_t> indices;
    const std::vector<ResidueInfo>& residues = context.GetResidues();
    for (std::size_t i = 0; i < residues.size(); ++i) {
        if (is_small_molecule(residues[i])) {
            indices.push_back(i);
        }
    }
    return indices;
}

} // namespace OEHEALTH::ligand
```

Add `src/ligand/small_molecules.cpp` to `OEHEALTH_SOURCES` in alphabetical order.

- [ ] **Step 6: Run the tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='SmallMolecules.*'`
Expected: all pass. The fixture residue lists come from a Python probe of the same rule; if one differs, find out why before changing anything.

Run: `ctest --test-dir build/debug --output-on-failure -j8`
Expected: all pass.

- [ ] **Step 7: Lint**

Run clang-format and clang-tidy on `src/ligand/small_molecules.h`, `src/ligand/small_molecules.cpp`, `tests/cpp/test_helpers.h` and `tests/cpp/test_small_molecules.cpp`.
Expected: clean.

- [ ] **Step 8: Commit**

```bash
git add src/ligand/small_molecules.h src/ligand/small_molecules.cpp tests/data/1A6M.pdb tests/data/1IEP.pdb tests/data/6LU7.pdb tests/data/1IGT.pdb tests/data/STI_ideal.sdf tests/cpp/test_helpers.h tests/cpp/test_small_molecules.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Select small-molecule residues for the ligand checks"
```

---

### Task 4: The working copy

**Risk tier:** standard — a new private unit whose atom selection decides what every Allen pattern sees.

**Depends on:** Task 3

**Files:**
- Create: `src/ligand/working_copy.h`, `src/ligand/working_copy.cpp`
- Create: `tests/cpp/test_working_copy.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `ligand::small_molecule_residues` (Task 3); `read_test_molecule`, `make_residue`, `read_crambin` (`tests/cpp/test_helpers.h`); `trimmed_atom_name` (`src/common.h`).
- Produces: `class ligand::WorkingCopy` with `explicit WorkingCopy(const StructureContext& context)`, `const OEChem::OEMolBase& GetMolecule() const`, `const std::vector<std::size_t>& GetSmallMoleculeResidues() const`, `const OEChem::OEAtomBase* GetOriginalAtom(const OEChem::OEAtomBase* copy_atom) const`, `const OEChem::OEBondBase* GetOriginalBond(const OEChem::OEBondBase* copy_bond) const`, `const OEChem::OEAtomBase* GetCopyAtom(const OEChem::OEAtomBase* original) const`, `bool IsSmallMoleculeAtom(const OEChem::OEAtomBase* original) const`, `bool IsDuplicateName(const OEChem::OEAtomBase* original) const`.

**Mirror:** `src/assessments/ramachandran.cpp:62-63` for const neighbour iteration; `src/assessments/atom_integrity.cpp:143-153` for skipping empty atom names; `tests/cpp/test_context.cpp:1-40` for test shape.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_working_copy.cpp`:

```cpp
#include <gtest/gtest.h>

#include "ligand/working_copy.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <array>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

/// Put atoms [first, last) of a molecule in a residue of chain A.
void set_residue(OEChem::OEMolBase& mol, unsigned int first, unsigned int last,
                 const std::string& name, int number) {
    OEChem::OEResidue residue;
    residue.SetName(name.c_str());
    residue.SetChainID('A');
    residue.SetResidueNumber(number);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetIdx() >= first && atom->GetIdx() < last) {
            OEChem::OEAtomSetResidue(atom, residue);
        }
    }
}

struct FixtureSize {
    const char* file;
    std::size_t residues;
    unsigned int copy_atoms;
};

constexpr std::array<FixtureSize, 5> FIXTURE_SIZES{{
    {"1A6M.pdb", 4, 55},
    {"1IEP.pdb", 2, 74},
    {"6LU7.pdb", 3, 47},
    {"1IGT.pdb", 18, 1170},
    {"STI_ideal.sdf", 1, 68},
}};

} // namespace

TEST(WorkingCopy, FixtureSizes) {
    for (const FixtureSize& fixture : FIXTURE_SIZES) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        EXPECT_EQ(copy.GetMolecule().NumAtoms(), fixture.copy_atoms);
        EXPECT_EQ(copy.GetSmallMoleculeResidues().size(), fixture.residues);
    }
}

TEST(WorkingCopy, SizeDoesNotGrowWithUnbondedProtein) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "1IEP.pdb");
    OEChem::OEGraphMol crambin;
    read_crambin(crambin);
    for (int i = 0; i < 20; ++i) {
        OEChem::OEAddMols(mol, crambin);
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 74U);
    EXPECT_EQ(copy.GetSmallMoleculeResidues().size(), 2U);
}

TEST(WorkingCopy, MapsAtomsAndBondsBothWays) {
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "6LU7.pdb");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        const OEChem::OEAtomBase* copy_atom = atom;
        const OEChem::OEAtomBase* original = copy.GetOriginalAtom(copy_atom);
        ASSERT_NE(original, nullptr);
        EXPECT_EQ(copy.GetCopyAtom(original), copy_atom);
        EXPECT_EQ(original->GetAtomicNum(), copy_atom->GetAtomicNum());
        EXPECT_EQ(original->GetFormalCharge(), copy_atom->GetFormalCharge());
        EXPECT_EQ(original->GetImplicitHCount(), copy_atom->GetImplicitHCount());
    }
    for (OESystem::OEIter<OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond; ++bond) {
        const OEChem::OEBondBase* original = copy.GetOriginalBond(bond);
        ASSERT_NE(original, nullptr);
        EXPECT_EQ(original->GetOrder(), bond->GetOrder());
        const std::set<const OEChem::OEAtomBase*> ends{copy.GetCopyAtom(original->GetBgn()),
                                                       copy.GetCopyAtom(original->GetEnd())};
        const std::set<const OEChem::OEAtomBase*> copy_ends{bond->GetBgn(), bond->GetEnd()};
        EXPECT_EQ(ends, copy_ends);
    }
    EXPECT_EQ(copy.GetCopyAtom(nullptr), nullptr);
}

TEST(WorkingCopy, AromaticityIsReassignedWithTheOpenEyeModel) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "c1ccccc1C(=O)O"));
    OEChem::OEClearAromaticFlags(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    unsigned int aromatic = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        aromatic += atom->IsAromatic() ? 1U : 0U;
    }
    EXPECT_EQ(aromatic, 6U);
}

TEST(WorkingCopy, KeepsWholeRingSystemsAndRingSubstituents) {
    // Atoms 0-1 are the ligand; the 12-membered ring (atoms 2-8 and 13-17) and
    // the chain on ring atom 8 (atoms 9-12) belong to a standard residue. Ring
    // atom 8 is seven bonds from the ligand, so only ring closure brings it in,
    // and its substituent atom 9 comes in as a ring neighbour; atoms 10-12 do not.
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCC1CCCCCC(CCCO)CCCCC1"));
    OEChem::OEFindRingAtomsAndBonds(mol);
    set_residue(mol, 0, 2, "LIG", 1);
    set_residue(mol, 2, mol.GetMaxAtomIdx(), "ALA", 2);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 15U);
    std::set<unsigned int> copied;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = copy.GetMolecule().GetAtoms(); atom; ++atom) {
        copied.insert(copy.GetOriginalAtom(atom)->GetIdx());
    }
    EXPECT_EQ(copied.count(8), 1U);
    EXPECT_EQ(copied.count(9), 1U);
    EXPECT_EQ(copied.count(10), 0U);
}

TEST(WorkingCopy, HydrogensOfCopiedAtomsAreCopied) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    OEChem::OEAddExplicitHydrogens(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 9U);
}

TEST(WorkingCopy, MarksRepeatedAtomNamesInSmallMolecules) {
    OEChem::OEGraphMol mol;
    make_residue(mol, "CCO", "LIG");
    std::vector<OEChem::OEAtomBase*> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atoms.push_back(atom);
    }
    atoms[0]->SetName("C1");
    atoms[1]->SetName("C1");
    atoms[2]->SetName("O1");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_FALSE(copy.IsDuplicateName(atoms[0]));
    EXPECT_TRUE(copy.IsDuplicateName(atoms[1]));
    EXPECT_FALSE(copy.IsDuplicateName(atoms[2]));
    EXPECT_TRUE(copy.IsSmallMoleculeAtom(atoms[1]));
}

TEST(WorkingCopy, UnnamedAtomsAreNotDuplicates) {
    // SDF and SMILES input gives every atom an empty name.
    OEChem::OEGraphMol mol;
    read_test_molecule(mol, "STI_ideal.sdf");
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        EXPECT_FALSE(copy.IsDuplicateName(atom)) << "atom " << atom->GetIdx();
    }
}

TEST(WorkingCopy, StructureWithoutSmallMoleculesGivesAnEmptyCopy) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(copy.GetMolecule().NumAtoms(), 0U);
    EXPECT_TRUE(copy.GetSmallMoleculeResidues().empty());
}

} // namespace OEHEALTH::test
```

Add `test_working_copy.cpp` to the test executable's list.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build build/debug -j8`
Expected: compile error: `ligand/working_copy.h` does not exist.

- [ ] **Step 3: Write the working copy**

Create `src/ligand/working_copy.h`:

```cpp
#ifndef OEHEALTH_SRC_LIGAND_WORKING_COPY_H
#define OEHEALTH_SRC_LIGAND_WORKING_COPY_H

#include "oehealth/context.h"

#include <oechem.h>

#include <cstddef>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace OEHEALTH::ligand {

/// \brief The small molecules and their surroundings, copied with OpenEye aromaticity.
///
/// Holds every atom of a small-molecule residue, every atom within four bonds
/// of one, every atom of a ring system reached that way, every atom bonded to
/// a ring atom of the copy, and the hydrogens bonded to any of these. An Allen
/// pattern reaches at most two bonds past a bond that may have one atom
/// outside the small molecules, so every atom a pattern can touch keeps all
/// its neighbours. Whole ring systems with their substituents make the copy's
/// aromaticity equal the full molecule's. Ring membership is read from the
/// original molecule's ring flags, which OEChem's readers set, so the
/// constructor never visits the rest of the molecule.
///
/// The copy holds element, formal charge, implicit hydrogen count, isotope
/// and bond order, and no coordinates: measurements use the original atoms
/// through the maps. The context's molecule must outlive the copy.
class WorkingCopy {
public:
    explicit WorkingCopy(const StructureContext& context);
    WorkingCopy(const WorkingCopy&) = delete;
    WorkingCopy& operator=(const WorkingCopy&) = delete;
    WorkingCopy(WorkingCopy&&) = delete;
    WorkingCopy& operator=(WorkingCopy&&) = delete;
    ~WorkingCopy() = default;

    const OEChem::OEMolBase& GetMolecule() const;

    /// \brief Indices into StructureContext::GetResidues() of the small-molecule residues.
    const std::vector<std::size_t>& GetSmallMoleculeResidues() const;

    /// \brief The original atom of an atom of the copy.
    const OEChem::OEAtomBase* GetOriginalAtom(const OEChem::OEAtomBase* copy_atom) const;

    /// \brief The original bond of a bond of the copy.
    const OEChem::OEBondBase* GetOriginalBond(const OEChem::OEBondBase* copy_bond) const;

    /// \brief The copy of an original atom, or nullptr when the copy does not hold it.
    const OEChem::OEAtomBase* GetCopyAtom(const OEChem::OEAtomBase* original) const;

    /// \brief Whether an original atom belongs to a small-molecule residue.
    bool IsSmallMoleculeAtom(const OEChem::OEAtomBase* original) const;

    /// \brief Whether an original atom repeats the name of an earlier atom of its
    /// small-molecule residue (an alternate location the reader kept). Unnamed
    /// atoms, as SDF and SMILES input gives, never repeat a name.
    bool IsDuplicateName(const OEChem::OEAtomBase* original) const;

private:
    OEChem::OEGraphMol mol_;
    std::vector<std::size_t> residues_;
    /// Original atoms, indexed by copy atom index.
    std::vector<const OEChem::OEAtomBase*> original_atoms_;
    /// Original bonds, indexed by copy bond index.
    std::vector<const OEChem::OEBondBase*> original_bonds_;
    /// Copy atoms, keyed by original atom index. Non-const so the constructor can bond them.
    std::unordered_map<unsigned int, OEChem::OEAtomBase*> copy_atoms_;
    /// Original indices of small-molecule atoms.
    std::unordered_set<unsigned int> small_molecule_atoms_;
    /// Original indices of atoms that repeat an earlier name in their residue.
    std::unordered_set<unsigned int> duplicate_names_;
};

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_WORKING_COPY_H
```

Create `src/ligand/working_copy.cpp`:

```cpp
#include "ligand/working_copy.h"

#include "common.h"
#include "ligand/small_molecules.h"

#include <algorithm>
#include <deque>
#include <string>

namespace OEHEALTH::ligand {

namespace {

/// Patterns reach two bonds past a bond with up to one atom outside the small
/// molecules, so matched atoms lie up to three bonds out and need their
/// neighbours: four bonds.
constexpr int NEIGHBOURHOOD_BONDS = 4;

} // namespace

WorkingCopy::WorkingCopy(const StructureContext& context)
    : residues_(small_molecule_residues(context)) {
    const std::vector<ResidueInfo>& residues = context.GetResidues();

    std::unordered_map<unsigned int, int> depth;
    std::vector<const OEChem::OEAtomBase*> included;
    auto include = [&](const OEChem::OEAtomBase* atom, int bonds) {
        if (depth.emplace(atom->GetIdx(), bonds).second) {
            included.push_back(atom);
            return true;
        }
        return false;
    };

    // (1) The small molecules themselves.
    std::deque<const OEChem::OEAtomBase*> queue;
    for (std::size_t index : residues_) {
        std::unordered_set<std::string> names;
        for (const OEChem::OEAtomBase* atom : residues[index].atoms) {
            small_molecule_atoms_.insert(atom->GetIdx());
            // atom_integrity skips empty names too: SDF and SMILES atoms have none.
            const std::string name = trimmed_atom_name(atom);
            if (!name.empty() && !names.insert(name).second) {
                duplicate_names_.insert(atom->GetIdx());
            }
            if (include(atom, 0)) {
                queue.push_back(atom);
            }
        }
    }

    // (2) Everything within NEIGHBOURHOOD_BONDS bonds.
    while (!queue.empty()) {
        const OEChem::OEAtomBase* atom = queue.front();
        queue.pop_front();
        const int bonds = depth.at(atom->GetIdx());
        if (bonds == NEIGHBOURHOOD_BONDS) {
            continue;
        }
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
            if (include(nbr, bonds + 1)) {
                queue.push_back(nbr);
            }
        }
    }

    // (3) Whole ring systems, so that no ring is cut.
    std::vector<const OEChem::OEAtomBase*> ring_atoms;
    for (const OEChem::OEAtomBase* atom : included) {
        if (atom->IsInRing()) {
            ring_atoms.push_back(atom);
        }
    }
    for (std::size_t i = 0; i < ring_atoms.size(); ++i) {
        const OEChem::OEAtomBase* atom = ring_atoms[i];
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            if (bond->IsInRing() && include(bond->GetNbr(atom), NEIGHBOURHOOD_BONDS)) {
                ring_atoms.push_back(bond->GetNbr(atom));
            }
        }
    }

    // (4) Ring substituents: an exocyclic double bond changes a ring's aromaticity.
    for (const OEChem::OEAtomBase* atom : ring_atoms) {
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = atom->GetAtoms(); nbr; ++nbr) {
            include(nbr, NEIGHBOURHOOD_BONDS);
        }
    }

    // (5) Hydrogens, so that every copied atom keeps its hydrogen count.
    const std::size_t before_hydrogens = included.size();
    for (std::size_t i = 0; i < before_hydrogens; ++i) {
        for (OESystem::OEIter<const OEChem::OEAtomBase> nbr = included[i]->GetAtoms(); nbr;
             ++nbr) {
            if (nbr->IsHydrogen()) {
                include(nbr, NEIGHBOURHOOD_BONDS);
            }
        }
    }

    // Copy in original index order so the copy does not depend on search order.
    std::sort(included.begin(), included.end(),
              [](const OEChem::OEAtomBase* a, const OEChem::OEAtomBase* b) {
                  return a->GetIdx() < b->GetIdx();
              });
    for (const OEChem::OEAtomBase* atom : included) {
        OEChem::OEAtomBase* copy = mol_.NewAtom(atom->GetAtomicNum());
        copy->SetFormalCharge(atom->GetFormalCharge());
        copy->SetImplicitHCount(atom->GetImplicitHCount());
        copy->SetIsotope(atom->GetIsotope());
        copy_atoms_.emplace(atom->GetIdx(), copy);
        if (original_atoms_.size() <= copy->GetIdx()) {
            original_atoms_.resize(copy->GetIdx() + 1, nullptr);
        }
        original_atoms_[copy->GetIdx()] = atom;
    }
    for (const OEChem::OEAtomBase* atom : included) {
        for (OESystem::OEIter<const OEChem::OEBondBase> bond = atom->GetBonds(); bond; ++bond) {
            const OEChem::OEAtomBase* nbr = bond->GetNbr(atom);
            const auto other = copy_atoms_.find(nbr->GetIdx());
            if (atom->GetIdx() > nbr->GetIdx() || other == copy_atoms_.end()) {
                continue;
            }
            OEChem::OEBondBase* copy =
                mol_.NewBond(copy_atoms_.at(atom->GetIdx()), other->second, bond->GetOrder());
            if (original_bonds_.size() <= copy->GetIdx()) {
                original_bonds_.resize(copy->GetIdx() + 1, nullptr);
            }
            original_bonds_[copy->GetIdx()] = bond;
        }
    }

    OEChem::OEFindRingAtomsAndBonds(mol_);
    OEChem::OEClearAromaticFlags(mol_);
    OEChem::OEAssignAromaticFlags(mol_, OEChem::OEAroModel::OpenEye);
}

const OEChem::OEMolBase& WorkingCopy::GetMolecule() const { return mol_; }

const std::vector<std::size_t>& WorkingCopy::GetSmallMoleculeResidues() const {
    return residues_;
}

const OEChem::OEAtomBase* WorkingCopy::GetOriginalAtom(const OEChem::OEAtomBase* copy_atom) const {
    return copy_atom->GetIdx() < original_atoms_.size() ? original_atoms_[copy_atom->GetIdx()]
                                                        : nullptr;
}

const OEChem::OEBondBase* WorkingCopy::GetOriginalBond(const OEChem::OEBondBase* copy_bond) const {
    return copy_bond->GetIdx() < original_bonds_.size() ? original_bonds_[copy_bond->GetIdx()]
                                                        : nullptr;
}

const OEChem::OEAtomBase* WorkingCopy::GetCopyAtom(const OEChem::OEAtomBase* original) const {
    if (original == nullptr) {
        return nullptr;
    }
    const auto found = copy_atoms_.find(original->GetIdx());
    return found == copy_atoms_.end() ? nullptr : found->second;
}

bool WorkingCopy::IsSmallMoleculeAtom(const OEChem::OEAtomBase* original) const {
    return small_molecule_atoms_.count(original->GetIdx()) != 0;
}

bool WorkingCopy::IsDuplicateName(const OEChem::OEAtomBase* original) const {
    return duplicate_names_.count(original->GetIdx()) != 0;
}

} // namespace OEHEALTH::ligand
```

Add `src/ligand/working_copy.cpp` to `OEHEALTH_SOURCES` in alphabetical order.

- [ ] **Step 4: Run the tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='WorkingCopy.*'`
Expected: all pass. The fixture sizes (55, 74, 47, 1170 and 68 atoms) come from a Python probe of the same five steps; if a count differs, find which step differs before changing anything.

Run: `ctest --test-dir build/debug --output-on-failure -j8`
Expected: all pass.

- [ ] **Step 5: Lint**

Run clang-format and clang-tidy on `src/ligand/working_copy.h`, `src/ligand/working_copy.cpp` and `tests/cpp/test_working_copy.cpp`.
Expected: clean.

- [ ] **Step 6: Commit**

```bash
git add src/ligand/working_copy.h src/ligand/working_copy.cpp tests/cpp/test_working_copy.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Build the ligand working copy with OpenEye aromaticity"
```

---

### Task 5: Match bonds to Allen rows

**Risk tier:** standard — the matching logic that decides every bond's reference, tested on hand-written rows before any curated row exists.

**Depends on:** Task 2, Task 4

**Files:**
- Create: `src/ligand/allen_matcher.h`, `src/ligand/allen_matcher.cpp`
- Create: `tests/cpp/test_allen_matcher.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `data::AllenRow`, `data::allen_rows()`, `data::RowSpan` (Task 2); `test::ALLEN_EXAMPLES`, `test::AllenExample` (Task 2); `ligand::WorkingCopy` (Task 4); `read_test_molecule` (Task 3).
- Produces: `struct ligand::BondMatch { const OEChem::OEBondBase* bond; const data::AllenRow* row; }`; `void ligand::assign_openeye_aromaticity(OEChem::OEMolBase& mol)`; `std::vector<const data::AllenRow*> ligand::first_matching_rows(const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEBondBase*>& bonds, data::RowSpan<data::AllenRow> rows)`; `std::vector<ligand::BondMatch> ligand::match_allen_rows(const ligand::WorkingCopy& copy, data::RowSpan<data::AllenRow> rows = data::allen_rows())`. Plan 2's assessments call `match_allen_rows`; Task 33 adds a test to `tests/cpp/test_allen_matcher.cpp`.

**Mirror:** `tests/cpp/test_context.cpp:1-40` for test shape.

- [ ] **Step 1: Write the failing tests**

Create `tests/cpp/test_allen_matcher.cpp`:

```cpp
#include <gtest/gtest.h>

#include "allen_1987_examples.h"
#include "data/allen_1987.h"
#include "ligand/allen_matcher.h"
#include "ligand/working_copy.h"
#include "oehealth/context.h"
#include "test_helpers.h"

#include <oechem.h>

#include <array>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

// Hand-written rows that exercise the matcher before any curated row exists.
// clang-format off
constexpr std::array<data::AllenRow, 4> TEST_ROWS{{
    {1, "test", "methyl ester C-O", "[CH3X4:1]-[OX2:2]-[CX3]=O", 1.448, 0.010, 200},
    {2, "test", "any C-O single bond", "[#6:1]-[#8:2]", 1.400, 0.020, 100},
    {3, "test", "aromatic C-C", "[c:1]:[c:2]", 1.384, 0.013, 3264},
    {4, "test", "sp3 C-C", "[#6X4:1]-[#6X4:2]", 1.530, 0.015, 1000},
}};
// clang-format on

data::RowSpan<data::AllenRow> test_rows() { return {TEST_ROWS.data(), TEST_ROWS.size()}; }

/// Parse SMILES and give it OpenEye aromaticity, as the working copy has.
void smiles_molecule(OEChem::OEGraphMol& mol, const std::string& smiles) {
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, smiles)) << smiles;
    ligand::assign_openeye_aromaticity(mol);
}

const OEChem::OEBondBase* bond_between(const OEChem::OEMolBase& mol, unsigned int first,
                                       unsigned int second) {
    const OEChem::OEAtomBase* a = mol.GetAtom(OEChem::OEHasAtomIdx(first));
    const OEChem::OEAtomBase* b = mol.GetAtom(OEChem::OEHasAtomIdx(second));
    return a->GetBond(b);
}

/// The bond between the atoms mapped 1 and 2, or nullptr.
const OEChem::OEBondBase* mapped_bond(const OEChem::OEMolBase& mol) {
    const OEChem::OEAtomBase* first = nullptr;
    const OEChem::OEAtomBase* second = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (atom->GetMapIdx() == 1) {
            first = atom;
        } else if (atom->GetMapIdx() == 2) {
            second = atom;
        }
    }
    return first != nullptr && second != nullptr ? first->GetBond(second) : nullptr;
}

int winning_row(const OEChem::OEMolBase& mol, const OEChem::OEBondBase* bond) {
    const auto rows = ligand::first_matching_rows(mol, {bond}, data::allen_rows());
    return rows.front() == nullptr ? 0 : rows.front()->row;
}

/// The row that wins for the mapped bond of a SMILES, with or without explicit hydrogens.
int winning_row_for(const std::string& smiles, bool explicit_hydrogens) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, smiles);
    if (explicit_hydrogens) {
        OEChem::OEAddExplicitHydrogens(mol);
    }
    const OEChem::OEBondBase* bond = mapped_bond(mol);
    if (bond == nullptr) {
        ADD_FAILURE() << smiles << " has no bond between atoms mapped 1 and 2";
        return -1;
    }
    return winning_row(mol, bond);
}

std::vector<int> row_numbers(const std::vector<ligand::BondMatch>& matches) {
    std::vector<int> numbers;
    for (const ligand::BondMatch& match : matches) {
        numbers.push_back(match.row == nullptr ? 0 : match.row->row);
    }
    return numbers;
}

struct FixtureBonds {
    const char* file;
    std::size_t eligible;
    std::size_t attachment;
};

constexpr std::array<FixtureBonds, 5> FIXTURE_BONDS{{
    {"1A6M.pdb", 55, 0},
    {"1IEP.pdb", 82, 0},
    {"6LU7.pdb", 33, 3},
    {"1IGT.pdb", 238, 2},
    {"STI_ideal.sdf", 41, 0},
}};

} // namespace

TEST(FirstMatchingRows, FirstRowInFileOrderWins) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "COC(C)=O"); // methyl acetate: atoms 0 C, 1 O, 2 C, 3 C, 4 O
    const std::vector<const OEChem::OEBondBase*> bonds{
        bond_between(mol, 0, 1), bond_between(mol, 1, 2), bond_between(mol, 2, 3)};
    const auto rows = ligand::first_matching_rows(mol, bonds, test_rows());
    ASSERT_EQ(rows.size(), 3U);
    ASSERT_NE(rows[0], nullptr);
    EXPECT_EQ(rows[0]->row, 1); // CH3-O of the ester
    ASSERT_NE(rows[1], nullptr);
    EXPECT_EQ(rows[1]->row, 2); // O-C(=O): row 1 needs CH3 on atom 1
    EXPECT_EQ(rows[2], nullptr); // C(sp3)-C(sp2): no row
}

TEST(FirstMatchingRows, EitherAtomOrderMatches) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "OC"); // the pattern names C first, the molecule O first
    const auto rows = ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, test_rows());
    ASSERT_NE(rows.front(), nullptr);
    EXPECT_EQ(rows.front()->row, 2);
}

TEST(FirstMatchingRows, ExplicitHydrogensDoNotChangeTheResult) {
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "COC(C)=O");
    OEChem::OEAddExplicitHydrogens(mol);
    const auto rows = ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, test_rows());
    ASSERT_NE(rows.front(), nullptr);
    EXPECT_EQ(rows.front()->row, 1);
}

TEST(FirstMatchingRows, LargeMoleculesAreNotCutOffByTheMatchLimit) {
    // OESubSearch stops at 1024 matches by default; a 1200-carbon chain has
    // 2398 ordered matches of the sp3 C-C row.
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, std::string(1200, 'C'));
    std::vector<const OEChem::OEBondBase*> bonds;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        bonds.push_back(bond);
    }
    const auto rows = ligand::first_matching_rows(mol, bonds, test_rows());
    std::size_t matched = 0;
    for (const data::AllenRow* row : rows) {
        matched += row != nullptr && row->row == 4 ? 1U : 0U;
    }
    EXPECT_EQ(matched, 1199U);
}

TEST(FirstMatchingRows, InvalidSmartsThrows) {
    constexpr std::array<data::AllenRow, 1> BAD{{{9, "test", "broken", "[C:1", 1.5, 0.01, 1}}};
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "CC");
    EXPECT_THROW(ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, {BAD.data(), 1}),
                 std::logic_error);
}

TEST(FirstMatchingRows, InvalidSmartsThrowsEvenAfterEveryBondMatched) {
    // Every row is compiled before matching, so a broken row after the one
    // that matches still fails the call.
    constexpr std::array<data::AllenRow, 2> ROWS{{
        {1, "test", "any C-C", "[#6:1]-[#6:2]", 1.5, 0.01, 1},
        {9, "test", "broken", "[C:1", 1.5, 0.01, 1},
    }};
    OEChem::OEGraphMol mol;
    smiles_molecule(mol, "CC");
    EXPECT_THROW(
        ligand::first_matching_rows(mol, {bond_between(mol, 0, 1)}, {ROWS.data(), ROWS.size()}),
        std::logic_error);
}

TEST(AllenMatcher, EligibleBondCountsOnFixtures) {
    for (const FixtureBonds& fixture : FIXTURE_BONDS) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        const auto matches = ligand::match_allen_rows(copy, test_rows());
        EXPECT_EQ(matches.size(), fixture.eligible);
        std::size_t attachment = 0;
        std::set<unsigned int> seen;
        unsigned int previous = 0;
        for (const ligand::BondMatch& match : matches) {
            const OEChem::OEAtomBase* a = match.bond->GetBgn();
            const OEChem::OEAtomBase* b = match.bond->GetEnd();
            EXPECT_FALSE(a->IsHydrogen() || b->IsHydrogen());
            EXPECT_FALSE(a->IsMetal() || b->IsMetal());
            EXPECT_TRUE(copy.IsSmallMoleculeAtom(a) || copy.IsSmallMoleculeAtom(b));
            attachment += copy.IsSmallMoleculeAtom(a) && copy.IsSmallMoleculeAtom(b) ? 0U : 1U;
            EXPECT_TRUE(seen.insert(match.bond->GetIdx()).second) << "bond listed twice";
            EXPECT_GE(match.bond->GetIdx(), previous) << "bonds out of index order";
            previous = match.bond->GetIdx();
        }
        EXPECT_EQ(attachment, fixture.attachment);
    }
}

TEST(AllenMatcher, DuplicateNamedAtomsAreNotEligible) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const std::array<const char*, 3> names{"C1", "C1", "O1"};
    std::size_t i = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        atom->SetName(names.at(i++));
    }
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_TRUE(ligand::match_allen_rows(copy, test_rows()).empty());
}

TEST(AllenMatcher, UnnamedAtomsAreEligible) {
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OESmilesToMol(mol, "CCO"));
    const StructureContext ctx(mol);
    const ligand::WorkingCopy copy(ctx);
    EXPECT_EQ(row_numbers(ligand::match_allen_rows(copy, test_rows())), (std::vector<int>{4, 2}));
}

TEST(AllenMatcher, WorkingCopyMatchesTheFullMolecule) {
    const std::array<data::RowSpan<data::AllenRow>, 2> row_sets{test_rows(), data::allen_rows()};
    for (const FixtureBonds& fixture : FIXTURE_BONDS) {
        SCOPED_TRACE(fixture.file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);

        OEChem::OEGraphMol full(mol);
        ASSERT_EQ(full.GetMaxBondIdx(), mol.GetMaxBondIdx());
        ligand::assign_openeye_aromaticity(full);
        std::vector<const OEChem::OEBondBase*> full_bonds(full.GetMaxBondIdx(), nullptr);
        for (OESystem::OEIter<OEChem::OEBondBase> bond = full.GetBonds(); bond; ++bond) {
            full_bonds[bond->GetIdx()] = bond;
        }
        for (const data::RowSpan<data::AllenRow>& rows : row_sets) {
            const auto matches = ligand::match_allen_rows(copy, rows);
            std::vector<const OEChem::OEBondBase*> same_bonds;
            for (const ligand::BondMatch& match : matches) {
                same_bonds.push_back(full_bonds[match.bond->GetIdx()]);
            }
            const auto expected = ligand::first_matching_rows(full, same_bonds, rows);
            std::vector<int> expected_numbers;
            for (const data::AllenRow* row : expected) {
                expected_numbers.push_back(row == nullptr ? 0 : row->row);
            }
            EXPECT_EQ(row_numbers(matches), expected_numbers);
        }
    }
}

TEST(AllenRows, EveryUsableRowHasAnExampleInTableOrder) {
    const auto rows = data::allen_rows();
    ASSERT_EQ(rows.size(), ALLEN_EXAMPLES.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        EXPECT_EQ(rows.begin()[i].row, ALLEN_EXAMPLES.at(i).row);
    }
}

TEST(AllenRows, EveryUsableRowWinsForItsExample) {
    std::vector<std::string> failures;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        for (const bool explicit_hydrogens : {false, true}) {
            const int winner = winning_row_for(example.example_smiles, explicit_hydrogens);
            if (winner != example.row) {
                failures.push_back("row " + std::to_string(example.row) + " example " +
                                   example.example_smiles +
                                   (explicit_hydrogens ? " (explicit H)" : "") + ": won by row " +
                                   std::to_string(winner));
            }
        }
    }
    EXPECT_TRUE(failures.empty()) << ::testing::PrintToString(failures);
}

TEST(AllenRows, NegativeExamplesDoNotWin) {
    std::vector<std::string> failures;
    for (const AllenExample& example : ALLEN_EXAMPLES) {
        if (std::string(example.negative_smiles).empty()) {
            continue;
        }
        for (const bool explicit_hydrogens : {false, true}) {
            if (winning_row_for(example.negative_smiles, explicit_hydrogens) == example.row) {
                failures.push_back("row " + std::to_string(example.row) +
                                   " wins for its negative " + example.negative_smiles);
            }
        }
    }
    EXPECT_TRUE(failures.empty()) << ::testing::PrintToString(failures);
}

} // namespace OEHEALTH::test
```

`UnnamedAtomsAreEligible` expects rows 4 and 2: both carbons of ethanol are four-coordinate, so row 4 wins the C–C bond, and row 2 wins the C–O bond.

Add `test_allen_matcher.cpp` to the test executable's list.

- [ ] **Step 2: Run the tests to see them fail**

Run: `cmake --build build/debug -j8`
Expected: compile error: `ligand/allen_matcher.h` does not exist.

- [ ] **Step 3: Write the matcher**

Create `src/ligand/allen_matcher.h`:

```cpp
#ifndef OEHEALTH_SRC_LIGAND_ALLEN_MATCHER_H
#define OEHEALTH_SRC_LIGAND_ALLEN_MATCHER_H

#include "data/allen_1987.h"
#include "ligand/working_copy.h"

#include <oechem.h>

#include <vector>

namespace OEHEALTH::ligand {

/// \brief An eligible small-molecule bond and the Allen row that describes it.
struct BondMatch {
    /// A bond of the original molecule.
    const OEChem::OEBondBase* bond;
    /// The first matching row, or nullptr when none matches.
    const data::AllenRow* row;
};

/// \brief Replace a molecule's aromaticity with OEChem's OpenEye model.
///
/// The Allen patterns are written for this model, so every molecule they are
/// matched against gets it, however it was read.
void assign_openeye_aromaticity(OEChem::OEMolBase& mol);

/// \brief For each bond, the first row in ``rows`` whose pattern matches it, or nullptr.
///
/// A row matches a bond when a match of its pattern puts the atoms mapped 1
/// and 2 on the bond's two atoms, in either order. ``mol`` must carry OpenEye
/// aromaticity. Throws std::logic_error when any row's SMARTS does not parse,
/// which is a defect in the generated table; every row is compiled before
/// matching starts, so the error does not depend on the molecule.
std::vector<const data::AllenRow*> first_matching_rows(
    const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEBondBase*>& bonds,
    data::RowSpan<data::AllenRow> rows);

/// \brief The eligible bonds, in original bond-index order, each with its first matching row.
///
/// A bond is eligible when at least one of its atoms is in a small-molecule
/// residue, neither atom is a hydrogen or a metal, and neither repeats an
/// earlier atom name in its small-molecule residue. Each bond appears once,
/// however many small-molecule residues it joins.
std::vector<BondMatch> match_allen_rows(const WorkingCopy& copy,
                                        data::RowSpan<data::AllenRow> rows = data::allen_rows());

} // namespace OEHEALTH::ligand

#endif // OEHEALTH_SRC_LIGAND_ALLEN_MATCHER_H
```

Create `src/ligand/allen_matcher.cpp`:

```cpp
#include "ligand/allen_matcher.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace OEHEALTH::ligand {

namespace {

bool is_eligible(const WorkingCopy& copy, const OEChem::OEBondBase* bond) {
    const OEChem::OEAtomBase* begin = bond->GetBgn();
    const OEChem::OEAtomBase* end = bond->GetEnd();
    if (!copy.IsSmallMoleculeAtom(begin) && !copy.IsSmallMoleculeAtom(end)) {
        return false;
    }
    for (const OEChem::OEAtomBase* atom : {begin, end}) {
        if (atom->IsHydrogen() || atom->IsMetal() || copy.IsDuplicateName(atom)) {
            return false;
        }
    }
    return true;
}

} // namespace

void assign_openeye_aromaticity(OEChem::OEMolBase& mol) {
    OEChem::OEClearAromaticFlags(mol);
    OEChem::OEAssignAromaticFlags(mol, OEChem::OEAroModel::OpenEye);
}

std::vector<const data::AllenRow*> first_matching_rows(
    const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEBondBase*>& bonds,
    data::RowSpan<data::AllenRow> rows) {
    // Compile every row first: a broken row must fail every call, not only
    // the calls that happen to reach it.
    std::vector<OEChem::OESubSearch> searches(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const data::AllenRow& row = rows.begin()[i];
        if (!searches[i].Init(row.smarts)) {
            throw std::logic_error("Allen row " + std::to_string(row.row) +
                                   " has an invalid SMARTS: " + row.smarts);
        }
        // The default limit of 1024 matches would leave bonds of large
        // molecules unmatched without any error.
        searches[i].SetMaxMatches(0);
    }

    std::vector<const data::AllenRow*> found(bonds.size(), nullptr);
    std::unordered_map<const OEChem::OEBondBase*, std::size_t> pending;
    for (std::size_t i = 0; i < bonds.size(); ++i) {
        pending.emplace(bonds[i], i);
    }
    for (std::size_t i = 0; i < rows.size() && !pending.empty(); ++i) {
        for (OESystem::OEIter<OEChem::OEMatchBase> match = searches[i].Match(mol); match;
             ++match) {
            const OEChem::OEAtomBase* first = nullptr;
            const OEChem::OEAtomBase* second = nullptr;
            for (OESystem::OEIter<OEChem::OEMatchPair<OEChem::OEAtomBase>> pair = match->GetAtoms();
                 pair; ++pair) {
                if (pair->pattern->GetMapIdx() == 1) {
                    first = pair->target;
                } else if (pair->pattern->GetMapIdx() == 2) {
                    second = pair->target;
                }
            }
            if (first == nullptr || second == nullptr) {
                continue;
            }
            const auto entry = pending.find(first->GetBond(second));
            if (entry != pending.end()) {
                found[entry->second] = &rows.begin()[i];
                pending.erase(entry);
            }
        }
    }
    return found;
}

std::vector<BondMatch> match_allen_rows(const WorkingCopy& copy,
                                        data::RowSpan<data::AllenRow> rows) {
    std::vector<const OEChem::OEBondBase*> copy_bonds;
    std::vector<BondMatch> matches;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = copy.GetMolecule().GetBonds(); bond; ++bond) {
        const OEChem::OEBondBase* original = copy.GetOriginalBond(bond);
        if (is_eligible(copy, original)) {
            copy_bonds.push_back(bond);
            matches.push_back({original, nullptr});
        }
    }
    const auto found = first_matching_rows(copy.GetMolecule(), copy_bonds, rows);
    for (std::size_t i = 0; i < matches.size(); ++i) {
        matches[i].row = found[i];
    }
    std::sort(matches.begin(), matches.end(), [](const BondMatch& a, const BondMatch& b) {
        return a.bond->GetIdx() < b.bond->GetIdx();
    });
    return matches;
}

} // namespace OEHEALTH::ligand
```

Add `src/ligand/allen_matcher.cpp` to `OEHEALTH_SOURCES`.

- [ ] **Step 4: Run the tests**

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='FirstMatchingRows.*:AllenMatcher.*:AllenRows.*'`
Expected: all pass. The two `InvalidSmarts` tests print OEChem SMARTS parse errors; that output is expected. The `AllenRows` tests pass trivially until curation adds rows.

Run: `ctest --test-dir build/debug --output-on-failure -j8`
Expected: all pass.

- [ ] **Step 5: Lint**

Run clang-format and clang-tidy on `src/ligand/allen_matcher.h`, `src/ligand/allen_matcher.cpp` and `tests/cpp/test_allen_matcher.cpp`.
Expected: clean.

- [ ] **Step 6: Commit**

```bash
git add src/ligand/allen_matcher.h src/ligand/allen_matcher.cpp tests/cpp/test_allen_matcher.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git commit -m "Match small-molecule bonds to Allen rows"
```

---

### Task 6: Check the pattern rules in Python

**Risk tier:** standard — test code that enforces the reach rule every curated pattern must satisfy.

**Depends on:** Task 1

**Files:**
- Modify: `tests/python/test_allen_table.py`

**Interfaces:**
- Consumes: `load_rows()` in `tests/python/test_allen_table.py` (Task 1).
- Produces: `pattern_problems(smarts: str) -> list[str]` and `mapped_bond_problem(smiles: str) -> str | None` in `tests/python/test_allen_table.py`, and the tests `test_usable_rows_follow_the_pattern_rules` and `test_examples_map_one_bond`, which every curation task runs.

**Mirror:** `tests/python/test_generate_engh_huber.py:26-41` for test shape.

- [ ] **Step 1: Write the rule tests and the rule code**

Append to `tests/python/test_allen_table.py`:

```python
FORBIDDEN = (
    (re.compile(r"\[(?:\d*H|#1)(?=[\];:+\-])"), "a hydrogen atom"),
    (re.compile(r"\[[^\]]*D"), "the D primitive"),
)


def recursive_parts(smarts: str) -> tuple[str, list[tuple[int, str]]]:
    """Replace each top-level $(...) with '*'.

    Returns the rewritten pattern and, for each recursive part, its position in
    the rewritten pattern and its text.
    """
    out: list[str] = []
    parts: list[tuple[int, str]] = []
    i = 0
    while i < len(smarts):
        if smarts.startswith("$(", i):
            depth = 0
            j = i + 1
            while True:
                if smarts[j] == "(":
                    depth += 1
                elif smarts[j] == ")":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            parts.append((len("".join(out)), smarts[i + 2 : j]))
            out.append("*")
            i = j + 1
        else:
            out.append(smarts[i])
            i += 1
    return "".join(out), parts


def parse_query(smarts: str) -> Any:
    """Parse SMARTS into an OEQMol, failing the test when it does not parse."""
    from openeye import oechem

    query = oechem.OEQMol()
    assert oechem.OEParseSmarts(query, smarts), smarts
    return query


def distances_from_bond(query: Any) -> dict[int, int]:
    """Bond distance of every query atom from the nearer of the atoms mapped 1 and 2."""
    atoms = {atom.GetIdx(): atom for atom in query.GetAtoms()}
    start = [idx for idx, atom in atoms.items() if atom.GetMapIdx() in (1, 2)]
    distance = {idx: 0 for idx in start}
    frontier = list(start)
    while frontier:
        following = []
        for idx in frontier:
            for nbr in atoms[idx].GetAtoms():
                if nbr.GetIdx() not in distance:
                    distance[nbr.GetIdx()] = distance[idx] + 1
                    following.append(nbr.GetIdx())
        frontier = following
    return distance


def is_single_ring(query: Any) -> bool:
    """Whether every atom of a query lies on one cycle and nothing else."""
    atoms = list(query.GetAtoms())
    return (
        len(atoms) >= 3
        and query.NumBonds() == len(atoms)
        and all(sum(1 for _ in atom.GetAtoms()) == 2 for atom in atoms)
    )


def anchor_distance(rewritten: str, position: int) -> int:
    """Distance from the bond of the bracket atom holding a recursive part at ``position``."""
    close = rewritten.index("]", position)
    bracket = rewritten[rewritten.rindex("[", 0, position) : close + 1]
    mapped = re.search(r":(\d+)\]$", bracket)
    if mapped is not None and mapped.group(1) in ("1", "2"):
        return 0
    marked = rewritten[:close] + ":9" + rewritten[close:]
    query = parse_query(marked)
    distance = distances_from_bond(query)
    return next(distance[atom.GetIdx()] for atom in query.GetAtoms() if atom.GetMapIdx() == 9)


def pattern_problems(smarts: str) -> list[str]:
    """Return every pattern rule a SMARTS breaks (see "Curating Allen rows" in Plan 1)."""
    from openeye import oechem

    problems = [what for pattern, what in FORBIDDEN if pattern.search(smarts)]
    if not oechem.OESubSearch(smarts).IsValid():
        return [*problems, "does not parse"]
    rewritten, parts = recursive_parts(smarts)
    query = parse_query(rewritten)
    maps = [atom.GetMapIdx() for atom in query.GetAtoms() if atom.GetMapIdx()]
    if sorted(maps) != [1, 2]:
        return [*problems, f"map numbers are {sorted(maps)}, expected exactly 1 and 2"]
    first, second = (
        next(atom for atom in query.GetAtoms() if atom.GetMapIdx() == n) for n in (1, 2)
    )
    if first.GetBond(second) is None:
        problems.append("atoms 1 and 2 are not bonded")
    if max(distances_from_bond(query).values()) > 2:
        problems.append("an atom lies more than two bonds from the bond")
    for position, text in parts:
        if "$(" in text:
            problems.append("nested recursive SMARTS")
            continue
        part = parse_query(text)
        first_atom = next(iter(part.GetAtoms()))
        radius_one = all(
            atom.GetIdx() == first_atom.GetIdx() or first_atom.GetBond(atom) is not None
            for atom in part.GetAtoms()
        )
        if not (radius_one or is_single_ring(part)):
            problems.append(f"recursive part $({text}) is neither within one bond nor one ring")
        if anchor_distance(rewritten, position) > 1:
            problems.append(f"recursive part $({text}) sits more than one bond from the bond")
    return problems


def mapped_bond_problem(smiles: str) -> str | None:
    """Return why a SMILES lacks a bond between atoms mapped 1 and 2, or None."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    if not oechem.OESmilesToMol(mol, smiles):
        return "does not parse"
    mapped = [atom for atom in mol.GetAtoms() if atom.GetMapIdx()]
    if sorted(atom.GetMapIdx() for atom in mapped) != [1, 2]:
        return "map numbers are not exactly 1 and 2"
    if mapped[0].GetBond(mapped[1]) is None:
        return "atoms 1 and 2 are not bonded"
    return None


@pytest.mark.parametrize(
    "smarts",
    [
        "[c:1]:[c:2]",
        "[CX4;!$(C(~[!#6;!#1])~[!#6;!#1]):1]-[OX2H1:2]",
        "[c;$(c1aaaaa1):1]-[NX3:2]",
        "[CH2X4:1](-[#6])-[Cl:2]",
        "[#6X4:1]-[#6X3:2](=O)-[OX2]-[#6]",
        "[CX4:1]-[CX4:2]-[CX4]-[!#1]",
    ],
)
def test_pattern_rules_accept(smarts: str) -> None:
    assert pattern_problems(smarts) == []


@pytest.mark.parametrize(
    ("smarts", "problem"),
    [
        ("[C:1]-[H:2]", "a hydrogen atom"),
        ("[CD3:1]-[C:2]", "the D primitive"),
        ("[C:1]-[C:3]", "map numbers"),
        ("[C:1].[C:2]", "not bonded"),
        ("[C:1]-[C:2]-C-C-C", "more than two bonds"),
        ("[C:1]-[C:2]-[C;$(CCC)]", "neither within one bond nor one ring"),
        ("[C:1]-[C:2]-C-[C;$(C=O)]", "more than one bond from the bond"),
        ("[C;$(C[C;$(C=O)]):1]-[C:2]", "nested"),
    ],
)
def test_pattern_rules_reject(smarts: str, problem: str) -> None:
    assert any(problem in found for found in pattern_problems(smarts))


@pytest.mark.parametrize(
    ("smiles", "problem"),
    [
        ("C[CH2:1][Cl:2]", None),
        ("C[CH2:1]C[Cl:2]", "not bonded"),
        ("C[CH2:1][Cl:3]", "map numbers"),
    ],
)
def test_mapped_bond_problem(smiles: str, problem: str | None) -> None:
    found = mapped_bond_problem(smiles)
    if problem is None:
        assert found is None
    else:
        assert found is not None and problem in found


def test_usable_rows_follow_the_pattern_rules() -> None:
    problems = {
        row["row"]: found
        for row in load_rows()
        if row["use"] == "yes" and (found := pattern_problems(row["smarts"]))
    }
    assert problems == {}


def test_examples_map_one_bond() -> None:
    problems = {}
    for row in load_rows():
        if row["use"] != "yes":
            continue
        for name in ("example_smiles", "negative_smiles"):
            if row[name] and (problem := mapped_bond_problem(row[name])):
                problems[f"{row['row']} {name}"] = problem
    assert problems == {}
```

Correction (2026-11-24): the recursion rule in `pattern_problems` above (every atom of a recursive part within one bond of its first atom, or a single ring) was superseded by the first Correction (2026-11-23) under "Curating Allen rows", "What a row needs" (the owner's Task 15 decision): a recursive part on atom 1 or atom 2 may reach two bonds from its own first atom. The "Pattern rules" section and `tests/python/test_allen_table.py` give the current rule.

Add `from typing import Any` to the file's imports.

- [ ] **Step 2: Run the tests**

Run: `PYTHONPATH=python "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)" -m pytest tests/python/test_allen_table.py -q`
Expected: all pass. The rule code was run against these accept and reject cases on 2026-11-21 and behaved as the tests expect. No row is usable yet, so the two table-wide tests pass trivially.

To confirm the rule tests can fail, change `> 2` to `> 3` in `pattern_problems`, run the file, see `test_pattern_rules_reject[[C:1]-[C:2]-C-C-C-more than two bonds]` fail, and change it back.

- [ ] **Step 3: Lint**

Run: `ruff check . && ruff format --check scripts tests/python && mypy --python-executable "$(sed -n 's/^Python3_EXECUTABLE:[A-Z]*=//p' build/debug/CMakeCache.txt)"`
Expected: clean.

- [ ] **Step 4: Commit**

```bash
git add tests/python/test_allen_table.py
git commit -m "Check Allen patterns against the reach and hydrogen rules"
```

---

### Task 7: Write Allen rows 1 to 71 (As(3)-As(3) to Br-Te)

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 8.

**Depends on:** Task 5, Task 6

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 1-71)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 1-71 decided; `CURATED_ROWS` includes `range(1, 72)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S5 and S6; 45 of them wait for curation, and the rest were decided in Task 1. Many As, B and Br rows describe one or two coordination environments with an unqualified `X`; express them through coordination counts.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 1 to 71.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(1, 72)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 1-71: As(3)-As(3) to Br-Te"
```

---

### Task 8: Review Allen rows 1 to 71

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 7

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 1-71)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 1-71 from Task 7.
- Produces: rows 1-71 reviewed; `REVIEWED_ROWS` includes `range(1, 72)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Many As, B and Br rows describe one or two coordination environments with an unqualified `X`; express them through coordination counts.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 1 to 71.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(1, 72)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 1-71"
```

---

### Task 9: Write Allen rows 72 to 128 (Csp3-Csp3 to Csp3-Csp2)

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 10.

**Depends on:** Task 8

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 72-128)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 72-128 decided; `CURATED_ROWS` includes `range(72, 129)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S6 and S7; 57 of them wait for curation, and the rest were decided in Task 1. The Csp3–Csp3 rows separate ring sizes and substitution (`C*`, `C#`). Rows 107, 109, 118, 119 and 124 were attested from the page image in Task 1, so read their text from the image.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 72 to 128.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(72, 129)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 72-128: Csp3-Csp3 to Csp3-Csp2"
```

---

### Task 10: Review Allen rows 72 to 128

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 9

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 72-128)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 72-128 from Task 9.
- Produces: rows 72-128 reviewed; `REVIEWED_ROWS` includes `range(72, 129)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. The Csp3–Csp3 rows separate ring sizes and substitution (`C*`, `C#`). Rows 107, 109, 118, 119 and 124 were attested from the page image in Task 1, so read their text from the image.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 72 to 128.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(72, 129)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 72-128"
```

---

### Task 11: Write Allen rows 129 to 183 (Csp3-Car to Csp1-Csp1)

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 12.

**Depends on:** Task 10

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 129-183)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 129-183 decided; `CURATED_ROWS` includes `range(129, 184)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S7 and S8; 55 of them wait for curation, and the rest were decided in Task 1. Conjugation and ring context separate many rows. Rows 129, 130 and 133 were attested from the page image in Task 1, so read their text from the image.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 129 to 183.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(129, 184)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 129-183: Csp3-Car to Csp1-Csp1"
```

---

### Task 12: Review Allen rows 129 to 183

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 11

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 129-183)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 129-183 from Task 11.
- Produces: rows 129-183 reviewed; `REVIEWED_ROWS` includes `range(129, 184)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Conjugation and ring context separate many rows. Rows 129, 130 and 133 were attested from the page image in Task 1, so read their text from the image.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 129 to 183.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(129, 184)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 129-183"
```

---

### Task 13: Write Allen rows 184 to 241 (Csp2=Csp2 to Car≃Car)

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 14.

**Depends on:** Task 12

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 184-241)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 184-241 decided; `CURATED_ROWS` includes `range(184, 242)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S8 and S9; 58 of them wait for curation, and the rest were decided in Task 1. Several C=C rows depend on conformation and may be `distinguished by geometry`. The aromatic rows name positions in fused ring systems (naphthalene, anthracene, pyridinium); use Figure 6 on page S4 for the numbering.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 184 to 241.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(184, 242)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 184-241: Csp2=Csp2 to Car≃Car"
```

---

### Task 14: Review Allen rows 184 to 241

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 13

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 184-241)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 184-241 from Task 13.
- Produces: rows 184-241 reviewed; `REVIEWED_ROWS` includes `range(184, 242)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Several C=C rows depend on conformation and may be `distinguished by geometry`. The aromatic rows name positions in fused ring systems (naphthalene, anthracene, pyridinium); use Figure 6 on page S4 for the numbering.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 184 to 241.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(184, 242)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 184-241"
```

---

### Task 15: Write Allen rows 242 to 293 (Csp1≡Csp1 to Csp3-N(4))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 16.

**Depends on:** Task 14

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 242-293)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 242-293 decided; `CURATED_ROWS` includes `range(242, 294)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S9; 41 of them wait for curation, and the rest were decided in Task 1. Rows 277 to 286 (C–H, row 279 among them) are already `no`. The Csp3–Cl rows "omit 1,2-dichlorides" and need negative examples. Row 262 (Car–Cl, o-Cl2) prints a median above its upper quartile in the paper itself; it stays as printed.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 242 to 293.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(242, 294)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 242-293: Csp1≡Csp1 to Csp3-N(4)"
```

---

### Task 16: Review Allen rows 242 to 293

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 15

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 242-293)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 242-293 from Task 15.
- Produces: rows 242-293 reviewed; `REVIEWED_ROWS` includes `range(242, 294)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Rows 277 to 286 (C–H, row 279 among them) are already `no`. The Csp3–Cl rows "omit 1,2-dichlorides" and need negative examples. Row 262 (Car–Cl, o-Cl2) prints a median above its upper quartile in the paper itself; it stays as printed.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 242 to 293.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(242, 294)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 242-293"
```

---

### Task 17: Write Allen rows 294 to 347 (Csp3-N(3) to Car-N(4))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 18.

**Depends on:** Task 16

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 294-347)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 294-347 decided; `CURATED_ROWS` includes `range(294, 348)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S10; 54 of them wait for curation, and the rest were decided in Task 1. Many C–N rows split planar from pyramidal nitrogen (Figure 4 on page S2 shows why); those are `distinguished by geometry` unless an overall row covers them. Row 312 ("1,2-dinitro omitted") needs a negative example. Rows 312 and 325 were attested from the page image in Task 1.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 294 to 347.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(294, 348)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 294-347: Csp3-N(3) to Car-N(4)"
```

---

### Task 18: Review Allen rows 294 to 347

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 17

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 294-347)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 294-347 from Task 17.
- Produces: rows 294-347 reviewed; `REVIEWED_ROWS` includes `range(294, 348)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Many C–N rows split planar from pyramidal nitrogen (Figure 4 on page S2 shows why); those are `distinguished by geometry` unless an overall row covers them. Row 312 ("1,2-dinitro omitted") needs a negative example. Rows 312 and 325 were attested from the page image in Task 1.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 294 to 347.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(294, 348)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 294-347"
```

---

### Task 19: Write Allen rows 348 to 386 (Car-N(3) to Csp1≡N(1))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 20.

**Depends on:** Task 18

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 348-386)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 348-386 decided; `CURATED_ROWS` includes `range(348, 387)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S10 and S11; 39 of them wait for curation, and the rest were decided in Task 1. Planar and pyramidal nitrogen again separate rows; amides, imines and nitriles follow.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 348 to 386.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(348, 387)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 348-386: Car-N(3) to Csp1≡N(1)"
```

---

### Task 20: Review Allen rows 348 to 386

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 19

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 348-386)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 348-386 from Task 19.
- Produces: rows 348-386 reviewed; `REVIEWED_ROWS` includes `range(348, 387)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Planar and pyramidal nitrogen again separate rows; amides, imines and nitriles follow.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 348 to 386.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(348, 387)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 348-386"
```

---

### Task 21: Write Allen rows 387 to 446 (Csp3-O(2))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 22.

**Depends on:** Task 20

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 387-446)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 387-446 decided; `CURATED_ROWS` includes `range(387, 447)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S11 and S12; 60 of them wait for curation, and the rest were decided in Task 1. Ethers, alcohols, esters and sugars (pyranose and furanose ring positions); `C*` is common here.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 387 to 446.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(387, 447)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 387-446: Csp3-O(2)"
```

---

### Task 22: Review Allen rows 387 to 446

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 21

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 387-446)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 387-446 from Task 21.
- Produces: rows 387-446 reviewed; `REVIEWED_ROWS` includes `range(387, 447)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Ethers, alcohols, esters and sugars (pyranose and furanose ring positions); `C*` is common here.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 387 to 446.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(387, 447)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 387-446"
```

---

### Task 23: Write Allen rows 447 to 505 (Csp2-O(2) to Csp2=O(1))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 24.

**Depends on:** Task 22

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 447-505)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 447-505 decided; `CURATED_ROWS` includes `range(447, 506)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S12 and S13; 59 of them wait for curation, and the rest were decided in Task 1. Esters, acids and phenols, then carbonyls: ketones, acids, carboxylates (delocalized: write `~`), esters, amides, lactones and quinones. Row 457 was attested from the page image in Task 1.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 447 to 505.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(447, 506)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 447-505: Csp2-O(2) to Csp2=O(1)"
```

---

### Task 24: Review Allen rows 447 to 505

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 23

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 447-505)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 447-505 from Task 23.
- Produces: rows 447-505 reviewed; `REVIEWED_ROWS` includes `range(447, 506)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Esters, acids and phenols, then carbonyls: ketones, acids, carboxylates (delocalized: write `~`), esters, amides, lactones and quinones. Row 457 was attested from the page image in Task 1.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 447 to 505.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(447, 506)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 447-505"
```

---

### Task 25: Write Allen rows 506 to 568 (Csp3-P(4) to Car-Si(4))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 26.

**Depends on:** Task 24

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 506-568)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 506-568 decided; `CURATED_ROWS` includes `range(506, 569)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S13 and S14; 60 of them wait for curation, and the rest were decided in Task 1. Carbon to phosphorus, sulfur, selenium and silicon; oxidation state at P and S (sulfide, sulfoxide, sulfone) separates many rows.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 506 to 568.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(506, 569)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 506-568: Csp3-P(4) to Car-Si(4)"
```

---

### Task 26: Review Allen rows 506 to 568

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 25

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 506-568)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 506-568 from Task 25.
- Produces: rows 506-568 reviewed; `REVIEWED_ROWS` includes `range(506, 569)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. Carbon to phosphorus, sulfur, selenium and silicon; oxidation state at P and S (sulfide, sulfoxide, sulfone) separates many rows.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 506 to 568.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(506, 569)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 506-568"
```

---

### Task 27: Write Allen rows 569 to 640 (Csp1-Si(4) to N(3)=O(1))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 28.

**Depends on:** Task 26

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 569-640)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 569-640 decided; `CURATED_ROWS` includes `range(569, 641)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S14 and S15; 55 of them wait for curation, and the rest were decided in Task 1. The last carbon rows, then bonds between heteroatoms. Rows 595 to 599 (H–N, H–O) are already `no`. Nitro groups are delocalized. Row 639 (aryl nitro N=O) prints a median above its upper quartile in the paper itself; it stays as printed.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 569 to 640.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(569, 641)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 569-640: Csp1-Si(4) to N(3)=O(1)"
```

---

### Task 28: Review Allen rows 569 to 640

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 27

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 569-640)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 569-640 from Task 27.
- Produces: rows 569-640 reviewed; `REVIEWED_ROWS` includes `range(569, 641)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. The last carbon rows, then bonds between heteroatoms. Rows 595 to 599 (H–N, H–O) are already `no`. Nitro groups are delocalized. Row 639 (aryl nitro N=O) prints a median above its upper quartile in the paper itself; it stays as printed.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 569 to 640.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(569, 641)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 569-640"
```

---

### Task 29: Write Allen rows 641 to 703 (N(3)-P(4) to O(2)-S(4))

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 30.

**Depends on:** Task 28

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 641-703)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 641-703 decided; `CURATED_ROWS` includes `range(641, 704)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S15 and S16; 56 of them wait for curation, and the rest were decided in Task 1. N–P, N–S, O–P and O–S rows, with many delocalized bonds (sulfonyl, phosphate). Row 693 was attested from the page image in Task 1.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 641 to 703.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(641, 704)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 641-703: N(3)-P(4) to O(2)-S(4)"
```

---

### Task 30: Review Allen rows 641 to 703

**Risk tier:** standard — independent check of curated data that sets reference lengths.

**Depends on:** Task 29

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 641-703)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`)

**Interfaces:**
- Consumes: rows 641-703 from Task 29.
- Produces: rows 641-703 reviewed; `REVIEWED_ROWS` includes `range(641, 704)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. N–P, N–S, O–P and O–S rows, with many delocalized bonds (sulfonyl, phosphate). Row 693 was attested from the page image in Task 1.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 641 to 703.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(641, 704)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 641-703"
```

---

### Task 31: Write Allen rows 704 to 742 (O(1)=S(4) to Te-Te)

**Risk tier:** standard — curated data that sets reference lengths, reviewed in Task 32.

**Depends on:** Task 30

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 704-742)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`CURATED_ROWS`)

**Interfaces:**
- Consumes: the CSV columns (Task 1), the generator (Task 2), the `AllenRows.*` tests (Task 5) and the pattern rules (Task 6).
- Produces: rows 704-742 decided; `CURATED_ROWS` includes `range(704, 743)`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. The rows are on pages S16 and S17; 31 of them wait for curation, and the rest were decided in Task 1. S=O, S–S, Se and Te rows; delocalized sulfonyl and sulfate oxygens need `~` with an environment that fixes the group.

- [ ] **Step 2: Decide the rows**

Follow "Author task steps" 1 to 3 for rows 704 to 742.

- [ ] **Step 3: Record the range, regenerate and test**

Follow "Author task steps" 4 to 7 with `range(704, 743)`.

- [ ] **Step 4: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Curate Allen rows 704-742: O(1)=S(4) to Te-Te"
```

---

### Task 32: Review Allen rows 704 to 742 and check full coverage

**Risk tier:** standard — independent check of curated data that sets reference lengths, and the test that closes the table.

**Depends on:** Task 31

**Files:**
- Modify: `src/data/allen_1987_organic_bonds.csv` (rows 704-742)
- Modify (generated): `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`
- Modify: `tests/python/test_allen_table.py` (`REVIEWED_ROWS`, one new test)

**Interfaces:**
- Consumes: rows 704-742 from Task 31.
- Produces: rows 704-742 reviewed; `REVIEWED_ROWS` includes `range(704, 743)`; the test `test_every_row_is_curated_and_reviewed`.

- [ ] **Step 1: Read the procedure**

Read "Curating Allen rows" in this plan in full. You did not write these rows; check them as a reviewer. S=O, S–S, Se and Te rows; delocalized sulfonyl and sulfate oxygens need `~` with an environment that fixes the group.

- [ ] **Step 2: Review and fix**

Follow "Review task steps" 1 to 5 for rows 704 to 742.

- [ ] **Step 3: Add the coverage test**

Append to `tests/python/test_allen_table.py`:

```python
def test_every_row_is_curated_and_reviewed() -> None:
    numbers = set(range(1, 743))
    assert {n for span in CURATED_ROWS for n in span} == numbers
    assert {n for span in REVIEWED_ROWS for n in span} == numbers
    assert all(row["reason"] != PENDING_REASON for row in load_rows())
```

- [ ] **Step 4: Record the range, regenerate and test**

Follow "Review task steps" 6 and 7 with `range(704, 743)`. Then run the full suites: `ctest --test-dir build/debug --output-on-failure -j8` and the full pytest command, and, with `OEHEALTH_ALLEN_PDF` set to `$ALLEN_SOURCE/p298700000s1.pdf`, the PDF check test.
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add src/data/allen_1987_organic_bonds.csv src/data/allen_1987.cpp tests/cpp/allen_1987_examples.h tests/python/test_allen_table.py
git commit -m "Review Allen rows 704-742 and require every row to be curated and reviewed"
```

---

### Task 33: Pin the Allen matches on the fixtures

**Risk tier:** standard — checks the finished table against real structures and may correct curated rows.

**Depends on:** Task 32

**Files:**
- Modify: `tests/cpp/test_allen_matcher.cpp`
- Modify (only if a row is wrong): `src/data/allen_1987_organic_bonds.csv`, `src/data/allen_1987.cpp`, `tests/cpp/allen_1987_examples.h`

**Interfaces:**
- Consumes: `FIXTURE_BONDS`, `read_test_molecule`, `ligand::match_allen_rows` (Task 5); the curated table (Tasks 7 to 32).
- Produces: the test `AllenMatcher.FixtureMatchCountsWithTheCuratedTable`.

- [ ] **Step 1: List the unmatched bonds**

Add this temporary test at the end of `tests/cpp/test_allen_matcher.cpp` (before the closing namespace), with `#include <iostream>` among the standard headers:

```cpp
// Temporary: lists every eligible fixture bond no usable row matches. Delete before committing.
TEST(AllenMatcher, ListUnmatchedBonds) {
    for (const FixtureBonds& fixture : FIXTURE_BONDS) {
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, fixture.file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        std::size_t matched = 0;
        for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
            if (match.row != nullptr) {
                ++matched;
                continue;
            }
            const OEChem::OEAtomBase* a = match.bond->GetBgn();
            const OEChem::OEAtomBase* b = match.bond->GetEnd();
            const OEChem::OEBondBase* copy_bond = copy.GetCopyAtom(a)->GetBond(copy.GetCopyAtom(b));
            std::cout << fixture.file << " " << OEChem::OEAtomGetResidue(a).GetName() << " "
                      << OEChem::OEAtomGetResidue(a).GetResidueNumber() << " " << a->GetName()
                      << "(" << OEChem::OEGetAtomicSymbol(a->GetAtomicNum()) << ")-"
                      << b->GetName() << "(" << OEChem::OEGetAtomicSymbol(b->GetAtomicNum())
                      << ") order " << match.bond->GetOrder()
                      << (copy_bond->IsAromatic() ? " aromatic" : "") << "\n";
        }
        std::cout << fixture.file << ": " << matched << " matched\n";
    }
}
```

Run: `cmake --build build/debug -j8 && ./build/debug/tests/cpp/oehealth_tests --gtest_filter='AllenMatcher.ListUnmatchedBonds'`

- [ ] **Step 2: Account for every unmatched bond**

For each unmatched bond, find the paper's bond type and the row that describes its environment ("Curating Allen rows" explains the notation). Then:

- If a row with `use = yes` should match it, the row's pattern or its order is wrong. Fix it as "Curating Allen rows" describes, add a molecule with this environment as a second check while you work (with `which_row.py`), regenerate, and run the `AllenRows.*` tests and the Python table tests.
- If the describing row is `use = no`, or the paper has no row for the environment, leave it unmatched.

Re-run the listing after any fix. The commit body lists each remaining unmatched environment once, with the reason (`row <N> is use = no: <reason>` or `no row in the paper`), and each corrected row as `row <N>: <change> (<why>)`.

Unknown: the matched count of each fixture, validate via the listing in Step 1 after Step 2's fixes, before Step 3 of this task.

- [ ] **Step 3: Pin the counts**

Delete `ListUnmatchedBonds` and the `<iostream>` include. Add this test, writing each fixture's matched count from the final listing in place of the `0` placeholders before running it:

```cpp
TEST(AllenMatcher, FixtureMatchCountsWithTheCuratedTable) {
    // Counts measured when the table was finished; the commit that set them
    // lists every unmatched environment and why no row covers it.
    const std::array<std::size_t, FIXTURE_BONDS.size()> matched_counts{0, 0, 0, 0, 0};
    for (std::size_t i = 0; i < FIXTURE_BONDS.size(); ++i) {
        SCOPED_TRACE(FIXTURE_BONDS.at(i).file);
        OEChem::OEGraphMol mol;
        read_test_molecule(mol, FIXTURE_BONDS.at(i).file);
        const StructureContext ctx(mol);
        const ligand::WorkingCopy copy(ctx);
        std::size_t matched = 0;
        for (const ligand::BondMatch& match : ligand::match_allen_rows(copy)) {
            matched += match.row != nullptr ? 1U : 0U;
        }
        EXPECT_EQ(matched, matched_counts.at(i));
    }
}
```

The array follows `FIXTURE_BONDS` order: 1A6M, 1IEP, 6LU7, 1IGT, STI_ideal.sdf.

- [ ] **Step 4: Run the tests and lint**

Run: `cmake --build build/debug -j8 && ctest --test-dir build/debug --output-on-failure -j8` and the full pytest command. Then clang-format and clang-tidy on `tests/cpp/test_allen_matcher.cpp`, and the Python lint commands if the CSV changed.
Expected: all pass and clean.

- [ ] **Step 5: Commit**

```bash
git add tests/cpp/test_allen_matcher.cpp
git commit -m "Pin the Allen matches on the ligand fixtures"
```

Add the CSV and both generated files to the commit if Step 2 corrected a row.
