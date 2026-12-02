# Command Line Interface Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-12-01-command-line-design.md

**Goal:** Add an `oehealth` command (`check` and `list`) that assesses every molecule of every input file and writes a table, JSON, JSON Lines or CSV report, optionally with annotated structures.

**Architecture:** A new package `python/oehealth/cli/` that `oehealth/__init__.py` never imports. `running.py` maps names to the library's suite factories and assessment classes and builds a C++ `AssessmentSuite` root; `reading.py` yields every molecule of every file; `writers.py` holds four writers that all read one record per molecule built from `oehealth.to_json`; `annotate.py` writes annotated copies; `__init__.py` holds the rich-click group and the exit-status logic.

**Tech Stack:** Python 3.11+, OpenEye Toolkits (`openeye.oechem`), the oehealth SWIG bindings, click 8 with rich-click, rich, pytest with `click.testing.CliRunner`.

## Global Constraints

- Python floor stays `requires-python = ">=3.11"`; new dependencies are exactly `rich>=13.0`, `click>=8.1` and `rich-click>=1.8`, added beside `openeye-toolkits>=2026.1` in both `pyproject.toml` and `python/pyproject.toml`.
- Console script: `[project.scripts] oehealth = "oehealth.cli:main"` in both pyproject files; `python -m oehealth.cli` also works.
- `python/oehealth/__init__.py` is not modified and never imports `oehealth.cli`.
- The C++ code is not modified. The root suite is a C++ `oehealth.AssessmentSuite`; writers only lay out the parsed `oehealth.to_json` result.
- Exit status: 0 when no molecule's root status is FAIL or ERROR (WARN too under `--fail-on warn`), 1 when one is, 2 for a usage or input problem, which takes precedence over 1.
- Messages go to stderr as `oehealth: <path>: <reason>`, never with a Python traceback.
- Run Python commands from the repository root with the main interpreter and the in-tree package: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python ...`. That interpreter already has rich 15.0.0, click 8.5.1, rich-click 1.9.9, pytest and openeye-toolkits. Never install anything into it.
- The SWIG build outputs `python/oehealth/_oehealth.so`, `python/oehealth/oehealth.py` and `python/oehealth/_build_info.py` are git-ignored. In a worktree that lacks them, copy those three files from `/Users/johnss51/Development/cpp/oehealth/python/oehealth/`; this plan changes no C++, so the copies are current.
- Every changed Python file passes `ruff format --check`, `ruff check` and `mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python` (both tools read `[tool.ruff]` and `[tool.mypy]` from `pyproject.toml`; line length 100).
- Docstrings are reStructuredText (`:param x:`, `:returns:`, `:raises X:`); comments explain why, not what.
- Never stage or commit `examples/` or `CMakeUserPresets.json`. Commit messages carry no attribution or `Co-Authored-By` line. Before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- The version bump to 0.4.0 is not part of this plan; it happens at release with `vrzn bump minor -y`.
- **Merge-expected files:** `tests/python/test_cli.py`, `python/oehealth/cli/__init__.py`, `python/oehealth/cli/writers.py`

## Grounding

- Module layout and naming: `python/oehealth/view.py:1-31`, module docstring, `from __future__ import annotations`, optional-dependency import, `__all__`, `CAPITAL_SNAKE_CASE` constants, private helpers with a leading underscore.
- Docstrings: `python/oehealth/view.py:163-188`, reStructuredText `:param:` and `:returns:` fields.
- Severity colours copied into the CLI: `python/oehealth/view.py:28-32` (`SEVERITY_COLORS`).
- Test shape: `tests/python/test_view.py:1-30` (module docstring, `DATA_DIR`, a `read` helper) and `tests/python/test_view.py:89` (tests grouped in `class Test...`); fixtures in `tests/python/conftest.py:1-30`.
- The exception a molecule without coordinates raises: `src/assessment.cpp:7-12` (`std::invalid_argument`, a Python `ValueError`).
- Packaging: `python/pyproject.toml:1-17` (setuptools, explicit `packages`), `pyproject.toml:23-29` (dependencies and the `view` extra).
- CI wheel tests: `.github/workflows/build-wheels.yml:161-165` (Linux), `:264-268` (macOS), `:407-410` (Windows, `shell: bash` at `:290`).
- README layout: `README.md:108` (`## Usage`), `README.md:298` (`## Project Structure`), `README.md:321-325` (the `python/` entries of the structure tree).
- Command-line error handling: none: no existing command-line code in the repository; the error handling below follows the spec's "Errors and exit status" section.

---

### Task 1: The cli package, name tables and `oehealth list`

**Risk tier:** high — new package, and the packaging metadata (dependencies, console script) that every released wheel carries

**Depends on:** none

**Files:**
- Create: `python/oehealth/cli/__init__.py`
- Create: `python/oehealth/cli/__main__.py`
- Create: `python/oehealth/cli/running.py`
- Create: `python/oehealth/cli/writers.py` (only `make_console` for now; Task 2 replaces it)
- Create: `tests/python/test_cli.py`
- Modify: `pyproject.toml:23-29`
- Modify: `python/pyproject.toml:9-17`

**Interfaces:**
- Produces:
  - `oehealth.cli.main`: the rich-click group (`main(prog_name="oehealth")` runs it).
  - `oehealth.cli.running.SUITES: dict[str, Callable[[int], oehealth.Assessment]]` with keys `protein_health`, `protein_geometry`, `ligand_geometry`.
  - `oehealth.cli.running.ASSESSMENTS: dict[str, Callable[[int], oehealth.Assessment]]` with the 14 assessment names; each factory takes the completeness severity (`oehealth.Severity_INFO` or `oehealth.Severity_WARNING`).
  - `oehealth.cli.running.build_root(suites: Sequence[str], assessments: Sequence[str], completeness_severity: int) -> oehealth.AssessmentSuite`.
  - `oehealth.cli.writers.make_console(stream: TextIO) -> rich.console.Console`.

**Mirror:** `python/oehealth/view.py:1-31`, module docstring, imports and `__all__`.

- [ ] **Step 1: Write the failing tests**

Create `tests/python/test_cli.py`:

```python
"""Tests for the oehealth command line (oehealth.cli)."""

import os
import subprocess
import sys
from pathlib import Path

from click.testing import CliRunner

import oehealth
from oehealth.cli import main
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root


def run(*args):
    """Invoke ``oehealth`` in-process; stdout and stderr stay separate."""
    return CliRunner().invoke(main, [str(arg) for arg in args])


class TestList:
    def test_names_every_suite_and_assessment(self):
        result = run("list")
        assert result.exit_code == 0, result.output
        for name in [*SUITES, *ASSESSMENTS]:
            assert name in result.stdout
        assert set(SUITES) == {"protein_health", "protein_geometry", "ligand_geometry"}
        assert len(ASSESSMENTS) == 14

    def test_names_match_the_library(self):
        for name, factory in [*SUITES.items(), *ASSESSMENTS.items()]:
            assert factory(oehealth.Severity_WARNING).GetName() == name


class TestRoot:
    def test_default_root_holds_protein_health_then_ligand_geometry(self):
        root = build_root([], [], oehealth.Severity_WARNING)
        assert root.GetName() == "oehealth"
        assert [child.GetName() for child in root.GetChildren()] == [
            "protein_health",
            "ligand_geometry",
        ]

    def test_named_suites_then_assessments_each_once(self):
        root = build_root(["protein_geometry"], ["clashes", "clashes"], oehealth.Severity_WARNING)
        assert [child.GetName() for child in root.GetChildren()] == ["protein_geometry", "clashes"]


def test_module_entry_point():
    env = dict(os.environ)
    package_root = str(Path(oehealth.__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))
    completed = subprocess.run(
        [sys.executable, "-m", "oehealth.cli", "--help"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "list" in completed.stdout
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: collection error, `ModuleNotFoundError: No module named 'oehealth.cli'`.

- [ ] **Step 3: Write `python/oehealth/cli/running.py`**

```python
"""Build the root suite that ``oehealth check`` runs from suite and assessment names."""

from __future__ import annotations

from collections.abc import Callable, Sequence

import oehealth

__all__ = ["ASSESSMENTS", "ROOT_DESCRIPTION", "ROOT_NAME", "SUITES", "build_root"]

ROOT_NAME = "oehealth"
ROOT_DESCRIPTION = "Assessments chosen on the oehealth command line."

# Each factory takes the completeness severity, which only the missing-atom and
# chain-break checks use; the others ignore it, so one signature serves all.
_Factory = Callable[[int], oehealth.Assessment]


def _missing_atoms(severity: int) -> oehealth.Assessment:
    options = oehealth.MissingAtomOptions()
    options.finding_severity = severity
    return oehealth.MissingAtomAssessment(options)


def _chain_breaks(severity: int) -> oehealth.Assessment:
    options = oehealth.ChainBreakOptions()
    options.finding_severity = severity
    return oehealth.ChainBreakAssessment(options)


SUITES: dict[str, _Factory] = {
    "protein_health": oehealth.make_protein_health_suite,
    "protein_geometry": lambda severity: oehealth.make_protein_geometry_suite(),
    "ligand_geometry": lambda severity: oehealth.make_ligand_geometry_suite(),
}

ASSESSMENTS: dict[str, _Factory] = {
    "atom_integrity": lambda severity: oehealth.AtomIntegrityAssessment(),
    "bond_angles": lambda severity: oehealth.BondAngleAssessment(),
    "bond_lengths": lambda severity: oehealth.BondLengthAssessment(),
    "buried_unsatisfied_hbonds": lambda severity: oehealth.BuriedUnsatisfiedHBondAssessment(),
    "ca_chirality": lambda severity: oehealth.CaChiralityAssessment(),
    "cbeta_deviation": lambda severity: oehealth.CbetaDeviationAssessment(),
    "chain_breaks": _chain_breaks,
    "clashes": lambda severity: oehealth.ClashAssessment(),
    "ligand_bond_lengths": lambda severity: oehealth.LigandBondLengthAssessment(),
    "ligand_planarity": lambda severity: oehealth.LigandPlanarityAssessment(),
    "missing_atoms": _missing_atoms,
    "peptide_omega": lambda severity: oehealth.PeptideOmegaAssessment(),
    "ramachandran": lambda severity: oehealth.RamachandranAssessment(),
    "valence": lambda severity: oehealth.ValenceAssessment(),
}


def build_root(
    suites: Sequence[str], assessments: Sequence[str], completeness_severity: int
) -> oehealth.AssessmentSuite:
    """Build the ``oehealth`` root suite for one run.

    With no names, the root holds protein_health then ligand_geometry.
    Otherwise it holds the named suites in the order given, then the named
    assessments in the order given, each name once.

    :param suites: Suite names, keys of :data:`SUITES`.
    :param assessments: Assessment names, keys of :data:`ASSESSMENTS`.
    :param completeness_severity: ``oehealth.Severity_INFO`` or
        ``oehealth.Severity_WARNING``, for the missing-atom and chain-break checks.
    :returns: The root suite.
    """
    if not suites and not assessments:
        suites = ["protein_health", "ligand_geometry"]
    children = [SUITES[name](completeness_severity) for name in dict.fromkeys(suites)]
    children += [ASSESSMENTS[name](completeness_severity) for name in dict.fromkeys(assessments)]
    return oehealth.AssessmentSuite(ROOT_NAME, ROOT_DESCRIPTION, children)
```

- [ ] **Step 4: Write `python/oehealth/cli/writers.py`**

```python
"""Report writers for ``oehealth check``: table, JSON, JSON Lines and CSV.

Every writer reads the record built by :func:`make_record`, whose ``result``
is the parsed ``oehealth.to_json`` object, so all formats agree.
"""

from __future__ import annotations

from typing import TextIO

from rich.console import Console

__all__ = ["make_console"]

# Width of a table written to a file or a pipe, where there is no terminal to
# measure; wide enough that assessment names and metrics are not wrapped.
_FILE_WIDTH = 200


def make_console(stream: TextIO) -> Console:
    """Return a rich console on a stream: coloured on a terminal, plain text elsewhere."""
    console = Console(file=stream, highlight=False)
    if not console.is_terminal:
        console.width = _FILE_WIDTH
    return console
```

- [ ] **Step 5: Write `python/oehealth/cli/__init__.py`**

```python
"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
table, JSON, JSON Lines or CSV report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import sys

import rich_click as click
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.running import ASSESSMENTS, SUITES
from oehealth.cli.writers import make_console

__all__ = ["main"]


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
def list_command() -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    console.print(suites)
    console.print(assessments)
```

- [ ] **Step 6: Write `python/oehealth/cli/__main__.py`**

```python
"""Run the oehealth command line as ``python -m oehealth.cli``."""

from oehealth.cli import main

main(prog_name="oehealth")
```

- [ ] **Step 7: Add the dependencies, the console script and the package**

In `pyproject.toml`, replace

```toml
dependencies = [
    "openeye-toolkits>=2026.1",
]

[project.optional-dependencies]
dev = ["pytest>=7.0", "vrzn>=0.1.0"]
view = ["cnotebook>=4.0"]
```

with

```toml
dependencies = [
    "openeye-toolkits>=2026.1",
    "rich>=13.0",
    "click>=8.1",
    "rich-click>=1.8",
]

[project.optional-dependencies]
dev = ["pytest>=7.0", "vrzn>=0.1.0"]
view = ["cnotebook>=4.0"]

[project.scripts]
oehealth = "oehealth.cli:main"
```

The root build needs no package list: scikit-build-core's default discovery copies the whole `python/oehealth` tree into the wheel (the published 0.3.0 wheel contains `oehealth/view.py` that way).

In `python/pyproject.toml`, replace

```toml
dependencies = [
    "openeye-toolkits>=2026.1",
]

[project.optional-dependencies]
view = ["cnotebook>=4.0"]

[tool.setuptools]
packages = ["oehealth"]
```

with

```toml
dependencies = [
    "openeye-toolkits>=2026.1",
    "rich>=13.0",
    "click>=8.1",
    "rich-click>=1.8",
]

[project.optional-dependencies]
view = ["cnotebook>=4.0"]

[project.scripts]
oehealth = "oehealth.cli:main"

[tool.setuptools]
packages = ["oehealth", "oehealth.cli"]
```

- [ ] **Step 8: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `5 passed`.

- [ ] **Step 9: Check that `import oehealth` does not load the CLI**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import sys, oehealth; assert 'oehealth.cli' not in sys.modules and 'click' not in sys.modules; print('ok')"`
Expected: `ok`.

- [ ] **Step 10: Lint, format and type-check**

Run: `ruff format --check python/oehealth/cli tests/python/test_cli.py && ruff check python/oehealth/cli tests/python/test_cli.py && mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python python/oehealth/cli tests/python/test_cli.py`
Expected: no reformatting, `All checks passed!`, `Success: no issues found`.

- [ ] **Step 11: Commit**

```bash
git add python/oehealth/cli tests/python/test_cli.py pyproject.toml python/pyproject.toml
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add the oehealth command with a list subcommand"
```

---

### Task 2: `oehealth check` with JSON and JSON Lines reports

**Risk tier:** high — writes report files and must refuse a report path that would overwrite an input

**Depends on:** Task 1

**Files:**
- Create: `python/oehealth/cli/reading.py`
- Modify (replace whole file): `python/oehealth/cli/writers.py`
- Modify (replace whole file): `python/oehealth/cli/__init__.py`
- Modify (replace whole file): `tests/python/test_cli.py`

**Interfaces:**
- Consumes: `SUITES`, `ASSESSMENTS`, `build_root` and `make_console` from Task 1.
- Produces:
  - `oehealth.cli.reading.read_molecules(paths: Sequence[str], altloc: bool, problem: Callable[[str, str], None]) -> Iterator[tuple[str, int, oechem.OEGraphMol]]`.
  - `oehealth.cli.reading.same_file(first: str, second: str) -> bool`.
  - `oehealth.cli.writers.Record = dict[str, Any]`, the `Writer` protocol (`write(record) -> None`, `close() -> None`), `make_record(source: str, index: int, mol: oechem.OEMolBase, result: Any) -> Record` with keys `source`, `index`, `title`, `result`, `JsonWriter(stream: TextIO)` and `JsonLinesWriter(stream: TextIO)`.
  - In `oehealth.cli`: `_report_problem(message: str) -> None`, `_open_report(path: str) -> TextIO`, `_make_writer(output_format: str, stream: TextIO) -> Writer`, `_check_paths(files: Sequence[str], output: str) -> None`, `_COMPLETENESS`, `_FAILING`, and the `check` command with `FILES...`, `--suite`, `--assessment`, `--completeness-severity`, `--altloc`, `--format json|jsonl`, `-o/--output` and `--fail-on`.

**Mirror:** `python/oehealth/view.py:57-64` (`_findings`), a walk over a result tree; `tests/python/test_view.py:21-29`, a helper that reads a test file.

Notes for the implementer:

- `--format` accepts only `json` and `jsonl` in this task, and defaults to `json`. Task 3 adds `table` and `csv` and makes `table` the default; every test here passes `--format` explicitly where the format matters.
- `_check_paths` runs before `_open_report`, so a report path that names an input (directly, relatively, or through a symlink) is refused before the file could be truncated.
- An input that cannot be read, and a molecule whose `Run` raises (a SMILES has no 3D coordinates), are reported through the `problem` callback; the run goes on and ends with 2. The JSON document is still closed, so it stays valid.

- [ ] **Step 1: Write the failing tests**

Replace `tests/python/test_cli.py` with:

```python
"""Tests for the oehealth command line (oehealth.cli)."""

import json
import os
import subprocess
import sys
from pathlib import Path

from click.testing import CliRunner
from openeye import oechem

import oehealth
from oehealth.cli import main
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
CRAMBIN = str(DATA_DIR / "1crn.pdb")
IMATINIB = str(DATA_DIR / "STI_ideal.sdf")
MYOGLOBIN = str(DATA_DIR / "1A6M.pdb")


def run(*args):
    """Invoke ``oehealth`` in-process; stdout and stderr stay separate."""
    return CliRunner().invoke(main, [str(arg) for arg in args])


def read_first(path):
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(str(path)), mol)
    return mol


def write_molecules(path, molecules):
    stream = oechem.oemolostream(str(path))
    for mol in molecules:
        assert oechem.OEWriteMolecule(stream, mol) == oechem.OEWriteMolReturnCode_Success
    stream.close()
    return str(path)


def distorted_imatinib():
    """STI_ideal.sdf with atom 0 moved 0.5 A: bonds 0-1 and 0-5 become ERROR outliers."""
    mol = read_first(IMATINIB)
    atom = mol.GetAtom(oechem.OEHasAtomIdx(0))
    x, y, z = mol.GetCoords(atom)
    mol.SetCoords(atom, oechem.OEFloatArray([x + 0.5, y, z]))
    return mol


def all_findings(node):
    yield from node["findings"]
    for child in node["children"]:
        yield from all_findings(child)


def copy_of_crambin(tmp_path):
    path = tmp_path / "1crn.pdb"
    path.write_bytes(Path(CRAMBIN).read_bytes())
    return path


class TestList:
    def test_names_every_suite_and_assessment(self):
        result = run("list")
        assert result.exit_code == 0, result.output
        for name in [*SUITES, *ASSESSMENTS]:
            assert name in result.stdout
        assert set(SUITES) == {"protein_health", "protein_geometry", "ligand_geometry"}
        assert len(ASSESSMENTS) == 14

    def test_names_match_the_library(self):
        for name, factory in [*SUITES.items(), *ASSESSMENTS.items()]:
            assert factory(oehealth.Severity_WARNING).GetName() == name


class TestRoot:
    def test_default_root_holds_protein_health_then_ligand_geometry(self):
        root = build_root([], [], oehealth.Severity_WARNING)
        assert root.GetName() == "oehealth"
        assert [child.GetName() for child in root.GetChildren()] == [
            "protein_health",
            "ligand_geometry",
        ]

    def test_named_suites_then_assessments_each_once(self):
        root = build_root(["protein_geometry"], ["clashes", "clashes"], oehealth.Severity_WARNING)
        assert [child.GetName() for child in root.GetChildren()] == ["protein_geometry", "clashes"]

    def test_suite_and_assessment_flags_shape_the_root(self):
        result = run(
            "check",
            CRAMBIN,
            "--format",
            "json",
            "--suite",
            "protein_geometry",
            "--assessment",
            "clashes",
        )
        assert result.exit_code == 0, result.output
        root = json.loads(result.stdout)["molecules"][0]["result"]
        assert [child["assessment"] for child in root["children"]] == [
            "protein_geometry",
            "clashes",
        ]

    def test_completeness_severity_reaches_missing_atoms(self, tmp_path):
        mol = read_first(CRAMBIN)
        for atom in mol.GetAtoms(oechem.OEHasAtomName(" OG1")):
            mol.DeleteAtom(atom)
            break
        path = write_molecules(tmp_path / "trimmed.pdb", [mol])
        for flag, severity in [("warning", "WARNING"), ("info", "INFO")]:
            result = run(
                "check",
                path,
                "--format",
                "json",
                "--assessment",
                "missing_atoms",
                "--completeness-severity",
                flag,
            )
            root = json.loads(result.stdout)["molecules"][0]["result"]
            assert [f["severity"] for f in all_findings(root)] == [severity]


class TestJson:
    def test_document_holds_the_library_result(self):
        result = run("check", CRAMBIN, "--format", "json")
        assert result.exit_code == 0, result.output
        document = json.loads(result.stdout)
        assert document["oehealth_version"] == oehealth.__version__
        assert document["schema_version"] == oehealth.JSON_SCHEMA_VERSION
        [record] = document["molecules"]
        assert (record["source"], record["index"], record["title"]) == (CRAMBIN, 0, "CRAMBIN")
        root = build_root([], [], oehealth.Severity_WARNING)
        expected = json.loads(oehealth.to_json(root.Run(read_first(CRAMBIN))))
        assert record["result"] == expected

    def test_json_lines_has_one_record_per_molecule(self, tmp_path):
        mol = read_first(IMATINIB)
        path = write_molecules(tmp_path / "two.sdf", [mol, mol])
        result = run("check", path, "--format", "jsonl")
        assert result.exit_code == 0, result.output
        lines = result.stdout.splitlines()
        assert [json.loads(line)["index"] for line in lines] == [0, 1]

    def test_output_option_writes_a_file(self, tmp_path):
        report = tmp_path / "report.json"
        result = run("check", CRAMBIN, "--format", "json", "-o", report)
        assert result.exit_code == 0, result.output
        assert result.stdout == ""
        assert json.loads(report.read_text())["molecules"][0]["title"] == "CRAMBIN"


class TestExitStatus:
    def test_warnings_pass_by_default(self):
        assert run("check", CRAMBIN, "--format", "json").exit_code == 0

    def test_fail_on_warn(self):
        assert run("check", CRAMBIN, "--format", "json", "--fail-on", "warn").exit_code == 1

    def test_error_findings_fail(self, tmp_path):
        path = write_molecules(tmp_path / "distorted.sdf", [distorted_imatinib()])
        assert run("check", path, "--format", "json").exit_code == 1

    def test_missing_file(self, tmp_path):
        result = run("check", tmp_path / "absent.pdb")
        assert result.exit_code == 2
        assert "does not exist" in result.stderr

    def test_unknown_suite(self):
        result = run("check", CRAMBIN, "--suite", "nonsense")
        assert result.exit_code == 2
        assert "nonsense" in result.stderr

    def test_empty_file_beside_a_good_one(self, tmp_path):
        empty = tmp_path / "empty.pdb"
        empty.write_text("")
        result = run("check", CRAMBIN, empty, "--format", "json")
        assert result.exit_code == 2
        assert f"{empty}: holds no molecules" in result.stderr
        assert [m["title"] for m in json.loads(result.stdout)["molecules"]] == ["CRAMBIN"]

    def test_unwritable_report(self, tmp_path):
        report = tmp_path / "absent" / "report.json"
        result = run("check", CRAMBIN, "--format", "json", "-o", report)
        assert result.exit_code == 2
        assert str(report) in result.stderr

    def test_molecule_without_coordinates(self, tmp_path):
        smiles = tmp_path / "ethanol.smi"
        smiles.write_text("CCO ethanol\n")
        result = run("check", CRAMBIN, smiles, "--format", "json")
        assert result.exit_code == 2
        assert f"{smiles}: molecule 0:" in result.stderr
        assert "no 3D coordinates" in result.stderr
        assert "Traceback" not in result.stderr
        assert [m["title"] for m in json.loads(result.stdout)["molecules"]] == ["CRAMBIN"]


class TestOutputPaths:
    def test_report_naming_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        result = run("check", path, "-o", path)
        assert result.exit_code == 2
        assert "is the input file" in result.stderr
        assert path.read_bytes() == before

    def test_relative_report_naming_an_input(self, tmp_path, monkeypatch):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        monkeypatch.chdir(tmp_path)
        result = run("check", path, "-o", "1crn.pdb")
        assert result.exit_code == 2
        assert "is the input file" in result.stderr
        assert path.read_bytes() == before

    def test_symlink_to_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        link = tmp_path / "link.txt"
        link.symlink_to(path)
        result = run("check", path, "-o", link)
        assert result.exit_code == 2
        assert "is the input file" in result.stderr
        assert path.read_bytes() == before


class TestAltloc:
    def test_altloc_changes_the_findings(self):
        def count(*flags):
            result = run("check", MYOGLOBIN, "--format", "json", *flags)
            return len(list(all_findings(json.loads(result.stdout)["molecules"][0]["result"])))

        assert count("--altloc") != count()


def test_module_entry_point():
    env = dict(os.environ)
    package_root = str(Path(oehealth.__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))
    completed = subprocess.run(
        [sys.executable, "-m", "oehealth.cli", "--help"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "list" in completed.stdout
    assert "check" in completed.stdout
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `17 failed, 5 passed`; the five Task 1 tests pass and the new ones fail with exit code 2 from `No such command 'check'`.

- [ ] **Step 3: Write `python/oehealth/cli/reading.py`**

```python
"""Read every molecule of every input file for ``oehealth check``."""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator, Sequence

from openeye import oechem

__all__ = ["read_molecules", "same_file"]

# PDB input flavor that keeps every alternate location instead of only the first.
_ALTLOC_FLAVOR = (
    oechem.OEIFlavor_Generic_Default | oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC
)


def read_molecules(
    paths: Sequence[str], altloc: bool, problem: Callable[[str, str], None]
) -> Iterator[tuple[str, int, oechem.OEGraphMol]]:
    """Yield ``(source, index, molecule)`` for every molecule of every file.

    A file that cannot be opened, has no known format, or holds no molecules
    is passed to ``problem`` with a reason, and the next file is read.

    :param paths: Input paths, in command-line order.
    :param altloc: Keep every alternate location of PDB files.
    :param problem: Called as ``problem(path, reason)`` for each unreadable file.
    """
    for path in paths:
        # oemolistream reads a file with an unknown extension as SMILES, so the
        # extension is checked first.
        if oechem.OEGetFileType(oechem.OEGetFileExtension(path) or "") == oechem.OEFormat_UNDEFINED:
            problem(path, "has no known molecule file extension")
            continue
        stream = oechem.oemolistream()
        if not stream.open(path):
            problem(path, "cannot be opened")
            continue
        if altloc:
            stream.SetFlavor(oechem.OEFormat_PDB, _ALTLOC_FLAVOR)
        index = -1
        for index, mol in enumerate(stream.GetOEGraphMols()):
            # The generator reuses one molecule, so each one is copied.
            yield path, index, oechem.OEGraphMol(mol)
        stream.close()
        if index < 0:
            problem(path, "holds no molecules")


def same_file(first: str, second: str) -> bool:
    """Return whether two paths name the same file.

    Paths that both exist are compared by file identity, so a symlink or a
    relative path matches its target; otherwise their resolved paths are
    compared, which covers an output that does not exist yet.
    """
    if os.path.exists(first) and os.path.exists(second):
        return os.path.samefile(first, second)
    return os.path.realpath(first) == os.path.realpath(second)
```

- [ ] **Step 4: Replace `python/oehealth/cli/writers.py`**

```python
"""Report writers for ``oehealth check``: table, JSON, JSON Lines and CSV.

Every writer reads the record built by :func:`make_record`, whose ``result``
is the parsed ``oehealth.to_json`` object, so all formats agree.
"""

from __future__ import annotations

import json
from typing import Any, Protocol, TextIO

from openeye import oechem
from rich.console import Console

import oehealth

__all__ = ["JsonLinesWriter", "JsonWriter", "Writer", "make_console", "make_record"]

Record = dict[str, Any]

# Width of a table written to a file or a pipe, where there is no terminal to
# measure; wide enough that assessment names and metrics are not wrapped.
_FILE_WIDTH = 200


class Writer(Protocol):
    """What ``check`` needs from a report writer."""

    def write(self, record: Record) -> None:
        """Write one molecule's record."""

    def close(self) -> None:
        """Finish the report; the stream itself is closed by the caller."""


def make_record(source: str, index: int, mol: oechem.OEMolBase, result: Any) -> Record:
    """Build the record every writer reads for one molecule.

    :param source: The input path as given on the command line.
    :param index: The 0-based position of the molecule in its file.
    :param mol: The molecule, for its title.
    :param result: The ``AssessmentResult`` of the root suite.
    :returns: ``{"source", "index", "title", "result"}``.
    """
    return {
        "source": source,
        "index": index,
        "title": mol.GetTitle(),
        "result": json.loads(oehealth.to_json(result)),
    }


class JsonWriter:
    """Write one JSON document holding every record.

    The document is written as records arrive, so no record is kept; close()
    ends it, which keeps it valid when the run stops early.
    """

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream
        self._count = 0
        envelope = {
            "oehealth_version": oehealth.__version__,
            "schema_version": oehealth.JSON_SCHEMA_VERSION,
        }
        # The envelope minus its closing brace, so "molecules" can follow.
        self._stream.write(json.dumps(envelope)[:-1] + ', "molecules": [')

    def write(self, record: Record) -> None:
        self._stream.write(("," if self._count else "") + "\n" + json.dumps(record))
        self._count += 1

    def close(self) -> None:
        self._stream.write("\n]}\n")
        self._stream.flush()


class JsonLinesWriter:
    """Write one record per line, flushed as each molecule finishes."""

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream

    def write(self, record: Record) -> None:
        self._stream.write(json.dumps(record) + "\n")
        self._stream.flush()

    def close(self) -> None:
        self._stream.flush()


def make_console(stream: TextIO) -> Console:
    """Return a rich console on a stream: coloured on a terminal, plain text elsewhere."""
    console = Console(file=stream, highlight=False)
    if not console.is_terminal:
        console.width = _FILE_WIDTH
    return console
```

- [ ] **Step 5: Replace `python/oehealth/cli/__init__.py`**

```python
"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
JSON or JSON Lines report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import sys
from collections.abc import Sequence
from typing import TextIO

import rich_click as click
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.reading import read_molecules, same_file
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root
from oehealth.cli.writers import (
    JsonLinesWriter,
    JsonWriter,
    Writer,
    make_console,
    make_record,
)

__all__ = ["main"]

_COMPLETENESS = {"info": oehealth.Severity_INFO, "warning": oehealth.Severity_WARNING}
_FAILING = {"fail": {"FAIL", "ERROR"}, "warn": {"WARN", "FAIL", "ERROR"}}


def _report_problem(message: str) -> None:
    click.echo(f"oehealth: {message}", err=True)


def _open_report(path: str) -> TextIO:
    """Open the report stream: standard output for ``-``, otherwise a new file."""
    if path == "-":
        return sys.stdout
    return open(path, "w", encoding="utf-8")


def _make_writer(output_format: str, stream: TextIO) -> Writer:
    if output_format == "jsonl":
        return JsonLinesWriter(stream)
    return JsonWriter(stream)


def _check_paths(files: Sequence[str], output: str) -> None:
    """Refuse a report path that names an input, before anything is opened."""
    if output == "-":
        return
    for source in files:
        if same_file(output, source):
            raise click.UsageError(f"--output {output} is the input file {source}")


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
def list_command() -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    console.print(suites)
    console.print(assessments)


@main.command()
@click.argument("files", nargs=-1, required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--suite",
    "suites",
    multiple=True,
    type=click.Choice(sorted(SUITES)),
    help="Run this suite. Repeatable.",
)
@click.option(
    "--assessment",
    "assessments",
    multiple=True,
    type=click.Choice(sorted(ASSESSMENTS)),
    help="Run this single assessment. Repeatable.",
)
@click.option(
    "--completeness-severity",
    type=click.Choice(["info", "warning"]),
    default="warning",
    show_default=True,
    help="Severity of missing-atom and chain-break findings.",
)
@click.option("--altloc", is_flag=True, help="Keep every alternate location of PDB files.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["json", "jsonl"]),
    default="json",
    show_default=True,
    help="Report format.",
)
@click.option(
    "-o", "--output", default="-", show_default=True, help="Report path, or - for standard output."
)
@click.option(
    "--fail-on",
    type=click.Choice(["fail", "warn"]),
    default="fail",
    show_default=True,
    help="Lowest root status that gives exit status 1.",
)
@click.pass_context
def check(
    ctx: click.Context,
    files: tuple[str, ...],
    suites: tuple[str, ...],
    assessments: tuple[str, ...],
    completeness_severity: str,
    altloc: bool,
    output_format: str,
    output: str,
    fail_on: str,
) -> None:
    """Assess every molecule of every FILE and write a report.

    Exit status 0 means no molecule failed, 1 that a molecule's status is FAIL
    or ERROR (or WARN with --fail-on warn), and 2 a usage or input problem.
    """
    _check_paths(files, output)

    try:
        stream = _open_report(output)
    except OSError as error:
        _report_problem(f"{output}: {error.strerror or error}")
        ctx.exit(2)

    root = build_root(suites, assessments, _COMPLETENESS[completeness_severity])
    problems = 0
    failed = False

    def problem(path: str, reason: str) -> None:
        nonlocal problems
        problems += 1
        _report_problem(f"{path}: {reason}")

    try:
        writer = _make_writer(output_format, stream)
        for source, index, mol in read_molecules(files, altloc, problem):
            # Run raises for a molecule it cannot assess (no 3D coordinates);
            # that molecule is reported and the rest are still checked.
            try:
                result = root.Run(mol)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            record = make_record(source, index, mol, result)
            writer.write(record)
            failed |= record["result"]["status"] in _FAILING[fail_on]
        writer.close()
    finally:
        if output != "-":
            stream.close()
    ctx.exit(2 if problems else 1 if failed else 0)
```

- [ ] **Step 6: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `22 passed`.

- [ ] **Step 7: Lint, format and type-check**

Run: `ruff format --check python/oehealth/cli tests/python/test_cli.py && ruff check python/oehealth/cli tests/python/test_cli.py && mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python python/oehealth/cli tests/python/test_cli.py`
Expected: no reformatting, `All checks passed!`, `Success: no issues found`.

- [ ] **Step 8: Commit**

```bash
git add python/oehealth/cli tests/python/test_cli.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add oehealth check with JSON and JSON Lines reports"
```

---

### Task 3: Table and CSV reports

**Risk tier:** high — adds the two remaining report writers and changes the default format

**Depends on:** Task 2

**Files:**
- Modify (replace whole file): `python/oehealth/cli/writers.py`
- Modify (replace whole file): `python/oehealth/cli/__init__.py`
- Modify: `tests/python/test_cli.py` (import block, one constant, three classes)

**Interfaces:**
- Consumes: everything Task 2 produced.
- Produces:
  - In `oehealth.cli.writers`: `SEVERITY_RANK = {"INFO": 0, "WARNING": 1, "ERROR": 2}`, `CSV_COLUMNS` (the 17 column names), `iter_findings(node) -> Iterator[tuple[str, dict]]`, `iter_leaves(node) -> Iterator[dict]`, `CsvWriter(stream: TextIO, min_severity: str)` and `TableWriter(stream: TextIO, findings: bool, min_severity: str)`; `min_severity` is `"info"`, `"warning"` or `"error"`.
  - In `oehealth.cli`: `_make_writer(output_format: str, stream: TextIO, findings: bool, min_severity: str) -> Writer`; `check` gains `--format table|csv` (default `table`), `--findings` and `--min-severity`.

**Mirror:** `python/oehealth/view.py:28-32`, the severity colours the table copies.

Notes for the implementer:

- `--min-severity` counts as given only when `ctx.get_parameter_source("min_severity")` is not `ParameterSource.DEFAULT`; that is how an explicit `--min-severity` with `--format json` is told apart from the default.
- The summary table's metrics are the `to_json` values formatted with `:g` (`n_assessed=337`, `rmsz=1.14466`); `to_json` stores every metric as a float, so `337.0` would otherwise fill the column.
- Table cells are `rich.text.Text` objects so that `[` in a finding message is never read as rich markup.

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_cli.py`, replace the import lines

```python
import json
import os
import subprocess
import sys
from pathlib import Path

from click.testing import CliRunner
```

with

```python
import csv
import io
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
```

insert this immediately after the line `MYOGLOBIN = str(DATA_DIR / "1A6M.pdb")`, with one blank line before it:

```python
# Leaf assessments of the default root, depth first.
DEFAULT_LEAVES = [
    "bond_lengths",
    "bond_angles",
    "clashes",
    "valence",
    "ramachandran",
    "missing_atoms",
    "atom_integrity",
    "chain_breaks",
    "peptide_omega",
    "ca_chirality",
    "cbeta_deviation",
    "buried_unsatisfied_hbonds",
    "ligand_bond_lengths",
    "ligand_planarity",
]
```

and insert these classes immediately before the line `class TestExitStatus:`:

```python
class TestCsv:
    def rows(self, *args):
        result = run("check", CRAMBIN, "--format", "csv", *args)
        assert result.exit_code == 0, result.output
        return list(csv.reader(io.StringIO(result.stdout)))

    def test_one_row_per_finding(self):
        header, *rows = self.rows()
        assert header == [
            "source",
            "index",
            "title",
            "assessment",
            "code",
            "severity",
            "kind",
            "chain",
            "residue_name",
            "residue_number",
            "insert_code",
            "subject_atoms",
            "partner_atoms",
            "observed",
            "expected",
            "deviation",
            "message",
        ]
        root = build_root([], [], oehealth.Severity_WARNING)
        expected = list(all_findings(json.loads(oehealth.to_json(root.Run(read_first(CRAMBIN))))))
        assert len(rows) == len(expected) == 10
        first = dict(zip(header, rows[0], strict=True))
        assert first["assessment"] == "bond_lengths"
        assert (first["chain"], first["residue_name"], first["residue_number"]) == (
            "A",
            "GLU",
            "23",
        )
        assert first["subject_atoms"] == "A GLU 23 CD; A GLU 23 OE1"
        assert first["partner_atoms"] == ""

    def test_null_values_are_empty_cells(self):
        header, *rows = self.rows()
        buried = [
            dict(zip(header, row, strict=True))
            for row in rows
            if row[3] == "buried_unsatisfied_hbonds"
        ]
        assert buried and all(row["deviation"] == "" for row in buried)

    def test_min_severity_filters_rows(self):
        header, *rows = self.rows("--min-severity", "error")
        assert header[0] == "source"
        assert rows == []


class TestTable:
    def test_summary_has_a_row_per_leaf(self):
        result = run("check", CRAMBIN)
        assert result.exit_code == 0, result.output
        lines = result.stdout.splitlines()
        for name in DEFAULT_LEAVES:
            assert sum(1 for line in lines if f" {name} " in line) == 1, name
        assert "Findings" not in result.stdout

    def test_findings_table_respects_min_severity(self):
        result = run("check", CRAMBIN, "--findings")
        assert "A GLU 23 CD-OE1" in result.stdout
        result = run("check", CRAMBIN, "--findings", "--min-severity", "error")
        assert result.exit_code == 0, result.output
        assert "A GLU 23 CD-OE1" not in result.stdout

    def test_rows_differ_by_index_when_titles_repeat(self, tmp_path):
        mol = read_first(IMATINIB)
        path = write_molecules(tmp_path / "two.sdf", [mol, mol])
        result = run("check", path, "--assessment", "ligand_bond_lengths")
        assert "Summary" in result.stdout
        rows = [line for line in result.stdout.splitlines() if "ligand_bond_lengths" in line]
        assert len(rows) == 2
        assert rows[0] != rows[1]

    def test_file_output_has_no_escape_codes(self, tmp_path):
        report = tmp_path / "report.txt"
        result = run("check", CRAMBIN, "--findings", "-o", report)
        assert result.exit_code == 0, result.output
        text = report.read_text()
        assert "bond_lengths" in text
        assert "\x1b[" not in text


class TestFormatOptions:
    @pytest.mark.parametrize(
        ("args", "message"),
        [
            (["--findings", "--format", "json"], "--findings applies only"),
            (["--min-severity", "warning", "--format", "json"], "--min-severity applies only"),
            (["--min-severity", "warning", "--format", "jsonl"], "--min-severity applies only"),
            (["--min-severity", "warning"], "--min-severity applies only"),
        ],
    )
    def test_options_that_do_not_apply(self, args, message):
        result = run("check", CRAMBIN, *args)
        assert result.exit_code == 2
        assert message in result.stderr
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `11 failed, 22 passed`; every new `TestCsv`, `TestTable` and `TestFormatOptions` test fails (`--format csv` is not a valid choice, there is no `--findings` or `--min-severity` option, and the default output is JSON).

- [ ] **Step 3: Replace `python/oehealth/cli/writers.py`**

```python
"""Report writers for ``oehealth check``: table, JSON, JSON Lines and CSV.

Every writer reads the record built by :func:`make_record`, whose ``result``
is the parsed ``oehealth.to_json`` object, so all formats agree.
"""

from __future__ import annotations

import csv
import json
from collections.abc import Iterator
from typing import Any, Protocol, TextIO

from openeye import oechem
from rich.console import Console
from rich.table import Table
from rich.text import Text

import oehealth

__all__ = [
    "CSV_COLUMNS",
    "SEVERITY_RANK",
    "CsvWriter",
    "JsonLinesWriter",
    "JsonWriter",
    "TableWriter",
    "Writer",
    "iter_findings",
    "iter_leaves",
    "make_console",
    "make_record",
]

Record = dict[str, Any]
Node = dict[str, Any]

SEVERITY_RANK = {"INFO": 0, "WARNING": 1, "ERROR": 2}

CSV_COLUMNS = (
    "source",
    "index",
    "title",
    "assessment",
    "code",
    "severity",
    "kind",
    "chain",
    "residue_name",
    "residue_number",
    "insert_code",
    "subject_atoms",
    "partner_atoms",
    "observed",
    "expected",
    "deviation",
    "message",
)

# Copied from oehealth.view.SEVERITY_COLORS, which cannot be imported without cnotebook.
_SEVERITY_STYLES = {"INFO": "#4C78A8", "WARNING": "#F58518", "ERROR": "#E45756"}
_STATUS_STYLES = {
    "PASS": "green",
    "WARN": "#F58518",
    "FAIL": "#E45756",
    "ERROR": "#E45756",
    "NOT_APPLICABLE": "dim",
}

# Width of a table written to a file or a pipe, where there is no terminal to
# measure; wide enough that assessment names and metrics are not wrapped.
_FILE_WIDTH = 200


class Writer(Protocol):
    """What ``check`` needs from a report writer."""

    def write(self, record: Record) -> None:
        """Write one molecule's record."""

    def close(self) -> None:
        """Finish the report; the stream itself is closed by the caller."""


def make_record(source: str, index: int, mol: oechem.OEMolBase, result: Any) -> Record:
    """Build the record every writer reads for one molecule.

    :param source: The input path as given on the command line.
    :param index: The 0-based position of the molecule in its file.
    :param mol: The molecule, for its title.
    :param result: The ``AssessmentResult`` of the root suite.
    :returns: ``{"source", "index", "title", "result"}``.
    """
    return {
        "source": source,
        "index": index,
        "title": mol.GetTitle(),
        "result": json.loads(oehealth.to_json(result)),
    }


def iter_findings(node: Node) -> Iterator[tuple[str, dict[str, Any]]]:
    """Yield ``(assessment name, finding)`` for a result tree, depth first."""
    for finding in node["findings"]:
        yield node["assessment"], finding
    for child in node["children"]:
        yield from iter_findings(child)


def iter_leaves(node: Node) -> Iterator[Node]:
    """Yield the nodes of a result tree that have no children, depth first."""
    if not node["children"]:
        yield node
    for child in node["children"]:
        yield from iter_leaves(child)


def _residue_atom(finding: dict[str, Any]) -> dict[str, Any] | None:
    """Return the first SUBJECT atom of a finding, else its first atom, else None."""
    atoms = finding["atoms"]
    return next((atom for atom in atoms if atom["role"] == "subject"), atoms[0] if atoms else None)


def _residue_label(atom: dict[str, Any]) -> str:
    """Return ``chain residue_name residue_number+insert_code``, without blank parts."""
    number = f"{atom['residue_number']}{atom['insert_code']}"
    return " ".join(part for part in (atom["chain_id"], atom["residue_name"], number) if part)


def _atom_label(atom: dict[str, Any]) -> str:
    """Return an atom as ``A GLU 23 CD``."""
    return f"{_residue_label(atom)} {atom['atom_name']}"


def _atoms_with_role(finding: dict[str, Any], role: str) -> list[dict[str, Any]]:
    return [atom for atom in finding["atoms"] if atom["role"] == role]


def _cell(value: Any) -> Any:
    """Return a CSV cell: an empty string for null, otherwise the value."""
    return "" if value is None else value


class JsonWriter:
    """Write one JSON document holding every record.

    The document is written as records arrive, so no record is kept; close()
    ends it, which keeps it valid when the run stops early.
    """

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream
        self._count = 0
        envelope = {
            "oehealth_version": oehealth.__version__,
            "schema_version": oehealth.JSON_SCHEMA_VERSION,
        }
        # The envelope minus its closing brace, so "molecules" can follow.
        self._stream.write(json.dumps(envelope)[:-1] + ', "molecules": [')

    def write(self, record: Record) -> None:
        self._stream.write(("," if self._count else "") + "\n" + json.dumps(record))
        self._count += 1

    def close(self) -> None:
        self._stream.write("\n]}\n")
        self._stream.flush()


class JsonLinesWriter:
    """Write one record per line, flushed as each molecule finishes."""

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream

    def write(self, record: Record) -> None:
        self._stream.write(json.dumps(record) + "\n")
        self._stream.flush()

    def close(self) -> None:
        self._stream.flush()


class CsvWriter:
    """Write one row per finding at or above a severity."""

    def __init__(self, stream: TextIO, min_severity: str) -> None:
        self._stream = stream
        self._min_rank = SEVERITY_RANK[min_severity.upper()]
        # A fixed "\n" so that standard output and files end lines alike.
        self._writer = csv.writer(stream, lineterminator="\n")
        self._writer.writerow(CSV_COLUMNS)

    def write(self, record: Record) -> None:
        for assessment, finding in iter_findings(record["result"]):
            if SEVERITY_RANK[finding["severity"]] < self._min_rank:
                continue
            atom = _residue_atom(finding)
            self._writer.writerow(
                [
                    record["source"],
                    record["index"],
                    record["title"],
                    assessment,
                    finding["code"],
                    finding["severity"],
                    finding["kind"],
                    atom["chain_id"] if atom else "",
                    atom["residue_name"] if atom else "",
                    atom["residue_number"] if atom else "",
                    atom["insert_code"] if atom else "",
                    "; ".join(_atom_label(a) for a in _atoms_with_role(finding, "subject")),
                    "; ".join(_atom_label(a) for a in _atoms_with_role(finding, "partner")),
                    _cell(finding["observed"]),
                    _cell(finding["expected"]),
                    _cell(finding["deviation"]),
                    finding["message"],
                ]
            )

    def close(self) -> None:
        self._stream.flush()


def make_console(stream: TextIO) -> Console:
    """Return a rich console on a stream: coloured on a terminal, plain text elsewhere."""
    console = Console(file=stream, highlight=False)
    if not console.is_terminal:
        console.width = _FILE_WIDTH
    return console


class TableWriter:
    """Print the summary table and, optionally, the findings table.

    Rows are kept until close() because a table needs every row to size its
    columns.
    """

    def __init__(self, stream: TextIO, findings: bool, min_severity: str) -> None:
        self._console = make_console(stream)
        self._summary = Table(
            "source",
            "index",
            "title",
            "assessment",
            "status",
            "findings",
            "metrics",
            title="Summary",
        )
        self._findings = (
            Table(
                "source",
                "index",
                "title",
                "assessment",
                "severity",
                "residue",
                "atoms",
                "message",
                title="Findings",
            )
            if findings
            else None
        )
        self._min_rank = SEVERITY_RANK[min_severity.upper()]

    def write(self, record: Record) -> None:
        source, index, title = record["source"], str(record["index"]), record["title"]
        for leaf in iter_leaves(record["result"]):
            counts = [
                sum(1 for f in leaf["findings"] if f["severity"] == severity)
                for severity in SEVERITY_RANK
            ]
            # The metrics are the to_json values, shown compactly ("337", "1.14466").
            metrics = ", ".join(f"{name}={value:g}" for name, value in leaf["metrics"].items())
            self._summary.add_row(
                Text(source),
                Text(index),
                Text(title),
                Text(leaf["assessment"]),
                Text(leaf["status"], style=_STATUS_STYLES.get(leaf["status"], "")),
                Text("/".join(str(count) for count in counts)),
                Text(metrics),
            )
        if self._findings is None:
            return
        for assessment, finding in iter_findings(record["result"]):
            if SEVERITY_RANK[finding["severity"]] < self._min_rank:
                continue
            atom = _residue_atom(finding)
            self._findings.add_row(
                Text(source),
                Text(index),
                Text(title),
                Text(assessment),
                Text(finding["severity"], style=_SEVERITY_STYLES[finding["severity"]]),
                Text(_residue_label(atom) if atom else ""),
                Text(", ".join(a["atom_name"] for a in _atoms_with_role(finding, "subject"))),
                Text(finding["message"]),
            )

    def close(self) -> None:
        self._console.print(self._summary)
        if self._findings is not None:
            self._console.print(self._findings)
        self._console.file.flush()
```

- [ ] **Step 4: Replace `python/oehealth/cli/__init__.py`**

```python
"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
table, JSON, JSON Lines or CSV report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import sys
from collections.abc import Sequence
from typing import TextIO

import rich_click as click
from click.core import ParameterSource
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.reading import read_molecules, same_file
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root
from oehealth.cli.writers import (
    CsvWriter,
    JsonLinesWriter,
    JsonWriter,
    TableWriter,
    Writer,
    make_console,
    make_record,
)

__all__ = ["main"]

_COMPLETENESS = {"info": oehealth.Severity_INFO, "warning": oehealth.Severity_WARNING}
_FAILING = {"fail": {"FAIL", "ERROR"}, "warn": {"WARN", "FAIL", "ERROR"}}


def _report_problem(message: str) -> None:
    click.echo(f"oehealth: {message}", err=True)


def _open_report(path: str) -> TextIO:
    """Open the report stream: standard output for ``-``, otherwise a new file."""
    if path == "-":
        return sys.stdout
    return open(path, "w", encoding="utf-8")


def _make_writer(output_format: str, stream: TextIO, findings: bool, min_severity: str) -> Writer:
    if output_format == "json":
        return JsonWriter(stream)
    if output_format == "jsonl":
        return JsonLinesWriter(stream)
    if output_format == "csv":
        return CsvWriter(stream, min_severity)
    return TableWriter(stream, findings, min_severity)


def _check_paths(files: Sequence[str], output: str) -> None:
    """Refuse a report path that names an input, before anything is opened."""
    if output == "-":
        return
    for source in files:
        if same_file(output, source):
            raise click.UsageError(f"--output {output} is the input file {source}")


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
def list_command() -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    console.print(suites)
    console.print(assessments)


@main.command()
@click.argument("files", nargs=-1, required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--suite",
    "suites",
    multiple=True,
    type=click.Choice(sorted(SUITES)),
    help="Run this suite. Repeatable.",
)
@click.option(
    "--assessment",
    "assessments",
    multiple=True,
    type=click.Choice(sorted(ASSESSMENTS)),
    help="Run this single assessment. Repeatable.",
)
@click.option(
    "--completeness-severity",
    type=click.Choice(["info", "warning"]),
    default="warning",
    show_default=True,
    help="Severity of missing-atom and chain-break findings.",
)
@click.option("--altloc", is_flag=True, help="Keep every alternate location of PDB files.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "json", "jsonl", "csv"]),
    default="table",
    show_default=True,
    help="Report format.",
)
@click.option(
    "-o", "--output", default="-", show_default=True, help="Report path, or - for standard output."
)
@click.option("--findings", is_flag=True, help="Add a table of findings (table format only).")
@click.option(
    "--min-severity",
    type=click.Choice(["info", "warning", "error"]),
    default="info",
    show_default=True,
    help="Lowest finding severity in the findings table and the CSV.",
)
@click.option(
    "--fail-on",
    type=click.Choice(["fail", "warn"]),
    default="fail",
    show_default=True,
    help="Lowest root status that gives exit status 1.",
)
@click.pass_context
def check(
    ctx: click.Context,
    files: tuple[str, ...],
    suites: tuple[str, ...],
    assessments: tuple[str, ...],
    completeness_severity: str,
    altloc: bool,
    output_format: str,
    output: str,
    findings: bool,
    min_severity: str,
    fail_on: str,
) -> None:
    """Assess every molecule of every FILE and write a report.

    Exit status 0 means no molecule failed, 1 that a molecule's status is FAIL
    or ERROR (or WARN with --fail-on warn), and 2 a usage or input problem.
    """
    if findings and output_format != "table":
        raise click.UsageError("--findings applies only to --format table")
    if ctx.get_parameter_source("min_severity") != ParameterSource.DEFAULT and (
        output_format in ("json", "jsonl") or (output_format == "table" and not findings)
    ):
        raise click.UsageError("--min-severity applies only to --format csv and to --findings")
    _check_paths(files, output)

    try:
        stream = _open_report(output)
    except OSError as error:
        _report_problem(f"{output}: {error.strerror or error}")
        ctx.exit(2)

    root = build_root(suites, assessments, _COMPLETENESS[completeness_severity])
    problems = 0
    failed = False

    def problem(path: str, reason: str) -> None:
        nonlocal problems
        problems += 1
        _report_problem(f"{path}: {reason}")

    try:
        writer = _make_writer(output_format, stream, findings, min_severity)
        for source, index, mol in read_molecules(files, altloc, problem):
            # Run raises for a molecule it cannot assess (no 3D coordinates);
            # that molecule is reported and the rest are still checked.
            try:
                result = root.Run(mol)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            record = make_record(source, index, mol, result)
            writer.write(record)
            failed |= record["result"]["status"] in _FAILING[fail_on]
        writer.close()
    finally:
        if output != "-":
            stream.close()
    ctx.exit(2 if problems else 1 if failed else 0)
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `33 passed`.

- [ ] **Step 6: Look at the table once**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/1crn.pdb --findings`
Expected: a "Summary" table with 14 rows (bond_lengths through ligand_planarity) and a "Findings" table with 10 rows, the first `A GLU 23 CD-OE1 1.193 A (ideal 1.252, Z -5.4)`; exit status 0.

- [ ] **Step 7: Lint, format and type-check**

Run: `ruff format --check python/oehealth/cli tests/python/test_cli.py && ruff check python/oehealth/cli tests/python/test_cli.py && mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python python/oehealth/cli tests/python/test_cli.py`
Expected: no reformatting, `All checks passed!`, `Success: no issues found`.

- [ ] **Step 8: Commit**

```bash
git add python/oehealth/cli tests/python/test_cli.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add table and CSV reports to oehealth check"
```

---

### Task 4: Write failures and closed pipes

**Risk tier:** high — error handling around every write to the report

**Depends on:** Task 3

**Files:**
- Modify (replace whole file): `python/oehealth/cli/__init__.py`
- Modify: `tests/python/test_cli.py` (two classes)

**Interfaces:**
- Consumes: `_open_report` (Task 2; the tests monkeypatch `oehealth.cli._open_report`), the writers (Tasks 2 and 3).
- Produces: in `oehealth.cli`, `_close_quietly(stream: TextIO) -> None` and `_silence_stdout() -> None`; `check` exits 2 on a failed write.

Notes for the implementer:

- A failed write skips `writer.close()`, so a broken JSON report is not given a closing bracket; input problems (an empty file, a molecule without coordinates) still close it.
- A `BrokenPipeError` (the reader closed stdout, as `| head` does) prints nothing and points stdout at the null device, because the interpreter would otherwise report the pipe again when it flushes at exit.

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_cli.py`, insert these classes immediately before the line `class TestAltloc:`:

```python
class FailingStream(io.StringIO):
    """A report stream whose every write raises the given error."""

    def __init__(self, error):
        super().__init__()
        self.error = error

    def write(self, text):
        raise self.error


class TestWriteFailures:
    def test_write_error_is_reported(self, monkeypatch):
        error = OSError(28, "No space left on device")
        monkeypatch.setattr("oehealth.cli._open_report", lambda path: FailingStream(error))
        result = run("check", CRAMBIN, "--format", "jsonl")
        assert result.exit_code == 2
        assert "No space left on device" in result.stderr
        assert "Traceback" not in result.stderr

    def test_closed_pipe_is_quiet(self, monkeypatch):
        monkeypatch.setattr(
            "oehealth.cli._open_report",
            lambda path: FailingStream(BrokenPipeError(32, "Broken pipe")),
        )
        result = run("check", CRAMBIN, "--format", "jsonl")
        assert result.exit_code == 2
        assert result.stderr == ""
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `2 failed, 33 passed`; both `TestWriteFailures` tests fail on an uncaught `OSError`.

- [ ] **Step 3: Replace `python/oehealth/cli/__init__.py`**

```python
"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
table, JSON, JSON Lines or CSV report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Sequence
from typing import TextIO

import rich_click as click
from click.core import ParameterSource
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.reading import read_molecules, same_file
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root
from oehealth.cli.writers import (
    CsvWriter,
    JsonLinesWriter,
    JsonWriter,
    TableWriter,
    Writer,
    make_console,
    make_record,
)

__all__ = ["main"]

_COMPLETENESS = {"info": oehealth.Severity_INFO, "warning": oehealth.Severity_WARNING}
_FAILING = {"fail": {"FAIL", "ERROR"}, "warn": {"WARN", "FAIL", "ERROR"}}


def _report_problem(message: str) -> None:
    click.echo(f"oehealth: {message}", err=True)


def _open_report(path: str) -> TextIO:
    """Open the report stream: standard output for ``-``, otherwise a new file."""
    if path == "-":
        return sys.stdout
    return open(path, "w", encoding="utf-8")


def _make_writer(output_format: str, stream: TextIO, findings: bool, min_severity: str) -> Writer:
    if output_format == "json":
        return JsonWriter(stream)
    if output_format == "jsonl":
        return JsonLinesWriter(stream)
    if output_format == "csv":
        return CsvWriter(stream, min_severity)
    return TableWriter(stream, findings, min_severity)


def _check_paths(files: Sequence[str], output: str) -> None:
    """Refuse a report path that names an input, before anything is opened."""
    if output == "-":
        return
    for source in files:
        if same_file(output, source):
            raise click.UsageError(f"--output {output} is the input file {source}")


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
def list_command() -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    console.print(suites)
    console.print(assessments)


@main.command()
@click.argument("files", nargs=-1, required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--suite",
    "suites",
    multiple=True,
    type=click.Choice(sorted(SUITES)),
    help="Run this suite. Repeatable.",
)
@click.option(
    "--assessment",
    "assessments",
    multiple=True,
    type=click.Choice(sorted(ASSESSMENTS)),
    help="Run this single assessment. Repeatable.",
)
@click.option(
    "--completeness-severity",
    type=click.Choice(["info", "warning"]),
    default="warning",
    show_default=True,
    help="Severity of missing-atom and chain-break findings.",
)
@click.option("--altloc", is_flag=True, help="Keep every alternate location of PDB files.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "json", "jsonl", "csv"]),
    default="table",
    show_default=True,
    help="Report format.",
)
@click.option(
    "-o", "--output", default="-", show_default=True, help="Report path, or - for standard output."
)
@click.option("--findings", is_flag=True, help="Add a table of findings (table format only).")
@click.option(
    "--min-severity",
    type=click.Choice(["info", "warning", "error"]),
    default="info",
    show_default=True,
    help="Lowest finding severity in the findings table and the CSV.",
)
@click.option(
    "--fail-on",
    type=click.Choice(["fail", "warn"]),
    default="fail",
    show_default=True,
    help="Lowest root status that gives exit status 1.",
)
@click.pass_context
def check(
    ctx: click.Context,
    files: tuple[str, ...],
    suites: tuple[str, ...],
    assessments: tuple[str, ...],
    completeness_severity: str,
    altloc: bool,
    output_format: str,
    output: str,
    findings: bool,
    min_severity: str,
    fail_on: str,
) -> None:
    """Assess every molecule of every FILE and write a report.

    Exit status 0 means no molecule failed, 1 that a molecule's status is FAIL
    or ERROR (or WARN with --fail-on warn), and 2 a usage or input problem.
    """
    if findings and output_format != "table":
        raise click.UsageError("--findings applies only to --format table")
    if ctx.get_parameter_source("min_severity") != ParameterSource.DEFAULT and (
        output_format in ("json", "jsonl") or (output_format == "table" and not findings)
    ):
        raise click.UsageError("--min-severity applies only to --format csv and to --findings")
    _check_paths(files, output)

    try:
        stream = _open_report(output)
    except OSError as error:
        _report_problem(f"{output}: {error.strerror or error}")
        ctx.exit(2)

    root = build_root(suites, assessments, _COMPLETENESS[completeness_severity])
    problems = 0
    failed = False

    def problem(path: str, reason: str) -> None:
        nonlocal problems
        problems += 1
        _report_problem(f"{path}: {reason}")

    try:
        writer = _make_writer(output_format, stream, findings, min_severity)
        for source, index, mol in read_molecules(files, altloc, problem):
            # Run raises for a molecule it cannot assess (no 3D coordinates);
            # that molecule is reported and the rest are still checked.
            try:
                result = root.Run(mol)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            record = make_record(source, index, mol, result)
            writer.write(record)
            failed |= record["result"]["status"] in _FAILING[fail_on]
        # A failed write skips this, so a broken report is not given an ending.
        writer.close()
        if output != "-":
            stream.close()
    except BrokenPipeError:
        # The reader closed standard output (as "| head" does). Nothing is
        # printed, and the interpreter must not report the pipe again at exit.
        _silence_stdout()
        ctx.exit(2)
    except OSError as error:
        label = "standard output" if output == "-" else output
        _report_problem(f"{label}: {error.strerror}" if error.strerror else str(error))
        if output != "-":
            _close_quietly(stream)
        ctx.exit(2)
    ctx.exit(2 if problems else 1 if failed else 0)


def _close_quietly(stream: TextIO) -> None:
    """Close a report file after a failed write, ignoring a second failure."""
    try:
        stream.close()
    except OSError:
        pass


def _silence_stdout() -> None:
    """Point standard output at the null device so the exit flush cannot fail."""
    try:
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
    except (OSError, ValueError, AttributeError):
        pass
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `35 passed`.

- [ ] **Step 5: Check a real closed pipe**

Run:

```bash
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python - <<'EOF'
import subprocess, sys
args = [sys.executable, "-m", "oehealth.cli", "check", "--format", "jsonl"] + ["tests/data/1crn.pdb"] * 30
p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
p.stdout.read(10)
p.stdout.close()
err = p.stderr.read().decode()
p.wait()
print("exit", p.returncode, "stderr", repr(err))
EOF
```

Expected: `exit 2 stderr ''`.

- [ ] **Step 6: Lint, format and type-check**

Run: `ruff format --check python/oehealth/cli tests/python/test_cli.py && ruff check python/oehealth/cli tests/python/test_cli.py && mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python python/oehealth/cli tests/python/test_cli.py`
Expected: no reformatting, `All checks passed!`, `Success: no issues found`.

- [ ] **Step 7: Commit**

```bash
git add python/oehealth/cli tests/python/test_cli.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: report failed writes from oehealth check with exit status 2"
```

---

### Task 5: Annotated structures

**Risk tier:** high — writes structure files and extends the input-overwrite checks to them

**Depends on:** Task 4

**Files:**
- Create: `python/oehealth/cli/annotate.py`
- Modify (replace whole file): `python/oehealth/cli/__init__.py`
- Modify: `tests/python/test_cli.py` (one helper, two classes)

**Interfaces:**
- Consumes: `same_file` (Task 2), the write-failure handling (Task 4), `build_root` (Task 1).
- Produces:
  - `oehealth.cli.annotate.ANNOTATION_EXTENSIONS = (".pdb", ".ent", ".cif", ".oeb")`.
  - `oehealth.cli.annotate.is_annotation_path(path: str) -> bool`.
  - `oehealth.cli.annotate.AnnotationWriter(path: str, by_residue: bool)` with `write(mol, result) -> None` and `close() -> None`; the constructor and `write` raise `OSError`.
  - In `oehealth.cli`: `_check_paths(files: Sequence[str], output: str, annotate: str | None) -> None`; `check` gains `--annotate PATH` and `--by-residue`.

**Mirror:** `README.md:254-264`, how `annotate_molecule` and `oemolostream` are used together.

Notes for the implementer:

- `annotate_molecule` writes the severity code to each residue's B-factor. PDB, mmCIF and OEB files keep it; SDF and MOL2 do not, which is why other extensions are a usage error.
- `AnnotationWriter.write` raises `OSError` when `OEWriteMolecule` fails, so Task 4's handling reports it with exit status 2.

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_cli.py`, insert this helper immediately before the line `class TestList:`:

```python
def bfactors(path):
    return [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in read_first(path).GetAtoms()]
```

insert this class immediately before the line `class TestExitStatus:`:

```python
class TestAnnotate:
    @pytest.mark.parametrize("suffix", ["pdb", "oeb"])
    def test_bfactors_match_annotate_molecule(self, tmp_path, suffix):
        out = tmp_path / f"annotated.{suffix}"
        result = run("check", CRAMBIN, "--format", "json", "--annotate", out)
        assert result.exit_code == 0, result.output
        mol = read_first(CRAMBIN)
        oehealth.annotate_molecule(mol, build_root([], [], oehealth.Severity_WARNING).Run(mol))
        expected = [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in mol.GetAtoms()]
        assert bfactors(out) == expected
        assert max(expected) == 2.0

    def test_input_is_not_changed(self, tmp_path):
        before = Path(CRAMBIN).read_bytes()
        result = run("check", CRAMBIN, "--annotate", tmp_path / "out.pdb")
        assert result.exit_code == 0, result.output
        assert Path(CRAMBIN).read_bytes() == before

    def test_unsupported_extension_is_a_usage_error(self, tmp_path):
        result = run("check", IMATINIB, "--annotate", tmp_path / "out.sdf")
        assert result.exit_code == 2
        assert "--annotate must end in" in result.stderr
        assert not (tmp_path / "out.sdf").exists()

    def test_by_residue_needs_annotate(self):
        result = run("check", CRAMBIN, "--by-residue")
        assert result.exit_code == 2
        assert "--by-residue applies only with --annotate" in result.stderr

    def test_missing_directory_fails_before_the_report(self, tmp_path):
        out = tmp_path / "absent" / "out.pdb"
        result = run("check", CRAMBIN, "--format", "jsonl", "--annotate", out)
        assert result.exit_code == 2
        assert result.stdout == ""
        assert f"{out}: cannot be opened for writing" in result.stderr
```

and insert this class immediately before the line `class TestAltloc:`:

```python
class TestAnnotationPaths:
    def test_annotation_naming_an_input(self, tmp_path):
        path = copy_of_crambin(tmp_path)
        before = path.read_bytes()
        result = run("check", path, "--annotate", path)
        assert result.exit_code == 2
        assert "is the input file" in result.stderr
        assert path.read_bytes() == before

    def test_report_and_annotation_naming_one_file(self, tmp_path):
        out = tmp_path / "out.pdb"
        result = run("check", CRAMBIN, "-o", out, "--annotate", out)
        assert result.exit_code == 2
        assert "name the same file" in result.stderr
        assert not out.exists()
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `8 failed, 35 passed`; every new `TestAnnotate` and `TestAnnotationPaths` test fails, because there is no `--annotate` or `--by-residue` option yet.

- [ ] **Step 3: Write `python/oehealth/cli/annotate.py`**

```python
"""Write annotated copies of assessed molecules for ``oehealth check --annotate``."""

from __future__ import annotations

from typing import Any

from openeye import oechem

import oehealth

__all__ = ["ANNOTATION_EXTENSIONS", "AnnotationWriter", "is_annotation_path"]

# Formats that keep the residue B-factor annotate_molecule writes. SDF, MOL2
# and SMILES keep neither it nor per-atom data, so they are refused.
ANNOTATION_EXTENSIONS = (".pdb", ".ent", ".cif", ".oeb")


def is_annotation_path(path: str) -> bool:
    """Return whether a path ends in an accepted extension, optionally followed by ``.gz``."""
    name = path.lower().removesuffix(".gz")
    return name.endswith(ANNOTATION_EXTENSIONS)


class AnnotationWriter:
    """Write each molecule, annotated with its result, to one structure file."""

    def __init__(self, path: str, by_residue: bool) -> None:
        """Open the output file.

        :param path: The output path; its extension sets the format.
        :param by_residue: Give every atom its residue's worst severity too.
        :raises OSError: If the file cannot be opened for writing.
        """
        self.path = path
        self._stream = oechem.oemolostream()
        if not self._stream.open(path):
            raise OSError(f"{path}: cannot be opened for writing")
        self._options = oehealth.AnnotationOptions()
        self._options.by_residue = by_residue

    def write(self, mol: oechem.OEMolBase, result: Any) -> None:
        """Write an annotated copy of a molecule; the molecule itself is not changed.

        :raises OSError: If OEChem does not write the molecule.
        """
        copy = oechem.OEGraphMol(mol)
        oehealth.annotate_molecule(copy, result, self._options)
        status = oechem.OEWriteMolecule(self._stream, copy)
        if status != oechem.OEWriteMolReturnCode_Success:
            raise OSError(f"{self.path}: could not write molecule {mol.GetTitle()!r}")

    def close(self) -> None:
        self._stream.close()
```

- [ ] **Step 4: Replace `python/oehealth/cli/__init__.py`**

```python
"""The ``oehealth`` command line: run assessments on structure files.

``oehealth check`` assesses every molecule of every input file and writes a
table, JSON, JSON Lines or CSV report; ``oehealth list`` names the suites and
assessments it can run. ``import oehealth`` never imports this package.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Sequence
from typing import TextIO

import rich_click as click
from click.core import ParameterSource
from rich.table import Table
from rich.text import Text

import oehealth
from oehealth.cli.annotate import AnnotationWriter, is_annotation_path
from oehealth.cli.reading import read_molecules, same_file
from oehealth.cli.running import ASSESSMENTS, SUITES, build_root
from oehealth.cli.writers import (
    CsvWriter,
    JsonLinesWriter,
    JsonWriter,
    TableWriter,
    Writer,
    make_console,
    make_record,
)

__all__ = ["main"]

_COMPLETENESS = {"info": oehealth.Severity_INFO, "warning": oehealth.Severity_WARNING}
_FAILING = {"fail": {"FAIL", "ERROR"}, "warn": {"WARN", "FAIL", "ERROR"}}


def _report_problem(message: str) -> None:
    click.echo(f"oehealth: {message}", err=True)


def _open_report(path: str) -> TextIO:
    """Open the report stream: standard output for ``-``, otherwise a new file."""
    if path == "-":
        return sys.stdout
    return open(path, "w", encoding="utf-8")


def _make_writer(output_format: str, stream: TextIO, findings: bool, min_severity: str) -> Writer:
    if output_format == "json":
        return JsonWriter(stream)
    if output_format == "jsonl":
        return JsonLinesWriter(stream)
    if output_format == "csv":
        return CsvWriter(stream, min_severity)
    return TableWriter(stream, findings, min_severity)


def _check_paths(files: Sequence[str], output: str, annotate: str | None) -> None:
    """Refuse outputs that name an input or each other, before anything is opened."""
    outputs = [("--output", output)] if output != "-" else []
    if annotate is not None:
        outputs.append(("--annotate", annotate))
    for option, path in outputs:
        for source in files:
            if same_file(path, source):
                raise click.UsageError(f"{option} {path} is the input file {source}")
    if len(outputs) == 2 and same_file(outputs[0][1], outputs[1][1]):
        raise click.UsageError("--output and --annotate name the same file")


@click.group()
@click.version_option(oehealth.__version__, prog_name="oehealth")
def main() -> None:
    """Assess the health of molecular structures with oehealth."""


@main.command(name="list")
def list_command() -> None:
    """List the suites and single assessments that check can run."""
    console = make_console(sys.stdout)
    severity = oehealth.Severity_WARNING
    suites = Table("suite", "description", "children", title="Suites")
    for name in sorted(SUITES):
        suite = SUITES[name](severity)
        children = ", ".join(child.GetName() for child in suite.GetChildren())
        suites.add_row(Text(suite.GetName()), Text(suite.GetDescription()), Text(children))
    assessments = Table("assessment", "description", title="Assessments")
    for name in sorted(ASSESSMENTS):
        assessment = ASSESSMENTS[name](severity)
        assessments.add_row(Text(assessment.GetName()), Text(assessment.GetDescription()))
    console.print(suites)
    console.print(assessments)


@main.command()
@click.argument("files", nargs=-1, required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--suite",
    "suites",
    multiple=True,
    type=click.Choice(sorted(SUITES)),
    help="Run this suite. Repeatable.",
)
@click.option(
    "--assessment",
    "assessments",
    multiple=True,
    type=click.Choice(sorted(ASSESSMENTS)),
    help="Run this single assessment. Repeatable.",
)
@click.option(
    "--completeness-severity",
    type=click.Choice(["info", "warning"]),
    default="warning",
    show_default=True,
    help="Severity of missing-atom and chain-break findings.",
)
@click.option("--altloc", is_flag=True, help="Keep every alternate location of PDB files.")
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "json", "jsonl", "csv"]),
    default="table",
    show_default=True,
    help="Report format.",
)
@click.option(
    "-o", "--output", default="-", show_default=True, help="Report path, or - for standard output."
)
@click.option("--findings", is_flag=True, help="Add a table of findings (table format only).")
@click.option(
    "--min-severity",
    type=click.Choice(["info", "warning", "error"]),
    default="info",
    show_default=True,
    help="Lowest finding severity in the findings table and the CSV.",
)
@click.option(
    "--annotate", help="Write annotated structures here (.pdb, .ent, .cif or .oeb, optionally .gz)."
)
@click.option(
    "--by-residue", is_flag=True, help="With --annotate, give atoms their residue's worst severity."
)
@click.option(
    "--fail-on",
    type=click.Choice(["fail", "warn"]),
    default="fail",
    show_default=True,
    help="Lowest root status that gives exit status 1.",
)
@click.pass_context
def check(
    ctx: click.Context,
    files: tuple[str, ...],
    suites: tuple[str, ...],
    assessments: tuple[str, ...],
    completeness_severity: str,
    altloc: bool,
    output_format: str,
    output: str,
    findings: bool,
    min_severity: str,
    annotate: str | None,
    by_residue: bool,
    fail_on: str,
) -> None:
    """Assess every molecule of every FILE and write a report.

    Exit status 0 means no molecule failed, 1 that a molecule's status is FAIL
    or ERROR (or WARN with --fail-on warn), and 2 a usage or input problem.
    """
    if findings and output_format != "table":
        raise click.UsageError("--findings applies only to --format table")
    if ctx.get_parameter_source("min_severity") != ParameterSource.DEFAULT and (
        output_format in ("json", "jsonl") or (output_format == "table" and not findings)
    ):
        raise click.UsageError("--min-severity applies only to --format csv and to --findings")
    if annotate is not None and not is_annotation_path(annotate):
        raise click.UsageError("--annotate must end in .pdb, .ent, .cif or .oeb, optionally .gz")
    if by_residue and annotate is None:
        raise click.UsageError("--by-residue applies only with --annotate")
    _check_paths(files, output, annotate)

    try:
        annotator = AnnotationWriter(annotate, by_residue) if annotate is not None else None
    except OSError as error:
        _report_problem(str(error))
        ctx.exit(2)
    try:
        stream = _open_report(output)
    except OSError as error:
        if annotator is not None:
            annotator.close()
        _report_problem(f"{output}: {error.strerror or error}")
        ctx.exit(2)

    root = build_root(suites, assessments, _COMPLETENESS[completeness_severity])
    problems = 0
    failed = False

    def problem(path: str, reason: str) -> None:
        nonlocal problems
        problems += 1
        _report_problem(f"{path}: {reason}")

    try:
        writer = _make_writer(output_format, stream, findings, min_severity)
        for source, index, mol in read_molecules(files, altloc, problem):
            # Run raises for a molecule it cannot assess (no 3D coordinates);
            # that molecule is reported and the rest are still checked.
            try:
                result = root.Run(mol)
            except Exception as error:
                problem(source, f"molecule {index}: {error}")
                continue
            record = make_record(source, index, mol, result)
            writer.write(record)
            if annotator is not None:
                annotator.write(mol, result)
            failed |= record["result"]["status"] in _FAILING[fail_on]
        # A failed write skips this, so a broken report is not given an ending.
        writer.close()
        if output != "-":
            stream.close()
    except BrokenPipeError:
        # The reader closed standard output (as "| head" does). Nothing is
        # printed, and the interpreter must not report the pipe again at exit.
        _silence_stdout()
        ctx.exit(2)
    except OSError as error:
        label = "standard output" if output == "-" else output
        _report_problem(f"{label}: {error.strerror}" if error.strerror else str(error))
        if output != "-":
            _close_quietly(stream)
        ctx.exit(2)
    finally:
        if annotator is not None:
            annotator.close()
    ctx.exit(2 if problems else 1 if failed else 0)


def _close_quietly(stream: TextIO) -> None:
    """Close a report file after a failed write, ignoring a second failure."""
    try:
        stream.close()
    except OSError:
        pass


def _silence_stdout() -> None:
    """Point standard output at the null device so the exit flush cannot fail."""
    try:
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
    except (OSError, ValueError, AttributeError):
        pass
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cli.py -q -p no:cacheprovider`
Expected: `43 passed`.

- [ ] **Step 6: Lint, format and type-check**

Run: `ruff format --check python/oehealth/cli tests/python/test_cli.py && ruff check python/oehealth/cli tests/python/test_cli.py && mypy --python-executable /Users/johnss51/Applications/micromamba/envs/main/bin/python python/oehealth/cli tests/python/test_cli.py`
Expected: no reformatting, `All checks passed!`, `Success: no issues found`.

- [ ] **Step 7: Run the whole Python suite**

Run: `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q -p no:cacheprovider`
Expected: every test passes (the CLI adds 43 to the existing count).

- [ ] **Step 8: Commit**

```bash
git add python/oehealth/cli tests/python/test_cli.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: write annotated structures from oehealth check"
```

---

### Task 6: README section and the installed-script check in CI

**Risk tier:** high — edits the release workflow whose wheel jobs gate the PyPI upload

**Depends on:** Task 5

**Files:**
- Modify: `README.md:296-298` (insert the new section before `## Project Structure`) and `README.md:325` (structure tree)
- Modify: `.github/workflows/build-wheels.yml:161-165`, `:264-268`, `:407-410`

**Interfaces:**
- Consumes: the command and options as built in Tasks 1 to 5.
- Produces: nothing code depends on.

- [ ] **Step 1: Add the README section**

In `README.md`, insert the following immediately before the line `## Project Structure` (after the paragraph that ends "No SMILES round-trip or manual pointer handling is needed."), leaving one blank line between it and the heading:

```markdown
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
always hold every finding. `--annotate PATH` also writes each molecule with
the severity code of each atom (0 to 3, as `annotate_molecule` writes it) in
the B-factor column, and `--by-residue` gives every atom its residue's worst
severity. The path must end in `.pdb`, `.ent`, `.cif` or `.oeb`, optionally
followed by `.gz`, because other formats drop the B-factor.

The exit status is 0 when no molecule's root status is FAIL or ERROR, and 1
when one is; `--fail-on warn` makes WARN fail too. It is 2 for a usage or
input problem, which takes precedence: an unknown name, an input that cannot
be read, a molecule without 3D coordinates (reported on standard error and
skipped), an output path that names an input, or a failed write.
```

- [ ] **Step 2: Add the cli package to the structure tree**

In `README.md`, replace

```
            view.py                 # Optional 3D and 2D drawing (oehealth[view])
```

with

```
            view.py                 # Optional 3D and 2D drawing (oehealth[view])
            cli/                    # The oehealth command (check, list)
```

- [ ] **Step 3: Check every README command against the built CLI**

Run each, from the repository root, with `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli` in place of `oehealth`, using `tests/data/STI_ideal.sdf` for `poses.sdf`, `tests/data/1crn.pdb` for `*.pdb`, and `$TMPDIR` for the output files:

```bash
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/1crn.pdb; echo "exit $?"
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/1crn.pdb --findings; echo "exit $?"
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/STI_ideal.sdf --format json -o "$TMPDIR/report.json"; echo "exit $?"
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/1crn.pdb --format csv --min-severity error; echo "exit $?"
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m oehealth.cli check tests/data/1crn.pdb --annotate "$TMPDIR/annotated.pdb"; echo "exit $?"
```

Expected: each prints `exit 0`; the CSV run prints only the header line.

- [ ] **Step 4: Run the installed script in each wheel test job**

In `.github/workflows/build-wheels.yml`, in the Linux job's "Test wheel" step, replace

```yaml
          /opt/venv/bin/pytest tests/python/ -v -s
```

with

```yaml
          /opt/venv/bin/pytest tests/python/ -v -s
          /opt/venv/bin/oehealth --help
```

In the macOS job's "Test wheel" step, replace

```yaml
          pip install pytest
          pip install dist/oehealth-*.whl
          pytest tests/python/ -v -s
```

with

```yaml
          pip install pytest
          pip install dist/oehealth-*.whl
          pytest tests/python/ -v -s
          oehealth --help
```

In the Windows job's "Test wheel" step (which runs under `shell: bash`), replace

```yaml
          echo "OK: extension links python3.dll only"

      - name: Test wheel
        run: |
          pip install dist/oehealth-*.whl
          pytest tests/python/ -v -s
```

with

```yaml
          echo "OK: extension links python3.dll only"

      - name: Test wheel
        run: |
          pip install dist/oehealth-*.whl
          pytest tests/python/ -v -s
          oehealth --help
```

The pytest runs use `python -m oehealth.cli` and `CliRunner`, and a development checkout installs no script, so this step is what proves the console script works on each platform.

- [ ] **Step 5: Check the workflow still parses**

Run: `/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import yaml; yaml.safe_load(open('.github/workflows/build-wheels.yml')); print('ok')"`
Expected: `ok`. Then `grep -n "oehealth --help" .github/workflows/build-wheels.yml` shows exactly three lines.

- [ ] **Step 6: Commit**

```bash
git add README.md .github/workflows/build-wheels.yml
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: document the oehealth command and check it in the wheel jobs"
```
