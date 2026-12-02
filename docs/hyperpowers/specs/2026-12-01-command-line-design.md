# Command Line Interface: Design

Date: 2026-12-01
Status: approved design

## Goal

Run oehealth's assessments from a shell on one or many structure files, and
read the results as terminal tables or write them to a file (JSON, JSON Lines,
CSV), with an optional copy of each structure annotated with per-atom
severity. The command is `oehealth`, installed with the Python package.

## Scope

In scope:

- An `oehealth` command with two subcommands, `check` and `list`, installed
  as a console script of the Python package and runnable as
  `python -m oehealth.cli`.
- Reading every molecule of every input file that OEChem can open.
- Running the default suites, or the suites and single assessments named on
  the command line.
- Four report formats (table, JSON, JSON Lines, CSV) and an annotated
  structure output beside any of them.
- An exit status that a shell or CI job can act on.
- Tests, a README section, and the dependency changes.

Out of scope:

- A C++ executable.
- Flags for every assessment threshold, and option files.
- Reading structures from standard input.
- Running molecules in parallel.
- HTML or 3D views from the command line (`oehealth.view` covers notebooks).
- The version bump itself: `vrzn bump minor -y` to 0.4.0 happens at release,
  not in a plan task.

## Decisions

- **A Python console script built on click and rich-click.** The CLI is the
  `oehealth.cli` package, installed as `[project.scripts] oehealth =
  "oehealth.cli:main"`, so `pip install oehealth` gives the command on every
  platform the wheels CI builds. It calls the library through the existing
  bindings and takes JSON from the C++ `to_json`. This keeps the record "C++
  first" (docs/hyperpowers/decisions/2026-11-18-c-first.md), which rejected
  Python-side suites and reports because C++ callers must be able to run
  whole suites: the CLI's root is a C++ `AssessmentSuite`, its result is the
  C++ result, and its report writers only lay out what the C++ `to_json`
  already produced, so a C++ caller loses nothing and no result model exists
  only in Python. Rejected: a C++ executable (a new CMake
  target, binary packaging inside or beside the wheel on four platforms, and
  C++ argument and table code, for users who already have Python because the
  toolkit wheel needs it); both a C++ binary and a Python wrapper (two
  surfaces to keep in step with no user who needs the C++ one); argparse
  (stdlib, but the user chose click with rich-click for its composable
  commands and rich-formatted help); typer (adds typer on top of click for
  nothing the CLI needs).
- **One command group with `check` and `list` subcommands.** `oehealth check
  FILES...` does the work and `oehealth list` shows the names `check`
  accepts. A later command (such as one that only annotates) is added without
  changing existing calls. Rejected: a single command with a `--list` flag
  (shortest to type, but a second verb later would break calls or need
  awkward flags).
- **Every molecule of every input file is assessed.** A docked-pose SDF or a
  set of PDB files is one run; each molecule gives one record, which JSON
  and JSON Lines write whole and CSV and the tables flatten into rows.
  Rejected: one
  structure per run (batch users would loop in the shell, and adding batch
  later would change the JSON shape); several files but the first molecule
  of each (silently skips the rest of a multi-molecule SDF).
- **By default each molecule runs protein_health and ligand_geometry under
  one root; `--suite` and `--assessment` narrow it.** The root is a C++
  `AssessmentSuite` named `oehealth`, built from the library's suite
  factories and assessment classes, and it is present whatever the flags, so
  the JSON shape never depends on them. A suite with nothing to check reports
  NOT_APPLICABLE, so a ligand SDF, a protein and a complex all work without
  flags. Rejected: a required `--suite` flag (the user must know the names,
  and a complex needs two flags); choosing suites by content (a second copy
  of the protein and small-molecule rules the suites already apply).
- **Every writer reads the `to_json` object.** Each molecule's result is
  converted with `to_json` once and parsed; the JSON, JSON Lines, CSV and
  table writers all read that object. Rejected: building the table and CSV
  from the SWIG result objects (a second reading of the result model, so the
  table could disagree with the JSON).
- **Four report formats, and annotation as its own flag.** `--format
  table|json|jsonl|csv` chooses the report; `--annotate PATH` writes
  annotated structures in the same run, so a JSON report and a structure to
  colour in PyMOL come from one pass. Rejected: annotation as a fifth
  `--format` (a structure is not a report, and choosing it would drop the
  report).
- **The table shows one row per molecule and leaf assessment; `--findings`
  adds a findings table.** The summary stays readable for a batch, and
  `--min-severity` filters the findings. Rejected: summary and findings
  always (long for 1A6M or a large SDF); findings only (a clean structure
  prints nothing, and statuses and metrics are lost).
- **rich, click and rich-click are core dependencies.** The command works
  after a plain `pip install oehealth`, and rich gives coloured, wrapped
  tables that fall back to plain text when piped. Rejected: plain stdlib
  tables (no colour, and long messages run past the terminal edge); a `cli`
  extra with a plain-text fallback (two code paths to test, and a command
  that changes its output depending on what else is installed).
- **Exit status 0, 1 or 2, with `--fail-on`.** 0 when every molecule passes,
  warns or is not applicable; 1 when any root status is FAIL or ERROR (or
  WARN under `--fail-on warn`); 2 for usage and input problems, which take
  precedence. CI can fail a step on bad structures without parsing output.
  Rejected: always 0 (scripts would have to parse the JSON); one code per
  status (every WARN run would look like a failure to `set -e`).
- **Only reading and severity flags in this version.** `--altloc`,
  `--completeness-severity` and `--min-severity` cover the documented use
  cases; thresholds stay the library defaults. Rejected: a flag for every
  option (about 25 flags to name, document and test, changing whenever an
  options struct does); an options file (a new schema to document before
  anyone has asked for thresholds).
- **The CLI is tested in Python by invoking `main`.** click's `CliRunner`
  runs every command in-process on the files in `tests/data`; one subprocess
  test runs `python -m oehealth.cli --help`. Rejected: shelling out for every
  test (slow, and failures report less).
- **`--annotate` writes only PDB, mmCIF or OEB.** These keep the residue
  B-factor that `annotate_molecule` writes; SDF, MOL2 and SMILES keep neither
  it nor per-atom data, so an annotated SDF would silently carry nothing.
  Rejected: any extension OEChem writes (the annotation is lost without a
  message for most of them); a new molecule-level SD tag schema for ligands
  (a format to design and document before anyone has asked for it).
- **A molecule that cannot be run is an input problem.** A molecule without
  3D coordinates makes `Run` raise before any suite can report ERROR; the
  CLI reports it on stderr, skips it, and exits 2. Rejected: a synthetic
  ERROR record built in Python (a result the C++ library never produced,
  against "Every writer reads the `to_json` object").

## Package layout

`python/oehealth/cli/`, a package that `oehealth/__init__.py` never imports,
so `import oehealth` loads nothing new:

| File | Holds |
|---|---|
| `__init__.py` | The rich-click group `main` and the `check` and `list` commands; option parsing and the exit status. |
| `__main__.py` | Calls `main()`, for `python -m oehealth.cli`. |
| `reading.py` | `read_molecules(paths, altloc, problem)`, which yields `(source, index, molecule)` and calls `problem(path, reason)` for each file it cannot read; `same_file(first, second)` for the output-path checks. |
| `running.py` | The name tables for suites and assessments, and `build_root(suites, assessments, completeness_severity)`. |
| `writers.py` | The record builder and the table, JSON, JSON Lines and CSV writers. |
| `annotate.py` | The annotated-structure writer. |

Both `pyproject.toml` (root) and `python/pyproject.toml` gain:

```toml
[project.scripts]
oehealth = "oehealth.cli:main"
```

and the dependencies `rich>=13.0`, `click>=8.1` and `rich-click>=1.8`
beside `openeye-toolkits`. `python/pyproject.toml` lists its packages by
name, so its `[tool.setuptools] packages` becomes `["oehealth",
"oehealth.cli"]`. The root build needs no change for this:
scikit-build-core's default package discovery copies the whole
`python/oehealth` tree into the wheel, which is how `view.py` reaches the
0.3.0 wheel.

In `.github/workflows/build-wheels.yml`, each job that installs the built
wheel and runs `tests/python` (Linux, macOS, Windows) also runs
`oehealth --help` after the tests, so the installed console script is
checked on every platform at release. Assumption: these floors work, validate via the
wheels CI test job, which installs the newest releases, and a local run at
the installed versions (rich 15.0.0, click 8.5.1, rich-click 1.9.9).

## Commands

### `oehealth check [OPTIONS] FILES...`

`FILES` is one or more paths (click checks that each exists). Each is opened
with `oemolistream`, so the format comes from the extension, compressed files
included, and every molecule in it is read with OEChem's default flavors.

| Option | Values | Default | Effect |
|---|---|---|---|
| `--suite NAME` | `protein_health`, `protein_geometry`, `ligand_geometry` | (none) | Repeatable. Adds the suite to the root. |
| `--assessment NAME` | the 14 names below | (none) | Repeatable. Adds the single assessment to the root. |
| `--completeness-severity` | `info`, `warning` | `warning` | Passed to `make_protein_health_suite`, and to `MissingAtomOptions` and `ChainBreakOptions` when `missing_atoms` or `chain_breaks` is chosen alone. |
| `--altloc` | flag | off | Reads PDB files with `OEIFlavor_Generic_Default \| OEIFlavor_PDB_Default \| OEIFlavor_PDB_ALTLOC`, so every alternate location is kept. |
| `--format` | `table`, `json`, `jsonl`, `csv` | `table` | The report format. |
| `-o`, `--output PATH` | path or `-` | `-` (stdout) | Where the report goes. |
| `--findings` | flag | off | Adds the findings table. Usage error with any format but `table`. |
| `--min-severity` | `info`, `warning`, `error` | `info` | Filters findings in the findings table and the CSV. Given explicitly with `json` or `jsonl` (which are always complete), or with `table` but no `--findings`, it is a usage error. |
| `--annotate PATH` | path ending `.pdb`, `.ent`, `.cif` or `.oeb`, each optionally `.gz` | (none) | Writes annotated structures (see Annotation). Any other extension is a usage error. |
| `--by-residue` | flag | off | With `--annotate`, sets `AnnotationOptions.by_residue`. Usage error without `--annotate`. |
| `--fail-on` | `fail`, `warn` | `fail` | Which root statuses give exit status 1. |

Assessment names, as `GetName()` returns them: `atom_integrity`,
`bond_angles`, `bond_lengths`, `buried_unsatisfied_hbonds`, `ca_chirality`,
`cbeta_deviation`, `chain_breaks`, `clashes`, `ligand_bond_lengths`,
`ligand_planarity`, `missing_atoms`, `peptide_omega`, `ramachandran`,
`valence`.

With no `--suite` and no `--assessment`, the root holds
`make_protein_health_suite(severity)` then `make_ligand_geometry_suite()`.
Otherwise it holds the named suites in the order given, then the named
assessments in the order given; a name given twice is used once. The root is
`AssessmentSuite("oehealth", "Assessments chosen on the oehealth command
line.", children)`.

### `oehealth list`

Prints two tables: the suites (name, description, the names of their
children) and the single assessments (name, description), from `GetName()`,
`GetDescription()` and `GetChildren()` of objects built by the same name
tables `check` uses, so the two can never disagree.

The usage errors in the options table are the only rejected combinations.
`--completeness-severity` is accepted even when none of `protein_health`,
`missing_atoms` and `chain_breaks` runs, because the default root always
contains one and rejecting it would make the flag depend on `--suite`.

## Records and report formats

Each molecule is run through the root, and its result is converted with
`json.loads(oehealth.to_json(result))`. A record is:

```json
{"source": "tests/data/1crn.pdb", "index": 0, "title": "CRAMBIN", "result": {}}
```

`source` is the path as given on the command line, `index` the 0-based
position of the molecule in its file, `title` the molecule's title, and
`result` the `to_json` object. Molecules are read, assessed and written one
at a time, and no writer keeps records: the JSON writer writes its envelope
first, each record as it arrives, and the closing brackets at the end. The
table writer keeps its rows (not records) until the end, because a table
needs every row to size its columns.

### JSON

```json
{"oehealth_version": "0.3.0", "schema_version": 2, "molecules": [record, ...]}
```

`oehealth_version` is always `oehealth.__version__` (0.3.0 shown); `schema_version` is
`oehealth.JSON_SCHEMA_VERSION` and names the format of each `result`.

### JSON Lines

One record per line, written and flushed as each molecule finishes.

### CSV

One row per finding at or above `--min-severity`, in result-tree order (a
node's own findings, then its children's, depth first), written with the
`csv` module. Columns:

`source, index, title, assessment, code, severity, kind, chain,
residue_name, residue_number, insert_code, subject_atoms, partner_atoms,
observed, expected, deviation, message`

- `assessment` is the name of the assessment whose node holds the finding.
- The residue columns come from the first atom whose role is `subject`, or
  from the first atom when none is.
- `subject_atoms` and `partner_atoms` list atoms of that role as
  `<chain> <residue_name> <residue_number><insert_code> <atom_name>` (for
  example `A GLU 23 CD`), joined by `; `. CONTEXT atoms are left out.
- A null `observed`, `expected` or `deviation` is an empty cell.

### Table

The summary table has one row per molecule and leaf assessment (a node with
no children), in result-tree order. Columns: source, index, title, assessment,
status, findings (`INFO/WARNING/ERROR` counts, for example `0/17/0`), and
metrics (`name=value` pairs, values as `to_json` gives them). Status is
coloured PASS green, WARN `#F58518`, FAIL and ERROR `#E45756`, NOT_APPLICABLE
dim. rich wraps cells to the terminal width; when the output is not a
terminal (a pipe or `-o`), it writes plain text with no colour codes.

With `--findings`, a second table follows: one row per finding at or above
`--min-severity`, with columns source, index, title, assessment, severity
(coloured as `oehealth.view.SEVERITY_COLORS`, whose values the CLI copies so
that it does not import cnotebook), residue (`A GLU 23`, from the same atom
as the CSV), atoms (subject atom names), and message.

## Annotation

With `--annotate PATH`, `PATH` is opened with `oemolostream` before the first
molecule is read, so the format comes from its extension. For each molecule,
after it is assessed: `copy = oechem.OEGraphMol(mol)`,
`oehealth.annotate_molecule(copy, result, options)`, and
`oechem.OEWriteMolecule(stream, copy)`. The molecule read from the input is
never changed. `options` is `AnnotationOptions()` with `by_residue` from
`--by-residue`.

`annotate_molecule` writes the severity code to each atom's residue B-factor
and to the per-atom generic data tags `oehealth_severity` and
`oehealth_codes`. PDB, mmCIF and OEB files keep residue B-factors (checked by
writing an annotated crambin to each and reading it back: 17 atoms with a
nonzero B-factor in all three); SDF, MOL2 and SMILES keep neither the
B-factor nor per-atom data, so the CLI accepts only the four extensions in
the options table. OEB also keeps per-atom generic data, so the two tags
reach an OEB file; the CLI promises only the B-factor, which every accepted
format keeps.

## Errors and exit status

| Exit status | When |
|---|---|
| 0 | Every molecule's root status is PASS, WARN or NOT_APPLICABLE. |
| 1 | Some molecule's root status is FAIL or ERROR, or WARN under `--fail-on warn`. |
| 2 | A usage or input problem (below). Takes precedence over 1. |

Usage and input problems:

- An unknown `--suite` or `--assessment` name, a missing input file, or a
  flag used with a format it does not apply to: click reports it before
  anything runs.
- An `-o` or `--annotate` path that names an input file, or the same file
  as the other: rejected before anything is opened. Two paths are the same
  file when `os.path.samefile` says so (for paths that exist) or when their
  `os.path.realpath` values are equal (for paths that do not yet exist), so
  relative paths and symlinks are caught. `-o -` is never compared.
- An `-o` or `--annotate` path that cannot be opened for writing: reported
  before the first molecule is read.
- An input file that `oemolistream` cannot open, or that yields no
  molecules: reported on stderr as `oehealth: <path>: <reason>`; the
  remaining files are still checked and the run ends with 2.
- A molecule whose run raises: `Assessment::Run` throws
  `std::invalid_argument` (a Python `ValueError`) for a non-empty molecule
  without 3D coordinates, such as a 2D SDF record or a SMILES, before any
  suite can turn it into an ERROR result. The CLI catches any exception
  from `root.Run` for that one molecule, reports
  `oehealth: <path>: molecule <index>: <message>` on stderr, writes no
  record and no annotated copy for it, checks the remaining molecules, and
  ends the run with 2.
- A failed write: an `OSError` while writing, flushing or closing the
  report, or `OEWriteMolecule` returning a status other than
  `OEWriteMolReturnCode_Success` for the annotated copy. The run stops at
  once with `oehealth: <path>: <reason>` on stderr and exits 2. A closed
  pipe on stdout (`oehealth check ... | head`) stops the run the same way
  but prints nothing.

The JSON writer closes its document whenever the run stops after it has
started writing, except after a failed write, so a run with a bad input file
still produces valid JSON holding the molecules that were read.

Every message goes to stderr, so a JSON report on stdout stays parseable,
and none of these cases prints a Python traceback. An assessment that cannot
run once `Run` has started reports status ERROR inside its result, as the
library does today, and counts toward exit status 1.

## Tests

`tests/python/test_cli.py`, using `click.testing.CliRunner` on
`oehealth.cli.main` and files in `tests/data`:

- `list` names the three suites and all 14 assessments.
- `check tests/data/1crn.pdb` prints a summary row for every leaf
  assessment of the default root.
- `--format json`: the envelope has `oehealth_version`, `schema_version`
  and `molecules`; `molecules[0]["result"]` equals
  `json.loads(to_json(root.Run(mol)))` for the same root built directly.
- `--format jsonl` on a two-molecule SDF written to `tmp_path` (two copies
  of `STI_ideal.sdf`) gives two lines, with indexes 0 and 1.
- `--format csv`: the header is exactly the column list above; the row
  count equals the number of findings at or above `--min-severity`;
  `--min-severity error` on crambin gives a header and no rows.
- `--annotate out.pdb` on crambin writes the same B-factors (0-3) that
  `annotate_molecule` gives the molecule directly, and `--annotate out.oeb`
  does too; `--annotate out.sdf` is a usage error (2); `--by-residue`
  without `--annotate` is a usage error (2).
- Exit status: crambin gives 0; crambin with `--fail-on warn` gives 1;
  imatinib with atom 0 moved 0.5 Å (as `distorted_imatinib` in
  `tests/python/test_view.py` builds it), written to an SDF in `tmp_path`,
  gives 1 from its ERROR bond-length findings; a missing file gives 2; an
  empty file beside crambin gives 2 and still reports crambin; an unknown
  `--suite` gives 2; `--findings --format json` gives 2; explicit
  `--min-severity` with `--format json`, and with `table` but no
  `--findings`, gives 2.
- A molecule without coordinates (a SMILES file in `tmp_path` holding
  `CCO`, given after crambin; `Run` raises `ValueError: ... the molecule has
  no 3D coordinates` for it) gives exit 2, a stderr line naming that file
  and molecule 0, no traceback, and a JSON report holding only crambin.
- With `--format json`, an empty file beside crambin still gives a JSON
  document that parses and holds crambin.
- `-o` naming an input file, `--annotate` naming an input file, `-o` and
  `--annotate` naming the same file, and `-o` given as a symlink to an
  input file in `tmp_path` each give 2, and the input file is unchanged.
- An `--annotate` path in a directory that does not exist gives 2 before
  any report is written.
- The summary and findings tables carry an `index` column: on a two-molecule
  SDF whose molecules share a title, the rows differ by index.
- A table written with `-o` to a file contains no ANSI escape codes.
- `--altloc` on `1A6M.pdb` changes the number of findings.
- `--suite protein_geometry --assessment clashes` gives a root with exactly
  those two children, in that order.
- A subprocess runs `python -m oehealth.cli --help` and exits 0.
- The installed console script is checked by the wheels CI step
  (`oehealth --help`), not by pytest, because a development run with
  `PYTHONPATH=python` installs no script.

ruff (check and format) and mypy cover `python/oehealth/cli/` and the test
file.

## Documentation

The README gains a "Command line" section after "Usage", with examples of a
table run, a JSON report, a CSV of errors only, annotation, and the exit
status.
