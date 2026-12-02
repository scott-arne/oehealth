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
