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
