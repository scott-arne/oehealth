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
