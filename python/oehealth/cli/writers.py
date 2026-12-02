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
