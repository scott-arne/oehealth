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
