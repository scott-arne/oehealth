"""Draw oehealth findings in cnotebook's 3D viewer.

Install the optional dependencies with ``pip install "oehealth[view]"``.
"""

from __future__ import annotations

import re
import warnings
import weakref
from collections import defaultdict
from collections.abc import Iterable

try:
    from cnotebook import C3D
    from cnotebook.core.convert import convert_molecule
except ImportError as error:
    raise ImportError(
        'oehealth.view needs cnotebook; install it with: pip install "oehealth[view]"'
    ) from error

from openeye import oechem

import oehealth

__all__ = ["SEVERITY_COLORS", "show_3d"]

SEVERITY_COLORS: dict[int, str] = {
    oehealth.Severity_INFO: "#4C78A8",
    oehealth.Severity_WARNING: "#F58518",
    oehealth.Severity_ERROR: "#E45756",
}

# Severities in drawing order, so that a later (worse) colour wins on an atom.
_SEVERITY_ORDER = (oehealth.Severity_INFO, oehealth.Severity_WARNING, oehealth.Severity_ERROR)

_UNSAFE_ENTRY_CHARS = re.compile(r"[^A-Za-z0-9_.-]")

# Entry names each viewer has been given by show_3d. C3D renames a repeated entry
# without saying so, and selections would then name the wrong entry.
_ENTRIES: weakref.WeakKeyDictionary[C3D, set[str]] = weakref.WeakKeyDictionary()

# (chain, residue number, insertion code)
_ResidueKey = tuple[str, int, str]
# (atom name, residue number, alternate location) of one PDB record
_Record = tuple[str, int, str]


def _findings(result: oehealth.AssessmentResult, min_severity: int) -> list[oehealth.Finding]:
    """Return the findings of a result tree at or above a severity, depth first."""
    return [
        located.finding
        for located in oehealth.FindingIndex(result).Findings()
        if located.finding.severity >= min_severity
    ]


def _entry_name(name: str | None, mol: oechem.OEMolBase) -> str:
    """Return an entry name the selection language accepts unquoted."""
    entry = _UNSAFE_ENTRY_CHARS.sub("_", name or mol.GetTitle() or "structure")
    return entry or "structure"


def _residue_key_of(atom: oechem.OEAtomBase) -> _ResidueKey:
    residue = oechem.OEAtomGetResidue(atom)
    return (
        residue.GetExtChainID().strip(),
        residue.GetResidueNumber(),
        residue.GetInsertCode().strip(),
    )


def _pdb_records(text: str) -> dict[int, _Record]:
    """Map the serial of each ATOM and HETATM record to what the record holds."""
    records: dict[int, _Record] = {}
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            records[int(line[6:11])] = (
                line[12:16].strip(),
                int(line[22:26]),
                line[16:17].strip(),
            )
    return records


def _serials(numbered: oechem.OEMolBase) -> dict[int, tuple[int, _Record | None]]:
    """Map each atom index of a numbered copy to its serial in cnotebook's text.

    The copy's atoms carry serials 1 to N in atom order (see ``_numbered_copy``),
    so each atom's serial is known without matching identifiers. The PDB text is
    read only to confirm that a record with that serial is there and to learn
    what it holds; chains are never compared, because a PDB record keeps one
    character of an extended chain id. In SDF text an atom's serial is its
    0-based position, and the value holds no record.
    """
    data = convert_molecule(numbered, generate_3d=False)
    atoms = list(numbered.GetAtoms())
    if data.format != "pdb":
        return {atom.GetIdx(): (position, None) for position, atom in enumerate(atoms)}
    records = _pdb_records(data.data)
    return {
        atom.GetIdx(): (serial, records[serial])
        for serial, atom in enumerate(atoms, start=1)
        if serial in records
    }


def _numbered_copy(mol: oechem.OEMolBase) -> oechem.OEGraphMol:
    """Return a copy of mol whose atoms carry serial numbers 1 to N in atom order.

    OEChem's PDB writer writes each atom's stored serial number, which is 0 for
    atoms made in memory and repeats for copied records, and an ``index`` term
    selects every atom with that serial. Renumbering a copy makes each serial
    name one atom without changing the caller's molecule.
    """
    copy = oechem.OEGraphMol(mol)
    for serial, atom in enumerate(copy.GetAtoms(), start=1):
        residue = oechem.OEAtomGetResidue(atom)
        residue.SetSerialNumber(serial)
        oechem.OEAtomSetResidue(atom, residue)
    return copy


def _selection(entry: str, serials: Iterable[int]) -> str:
    terms = " or ".join(f"index {serial}" for serial in sorted(set(serials)))
    return f"entry {entry} and ({terms})"


def _points_molecule(points: list[oehealth.Point], title: str) -> oechem.OEGraphMol:
    """Return a molecule with one unbonded atom at each point."""
    mol = oechem.OEGraphMol()
    mol.SetTitle(title)
    for point in points:
        atom = mol.NewAtom(oechem.OEElemNo_C)
        atom.SetName(point.name)
        mol.SetCoords(atom, oechem.OEFloatArray([point.x, point.y, point.z]))
    mol.SetDimension(3)
    return mol


def show_3d(
    mol: oechem.OEMolBase,
    result: oehealth.AssessmentResult,
    *,
    min_severity: int = oehealth.Severity_INFO,
    viewer: C3D | None = None,
    name: str | None = None,
) -> C3D:
    """Draw the findings of a result on its molecule in a cnotebook 3D viewer.

    The molecule is added as one entry, the residues holding any referenced atom
    are shown as sticks and the rest of a protein as cartoon, and subject atoms
    are coloured by severity (worst on top). Contacts and links are joined by a
    dashed distance, as are buried atoms and their partners. Residue findings are
    labelled, and named points (such as ``ideal_cb``) are added as a second
    entry, ``<entry>_points``, of small spheres.

    :param mol: The molecule the result was computed on.
    :param result: An assessment or suite result.
    :param min_severity: Draw only findings at or above this severity.
    :param viewer: A viewer to add to. Give a ``name`` for which neither
        ``<name>`` nor ``<name>_points`` is already an entry in it.
    :param name: Entry name; defaults to the molecule's title, then
        ``"structure"``. Characters outside ``A-Z a-z 0-9 _ . -`` become ``_``.
    :returns: The viewer, still open to further changes.
    :raises ValueError: If an earlier ``show_3d`` call on this viewer used the
        entry name or its points entry name.
    """
    viewer = C3D() if viewer is None else viewer
    entry = _entry_name(name, mol)
    names = {entry, f"{entry}_points"}
    used = _ENTRIES.setdefault(viewer, set())
    if names & used:
        raise ValueError(
            f"entry {entry!r} or {entry + '_points'!r} was already added to this viewer; "
            "pass a different name"
        )
    used |= names

    numbered = _numbered_copy(mol)
    viewer.add_molecule(numbered, name=entry, generate_3d=False)
    findings = _findings(result, min_severity)
    serial_of = _serials(numbered)
    # The copy keeps the atom order of mol, so positions translate indices.
    index_of = {
        atom.GetIdx(): copy_atom.GetIdx()
        for atom, copy_atom in zip(mol.GetAtoms(), numbered.GetAtoms(), strict=True)
    }

    unmatched = 0

    def serial(ref: oehealth.AtomRef) -> int | None:
        nonlocal unmatched
        found = serial_of.get(index_of.get(ref.atom_idx, -1))
        record = None if found is None else found[1]
        # A record that does not hold the referenced atom (name, residue number
        # and alternate location) means the result came from another molecule.
        # 3Dmol.js reads only blank and "A" alternate locations from PDB text, so
        # an atom of any other conformer is not in the viewer.
        if (
            found is None
            or (record is not None and record != (ref.atom_name, ref.residue_number, ref.alt_loc))
            or (record is not None and ref.alt_loc not in ("", "A"))
        ):
            unmatched += 1
            return None
        return found[0]

    referenced: set[int] = set()
    residues: set[_ResidueKey] = set()
    colored: dict[int, set[int]] = defaultdict(set)
    distances: list[tuple[int, int]] = []
    labels: list[tuple[int, str]] = []
    points: list[oehealth.Point] = []
    for finding in findings:
        mapped = [(ref, serial(ref)) for ref in finding.atoms]
        for ref, number in mapped:
            if number is None:
                continue
            referenced.add(number)
            residues.add((ref.chain_id, ref.residue_number, ref.insert_code))
            if ref.role == oehealth.AtomRole_SUBJECT:
                colored[finding.severity].add(number)
        kind = finding.kind
        numbers = [number for _, number in mapped]
        if kind in (oehealth.FindingKind_CONTACT, oehealth.FindingKind_LINK):
            ends = [number for number in numbers if number is not None]
            if len(numbers) == 2 and len(ends) == 2:
                distances.append((ends[0], ends[1]))
        elif kind == oehealth.FindingKind_ATOM:
            subject = next(
                (n for r, n in mapped if r.role == oehealth.AtomRole_SUBJECT and n is not None),
                None,
            )
            partner = next(
                (n for r, n in mapped if r.role == oehealth.AtomRole_PARTNER and n is not None),
                None,
            )
            if subject is not None and partner is not None:
                distances.append((subject, partner))
        elif kind == oehealth.FindingKind_RESIDUE:
            anchor = next((n for r, n in mapped if r.atom_name == "CA" and n is not None), None)
            if anchor is None:
                anchor = numbers[0] if numbers else None
            if anchor is not None and finding.atoms:
                first = finding.atoms[0]
                text = f"{first.residue_name}{first.residue_number}{first.insert_code}"
                if finding.code == "missing_atoms":
                    text += " missing " + ", ".join(finding.missing_atom_names)
                elif finding.code == "ramachandran_outlier":
                    text += " Ramachandran outlier"
                labels.append((anchor, text))
        points.extend(finding.points)

    if unmatched:
        warnings.warn(
            f"{unmatched} atom reference(s) matched no atom in the viewer and are not drawn",
            stacklevel=2,
        )

    is_protein = oechem.OECount(mol, oechem.OEIsStandardAminoAcid()) > 0
    if is_protein:
        viewer.add_style("cartoon", f"entry {entry}")
        residue_serials = [
            found[0]
            for atom in mol.GetAtoms()
            if _residue_key_of(atom) in residues
            and (found := serial_of.get(index_of[atom.GetIdx()])) is not None
        ]
        if residue_serials:
            viewer.add_style("stick", _selection(entry, residue_serials))
    else:
        viewer.add_style("stick", f"entry {entry}")
    for severity in _SEVERITY_ORDER:
        if colored[severity]:
            viewer.set_color(_selection(entry, colored[severity]), SEVERITY_COLORS[severity])
    for first_serial, second_serial in distances:
        viewer.measure_distance(
            _selection(entry, [first_serial]), _selection(entry, [second_serial])
        )
    for anchor, text in labels:
        viewer.label_residues(_selection(entry, [anchor]), text)
    if points:
        viewer.add_molecule(
            _points_molecule(points, f"{entry}_points"), name=f"{entry}_points", generate_3d=False
        )
        viewer.add_style({"sphere": {"radius": 0.3}}, f"entry {entry}_points")
    if referenced:
        viewer.zoom_to(_selection(entry, referenced))
    return viewer
