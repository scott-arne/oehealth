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


IMAGE_NOTE = "S9: 1.790 1.790 0.007 1.783 1.795 13"


def test_checker_rejects_a_text_row_matching_the_image_rows_line() -> None:
    checker = load_checker()
    image_row = sample_row(check="image", image_note=IMAGE_NOTE)
    report = checker.check_rows(
        [image_row, sample_row(row="248")], checker.tokenize_lines(SAMPLE_LINE)
    )
    assert report.attested == 1
    assert report.matched == 0
    assert len(report.failures) == 1
    assert "row 248" in report.failures[0]


def test_checker_rejects_an_image_row_with_no_line_in_the_text_layer() -> None:
    checker = load_checker()
    row = sample_row(check="image", image_note=IMAGE_NOTE)
    report = checker.check_rows([row], checker.tokenize_lines(NEXT_LINE))
    assert report.attested == 0
    assert len(report.failures) == 1
    assert "row 247" in report.failures[0]


def test_checker_anchors_a_garbled_image_row_line() -> None:
    checker = load_checker()
    garbled = "   Csp3-Cl   C-CH2-CI       1SO5   1.790   0,004   1.783   1.795      13"
    lines = checker.tokenize_lines(garbled + "\n" + NEXT_LINE)
    rows = [sample_row(check="image", image_note=IMAGE_NOTE), sample_row(row="248", **NEXT_VALUES)]
    report = checker.check_rows(rows, lines)
    assert (report.matched, report.attested, report.failures) == (1, 1, [])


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
