from pathlib import Path
from unittest.mock import patch

import pytest

from gerbil.contig import Contig
from gerbil.parsers.busco_tsv import parse_busco_tsv
from gerbil.parsers.fai import parse_fai

FIXTURE_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def example_contig_dict():
    example_contig_dict: dict[str, Contig] = parse_fai(FIXTURE_DIR / "ilAceEphe1.fai")
    _, _ = parse_busco_tsv(FIXTURE_DIR / "ilAceEphe1.tsv", example_contig_dict)
    return example_contig_dict


def test_correct_tsv_parsing(example_contig_dict):
    """Test if parsing (and growing dict) is successful under correct/expected input"""

    contig = example_contig_dict["CFRKOI010000001.1"]
    assert contig.name == "CFRKOI010000001.1"
    assert contig.length == 987113
    assert len(contig.busco_list) == 55
    assert "6718at6029" in contig.busco_list


def test_empty_tsv_file(tmp_path):
    """Test if an empty TSV file passes correctly (this error is caught by validate.py)"""

    path = tmp_path / "empty.tsv"
    path.write_text("")

    contigs = {
        "contig1": Contig("contig1", 200, []),
        "contig2": Contig("contig2", 200, []),
    }

    contigs_after_busco = contigs.copy()
    parse_busco_tsv(path, contigs_after_busco)

    assert contigs_after_busco == contigs


def test_tsv_missing_columns(tmp_path, example_contig_dict):
    """Test if TSV file with a missing column is rejected correctly"""

    path = tmp_path / "bad.tsv"
    path.write_text(
        "10362at6029\tDuplicated\tCFRKOI010000017.1\t731267\t734918\t+\t442.7\t816\thttps://v12-2.orthodb.org/?query=10362at6029\tSIN3\n10362at6029\tDuplicated\tCFRKOI010000019.1\t"
    )

    with pytest.raises(ValueError, match="line 2"):
        parse_busco_tsv(path, example_contig_dict)


def test_missing_contig(tmp_path, example_contig_dict):
    """Test if TSV file with an unknown contig is rejected correctly"""

    path = tmp_path / "unknown.tsv"
    path.write_text(
        "10362at6029\tDuplicated\tpotato.1\t731267\t734918\t+\t442.7\t816\thttps://v12-2.orthodb.org/?query=10362at6029\tSIN3\n"
    )

    with pytest.raises(
        ValueError,
        match="This contig potato.1 was not in your fai file, something is wrong...",
    ):
        parse_busco_tsv(path, example_contig_dict)


def test_inference_of_maximum_busco_number():
    """Check if maximum busco number is calculated correctly, and ensure the rest looks okay."""

    example_contig_dict = parse_fai(FIXTURE_DIR / "ilAceEphe1.fai")
    maximum_busco_number, _ = parse_busco_tsv(
        FIXTURE_DIR / "ilAceEphe1.tsv", example_contig_dict
    )

    assert maximum_busco_number == 493
    contig = example_contig_dict["CFRKOI010000001.1"]
    assert contig.name == "CFRKOI010000001.1"
    assert contig.length == 987113
    assert len(contig.busco_list) == 55
    assert "6718at6029" in contig.busco_list


def test_busco_midpoint_inference():
    """check that a busco midpoint dict is returned correctly"""

    example_contig_dict = parse_fai(FIXTURE_DIR / "ilAceEphe1.fai")
    _, busco_midpoints = parse_busco_tsv(
        FIXTURE_DIR / "ilAceEphe1.tsv", example_contig_dict
    )

    assert isinstance(busco_midpoints, dict)
    assert len(busco_midpoints["1795at6029"]) == 4
    assert isinstance(busco_midpoints["1795at6029"][0][0], str)
    assert busco_midpoints["1795at6029"][0][0] == "CFRKOI010000015.1"
    assert busco_midpoints["1795at6029"][0][1] == pytest.approx(129413.0)
    assert isinstance(busco_midpoints["1795at6029"][0][1], float)


def test_file_not_found(tmp_path, example_contig_dict):
    """Check if missing file is handled correctly."""
    file = tmp_path / "missing.tsv"

    with pytest.raises(FileNotFoundError):
        parse_busco_tsv(file, example_contig_dict)


def test_path_is_directory(tmp_path, example_contig_dict):
    """Check if path not leading to a file is handled correctly."""
    with pytest.raises(ValueError):
        parse_busco_tsv(tmp_path, example_contig_dict)


def test_permission_error(tmp_path, example_contig_dict):
    """Test whether lack of file permissions is handled correctly."""
    file = tmp_path / "data.tsv"
    file.write_text("1,2", encoding="utf-8")

    with (
        patch("builtins.open", side_effect=PermissionError),
        pytest.raises(PermissionError),
    ):
        parse_busco_tsv(file, example_contig_dict)


def test_invalid_utf8(tmp_path, example_contig_dict):
    """Test whether invalid utf encoding is handled correctly."""
    file = tmp_path / "invalid.tsv"
    file.write_bytes(b"\xff\xfe\xfa")

    with pytest.raises(ValueError, match="valid UTF-8"):
        parse_busco_tsv(file, example_contig_dict)
