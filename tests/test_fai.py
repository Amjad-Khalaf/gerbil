from pathlib import Path
from unittest.mock import patch

import pytest

from gerbil.parsers.fai import parse_fai

FIXTURE_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def example_fai():
    return parse_fai(FIXTURE_DIR / "ilAceEphe1.fai")


def test_correct_fai_parsing(example_fai):
    """Test if parsing is successful under correct/expected input"""

    assert len(example_fai.keys()) == 47

    example_contig = example_fai["CFRKOI010000005.1"]
    assert example_contig.name == "CFRKOI010000005.1"
    assert example_contig.length == 884431
    assert example_contig.busco_list == []


def test_fai_blank_lines(tmp_path):
    """test if blank lines are correctly ignored"""

    path = tmp_path / "blank_lines.fai"
    path.write_text(
        "CFRKOI010000003.1\t947223\t3036042\t80\t81\n\t\t\t\t\nCFRKOI010000004.1\t1452722\t3995228\t80\t81"
    )

    contigs = parse_fai(path)
    assert len(contigs.keys()) == 2

    assert contigs["CFRKOI010000003.1"].name == "CFRKOI010000003.1"
    assert contigs["CFRKOI010000003.1"].length == 947223
    assert contigs["CFRKOI010000003.1"].busco_list == []

    assert contigs["CFRKOI010000004.1"].name == "CFRKOI010000004.1"
    assert contigs["CFRKOI010000004.1"].length == 1452722
    assert contigs["CFRKOI010000004.1"].busco_list == []


def test_fai_empty_file(tmp_path):
    """test if empty files are correctly rejected"""

    path = tmp_path / "missing.fai"
    path.write_text("")

    with pytest.raises(ValueError, match="is blank?"):
        parse_fai(path)


def test_fai_missing_columns(tmp_path):
    """test if files with missing columns are correctly rejected"""

    path = tmp_path / "missing_column.fai"
    path.write_text("CFRKOI010000003.1\t947223\t3036042\t80\t81\nCFRKOI010000004.1")

    with pytest.raises(
        ValueError,
        match="fai must be tab-formatted, and should at least carry two columns. Please chek how your file was generated",
    ):
        parse_fai(path)


def test_fai_invalid_record(tmp_path):
    """test if bad records are correctly reported (and rejected)"""

    path = tmp_path / "blank_lines.fai"
    path.write_text(
        "CFRKOI010000003.1\t947223\t3036042\t80\t81\nCFRKOI010000004.1\t1452722\t3995228\t80\t81\n\t900\n"
    )

    with pytest.raises(ValueError, match="line 3"):
        parse_fai(path)


def test_file_not_found(tmp_path):
    """Check if missing file is handled correctly."""
    file = tmp_path / "missing.tsv"

    with pytest.raises(FileNotFoundError):
        parse_fai(file)


def test_path_is_directory(tmp_path):
    """Check if path not leading to a file is handled correctly."""
    with pytest.raises(ValueError):
        parse_fai(tmp_path)


def test_permission_error(tmp_path):
    """Test whether lack of file permissions is handled correctly."""
    file = tmp_path / "data.tsv"
    file.write_text("1,2", encoding="utf-8")

    with (
        patch("builtins.open", side_effect=PermissionError),
        pytest.raises(PermissionError),
    ):
        parse_fai(file)


def test_invalid_utf8(tmp_path):
    """Test whether invalid utf encoding is handled correctly."""
    file = tmp_path / "invalid.tsv"
    file.write_bytes(b"\xff\xfe\xfa")

    with pytest.raises(ValueError, match="valid UTF-8"):
        parse_fai(file)
