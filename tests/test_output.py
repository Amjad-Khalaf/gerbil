from unittest.mock import patch

import pytest

from gerbil.binning import bin_greedily
from gerbil.contig import Contig
from gerbil.output import (
    _compute_busco_sharing,
    write_sharing_table,
    write_summary_file,
)


@pytest.fixture
def example_correspondence():
    return {
        "b1": {
            "hap_1": [("chr1A", 100), ("chr1A", 150)],
            "hap_2": [("chr1B", 100)],
            "hap_3": [("chr1C", 100)],
            "hap_4": [("chr1D", 100)],
        },
        "b2": {
            "hap_1": [("chr1A", 200)],
            "hap_2": [("chr1B", 200)],
            "hap_3": [("chr1C", 200)],
            "hap_4": [("chr1D", 200)],
        },
        "b3": {
            "hap_1": [("chr1A", 300)],
            "hap_2": [("chr1B", 300)],
            "hap_3": [("chr1C", 300)],
            "hap_4": [("chr1D", 300)],
        },
        "b4": {
            "hap_1": [("chr1A", 400)],
            "hap_2": [("chr1B", 400)],
            "hap_3": [("chr1C", 400)],
            "hap_4": [("chr1D", 400)],
        },
        "b5": {
            "hap_1": [("chr2A", 500)],
            "hap_2": [("chr2B", 500)],
            "hap_3": [("chr2C", 500)],
            "hap_4": [("chr2D", 500)],
        },
        "b6": {
            "hap_1": [("chr2A", 600)],
            "hap_2": [("chr2B", 600)],
            "hap_3": [("chr2C", 600)],
            "hap_4": [("chr2D", 600)],
        },
        "b7": {
            "hap_1": [("chr2A", 700)],
            "hap_2": [("chr2B", 700)],
            "hap_3": [("chr2C", 700)],
            "hap_4": [("chr2D", 700)],
        },
        "b8": {
            "hap_1": [("chr2A", 800)],
            "hap_2": [("chr2B", 800)],
            "hap_3": [("chr2C", 800)],
            "hap_4": [("chr2D", 800)],
        },
        "b9": {
            "hap_1": [],
            "hap_2": [("chr2B", 1000)],
            "hap_3": [("chr2C", 1000)],
            "hap_4": [("chr2D", 1000)],
        },
    }


@pytest.fixture
def expected_sharing_counts():
    return {
        ("hap_1", "hap_2", "hap_3", "hap_4"): 8,
        ("hap_2", "hap_3", "hap_4"): 1,
    }


@pytest.fixture
def sorted_contig_list():
    """returns perfect tetraploid with 2 chromosomes"""
    return [
        Contig("chr1A", 2000, ["b1", "b2", "b3", "b4"]),
        Contig("chr1B", 1800, ["b1", "b2", "b3", "b4"]),
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2A", 1300, ["b5", "b6", "b7", "b8"]),
        Contig("chr2B", 1250, ["b5", "b6", "b7", "b8", "b9"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8", "b9"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8", "b9"]),
    ]


@pytest.fixture
def example_pseudohaplotypes(sorted_contig_list):
    pseudohaplotypes, _ = bin_greedily(sorted_contig_list, 4, 0.2, 9)
    return pseudohaplotypes


@pytest.fixture
def example_unassigned_contigs():
    return [Contig("potato", 76, []), Contig("cucumber", 36, [])]


def test_getting_sharing_counts(example_correspondence, expected_sharing_counts):
    """Check if the sharing table is generated correctly"""

    example_sharing_counts = _compute_busco_sharing(example_correspondence)
    assert example_sharing_counts == expected_sharing_counts


def test_successful_summary_writing(
    tmp_path, example_pseudohaplotypes, example_unassigned_contigs
):
    """Test if the summary file is written successfully"""

    output_file = tmp_path / "output.txt"
    write_summary_file(
        example_pseudohaplotypes, 0.2, output_file, example_unassigned_contigs
    )
    assert output_file.is_file()


def test_successful_sharing_table_writing(tmp_path, example_correspondence):
    """Test if the sharing table is written successfully"""

    output_file = tmp_path / "output.txt"
    write_sharing_table(example_correspondence, output_file)
    assert output_file.is_file()


def test_permission_denied(
    tmp_path,
    example_pseudohaplotypes,
    example_correspondence,
    example_unassigned_contigs,
):
    """Check if permission denied is rejected correctly."""

    output_file = tmp_path / "output.txt"
    write_summary_file(
        example_pseudohaplotypes, 0.2, output_file, example_unassigned_contigs
    )

    with (
        patch("builtins.open", side_effect=PermissionError),
        pytest.raises(PermissionError, match="Permission denied"),
    ):
        write_summary_file(
            example_pseudohaplotypes, 0.2, output_file, example_unassigned_contigs
        )

    with (
        patch("builtins.open", side_effect=PermissionError),
        pytest.raises(PermissionError, match="Permission denied"),
    ):
        write_sharing_table(example_correspondence, output_file)
