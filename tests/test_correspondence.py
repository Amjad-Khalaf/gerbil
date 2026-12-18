import pytest

from gerbil.binning import bin_greedily
from gerbil.contig import Contig
from gerbil.correspondence import generate_busco_correspondence


@pytest.fixture
def sorted_contig_list():
    """returns perfect tetraploid with 2 chromosomes"""
    return [
        Contig("chr1A", 2000, ["b1", "b1", "b2", "b3", "b4"]),
        Contig("chr1B", 1800, ["b1", "b2", "b3", "b4"]),
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2A", 1300, ["b5", "b6", "b7", "b8"]),
        Contig("chr2B", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]


@pytest.fixture
def example_pseudohaplotypes(sorted_contig_list):
    pseudohaplotypes, _ = bin_greedily(
        contig_list=sorted_contig_list,
        ploidy=4,
        duplication_threshold=0.1,
        theoretical_busco_maximum=8,
    )
    return pseudohaplotypes


@pytest.fixture
def example_busco_midpoints():
    return {
        "b1": [
            ("chr1A", 100),
            ("chr1A", 150),
            ("chr1B", 100),
            ("chr1C", 100),
            ("chr1D", 100),
        ],
        "b2": [("chr1A", 200), ("chr1B", 200), ("chr1C", 200), ("chr1D", 200)],
        "b3": [("chr1A", 300), ("chr1B", 300), ("chr1C", 300), ("chr1D", 300)],
        "b4": [("chr1A", 400), ("chr1B", 400), ("chr1C", 400), ("chr1D", 400)],
        "b5": [("chr2A", 500), ("chr2B", 500), ("chr2C", 500), ("chr2D", 500)],
        "b6": [("chr2A", 600), ("chr2B", 600), ("chr2C", 600), ("chr2D", 600)],
        "b7": [("chr2A", 700), ("chr2B", 700), ("chr2C", 700), ("chr2D", 700)],
        "b8": [("chr2A", 800), ("chr2B", 800), ("chr2C", 800), ("chr2D", 800)],
        "b9": [("chr2B", 1000), ("chr2C", 1000), ("chr2D", 1000)],
    }


@pytest.fixture
def expected_correspondence():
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
def filtered_expected_correspondence():
    return {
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


def test_correspondence_function(
    example_pseudohaplotypes, example_busco_midpoints, expected_correspondence
):
    """Check if the expected correspondence dict is generated correctly"""
    busco_correspondence, _ = generate_busco_correspondence(
        example_pseudohaplotypes, example_busco_midpoints
    )
    assert busco_correspondence == expected_correspondence


def test_filtering_correspondence_function(
    example_pseudohaplotypes, example_busco_midpoints, filtered_expected_correspondence
):
    """Check if the both multi-copy hap_1 buscos are filtered out, and whether hap_1 absentees are retained correctly"""

    _, filtered_busco_correspondence = generate_busco_correspondence(
        example_pseudohaplotypes, example_busco_midpoints
    )
    assert filtered_busco_correspondence == filtered_expected_correspondence
