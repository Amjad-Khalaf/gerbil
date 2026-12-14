import pytest

from gerbil.contig import Contig
from gerbil.validate import remove_buscoless_contigs, sort_contigs


@pytest.fixture
def example_contig_list():

    return [
        Contig("contig1", 200, ["busco1", "busco2", "busco3"]),
        Contig("contig2", 600, ["busco1", "busco2", "busco3"]),
        Contig("contig3", 50, []),
        Contig("contig4", 1000, ["busco1", "busco2", "busco3", "busco4"]),
    ]


@pytest.fixture
def filtered_example_contig_list():

    return [
        Contig("contig1", 200, ["busco1", "busco2", "busco3"]),
        Contig("contig2", 600, ["busco1", "busco2", "busco3"]),
        Contig("contig4", 1000, ["busco1", "busco2", "busco3", "busco4"]),
    ]


@pytest.fixture
def sorted_example_contig_list():

    return [
        Contig("contig4", 1000, ["busco1", "busco2", "busco3", "busco4"]),
        Contig("contig2", 600, ["busco1", "busco2", "busco3"]),
        Contig("contig1", 200, ["busco1", "busco2", "busco3"]),
    ]


def test_filtering(example_contig_list, filtered_example_contig_list):
    """Test if buscoless contigs are removed correctly"""

    assert remove_buscoless_contigs(example_contig_list) == filtered_example_contig_list


def test_sorting(filtered_example_contig_list, sorted_example_contig_list):
    """Test if sorting occurs correctly"""

    assert sort_contigs(filtered_example_contig_list) == sorted_example_contig_list


def test_all_buscoless_contigs():
    """Test a list of only buscoless contigs is rejected correctly"""

    contigs = [
        Contig("contig4", 1000, []),
        Contig("contig2", 600, []),
        Contig("contig1", 200, []),
    ]

    with pytest.raises(ValueError, match="None of your contigs have buscos?"):
        remove_buscoless_contigs(contigs)
