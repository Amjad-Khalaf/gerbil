import pytest

from gerbil.contig import Contig
from gerbil.pseudohaplotype import Pseudohaplotype


@pytest.fixture
def example_contig_list():
    contigs = [
        Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"]),
        Contig("contig2", 800, ["b6", "b7", "b8", "b9", "b5"]),
        Contig("contig3", 750, ["b10", "b11", "b12", "b13", "b5"]),
        Contig("contig4", 500, ["b14", "b15", "b9", "b5"]),
    ]
    return contigs


@pytest.fixture
def theoretical_busco_maximum():
    return 15


def test_correct_pseudohaplotype_generation(
    example_contig_list, theoretical_busco_maximum
):
    """Test if under suitable input, contig list and busco list are populated correctly"""

    pseudohaplotype = Pseudohaplotype(
        contig_list=example_contig_list,
        busco_list=[],
        theoretical_busco_maximum=theoretical_busco_maximum,
    )

    example_busco_list = []
    for contig in example_contig_list:
        example_busco_list = example_busco_list + list(set(contig.busco_list))

    assert pseudohaplotype.contig_list == example_contig_list

    pseudohaplotype.populate_busco_list()
    assert sorted(pseudohaplotype.busco_list) == sorted(example_busco_list)


def test_score_simulation():
    """test if scores are correctly estimated for an already populated pseudohaplotype"""

    pseudohaplotype = Pseudohaplotype(
        contig_list=[Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"])],
        busco_list=[],
        theoretical_busco_maximum=10,
    )
    pseudohaplotype.populate_busco_list()

    new_contig = Contig("contig2", 800, ["b6", "b7", "b8", "b9", "b5"])
    expected_single_copy_score = 0.8
    expected_multi_copy_score = 0.1

    single_copy_score, multi_copy_score = pseudohaplotype.simulate_scores(new_contig)

    assert expected_single_copy_score == single_copy_score
    assert expected_multi_copy_score == multi_copy_score


def test_first_score_simulation():
    """test if scores are correctly estimated for an empty pseudohaplotype / first assignment"""

    pseudohaplotype = Pseudohaplotype(
        contig_list=[], busco_list=[], theoretical_busco_maximum=10
    )

    new_contig = Contig("contig2", 800, ["b6", "b7", "b8", "b9", "b5", "b5"])
    expected_single_copy_score = 0.5
    expected_multi_copy_score = 0.0

    single_copy_score, multi_copy_score = pseudohaplotype.simulate_scores(new_contig)

    assert expected_single_copy_score == single_copy_score
    assert expected_multi_copy_score == multi_copy_score


def test_updating_scores():
    """Ensure that scores can be updated correctly"""
    pseudohaplotype = Pseudohaplotype(
        contig_list=[Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"])],
        busco_list=[],
        theoretical_busco_maximum=10,
    )
    pseudohaplotype.populate_busco_list()

    pseudohaplotype.single_copy_score = 0.8
    pseudohaplotype.multi_copy_score = 0.2

    assert pseudohaplotype.single_copy_score == pytest.approx(0.8)
    assert pseudohaplotype.multi_copy_score == pytest.approx(0.2)


def test_updating_contig_list_and_busco_list():
    """Ensure contig list and busco list can be updated"""

    pseudohaplotype = Pseudohaplotype(
        contig_list=[Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"])],
        busco_list=[],
        theoretical_busco_maximum=10,
    )

    pseudohaplotype.contig_list.append(Contig("contigx", 200, ["b90"]))
    assert pseudohaplotype.contig_list == [
        Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"]),
        Contig("contigx", 200, ["b90"]),
    ]

    pseudohaplotype.populate_busco_list()
    assert sorted(pseudohaplotype.busco_list) == sorted(
        ["b1", "b2", "b3", "b4", "b5", "b90"]
    )


@pytest.mark.parametrize("number", [0, -1, -100])
def test_invalid_busco_maximum(number):
    """Test if invalid theoretical busco maximum is appropriately rejected"""
    with pytest.raises(
        ValueError, match="Theoretical maximum busco number cannot be negative or 0."
    ):
        Pseudohaplotype(
            contig_list=[Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"])],
            busco_list=[],
            theoretical_busco_maximum=number,
        )


@pytest.mark.parametrize("number", ["hello", 5.6])
def test_invalid_busco_maximum_2(number):
    """Test if invalid theoretical busco maximum is appropriately rejected"""
    with pytest.raises(
        TypeError, match="Theoretical maximum busco number must be an integer."
    ):
        Pseudohaplotype(
            contig_list=[Contig("contig1", 1000, ["b1", "b2", "b3", "b4", "b5"])],
            busco_list=[],
            theoretical_busco_maximum=number,
        )
