import pytest

from gerbil.binning import bin_greedily
from gerbil.contig import Contig


@pytest.fixture
def sorted_contig_list():
    """returns perfect tetraploid with 2 chromosomes"""
    return [
        Contig("chr1A", 2000, ["b1", "b2", "b3", "b4"]),
        Contig("chr1B", 1800, ["b1", "b2", "b3", "b4"]),
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2A", 1300, ["b5", "b6", "b7", "b8"]),
        Contig("chr2B", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]


@pytest.mark.parametrize("dup_threshold", [0.0, 0.1, 0.2, 0.3, 0.4])
def test_perfect_binning(sorted_contig_list, dup_threshold):
    """Test if a perfect tetraploid is binned as expected"""
    pseudohaplotypes, unassigned = bin_greedily(
        contig_list=sorted_contig_list,
        ploidy=4,
        duplication_threshold=dup_threshold,
        theoretical_busco_maximum=8,
    )
    assert len(pseudohaplotypes) == 4
    for pseudohaplotype in pseudohaplotypes:
        assert len(pseudohaplotype.contig_list) == 2
        assert pseudohaplotype.single_copy_score == pytest.approx(1.0)
        assert pseudohaplotype.multi_copy_score == pytest.approx(0.0)
        assert sorted(pseudohaplotype.busco_list) == [
            "b1",
            "b2",
            "b3",
            "b4",
            "b5",
            "b6",
            "b7",
            "b8",
        ]
    assert len(unassigned) == 0


@pytest.mark.parametrize("dup_threshold", [0.5, 0.6, 0.7, 0.8, 0.9])
def test_failing_binning(sorted_contig_list, dup_threshold):
    """Test if a perfect tetraploid is binned as expected when duplication threshold is too high"""
    pseudohaplotypes, unassigned = bin_greedily(
        contig_list=sorted_contig_list,
        ploidy=4,
        duplication_threshold=dup_threshold,
        theoretical_busco_maximum=8,
    )
    assert len(pseudohaplotypes) == 2
    assert len(pseudohaplotypes[0].contig_list) == 5
    assert pseudohaplotypes[0].single_copy_score == pytest.approx(0.5)
    assert pseudohaplotypes[0].multi_copy_score == pytest.approx(0.5)
    assert sorted(set(pseudohaplotypes[0].busco_list)) == [
        "b1",
        "b2",
        "b3",
        "b4",
        "b5",
        "b6",
        "b7",
        "b8",
    ]
    assert len(pseudohaplotypes[1].contig_list) == 3
    assert pseudohaplotypes[1].single_copy_score == pytest.approx(0.0)
    assert pseudohaplotypes[1].multi_copy_score == pytest.approx(0.5)
    assert sorted(set(pseudohaplotypes[1].busco_list)) == ["b5", "b6", "b7", "b8"]
    assert len(unassigned) == 0


def test_left_over_contigs():
    """Check if the unassigned contigs are returned as expected"""

    contig_list = [
        Contig("chr1A", 2000, ["b1", "b2", "b3", "b4"]),
        Contig("chr1B", 1800, ["b1", "b2", "b3", "b4"]),
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2A", 1300, ["b5", "b6", "b7", "b8"]),
        Contig("chr2B", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]
    pseudohaplotypes, unassigned = bin_greedily(
        contig_list=contig_list,
        ploidy=2,
        duplication_threshold=0.4,
        theoretical_busco_maximum=8,
    )
    assert len(pseudohaplotypes) == 2
    assert len(unassigned) == 4
    assert unassigned == [
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]


def test_intraduplication_is_ignored():
    """Make sure that intraduplication is appropriately ignored during binning"""
    contig_list = [
        Contig("chr1A", 2000, ["b1", "b2", "b3", "b4", "b4", "b4"]),
        Contig("chr1B", 1800, ["b1", "b2", "b3", "b3", "b3", "b4"]),
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2A", 1300, ["b5", "b6", "b7", "b8"]),
        Contig("chr2B", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]
    pseudohaplotypes, unassigned = bin_greedily(
        contig_list=contig_list,
        ploidy=2,
        duplication_threshold=0.4,
        theoretical_busco_maximum=8,
    )
    assert len(pseudohaplotypes) == 2
    assert len(unassigned) == 4
    assert unassigned == [
        Contig("chr1C", 1500, ["b1", "b2", "b3", "b4"]),
        Contig("chr1D", 1450, ["b1", "b2", "b3", "b4"]),
        Contig("chr2C", 1250, ["b5", "b6", "b7", "b8"]),
        Contig("chr2D", 1250, ["b5", "b6", "b7", "b8"]),
    ]
