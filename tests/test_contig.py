import pytest

from gerbil.contig import Contig


def test_contig_creation():
    """Test if creation is successful under correct/expected input"""
    contig = Contig("contig_1", 200, ["busco1", "busco2", "busco3"])

    assert contig.name == "contig_1"
    assert contig.length == 200
    assert contig.busco_list == ["busco1", "busco2", "busco3"]


def test_no_name_contig():
    """Test if no name contigs are correctly rejected"""

    with pytest.raises(ValueError, match="Contig name cannot be blank"):
        Contig("", 200, ["busco1", "busco2", "busco3"])


@pytest.mark.parametrize("length", [0, -1])
def test_invalid_contig_length_values(length):
    """Test if invalid contig length values are correctly rejected"""

    with pytest.raises(
        ValueError, match="Contig length cannot be 0 or a negative value"
    ):
        Contig("contig_1", length, ["busco1", "busco2", "busco3"])


@pytest.mark.parametrize("length", ["potato", 5.5])
def test_invalid_contig_length_types(length):
    """Test if invalid contig length datatypes are correctly rejected"""

    with pytest.raises(TypeError, match="Contig length must be an int"):
        Contig("contig_1", length, ["busco1", "busco2", "busco3"])


def test_invalid_busco_list():
    """Test if invalid busco lists are correctly rejected"""

    with pytest.raises(TypeError, match="BUSCO list needs to be a list of strings"):
        Contig("contig_1", 200, "busco1")


def test_empty_busco_list():
    """Test that empty busco lists are accepted, this will allow parsing fai file before tsv"""

    contig = Contig("contig_1", 200, [])
    assert contig.busco_list == []


def test_appending_buscos_to_contig():
    """Test if busco lists can be grown after creation"""

    contig = Contig("contig_1", 200, ["busco1"])
    contig.busco_list.append("busco2")
    assert contig.busco_list == ["busco1", "busco2"]
