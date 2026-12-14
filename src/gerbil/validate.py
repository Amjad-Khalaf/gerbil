from gerbil.contig import Contig


def remove_buscoless_contigs(contigs: list[Contig]) -> list[Contig]:
    """Get rid of contigs with no BUSCOs, those cannot be assigned to a haplotype by this software"""

    filtered = [contig for contig in contigs if len(contig.busco_list) > 0]
    if len(filtered) == 0:
        raise ValueError("None of your contigs have buscos?")

    return filtered


def sort_contigs(contigs: list[Contig]) -> list[Contig]:
    """Sort list of contig objects from largets to smallest"""

    return sorted(contigs, key=lambda contig: contig.length, reverse=True)
