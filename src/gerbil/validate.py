from gerbil.contig import Contig


def convert_dict_to_list(contigs: dict[str, Contig]) -> list[Contig]:
    """Convert contig dict (from parsing functions to list)"""

    return [contig for contig in contigs.values()]


## I could merge the conversion and removing buscoless function, but will keep them separate for now.
## iterating twice over such a list hopefully won't be an issue


def remove_buscoless_contigs(contigs: list[Contig]) -> list[Contig]:
    """Get rid of contigs with no BUSCOs, those cannot be assigned to a haplotype by this software"""

    filtered = [contig for contig in contigs if len(contig.busco_list) > 0]
    if len(filtered) == 0:
        raise ValueError("None of your contigs have buscos?")

    return filtered


def sort_contigs(contigs: list[Contig]) -> list[Contig]:
    """Sort list of contig objects from largets to smallest"""

    return sorted(contigs, key=lambda contig: contig.length, reverse=True)
