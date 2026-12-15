from gerbil.contig import Contig
from gerbil.pseudohaplotype import Pseudohaplotype


def bin_greedily(
    contig_list: list[Contig],
    ploidy: int,
    duplication_threshold: float,
    theoretical_busco_maximum: int,
) -> tuple[list[Pseudohaplotype], list[Contig]]:
    """
    Greedy algorithm to bin contigs into pseudohaplotypes while ensuring duplication thresholds aren't exceeded.
    Supplied contig list will be pre-sorted (through validate.py)
    """

    pseudohaplotype_list: list[Pseudohaplotype] = []
    unassigned_contigs = contig_list.copy()

    for i in range(ploidy):
        if not unassigned_contigs:
            break

        # create pseudohaplotype with first (largest) contig in unassigned as member
        pseudohaplotype = Pseudohaplotype(
            contig_list=[unassigned_contigs[0]],
            busco_list=[],
            theoretical_busco_maximum=theoretical_busco_maximum,
        )
        pseudohaplotype.populate_busco_list()
        pseudohaplotype.single_copy_score = (
            len(pseudohaplotype.busco_list) / theoretical_busco_maximum
        )

        # remove the first contig from the "unassigned" list
        unassigned_contigs.remove(unassigned_contigs[0])

        # iterate through remaining contigs
        for contig in unassigned_contigs.copy():
            single_copy_score, multi_copy_score = pseudohaplotype.simulate_scores(
                contig
            )

            # append if adding contig does not exceed mandated duplication threshold
            if multi_copy_score <= duplication_threshold:
                pseudohaplotype.contig_list.append(contig)
                pseudohaplotype.populate_busco_list()
                pseudohaplotype.single_copy_score = single_copy_score
                pseudohaplotype.multi_copy_score = multi_copy_score
                unassigned_contigs.remove(contig)

        pseudohaplotype_list.append(pseudohaplotype)

    return pseudohaplotype_list, unassigned_contigs
