from gerbil.pseudohaplotype import Pseudohaplotype


def generate_busco_correspondence(
    pseudohaplotypes: list[Pseudohaplotype],
    busco_midpoints: dict[str, list[(str, int)]],
) -> tuple[dict[str, dict[str, list[tuple]]], dict[str, dict[str, list[tuple]]]]:
    """
    Generate BUSCO correspondence dictionary accounting for duplicate BUSCOs across haplotypes.
    Structure: {busco_id: {haplotype: [(contig, midpoint), ...], ...}}

    It also returns a filtered dictionary where only single-copy BUSCOs in pseudohaplotype 1 are retained.
    """

    busco_correspondence = {}

    haplotype_midpoints = []
    for haplotype in pseudohaplotypes:
        haplotype_contigs = [
            contig.name for contig in haplotype.contig_list
        ]  # get contig names
        haplotype_midpoint_dict = {}
        for busco, midpoint_tuple in busco_midpoints.items():
            value = [
                (contig, midpoint)
                for (contig, midpoint) in midpoint_tuple
                if contig in haplotype_contigs
            ]
            if value:
                haplotype_midpoint_dict[busco] = value
        haplotype_midpoints.append(haplotype_midpoint_dict)

    # Collect all BUSCOs across all haplotypes
    all_buscos = set()
    for haplotype_midpoint_dict in haplotype_midpoints:
        all_buscos.update(haplotype_midpoint_dict.keys())

    # Populate correspondence dictionary for all BUSCOs
    for busco in all_buscos:
        entry = {}

        # Add entries for all haplotypes
        for hap_num in range(len(pseudohaplotypes)):
            hap_key = f"hap_{hap_num + 1}"
            entry[hap_key] = haplotype_midpoints[hap_num].get(busco, [])
        busco_correspondence[busco] = entry

    filtered_busco_dict = {
        busco: data
        for busco, data in busco_correspondence.items()
        if len(data["hap_1"]) <= 1
    }

    return busco_correspondence, filtered_busco_dict
