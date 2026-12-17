import argparse

import numpy as np

from gerbil.binning import bin_greedily
from gerbil.correspondence import generate_busco_correspondence
from gerbil.output import write_sharing_table, write_summary_file
from gerbil.parsers.busco_tsv import parse_busco_tsv
from gerbil.parsers.fai import parse_fai
from gerbil.plotting.allsorts import plot_allsorts
from gerbil.plotting.hungry import plot_hungry
from gerbil.plotting.sharing import plot_sharing
from gerbil.validate import convert_dict_to_list, remove_buscoless_contigs, sort_contigs


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "Greedily bin a genome assembly into pseudhohaplotypes using BUSCO genes."
        )
    )

    parser.add_argument(
        "--index_file", required=True, help="samtools .fai file of your fasta"
    )
    parser.add_argument(
        "--busco_tsv", required=True, help="BUSCO full table tsv file for your fasta"
    )
    parser.add_argument(
        "--haplotype_number",
        type=int,
        required=True,
        help="Number of haplotype bins to generate (i.e. ploidy)",
    )
    parser.add_argument(
        "--duplication_threshold",
        type=float,
        help="Duplication threshold (0-1) for binning",
    )
    parser.add_argument(
        "--hungry",
        action="store_true",
        help="Automatically test multiple duplication thresholds (0.1 to 1.0)",
    )
    parser.add_argument(
        "--output_file_prefix",
        default="gerbil",
        help="(optional) Output file prefix (default: gerbil)",
    )
    parser.add_argument(
        "--allsorts_plot_colours",
        default=None,
        help="(optional) comma separated list of # colours to use in the allsorts plot; only a maximum of 10 contigs from pseudohaplotype 1 can be plotted",
    )
    parser.add_argument(
        "--busco_sharing_plot_colours",
        default=None,
        help="(optional) comma separated list of # colours to use in copy number histogram; if you're working with more than 4 haplotypes, please provide your own list of the correct length",
    )
    parser.add_argument(
        "--hungry_plot_colours",
        default=None,
        help="(optional) comma separated list of # colours to use in the plot that compares duplication thresholds (generated only when --hungry is enabled); if you're working with more than 4 haplotypes, please provide your own list of the correct length",
    )

    return parser.parse_args()


def main():
    args = parse_arguments()

    if not args.duplication_threshold and not args.hungry:
        raise ValueError("You must provide either --duplication-threshold or --hungry.")

    contig_dict = parse_fai(args.index_file)
    maximum_number_of_buscos, busco_midpoints = parse_busco_tsv(
        args.busco_tsv, contig_dict
    )

    contig_list = convert_dict_to_list(contig_dict)
    sorted_contig_list = sort_contigs(remove_buscoless_contigs(contig_list))

    if args.duplication_threshold is not None:
        pseudohaplotypes, unassigned_contigs = bin_greedily(
            contig_list=sorted_contig_list,
            ploidy=args.haplotype_number,
            duplication_threshold=args.duplication_threshold,
            theoretical_busco_maximum=maximum_number_of_buscos,
        )

        busco_correspondence, filtered_busco_correspondence = (
            generate_busco_correspondence(pseudohaplotypes, busco_midpoints)
        )
        write_summary_file(
            pseudohaplotypes,
            args.duplication_threshold,
            f"{args.output_file_prefix}_summary.txt",
            unassigned_contigs,
        )
        write_sharing_table(
            busco_correspondence, f"{args.output_file_prefix}_busco_sharing.txt"
        )

        if args.allsorts_plot_colours:
            allsorts_plot_colours = []
            for colour in args.allsorts_plot_colours.split(","):
                colour = colour.strip()
                allsorts_plot_colours.append(colour)
            plot_allsorts(
                pseudohaplotypes,
                filtered_busco_correspondence,
                f"{args.output_file_prefix}_allsorts",
                colour_list=allsorts_plot_colours,
            )
        else:
            plot_allsorts(
                pseudohaplotypes,
                filtered_busco_correspondence,
                f"{args.output_file_prefix}_allsorts",
                colour_list=None,
            )

        if args.busco_sharing_plot_colours:
            busco_sharing_plot_colours = []
            for colour in args.busco_sharing_plot_colours.split(","):
                colour = colour.strip()
                busco_sharing_plot_colours.append(colour)
            plot_sharing(
                pseudohaplotypes,
                busco_correspondence,
                maximum_number_of_buscos,
                f"{args.output_file_prefix}_busco_sharing",
                colour_list=busco_sharing_plot_colours,
            )
        else:
            plot_sharing(
                pseudohaplotypes,
                busco_correspondence,
                maximum_number_of_buscos,
                f"{args.output_file_prefix}_busco_sharing",
                colour_list=None,
            )

    if args.hungry:
        results_dict = {}
        for i in np.arange(0.1, 1.1, 0.1):
            pseudohaplotypes, unassigned_contigs = bin_greedily(
                contig_list=sorted_contig_list,
                ploidy=args.haplotype_number,
                duplication_threshold=i,
                theoretical_busco_maximum=maximum_number_of_buscos,
            )

            busco_correspondence, filtered_busco_correspondence = (
                generate_busco_correspondence(pseudohaplotypes, busco_midpoints)
            )
            write_summary_file(
                pseudohaplotypes,
                i,
                f"{args.output_file_prefix}_summary.txt",
                unassigned_contigs,
            )

            results_dict[i] = pseudohaplotypes

        if args.hungry_plot_colours:
            hungry_plot_colours = []
            for colour in args.hungry_plot_colours.split(","):
                colour = colour.strip()
                hungry_plot_colours.append(colour)
            plot_hungry(
                results_dict,
                f"{args.output_file_prefix}_hungry.png",
                colour_list=hungry_plot_colours,
            )
        else:
            plot_hungry(
                results_dict, f"{args.output_file_prefix}_hungry.png", colour_list=None
            )

    print("Run was successful! Happy ploidy!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
