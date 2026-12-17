from pathlib import Path
import numpy as np

from gerbil.parsers.fai import parse_fai
from gerbil.parsers.busco_tsv import parse_busco_tsv
from gerbil.validate import convert_dict_to_list, remove_buscoless_contigs, sort_contigs
from gerbil.binning import bin_greedily
from gerbil.output import write_summary_file, write_sharing_table

from gerbil.correspondence import generate_busco_correspondence
from gerbil.plotting.allsorts import plot_allsorts
from gerbil.plotting.sharing import plot_sharing
from gerbil.plotting.hungry import plot_hungry

FIXTURE_DIR = Path(__file__).parent / "tests" /"fixtures"

def test_workflow():
    contig_dict = parse_fai(FIXTURE_DIR / "ilAceEphe1.fai")
    maximum_number_of_buscos, busco_midpoints = parse_busco_tsv(FIXTURE_DIR / "ilAceEphe1.tsv", contig_dict)

    contig_list = convert_dict_to_list(contig_dict)
    sorted_contig_list = sort_contigs(remove_buscoless_contigs(contig_list))


    pseudohaplotypes, unassigned_contigs = bin_greedily(contig_list = sorted_contig_list, ploidy = 4, duplication_threshold = 0.2, theoretical_busco_maximum = maximum_number_of_buscos)

    for i, haplotype in enumerate(pseudohaplotypes):
        print(f"haplotype {i+1}")
        print(f"Number of contigs: {len(haplotype.contig_list)}")
        print(f"single copy score: {haplotype.single_copy_score}")
        print(f"multi copy score: {haplotype.multi_copy_score}")

    print(len(unassigned_contigs))

    write_summary_file(pseudohaplotypes, 0.2, "/Users/amjad/Desktop/gerbil.summary.txt")

    busco_correspondence, filtered_busco_correspondence = generate_busco_correspondence(pseudohaplotypes, busco_midpoints)
    write_sharing_table(busco_correspondence, "/Users/amjad/Desktop/gerbil.sharing.txt")

    plot_allsorts(pseudohaplotypes, filtered_busco_correspondence, "/Users/amjad/Desktop/allsorts.png", colour_list=None)
    plot_sharing(pseudohaplotypes, busco_correspondence, maximum_number_of_buscos, "/Users/amjad/Desktop/sharing.png", colour_list=None)

    # test hungry
    results_dict = {}
    for i in np.arange(0.1, 1.1, 0.1):
        pseudohaplotypes, unassigned_contigs = bin_greedily(contig_list = sorted_contig_list, ploidy = 4, duplication_threshold = i, theoretical_busco_maximum = maximum_number_of_buscos)
        results_dict[i] = pseudohaplotypes

    plot_hungry(results_dict, "/Users/amjad/Desktop/hungry.png")

def main():
    test_workflow()

if __name__ == "__main__":
    main()