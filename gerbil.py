import argparse
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.ticker import ScalarFormatter
from collections import defaultdict, Counter

def index_assembly(index_file):
    """Use samtools fai file to generate index dictionary {contig_name: contig_length}"""
    contig_dict = {}
    with open(index_file, 'r') as index:
        for line in index:
            row = line.rstrip("\n").split("\t")
            contig_dict[row[0]] = int(row[1])
    return contig_dict

def retrieve_buscos(busco_file):
    """Extract BUSCO hits from the BUSCO full table file {contig_name: [BUSCOs]}"""
    busco_dict = {}
    with open(busco_file, 'r') as index:
        for line in index:
            row = line.rstrip("\n").split("\t")
            if row[0].startswith("#") or row[1] == "Missing":
                continue
            busco_dict.setdefault(row[2], []).append(row[0])
    return busco_dict

def find_total_number_of_buscos(busco_file):
    """Get the total number of unique BUSCOs in the file"""
    total_busco_list = set()
    with open(busco_file, 'r') as index:
        for line in index:
            row = line.rstrip("\n").split("\t")
            if not row[0].startswith("#"):
                total_busco_list.add(row[0])
    return len(total_busco_list)

def find_pre_binning_completeness(busco_file, total_number_of_buscos):
    """Compute BUSCO completeness before binning"""
    complete_buscos = set()
    with open(busco_file, 'r') as index:
        for line in index:
            row = line.rstrip("\n").split("\t")
            if not row[0].startswith("#") and row[1] != "Missing":
                complete_buscos.add(row[0])
    return (len(complete_buscos) / total_number_of_buscos) * 100

def create_pseudoassemblies_greedily(contig_dict, busco_dict, total_number_of_buscos, haplotype_number, duplication_threshold):
    """
    Greedy algorithm to bin contigs into haplotypes while ensuring duplication thresholds aren't exceeded.
    """
    # Track unassigned contigs
    unassigned_contigs = set(busco_dict.keys())

    # Create pseudoassemblies (N haplotypes)
    pseudoassemblies = []
    
    for hap_num in range(1, haplotype_number + 1):
        pseudo_assembly = []
        pseudo_assembly_contigs = []

        # Sort unassigned contigs by length (largest first)
        sorted_contigs = sorted(unassigned_contigs, key=lambda c: contig_dict[c], reverse=True)

        new_unassigned = set()
        for contig in sorted_contigs:
            new_buscos = list(set(busco_dict[contig]))  # Get unique BUSCOs
            count = sum(1 for item in new_buscos if item in pseudo_assembly)  # Count shared BUSCOs

            if count / len(new_buscos) < duplication_threshold:  # User-defined threshold
                pseudo_assembly.extend(new_buscos)
                pseudo_assembly_contigs.append(contig)
            else:
                new_unassigned.add(contig)  # Keep unassigned for the next round

        # Update unassigned contigs for the next iteration
        unassigned_contigs = new_unassigned

        # Count BUSCO stats
        counts = [pseudo_assembly.count(busco) for busco in pseudo_assembly]
        single_copy_BUSCOs = (counts.count(1) / total_number_of_buscos) * 100 if total_number_of_buscos > 0 else 0
        duplicates = {busco for busco in pseudo_assembly if pseudo_assembly.count(busco) > 1}
        multiple_copy_BUSCOs = (len(duplicates) / total_number_of_buscos) * 100 if total_number_of_buscos > 0 else 0
        
      # Store results
        pseudoassemblies.append({
            "haplotype": hap_num,
            "single_copy_buscos": round(single_copy_BUSCOs, 2),
            "multiple_copy_buscos": round(multiple_copy_BUSCOs, 2),
            "contigs": pseudo_assembly_contigs
        })
        # Stop early if everything is assigned
        if not unassigned_contigs:
            break
    
    return pseudoassemblies

def extract_busco_midpoints(busco_file):
    """Extract BUSCO midpoints from the BUSCO full table file {busco_id: (contig, midpoint)}"""
    busco_midpoints = {}
    with open(busco_file, 'r') as index:
        for line in index:
            row = line.rstrip("\n").split("\t")
            if row[0].startswith("#") or row[1] == "Missing":
                continue
            busco = row[0]
            contig = row[2]
            start = int(row[3])
            end = int(row[4])
            midpoint = (start + end) // 2
            if busco in busco_midpoints.keys():
                busco_midpoints[row[0]].append((contig, midpoint))
            else:
                busco_midpoints[row[0]] = [(contig, midpoint)]
    return busco_midpoints

def get_largest_contigs_haplotype_1(busco_dict, contig_dict, pseudoassemblies, number_of_contigs):
    prebinning_contigs = set(busco_dict.keys())
    sorted_contigs = sorted(prebinning_contigs, key=lambda c: contig_dict[c], reverse=True)
    pseudoassembly_1_largest_contigs = []
    for contig in sorted_contigs: # Iterate through unbinned contigs from largest to smallest
        if contig in pseudoassemblies[0]["contigs"] and len(pseudoassembly_1_largest_contigs) < int(number_of_contigs): # Append contig to list of pseudoasm 1's largest contigs
            pseudoassembly_1_largest_contigs.append(contig)
    return pseudoassembly_1_largest_contigs

def generate_busco_correspondence(pseudoassemblies, busco_midpoints_unbinned, haplotype_number):
    """
    Generate BUSCO correspondence dictionary accounting for duplicate BUSCOs across haplotypes.
    Structure: {busco_id: {haplotype: [(contig, midpoint), ...], ...}}
    """
    busco_correspondence = {}
  
    # Prepare haplotype midpoint dictionaries
    haplotype_midpoints = []
    for hap in pseudoassemblies:
        hap_contigs = hap["contigs"]
        hap_dict = {}
        for busco, entries in busco_midpoints_unbinned.items():
            hap_entries = [(contig, midpoint) for (contig, midpoint) in entries if contig in hap_contigs]
            if hap_entries:
                hap_dict[busco] = hap_entries
        haplotype_midpoints.append(hap_dict)

    # Collect all BUSCOs across all haplotypes
    all_buscos = set()
    for hap_dict in haplotype_midpoints:
        all_buscos.update(hap_dict.keys())

    # Populate correspondence dictionary for all BUSCOs
    for busco in all_buscos:
        entry = {}

        # Add entries for all haplotypes
        for hap_num in range(haplotype_number):
            hap_key = f"hap{hap_num+1}"
            entry[hap_key] = haplotype_midpoints[hap_num].get(busco, [])

        busco_correspondence[busco] = entry

    filtered_busco_dict = {busco: data for busco, data in busco_correspondence.items() if len(data["hap1"]) <= 1}

    return busco_correspondence, filtered_busco_dict # Return unfiltered table for multi copy plotting too

def compute_busco_sharing(busco_correspondence):
    """
    Compute how many BUSCOs are shared across different haplotype combinations.
    """
    sharing_counts = defaultdict(int)

    for busco, haplotype_entries in busco_correspondence.items():
        # Determine which haplotypes contain the BUSCO
        present_in = tuple(sorted(hap for hap in haplotype_entries if haplotype_entries[hap]))
        
        # Count occurrences of each haplotype combination
        sharing_counts[present_in] += 1

    return sharing_counts

def write_busco_sharing_table(sharing_counts, output_file):
    """
    Write a summary table showing how many BUSCOs are shared across haplotypes to a file.
    """
    with open(output_file, "w") as f:
        f.write(f"{'Shared Between Haplotypes':<30} | {'Count':>5}\n")
        f.write("-" * 40 + "\n")

        for sharing_pattern, count in sorted(sharing_counts.items(), key=lambda x: -x[1]):
            # Convert tuple of haplotypes into a readable string
            if sharing_pattern:
                pattern_str = ", ".join(sharing_pattern)
            else:
                pattern_str = "Unique (Not in any haplotype)"
            f.write(f"{pattern_str:<30} | {count:>5}\n")

def plot_pseudoassemblies_side_by_side(contig_dict, busco_correspondence, pseudoassembly_1_largest_contigs, pseudoassemblies, busco_dict, output_figure_name, color_list=None):
    """
    Create one subplot per pseudoassembly (haplotype) arranged side by side.
    For pseudoassembly 1, the largest contigs (given by pseudoassembly_1_largest_contigs)
    are plotted. For other pseudoassemblies, contigs are collected from busco_correspondence.
    Each subplot draws horizontal bars (with lengths from contig_dict) for each contig which shares any genes with pseudoassembly 1's largest contigs,
    and BUSCO midpoints (from busco_correspondence) are drawn as vertical lines.
    BUSCO midpoints are colored based on their position in pseudoassembly 1.
    Additionally, in haplotype 1, BUSCOs that exist exclusively in hap1 are drawn as black dashed lines.
  """
    n_hap = len(pseudoassemblies)
    fig, axes = plt.subplots(1, n_hap, figsize=(6 * n_hap, 5), sharex=True, sharey=False)
    if n_hap == 1:
        axes = [axes]

    # Use provided colors or default to tab10 colors.
    colors = color_list if color_list is not None else plt.cm.tab10.colors
    busco_to_color = {}

    # Assign colors based on BUSCOs from the largest hap1 contigs.
    for i, contig in enumerate(pseudoassembly_1_largest_contigs):
        for busco in busco_dict.get(contig, []):
            busco_to_color[busco] = colors[i % len(colors)]

    # Collect all BUSCOs present anywhere in hap1 from busco_correspondence.
    all_hap1_buscos = {busco for busco, data in busco_correspondence.items() 
                       if "hap1" in data and len(data["hap1"]) > 0}

    # Pre-compute the contigs to plot for each haplotype.
    hap_contigs_all = {}
    for i, hap in enumerate(pseudoassemblies):
        hap_key = f"hap{i+1}"
        if hap_key == "hap1":
            contigs = pseudoassembly_1_largest_contigs
        else:
            contigs_set = set()
            for busco, entry in busco_correspondence.items():
                if hap_key in entry:
                    for (contig, midpoint) in entry[hap_key]:
                        contigs_set.add(contig)
            # Use a list comprehension to avoid issues with the built-in list.
            contigs = sorted([c for c in contigs_set], key=lambda c: contig_dict[c], reverse=True)
        hap_contigs_all[hap_key] = contigs

    # Determine maximum number of contigs (bars) and maximum contig length (for x-axis limits).
    max_bars = max(len(contigs) for contigs in hap_contigs_all.values())
    all_used_contigs = {c for contigs in hap_contigs_all.values() for c in contigs}
    max_length_mb = max(contig_dict[c] for c in all_used_contigs) / 1e6 if all_used_contigs else 0
    x_lim = max_length_mb * 1.1

    # Plot each haplotype in its own subplot.
    for i, hap in enumerate(pseudoassemblies):
        ax = axes[i]
        hap_key = f"hap{i+1}"
        contigs = hap_contigs_all[hap_key]

        for j, contig in enumerate(contigs):
            contig_length_mb = contig_dict[contig] / 1e6
            ax.barh(j, contig_length_mb, color='white', edgecolor='black', alpha=0.8, height=0.8)

            # Plot BUSCO midpoints for this contig.
            for busco in busco_dict.get(contig, []):
                if busco in busco_correspondence:
                    entries = busco_correspondence[busco].get(hap_key, [])
                    for (contig_shared, midpoint) in entries:
                        if contig_shared == contig:
                            # In hap1, check if the BUSCO exists exclusively in hap1.
                            if hap_key == "hap1":
                                exclusively_hap1 = all(
                                    len(busco_correspondence[busco].get(other_hap, [])) == 0
                                    for other_hap in busco_correspondence[busco] if other_hap != "hap1"
                                )
                                if exclusively_hap1:
                                    # Plot as black dashed line with custom dash pattern (more dashes).
                                    line = ax.vlines(midpoint / 1e6, j - 0.4, j + 0.4, 
                                                     color='black', linewidth=2, linestyle='dashed')
                                    # Increase the number of dashes by setting a custom dash pattern.
                                    # The tuple (offset, (dash, gap, dash, gap, ...)) defines the pattern.
                                    line.set_linestyle((0, (1, 1, 1, 1)))
                                    continue
                            # Otherwise, determine color as before.
                            if busco in busco_to_color:
                                color = busco_to_color[busco]  # BUSCO from largest hap1 contigs.
                            elif busco in all_hap1_buscos:
                                color = 'grey'  # Exists in hap1 (smaller contig) but not in largest contigs.
                            else:
                                color = 'black'  # Not present in hap1 at all.
                            ax.vlines(midpoint / 1e6, j - 0.4, j + 0.4, color=color, linewidth=2)

        # Set uniform y-axis tick labels.
        labels = [f"{hap_key}: {contigs[j]}" if j < len(contigs) else "" for j in range(max_bars)]
        ax.set_yticks(range(max_bars))
        ax.set_yticklabels(labels)
        ax.set_xlabel("Position (Mb)")
        ax.set_title(f"Pseudoassembly {i+1}")

        # Format x-axis and set limits.
        formatter = ScalarFormatter()
        formatter.set_scientific(False)
        ax.xaxis.set_major_formatter(formatter)
        ax.ticklabel_format(style='plain', axis='x', useOffset=False)
        ax.set_xlim(0, x_lim)
        ax.set_ylim(-0.5, max_bars - 0.5)

    plt.tight_layout()
    plt.savefig(output_figure_name + ".png")
    plt.savefig(output_figure_name + ".svg")
    plt.close(fig) 

def plot_binning_iterations(busco_file, total_number_of_buscos, haplotype_number, all_results, cutoffs, output_file_prefix):
    haplotype_colors = ["#839b49ff", "#a98467ff", "#753a1c", "#c9c0a5"]
    busco_completeness_score = find_pre_binning_completeness(busco_file, total_number_of_buscos)

    fig, axes = plt.subplots(nrows=1, ncols=haplotype_number, figsize=(15, 5), sharey=True)

    # If there's only one subplot (haplotype_number == 1), axes is not an array but a single axis object
    if haplotype_number == 1:
        axes = [axes]

    for hap_num in range(haplotype_number):
        single_copy = [all_results[cutoff][hap_num]["single_copy_buscos"] if hap_num < len(all_results[cutoff]) else np.nan for cutoff in cutoffs]
        multi_copy = [all_results[cutoff][hap_num]["multiple_copy_buscos"] if hap_num < len(all_results[cutoff]) else np.nan for cutoff in cutoffs]

        ax = axes[hap_num]
        ax.plot(cutoffs * 100, single_copy, linestyle="-", marker="o", color=haplotype_colors[hap_num], label="Single-copy BUSCOs")
        ax.plot(cutoffs * 100, multi_copy, linestyle="--", marker="x", color=haplotype_colors[hap_num], label="Duplicated BUSCOs")

        ax.axhline(y=busco_completeness_score, color="red", linestyle=":", linewidth=2, label="Pre-binning BUSCO completeness")

        ax.set_ylim(0, 105)
        ax.set_title(f"Haplotype {hap_num + 1}", pad=10)  # Add padding to the title to move it further from the plot
        if hap_num == 0:
            ax.set_ylabel("BUSCO %")
        ax.set_xlabel("BUSCO Overlap Cutoff (%)")

    # Manually create legend handles with grey markers
    legend_handles = [
        mlines.Line2D([], [], linestyle="-", marker="o", color="grey", label="Single-copy BUSCOs"),
        mlines.Line2D([], [], linestyle="--", marker="x", color="grey", label="Duplicated BUSCOs"),
        mlines.Line2D([], [], linestyle=":", color="red", linewidth=2, label="Pre-binning BUSCO completeness")
    ]

    # Create shared legend above the plots, using 'upper center' location
    fig.legend(handles=legend_handles, loc="upper center", ncol=3, fontsize="medium", frameon=False)

    # Adjust layout manually before saving to prevent overlap between titles and the legend
    plt.subplots_adjust(top=0.85)  # Increase top space for the legend

    # Apply tight layout and save the plot
    plt.savefig(output_file_prefix + ".png")
    plt.savefig(output_file_prefix + ".svg")
    plt.close(fig) 

def plot_busco_sharing_by_sharing_count(busco_correspondence, haplotype_number, total_number_of_buscos, provided_colors, output_figure_name=None):
    """
    Generates a stacked bar plot where:
      - The x-axis categories are based on the number of haplotypes that share a BUSCO 
        (e.g., "Shared by 4 haplotypes", "Shared by 3 haplotypes", etc.).
      - For each BUSCO, its total copy number (sum across haplotypes) is binned:
          * If total copies <= haplotype_number, the group is that number (as a string).
          * If total copies > haplotype_number, the group is labeled as f"{haplotype_number}+".
      - Each x-axis category's bar is stacked by the counts of BUSCOs falling into each copy number group.
    """
    # X-axis categories: sharing count labels from haplotype_number down to 1.
    x_categories = [f"{i} haplotypes" for i in range(haplotype_number, 0, -1)]
    
    # Initialize counter for each sharing category.
    # For each BUSCO, we determine its sharing category and its total copy group.
    group_counts = {cat: Counter() for cat in x_categories}
    
    for busco, hap_data in busco_correspondence.items():
        # Count in how many haplotypes BUSCO appears.
        sharing_count = sum(1 for entries in hap_data.values() if entries)
        if sharing_count == 0:
            continue
        category = f"{sharing_count} haplotypes"
        # Total copy number: sum of copies across all haplotypes.
        total_copies = sum(len(entries) for entries in hap_data.values() if entries)
        if total_copies <= haplotype_number:
            copy_group = str(total_copies)
        else:
            copy_group = f"{haplotype_number}+"
        group_counts[category][copy_group] += 1

    ordered_copy_groups = [str(i) for i in range(1, haplotype_number+1)] + [f"{haplotype_number}+"]

    data_matrix = []
    for cat in x_categories:
        row = [group_counts[cat].get(cg, 0) for cg in ordered_copy_groups]
        data_matrix.append(row)
    data_matrix = np.array(data_matrix)
    
    # Use only as many colors as needed.
    colors = [provided_colors[i] for i in range(len(ordered_copy_groups))]
    
    # Create the stacked bar plot.
    fig, ax = plt.subplots(figsize=(5.5, 6))
    x = np.arange(len(x_categories))
    bottom = np.zeros(len(x_categories))
    
    # Draw bars with no gap between segments; use width=0.8 for thinner bars.
    for i, cg in enumerate(ordered_copy_groups):
        segment = data_matrix[:, i]
        ax.bar(x, segment, width=1, bottom=bottom, label=f"{cg}", color=colors[i], edgecolor="black")
        bottom += segment
    
    ax.set_xticks(x)
    ax.set_xticklabels(x_categories, rotation=45, ha="right", fontsize=12)
    ax.set_xlabel("Shared by", fontsize=14)
    ax.set_ylabel("Number of BUSCO Genes", fontsize=14)
    ax.legend(title="Copy Number", bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=12)
    ax.set_ylim(0, int(total_number_of_buscos))
    plt.tight_layout()
    plt.savefig(output_figure_name + ".png")
    plt.savefig(output_figure_name + ".svg")
    plt.close(fig)


def print_gerbil_tag():
    tag = """
                         ▗▄▄▖▗▄▄▄▖▗▄▄▖ ▗▄▄▖ ▗▄▄▄▖▗▖   
                        ▐▌   ▐▌   ▐▌ ▐▌▐▌ ▐▌  █  ▐▌   
                        ▐▌▝▜▌▐▛▀▀▘▐▛▀▚▖▐▛▀▚▖  █  ▐▌   
                        ▝▚▄▞▘▐▙▄▄▖▐▌ ▐▌▐▙▄▞▘▗▄█▄▖▐▙▄▄▖
                           
                    GErBIl: Genome Binning into Haplotypes
                    ______________________________________
     
                                    ,╓_ _╓╖╖╓_
                                    ║╬╠╬█Ñ╠╣╫╣H
                                    ╣╬╣╬╩╩Ü╠╝^
                                   ╒╬╬╬Ü░░▒Ü╙
                                  ╬╬╬░_`]░░
                                ║╣╬▒╠▒▒PÜφ▄⌐
                               ╒╬╬╩░░]╚Ü░
                              ▓▓╬░_»░░░`
                             [╬╬Ü`░````
                             ╒╬╩`. »»
                            ╬Ü░_░░ù _,__
                           j╬Ü░░░_):░░░µ
            ___________   ___╓╬▒▒▒▒▄▓╩²²╚▒Γ
        ¬ª╨╝╨╙╙╙╙╙╙╙╙╙╙╙╙▀▀▀▀╙╬▄▄╕      ╚Kαφφ
     
       credit: ascii art ^generator(http://asciiart.club) """
    print(tag)

def main():
    print_gerbil_tag()
    parser = argparse.ArgumentParser()
    parser.add_argument("--index_file", required=True, help="samtools .fai file of your fasta")
    parser.add_argument("--busco_file", required=True, help="BUSCO full table file of your fasta")
    parser.add_argument("--haplotype_number", type=int, required=True, help="Number of haplotype bins to generate")
    parser.add_argument("--duplication_threshold", type=float, help="Duplication threshold (0-1) for binning")
    parser.add_argument("--hungry", action='store_true', help="Test multiple duplication thresholds (0.1 to 1.0)")
    parser.add_argument("--output_file_prefix", default="gerbil_pseudohaplotypes", help="Output file prefix (default: gerbil_pseudohaplotypes)")
    parser.add_argument("--number_of_contigs_to_plot", default="5", help="(optional) number of haplotype 1 contigs/scaffolds/chromosomes to plot in synteny plots")
    parser.add_argument("--synteny_plot_colours", default="#5A9C39,#FFBDBD,#833100,#645AA4,#D5AC4A,#5A8BCD,#EE8329,#084152,#FFD510,#E64110", help="(optional) comma separated list of # colours to use in synteny plot; if you choose to plot more than 10 contigs, please provide your own list of the correct length")
    parser.add_argument("--copy_number_histogram_colours", default="#ad92f7,#fc9c92,#87b0e0,#F4E3C7,#A8E6CF", help="(optional) comma separated list of # colours to use in copy number histogram; if you're working with more than 4 bins, please provide your own list of the correct length")
    args = parser.parse_args()

    if args.duplication_threshold is None and not args.hungry:
        sys.exit("Error: Provide --duplication_threshold or use --hungry to test multiple thresholds.")

    contig_dict = index_assembly(args.index_file)
    busco_dict = retrieve_buscos(args.busco_file)
    total_number_of_buscos = find_total_number_of_buscos(args.busco_file)
    busco_midpoints_unbinned = extract_busco_midpoints(args.busco_file)

    if args.synteny_plot_colours:
        colors = []
        for color in args.synteny_plot_colours.split(","):
            colors.append(color)
    
    if args.copy_number_histogram_colours:
        histogram_colors = []
        for color in args.copy_number_histogram_colours.split(","):
            histogram_colors.append(color)
    
    if args.hungry:
        cutoffs = np.arange(0.1, 1.1, 0.1)  
        all_results = {dup_thresh: create_pseudoassemblies_greedily(contig_dict, busco_dict, total_number_of_buscos, args.haplotype_number, dup_thresh) for dup_thresh in cutoffs}
        with open(args.output_file_prefix + ".txt", "w") as f:
            for dup_thresh, results in all_results.items():
                f.write(f"Threshold: {dup_thresh:.1f}\n")
                for hap in results:
                    f.write(f"Hap {hap['haplotype']}: {hap['single_copy_buscos']}% single, {hap['multiple_copy_buscos']}% duplicated, {len(hap['contigs'])} contigs\n")
                    f.write(f"Contigs in Hap {hap['haplotype']} assembly:\n")
                    for contig in hap['contigs']:
                        f.write(f"  {contig}\n")
                    f.write("\n")
                
                # Prepare synteny plots and output hap gene sharing tables
                unfiltered_correspondece_dict, correspondence_dict = generate_busco_correspondence(results, busco_midpoints_unbinned, args.haplotype_number)
                sharing_counts = compute_busco_sharing(correspondence_dict)
                write_busco_sharing_table(sharing_counts, (args.output_file_prefix +  "_" + str(round(dup_thresh,1)) + "_haplotype_gene_sharing_table.txt"))
                pseudoassembly_1_largest_contigs = get_largest_contigs_haplotype_1(busco_dict, contig_dict, results, args.number_of_contigs_to_plot)
                output_figure_name = args.output_file_prefix + "_" + str(round(dup_thresh,1)) + "_syteny_plot"
                plot_pseudoassemblies_side_by_side(contig_dict, correspondence_dict, pseudoassembly_1_largest_contigs, results, busco_dict, output_figure_name, colors)
                output_figure_name = args.output_file_prefix + "_" + str(round(dup_thresh,1)) + "_busco_copy_number_histogram"
                plot_busco_sharing_by_sharing_count(unfiltered_correspondece_dict, args.haplotype_number, total_number_of_buscos, histogram_colors, output_figure_name)
        
        plot_binning_iterations(args.busco_file, total_number_of_buscos, args.haplotype_number, all_results, cutoffs, args.output_file_prefix)

    else:
        results = create_pseudoassemblies_greedily(contig_dict, busco_dict, total_number_of_buscos, args.haplotype_number, args.duplication_threshold)
        unfiltered_correspondece_dict, correspondence_dict = generate_busco_correspondence(results, busco_midpoints_unbinned, args.haplotype_number)
        sharing_counts = compute_busco_sharing(correspondence_dict)
        write_busco_sharing_table(sharing_counts, (args.output_file_prefix +  "_" + str(round(float(args.duplication_threshold),1)) + "_haplotype_gene_sharing_table.txt"))
        pseudoassembly_1_largest_contigs = get_largest_contigs_haplotype_1(busco_dict, contig_dict, results, args.number_of_contigs_to_plot)
        output_figure_name = args.output_file_prefix + "_" + str(args.duplication_threshold) + "_syteny_plot"
        plot_pseudoassemblies_side_by_side(contig_dict, correspondence_dict, pseudoassembly_1_largest_contigs, results, busco_dict, output_figure_name, colors)
        output_figure_name = args.output_file_prefix + "_" + str(args.duplication_threshold) + "_busco_copy_number_histogram"
        plot_busco_sharing_by_sharing_count(unfiltered_correspondece_dict, args.haplotype_number, total_number_of_buscos, histogram_colors, output_figure_name)
        
        with open(args.output_file_prefix + ".txt", "w") as f:
            f.write(f"Threshold: {float(args.duplication_threshold):.1f}\n")
            for hap in results:
                f.write(f"Hap {hap['haplotype']}: {hap['single_copy_buscos']}% single, {hap['multiple_copy_buscos']}% duplicated, {len(hap['contigs'])} contigs\n")                    
                f.write(f"Contigs in Hap {hap['haplotype']} assembly:\n")
                for contig in hap['contigs']:
                    f.write(f"  {contig}\n")
                f.write("\n")


if __name__ == "__main__":
    main()
