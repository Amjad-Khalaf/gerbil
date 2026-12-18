from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from gerbil.pseudohaplotype import Pseudohaplotype


def plot_sharing(
    pseudohaplotypes: list[Pseudohaplotype],
    busco_correspondence: dict[str, dict[str, list[tuple]]],
    total_number_of_buscos: int,
    output_figure_name: str | Path,
    colour_list=None,
):

    # X-axis categories are the sharing count labels derived from haplotype_number (i.e. found in 4 haplotypes for example)
    x_categories = [f"{i} haplotypes" for i in range(len(pseudohaplotypes), 0, -1)]

    # Initialize counter for each sharing category.
    group_counts = {cat: Counter() for cat in x_categories}

    # For each BUSCO, determine its sharing category and its total copy number in the genome
    for hap_data in busco_correspondence.values():
        # Count in how many haplotypes BUSCO appears.
        sharing_count = sum(1 for entries in hap_data.values() if entries)
        if sharing_count == 0:
            continue
        category = f"{sharing_count} haplotypes"
        # Total copy number: sum of copies across all haplotypes.
        total_copies = sum(len(entries) for entries in hap_data.values() if entries)
        if total_copies <= len(pseudohaplotypes):
            copy_number = str(total_copies)
        else:
            copy_number = f"{len(pseudohaplotypes)}+"
        group_counts[category][copy_number] += 1

        ordered_copy_groups = [str(i) for i in range(1, len(pseudohaplotypes) + 1)] + [
            f"{len(pseudohaplotypes)}+"
        ]

    data_matrix = []
    for cat in x_categories:
        row = [group_counts[cat].get(cg, 0) for cg in ordered_copy_groups]
        data_matrix.append(row)
    data_matrix = np.array(data_matrix)

    if colour_list == None:
        colour_list = "#ad92f7", "#fc9c92", "#87b0e0", "#F4E3C7", "#A8E6CF"

    colours = [colour_list[i] for i in range(len(ordered_copy_groups))]

    # Create the stacked bar plot
    fig, ax = plt.subplots(figsize=(5.5, 6))
    x = np.arange(len(x_categories))
    bottom = np.zeros(len(x_categories))

    # Draw bars with no gap between segments
    for i, cg in enumerate(ordered_copy_groups):
        segment = data_matrix[:, i]
        ax.bar(
            x,
            segment,
            width=1,
            bottom=bottom,
            label=f"{cg}",
            color=colours[i],
            edgecolor="black",
        )
        bottom += segment

    ax.set_xticks(x)
    ax.set_xticklabels(x_categories, rotation=45, ha="right", fontsize=12)
    ax.set_xlabel("Shared by", fontsize=14)
    ax.set_ylabel("Number of BUSCO Genes", fontsize=14)
    ax.legend(
        title="Copy Number", bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=12
    )
    ax.set_ylim(0, int(total_number_of_buscos))
    plt.tight_layout()

    output_figure_name = Path(output_figure_name)
    plt.savefig(output_figure_name.with_suffix(".png"), bbox_inches="tight")
    plt.savefig(output_figure_name.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
