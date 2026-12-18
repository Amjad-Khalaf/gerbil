from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import ScalarFormatter

from gerbil.pseudohaplotype import Pseudohaplotype


def plot_allsorts(
    pseudohaplotypes: list[Pseudohaplotype],
    busco_correspondence: dict[str, dict[str, list[tuple]]],
    output_figure_name: str | Path,
    colour_list=None,
):

    if not pseudohaplotypes:
        raise ValueError("At least one pseudohaplotype is required...")

    # set up layout (one row with a subplot per pseudohaplotype)
    number_of_pseudohaplotypes = len(pseudohaplotypes)
    fig, axes = plt.subplots(
        1,
        number_of_pseudohaplotypes,
        figsize=(5 * number_of_pseudohaplotypes, 5),
        sharex=True,
        sharey=True,
    )
    if number_of_pseudohaplotypes == 1:
        axes = [axes]

    # Use provided colors or default colours
    colors = (
        colour_list
        if colour_list is not None
        else [
            "#5A9C39",
            "#FFBDBD",
            "#833100",
            "#645AA4",
            "#D5AC4A",
            "#5A8BCD",
            "#EE8329",
            "#084152",
            "#FFD510",
            "#E64110",
        ]
    )
    busco_to_color = {}

    # Extract the largest 10 contigs from pseudohaplotype 1, and assign each of their BUSCOs to a colour
    pseudohaplotype_1_largest_contigs = pseudohaplotypes[0].contig_list[
        :10
    ]  # the contig list is already sorted by default...
    for i, contig in enumerate(pseudohaplotype_1_largest_contigs):
        for busco in contig.busco_list:
            busco_to_color[busco] = colors[i % len(colors)]

    # Collect all BUSCOs present anywhere in pseudohaplotype 1
    all_pseudohaplotype_1_buscos = []
    for contig in pseudohaplotypes[0].contig_list:
        all_pseudohaplotype_1_buscos = all_pseudohaplotype_1_buscos + contig.busco_list
    all_pseudohaplotype_1_buscos = set(all_pseudohaplotype_1_buscos)

    # Find contigs from other haplotypes that share a BUSCO with haplotype 1's contigs
    hap_contigs_all = {
        "hap_1": pseudohaplotype_1_largest_contigs
    }  # key is haplotype id, value is list of contigs which share a BUSCO with hap1
    for i, haplotype in enumerate(pseudohaplotypes[1:], start=2):
        haplotype_id = f"hap_{i}"
        for contig in haplotype.contig_list:
            if (
                len(set(contig.busco_list).intersection(all_pseudohaplotype_1_buscos))
                > 0
            ):
                if haplotype_id in hap_contigs_all:
                    hap_contigs_all[haplotype_id].append(contig)
                else:
                    hap_contigs_all[haplotype_id] = [contig]

    # Determine max number of contigs and max contig length
    max_bars = max(len(contigs) for contigs in hap_contigs_all.values())
    lengths = []
    for contigs in hap_contigs_all.values():
        for contig in contigs:
            lengths.append(contig.length)
    x_lim = max(lengths) / 1e6 * 1.1

    for i, hap in enumerate(pseudohaplotypes):
        ax = axes[i]
        hap_key = f"hap_{i + 1}"
        contigs = hap_contigs_all[
            hap_key
        ]  # get the contigs of that specific haplotype, this is a list of Contig objects!
        labels = []
        for j, contig in enumerate(contigs):
            contig_length_mb = contig.length / 1e6
            ax.barh(
                j,
                contig_length_mb,
                color="white",
                edgecolor="black",
                alpha=0.8,
                height=0.8,
            )  # draw bar for relevant contigs on relevant subplot

            # Plot BUSCO midpoints for this contig.
            for busco in contig.busco_list:  # this retrieves the busco name as a string
                if busco in busco_correspondence:
                    entries = busco_correspondence[busco].get(hap_key, [])
                    for contig_shared, midpoint in entries:
                        if contig_shared == contig.name:
                            # Block to determine line style and colour depending on BUSCO status
                            if hap_key == "hap_1":
                                # list of exclusively hap1 busco lines
                                exclusively_hap1 = all(
                                    not busco_correspondence[busco].get(other_hap, [])
                                    for other_hap in busco_correspondence[busco]
                                    if other_hap != "hap_1"
                                )

                                if exclusively_hap1:
                                    ax.vlines(
                                        midpoint / 1e6,
                                        j - 0.4,
                                        j + 0.4,
                                        color="black",
                                        linewidth=1.5,
                                        linestyle="dotted",
                                    )
                                    continue

                            if busco in busco_to_color:
                                color = busco_to_color[
                                    busco
                                ]  # Color-coded by hap1 position

                            elif busco in all_pseudohaplotype_1_buscos:
                                color = (
                                    "grey"  # Exists in hap1 but not in major contigs
                                )

                            else:
                                color = "black"  # Absent from hap1

                            ax.vlines(
                                midpoint / 1e6,
                                j - 0.4,
                                j + 0.4,
                                color=color,
                                linewidth=1.5,
                            )

            labels.append(contig.name)

        # Set title and limits onto graph - at the moment I've decided not to plot the contig names, despite recording them...
        ax.set_yticks([])
        # ax.set_xlabel("Position (Mb)")
        ax.set_title(f"Pseudohaplotype {i + 1}")
        banner_y = 1.0
        banner_height = 0.08

        # Draw grey rectangle where the subtitle is going to live on
        rect = Rectangle(
            (0, banner_y),
            width=1.0,
            height=banner_height,
            transform=ax.transAxes,
            facecolor="lightgrey",
            edgecolor="grey",
            linewidth=0.8,
            clip_on=False,  # this apparently allows drawing outside the plot area
        )
        ax.add_patch(rect)

        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.ticklabel_format(style="plain", axis="x", useOffset=False)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.set_xlim(0, x_lim)
        ax.set_ylim(-0.5, max_bars - 0.5)

    # Define the legend handles
    legend_handles = [
        Line2D(
            [0],
            [0],
            color="black",
            linestyle="dotted",
            linewidth=2,
            label="Genes unique to Haplotype 1",
        ),
        Line2D(
            [0],
            [0],
            color="black",
            linestyle="solid",
            linewidth=2,
            label="Genes absent from Haplotype 1",
        ),
        Line2D(
            [0],
            [0],
            color="grey",
            linestyle="solid",
            linewidth=2,
            label="Genes present in Haplotype 1, but not in its plotted contigs",
        ),
    ]

    # Add the legend to the figure
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.1),
        ncol=1,
        fontsize=12,
        frameon=False,
    )

    # Adjust layout to prevent overlapping subplots
    plt.subplots_adjust(top=0.85, wspace=0.0, bottom=0.1)
    fig.supxlabel("Position (Mb)")

    # Save the figure
    output_figure_name = Path(output_figure_name)
    plt.savefig(output_figure_name.with_suffix(".png"), bbox_inches="tight")
    plt.savefig(output_figure_name.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
