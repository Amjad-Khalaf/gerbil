import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter


def get_largest_contigs_haplotype_1(
    busco_dict, contig_dict, pseudoassemblies, number_of_contigs
):
    prebinning_contigs = set(busco_dict.keys())
    sorted_contigs = sorted(
        prebinning_contigs, key=lambda c: contig_dict[c], reverse=True
    )
    pseudoassembly_1_largest_contigs = []
    for (
        contig
    ) in sorted_contigs:  # Iterate through unbinned contigs from largest to smallest
        if contig in pseudoassemblies[0]["contigs"] and len(
            pseudoassembly_1_largest_contigs
        ) < int(
            number_of_contigs
        ):  # Append contig to list of pseudoasm 1's largest contigs
            pseudoassembly_1_largest_contigs.append(contig)
    return pseudoassembly_1_largest_contigs


def plot_pseudoassemblies_side_by_side(
    contig_dict,
    busco_correspondence,
    pseudoassembly_1_largest_contigs,
    pseudoassemblies,
    busco_dict,
    output_figure_name,
    color_list=None,
):
    """
    Create one subplot per pseudoassembly (haplotype) arranged side by side.
    Each subplot shows contigs, and BUSCO midpoints are drawn as vertical lines.

    The figure includes a single legend explaining:
    - Multicolored lines for "Genes coloured by their position in Haplotype 1".
    - Dashed black lines for "Genes unique to Haplotype 1".
    - Solid black lines for "Genes absent from Haplotype 1".
    - Solid grey lines for "Genes present in Haplotype 1, but not in its plotted contigs".
    """
    n_hap = len(pseudoassemblies)
    fig, axes = plt.subplots(
        1, n_hap, figsize=(6 * n_hap, 5), sharex=True, sharey=False
    )
    if n_hap == 1:
        axes = [axes]

    # Use provided colors or default colors.
    colors = color_list if color_list is not None else plt.cm.tab10.colors
    busco_to_color = {}

    # Assign colors based on BUSCOs from the largest hap1 contigs.
    for i, contig in enumerate(pseudoassembly_1_largest_contigs):
        for busco in busco_dict.get(contig, []):
            busco_to_color[busco] = colors[i % len(colors)]

    # Collect all BUSCOs present anywhere in hap1.
    all_hap1_buscos = {
        busco
        for busco, data in busco_correspondence.items()
        if data.get("hap1")
    }

    # Pre-compute contigs to plot for each haplotype.
    hap_contigs_all = {}
    for i, hap in enumerate(pseudoassemblies):
        hap_key = f"hap{i + 1}"
        if hap_key == "hap1":
            contigs = pseudoassembly_1_largest_contigs
        else:
            contigs = sorted(
                {
                    c
                    for busco, entry in busco_correspondence.items()
                    if hap_key in entry
                    for c, _ in entry[hap_key]
                },
                key=lambda c: contig_dict[c],
                reverse=True,
            )
        hap_contigs_all[hap_key] = contigs

    # Determine max number of contigs and max contig length.
    max_bars = max(len(contigs) for contigs in hap_contigs_all.values())
    all_used_contigs = {c for contigs in hap_contigs_all.values() for c in contigs}
    x_lim = (
        (max(contig_dict[c] for c in all_used_contigs) / 1e6) * 1.1
        if all_used_contigs
        else 0
    )

    # Plot each haplotype in its own subplot.
    for i, hap in enumerate(pseudoassemblies):
        ax = axes[i]
        hap_key = f"hap{i + 1}"
        contigs = hap_contigs_all[hap_key]

        for j, contig in enumerate(contigs):
            contig_length_mb = contig_dict[contig] / 1e6
            ax.barh(
                j,
                contig_length_mb,
                color="white",
                edgecolor="black",
                alpha=0.8,
                height=0.8,
            )

            # Plot BUSCO midpoints for this contig.
            for busco in busco_dict.get(contig, []):
                if busco in busco_correspondence:
                    entries = busco_correspondence[busco].get(hap_key, [])
                    for contig_shared, midpoint in entries:
                        if contig_shared == contig:
                            # Determine line style
                            if hap_key == "hap1":
                                exclusively_hap1 = all(
                                    not busco_correspondence[busco].get(other_hap, [])
                                    for other_hap in busco_correspondence[busco]
                                    if other_hap != "hap1"
                                )
                                if exclusively_hap1:
                                    ax.vlines(
                                        midpoint / 1e6,
                                        j - 0.4,
                                        j + 0.4,
                                        color="black",
                                        linewidth=2,
                                        linestyle="dashed",
                                    )
                                    continue
                            if busco in busco_to_color:
                                color = busco_to_color[
                                    busco
                                ]  # Color-coded by hap1 position.
                            elif busco in all_hap1_buscos:
                                color = (
                                    "grey"  # Exists in hap1 but not in major contigs.
                                )
                            else:
                                color = "black"  # Absent from hap1.
                            ax.vlines(
                                midpoint / 1e6,
                                j - 0.4,
                                j + 0.4,
                                color=color,
                                linewidth=2,
                            )

        # Set labels and limits
        labels = [
            f"{hap_key}: {contigs[j]}" if j < len(contigs) else ""
            for j in range(max_bars)
        ]
        ax.set_yticks(range(max_bars))
        ax.set_yticklabels(labels)
        ax.set_xlabel("Position (Mb)")
        ax.set_title(f"Pseudoassembly {i + 1}")
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.ticklabel_format(style="plain", axis="x", useOffset=False)
        ax.set_xlim(0, x_lim)
        ax.set_ylim(-0.5, max_bars - 0.5)

    # Define the legend handles
    legend_handles = [
        Line2D(
            [0],
            [0],
            color="black",
            linestyle="dashed",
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
    plt.subplots_adjust(top=0.85, wspace=0.55)

    # Save the figure
    plt.savefig(output_figure_name + ".png", bbox_inches="tight")
    plt.savefig(output_figure_name + ".svg", bbox_inches="tight")
    plt.close(fig)
