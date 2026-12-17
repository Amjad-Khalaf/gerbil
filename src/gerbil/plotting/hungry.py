from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from gerbil.pseudohaplotype import Pseudohaplotype


def plot_hungry(
    results_dict: dict[
        float, list[Pseudohaplotype]
    ],  # key is duplication threshold enforced, value is list of pseudohaplotypes outputted by binning.py
    output_figure_name: str | Path,
    colour_list: list[str] | None = None,
):

    if colour_list is None:
        colour_list = ["#839b49ff", "#a98467ff", "#753a1c", "#c9c0a5"]

    column_number = 0
    for run in results_dict.values():
        column_number = max(column_number, len(run))

    fig, axes = plt.subplots(
        nrows=1,
        ncols=column_number,
        figsize=(5 * column_number, 5),
        sharey=True,
        squeeze=False,
    )

    for i in range(column_number):
        cutoffs = []
        single_copy_scores = []
        multi_copy_scores = []

        for cutoff, results in results_dict.items():
            if i < len(results):
                cutoffs.append(cutoff)
                single_copy_scores.append(results[i].single_copy_score)
                multi_copy_scores.append(results[i].multi_copy_score)

        ax = axes[0, i]
        color = colour_list[i % len(colour_list)]

        ax.plot(
            [c * 100 for c in cutoffs],
            [s * 100 for s in single_copy_scores],
            linestyle="-",
            marker="o",
            color=color,
            label="Single-copy BUSCOs",
        )
        ax.plot(
            [c * 100 for c in cutoffs],
            [m * 100 for m in multi_copy_scores],
            linestyle="--",
            marker="x",
            color=color,
            label="Duplicated BUSCOs",
        )

        ax.set_ylim(0, 105)
        ax.set_xlim(0, 105)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.set_title(
            f"Pseudohaplotype {i + 1}", pad=10
        )  # Add padding to the title to move it further from the plot
        if i == 0:
            ax.set_ylabel("BUSCO %")
        banner_y = 1.0
        banner_height = 0.1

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

    # Manually create legend handles with grey markers
    legend_handles = [
        mlines.Line2D(
            [], [], linestyle="-", marker="o", color="grey", label="Single-copy BUSCOs"
        ),
        mlines.Line2D(
            [], [], linestyle="--", marker="x", color="grey", label="Duplicated BUSCOs"
        ),
    ]

    fig.legend(
        handles=legend_handles,
        loc="upper center",
        ncol=3,
        fontsize="medium",
        frameon=False,
    )

    fig.supxlabel("BUSCO Overlap Cutoff (%)")

    plt.subplots_adjust(top=0.85, wspace=0.0, bottom=0.1)

    # Save the figure
    output_figure_name = Path(output_figure_name)
    plt.savefig(output_figure_name.with_suffix(".png"), bbox_inches="tight")
    plt.savefig(output_figure_name.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
