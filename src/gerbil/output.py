from collections import defaultdict
from pathlib import Path

from gerbil.contig import Contig
from gerbil.pseudohaplotype import Pseudohaplotype


def write_summary_file(
    pseudohaplotypes: list[Pseudohaplotype],
    duplication_threshold: int,
    output_file_name: str | Path,
    unassigned_contigs: list[Contig],
):
    """Write summary output file"""

    output_file_name = Path(output_file_name)

    # check if parent dir exists
    if not output_file_name.parent.is_dir():
        raise ValueError(
            f"Error: Directory '{output_file_name.parent}' does not exist."
        )

    # check if provided output file is a non-file
    if output_file_name.exists() and not output_file_name.is_file():
        raise ValueError(f"Output path provided {output_file_name} is not a file.")

    try:
        with open(
            output_file_name, "a+"
        ) as file:  # allow appending to existing file because of the --hungry parameter
            file.write(
                f"Duplication threshold enforced: {duplication_threshold * 100:.1f}%\n"
            )
            file.write("-" * 40 + "\n")

            for i, pseudohaplotype in enumerate(pseudohaplotypes):
                # retrieve scores and convert them to percentages
                single_copy_BUSCOs = pseudohaplotype.single_copy_score * 100
                multi_copy_BUSCOs = pseudohaplotype.multi_copy_score * 100

                file.write(f"Pseudohaplotype {i + 1}\n")
                file.write(f"number of contigs: {len(pseudohaplotype.contig_list)}\n")
                file.write(f"single-copy BUSCOs: {single_copy_BUSCOs:.2f}%\n")
                file.write(f"multi-copy BUSCOs: {multi_copy_BUSCOs:.2f}%\n")

                file.write(f"Contigs in Pseudohaplotype {i + 1}: \n")

                file.writelines(
                    f"{contig.name}\n" for contig in pseudohaplotype.contig_list
                )
                file.write("-" * 40 + "\n")

            file.write(f"Number of unassigned contigs: {len(unassigned_contigs)}\n")
            unassigned_contig_names = [contig.name for contig in unassigned_contigs]
            file.write(f"Unassigned contigs: {', '.join(unassigned_contig_names)}\n")
            file.write("-" * 40 + "\n")
            file.write("-" * 40 + "\n\n")
    except PermissionError:
        raise PermissionError(
            f"Permission denied: cannot write specified file {output_file_name}"
        ) from None


def _compute_busco_sharing(
    busco_correspondence: dict[str, dict[str, list[tuple]]],
) -> dict[tuple, int]:
    """Compute how many BUSCOs are shared across different haplotype combinations"""

    sharing_counts = defaultdict(int)

    for haplotype_entries in busco_correspondence.values():
        # Determine which haplotypes contain the BUSCO
        present_in = tuple(
            sorted(hap for hap in haplotype_entries if len(haplotype_entries[hap]) > 0)
        )

        # Count occurrences of each haplotype combination
        sharing_counts[present_in] += 1

    return sharing_counts


def write_sharing_table(
    busco_correspondence: dict[str, dict[str, list[tuple]]],
    output_file_name: str | Path,
):
    """Write table showing how many BUSCOs are shared across haplotypes to a file."""

    output_file_name = Path(output_file_name)

    # check if parent dir exists
    if not output_file_name.parent.is_dir():
        raise ValueError(
            f"Error: Directory '{output_file_name.parent}' does not exist."
        )

    # check if provided output file is a non-file
    if output_file_name.exists() and not output_file_name.is_file():
        raise ValueError(f"Output path provided {output_file_name} is not a file.")

    try:
        with open(output_file_name, "w") as f:
            f.write(f"{'Shared Between Pseudohaplotypes':<30} | {'Count':>5}\n")
            f.write("-" * 40 + "\n")

            sharing_counts = _compute_busco_sharing(busco_correspondence)

            for sharing_pattern, count in sorted(
                sharing_counts.items(), key=lambda x: -x[1]
            ):
                # Convert tuple of haplotypes into a readable string
                if sharing_pattern:
                    pattern_str = ", ".join(sharing_pattern)
                else:
                    pattern_str = "Unique (Not in any haplotype)"
                f.write(f"{pattern_str:<30} | {count:>5}\n")
    except PermissionError:
        raise PermissionError(
            f"Permission denied: cannot write specified file {output_file_name}"
        ) from None
