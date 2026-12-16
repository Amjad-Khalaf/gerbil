from pathlib import Path

from gerbil.pseudohaplotype import Pseudohaplotype


def write_output_file(
    pseudohaplotypes: list[Pseudohaplotype],
    duplication_threshold: int,
    output_file_name: str | Path,
):

    with open(
        output_file_name, "a+"
    ) as file:  # allow appending to existing file because of the --hungry parameter
        file.write(f"Duplication threshold enforced: {duplication_threshold * 100}%\n")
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

            file.writelines(f"{contig.name}\n" for contig in pseudohaplotype.contig_list)
            file.write("-" * 40 + "\n")
        file.write("-" * 40 + "\n\n")
