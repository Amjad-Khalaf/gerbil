from pathlib import Path

from gerbil.contig import Contig


def _parse_tsv_line(line: str, contig_dict: dict[str, Contig]) -> None:
    """Append BUSCO information from a single tsv line to Contig object"""

    fields = line.rstrip("\n").split("\t")

    if len(fields) < 10:
        raise ValueError("BUSCO tsv file must be tab-separated, and contain 10 columns")

    contig = fields[2]
    busco = fields[0]

    if contig not in contig_dict:
        raise ValueError(
            f"This contig {contig} was not in your fai file, something is wrong..."
        )
    else:
        contig_dict[contig].busco_list.append(busco)


def parse_busco_tsv(path: str | Path, contig_dict: dict[str, Contig]) -> None:
    """parse busco tsv file to return dictionary of contigs"""

    with open(path, encoding="utf-8") as file:
        for i, line in enumerate(file):
            if not line.strip():
                continue
            if line.startswith("#"):
                continue
            if "Missing" in line:
                continue

            try:
                _parse_tsv_line(line, contig_dict)
            except ValueError as exc:
                raise ValueError(f"{path}: line {i + 1}: {exc}") from exc
