from pathlib import Path

from gerbil.contig import Contig


def _parse_fai_line(line: str) -> Contig:
    """Convert a single fai line into a Contig object"""

    fields = line.rstrip("\n").split("\t")

    if len(fields) < 2:
        raise ValueError(
            "fai must be tab-formatted, and should at least carry two columns. Please chek how your file was generated..."
        )

    name = fields[0]
    length = int(fields[1])
    busco_list = []

    # the health of the contig object should be checked by contig.py, no need to redo it here

    return Contig(name, length, busco_list)


def parse_fai(fai_file: str | Path) -> list[Contig]:
    """parse fai file to return a list of Contig objects"""

    contigs: list[Contig] = []
    with open(fai_file, encoding="utf-8") as file:
        for i, line in enumerate(file):
            if not line.strip():
                continue
            try:
                contigs.append(_parse_fai_line(line))
            except ValueError as exc:
                raise ValueError(f"{fai_file}: line {i + 1}: {exc}") from exc

    if len(contigs) == 0:
        raise ValueError("f{fai_file} is blank?")
    return contigs
