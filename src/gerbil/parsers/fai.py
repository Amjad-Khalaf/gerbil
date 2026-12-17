from pathlib import Path

from gerbil.contig import Contig


def _parse_fai_line(line: str, contigs: dict[str, Contig]) -> None:
    """Convert a single fai line into a Contig object, and adds it into existing dictionary"""

    fields = line.rstrip("\n").split("\t")

    if len(fields) < 2:
        raise ValueError(
            "fai must be tab-formatted, and should at least carry two columns. Please chek how your file was generated..."
        )

    name = fields[0]
    length = int(fields[1])
    busco_list = []

    # the health of the contig object should be checked by contig.py, no need to redo it here

    contigs[name] = Contig(name, length, busco_list)


def parse_fai(fai_file: str | Path) -> dict[str, Contig]:
    """parse fai file to return a dict of Contig objects"""

    fai_file = Path(fai_file)

    # check file path
    if not fai_file.exists():
        raise FileNotFoundError(f"File not found: {fai_file}. Please check the path.")

    if not fai_file.is_file():
        raise ValueError(f"The path provided {fai_file} is not a file.")

    contigs: dict[str, Contig] = {}
    try:
        with open(fai_file, encoding="utf-8") as file:
            for i, line in enumerate(file):
                if not line.strip():
                    continue
                try:
                    _parse_fai_line(line, contigs)
                except ValueError as exc:
                    raise ValueError(f"{fai_file}: line {i + 1}: {exc}") from exc

    except PermissionError:
        raise PermissionError(f"Permission denied: cannot read {fai_file}") from None

    except UnicodeDecodeError:
        raise ValueError(f"File {fai_file} is not valid UTF-8.") from None

    if len(contigs) == 0:
        raise ValueError(f"{fai_file} is blank?")
    return contigs
