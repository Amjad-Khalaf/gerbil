from pathlib import Path

from gerbil.contig import Contig


def _parse_tsv_line(
    line: str, contig_dict: dict[str, Contig]
) -> tuple[str, (str, float)]:
    """Append BUSCO information from a single tsv line to Contig object"""

    fields = line.rstrip("\n").split("\t")

    if len(fields) < 10:
        raise ValueError("BUSCO tsv file must be tab-separated, and contain 10 columns")

    contig = fields[2]
    busco = fields[0]
    start = float(fields[3])
    end = float(fields[4])
    midpoint = (start + end) // 2

    if contig not in contig_dict:
        raise ValueError(
            f"This contig {contig} was not in your fai file, something is wrong..."
        )
    else:
        contig_dict[contig].busco_list.append(busco)
        return busco, (contig, midpoint)


def parse_busco_tsv(
    path: str | Path, contig_dict: dict[str, Contig]
) -> tuple[int, dict[str, list[(str, float)]]]:
    """parse busco tsv file to modify dictionary of contigs, retruns
    total number of busco genes and the busco midpoint dictionary (used for plotting)"""

    path = Path(path)

    all_buscos = []  # list to keep track of the maximum busco number possible
    busco_midpoints: dict[str, (str, float)] = {}

    # check file path
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}. Please check the path.")

    if not path.is_file():
        raise ValueError(f"The path provided {path} is not a file.")

    try:
        with open(path, encoding="utf-8") as file:
            for i, line in enumerate(file):
                if not line.strip():
                    continue
                if line.startswith("#"):
                    continue
                if "Missing" in line:
                    continue

                try:
                    busco, midpoint_tuple = _parse_tsv_line(line, contig_dict)
                    all_buscos.append(busco)
                    if busco in busco_midpoints:
                        busco_midpoints[busco].append(midpoint_tuple)
                    else:
                        busco_midpoints[busco] = [midpoint_tuple]
                except ValueError as exc:
                    raise ValueError(f"{path}: line {i + 1}: {exc}") from exc

    except PermissionError:
        raise PermissionError(f"Permission denied: cannot read {path}") from None

    except UnicodeDecodeError:
        raise ValueError(f"File {path} is not valid UTF-8.") from None

    return len(set(all_buscos)), busco_midpoints
