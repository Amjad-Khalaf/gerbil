from dataclasses import dataclass


@dataclass(frozen=True)
class Contig:
    """Represents a contig in the assembly"""

    name: str
    length: int
    busco_list: list[str]

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise ValueError("Contig name cannot be blank.")
        if not isinstance(self.length, int):
            raise TypeError("Contig length must be an int.")
        if self.length <= 0:
            raise ValueError("Contig length cannot be 0 or a negative value.")
        if len(self.busco_list) == 0:
            raise ValueError(
                "BUSCO list length cannot be 0, this should have been filtered out at an earlier step."
            )
        if not isinstance(self.busco_list, list):
            raise TypeError("BUSCO list needs to be a list of strings.")
