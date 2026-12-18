from collections import Counter
from dataclasses import dataclass, field

from gerbil.contig import Contig


@dataclass
class Pseudohaplotype:
    """Represents a pseudohaplotype composed of individual contig objects"""

    contig_list: list[Contig]
    busco_list: list[str]

    theoretical_busco_maximum: int = field(
        repr=False, compare=False
    )  # derived from busco tsv parsing

    single_copy_score: float = 0  # minimum is 0, maximum is 1
    multi_copy_score: float = 0  # minimum is 0, maximum is 1

    def __post_init__(self) -> None:
        if not isinstance(self.theoretical_busco_maximum, int):
            raise TypeError("Theoretical maximum busco number must be an integer.")
        if self.theoretical_busco_maximum <= 0:
            raise ValueError(
                "Theoretical maximum busco number cannot be negative or 0."
            )

    def populate_busco_list(self):
        """Populate busco list from the existing contig list in the pseudohaplotype"""
        self.busco_list.clear()
        for contig in self.contig_list:
            for busco in set(contig.busco_list):
                self.busco_list.append(busco)

    def simulate_scores(self, contig: Contig) -> tuple[float, float]:
        """
        This function will return the scores IF the proposed contig 'contig' were to be
        added to the pseudohaplotype.
        """
        updated_busco_list = self.busco_list + list(set(contig.busco_list))

        counts = Counter(updated_busco_list)
        single_copy_count = 0
        multi_copy_count = 0

        for count in counts.values():
            if count == 1:
                single_copy_count += 1
            elif count > 1:
                multi_copy_count += 1

        updated_single_copy_score = single_copy_count / self.theoretical_busco_maximum
        updated_multi_copy_score = multi_copy_count / self.theoretical_busco_maximum

        return (updated_single_copy_score, updated_multi_copy_score)
