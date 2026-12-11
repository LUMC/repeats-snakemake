import re


class Motif:
    def __init__(self, sequence: str, repeats: int = 1) -> None:
        self.seq = sequence
        self.repeats = repeats

    def __str__(self) -> str:
        return f"{self.seq}"

    def segment(self) -> str:
        return f"{str(self)}({self.repeats})"

    def __len__(self) -> int:
        return len(self.seq)*self.repeats


class Allele(list[Motif]):
    def __init__(self, motifs: list[Motif]):
        super().__init__(motifs)

    def __str__(self) -> str:
        return "".join(motif.segment() for motif in self)

"""
def repeat_units(allele: str, motif: Motif) -> int:
    # Get the sum of the repeated units for one sequence
    pass


def motif_positions(allele: str, motif: Motif) -> list[tuple[int, int]]:
    # Return a list of start and end positions for each occurrence of the motif
    pass


def get_new_motifs(seq: str) -> list[Motif]:
    # Obtain new motifs from the sequence that are not part of known motifs, useful for plots
    pass
"""


def known_motifs(seq: str, motif: Motif) -> list[tuple[tuple[int, int], int]]:
    matched_motifs = []
    for match in re.finditer(rf"({str(motif)})+", seq):
        repeats = len(match.group()) // len(str(motif))
        matched_motifs.append(((match.start(), match.end()), repeats))

    return matched_motifs


def new_motifs(seq: str) -> list[tuple[int, Motif]]:
    matched_motifs = []
    for match in re.finditer(r"[^-]+", seq):
        matched_motifs.append((match.start(), Motif(match.group(), 1)))

    return matched_motifs


def parse_allele(sequence: str, motifs: list[Motif]) -> Allele:
    seq = sequence
    indexed_motifs: list[tuple[int, Motif]] = []

    # Process known motifs
    for motif in motifs:
        for (start, end), repeats in known_motifs(seq, motif):
            seq = seq[:start] + "-" * (end - start) + seq[end:]
            indexed_motifs.append((start, Motif(str(motif), repeats)))

    # Process unspecified motifs
    indexed_motifs.extend(new_motifs(seq))

    # Sort by start position
    indexed_motifs.sort(key=lambda x: x[0])
    parsed = [motif for _, motif in indexed_motifs]
    return Allele(parsed)
