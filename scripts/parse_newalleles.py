import re


class MOTIF:
    def __init__(self, motif: str, repeats: int = 1) -> None:
        self.motif = motif
        self.repeats = repeats

    def __str__(self) -> str:
        return f"{self.motif}"

    def segment(self) -> str:
        return f"{str(self)}({self.repeats})"

    def length(self) -> int:
        return len(self.motif)


class ALLELE(list[MOTIF]):
    def __init__(self, motifs: list[MOTIF]):
        super().__init__(motifs)

    def __str__(self) -> str:
        return "".join(motif.segment() for motif in self)


def known_motifs(seq: str, motif: MOTIF) -> list[tuple[int, MOTIF]]:
    results = []
    for match in re.finditer(rf"(?:{motif})+", seq):
        count = len(match.group()) // motif.length()
        results.append((match.start(), MOTIF(str(motif), count)))

    return results


def new_motifs(seq: str) -> list[tuple[int, MOTIF]]:
    matched_motifs = []
    for match in re.finditer(r"[^-]+", seq):
        matched_motifs.append((match.start(), MOTIF(match.group(), 1)))

    return matched_motifs


def parse_allele(sequence: str, motifs: list[MOTIF]) -> ALLELE:
    seq = sequence
    indexed_motifs = []

    # Process known motifs
    for motif in motifs:
        indexed_motifs.extend(known_motifs(seq, motif))
        seq = seq.replace(str(motif), "-" * (motif.length() * motif.repeats))
    # Process unspecified motifs
    indexed_motifs.extend(new_motifs(seq))

    # Sort by position
    indexed_motifs.sort(key=lambda x: x[0])
    parsed = [motif for _, motif in indexed_motifs]
    return ALLELE(parsed)
