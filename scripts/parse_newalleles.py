import re


class Motif:
    def __init__(self, motif: str, repeats: int = 1) -> None:
        self.motif = motif
        self.repeats = repeats

    def __str__(self) -> str:
        return f"{self.motif}"

    def segment(self) -> str:
        return f"{str(self)}({self.repeats})"

    def __len__(self) -> int:
        return len(self.motif)


class Allele(list[Motif]):
    def __init__(self, motifs: list[Motif]):
        super().__init__(motifs)

    def __str__(self) -> str:
        return "".join(motif.segment() for motif in self)

    def find_motif(self, motif: Motif) -> list[int]:
        m_index = []
        for i, motif_in_allele in enumerate(self):
            if str(motif_in_allele) == str(motif):

                m_index.append(i)
        return m_index


def known_motifs(seq: str, motif: Motif) -> list[tuple[int, Motif]]:
    results = []
    for match in re.finditer(rf"({motif})+", seq):
        count = len(match.group()) // len(str(motif))
        results.append((match.start(), Motif(str(motif), count))) # MOTIF or count

    return results


def new_motifs(seq: str) -> list[tuple[int, Motif]]:
    matched_motifs = []
    for match in re.finditer(r"[^-]+", seq):
        matched_motifs.append((match.start(), Motif(match.group(), 1)))

    return matched_motifs


def parse_allele(sequence: str, motifs: list[Motif]) -> Allele:
    seq = sequence
    indexed_motifs = []

    # Process known motifs
    for motif in motifs:
        indexed_motifs.extend(known_motifs(seq, motif))
        seq = seq.replace(str(motif), "-" * (len(motif)))
    # Process unspecified motifs
    indexed_motifs.extend(new_motifs(seq))

    # Sort by position
    indexed_motifs.sort(key=lambda x: x[0])
    parsed = [motif for _, motif in indexed_motifs]
    return Allele(parsed)
