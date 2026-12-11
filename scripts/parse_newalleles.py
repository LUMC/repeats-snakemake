import re


class MOTIF:
    def __init__(self, motif: str, repeats: int = 1):
        self.motif = motif
        self.repeats = repeats

    def __str__(self):
        return f"{self.motif}"

    def segment(self):
        return f"{str(self)}({self.repeats})"

    def length(self):
        return len(self.motif)


class ALLELE(list):
    def __init__(self, motifs: list):
        super().__init__(motifs)

    def __str__(self):
        return "".join(motif.segment() for motif in self)


def known_motifs(seq, motif):
    results = []
    for match in re.finditer(rf"(?:{motif})+", seq):
        count = len(match.group()) // motif.length()
        results.append((match.start(), MOTIF(str(motif), count)))

    return results


def new_motifs(seq):
    matched_motifs = []
    for match in re.finditer(r"[^-]+", seq):
        matched_motifs.append((match.start(), MOTIF(match.group(), 1)))

    return matched_motifs


def parse_allele(sequence, motifs):

    seq = sequence
    indexed_motifs = []

    # Process known motifs
    for m in motifs:
        indexed_motifs.extend(known_motifs(seq, m))
        seq = seq.replace(str(m), "-" * (m.length() * m.repeats))

    # Process leftover
    indexed_motifs.extend(new_motifs(seq))

    # Sort by position
    indexed_motifs.sort(key=lambda x: x[0])

    parsed = [motif for _, motif in indexed_motifs]

    return ALLELE(parsed)



if __name__ == "__main__":

    sequence = "CCAGCAGTTTCAG"

    motifs = [
        MOTIF("CAG"),
        MOTIF("CC")
    ]

    allele = parse_allele(sequence, motifs)

    print(allele)

    # Access individual motifs
    for motif in allele:
        print(motif.motif, motif.repeats)