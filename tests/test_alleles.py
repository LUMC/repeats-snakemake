import pytest
from scripts.parse_newalleles import Motif, parse_allele, Allele

alleles = [
    ("ATAT", [], "ATAT(1)"),
    ("ATAT", ["A"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["A", "C"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["A", "T"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["AT"], "AT(2)"),
    ("ATAT", ["A", "AT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["T", "AT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["C", "AT"], "AT(2)"),
    ("ATAT", ["A", "C", "AT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["A", "T", "AT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["A", "AT", "T"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["AT", "T"], "AT(2)"),
    ("ATAT", ["AT", "A"], "AT(2)"),
    ("ATAT", ["AT", "A"], "AT(2)"),
    ("ATAT", ["AT", "A"], "AT(2)"),
    ("ATAT", ["TA", "A"], "A(1)TA(1)T(1)"),
    ("ATAT", ["TA", "T"], "A(1)TA(1)T(1)"),
    ("ATAT", ["A", "TAT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["TAT", "A"], "A(1)TAT(1)"),
    ("ATAT", ["T", "ATA", "TAT"], "A(1)T(1)A(1)T(1)"),
    ("ATAT", ["T", "TAT", "ATA"], "A(1)T(1)A(1)T(1)"),
]

@pytest.mark.parametrize("sequence, motifs, expected", alleles)
def test_allele(sequence: str, motifs: list[str], expected: str) -> None:
    motif_objects = [Motif(m) for m in motifs]
    result = parse_allele(sequence, motif_objects)
    assert str(result) == expected
