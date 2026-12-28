import pytest
from scripts.parse_newalleles import describe, select_alleles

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
def test_describe(sequence: str, motifs: list[str], expected: str) -> None:
    result = describe(sequence, motifs)
    assert result == expected


SAMPLE_ALLELES: list[tuple[str, str, str]] = [
    ("C(10)", "50", "known"),
    ("A(8)", "30", "new"),
    ("T(6)", "20", "known"),
]


def test_select_alleles_default_top_n() -> None:
    twelve_alleles = [(f"A ({i})", str(100 - i), "known") for i in range(12)]
    result = select_alleles(twelve_alleles)
    assert len(result) == 10
    assert result == twelve_alleles[:10]


@pytest.mark.parametrize(
    "top_n, expected",
    [
        (2, SAMPLE_ALLELES[:2]),
        (0, []),
        (10, SAMPLE_ALLELES),
    ],
)
def test_select_alleles_top_n(
    top_n: int, expected: list[tuple[str, str, str]]
) -> None:
    assert select_alleles(SAMPLE_ALLELES, top_n=top_n) == expected


@pytest.mark.parametrize(
    "percentage, expected",
    [
        (25, SAMPLE_ALLELES[:1]),
        (50, SAMPLE_ALLELES[:1]),
        (75, SAMPLE_ALLELES[:2]),
        (95, SAMPLE_ALLELES),
        (100, SAMPLE_ALLELES),
    ],
)
def test_select_alleles_percentage(
    percentage: int, expected: list[tuple[str, str, str]]
) -> None:
    assert select_alleles(SAMPLE_ALLELES, percentage=percentage) == expected


def test_select_alleles_empty_and_zero_reads() -> None:
    assert select_alleles([], top_n=5) == []
    assert select_alleles([], percentage=10) == []
    assert select_alleles([("A(1)", "0", "known")], percentage=95) == []
