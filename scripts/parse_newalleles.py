"""Parse TSSV allele outputs per marker into TSV tables for plotting."""

import argparse
import csv
import os
from re import findall, search


def describe(seq: str, motifs: list[str]) -> str:
    """Recursively describe a DNA sequence in terms of repeat motifs."""
    if not seq:
        return ""
    for motif in motifs:
        if match := search(f"({motif})+", seq):
            start, end = match.span()
            length = (end - start) // len(motif)
            return (
                describe(seq[:start], motifs)
                + f"{motif}({length})"
                + describe(seq[end:], motifs)
            )
    return f"{seq}(1)"


def get_motifs(marker: str, lib_path: str) -> list[str]:
    """Extract unique repeat motifs for a marker from a TSSV library."""
    # Lazy import so tests without tssv installed can import this module.
    from tssv.tssv import parse_library
    with open(lib_path, "r", encoding="utf-8") as f:
        library = parse_library(f, threshold=0)
    if marker not in library:
        return []
    pattern = library[marker]["reg_exp"].pattern
    raw_motifs = findall(r"\(([A-Za-z]+)\)\{\d+,\d+\}", pattern)
    return list(dict.fromkeys(raw_motifs))


def allele_length(allele: str, allele_type: str) -> int:
    """Calculate the repeat length (in base pairs) of a known or new allele."""
    if allele_type == "new":
        return len(allele)
    pattern = r"(?P<motif>[A-Z]+)\((?P<count>\d+)\)"
    return sum(
        len(motif) * int(count) for motif, count in findall(pattern, allele)
    )


def write_length_table(
    merged_alleles: list[tuple[str, str, str]], output_folder: str
) -> None:
    """Write read counts and allele lengths to a TSV table."""
    output_path = os.path.join(output_folder, "length_distribution.tsv")
    with open(output_path, "w", newline="", encoding="utf-8") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["reads", "length", "allele_type"])
        for allele, reads, allele_type in merged_alleles:
            repeat_units = allele_length(allele, allele_type)
            if int(reads) > 1:
                writer.writerow([reads, repeat_units, allele_type])


def write_top_structures_table(
    top_n_alleles: list[tuple[str, str, str]], output_folder: str
) -> None:
    """Write top allele structures and read counts to a TSV table."""
    output_path = os.path.join(output_folder, "top_structures.tsv")
    with open(output_path, "w", newline="", encoding="utf-8") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["allele", "reads", "allele_type"])
        for allele, reads, allele_type in top_n_alleles:
            writer.writerow([allele, reads, allele_type])


def write_breaks_table(
    top_n_alleles: list[tuple[str, str, str]],
    motifs: list[str],
    output_folder: str,
) -> None:
    """Write top alleles and known motifs to a TSV table."""
    output_path = os.path.join(output_folder, "breaks_in_top_structures.tsv")
    motifs_str = ",".join(motifs)
    with open(output_path, "w", newline="", encoding="utf-8") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["allele", "known_motifs"])
        for allele, _, _ in top_n_alleles:
            writer.writerow([allele, motifs_str])


def parse_alleles(
    knownalleles_csv: str,
    newalleles_csv: str,
    lib_path: str,
    marker: str,
    output_folder: str,
    top_n: int | None = None,
    percentage: int | None = None,
) -> None:
    """Parse new alleles and merge with known alleles per marker and write output TSV tables."""
    merged_alleles = []

    with open(knownalleles_csv, mode="r", newline="", encoding="utf-8") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            if row["allele"]:
                merged_alleles.append((row["allele"], row["total"], "known"))

    motifs = get_motifs(marker, lib_path)
    with open(newalleles_csv, mode="r", newline="", encoding="utf-8") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            if row["allele"]:
                merged_alleles.append(
                    (describe(row["allele"], motifs), row["total"], "new")
                )

    write_length_table(merged_alleles, output_folder)

    sorted_alleles = sorted(
        merged_alleles, key=lambda x: int(x[1]), reverse=True
    )
    top_alleles = select_alleles(
        sorted_alleles, top_n=top_n, percentage=percentage
    )
    write_top_structures_table(top_alleles, output_folder)
    write_breaks_table(top_alleles, motifs, output_folder)


def select_alleles(
    sorted_alleles: list[tuple[str, str, str]],
    top_n: int | None = None,
    percentage: int | None = None,
) -> list[tuple[str, str, str]]:
    """Select alleles by cumulative read percentage or top-N count."""
    if percentage is not None:
        total_reads = sum(int(reads) for _, reads, _ in sorted_alleles)
        if total_reads == 0:
            return []
        reads_sum = 0
        for i, allele in enumerate(sorted_alleles):
            reads_sum += int(allele[1])
            if (reads_sum / total_reads) * 100 >= percentage:
                return sorted_alleles[: i + 1]
        return []

    top_n = 10 if top_n is None else top_n
    return sorted_alleles[:top_n]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Parse TSSV outputs per marker into a .tsv file for plots"
    )
    parser.add_argument(
        "knownalleles_csv", help="Path to known alleles CSV file"
    )
    parser.add_argument("newalleles_csv", help="Path to new alleles CSV file")
    parser.add_argument("lib_path", help="Path to library file")
    parser.add_argument("marker", help="Marker name")
    parser.add_argument("output_folder", help="Output directory")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--top-n",
        type=int,
        default=None,
        help="Select top N alleles by read count",
    )
    group.add_argument(
        "--percentage",
        type=int,
        default=None,
        help="Select alleles with >= X%% of total reads",
    )
    args = parser.parse_args()

    outputs = os.path.join(args.output_folder, args.marker)
    parse_alleles(
        args.knownalleles_csv,
        args.newalleles_csv,
        args.lib_path,
        args.marker,
        outputs,
        top_n=args.top_n,
        percentage=args.percentage,
    )
