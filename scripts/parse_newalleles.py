from re import search, findall
import argparse
import os
import csv

TOP_N = 10


def describe(seq: str, motifs: list[str]) -> str:
    if not seq:
        return ''
    for motif in motifs:
        if match := search(f'({motif})+', seq):
            start, end = match.span()
            length = (end - start) // len(motif)
            return (
                describe(seq[:start], motifs) + f'{motif}({length})' +
                describe(seq[end:], motifs))
    return f'{seq}(1)'


def get_motifs(marker: str, lib_path: str) -> list[str]:
    with open(lib_path, "r") as f:
        for line in f:
            library_line = line.strip().split("\t")
            print(library_line[0], len(library_line))
            if library_line[0] == marker and len(library_line) > 3:
                motif_parts = library_line[3:]
                motif_parts = motif_parts[0].split(" ")
                motifs = []
                for motif in motif_parts:
                    if motif.isalpha() and motif not in motifs:
                        motifs.append(motif)
                return motifs
        return []


def units_sum(allele: str) -> int:
    pattern = r"(?P<motif>[A-Z]+)\((?P<count>\d+)\)"

    matches = findall(pattern, allele)
    total = 0
    for _, count in matches:
        total += int(count)
    return total



def write_units_table(merged_alleles: list[tuple[str, str, str]], output_folder: str) -> None:
    output_path = os.path.join(output_folder, "units_distribution.tsv")
    with open(output_path, "w", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["reads", "repeat_units", "allele_type"])
        for allele, reads, allele_type in merged_alleles:
            repeat_units = units_sum(allele)
            if int(reads) > 1:
                writer.writerow([reads, repeat_units, allele_type])


def write_top_structures_table(top_n_alleles: list[tuple[str, str, str]], output_folder: str) -> None:
    output_path = os.path.join(output_folder, "top_structures.tsv")

    with open(output_path, "w", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["allele", "reads", "allele_type"])
        for allele, reads, allele_type in top_n_alleles:
            writer.writerow([allele, reads, allele_type])


def write_breaks_table(top_n_alleles: list[tuple[str, str, str]], motifs: list[str], output_folder: str) -> None:
    output_path = os.path.join(output_folder, "breaks_in_top_structures.tsv")
    with open(output_path, "w", newline="") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["allele", "known_motifs"])
        for allele, _, _ in top_n_alleles:
            #join strings in motifs with commas
            motifs_str = ",".join(m for m in motifs)
            writer.writerow([allele, motifs_str])


def parse_alleles(knownalleles_csv: str, newalleles_csv: str, lib_path: str, marker: str, output_folder: str) -> None:
    merged_alleles = []

    # process known alleles
    with open(knownalleles_csv, mode="r", newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        for row in reader:
            allele = row["allele"]
            reads = row["total"]
            if allele != "":
                merged_alleles.append((allele, reads, "known"))

    # Process new alleles
    motifs = get_motifs(marker, lib_path)
    with open(newalleles_csv, mode="r", newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        for row in reader:
            if row["allele"] != "":
                allele = describe(row["allele"], motifs)
                reads = row["total"]
                merged_alleles.append((allele, reads, "new"))

    # write units distribution table
    write_units_table(merged_alleles, output_folder)

    sorted_alleles = sorted(merged_alleles, key=lambda x: int(x[1]), reverse=True)
    top_n_alleles = sorted_alleles[:TOP_N]

    # write top structures table
    write_top_structures_table(top_n_alleles, output_folder)

    # write top structures breaks table
    write_breaks_table(top_n_alleles, motifs, output_folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Parse TSSV outputs per marker into a .tsv file for plots")
    parser.add_argument("knownalleles_csv", help="Path to known alleles CSV file")
    parser.add_argument("newalleles_csv", help="Path to new alleles CSV file")
    parser.add_argument("lib_path", help="Path to library file")
    parser.add_argument("marker", help="Marker name")
    parser.add_argument("output_folder", help="Output directory")
    args = parser.parse_args()

    outputs = os.path.join(args.output_folder, args.marker)


    parse_alleles(args.knownalleles_csv, args.newalleles_csv, args.lib_path, args.marker, outputs)