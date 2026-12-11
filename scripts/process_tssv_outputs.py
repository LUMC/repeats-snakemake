"""
A script to extract TSSV results into plots input.
"""

import argparse
from collections.abc import Iterator
import os
import pandas as pd
import re
from parse_newalleles import Motif, parse_allele


PATTERN = r"(?P<motif>[A-Z]+)\((?P<count>\d+)\)"
TOP_N =10


def parse_knownalleles(known_allele: str) -> list[tuple[str, int]]:
    matches = re.findall(PATTERN, known_allele)
    parsed_allele = []
    for motif, units in matches:
        parsed_allele.append((motif, int(units)))
    return parsed_allele


def extract_repeat_units(marker_df: pd.DataFrame) -> pd.DataFrame:
    results = []
    for allele, reads, allele_type in marker_df[["allele", "total", "allele_type"]].itertuples(index=False, name=None):
        parsed_allele = parse_knownalleles(allele)
        repeat_units = sum(units for motif, units in parsed_allele)

        results.append({
            "allele": allele,
            "repeat_units": int(repeat_units),
            "reads": reads,
            "allele_type": allele_type,
        })

    return (pd.DataFrame(results, columns=["allele", "repeat_units", "reads", "allele_type"]))



def write_output(df: pd.DataFrame, output_path: str) -> None:
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    df.to_csv(output_path, sep="\t", index=False)



def process_tssv(input_folder: str, output_folder: str, marker: str, motifs: list[Motif]) -> None:
    # Read knwonalleles and newalleles
    known_alleles = pd.read_csv(
        os.path.join(input_folder, "knownalleles.csv"), sep="\t"
    ).dropna(subset=["allele", "total"])

    new_alleles = pd.read_csv(
        os.path.join(input_folder, "newalleles.csv"), sep="\t"
    ).dropna(subset=["allele", "total"])

    parsed_alleles = []
    for allele, sequence in new_alleles[["allele", "allele"]].itertuples(index=False, name=None):
        parsed_alleles.append((str(parse_allele(sequence, motifs))))
    new_alleles["allele"] = parsed_alleles



    # Merge knownalleles and newalleles and sort by total, add a column for allele type
    known_alleles["allele_type"] = "known"
    new_alleles["allele_type"] = "new"
    merged_alleles = pd.concat([known_alleles, new_alleles], ignore_index=True)
    merged_alleles = merged_alleles.sort_values(by="total", ascending=False)

    # Save merged alleles to output folder
    output_path = os.path.join(output_folder, "merged_alleles.tsv")
    write_output(merged_alleles, output_path)

    # process repeat_units
    marker_df = merged_alleles[merged_alleles["name"] == marker]
    os.makedirs(os.path.join(output_folder, marker), exist_ok=True)
    repeat_units_df = extract_repeat_units(marker_df)

    write_output(
        repeat_units_df,
        os.path.join(output_folder, marker, "repeat_units.tsv"))

    # process top_structures
    top_structures_df = repeat_units_df.head(TOP_N)
    write_output(
        top_structures_df,
        os.path.join(output_folder, marker, f"top_structures.tsv"))

        # process breaks in top structures




def motifs_and_markers(lib_path: str) -> Iterator[tuple[str, list[Motif]]]:
    with open(lib_path, "r") as f:
        for line in f:
            library_line = line.strip().split("\t")
            marker = library_line[0]

            if len(library_line) > 4:
                motif_parts = library_line[3:]
                motif_parts = motif_parts[0].split(" ")
                motifs: list[str] = []
                for motif in motif_parts:
                    if motif.isalpha() and motif not in motifs:
                        motifs.append(motif)
                yield marker, [Motif(m) for m in motifs]
            else:
                yield marker, []


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Manipulate TSSV outputs into a .tsv file for R plots")
    parser.add_argument("lib", help="TSSV library path")
    parser.add_argument("input_folder", help="Input TSSV results folder")
    parser.add_argument("output_folder", help="Output TSV file")
    args = parser.parse_args()

    for marker, motifs_by_markers in motifs_and_markers(args.lib):
        process_tssv(args.input_folder, args.output_folder, marker, motifs_by_markers)
