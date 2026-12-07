"""
A script to extract TSSV results into plots input.
"""

import argparse
import os
import pandas as pd
import re
from collections import Counter


PATTERN = r"(?P<motif>[A-Z]+)\((?P<count>\d+)\)"
N_SELECTED =10


def write_header(output_path, header):
    with open(output_path, "w") as f:
        f.write("\t".join(header) + "\n")


def parse_knownalleles(known_allele):
    matches = re.findall(PATTERN, known_allele)
    parsed_allele = []
    for motif, units in matches:
        parsed_allele.append((motif, int(units)))
    return parsed_allele

def sort_repeat_units(input_folder, marker):
    marker_folder = os.path.join(input_folder, marker)

    # Load allele data
    known_alleles = pd.read_csv(
        os.path.join(marker_folder, "knownalleles.csv"), sep="\t"
    ).dropna(subset=["allele", "total"])

    new_alleles = pd.read_csv(
        os.path.join(marker_folder, "newalleles.csv"), sep="\t"
    ).dropna(subset=["allele", "total"])

    results = []
    motif_length = 1

    # Process known alleles
    for allele, reads in zip(known_alleles["allele"], known_alleles["total"]):
        parsed_allele = parse_knownalleles(allele)
        repeat_units = sum(units for _, units in parsed_allele)

        # Use the longest motif to determine the repeat units for new alleles
        if parsed_allele:
            motif_length = len(parsed_allele[-1][0])

        results.append({
            "repeat_units": round(repeat_units),
            "reads": reads,
            "allele_type": "known"
        })

    # Process new alleles
    for allele, reads in zip(new_alleles["allele"], new_alleles["total"]):
        repeat_units = round(len(allele) / motif_length) if motif_length else 0

        results.append({
            "repeat_units": repeat_units,
            "reads": reads,
            "allele_type": "new"
        })

    return (
        pd.DataFrame(results, columns=["repeat_units", "reads", "allele_type"])
        .sort_values(by="reads", ascending=False)
        .reset_index(drop=True)
    )



def sort_top_structures(input_folder, marker):
    """Extract top known allele structures and positions of all motifs"""
    file_path = os.path.join(input_folder, marker, "knownalleles.csv")

    try:
        alleles_df = pd.read_csv(file_path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame(
            columns=["units", "reads", "motif_counts"]
        )

    if alleles_df.empty:
        return pd.DataFrame(
            columns=["units", "reads", "motif_counts"]
        )

    alleles_df = alleles_df.dropna(subset=["allele", "total"])
    alleles_df["total"] = pd.to_numeric(
        alleles_df["total"], errors="coerce"
    ).fillna(0)

    top_alleles = alleles_df.nlargest(N_SELECTED, "total")

    results = []

    for allele, reads in top_alleles[
        ["allele", "total"]
    ].itertuples(index=False, name=None):

        parsed = list(parse_knownalleles(allele))

        if not parsed:
            continue

        # Aggregate repeat units per motif
        motif_counts = Counter()
        for motif, units in parsed:
            motif_counts[motif] += units

        # Identify dominant motif
        main_motif = max(motif_counts, key=motif_counts.get)

        # Find positions of non-dominant motifs
        motif_positions = {}
        cumulative_units = 0

        for motif, units in parsed:
            start = cumulative_units + 1
            cumulative_units += units

            if motif != main_motif:
                motif_positions.setdefault(
                    f"{motif}_positions", []
                ).extend(range(start, cumulative_units + 1))
            else:
                motif_positions[f"{motif}_positions"] = "A"

        # Build result
        result = {
            "units": cumulative_units,
            "reads": reads,
            "motif_counts": ";".join(
                f"{motif}:{count}"
                for motif, count in sorted(
                    motif_counts.items(),
                    key=lambda x: x[1],
                    reverse=True
                )
            )
        }

        result.update({
            motif: ";".join(map(str, positions))
            for motif, positions in motif_positions.items()
        })

        results.append(result)

    if not results:
        return pd.DataFrame(columns=["units", "reads", "motif_counts"])
    return pd.DataFrame(results).fillna("")


def write_output(df, output_path):
    df.to_csv(output_path, sep="\t", index=False)


def extract_markers(input_folder):
    # Markers are the subfolders eg, HTT, in results/TSSV/HTT
    markers = []
    for entry in os.listdir(input_folder):
        if os.path.isdir(os.path.join(input_folder, entry)):
            markers.append(entry)
    return markers


def sort_tssv(input_folder, output_folder):
    for marker in extract_markers(input_folder):
        output_marker_folder = os.path.join(output_folder, marker)
        os.makedirs(output_marker_folder, exist_ok=True)
        # sort TSSV results for repeat units by length
        repeat_units_df = sort_repeat_units(input_folder, marker)
        write_output(repeat_units_df, os.path.join(output_marker_folder, f"{marker}_repeat_units.tsv"))

        top_structures_df = sort_top_structures(input_folder, marker)
        write_output(top_structures_df, os.path.join(output_marker_folder, f"{marker}_top_structures.tsv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Manipulate TSSV outputs into a .tsv file for R plots")
    parser.add_argument("input_folder", help="Input TSSV results folder")
    parser.add_argument("output_folder", help="Output TSV file")
    args = parser.parse_args()

    sort_tssv(args.input_folder, args.output_folder)