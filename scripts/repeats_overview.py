"""
A python script to manipulate TSSV outputs into a .tsv file for R plots

"""



import argparse
import json
import pandas as pd
import re
import os


header = [
    "allele_index", "repeat_units_by_length", "n_reads",
    "motif_counts", "motif_positions",
    "primary_motif", "primary_motif_count", "primary_motif_positions",
    "secondary_motif", "secondary_motif_count", "secondary_motif_positions",
    "repeat_structure"
]

def write_header(file):
    with open(file, "w") as f:
        f.write("\t".join(header) + "\n")


def write_body(file, marker_data):
    # Only consider known alleles for now
    knownalleles = marker_data.get("allele", {}).get("known", [])
    for allele_index, k_a in enumerate(knownalleles, start=1):
        parsed_allele_json = parse_allele(k_a)
        # Concatenenate parsed allele data to dataframe
        if parsed_allele_json is not None:
            parsed_allele_json["allele_index"] = allele_index
            df = pd.DataFrame([parsed_allele_json])
            df = df[header]
            df.to_csv(file, sep="\t", index=False, mode="a", header=False)


def parse_allele(allele_info):
    if allele_info.get("allele") is not None:
        allele = allele_info.get("allele")

        # Parse allele string in format: CAG(15)CAA(1)CAG(1)
        pattern = r"(?P<motif>[A-Z]+)\((?P<count>\d+)\)"
        matches = re.findall(pattern, allele)

        if not matches:
            return None

        # Build parsed data structure
        repeat_units = sum(int(count) for _, count in matches)
        motif_counts = {}
        motif_positions = {}
        position = 1

        for motif, count in matches:
            count = int(count)
            # Aggregate counts per motif
            if motif not in motif_counts:
                motif_counts[motif] = 0
                motif_positions[motif] = []
            motif_counts[motif] += count
            # Record positions for this motif
            for i in range(count):
                motif_positions[motif].append(position)
                position += 1

        # Determine primary motif (most common)
        primary_motif = max(motif_counts, key=motif_counts.get)
        primary_motif_count = motif_counts[primary_motif]

        # Determine secondary motif (second most common)
        secondary_motif = None
        secondary_motif_count = 0
        for motif, count in motif_counts.items():
            if motif != primary_motif and count > secondary_motif_count:
                secondary_motif = motif
                secondary_motif_count = count

        # Format for output
        motif_counts_str = ";".join([f"{m}:{c}" for m, c in motif_counts.items()])
        motif_positions_str = ";".join([f"{m}:{','.join(map(str, motif_positions[m]))}" for m in motif_counts.keys()])
        repeat_structure = "-".join([f"{motif}" for motif, count in matches for _ in range(int(count))])

        return {
            "repeat_units_by_length": repeat_units,
            "n_reads": allele_info.get("total"),
            "motif_counts": motif_counts_str,
            "motif_positions": motif_positions_str,
            "primary_motif": primary_motif,
            "primary_motif_count": primary_motif_count,
            "primary_motif_positions": ",".join(map(str, motif_positions[primary_motif])),
            "secondary_motif": secondary_motif,
            "secondary_motif_count": secondary_motif_count,
            "secondary_motif_positions": ",".join(map(str, motif_positions[secondary_motif])) if secondary_motif else "",
            "repeat_structure": repeat_structure
        }


def write_summary(file, marker_data):
    # Write header
    write_header(file)
    write_body(file, marker_data)


def get_overview(input_file, output_folder):
    with open(input_file, "r") as f:
        TSSV_data = json.load(f)

    marker_data = TSSV_data["marker"]
    for marker in marker_data.keys():
        output_file = os.path.join(output_folder, marker+".tsv")
        write_summary(output_file, marker_data[marker])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Manipulate TSSV outputs into a .tsv file for R plots")
    parser.add_argument("input", help="Input TSSV summary JSON file")
    parser.add_argument("output_folder", help="Output TSV file")
    args = parser.parse_args()
    get_overview(args.input, args.output_folder)
