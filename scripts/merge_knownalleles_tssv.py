"""
A python script to merge results from TSSV
"""

import argparse
import os
import pandas as pd

def validate_tssv_results(dir_path):
    if not os.path.isdir(dir_path):
        raise ValueError(f"Input directory '{dir_path}' does not exist")
    tssv_results = os.path.join(dir_path, "knownalleles.csv")
    if not os.path.isfile(tssv_results):
        raise ValueError(f"Input directory '{dir_path}' does not contain 'knownalleles.csv'")
    return tssv_results


def check_inputs(input_dir):
    if not os.path.isdir(input_dir):
        raise ValueError(f"Input directory '{input_dir}' does not exist")


def merge_tssv_reverse_forward(forward, reverse):
    print(f"Merging forward: {forward} and reverse: {reverse}")
    # read csv with header
    df_forward = pd.read_csv(forward, sep="\t", header=0)
    df_reverse = pd.read_csv(reverse, sep="\t", header=0)
    print(f"Forward dataframe:\n{df_forward}")
    df_merged = pd.concat([df_forward, df_reverse]).groupby(["name","allele"]).sum().reset_index()
    return df_merged.sort_values(by=["total"], ascending=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge TSSV results")
    parser.add_argument("input_dir", help="Input directory containing TSSV results")
    parser.add_argument("output_file", nargs="?", default="merged_knownalleles.csv", help="Optional output file to save merged results")
    args = parser.parse_args()

    input_dir = args.input_dir
    output_file = args.output_file

    check_inputs(input_dir)
    for s in os.listdir(input_dir):
        s_dir = os.path.join(input_dir, s)
        if not os.path.isdir(s_dir):
            continue
        forward = validate_tssv_results(os.path.join(s_dir, "R1"))
        reverse = validate_tssv_results(os.path.join(s_dir, "R2"))
        merged = merge_tssv_reverse_forward(forward, reverse)
        os.makedirs(os.path.dirname(os.path.join(s_dir, output_file)), exist_ok=True)
        merged.to_csv(os.path.join(s_dir, output_file), index=False)