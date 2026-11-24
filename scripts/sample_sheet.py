import csv
from pathlib import Path


def validate_samplesheet(samplesheet):

    samplesheet = Path(samplesheet)

    if not samplesheet.exists():
        raise FileNotFoundError(samplesheet)

    with open(samplesheet, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        samples = list(reader)

    required = {"sample", "platform", "read1", "read2"}

    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Missing required columns")

    sample_names = [s["sample"] for s in samples]

    if len(sample_names) != len(set(sample_names)):
        raise ValueError("Duplicate sample names")

    for sample in samples:

        platform = sample["platform"]
        read1 = sample["read1"]
        read2 = sample["read2"]

        if platform not in ["ONT", "MiSeq"]:
            raise ValueError(f"Invalid platform: {platform}")

        if not read1:
            raise ValueError("Missing read1")

        if platform == "ONT" and read2:
            raise ValueError("ONT should have one input FASTQ")

        if platform == "MiSeq" and not read2:
            raise ValueError("MiSeq datarequires R1 and R2 FASTQ files")

    return samples
