from collections.abc import Mapping
from typing import Any
import csv
from pathlib import Path


def validate_samplesheet(fname: str) -> Any:

    samplesheet = Path(fname)

    if not samplesheet.exists():
        raise FileNotFoundError(samplesheet)

    with open(samplesheet, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        samples = list(reader)

    required = {"sample", "read"}

    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Missing required columns")

    sample_names = [s["sample"] for s in samples]

    if len(sample_names) != len(set(sample_names)):
        raise ValueError("Duplicate sample names")

    for sample in samples:

        read = sample["read"]

        if not read:
            raise ValueError("Missing read")

    return samples
