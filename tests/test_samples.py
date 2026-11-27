import pytest

from scripts.sample_sheet import validate_samplesheet


def test_valid_samplesheet(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tread\n"
        "S01\tS01.fastq.gz\n"
        "S02\tS02_R1.fastq.gz\n"
    )

    samples = validate_samplesheet(sample_file)

    assert len(samples) == 2


def test_duplicate_sample_names(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tread\n"
        "S01\tS01.fastq.gz\n"
        "S01\tS01_R1.fastq.gz\n"
    )

    with pytest.raises(ValueError):
        validate_samplesheet(sample_file)
