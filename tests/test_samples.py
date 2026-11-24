import pytest

from scripts.sample_sheet import validate_samplesheet


def test_valid_samplesheet(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tplatform\tread1\tread2\n"
        "S01\tONT\tS01.fastq.gz\t\n"
        "S02\tMiSeq\tS02_R1.fastq.gz\tS02_R2.fastq.gz\n"
    )

    samples = validate_samplesheet(sample_file)

    assert len(samples) == 2


def test_invalid_platform(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tplatform\tread1\tread2\n"
        "S01\tINVALID\tS01.fastq.gz\t\n"
    )

    with pytest.raises(ValueError):
        validate_samplesheet(sample_file)


def test_miseq_requires_two_reads(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tplatform\tread1\tread2\n"
        "S01\tMiSeq\tS01_R1.fastq.gz\t\n"
    )

    with pytest.raises(ValueError):
        validate_samplesheet(sample_file)

def test_ont_should_have_one_read(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tplatform\tread1\tread2\n"
        "S01\tONT\tS01.fastq.gz\tS01_R2.fastq.gz\n"
    )

    with pytest.raises(ValueError):
        validate_samplesheet(sample_file)

def test_duplicate_sample_names(tmp_path):

    sample_file = tmp_path / "samples.tsv"

    sample_file.write_text(
        "sample\tplatform\tread1\tread2\n"
        "S01\tONT\tS01.fastq.gz\t\n"
        "S01\tMiSeq\tS01_R1.fastq.gz\tS01_R2.fastq.gz\n"
    )

    with pytest.raises(ValueError):
        validate_samplesheet(sample_file)
