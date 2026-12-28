# Repeat Tracts Analysis

A Snakemake workflow for analyzing tandem repeat tracts, allele length distributions, and repeat motif structures from sequencing reads (e.g., ONT, MiSeq) using [TSSV](https://github.com/jfjlaros/tssv).

## Overview

The pipeline supports any repeat locus or marker panel defined in a TSSV library file:

1. **Quality Check** — Generates FastQC quality reports for raw reads.
2. **Quality Filtering** — Filters reads by quality score.
3. **Repeat Tracts Calling** — Identifies known and new repeat alleles per marker.
4. **Allele Parsing** — Merges known and new alleles, decomposes new allele sequences into motif structures, and selects alleles for structure visualization.
5. **Visualization** — Generates plots per marker for repeat length disctribution and selected alleles structures.
6. **PDF Report** — Produce a PDF report per sample using Typst.
7. **MultiQC report** — Includes FastQC, fastp summaries for all samples in configuration.

## Installation
The dependencies required for running the pipeline are listed in the provided `environment.yml` file. To use it, first make sure that you have [Conda](https://www.anaconda.com/docs/getting-started/concepts/anaconda-or-miniconda) installed on your system. Then, set up a Conda virtual environment and activate it:

```bash
conda env create -f environment.yml
conda activate repeat-snakemake
```
Additionally, [singularity](https://docs.sylabs.io/guides/3.0/user-guide/installation.html) version 3 or greater should be installed on the system.

## Configuration

### Sample Sheet (`config/samples.tsv`)

Tab-separated tsv file with `sample_name` and `read` columns:

```tsv
sample_name	read
sample_01	data/sample_01.fastq.gz
```

### Pipeline Config (`config/config.yaml`)

- `pepfile`: Path to the sample sheet.
- `tssv_lib`: Path to the TSSV library `.tsv` file defining markers, flanking regions, and repeat motifs.

> **Caution:**  Motif order in the TSSV library matters: when decomposing a new allele, motifs are matched in listed order, so the first motif has the highest priority.


## Running the Workflow


```bash
# Dry run
snakemake --dry-run --configfile config/config.yaml

# Execute with Apptainer/Singularity containers
snakemake \
    --cores 4 \
    --snakefile Snakefile \
    --use-apptainer \
    --configfile config/config.yaml

```

## Testing

```bash
pytest
```