containers = {
        'debian': 'docker://debian:latest',
        'tssv': 'docker://quay.io/biocontainers/tssv:1.2.1--py313hd978853_0',
        'sequali': 'docker://quay.io/biocontainers/sequali:1.0.2--py310h7c10099_1',
        'fastp': 'docker://quay.io/biocontainers/fastp:v0.20.1_cv1',
        'seqkit': 'docker://quay.io/biocontainers/seqkit:2.14.0--hb192632_0 ',
        "multiqc": "docker://quay.io/biocontainers/multiqc:1.31--pyhdfd78af_0",
}


# functions to parse peppy config files
import pandas as pd

# Example sample sheet with columns: sample_name, read
samples = (
    pd.read_csv(config["pepfile"], sep="\t")
    .set_index("sample", drop=False)
)

def get_sample_input(wildcards):
    row = samples.loc[wildcards.sample]
    return [row["read"]]



