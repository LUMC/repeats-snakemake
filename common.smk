containers = {
        'debian': 'docker://debian:latest',
        'tssv': 'docker://quay.io/biocontainers/tssv:1.2.1--py313hd978853_0',
        'sequali': 'docker://quay.io/biocontainers/sequali:1.0.2--py310h7c10099_1',
        'fastp': 'docker://biocontainers/fastp:v0.20.1_cv1',
        'seqkit': 'docker://quay.io/biocontainers/seqkit:2.14.0--hb192632_0 ',
        "multiqc": "docker://quay.io/biocontainers/multiqc:1.31--pyhdfd78af_0",
}

pepfile: config["pepfile"]


samples = pep.sample_table["sample_name"]

def get_sample_input(wildcards):
    return pep.sample_table.loc[wildcards.sample, "read"]
