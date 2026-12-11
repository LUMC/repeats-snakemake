containers = {
        'debian': 'docker://debian:latest',
        'tssv': 'docker://quay.io/biocontainers/tssv:1.2.1--py313hd978853_0',
        'sequali': 'docker://quay.io/biocontainers/sequali:1.0.2--py310h7c10099_1',
        'fastqc': 'docker://biocontainers/fastqc:v0.11.9_cv8',
        'fastp': 'docker://biocontainers/fastp:v0.20.1_cv1',
        'seqkit': 'docker://quay.io/biocontainers/seqkit:2.14.0--hb192632_0 ',
        "multiqc": "docker://quay.io/biocontainers/multiqc:1.31--pyhdfd78af_0",
        "r": "docker://rocker/tidyverse:latest",
}

pepfile: config["pepfile"]


samples = pep.sample_table["sample_name"]

def get_sample_input(wildcards):
    return pep.sample_table.loc[wildcards.sample, "read"]



def get_plot_outputs(wildcards):
    """Plot targets for each marker produced by TSSV."""
    targets = []
    for sample in samples:
        tssv_dir = checkpoints.run_TSSV.get(sample=sample).output.tssv_dir
        # Scan TSSV output folder for markers
        markers = sorted(
            entry.name for entry in os.scandir(tssv_dir) if entry.is_dir()
        )
        targets += expand(
            "results/{sample}/plots/{marker}/{plot}.png",
            sample=sample,
            marker=markers,
            plot=["repeat_units", "top_structures", "top_structures_breaks"],
        )
    return targets

def get_processed_tssv_outputs(wildcards):
    targets = []
    for sample in samples:
        tssv_dir = checkpoints.run_TSSV.get(sample=sample).output.tssv_dir
        markers = sorted(
            entry.name for entry in os.scandir(tssv_dir) if entry.is_dir()
        )
        targets += expand(
            "results/{sample}/plots/{marker}/{tsv}.tsv",
            sample=sample,
            marker=markers,
            tsv=["repeat_units", "top_structures"],
        )
    return targets
