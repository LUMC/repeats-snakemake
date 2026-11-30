"""
steps:
    - Quality check with Sequali
    - Quality control/filter with Fastp
    - Run TSSV on reads
    - Multiqc

"""
include:"common.smk"


rule all:
    input:
        expand("results/{sample}/TSSV/knownalleles.csv", sample=samples.index),
        expand("results/{sample}/TSSV/summary.csv", sample=samples.index),
        expand("results/{sample}/sequali/{sample}.json", sample=samples.index),
        "results/multiqc_report.html"


rule sequali:
    input:
        R=lambda wildcards: get_sample_input(wildcards),
    output:
        html="results/{sample}/sequali/{sample}.html",
        json="results/{sample}/sequali/{sample}.json"

    threads: 2

    container:
        containers['sequali']

    log:
        stdout="logs/{sample}/sequali.log",
        stderr="logs/{sample}/sequali.err"

    shell:
        """
        sequali \
            --threads {threads} \
            --html {output.html} \
            --json {output.json} \
            {input.R} > {log.stdout} 2> {log.stderr}
        """


rule fastp:
    input:
        R=lambda wildcards: get_sample_input(wildcards),
    output:
        R="results/{sample}/{sample}_filtered.fastq",
        html="results/{sample}/{sample}_fastp.html",
        json="results/{sample}/{sample}_fastp.json"

    log:
        stdout="logs/{sample}/{sample}_fastp.out",
        stderr="logs/{sample}/{sample}_fastp.err"

    threads: 4

    container:
        containers['fastp']

    params:
        quality=config["quality_filtering"]["quality_threshold"],

    shell:
        """
        mkdir -p results/{wildcards.sample}
        mkdir -p logs/{wildcards.sample}

        fastp \
            --in1 {input.R} \
            --out1 {output.R} \
            --qualified_quality_phred {params.quality} \
            --disable_adapter_trimming \
            --thread {threads} \
            --html {output.html} \
            --json {output.json} \
            > {log.stdout} 2> {log.stderr}
        """

rule run_TSSV:
    input:
        R="results/{sample}/{sample}_filtered.fastq",
        lib=config.get("tssv_lib", "workflow/lib/HTT_lib.tsv")
    output:
        tssv="results/{sample}/{sample}_tssv_results.txt",
        alleles="results/{sample}/TSSV/knownalleles.csv",
        summary="results/{sample}/TSSV/summary.csv",
    params:
        output_dir="results/{sample}/TSSV"

    log:
        stdout="logs/{sample}/{sample}_tssv.out",
        stderr="logs/{sample}/{sample}_tssv.err"

    threads: 4

    container:
        containers['tssv']

    shell:
        """
        mkdir -p logs/{wildcards.sample}
        rm -rf results/{wildcards.sample}/TSSV

        tssv "{input.R}" "{input.lib}" -j -r "{output.tssv}" \
            -d "results/{wildcards.sample}/TSSV/" > {log.stdout} 2> {log.stderr}
        """

rule multiqc:
    #placeholder for MultiQC rule
    input:
        expand("results/{sample}/sequali/{sample}.json", sample=samples.index),
        expand("results/{sample}/{sample}_fastp.json", sample=samples.index),
        expand("results/{sample}/TSSV/knownalleles.csv", sample=samples.index),
        expand("results/{sample}/TSSV/summary.csv", sample=samples.index),
    output:
        html="results/multiqc_report.html"

    container:
        containers['multiqc']

    log:
        stdout="logs/multiqc.out",
        stderr="logs/multiqc.err"

    shell:
        """
        mkdir -p results
        mkdir -p logs
        rm -f results/multiqc_report*.html
        rm -rf results/multiqc_data*
        multiqc {input} -o results --force > {log.stdout} 2> {log.stderr}
        """