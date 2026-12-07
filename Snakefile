"""
steps:
    - Quality check with FastQC
    - Quality control/filter with Fastp
    - Run TSSV on reads
    - Multiqc

"""
include:"common.smk"


rule all:
    input:
        expand("results/{sample}/TSSV", sample=samples),
        expand("results/{sample}/fastqc/{sample}_fastqc/summary.txt", sample=samples),
        expand("results/{sample}/sequali/{sample}.json", sample=samples),
        "results/multiqc_report.html",
        get_plot_outputs,


rule fastqc:
    input:
        R=lambda wildcards: get_sample_input(wildcards),
    output:
        summary="results/{sample}/fastqc/{sample}_fastqc/summary.txt"

    log:
        stdout="logs/{sample}/fastqc.out",
        stderr="logs/{sample}/fastqc.err"

    threads: 2

    container:
        containers['fastqc']

    shell:
        """
        fastqc {input.R} --outdir=results/{wildcards.sample}/fastqc >> {log.stdout} 2>> {log.stderr}
        unzip -p \
            results/{wildcards.sample}/fastqc/{wildcards.sample}_fastqc.zip \
            {wildcards.sample}_fastqc/summary.txt \
            > {output.summary}
        """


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

checkpoint run_TSSV:
    input:
        R="results/{sample}/{sample}_filtered.fastq",
        lib=config.get("tssv_lib", "workflow/lib/HTT_lib.tsv")
    output:
        tssv="results/{sample}/{sample}_summary.json",
        tssv_dir=directory("results/{sample}/TSSV"),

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


# Sort each marker discovered after the TSSV checkpoint.
rule sort_tssv_outputs:
    input:
        lambda wildcards: checkpoints.run_TSSV.get(sample=wildcards.sample).output.tssv_dir
    output:
        units="results/{sample}/plots/{marker}/{marker}_repeat_units.tsv",
        structures="results/{sample}/plots/{marker}/{marker}_top_structures.tsv"
    params:
        plots_dir="results/{sample}/plots"

    log:
        stdout="logs/{sample}/{marker}_sort_tssv_outputs.out",
        stderr="logs/{sample}/{marker}_sort_tssv_outputs.err"

    shell:
        """
        python scripts/sort_tssv_outputs.py {input:q} {params.plots_dir:q} \
            --marker {wildcards.marker:q} > {log.stdout:q} 2> {log.stderr:q}
        """


rule plot_tssv_outputs:
    input:
        units="results/{sample}/plots/{marker}/{marker}_repeat_units.tsv",
        structures="results/{sample}/plots/{marker}/{marker}_top_structures.tsv"
    output:
        units="results/{sample}/plots/{marker}/{marker}_repeat_units.png",
        structures="results/{sample}/plots/{marker}/{marker}_top_structures.png",
        breaks="results/{sample}/plots/{marker}/{marker}_top_structures_breaks.png"

    log:
        stdout="logs/{sample}/{marker}_plot_tssv_outputs.out",
        stderr="logs/{sample}/{marker}_plot_tssv_outputs.err"

    container:
        containers['r']

    shell:
        """
        Rscript scripts/plot_units_distribution.R {input.units} > {log.stdout} 2> {log.stderr}
        Rscript scripts/plot_top_structures.R {input.structures} >> {log.stdout} 2>> {log.stderr}
        Rscript scripts/plot_breaks.R {input.structures} >> {log.stdout} 2>> {log.stderr}
        """


rule multiqc:
    #placeholder for MultiQC rule
    input:
        expand("results/{sample}/sequali/{sample}.json", sample=samples.index),
        expand("results/{sample}/{sample}_fastp.json", sample=samples.index),
        expand("results/{sample}/TSSV", sample=samples.index),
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
