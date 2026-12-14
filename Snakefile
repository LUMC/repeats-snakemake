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
        expand("results/{sample}/{sample}_repeats.pdf", sample=samples),
        get_plot_outputs,
        "results/multiqc_report.html",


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
        fastqc {input.R} --outdir=results/{wildcards.sample}/fastqc \
            >> {log.stdout} 2>> {log.stderr}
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


rule parse_tssv_outputs:
    input:
        known=lambda wildcards: (
            f"{checkpoints.run_TSSV.get(sample=wildcards.sample).output.tssv_dir}"
            f"/{wildcards.marker}/knownalleles.csv"
        ),
        new=lambda wildcards: (
            f"{checkpoints.run_TSSV.get(sample=wildcards.sample).output.tssv_dir}"
            f"/{wildcards.marker}/newalleles.csv"
        ),
    output:
        units="results/{sample}/plots/{marker}/units_distribution.tsv",
        structures="results/{sample}/plots/{marker}/top_structures.tsv",
        breaks="results/{sample}/plots/{marker}/breaks_in_top_structures.tsv",
    params:
        plots_dir="results/{sample}/plots/",
        marker=lambda wildcards: wildcards.marker,
        tssv_lib=config.get("tssv_lib")
    log:
        stdout="logs/{sample}/{marker}_process_tssv_outputs.out",
        stderr="logs/{sample}/{marker}_process_tssv_outputs.err",
    shell:
        """
        python scripts/parse_newalleles.py \
            {input.known:q} \
            {input.new:q} \
            {params.tssv_lib} \
            {params.marker:q} \
            {params.plots_dir:q} \
            > {log.stdout:q} 2> {log.stderr:q}
        """


rule plot_tssv_outputs:
    input:
        units="results/{sample}/plots/{marker}/units_distribution.tsv",
        structures="results/{sample}/plots/{marker}/top_structures.tsv",
        breaks="results/{sample}/plots/{marker}/breaks_in_top_structures.tsv"
    output:
        units="results/{sample}/plots/{marker}/units_distribution.png",
        structures="results/{sample}/plots/{marker}/top_structures.png",
        breaks="results/{sample}/plots/{marker}/breaks_in_top_structures.png"

    log:
        stdout="logs/{sample}/{marker}_plot_tssv_outputs.out",
        stderr="logs/{sample}/{marker}_plot_tssv_outputs.err"

    container:
        containers['r']

    shell:
        """
        Rscript scripts/plot_units_distribution.R {input.units} {output.units} \
            > {log.stdout} 2> {log.stderr}
        Rscript scripts/plot_top_structures.R {input.structures} {output.structures} \
            >> {log.stdout} 2>> {log.stderr}
        Rscript scripts/plot_breaks.R {input.breaks} {output.breaks} \
            >> {log.stdout} 2>> {log.stderr}
        """


rule report:
    input:
        template="scripts/report.typ",
        qc_summary="results/{sample}/fastqc/{sample}_fastqc/summary.txt",
        units=lambda wildcards: expand(
            "results/{sample}/plots/{marker}/units_distribution.png",
            sample=wildcards.sample,
            marker=get_sample_markers(wildcards.sample),
        ),
        structures=lambda wildcards: expand(
            "results/{sample}/plots/{marker}/top_structures.png",
            sample=wildcards.sample,
            marker=get_sample_markers(wildcards.sample),
        ),
        breaks=lambda wildcards: expand(
            "results/{sample}/plots/{marker}/breaks_in_top_structures.png",
            sample=wildcards.sample,
            marker=get_sample_markers(wildcards.sample),
        ),
    output:
        pdf="results/{sample}/{sample}_repeats.pdf"
    params:
        markers=lambda wildcards: json.dumps(
            sorted(get_sample_markers(wildcards.sample), key=str.casefold)
        ),
    log:
        stdout="logs/{sample}/{sample}_report.out",
        stderr="logs/{sample}/{sample}_report.err"
    shell:
        """
        typst compile --root . \
            --input sample={wildcards.sample:q} \
            --input qc_summary={input.qc_summary:q} \
            --input markers={params.markers:q} \
            {input.template:q} {output.pdf:q} \
            > {log.stdout} 2> {log.stderr}
        """


rule multiqc:
    #placeholder for MultiQC rule
    input:
        expand("results/{sample}/sequali/{sample}.json", sample=samples.index),
        expand("results/{sample}/{sample}_fastp.json", sample=samples.index),
        expand("results/{sample}/TSSV/", sample=samples.index),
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
