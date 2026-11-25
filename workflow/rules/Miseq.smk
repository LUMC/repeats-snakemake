"""
Rule for running FastQC on MiSeq reads.
step:
    - Quality check with FastQC
    - Quality control with Fastp
    - Run TSSV on unmerged reads

"""


rule miseq_fastqc:

    input:
        r1=lambda wc: MISEQ_READS[wc.sample]["read1"],
        r2=lambda wc: MISEQ_READS[wc.sample]["read2"]

    output:
        r1_html="results/{sample}/MiSeq/{sample}_R1_fastqc.html",
        r1_zip="results/{sample}/MiSeq/{sample}_R1_fastqc.zip",
        r2_html="results/{sample}/MiSeq/{sample}_R2_fastqc.html",
        r2_zip="results/{sample}/MiSeq/{sample}_R2_fastqc.zip"

    log:
        stdout="logs/{sample}_miseq_fastqc.out",
        stderr="logs/{sample}_miseq_fastqc.err"

    threads: 2

    conda:
        "workflow/envs/miseq.yaml"

    shell:
        """
        mkdir -p results/{wildcards.sample}/MiSeq

        fastqc \
            --threads {threads} \
            --outdir results/{wildcards.sample}/MiSeq \
            {input.r1} {input.r2} \
            > {log.stdout} 2> {log.stderr}
        """


rule miseq_filter:

    input:
        r1=lambda wc: MISEQ_READS[wc.sample]["read1"],
        r2=lambda wc: MISEQ_READS[wc.sample]["read2"]

    output:
        r1="results/{sample}/MiSeq/{sample}_R1_filtered.fastq.gz",
        r2="results/{sample}/MiSeq/{sample}_R2_filtered.fastq.gz",
        html="results/{sample}/MiSeq/{sample}_fastp.html",
        json="results/{sample}/MiSeq/{sample}_fastp.json"

    log:
        stdout="logs/{wildcards.sample}/{wildcards.sample}_miseq_fastp.out",
        stderr="logs/{wildcards.sample}/{wildcards.sample}_miseq_fastp.err"

    threads: 4

    conda:
        "workflow/envs/miseq.yaml"

    params:
        quality=config["miseq"]["filtering"]["quality_threshold"],
        min_length=config["miseq"]["filtering"]["minimum_length"]

    shell:
        """
        mkdir -p results/{wildcards.sample}/MiSeq
        mkdir -p logs/{wildcards.sample}

        fastp \
            --in1 {input.r1} \
            --in2 {input.r2} \
            --out1 {output.r1} \
            --out2 {output.r2} \
            --qualified_quality_phred {params.quality} \
            --unqualified_percent_limit 40 \
            --length_required {params.min_length} \
            --disable_adapter_trimming \
            --thread {threads} \
            --html {output.html} \
            --json {output.json} \
            > {log.stdout} 2> {log.stderr}
        """


rule run_TSSV:
    input:
        r1="results/{sample}/MiSeq/{sample}_R1_filtered.fastq.gz",
        r2="results/{sample}/MiSeq/{sample}_R2_filtered.fastq.gz",
        lib="workflow/HTT_lib.tsv"
    output:
        tssv="results/{sample}/MiSeq/{sample}_tssv_results.txt",
        r1="results/{sample}/MiSeq/TSSV/R1/R1_filtered.json",
        r2="results/{sample}/MiSeq/TSSV/R2/R2_filtered.json"

    log:
        stdout="logs/{wildcards.sample}/{wildcards.sample}_miseq_tssv.out",
        stderr="logs/{wildcards.sample}/{wildcards.sample}_miseq_tssv.err"

    threads: 4

    shell:
        """
        mkdir -p logs/{wildcards.sample}
        mkdir -p results/{wildcards.sample}/MiSeq/TSSV/R1
        mkdir -p results/{wildcards.sample}/MiSeq/TSSV/R2

        tssv "${input.r1}" "${input.lib}" -j -d "results/{wildcards.sample}/MiSeq/TSSV/R1/ > {log.stdout} 2> {log.stderr}"
        tssv "${input.r2}" "${input.lib}" -j -d "results/{wildcards.sample}/MiSeq/TSSV/R2/ > {log.stdout} 2> {log.stderr}"

        """


rule merge_knownalleles:

    input:
        tssv_dir="results/{sample}/MiSeq/TSSV"

    output:
        merged="results/{sample}/MiSeq/{sample}_merged_knownalleles.csv"

    log:
        stdout="logs/{wildcards.sample}/{wildcards.sample}_merge_knownalleles.out",
        stderr="logs/{wildcards.sample}/{wildcards.sample}_merge_knownalleles.err"

    shell:
        """
        python workflow/tssv/merge_tssv.py {input.tssv_dir} {output.merged} > {log.stdout} 2> {log.stderr}
        """