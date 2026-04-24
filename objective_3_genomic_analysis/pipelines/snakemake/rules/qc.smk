rule fastqc:
    input:
        r1 = "data/raw/{sample}_R1.fastq.gz",
        r2 = "data/raw/{sample}_R2.fastq.gz",
    output:
        html_r1 = "results/qc/{sample}_R1_fastqc.html",
        html_r2 = "results/qc/{sample}_R2_fastqc.html",
        zip_r1  = "results/qc/{sample}_R1_fastqc.zip",
        zip_r2  = "results/qc/{sample}_R2_fastqc.zip",
    threads: config["threads"]["fastqc"]
    shell:
        "fastqc --threads {threads} --outdir results/qc/ {input.r1} {input.r2}"


rule trimmomatic:
    input:
        r1 = "data/raw/{sample}_R1.fastq.gz",
        r2 = "data/raw/{sample}_R2.fastq.gz",
    output:
        r1_paired   = "data/processed/trimmed/{sample}_R1_paired.fastq.gz",
        r1_unpaired = "data/processed/trimmed/{sample}_R1_unpaired.fastq.gz",
        r2_paired   = "data/processed/trimmed/{sample}_R2_paired.fastq.gz",
        r2_unpaired = "data/processed/trimmed/{sample}_R2_unpaired.fastq.gz",
    threads: config["threads"]["trimmomatic"]
    params:
        adapters = config["adapters"]
    shell:
        """
        trimmomatic PE -threads {threads} \
            {input.r1} {input.r2} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            ILLUMINACLIP:{params.adapters}:2:30:10:8:true \
            LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
        """


rule multiqc:
    input:
        expand("results/qc/{sample}_R1_fastqc.zip", sample=config["samples"]),
        expand("results/bam/{sample}.markdup.bam.flagstat", sample=config["samples"]),
    output:
        "results/multiqc/multiqc_report.html"
    shell:
        "multiqc results/qc/ results/bam/ -o results/multiqc/"
