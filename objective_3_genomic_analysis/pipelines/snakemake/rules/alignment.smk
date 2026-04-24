rule bwa_index:
    input:
        ref = lambda wc: config["reference_genomes"][wc.species]
    output:
        touch("data/reference_genomes/{species}.indexed")
    shell:
        "bwa index {input.ref} && touch {output}"


rule bwa_mem:
    input:
        r1  = "data/processed/trimmed/{sample}_R1_paired.fastq.gz",
        r2  = "data/processed/trimmed/{sample}_R2_paired.fastq.gz",
        idx = lambda wc: f"data/reference_genomes/{wc.sample.split('_')[1]}.indexed",
        ref = lambda wc: config["reference_genomes"][wc.sample.split("_")[1]],
    output:
        bam = temp("results/bam/{sample}.sorted.bam"),
    threads: config["threads"]["bwa"]
    shell:
        """
        bwa mem -t {threads} -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ILLUMINA' \
            {input.ref} {input.r1} {input.r2} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """


rule mark_duplicates:
    input:
        bam = "results/bam/{sample}.sorted.bam",
    output:
        bam     = "results/bam/{sample}.markdup.bam",
        metrics = "results/bam/{sample}.markdup_metrics.txt",
    shell:
        """
        picard MarkDuplicates \
            I={input.bam} O={output.bam} M={output.metrics} \
            REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT
        samtools index {output.bam}
        """


rule flagstat:
    input:
        bam = "results/bam/{sample}.markdup.bam",
    output:
        "results/bam/{sample}.markdup.bam.flagstat",
    shell:
        "samtools flagstat {input.bam} > {output}"
