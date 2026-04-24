# Structural variant calling from Oxford Nanopore reads using Sniffles2.
# ONT reads are basecalled externally with Dorado before entering this pipeline.

rule minimap2_ont:
    input:
        fastq = "data/raw/ont/{sample}_ont.fastq.gz",
        ref   = lambda wc: config["reference_genomes"][wc.sample.split("_")[1]],
    output:
        bam = "results/bam/ont/{sample}_ont.sorted.bam",
    threads: config["threads"]["bwa"]
    shell:
        """
        minimap2 -ax map-ont -t {threads} \
            -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ONT' \
            {input.ref} {input.fastq} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """


rule sniffles2:
    input:
        bam = "results/bam/ont/{sample}_ont.sorted.bam",
        ref = lambda wc: config["reference_genomes"][wc.sample.split("_")[1]],
    output:
        vcf  = "results/structural_variants/{sample}_sv.vcf.gz",
        snf  = "results/structural_variants/{sample}.snf",
    shell:
        """
        sniffles \
            --input {input.bam} \
            --reference {input.ref} \
            --vcf {output.vcf} \
            --snf {output.snf} \
            --minsvlen 50 \
            --mapq 20 \
            --threads 8
        """


rule sniffles2_population:
    input:
        snfs = expand("results/structural_variants/{sample}.snf", sample=config["samples"]),
    output:
        vcf = "results/structural_variants/population_sv.vcf.gz",
    params:
        snf_list = lambda wc, input: " ".join(input.snfs)
    shell:
        "sniffles --input {params.snf_list} --vcf {output.vcf}"
