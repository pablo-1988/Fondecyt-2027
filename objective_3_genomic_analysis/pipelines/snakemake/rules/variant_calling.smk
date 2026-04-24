rule haplotype_caller:
    input:
        bam = "results/bam/{sample}.markdup.bam",
        ref = lambda wc: config["reference_genomes"][wc.sample.split("_")[1]],
    output:
        gvcf = "results/vcf/{sample}.g.vcf.gz",
    threads: config["threads"]["gatk"]
    shell:
        """
        gatk HaplotypeCaller \
            -R {input.ref} -I {input.bam} \
            -O {output.gvcf} -ERC GVCF \
            --native-pair-hmm-threads {threads}
        """


rule combine_gvcfs:
    input:
        gvcfs = expand("results/vcf/{sample}.g.vcf.gz", sample=config["samples"]),
        ref   = lambda wc: list(config["reference_genomes"].values())[0],
    output:
        combined = "results/vcf/combined.g.vcf.gz",
    params:
        gvcf_args = lambda wc, input: " ".join(f"-V {g}" for g in input.gvcfs)
    shell:
        "gatk CombineGVCFs -R {input.ref} {params.gvcf_args} -O {output.combined}"


rule genotype_gvcfs:
    input:
        combined = "results/vcf/combined.g.vcf.gz",
        ref      = lambda wc: list(config["reference_genomes"].values())[0],
    output:
        vcf = "results/vcf/joint_genotyped.vcf.gz",
    shell:
        "gatk GenotypeGVCFs -R {input.ref} -V {input.combined} -O {output.vcf}"


rule vqsr_snps:
    input:
        vcf = "results/vcf/joint_genotyped.vcf.gz",
        ref = lambda wc: list(config["reference_genomes"].values())[0],
    output:
        recal  = "results/vcf/snp_recal.vcf",
        tranch = "results/vcf/snp_tranches.txt",
        rscript = "results/vcf/snp_plots.R",
    params:
        ts = config["gatk"]["snp_truth_sensitivity"]
    shell:
        """
        gatk VariantRecalibrator \
            -R {input.ref} -V {input.vcf} \
            -mode SNP \
            --truth-sensitivity-filter-level {params.ts} \
            -O {output.recal} \
            --tranches-file {output.tranch} \
            --rscript-file {output.rscript}
        """


rule apply_vqsr:
    input:
        vcf    = "results/vcf/joint_genotyped.vcf.gz",
        recal  = "results/vcf/snp_recal.vcf",
        tranch = "results/vcf/snp_tranches.txt",
        ref    = lambda wc: list(config["reference_genomes"].values())[0],
    output:
        vcf = "results/vcf/filtered.vqsr.vcf.gz",
    params:
        ts = config["gatk"]["snp_truth_sensitivity"]
    shell:
        """
        gatk ApplyVQSR \
            -R {input.ref} -V {input.vcf} \
            -O {output.vcf} \
            --recal-file {input.recal} \
            --tranches-file {input.tranch} \
            --truth-sensitivity-filter-level {params.ts} \
            -mode SNP
        """
