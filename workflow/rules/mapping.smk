import os

# Determine FASTQ prefix based on whether trimming is enabled
if not config.get("skip_trimming", False):
    R1_INPUT = lambda wildcards: "01cleandata/" + wildcards.sample + "_R1.clean.fq.gz"
    R2_INPUT = lambda wildcards: "01cleandata/" + wildcards.sample + "_R2.clean.fq.gz"
else:
    R1_INPUT = lambda wildcards: "../data/rawdata/" + RAW_R1[wildcards.sample]
    R2_INPUT = lambda wildcards: "../data/rawdata/" + RAW_R2[wildcards.sample]


rule bowtie2_align:
    input:
        r1=R1_INPUT,
        r2=R2_INPUT,
        idx=rules.build_bowtie2_index.output.idx,
    output:
        bam=protected("03aligned/{sample}.bowtie.high_quality_sorted.bam"),
        log="03aligned/{sample}.bowtie2.log"
    threads: config["bowtie2"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 03aligned
        bowtie2 -p {threads} -x ../data/ref/bowtie2/genome \
            -1 {input.r1} -2 {input.r2} 2>{output.log} \
            | samtools view -@ {threads} -q {config[bowtie2][mapq_min]} -bS - \
            | samtools sort -@ {threads} -o {output.bam} -
        """


rule index_aligned_bam:
    input:
        "03aligned/{sample}.bowtie.high_quality_sorted.bam"
    output:
        "03aligned/{sample}.bowtie.high_quality_sorted.bam.bai"
    threads: config["bowtie2"]["threads"]
    conda: "chipseq"
    shell:
        "samtools index -@ {threads} {input}"


rule alignment_sieve:
    input:
        bam="03aligned/{sample}.bowtie.high_quality_sorted.bam",
        bai="03aligned/{sample}.bowtie.high_quality_sorted.bam.bai",
    output:
        bam=temp("04dedup/{sample}_final.bam"),
        log="04dedup/{sample}_sieve_alignment.log"
    threads: config["alignment_sieve"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 04dedup
        alignmentSieve --numberOfProcessors {threads} --bam {input.bam} \
            --outFile {output.bam} \
            --filterMetrics {output.log} \
            --ignoreDuplicates \
            --minMappingQuality {config[alignment_sieve][min_mapping_quality]} \
            --samFlagExclude {config[alignment_sieve][sam_flag_exclude]} \
            1>{output.log} 2>&1
        """


rule sort_dedup_bam:
    input:
        "04dedup/{sample}_final.bam"
    output:
        bam=protected("04dedup/{sample}_final_sorted.bam"),
        bai="04dedup/{sample}_final_sorted.bam.bai"
    threads: config["alignment_sieve"]["threads"]
    conda: "chipseq"
    shell:
        """
        samtools sort -@ {threads} -o {output.bam} {input}
        samtools index -@ {threads} {output.bam}
        """


if len(INPUT_SAMPLES) > 1:
    rule merge_input_bams:
        input:
            bams=expand("04dedup/{sample}_final_sorted.bam", sample=INPUT_SAMPLES),
        output:
            bam=protected("04dedup/INPUT_merged_final_sorted.bam"),
            bai="04dedup/INPUT_merged_final_sorted.bam.bai"
        threads: 5
        conda: "chipseq"
        shell:
            """
            samtools merge -f -@ {threads} {output.bam} {input.bams}
            samtools index -@ {threads} {output.bam}
            """
