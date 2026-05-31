rule bam_coverage_bin50:
    input:
        bam="04dedup/{sample}_final_sorted.bam",
        bai="04dedup/{sample}_final_sorted.bam.bai",
    output:
        "05coverage/{sample}.bw"
    threads: config["bam_coverage"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 05coverage
        bamCoverage -p {threads} --binSize 50 \
            --normalizeUsing {config[bam_coverage][normalization]} \
            --effectiveGenomeSize {EFFECTIVE_GENOME_SIZE} \
            --outFileFormat bigwig \
            -b {input.bam} -o {output}
        """


rule bam_coverage_bin10:
    input:
        bam="04dedup/{sample}_final_sorted.bam",
        bai="04dedup/{sample}_final_sorted.bam.bai",
    output:
        "05coverage/{sample}_bin10.bw"
    threads: config["bam_coverage"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 05coverage
        bamCoverage -p {threads} --binSize 10 \
            --normalizeUsing {config[bam_coverage][normalization]} \
            --effectiveGenomeSize {EFFECTIVE_GENOME_SIZE} \
            --outFileFormat bigwig \
            -b {input.bam} -o {output}
        """


rule macs3_callpeak:
    input:
        treatment_bam="04dedup/{sample}_final_sorted.bam",
        control_bam=INPUT_CONTROL_BAM,
    output:
        narrowPeak="06peaks/macs3/{sample}_peaks.narrowPeak",
        summits="06peaks/macs3/{sample}_summits.bed",
        log="06peaks/macs3/{sample}_callpeak.log"
    threads: config["macs3"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 06peaks/macs3
        macs3 callpeak -t {input.treatment_bam} -c {input.control_bam} \
            --keep-dup {config[macs3][keep_dup]} \
            -n {wildcards.sample} \
            --outdir 06peaks/macs3 \
            --cutoff-analysis \
            -f {config[macs3][format]} \
            -g {EFFECTIVE_GENOME_SIZE} \
            -q {config[macs3][qvalue]} \
            1>{output.log} 2>&1
        """


rule filter_peaks:
    input:
        "06peaks/macs3/{sample}_peaks.narrowPeak"
    output:
        "06peaks/filtered/{sample}_clean_peaks.narrowPeak"
    conda: "chipseq"
    shell:
        """
        mkdir -p 06peaks/filtered
        awk '$5>{config[peak_filter][min_score]}' {input} > {output}
        """


rule merge_peaks_by_group:
    input:
        peaks=lambda wildcards: expand(
            "06peaks/filtered/{sample}_clean_peaks.narrowPeak",
            sample=TREATMENT_GROUPS[wildcards.group]
        ),
    output:
        bed="06peaks/group/{group}_merged_peaks.bed",
        narrowPeak="06peaks/group/{group}_peaks.narrowPeak",
        xls="06peaks/group/{group}_peaks.xls",
    conda: "chipseq"
    shell:
        """
        mkdir -p 06peaks/group
        python ../workflow/scripts/merge_replicate_peaks.py {output.bed} {input.peaks}
        python ../workflow/scripts/annotate_merged_peaks.py \
            {output.bed} {wildcards.group} \
            {output.narrowPeak} {output.xls} \
            --reps {input.peaks}
        """


rule merge_consensus_peaks:
    input:
        peaks=expand("06peaks/group/{group}_merged_peaks.bed", group=list(TREATMENT_GROUPS.keys())),
    output:
        "07consensus/all_merged_peaks.bed"
    conda: "chipseq"
    shell:
        """
        mkdir -p 07consensus
        cat {input.peaks} | sort -k1,1 -k2,2n | bedtools merge -i - > {output}
        """


rule peak_count_matrix:
    input:
        bed="07consensus/all_merged_peaks.bed",
        bams=expand("04dedup/{sample}_final_sorted.bam", sample=SAMPLES),
    output:
        "07consensus/peak_count_matrix.txt"
    conda: "chipseq"
    run:
        import subprocess
        header = "chrom\tstart\tend\t" + "\t".join(SAMPLES)
        with open(output[0], "w") as out:
            out.write(header + "\n")
        subprocess.run(
            ["bedtools", "multicov", "-bams"] + list(input.bams) + ["-bed", input.bed],
            stdout=open(output[0], "a"), check=True
        )


# ---------------------------------------------------------------
# DeepTools heatmap of read abundance on merged peaks
# ---------------------------------------------------------------

rule compute_matrix_peaks:
    input:
        bigwigs=expand("05coverage/{sample}.bw", sample=SAMPLES),
        regions=expand("06peaks/group/{group}_merged_peaks.bed", group=list(TREATMENT_GROUPS.keys())),
    output:
        "11qc/matrix_peaks.gz"
    threads: 20
    conda: "chipseq"
    shell:
        """
        cat {input.regions} | sort -k1,1 -k2,2n | bedtools merge -i - > 11qc/merged_regions.bed
        computeMatrix reference-point \
            --referencePoint center \
            -R 11qc/merged_regions.bed \
            -b 3000 -a 3000 \
            --missingDataAsZero \
            -S {input.bigwigs} \
            --skipZeros -p {threads} \
            -o {output}
        """


rule plot_heatmap_peaks:
    input:
        "11qc/matrix_peaks.gz"
    output:
        "11qc/heatmap_signal.pdf"
    conda: "chipseq"
    shell:
        """
        plotHeatmap -m {input} \
            --colorList 'white,#0066CC' \
            --heatmapHeight 12 --heatmapWidth 6 \
            --regionsLabel "Peaks" \
            -o {output}
        """
