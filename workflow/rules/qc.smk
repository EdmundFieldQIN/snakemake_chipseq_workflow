if not config.get("skip_trimming", False):
    rule trim_fastq:
        input:
            r1=lambda wildcards: "../data/rawdata/" + RAW_R1[wildcards.sample],
            r2=lambda wildcards: "../data/rawdata/" + RAW_R2[wildcards.sample],
        output:
            r1="01cleandata/{sample}_R1.clean.fq.gz",
            r2="01cleandata/{sample}_R2.clean.fq.gz",
            report="01cleandata/{sample}.fastp.html",
            json="01cleandata/{sample}.fastp.json"
        threads: 4
        log: "logs/{sample}.fastp.log"
        conda: "chipseq"
        shell:
            "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} -w {threads} -h {output.report} -j {output.json} > {log} 2>&1"


rule fastqc_multiqc:
    input:
        expand("01cleandata/{sample}.fastp.html", sample=SAMPLES) if not config.get("skip_trimming", False) else [],
        expand("01cleandata/{sample}.fastp.json", sample=SAMPLES) if not config.get("skip_trimming", False) else [],
    output:
        "02fastqc/multiqc_report.html"
    threads: 10
    conda: "chipseq"
    shell:
        """
        mkdir -p 02fastqc
        if ls 01cleandata/*.gz 1>/dev/null 2>&1; then
            fastqc -t {threads} -q -o 02fastqc/ 01cleandata/*.gz
        fi
        multiqc 02fastqc/* -o 02fastqc/ 2>/dev/null || true
        touch {output}
        """


rule sample_correlation:
    input:
        bams=expand("04dedup/{sample}_final_sorted.bam", sample=SAMPLES),
    output:
        "11qc/results.npz"
    threads: 20
    conda: "chipseq"
    shell:
        """
        mkdir -p 11qc
        multiBamSummary bins -bs 1000 -p {threads} --bamfiles {input.bams} -o {output}
        """


rule plot_sample_correlation:
    input:
        npz="11qc/results.npz"
    output:
        pdf="11qc/heatmap_pearsonCor.pdf",
        cor="11qc/pearsonCorr.rmOut.tab"
    conda: "chipseq"
    params:
        labels=lambda w: SAMPLES
    shell:
        """
        plotCorrelation -in {input.npz} --corMethod pearson --skipZeros \
            --plotNumbers --labels {params.labels} \
            --plotTitle "Correlation across samples" --whatToPlot heatmap \
            --colorMap Blues --removeOutliers \
            -o {output.pdf} --outFileCorMatrix {output.cor}
        """
