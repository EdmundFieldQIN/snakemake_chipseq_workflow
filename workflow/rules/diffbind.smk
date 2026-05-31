rule make_diffbind_samplesheet:
    input:
        samples_txt=rules.make_samples_file.output,
        bams=expand("04dedup/{sample}_final_sorted.bam", sample=TREATMENT_SAMPLES),
        peaks=expand("06peaks/macs3/{sample}_peaks.narrowPeak", sample=TREATMENT_SAMPLES),
        control_bam=INPUT_CONTROL_BAM,
    output:
        "08diffbind/DiffBind_sampleSheet.csv"
    conda: "chipseq"
    shell:
        """
        mkdir -p 08diffbind
        Rscript ../workflow/scripts/make_diffbind_samplesheet.R \
            -s {input.samples_txt} \
            -b 04dedup/ \
            --bam_suffix _final_sorted.bam \
            -p 06peaks/macs3/ \
            --peak_suffix _peaks.narrowPeak \
            -i {input.control_bam} \
            --ignore_input "INPUT" \
            --peak_caller narrow \
            -o {output}
        """


rule diffbind_analysis:
    input:
        samplesheet="08diffbind/DiffBind_sampleSheet.csv",
        gtf=UNZIPPED_ANNOTATION,
    output:
        diffAll="08diffbind/{treat}_vs_{ctrl}_DiffBind/{treat}_diffbind_peak_diffAll.csv",
        sigAnno="08diffbind/{treat}_vs_{ctrl}_DiffBind/{treat}_diffbind_sigPeak_anno.csv",
        sigUp="08diffbind/{treat}_vs_{ctrl}_DiffBind/{treat}_sigUp.bed",
        sigDown="08diffbind/{treat}_vs_{ctrl}_DiffBind/{treat}_sigDown.bed",
    conda: "chipseq"
    shell:
        """
        mkdir -p 08diffbind
        Rscript ../workflow/scripts/diffbind_v3.R \
            --samplesheet {input.samplesheet} \
            --gtf {input.gtf} \
            --outdir 08diffbind/{wildcards.treat}_vs_{wildcards.ctrl}_DiffBind \
            --prefix {wildcards.treat} \
            --control {wildcards.ctrl} \
            --treatment {wildcards.treat}
        """
