rule chipseeker_annotation:
    input:
        peak="06peaks/group/{group}_merged_peaks.bed",
        gtf=UNZIPPED_ANNOTATION,
    output:
        annot="10annotation/{group}_ChIPseeker_annotation.txt",
        pie="10annotation/{group}_Pie_ChIPseeker_annotation.pdf",
        bar="10annotation/{group}_Bar_ChIPseeker_annotation.pdf",
        dist="10annotation/{group}_ChIPseeker_distribution.pdf"
    conda: "chipseq"
    shell:
        """
        mkdir -p 10annotation
        Rscript ../workflow/scripts/chipseeker_annotation.R \
            -g {input.gtf} \
            -p {input.peak} \
            -n {wildcards.group} \
            -o 10annotation
        """
