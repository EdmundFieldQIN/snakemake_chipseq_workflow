rule homer_motif:
    input:
        bed="06peaks/group/{group}_merged_peaks.bed",
        genome=UNZIPPED_GENOME,
    output:
        directory("09motif/{group}_homer/")
    threads: config["homer"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p 09motif
        findMotifsGenome.pl {input.bed} {input.genome} \
            09motif/{wildcards.group}_homer \
            -e {config[homer][e_value]} -p {threads}
        """
