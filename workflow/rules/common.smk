UNZIPPED_GENOME = "../data/ref/" + os.path.basename(config["ref"]["genome"]).replace(".gz", "")
UNZIPPED_ANNOTATION = "../data/ref/" + os.path.basename(config["ref"]["annotation"]).replace(".gz", "")

genome_is_gz = config["ref"]["genome"].endswith(".gz")
annotation_is_gz = config["ref"]["annotation"].endswith(".gz")

if genome_is_gz or annotation_is_gz:
    rule unzip_genome_annotation:
        input:
            genome=config["ref"]["genome"],
            annotation=config["ref"]["annotation"]
        output:
            genome=UNZIPPED_GENOME,
            annotation=UNZIPPED_ANNOTATION
        log: "logs/unzip_genome_annotation.log"
        conda: "chipseq"
        shell:
            """
            if [[ {input.genome} == *.gz ]]; then
                gzip -d -c {input.genome} > {output.genome}
            else
                cp {input.genome} {output.genome}
            fi
            if [[ {input.annotation} == *.gz ]]; then
                gzip -d -c {input.annotation} > {output.annotation}
            else
                cp {input.annotation} {output.annotation}
            fi
            """
else:
    UNZIPPED_GENOME = config["ref"]["genome"]
    UNZIPPED_ANNOTATION = config["ref"]["annotation"]

rule make_samples_file:
    input:
        config["units"]
    output:
        "../config/samples.tsv"
    shell:
        "awk 'NR>1 {{print $1\"\\t\"$2}}' {input} > {output}"


rule build_bowtie2_index:
    input:
        genome=UNZIPPED_GENOME
    output:
        idx=multiext("../data/ref/bowtie2/genome", ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2"),
    log: "logs/build_bowtie2_index.log"
    threads: config["bowtie2"]["threads"]
    conda: "chipseq"
    shell:
        """
        mkdir -p ../data/ref/bowtie2
        bowtie2-build --threads {threads} {input.genome} ../data/ref/bowtie2/genome 1>{log} 2>&1
        """


if not config.get("genome_size"):
    rule calc_effective_genome_size:
        input:
            genome=UNZIPPED_GENOME
        output:
            "../data/ref/effective_genome_size.txt"
        conda: "chipseq"
        shell:
            "python ../workflow/scripts/calc_genome_size.py {input.genome} > {output}"
