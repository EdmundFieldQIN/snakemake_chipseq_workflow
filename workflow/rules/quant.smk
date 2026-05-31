rule make_peak_saf:
    input:
        "07consensus/all_merged_peaks.bed"
    output:
        "07consensus/merged_peaks.saf"
    shell:
        """
        awk 'OFS="\t" {{print $1":"$2+1"-"$3, $1, $2+1, $3, "."}}' {input} > {output}
        """
