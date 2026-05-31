#!/usr/bin/env python3
"""
Annotate merged peaks with MACS3-compatible narrowPeak and xls output.

For each merged peak BED region, finds overlapping peaks from replicate
narrowPeak files and averages their scores.

Output:
  - narrowPeak: 10-column BED (matching MACS3 narrowPeak format)
  - xls: tab-delimited with header, matching MACS3 xls format

Usage:
  python annotate_merged_peaks.py <merged.bed> <group_name> \
      <output_narrowPeak> <output_xls> \
      --reps <rep1.narrowPeak> [rep2.narrowPeak ...]

The xls columns (matching MACS3):
  chr  start  end  length  abs_summit  pileup  -log10(pvalue)  fold_enrichment  -log10(qvalue)  name
"""
import sys
import argparse


def parse_narrowpeak(path):
    """Parse a MACS3 narrowPeak file. Returns list of dicts."""
    peaks = []
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 10:
                continue
            peaks.append({
                "chrom": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
                "name": parts[3],
                "score": int(parts[4]),
                "strand": parts[5],
                "signal_value": float(parts[6]),
                "pvalue": float(parts[7]),
                "qvalue": float(parts[8]),
                "summit_offset": int(parts[9]),
            })
    return peaks


def overlap_length(a_start, a_end, b_start, b_end):
    """Calculate overlap length between two intervals."""
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def find_contributing_peaks(merged_chrom, merged_start, merged_end, rep_peaks):
    """Find replicate peaks with >50% reciprocal overlap."""
    contributors = []
    for p in rep_peaks:
        if p["chrom"] != merged_chrom:
            continue
        ov = overlap_length(merged_start, merged_end, p["start"], p["end"])
        if ov <= 0:
            continue
        merged_len = merged_end - merged_start
        peak_len = p["end"] - p["start"]
        if ov >= 0.5 * merged_len and ov >= 0.5 * peak_len:
            contributors.append(p)
    return contributors


def avg(vals):
    if not vals:
        return 0.0
    return sum(vals) / len(vals)


def main():
    parser = argparse.ArgumentParser(description="Annotate merged peaks for MACS3-format output")
    parser.add_argument("merged_bed", help="Merged peaks BED file (3 columns)")
    parser.add_argument("group_name", help="Group name for peak naming")
    parser.add_argument("output_narrowPeak", help="Output narrowPeak file")
    parser.add_argument("output_xls", help="Output xls file")
    parser.add_argument("--reps", nargs="+", required=True,
                        help="Replicate narrowPeak files from MACS3")
    args = parser.parse_args()

    # Load all replicate peaks
    all_rep_peaks = []
    for rep_path in args.reps:
        all_rep_peaks.append(parse_narrowpeak(rep_path))

    # Parse merged regions
    merged_regions = []
    with open(args.merged_bed) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            merged_regions.append({
                "chrom": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
            })

    np_out = []
    xls_out = []

    for i, region in enumerate(merged_regions):
        # Find contributing peaks from each replicate
        contribs_by_rep = []
        for rep_peaks in all_rep_peaks:
            contribs = find_contributing_peaks(
                region["chrom"], region["start"], region["end"], rep_peaks
            )
            if contribs:
                contribs_by_rep.append(contribs)

        # Flatten all contributors
        all_contribs = [p for clist in contribs_by_rep for p in clist]

        name = f"{args.group_name}_peak_{i + 1}"
        length = region["end"] - region["start"]

        if all_contribs:
            avg_signal = avg([p["signal_value"] for p in all_contribs])
            avg_pvalue = avg([p["pvalue"] for p in all_contribs])
            avg_qvalue = avg([p["qvalue"] for p in all_contribs])
            avg_summit = int(avg([p["summit_offset"] for p in all_contribs]))
            # pileup = fold_enrichment * some factor, use signal_value as proxy
            avg_pileup = avg_signal
            # fold_enrichment: average of signal values
            avg_fold = avg_signal
        else:
            avg_signal = 0.0
            avg_pvalue = 0.0
            avg_qvalue = 0.0
            avg_summit = 0
            avg_pileup = 0.0
            avg_fold = 0.0

        # Compute score from average pvalue (int format for genome browser)
        if avg_pvalue > 0:
            score = int(avg_pvalue)
        else:
            score = 0

        # narrowPeak: chrom, start, end, name, score, strand, signalValue, pValue, qValue, peak
        peak_offset = region["start"] + avg_summit
        np_out.append([
            region["chrom"], region["start"], region["end"],
            name, score, ".",
            round(avg_signal, 5), round(avg_pvalue, 5), round(avg_qvalue, 5),
            peak_offset
        ])

        # xls: chr, start, end, length, abs_summit, pileup, -log10(pvalue), fold_enrichment, -log10(qvalue), name
        xls_out.append([
            region["chrom"], region["start"], region["end"],
            length, peak_offset,
            round(avg_pileup, 5), round(avg_pvalue, 5),
            round(avg_fold, 5), round(avg_qvalue, 5),
            name
        ])

    # Write narrowPeak
    with open(args.output_narrowPeak, "w") as f:
        for row in np_out:
            f.write("\t".join(str(x) for x in row) + "\n")

    # Write xls with header
    xls_header = [
        "chr", "start", "end", "length", "abs_summit",
        "pileup", "-log10(pvalue)", "fold_enrichment", "-log10(qvalue)",
        "name"
    ]
    with open(args.output_xls, "w") as f:
        f.write("\t".join(xls_header) + "\n")
        for row in xls_out:
            f.write("\t".join(str(x) for x in row) + "\n")

    print(f"Generated {args.output_narrowPeak} ({len(np_out)} peaks)")
    print(f"Generated {args.output_xls} ({len(xls_out)} peaks)")


if __name__ == "__main__":
    main()
