#!/usr/bin/env python3
"""
Merge replicate peaks for a treatment group.

Rules:
  - 1 replicate: pass-through (filtered peaks become group peaks)
  - 2 replicates: keep peaks present in BOTH (bedtools intersect -f 0.5 -r)
  - 3+ replicates: keep peaks present in at least 2 replicates
                   (all pairwise intersects, concatenated, merged)

Usage:
  python merge_replicate_peaks.py <output.bed> <peak1.narrowPeak> [peak2.narrowPeak ...]
"""
import sys
import subprocess
import os


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def main():
    output = sys.argv[1]
    peak_files = sys.argv[2:]
    n = len(peak_files)

    if n == 0:
        print("Error: no peak files provided", file=sys.stderr)
        sys.exit(1)

    if n == 1:
        # Single replicate: just use its peaks
        cmd = f"sort -k1,1 -k2,2n {peak_files[0]} | bedtools merge -i - > {output}"
        run(cmd)
        return

    if n == 2:
        # Two replicates: keep peaks in BOTH (reciprocal >50% overlap)
        cmd = (
            f"bedtools intersect -f 0.5 -r -wa -a {peak_files[0]} -b {peak_files[1]} "
            f"| sort -k1,1 -k2,2n "
            f"| bedtools merge -i - "
            f"> {output}"
        )
        run(cmd)
        return

    # N >= 3: all pairwise intersects, concatenated, merged
    tmp_dir = os.path.join(os.path.dirname(output) or ".", ".tmp_merge_" + os.path.basename(output).replace(".bed", ""))
    os.makedirs(tmp_dir, exist_ok=True)

    pair_files = []
    for i in range(n):
        for j in range(i + 1, n):
            pair_out = os.path.join(tmp_dir, f"pair_{i}_{j}.bed")
            cmd = (
                f"bedtools intersect -f 0.5 -r -wa "
                f"-a {peak_files[i]} -b {peak_files[j]} "
                f"> {pair_out}"
            )
            run(cmd)
            pair_files.append(pair_out)

    # Concatenate all pairwise results, sort, merge
    cat_cmd = "cat " + " ".join(pair_files)
    cmd = (
        f"{cat_cmd} "
        f"| sort -k1,1 -k2,2n "
        f"| bedtools merge -i - "
        f"> {output}"
    )
    run(cmd)

    # Cleanup
    for f in pair_files:
        os.remove(f)
    os.rmdir(tmp_dir)


if __name__ == "__main__":
    main()
