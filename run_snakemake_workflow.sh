#!/bin/bash
# ChIP-seq/DAP-seq Snakemake workflow launcher
#
# Usage:
#   bash run_snakemake_workflow.sh              # start in background
#   bash run_snakemake_workflow.sh --dry-run    # dry run only
#   bash run_snakemake_workflow.sh --local 8    # run locally with 8 cores

set -euo pipefail

cd "$(dirname "$0")"

DRY_RUN=""
CORES=20
BACKGROUND=true

while [[ $# -gt 0 ]]; do
    case $1 in
        --dry-run|-n)
            DRY_RUN="-n"
            BACKGROUND=false
            shift
            ;;
        --local)
            CORES="$2"
            shift 2
            ;;
        *)
            echo "Unknown option: $1"
            echo "Usage: $0 [--dry-run|-n] [--local <cores>]"
            exit 1
            ;;
    esac
done

SN_CMD="snakemake --cores ${CORES} --keep-going --use-conda ${DRY_RUN}"

if [ "$BACKGROUND" = true ] && [ -z "$DRY_RUN" ]; then
    nohup ${SN_CMD} 1>snak.log 2>&1 &
    echo "Started Snakemake (PID $!) — log: snak.log"
elif [ -n "$DRY_RUN" ]; then
    echo "Dry run: ${SN_CMD}"
    ${SN_CMD}
else
    ${SN_CMD}
fi
