#!/usr/bin/env bash
# Run from the repository root after sourcing local.env.
set -euo pipefail
test -s work/upstream/results/cB/cB.csv.gz
test -f work/R/.EZbakR
mkdir -p logs backup
stamp=$(date +%Y%m%d-%H%M%S)
if [[ -d results ]]; then
    saved=$(mktemp -d "backup/before-multistart-$stamp-XXXXXX")
    cp -a results "$saved/"
    echo "Previous results saved under $saved"
fi
systemd-run --user --scope -p MemoryMax=480000000000 \
    env OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    pixi run snakemake --snakefile Snakefile --cores 8 --resources mem_mb=440000 \
    --rerun-incomplete --latency-wait 120 --force -- genes \
    2>&1 | tee "logs/multistart-$stamp.log"
for table in multistart_qc kinetic_support; do
    column -t -s $'\t' "results/$table.tsv"
done
