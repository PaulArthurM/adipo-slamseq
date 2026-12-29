#!/usr/bin/env bash
# From the project root after sourcing local.env. Use --dry-run to inspect.
set -euo pipefail
mkdir -p logs
for table in multistart_qc kinetic_support counts mutation_rates fractions kinetics library_qc; do
    test -s "results/$table.tsv" || { echo "Missing results/$table.tsv" >&2; exit 1; }
done
if [[ $# == 0 ]]; then
    mkdir -p backup
    saved=$(mktemp -d backup/before-paired-XXXXXXXX)
    cp -a results "$saved/"
    echo "Previous results saved under $saved"
elif [[ $# != 1 || $1 != --dry-run ]]; then
    echo "Usage: bash workflow/run_paired.sh [--dry-run]" >&2
    exit 1
fi
systemd-run --user --scope -p MemoryMax=480000000000 \
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    pixi run snakemake --snakefile Snakefile --cores 8 --resources mem_mb=440000 \
    --rerun-incomplete --latency-wait 120 "$@" --allowed-rules models apa report all -- all \
    2>&1 | tee "logs/paired-$(date +%Y%m%d-%H%M%S).log"
if [[ $# == 0 ]]; then
    pixi run Rscript - <<'RS'
library(data.table)
s <- fread("results/stability.tsv")
print(s[,.(tested=.N,three_pairs=sum(n_pairs==3),relative_up=sum(relative_call=="relative stabilization"),
           relative_down=sum(relative_call=="relative destabilization"),
           reference_robust=sum(reference_robust)),by=day])
print(fread("results/reference_shifts.tsv"))
RS
fi
