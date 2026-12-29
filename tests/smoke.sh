#!/usr/bin/env bash
# Run in an isolated scratch tree, never in the study output directory.
set -euo pipefail
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -R config workflow tests Snakefile pixi.lock "$scratch/"
cd "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -c 'from workflow.run import prepare; prepare({})'
Rscript tests/simulate.R
mkdir -p work/upstream/{annotations,results/cB}
mv example.csv.gz work/upstream/results/cB/cB.csv.gz
mv test.gtf work/upstream/annotations/annotated_threepUTR_annotation.gtf
snakemake --cores 8 all
Rscript tests/verify_native.R
Rscript - <<'RS'
library(data.table)
s <- fread("results/stability.tsv")[day=="d7"]
u <- fread("results/apa.tsv")[day=="d7" & distal==TRUE]
stopifnot(nrow(s)==150, nrow(u)==150,
          sum(s[XF <= "G0035",call]=="apparent destabilization")>=30,
          sum(u[XF <= "G0035",candidate & delta_usage>0])>=30)
RS
