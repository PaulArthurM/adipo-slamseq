#!/usr/bin/env bash
# From the project root after sourcing local.env. Use --dry-run to inspect.
set -euo pipefail
pixi run downstream "$@"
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
