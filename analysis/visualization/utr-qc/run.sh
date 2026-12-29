#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec pixi run --manifest-path "$here/pixi.toml" python "$here/plot_utr.py" --root "$PWD" "$@"
