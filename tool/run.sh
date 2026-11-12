#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 5 ]; then
    echo "usage: run.sh <contigs.fna> <depth.tsv> <bams-manifest|-> <out.tsv> <threads>" >&2
    exit 2
fi

script_dir="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
export OMP_NUM_THREADS="$5"
export OPENBLAS_NUM_THREADS="$5"
export MKL_NUM_THREADS="$5"
export PYTHONDONTWRITEBYTECODE=1
exec python3 "$script_dir/binner.py" "$1" "$2" "$3" "$4" "$5"
