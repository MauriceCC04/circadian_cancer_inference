#!/bin/bash
# Time-shift null for one arm of independent.py (INDEPENDENT.md, "Null"). Submit from the repository root:
#   sbatch --account=$(whoami) --partition=stud --qos=stud --export=ALL,ARM=timemachine \
#          extensions/blood_benchmark/independent_null.sbatch
# Optional: START (default 0), COUNT (default 199), PYTHON (default python), RSCRIPT (default Rscript),
#           OUT (default extensions/blood_benchmark/results/independent_v1).
#SBATCH --job-name=indep_null
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=indep_null_%x_%j.log
set -euo pipefail
: "${ARM:?set ARM to slides, frozen_ref, harmonic_ridge or timemachine}"
START=${START:-0}; COUNT=${COUNT:-199}
PYTHON=${PYTHON:-python}; RSCRIPT=${RSCRIPT:-Rscript}
OUT=${OUT:-extensions/blood_benchmark/results/independent_v1}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
echo "host $(hostname) arm $ARM start $START count $COUNT commit $(git rev-parse HEAD 2>/dev/null || echo none)"
"$PYTHON" extensions/blood_benchmark/independent.py null --source geo --no-113883 --arm "$ARM" \
    --start "$START" --count "$COUNT" --rscript "$RSCRIPT" --out "$OUT"
