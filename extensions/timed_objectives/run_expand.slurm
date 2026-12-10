#!/bin/bash
# Panel-size and anchor-then-expand experiments on GSE145197 (one CPU job, expected under 30 minutes).
# Submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=timed_expand \
#     --cpus-per-task=4 --mem=16G --time=02:00:00 \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/timed_objectives/run_expand.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-buffa-gpu}"
fi
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python extensions/timed_objectives/expand.py --source droin \
  --out extensions/timed_objectives/results/droin_expand_v1 "$@"
