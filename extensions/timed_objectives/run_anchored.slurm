#!/bin/bash
# Reference-anchored phase on GSE145197 (one short CPU job, a few minutes).
# Submit from the directory that holds extensions/ and slides_reproduction/, e.g. ~/buffa_timed:
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --job-name=timed_anchor \
#     --cpus-per-task=2 --mem=8G --time=00:30:00 \
#     --mail-type=ALL --mail-user=<your address> \
#     --output=logs/%x_%j.out --error=logs/%x_%j.err extensions/timed_objectives/run_anchored.slurm
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-buffa-gpu}"
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python extensions/timed_objectives/anchored.py --source droin \
  --out extensions/timed_objectives/results/droin_anchored_v1 "$@"
