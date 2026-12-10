#!/bin/bash
# CPU array for the timed-objective benchmark. Each task runs every Nth arm (--task-count = array size).
# Download the GEO archive on the login node first (compute nodes may have no internet):
#   mkdir -p slides_reproduction/data/GSE145197
#   curl -fL -o slides_reproduction/data/GSE145197/GSE145197_RAW.tar \
#     https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145197/suppl/GSE145197_RAW.tar
# Submit from the repository root, e.g. (Bocconi partition/qos as used for the reproduction):
#   sbatch --account="$(whoami)" --partition=stud --qos=stud --array=0-35 --cpus-per-task=4 --mem=16G \
#     --time=12:00:00 --output=logs/timed_%A_%a.out extensions/timed_objectives/run_array.slurm
# To rerun one failed task keep the full count: --export=ALL,TASK_COUNT=36 --array=7
# 108 arms / 36 tasks = 3 arms per task, roughly 15 CPU-minutes per arm at 200 epochs x 3 restarts (estimate from synthetic data).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
# Activate the cluster conda env if present (override with CONDA_ENV=...); otherwise use the submitting shell's python.
if [[ -f /software/miniconda3/etc/profile.d/conda.sh ]]; then
  source /software/miniconda3/etc/profile.d/conda.sh
  conda activate "${CONDA_ENV:-buffa-gpu}"
fi
python -c "import numpy, scipy, pandas, threadpoolctl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python extensions/timed_objectives/benchmark.py --source droin \
  --out extensions/timed_objectives/results/droin_v1 \
  --task-index "${SLURM_ARRAY_TASK_ID}" --task-count "${TASK_COUNT:-$SLURM_ARRAY_TASK_COUNT}" \
  --workers "${SLURM_CPUS_PER_TASK:-1}" "$@"
