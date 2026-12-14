#!/bin/bash
# Donor-level clock-free phase discovery on GSE145197 (one CPU job, a few minutes). Submit from ~/buffa_timed.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
source /software/miniconda3/etc/profile.d/conda.sh
conda activate "${CONDA_ENV:-faithful}"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONHASHSEED=0 PYTHONUNBUFFERED=1
python extensions/timed_objectives/donorscreen.py --source droin \
  --out extensions/timed_objectives/results/droin_donorscreen_v1 "$@"
